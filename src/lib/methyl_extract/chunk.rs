//! Chunk ownership, exact reciprocal mate pairing, chunk-local FASTA caching, and duplex grouping.

use std::cell::RefCell;
use std::collections::hash_map::Entry;
use std::collections::HashMap;

use anyhow::{bail, Context as _, Result};
use seqair::bam::aux::GetAuxError;
use seqair::bam::cigar::{ref_len, CigarOp};
use seqair::bam::{IndexedBamReader, RawBamRecord};
use seqair::fasta::IndexedFastaReader;
use seqair::reader::Tid;
use seqair_types::{IupacBase, MappingQuality, Pos0};

use super::bed::{build_pre_row, sort_post_rows, sort_pre_rows};
use super::caller::{call_raw_methylation, reconcile_duplex, reconcile_simplex};
use super::overlap::{
    build_fragment_evidence, MateAlignment, MateOrientation, OverlapParams, PairMetadata,
};
use super::truth::{normalize_variant, TruthIndex};
use super::types::{
    BedRowPost, BedRowPre, ContextCounts, FragmentEvidence, NormalizedVariant, ReadNum, Strand,
};

const CHUNK_REF_PAD: u64 = 4_096;
const FALLBACK_REF_BACK: u64 = 4_096;
const FALLBACK_REF_FORWARD: u64 = 65_536;

/// Genomic chunk specification owned by forward-mate start coordinate `cs <= fwd_pos < ce`.
#[derive(Debug, Clone)]
pub struct ChunkSpec {
    /// Typed BAM target id.
    pub tid: Tid,
    /// Raw `u32` target id for deterministic ordering and truth lookup.
    pub tid_u32: u32,
    /// Contig name.
    pub contig: String,
    /// Half-open chunk start coordinate (0-based).
    pub cs: u64,
    /// Half-open chunk end coordinate (0-based, strictly greater than `cs`).
    pub ce: u64,
}

/// Chunk-level processing parameters.
#[derive(Debug, Clone)]
pub struct ChunkParams {
    /// Overlap, trimming, and fragment filter parameters.
    pub overlap: OverlapParams,
    /// Strict minimum MAPQ threshold (`mapq > map_quality_filter`).
    pub map_quality_filter: u8,
    /// Prefix prepended to cell barcode in BED column 10.
    pub cell_prefix: String,
}

/// Sorted output and counters produced by a single chunk.
#[derive(Debug, Default)]
pub struct ChunkOutput {
    /// Deterministically sorted 10-column pre-reconciliation rows.
    pub pre_rows: Vec<BedRowPre>,
    /// Deterministically sorted 13-column post-reconciliation rows.
    pub post_rows: Vec<BedRowPost>,
    /// Unmasked pre-reconciliation 32-bin context counts.
    pub counts: ContextCounts,
    /// Count of chunk-owned reads whose mate was missing.
    pub missing_mates: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct PairKey {
    qname: Vec<u8>,
    fwd_pos: u64,
    rev_pos: u64,
    fwd_read_num: ReadNum,
}

enum PairState {
    WaitingRev(RawBamRecord),
    WaitingFwd(RawBamRecord),
    Completed,
}

struct ChunkRefInner {
    fasta: IndexedFastaReader,
    main_loaded: bool,
    fasta_len: u64,
    main_start: u64,
    main_seq: Vec<u8>,
    fallback_start: u64,
    fallback_seq: Vec<u8>,
    error: Option<anyhow::Error>,
}

struct ChunkRefCache {
    contig: String,
    cs: u64,
    ce: u64,
    inner: RefCell<ChunkRefInner>,
}

impl ChunkRefCache {
    fn new(contig: String, cs: u64, ce: u64, fasta: IndexedFastaReader) -> Self {
        Self {
            contig,
            cs,
            ce,
            inner: RefCell::new(ChunkRefInner {
                fasta,
                main_loaded: false,
                fasta_len: 0,
                main_start: 0,
                main_seq: Vec::new(),
                fallback_start: 0,
                fallback_seq: Vec::new(),
                error: None,
            }),
        }
    }

    fn base_at(&self, pos: u64) -> Option<u8> {
        let mut inner_guard = self.inner.borrow_mut();
        let inner = &mut *inner_guard;
        if inner.error.is_some() {
            return None;
        }
        if !inner.main_loaded {
            let Some(entry) = inner.fasta.index().get(&self.contig) else {
                inner.error = Some(anyhow::anyhow!(
                    "contig `{}` not found in FASTA index",
                    self.contig
                ));
                return None;
            };
            let fasta_len = entry.length;
            inner.fasta_len = fasta_len;
            if fasta_len > 0 {
                let pad_start = self.cs.saturating_sub(CHUNK_REF_PAD);
                let pad_last = self
                    .ce
                    .saturating_add(CHUNK_REF_PAD)
                    .min(fasta_len)
                    .saturating_sub(1);
                if pad_start <= pad_last {
                    match fetch_slice(
                        &mut inner.fasta,
                        &self.contig,
                        pad_start,
                        pad_last,
                        &mut inner.main_seq,
                    ) {
                        Ok(()) => {
                            inner.main_start = pad_start;
                        }
                        Err(err) => {
                            inner.error = Some(err);
                            return None;
                        }
                    }
                }
            }
            inner.main_loaded = true;
        }

        if pos >= inner.fasta_len {
            return None;
        }

        let main_end = inner
            .main_start
            .saturating_add(u64::try_from(inner.main_seq.len()).unwrap_or(0));
        if pos >= inner.main_start && pos < main_end {
            let idx = usize::try_from(pos - inner.main_start).ok()?;
            return inner.main_seq.get(idx).copied();
        }

        let fb_end = inner
            .fallback_start
            .saturating_add(u64::try_from(inner.fallback_seq.len()).unwrap_or(0));
        if pos >= inner.fallback_start && pos < fb_end {
            let idx = usize::try_from(pos - inner.fallback_start).ok()?;
            return inner.fallback_seq.get(idx).copied();
        }

        let fb_start = pos.saturating_sub(FALLBACK_REF_BACK);
        let fb_last = pos
            .saturating_add(FALLBACK_REF_FORWARD)
            .min(inner.fasta_len.saturating_sub(1));
        if let Err(err) = fetch_slice(
            &mut inner.fasta,
            &self.contig,
            fb_start,
            fb_last,
            &mut inner.fallback_seq,
        ) {
            inner.error = Some(err);
            return None;
        }
        inner.fallback_start = fb_start;
        let idx = usize::try_from(pos - fb_start).ok()?;
        inner.fallback_seq.get(idx).copied()
    }

    fn check_error(&self) -> Result<()> {
        let mut inner = self.inner.borrow_mut();
        if let Some(err) = inner.error.take() {
            return Err(err);
        }
        Ok(())
    }
}

fn fetch_slice(
    fasta: &mut IndexedFastaReader,
    contig: &str,
    start: u64,
    last: u64,
    out: &mut Vec<u8>,
) -> Result<()> {
    let p_start = Pos0::try_from(start)
        .with_context(|| format!("FASTA start position {start} on `{contig}` exceeds Pos0"))?;
    let p_last = Pos0::try_from(last)
        .with_context(|| format!("FASTA end position {last} on `{contig}` exceeds Pos0"))?;
    fasta
        .fetch_seq_into(contig, (p_start..=p_last).into(), out)
        .with_context(|| format!("failed to fetch FASTA slice {contig}:{start}..={last}"))
}

/// Process a single genomic chunk using dedicated forked BAM and FASTA readers.
///
/// # Errors
///
/// Returns an error on BAM/FASTA I/O or decode failure, duplicate primary records
/// sharing the same reciprocal `PairKey`, or malformed required pair metadata
/// (`_CB:Z:`, `XG`, `XR`, or non-integer `cD`).
pub fn process_chunk(
    chunk: &ChunkSpec,
    bam_reader: &mut IndexedBamReader,
    fasta_reader: IndexedFastaReader,
    truth: Option<&TruthIndex>,
    params: &ChunkParams,
) -> Result<ChunkOutput> {
    let ref_cache = ChunkRefCache::new(chunk.contig.clone(), chunk.cs, chunk.ce, fasta_reader);
    let mut state = ChunkAccum::default();

    let pair_states = scan_chunk_records(chunk, bam_reader, &ref_cache, params, &mut state)?;
    resolve_leftover_mates(
        chunk,
        bam_reader,
        pair_states,
        &ref_cache,
        params,
        &mut state,
    )?;

    let mut post_rows = reconcile_chunk_groups(
        chunk.tid_u32,
        state.groups,
        &ref_cache,
        truth,
        &params.cell_prefix,
    )?;

    sort_pre_rows(&mut state.pre_rows);
    sort_post_rows(&mut post_rows);

    Ok(ChunkOutput {
        pre_rows: state.pre_rows,
        post_rows,
        counts: state.counts,
        missing_mates: state.missing_mates,
    })
}

#[derive(Default)]
struct ChunkAccum {
    pre_rows: Vec<BedRowPre>,
    counts: ContextCounts,
    groups: HashMap<(u64, u64, String), Vec<FragmentEvidence>>,
    missing_mates: u64,
}

fn scan_chunk_records(
    chunk: &ChunkSpec,
    bam_reader: &mut IndexedBamReader,
    ref_cache: &ChunkRefCache,
    params: &ChunkParams,
    accum: &mut ChunkAccum,
) -> Result<HashMap<PairKey, PairState>> {
    let cs_pos0 = Pos0::try_from(chunk.cs).with_context(|| {
        format!(
            "chunk start {} on `{}` exceeds BAM Pos0 range",
            chunk.cs, chunk.contig
        )
    })?;
    let ce_last = chunk.ce.saturating_sub(1);
    let ce_last_pos0 = Pos0::try_from(ce_last).with_context(|| {
        format!(
            "chunk end {} on `{}` exceeds BAM Pos0 range",
            ce_last, chunk.contig
        )
    })?;

    let mut pair_states: HashMap<PairKey, PairState> = HashMap::new();
    let mut query = bam_reader
        .query_raw(chunk.tid, (cs_pos0..=ce_last_pos0).into())
        .with_context(|| {
            format!(
                "failed BAM region query {}:{}-{}",
                chunk.contig, chunk.cs, chunk.ce
            )
        })?;
    let mut rec = RawBamRecord::default();
    while query.read_record(&mut rec).with_context(|| {
        format!(
            "failed reading BAM record in {}:{}-{}",
            chunk.contig, chunk.cs, chunk.ce
        )
    })? {
        let Some((key, orientation)) = extract_pair_key(&rec, chunk.tid) else {
            continue;
        };
        if key.fwd_pos < chunk.cs || key.fwd_pos >= chunk.ce {
            continue;
        }

        let owned = std::mem::take(&mut rec);
        match pair_states.entry(key) {
            Entry::Vacant(slot) => {
                let state = match orientation {
                    MateOrientation::Forward => PairState::WaitingRev(owned),
                    MateOrientation::Reverse => PairState::WaitingFwd(owned),
                };
                slot.insert(state);
            }
            Entry::Occupied(mut slot) => match (slot.get(), orientation) {
                (PairState::WaitingFwd(_), MateOrientation::Forward) => {
                    let prev = std::mem::replace(slot.get_mut(), PairState::Completed);
                    let PairState::WaitingFwd(rev) = prev else {
                        unreachable!("matched WaitingFwd above");
                    };
                    handle_paired_records(chunk, &owned, &rev, ref_cache, params, accum)?;
                }
                (PairState::WaitingRev(_), MateOrientation::Reverse) => {
                    let prev = std::mem::replace(slot.get_mut(), PairState::Completed);
                    let PairState::WaitingRev(fwd) = prev else {
                        unreachable!("matched WaitingRev above");
                    };
                    handle_paired_records(chunk, &fwd, &owned, ref_cache, params, accum)?;
                }
                (_, MateOrientation::Forward) => {
                    let qname = String::from_utf8_lossy(&slot.key().qname);
                    bail!(
                        "duplicate primary forward record for `{qname}` at {}:{} (mate {})",
                        chunk.contig,
                        slot.key().fwd_pos,
                        slot.key().rev_pos
                    );
                }
                (_, MateOrientation::Reverse) => {
                    let qname = String::from_utf8_lossy(&slot.key().qname);
                    bail!(
                        "duplicate primary reverse record for `{qname}` at {}:{} (mate {})",
                        chunk.contig,
                        slot.key().rev_pos,
                        slot.key().fwd_pos
                    );
                }
            },
        }
    }
    Ok(pair_states)
}

fn resolve_leftover_mates(
    chunk: &ChunkSpec,
    bam_reader: &IndexedBamReader,
    pair_states: HashMap<PairKey, PairState>,
    ref_cache: &ChunkRefCache,
    params: &ChunkParams,
    accum: &mut ChunkAccum,
) -> Result<()> {
    let mut mate_reader: Option<IndexedBamReader> = None;
    for (key, state) in pair_states {
        match state {
            PairState::Completed => {}
            PairState::WaitingFwd(_) => {
                accum.missing_mates += 1;
            }
            PairState::WaitingRev(fwd) => {
                if key.rev_pos >= chunk.cs && key.rev_pos < chunk.ce {
                    accum.missing_mates += 1;
                    continue;
                }
                let reader = if let Some(r) = mate_reader.as_mut() {
                    r
                } else {
                    let forked = bam_reader.fork().context(
                        "failed to fork BAM reader for out-of-chunk reverse mate lookup",
                    )?;
                    mate_reader.insert(forked)
                };
                match lookup_out_of_chunk_reverse_mate(reader, chunk, &key)? {
                    Some(rev) => {
                        handle_paired_records(chunk, &fwd, &rev, ref_cache, params, accum)?;
                    }
                    None => {
                        accum.missing_mates += 1;
                    }
                }
            }
        }
    }
    Ok(())
}

fn reconcile_chunk_groups(
    tid_u32: u32,
    groups: HashMap<(u64, u64, String), Vec<FragmentEvidence>>,
    ref_cache: &ChunkRefCache,
    truth: Option<&TruthIndex>,
    cell_prefix: &str,
) -> Result<Vec<BedRowPost>> {
    let tid_truth = truth.map(|idx| idx.variants_for_tid(tid_u32));
    let truth_closure = |v: &NormalizedVariant| {
        tid_truth
            .flatten()
            .is_some_and(|variant_set| variant_set.contains(v))
    };
    let truth_lookup: Option<&dyn Fn(&NormalizedVariant) -> bool> = if truth.is_some() {
        Some(&truth_closure)
    } else {
        None
    };

    let normalizer = |pos: u64, ref_a: &[u8], alt_a: &[u8]| {
        normalize_variant(pos, ref_a, alt_a, |p| ref_cache.base_at(p))
    };

    let mut post_rows: Vec<BedRowPost> = Vec::new();
    for (_group_key, mut group) in groups {
        if group.len() == 2 && group[0].xg != group[1].xg {
            let second = group
                .pop()
                .with_context(|| "expected second duplex partner")?;
            let first = group
                .pop()
                .with_context(|| "expected first duplex partner")?;
            let (frag_ct, frag_ga) = match first.xg {
                Strand::Ct => (first, second),
                Strand::Ga => (second, first),
            };
            let rows = reconcile_duplex(
                &frag_ct,
                &frag_ga,
                |p| ref_cache.base_at(p),
                truth_lookup,
                &normalizer,
                cell_prefix,
            );
            ref_cache.check_error()?;
            post_rows.extend(rows);
        } else {
            for frag in &group {
                if let Some(row) = reconcile_simplex(
                    frag,
                    |p| ref_cache.base_at(p),
                    truth_lookup,
                    &normalizer,
                    cell_prefix,
                ) {
                    post_rows.push(row);
                }
                ref_cache.check_error()?;
            }
        }
    }
    Ok(post_rows)
}

fn lookup_out_of_chunk_reverse_mate(
    mate_reader: &mut IndexedBamReader,
    chunk: &ChunkSpec,
    key: &PairKey,
) -> Result<Option<RawBamRecord>> {
    let rev_pos0 = Pos0::try_from(key.rev_pos).with_context(|| {
        format!(
            "mate position {} on `{}` exceeds BAM Pos0 range",
            key.rev_pos, chunk.contig
        )
    })?;
    let mut query = mate_reader
        .query_raw(chunk.tid, (rev_pos0..=rev_pos0).into())
        .with_context(|| {
            format!(
                "failed out-of-chunk mate query at {}:{}",
                chunk.contig, key.rev_pos
            )
        })?;

    let mut matched: Option<RawBamRecord> = None;
    let mut cand = RawBamRecord::default();
    while query.read_record(&mut cand).with_context(|| {
        format!(
            "failed reading record during out-of-chunk mate lookup at {}:{}",
            chunk.contig, key.rev_pos
        )
    })? {
        let Some((cand_key, cand_ori)) = extract_pair_key(&cand, chunk.tid) else {
            continue;
        };
        if cand_ori == MateOrientation::Reverse && cand_key == *key {
            if matched.is_some() {
                let qname = String::from_utf8_lossy(&key.qname);
                bail!(
                    "duplicate primary reverse record during out-of-chunk lookup for `{qname}` at {}:{}",
                    chunk.contig,
                    key.rev_pos
                );
            }
            matched = Some(std::mem::take(&mut cand));
        }
    }
    Ok(matched)
}

fn handle_paired_records(
    chunk: &ChunkSpec,
    fwd: &RawBamRecord,
    rev: &RawBamRecord,
    ref_cache: &ChunkRefCache,
    params: &ChunkParams,
    accum: &mut ChunkAccum,
) -> Result<()> {
    if !mapq_passes(fwd.mapq(), params.map_quality_filter)
        || !mapq_passes(rev.mapq(), params.map_quality_filter)
    {
        return Ok(());
    }

    let (rec1, ori1, rec2, ori2) = if fwd.flags().is_first_in_template() {
        (fwd, MateOrientation::Forward, rev, MateOrientation::Reverse)
    } else {
        (rev, MateOrientation::Reverse, fwd, MateOrientation::Forward)
    };

    let raw_name = std::str::from_utf8(rec1.qname()).context("read name is not valid UTF-8")?;
    let read_name = raw_name.replace('/', "_");
    let barcode = parse_barcode(&read_name)?;

    let xg1 = parse_required_strand_tag(rec1, "XG", &read_name)?;
    let xg2 = parse_required_strand_tag(rec2, "XG", &read_name)?;
    if xg1 != xg2 {
        bail!("mismatched XG tags for read pair `{read_name}`: R1={xg1}, R2={xg2}");
    }

    let xr1 = parse_required_strand_tag(rec1, "XR", &read_name)?;
    let xr2 = parse_required_strand_tag(rec2, "XR", &read_name)?;
    if xr1 == xr2 {
        bail!("identical XR tags for read pair `{read_name}`: R1={xr1}, R2={xr2}");
    }

    let cd1 = parse_optional_int_tag(rec1, "cD", &read_name)?;
    let cd2 = parse_optional_int_tag(rec2, "cD", &read_name)?;

    let cigar1: Vec<CigarOp> = rec1.cigar().collect();
    let cigar2: Vec<CigarOp> = rec2.cigar().collect();
    let raw_start1 = rec1
        .pos()
        .context("mapped read 1 missing reference start position")?
        .as_u64();
    let raw_start2 = rec2
        .pos()
        .context("mapped read 2 missing reference start position")?
        .as_u64();
    let raw_end1 = raw_start1.saturating_add(ref_len(&cigar1));
    let raw_end2 = raw_start2.saturating_add(ref_len(&cigar2));

    let seq1: Vec<IupacBase> = rec1.iupac_bases().collect();
    let seq2: Vec<IupacBase> = rec2.iupac_bases().collect();

    let mate1 = MateAlignment {
        raw_start: raw_start1,
        raw_end: raw_end1,
        orientation: ori1,
        cigar: &cigar1,
        seq: &seq1,
        qual: rec1.qual(),
        family_size: cd1,
    };
    let mate2 = MateAlignment {
        raw_start: raw_start2,
        raw_end: raw_end2,
        orientation: ori2,
        cigar: &cigar2,
        seq: &seq2,
        qual: rec2.qual(),
        family_size: cd2,
    };
    let meta = PairMetadata {
        tid: chunk.tid_u32,
        contig: &chunk.contig,
        read_name: &read_name,
        barcode,
        xg: xg1,
    };

    let frag_opt =
        build_fragment_evidence(meta, mate1, mate2, params.overlap, |p| ref_cache.base_at(p))?;
    ref_cache.check_error()?;

    let Some(frag) = frag_opt else {
        return Ok(());
    };

    let (raw_sites, raw_counts) = call_raw_methylation(&frag, |p| ref_cache.base_at(p));
    ref_cache.check_error()?;
    accum.counts.merge(&raw_counts);
    if !raw_sites.is_empty() {
        accum
            .pre_rows
            .push(build_pre_row(&frag, raw_sites, &params.cell_prefix));
    }

    accum
        .groups
        .entry((frag.frag_start, frag.frag_end, frag.barcode.clone()))
        .or_default()
        .push(frag);

    Ok(())
}

fn extract_pair_key(rec: &RawBamRecord, expected_tid: Tid) -> Option<(PairKey, MateOrientation)> {
    let flags = rec.flags();
    if !flags.is_paired()
        || !flags.is_proper_pair()
        || flags.is_unmapped()
        || flags.is_mate_unmapped()
        || flags.is_secondary()
        || flags.is_supplementary()
    {
        return None;
    }
    if flags.is_first_in_template() == flags.is_second_in_template() {
        return None;
    }
    if flags.is_reverse() == flags.is_mate_reverse() {
        return None;
    }
    if rec.tid() != Some(expected_tid) {
        return None;
    }
    let mate = rec.mate_fields();
    if mate.tid != Some(expected_tid) {
        return None;
    }
    let (Some(pos), Some(mpos)) = (rec.pos(), mate.pos) else {
        return None;
    };

    let read_num = if flags.is_first_in_template() {
        ReadNum::R1
    } else {
        ReadNum::R2
    };
    let orientation = if flags.is_reverse() {
        MateOrientation::Reverse
    } else {
        MateOrientation::Forward
    };
    let (fwd_pos, rev_pos, fwd_read_num) = match orientation {
        MateOrientation::Forward => (pos.as_u64(), mpos.as_u64(), read_num),
        MateOrientation::Reverse => (mpos.as_u64(), pos.as_u64(), read_num.other()),
    };

    Some((
        PairKey {
            qname: rec.qname().to_vec(),
            fwd_pos,
            rev_pos,
            fwd_read_num,
        },
        orientation,
    ))
}

#[inline]
fn mapq_passes(mapq: MappingQuality, min_mapq: u8) -> bool {
    mapq.get().map_or(min_mapq < u8::MAX, |q| q > min_mapq)
}

fn parse_barcode(read_name: &str) -> Result<&str> {
    let Some((_, barcode)) = read_name.rsplit_once("_CB:Z:") else {
        bail!("read `{read_name}` missing required `_CB:Z:` barcode suffix");
    };
    if barcode.is_empty() {
        bail!("read `{read_name}` has empty `_CB:Z:` barcode suffix");
    }
    Ok(barcode)
}

fn parse_required_strand_tag(rec: &RawBamRecord, tag: &str, read_name: &str) -> Result<Strand> {
    let val = rec
        .aux()
        .get::<&str>(tag)
        .with_context(|| format!("read `{read_name}` missing or invalid string tag `{tag}`"))?;
    Strand::from_tag(val).with_context(|| {
        format!("read `{read_name}` has invalid `{tag}` value `{val}` (expected `CT` or `GA`)")
    })
}

fn parse_optional_int_tag(rec: &RawBamRecord, tag: &str, read_name: &str) -> Result<Option<i64>> {
    match rec.aux().get::<i64>(tag) {
        Ok(v) => Ok(Some(v)),
        Err(GetAuxError::TagNotFound { .. }) => Ok(None),
        Err(err) => Err(err).with_context(|| format!("read `{read_name}` has invalid `{tag}` tag")),
    }
}
