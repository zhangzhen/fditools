//! Pure alignment walk, Tn5 trimming, mate-overlap merging, and fragment filtering.

use std::collections::{BTreeMap, BTreeSet};

use anyhow::{bail, Result};
use seqair::bam::cigar::{CigarOp, CigarOpType};
use seqair_types::{BaseQuality, IupacBase};

use super::types::{Base, FragmentEvidence, IndelCall, MateSpan, Strand, YesNo};

/// Alignment orientation of a mate relative to the reference strand.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MateOrientation {
    /// Forward strand (`!is_reverse`).
    Forward,
    /// Reverse strand (`is_reverse`).
    Reverse,
}

/// Pure alignment view of one mate, decoupled from BAM I/O.
#[derive(Debug, Clone, Copy)]
pub struct MateAlignment<'a> {
    /// 0-based inclusive alignment start on the reference.
    pub raw_start: u64,
    /// 0-based exclusive alignment end on the reference (`raw_start + ref_len`).
    pub raw_end: u64,
    /// Strand orientation of this mate.
    pub orientation: MateOrientation,
    /// Decoded CIGAR operations.
    pub cigar: &'a [CigarOp],
    /// Query sequence in BAM 4-bit IUPAC codes.
    pub seq: &'a [IupacBase],
    /// Optional per-base Phred qualities (`None` when BAM `QUAL` is `*`).
    pub qual: Option<&'a [BaseQuality]>,
    /// Optional consensus family size (`cD` tag).
    pub family_size: Option<i64>,
}

/// Fragment-level filtering and trimming parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OverlapParams {
    /// Bases trimmed from 5' end of the forward mate and 3' end of the reverse mate.
    pub trim: u64,
    /// Minimum Phred base quality required for a usable observation.
    pub min_base_qual: u8,
    /// Whether unconverted fragments (`ct_pos` and `ga_pos` both empty) are retained.
    pub retain_unconverted: YesNo,
    /// Whether chimeric fragments (non-overlapping `ct_pos` and `ga_pos` ranges) are dropped.
    pub remove_chimera: YesNo,
}

/// Metadata shared across a validated read pair.
#[derive(Debug, Clone, Copy)]
pub struct PairMetadata<'a> {
    /// BAM target id.
    pub tid: u32,
    /// Contig name.
    pub contig: &'a str,
    /// Normalized read name (`/` already replaced with `_`).
    pub read_name: &'a str,
    /// Parsed cell barcode.
    pub barcode: &'a str,
    /// Strand conversion tag (`XG`).
    pub xg: Strand,
}

#[derive(Debug, Clone, Copy)]
struct BaseObservation {
    ref_base: Option<Base>,
    called: Base,
    qual: u8,
}

/// Trim a read pair, walk CIGARs, merge mate overlaps without double-counting,
/// and apply chimera and unconverted fragment filters.
///
/// Returns `Ok(None)` when the pair collapses to an empty window after trimming
/// or is rejected by the chimera/unconverted filters.
///
/// # Errors
///
/// Returns an error if the two mates do not have opposite orientations or if a
/// CIGAR operation consumes past the end of its query sequence.
pub fn build_fragment_evidence(
    meta: PairMetadata<'_>,
    r1: MateAlignment<'_>,
    r2: MateAlignment<'_>,
    params: OverlapParams,
    ref_base_at: impl Fn(u64) -> Option<u8>,
) -> Result<Option<FragmentEvidence>> {
    let Some((r1_start, r1_end, r2_start, r2_end)) = compute_trimmed_windows(r1, r2, params.trim)?
    else {
        return Ok(None);
    };

    let (obs1, indels1) = walk_mate(r1, r1_start, r1_end, params.min_base_qual, &ref_base_at)?;
    let (obs2, indels2) = walk_mate(r2, r2_start, r2_end, params.min_base_qual, &ref_base_at)?;

    let calls_by_pos = merge_observations(&obs1, &obs2, params.min_base_qual);

    let mut ct_pos = BTreeSet::new();
    let mut ga_pos = BTreeSet::new();
    for (&pos, &(ref_opt, called)) in &calls_by_pos {
        match (ref_opt, called) {
            (Some(Base::C), Base::T) => {
                ct_pos.insert(pos);
            }
            (Some(Base::G), Base::A) => {
                ga_pos.insert(pos);
            }
            _ => {}
        }
    }

    if matches!(params.remove_chimera, YesNo::Yes) && is_chimera(&ct_pos, &ga_pos) {
        return Ok(None);
    }
    if matches!(params.retain_unconverted, YesNo::No) && ct_pos.is_empty() && ga_pos.is_empty() {
        return Ok(None);
    }

    let mut indels: Vec<IndelCall> = indels1
        .into_iter()
        .filter(|ind| r1_start <= ind.pos && ind.pos < r1_end)
        .chain(
            indels2
                .into_iter()
                .filter(|ind| r2_start <= ind.pos && ind.pos < r2_end),
        )
        .collect();
    indels.sort();
    indels.dedup();

    let frag_start = r1_start.min(r2_start);
    let frag_end = r1_end.max(r2_end);

    Ok(Some(FragmentEvidence {
        tid: meta.tid,
        contig: meta.contig.to_owned(),
        frag_start,
        frag_end,
        read_name: meta.read_name.to_owned(),
        barcode: meta.barcode.to_owned(),
        xg: meta.xg,
        read1: MateSpan {
            ref_start: r1_start,
            ref_end: r1_end,
            family_size: r1.family_size,
        },
        read2: MateSpan {
            ref_start: r2_start,
            ref_end: r2_end,
            family_size: r2.family_size,
        },
        calls_by_pos,
        ct_pos,
        ga_pos,
        indels,
    }))
}

fn compute_trimmed_windows(
    r1: MateAlignment<'_>,
    r2: MateAlignment<'_>,
    trim: u64,
) -> Result<Option<(u64, u64, u64, u64)>> {
    let (r1_start, r1_end, r2_start, r2_end) = match (r1.orientation, r2.orientation) {
        (MateOrientation::Forward, MateOrientation::Reverse) => {
            let fwd_start = r1.raw_start.saturating_add(trim);
            let Some(rev_end) = r2.raw_end.checked_sub(trim) else {
                return Ok(None);
            };
            let rev_start = r2.raw_start.max(fwd_start);
            let fwd_end = r1.raw_end.min(rev_end);
            (fwd_start, fwd_end, rev_start, rev_end)
        }
        (MateOrientation::Reverse, MateOrientation::Forward) => {
            let fwd_start = r2.raw_start.saturating_add(trim);
            let Some(rev_end) = r1.raw_end.checked_sub(trim) else {
                return Ok(None);
            };
            let rev_start = r1.raw_start.max(fwd_start);
            let fwd_end = r2.raw_end.min(rev_end);
            (rev_start, rev_end, fwd_start, fwd_end)
        }
        _ => bail!("read pair mates must have opposite orientations"),
    };

    if r1_start >= r1_end || r2_start >= r2_end {
        return Ok(None);
    }
    Ok(Some((r1_start, r1_end, r2_start, r2_end)))
}

fn walk_mate(
    mate: MateAlignment<'_>,
    window_start: u64,
    window_end: u64,
    min_base_qual: u8,
    ref_base_at: &impl Fn(u64) -> Option<u8>,
) -> Result<(BTreeMap<u64, BaseObservation>, Vec<IndelCall>)> {
    let mut obs = BTreeMap::new();
    let mut indels = Vec::new();
    let mut ref_pos = mate.raw_start;
    let mut qpos: usize = 0;
    let mut last_aligned_ref_pos: Option<u64> = None;

    for &op in mate.cigar {
        let len_u64 = u64::from(op.len());
        let len_usize = usize::try_from(op.len())?;

        match op.op_type() {
            CigarOpType::Match | CigarOpType::SeqMatch | CigarOpType::SeqMismatch => {
                if qpos.saturating_add(len_usize) > mate.seq.len() {
                    bail!(
                        "CIGAR aligned block consumes past query sequence end ({} > {})",
                        qpos.saturating_add(len_usize),
                        mate.seq.len()
                    );
                }
                for offset in 0..len_usize {
                    let pos = ref_pos.saturating_add(u64::try_from(offset)?);
                    let qi = qpos + offset;
                    if window_start <= pos && pos < window_end {
                        let ref_base = ref_base_at(pos).and_then(Base::from_ascii);
                        let called = mate.seq.get(qi).copied().and_then(|b| match b {
                            IupacBase::A => Some(Base::A),
                            IupacBase::C => Some(Base::C),
                            IupacBase::G => Some(Base::G),
                            IupacBase::T => Some(Base::T),
                            IupacBase::Eq => ref_base,
                            _ => None,
                        });
                        let qual = mate
                            .qual
                            .and_then(|qs| qs.get(qi))
                            .and_then(|q| q.get())
                            .filter(|&q| q >= min_base_qual);
                        if let (Some(called_base), Some(q)) = (called, qual) {
                            obs.insert(
                                pos,
                                BaseObservation {
                                    ref_base,
                                    called: called_base,
                                    qual: q,
                                },
                            );
                        }
                    }
                    last_aligned_ref_pos = Some(pos);
                }
                ref_pos = ref_pos.saturating_add(len_u64);
                qpos += len_usize;
            }
            CigarOpType::Insertion => {
                let qend = qpos.saturating_add(len_usize);
                if qend > mate.seq.len() {
                    bail!(
                        "CIGAR insertion consumes past query sequence end ({qend} > {})",
                        mate.seq.len()
                    );
                }
                if let Some(indel) = build_insertion_call(
                    last_aligned_ref_pos,
                    mate.seq.get(qpos..qend),
                    ref_base_at,
                ) {
                    indels.push(indel);
                }
                qpos = qend;
            }
            CigarOpType::Deletion => {
                if let Some(indel) =
                    build_deletion_call(last_aligned_ref_pos, ref_pos, len_u64, ref_base_at)
                {
                    indels.push(indel);
                }
                ref_pos = ref_pos.saturating_add(len_u64);
            }
            CigarOpType::SoftClip => {
                let qend = qpos.saturating_add(len_usize);
                if qend > mate.seq.len() {
                    bail!(
                        "CIGAR soft clip consumes past query sequence end ({qend} > {})",
                        mate.seq.len()
                    );
                }
                qpos = qend;
            }
            CigarOpType::RefSkip => {
                ref_pos = ref_pos.saturating_add(len_u64);
                last_aligned_ref_pos = None;
            }
            CigarOpType::HardClip | CigarOpType::Padding | CigarOpType::Unknown(_) => {}
        }
    }

    Ok((obs, indels))
}

fn build_insertion_call(
    anchor: Option<u64>,
    inserted_bases: Option<&[IupacBase]>,
    ref_base_at: &impl Fn(u64) -> Option<u8>,
) -> Option<IndelCall> {
    let anchor_pos = anchor?;
    let ins_slice = inserted_bases.filter(|s| !s.is_empty())?;
    let anchor_char = char::from(ref_base_at(anchor_pos)?.to_ascii_uppercase());
    let mut ref_allele = String::with_capacity(1);
    ref_allele.push(anchor_char);
    let mut alt_allele = String::with_capacity(1 + ins_slice.len());
    alt_allele.push(anchor_char);
    for &base in ins_slice {
        alt_allele.push(char::from(base.to_ascii()));
    }
    Some(IndelCall {
        pos: anchor_pos,
        ref_allele,
        alt_allele,
    })
}

fn build_deletion_call(
    anchor: Option<u64>,
    del_start: u64,
    del_len: u64,
    ref_base_at: &impl Fn(u64) -> Option<u8>,
) -> Option<IndelCall> {
    if del_len == 0 {
        return None;
    }
    let anchor_pos = anchor?;
    let anchor_char = char::from(ref_base_at(anchor_pos)?.to_ascii_uppercase());
    let cap = usize::try_from(del_len).ok()?.saturating_add(1);
    let mut ref_allele = String::with_capacity(cap);
    ref_allele.push(anchor_char);
    for offset in 0..del_len {
        let del_byte = ref_base_at(del_start.saturating_add(offset))?;
        ref_allele.push(char::from(del_byte.to_ascii_uppercase()));
    }
    let mut alt_allele = String::with_capacity(1);
    alt_allele.push(anchor_char);
    Some(IndelCall {
        pos: anchor_pos,
        ref_allele,
        alt_allele,
    })
}

fn merge_observations(
    obs1: &BTreeMap<u64, BaseObservation>,
    obs2: &BTreeMap<u64, BaseObservation>,
    min_base_qual: u8,
) -> BTreeMap<u64, (Option<Base>, Base)> {
    let mut merged = BTreeMap::new();
    for (&pos, &o1) in obs1 {
        if let Some(&o2) = obs2.get(&pos) {
            if o1.called == o2.called && o1.qual.min(o2.qual) >= min_base_qual {
                merged.insert(pos, (o1.ref_base, o1.called));
            }
        } else if o1.qual >= min_base_qual {
            merged.insert(pos, (o1.ref_base, o1.called));
        }
    }
    for (&pos, &o2) in obs2 {
        if !obs1.contains_key(&pos) && o2.qual >= min_base_qual {
            merged.insert(pos, (o2.ref_base, o2.called));
        }
    }
    merged
}

fn is_chimera(ct_pos: &BTreeSet<u64>, ga_pos: &BTreeSet<u64>) -> bool {
    match (ct_pos.first(), ct_pos.last(), ga_pos.first(), ga_pos.last()) {
        (Some(&ct_min), Some(&ct_max), Some(&ga_min), Some(&ga_max)) => {
            ga_min > ct_max || ct_min > ga_max
        }
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn iupac(seq: &str) -> Vec<IupacBase> {
        seq.bytes().map(IupacBase::from_ascii).collect()
    }

    fn quals(qs: &[u8]) -> Vec<BaseQuality> {
        qs.iter().copied().map(BaseQuality::from_byte).collect()
    }

    fn meta() -> PairMetadata<'static> {
        PairMetadata {
            tid: 0,
            contig: "chr1",
            read_name: "read1_CB:Z:ACGT",
            barcode: "ACGT",
            xg: Strand::Ct,
        }
    }

    fn ref_lookup(reference: &[u8]) -> impl Fn(u64) -> Option<u8> + '_ {
        move |pos| {
            usize::try_from(pos)
                .ok()
                .and_then(|i| reference.get(i).copied())
        }
    }

    #[test]
    fn overlap_merge_preserves_valid_mate_when_other_is_low_qual_or_n_or_missing() {
        let reference = b"ACGTACGTAC";
        let cigar = [CigarOp::new(CigarOpType::Match, 10)];
        let seq1 = iupac("ATGTNCGTAC");
        let q1 = quals(&[30, 30, 30, 10, 30, 30, 0xFF, 30, 30, 30]);
        let seq2 = iupac("ATGTTCGTAC");
        let q2 = quals(&[30, 30, 30, 30, 30, 30, 30, 30, 30, 30]);

        let r1 = MateAlignment {
            raw_start: 0,
            raw_end: 10,
            orientation: MateOrientation::Forward,
            cigar: &cigar,
            seq: &seq1,
            qual: Some(&q1),
            family_size: Some(3),
        };
        let r2 = MateAlignment {
            raw_start: 0,
            raw_end: 10,
            orientation: MateOrientation::Reverse,
            cigar: &cigar,
            seq: &seq2,
            qual: Some(&q2),
            family_size: Some(4),
        };
        let params = OverlapParams {
            trim: 1,
            min_base_qual: 20,
            retain_unconverted: YesNo::Yes,
            remove_chimera: YesNo::Yes,
        };

        let frag = build_fragment_evidence(meta(), r1, r2, params, ref_lookup(reference))
            .unwrap()
            .unwrap();
        assert_eq!(frag.frag_start, 1);
        assert_eq!(frag.frag_end, 9);
        assert_eq!(frag.calls_by_pos.get(&3), Some(&(Some(Base::T), Base::T)));
        assert_eq!(frag.calls_by_pos.get(&4), Some(&(Some(Base::A), Base::T)));
        assert_eq!(frag.calls_by_pos.get(&6), Some(&(Some(Base::G), Base::G)));
        assert!(!frag.calls_by_pos.contains_key(&0));
        assert!(!frag.calls_by_pos.contains_key(&9));
    }

    #[test]
    fn overlap_merge_discards_disagreeing_usable_mates() {
        let reference = b"ACGTACGT";
        let cigar = [CigarOp::new(CigarOpType::Match, 8)];
        let seq1 = iupac("ATGTACGT");
        let seq2 = iupac("ACGTACGT");
        let q = quals(&[30; 8]);
        let r1 = MateAlignment {
            raw_start: 0,
            raw_end: 8,
            orientation: MateOrientation::Forward,
            cigar: &cigar,
            seq: &seq1,
            qual: Some(&q),
            family_size: None,
        };
        let r2 = MateAlignment {
            raw_start: 0,
            raw_end: 8,
            orientation: MateOrientation::Reverse,
            cigar: &cigar,
            seq: &seq2,
            qual: Some(&q),
            family_size: None,
        };
        let params = OverlapParams {
            trim: 0,
            min_base_qual: 20,
            retain_unconverted: YesNo::Yes,
            remove_chimera: YesNo::Yes,
        };

        let frag = build_fragment_evidence(meta(), r1, r2, params, ref_lookup(reference))
            .unwrap()
            .unwrap();
        assert!(!frag.calls_by_pos.contains_key(&1));
        assert_eq!(frag.calls_by_pos.len(), 7);
    }

    #[test]
    fn cigar_ignores_soft_clips_and_ref_skips_and_emits_explicit_indels() {
        let reference = b"AACCGGTTAACCGGTT";
        let cigar1 = [
            CigarOp::new(CigarOpType::SoftClip, 2),
            CigarOp::new(CigarOpType::Match, 3),
            CigarOp::new(CigarOpType::Insertion, 2),
            CigarOp::new(CigarOpType::SeqMatch, 2),
            CigarOp::new(CigarOpType::Deletion, 2),
            CigarOp::new(CigarOpType::RefSkip, 2),
            CigarOp::new(CigarOpType::Match, 2),
            CigarOp::new(CigarOpType::SoftClip, 2),
        ];
        let seq1 = iupac("TTAACTG==ACTT");
        let q1 = quals(&[30; 13]);
        let cigar2 = [CigarOp::new(CigarOpType::Match, 11)];
        let seq2 = iupac("AACCGGTTAAC");
        let q2 = quals(&[30; 11]);

        let r1 = MateAlignment {
            raw_start: 0,
            raw_end: 11,
            orientation: MateOrientation::Forward,
            cigar: &cigar1,
            seq: &seq1,
            qual: Some(&q1),
            family_size: None,
        };
        let r2 = MateAlignment {
            raw_start: 0,
            raw_end: 11,
            orientation: MateOrientation::Reverse,
            cigar: &cigar2,
            seq: &seq2,
            qual: Some(&q2),
            family_size: None,
        };
        let params = OverlapParams {
            trim: 0,
            min_base_qual: 20,
            retain_unconverted: YesNo::Yes,
            remove_chimera: YesNo::Yes,
        };

        let frag = build_fragment_evidence(meta(), r1, r2, params, ref_lookup(reference))
            .unwrap()
            .unwrap();
        assert_eq!(
            frag.indels,
            vec![
                IndelCall {
                    pos: 2,
                    ref_allele: "C".to_owned(),
                    alt_allele: "CTG".to_owned(),
                },
                IndelCall {
                    pos: 4,
                    ref_allele: "GGT".to_owned(),
                    alt_allele: "G".to_owned(),
                },
            ]
        );
        assert_eq!(frag.calls_by_pos.get(&3), Some(&(Some(Base::C), Base::C)));
        assert_eq!(frag.calls_by_pos.get(&4), Some(&(Some(Base::G), Base::G)));
    }

    #[test]
    fn chimera_and_unconverted_filters_drop_matching_fragments() {
        let reference = b"ACACGGTG";
        let cigar = [CigarOp::new(CigarOpType::Match, 8)];
        let q = quals(&[30; 8]);
        let chimera_seq = iupac("ATACGATG");
        let r1 = MateAlignment {
            raw_start: 0,
            raw_end: 8,
            orientation: MateOrientation::Forward,
            cigar: &cigar,
            seq: &chimera_seq,
            qual: Some(&q),
            family_size: None,
        };
        let r2 = MateAlignment {
            raw_start: 0,
            raw_end: 8,
            orientation: MateOrientation::Reverse,
            cigar: &cigar,
            seq: &chimera_seq,
            qual: Some(&q),
            family_size: None,
        };
        let drop_chimera = OverlapParams {
            trim: 0,
            min_base_qual: 20,
            retain_unconverted: YesNo::Yes,
            remove_chimera: YesNo::Yes,
        };
        assert!(
            build_fragment_evidence(meta(), r1, r2, drop_chimera, ref_lookup(reference))
                .unwrap()
                .is_none()
        );

        let keep_chimera = OverlapParams {
            remove_chimera: YesNo::No,
            ..drop_chimera
        };
        assert!(
            build_fragment_evidence(meta(), r1, r2, keep_chimera, ref_lookup(reference))
                .unwrap()
                .is_some()
        );

        let unconv_seq = iupac("ACACGGTG");
        let u1 = MateAlignment {
            seq: &unconv_seq,
            ..r1
        };
        let u2 = MateAlignment {
            seq: &unconv_seq,
            ..r2
        };
        let drop_unconv = OverlapParams {
            retain_unconverted: YesNo::No,
            ..drop_chimera
        };
        assert!(
            build_fragment_evidence(meta(), u1, u2, drop_unconv, ref_lookup(reference))
                .unwrap()
                .is_none()
        );
    }
}
