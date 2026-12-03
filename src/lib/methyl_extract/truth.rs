//! Truth VCF indexing and Tan-Abecasis-Kang parsimonious left-normalization.

use std::collections::{HashMap, HashSet};
use std::ffi::OsString;
use std::fs::File;
use std::io::BufRead as _;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context as _, Result};
use seqair::bam::bgzf::BgzfStream;
use seqair::bam::{BamHeader, BamIndex, CsiIndex};
use seqair::fasta::IndexedFastaReader;
use seqair_types::Pos0;

use super::types::NormalizedVariant;

const VCF_FASTA_WINDOW_BACK: u64 = 4_096;
const VCF_FASTA_WINDOW_FORWARD: u64 = 1_048_576;

/// Parsimoniously left-normalize a variant per Tan, Abecasis & Kang (2015).
///
/// Right-trims matching trailing bases while left-shifting into preceding
/// reference sequence whenever either allele has length 1 (stopping at `pos == 0`
/// or when `ref_base_at` returns `None`), then trims any redundant common prefix
/// while both alleles retain length at least 2.
pub fn normalize_variant(
    mut pos: u64,
    ref_allele: &[u8],
    alt_allele: &[u8],
    ref_base_at: impl Fn(u64) -> Option<u8>,
) -> NormalizedVariant {
    let mut ref_a: Vec<u8> = ref_allele.iter().map(u8::to_ascii_uppercase).collect();
    let mut alt_a: Vec<u8> = alt_allele.iter().map(u8::to_ascii_uppercase).collect();

    if ref_a.is_empty() || alt_a.is_empty() || ref_a == alt_a {
        return NormalizedVariant {
            pos,
            ref_allele: ref_a.into_boxed_slice(),
            alt_allele: alt_a.into_boxed_slice(),
        };
    }

    while let (Some(&r_last), Some(&a_last)) = (ref_a.last(), alt_a.last()) {
        if r_last != a_last {
            break;
        }
        if ref_a.len() == 1 || alt_a.len() == 1 {
            let Some(prev_pos) = pos.checked_sub(1) else {
                break;
            };
            let Some(prev_base) = ref_base_at(prev_pos) else {
                break;
            };
            let prev_upper = prev_base.to_ascii_uppercase();
            ref_a.pop();
            alt_a.pop();
            ref_a.insert(0, prev_upper);
            alt_a.insert(0, prev_upper);
            pos = prev_pos;
        } else {
            ref_a.pop();
            alt_a.pop();
        }
    }

    let mut trim_left = 0usize;
    while ref_a.len().saturating_sub(trim_left) >= 2
        && alt_a.len().saturating_sub(trim_left) >= 2
        && ref_a.get(trim_left) == alt_a.get(trim_left)
    {
        trim_left += 1;
    }
    if trim_left > 0 {
        ref_a.drain(..trim_left);
        alt_a.drain(..trim_left);
        pos = pos.saturating_add(u64::try_from(trim_left).unwrap_or(u64::MAX));
    }

    NormalizedVariant {
        pos,
        ref_allele: ref_a.into_boxed_slice(),
        alt_allele: alt_a.into_boxed_slice(),
    }
}

/// Read-only truth VCF lookup table keyed by BAM `tid`.
#[derive(Debug, Default)]
pub struct TruthIndex {
    by_tid: HashMap<u32, HashSet<NormalizedVariant>>,
}

impl TruthIndex {
    /// Validate the sibling `.tbi` or `.csi` index and load all `PASS`/`.`
    /// concrete truth alleles on contigs shared with `bam_header`.
    ///
    /// # Errors
    ///
    /// Returns an error if neither `.tbi` nor `.csi` exists alongside `vcf_path`,
    /// if the index fails validation, if the BGZF VCF is malformed, if a required
    /// reference contig is missing from `fasta`, or if a non-empty VCF shares zero
    /// contig names with `bam_header`.
    pub fn load(
        vcf_path: &Path,
        bam_header: &BamHeader,
        fasta: &mut IndexedFastaReader,
    ) -> Result<Self> {
        validate_sibling_vcf_index(vcf_path, bam_header)?;

        let file = File::open(vcf_path)
            .with_context(|| format!("failed to open truth VCF {}", vcf_path.display()))?;
        let mut stream = BgzfStream::new(file);

        let mut by_tid: HashMap<u32, HashSet<NormalizedVariant>> = HashMap::new();
        let mut ref_cache = ContigWindowCache::default();
        let mut line = String::new();
        let mut line_num: usize = 0;
        let mut total_records: u64 = 0;
        let mut shared_contig_seen = false;

        loop {
            line.clear();
            let bytes = stream
                .read_line(&mut line)
                .with_context(|| format!("failed reading truth VCF {}", vcf_path.display()))?;
            if bytes == 0 {
                break;
            }
            line_num += 1;
            let trimmed = line.trim_end_matches(['\r', '\n']);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            total_records += 1;

            let mut cols = trimmed.split('\t');
            let Some(chrom) = cols.next() else {
                bail!("truth VCF line {line_num}: missing CHROM column");
            };
            let Some(pos_str) = cols.next() else {
                bail!("truth VCF line {line_num}: missing POS column");
            };
            let _id = cols
                .next()
                .with_context(|| format!("truth VCF line {line_num}: missing ID column"))?;
            let Some(ref_str) = cols.next() else {
                bail!("truth VCF line {line_num}: missing REF column");
            };
            let Some(alt_str) = cols.next() else {
                bail!("truth VCF line {line_num}: missing ALT column");
            };
            let _qual = cols
                .next()
                .with_context(|| format!("truth VCF line {line_num}: missing QUAL column"))?;
            let Some(filter_str) = cols.next() else {
                bail!("truth VCF line {line_num}: missing FILTER column");
            };

            let Some(tid) = bam_header.tid(chrom) else {
                continue;
            };
            shared_contig_seen = true;

            if filter_str != "PASS" && filter_str != "." {
                continue;
            }

            let pos1: u64 = pos_str
                .parse()
                .with_context(|| format!("truth VCF line {line_num}: invalid POS `{pos_str}`"))?;
            let Some(pos0) = pos1.checked_sub(1) else {
                bail!("truth VCF line {line_num}: VCF POS must be >= 1, got 0");
            };

            let ref_upper = ref_str.to_ascii_uppercase();
            if !is_concrete_allele(ref_upper.as_bytes()) {
                continue;
            }

            let tid_u32 = tid.as_u32();
            let contig_set = by_tid.entry(tid_u32).or_default();

            for raw_alt in alt_str.split(',') {
                let alt_upper = raw_alt.to_ascii_uppercase();
                if !is_concrete_allele(alt_upper.as_bytes()) || alt_upper == ref_upper {
                    continue;
                }
                let normalized = normalize_with_cache(
                    pos0,
                    ref_upper.as_bytes(),
                    alt_upper.as_bytes(),
                    chrom,
                    fasta,
                    &mut ref_cache,
                )?;
                contig_set.insert(normalized);
            }
        }

        if total_records > 0 && !shared_contig_seen {
            bail!(
                "non-empty truth VCF {} shares zero contig names with BAM header",
                vcf_path.display()
            );
        }

        Ok(Self { by_tid })
    }

    /// Construct a `TruthIndex` directly from pre-built per-tid sets (useful in tests).
    pub fn from_map(by_tid: HashMap<u32, HashSet<NormalizedVariant>>) -> Self {
        Self { by_tid }
    }

    /// Return whether `variant` is present on `tid`.
    #[inline]
    pub fn contains(&self, tid: u32, variant: &NormalizedVariant) -> bool {
        self.by_tid
            .get(&tid)
            .is_some_and(|set| set.contains(variant))
    }

    /// Return the normalized variant set for `tid`, if any.
    #[inline]
    pub fn variants_for_tid(&self, tid: u32) -> Option<&HashSet<NormalizedVariant>> {
        self.by_tid.get(&tid)
    }
}

fn validate_sibling_vcf_index(vcf_path: &Path, bam_header: &BamHeader) -> Result<()> {
    let tbi_path = append_extension(vcf_path, ".tbi");
    if tbi_path.exists() {
        BamIndex::from_tabix_path(&tbi_path, bam_header).with_context(|| {
            format!(
                "failed to validate tabix index {} for truth VCF {}",
                tbi_path.display(),
                vcf_path.display()
            )
        })?;
        return Ok(());
    }

    let csi_path = append_extension(vcf_path, ".csi");
    if csi_path.exists() {
        CsiIndex::from_path(&csi_path).with_context(|| {
            format!(
                "failed to validate CSI index {} for truth VCF {}",
                csi_path.display(),
                vcf_path.display()
            )
        })?;
        return Ok(());
    }

    bail!(
        "truth VCF {} requires a sibling .tbi or .csi index (checked {} and {})",
        vcf_path.display(),
        tbi_path.display(),
        csi_path.display()
    );
}

fn append_extension(path: &Path, suffix: &str) -> PathBuf {
    let mut os = OsString::from(path.as_os_str());
    os.push(suffix);
    PathBuf::from(os)
}

fn is_concrete_allele(bytes: &[u8]) -> bool {
    !bytes.is_empty()
        && bytes
            .iter()
            .all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
}

#[derive(Default)]
struct ContigWindowCache {
    contig: String,
    start: u64,
    seq: Vec<u8>,
}

impl ContigWindowCache {
    fn base_at(
        &mut self,
        contig: &str,
        pos: u64,
        fasta: &mut IndexedFastaReader,
    ) -> Result<Option<u8>> {
        let Some(entry) = fasta.index().get(contig) else {
            bail!("contig `{contig}` from truth VCF not found in FASTA index");
        };
        let contig_len = entry.length;
        if pos >= contig_len {
            return Ok(None);
        }

        let cached_end = self
            .start
            .saturating_add(u64::try_from(self.seq.len()).unwrap_or(0));
        if self.contig != contig || pos < self.start || pos >= cached_end {
            let win_start = pos.saturating_sub(VCF_FASTA_WINDOW_BACK);
            let win_last = pos
                .saturating_add(VCF_FASTA_WINDOW_FORWARD)
                .min(contig_len.saturating_sub(1));
            let p_start = Pos0::try_from(win_start).with_context(|| {
                format!("FASTA start position {win_start} on `{contig}` exceeds Pos0 range")
            })?;
            let p_last = Pos0::try_from(win_last).with_context(|| {
                format!("FASTA end position {win_last} on `{contig}` exceeds Pos0 range")
            })?;
            fasta
                .fetch_seq_into(contig, (p_start..=p_last).into(), &mut self.seq)
                .with_context(|| {
                    format!("failed to fetch FASTA window {contig}:{win_start}..={win_last}")
                })?;
            self.contig.clear();
            self.contig.push_str(contig);
            self.start = win_start;
        }

        let offset = usize::try_from(pos - self.start)?;
        Ok(self.seq.get(offset).copied())
    }
}

fn normalize_with_cache(
    pos: u64,
    ref_allele: &[u8],
    alt_allele: &[u8],
    contig: &str,
    fasta: &mut IndexedFastaReader,
    cache: &mut ContigWindowCache,
) -> Result<NormalizedVariant> {
    if ref_allele.len() == 1 && alt_allele.len() == 1 {
        return Ok(NormalizedVariant {
            pos,
            ref_allele: ref_allele.to_vec().into_boxed_slice(),
            alt_allele: alt_allele.to_vec().into_boxed_slice(),
        });
    }

    let mut fetch_error: Option<anyhow::Error> = None;
    let fasta_cell = std::cell::RefCell::new((fasta, cache, &mut fetch_error));
    let normalized = normalize_variant(pos, ref_allele, alt_allele, |p| {
        let Ok(mut guard) = fasta_cell.try_borrow_mut() else {
            return None;
        };
        let (fasta_ref, cache_ref, err_ref) = &mut *guard;
        if err_ref.is_some() {
            return None;
        }
        match cache_ref.base_at(contig, p, fasta_ref) {
            Ok(base) => base,
            Err(err) => {
                **err_ref = Some(err);
                None
            }
        }
    });
    if let Some(err) = fetch_error {
        return Err(err);
    }
    Ok(normalized)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ref_fn(seq: &[u8]) -> impl Fn(u64) -> Option<u8> + '_ {
        move |p| usize::try_from(p).ok().and_then(|i| seq.get(i).copied())
    }

    #[test]
    fn left_normalizes_homopolymer_deletion() {
        let reference = b"GAAAAAT";
        let norm = normalize_variant(4, b"AA", b"A", ref_fn(reference));
        assert_eq!(
            norm,
            NormalizedVariant {
                pos: 0,
                ref_allele: b"GA".to_vec().into_boxed_slice(),
                alt_allele: b"G".to_vec().into_boxed_slice(),
            }
        );
    }

    #[test]
    fn left_normalization_stops_at_contig_start() {
        let reference = b"AAAAT";
        let norm = normalize_variant(2, b"AA", b"A", ref_fn(reference));
        assert_eq!(
            norm,
            NormalizedVariant {
                pos: 0,
                ref_allele: b"AA".to_vec().into_boxed_slice(),
                alt_allele: b"A".to_vec().into_boxed_slice(),
            }
        );
    }

    #[test]
    fn left_normalizes_padded_multiallelic_snv() {
        let reference = b"GGGGACGT";
        let norm = normalize_variant(4, b"ACG", b"ATG", ref_fn(reference));
        assert_eq!(
            norm,
            NormalizedVariant {
                pos: 5,
                ref_allele: b"C".to_vec().into_boxed_slice(),
                alt_allele: b"T".to_vec().into_boxed_slice(),
            }
        );
    }

    #[test]
    fn left_normalizes_tandem_repeat_insertion() {
        let reference = b"GCACACGT";
        let norm = normalize_variant(5, b"C", b"CAC", ref_fn(reference));
        assert_eq!(
            norm,
            NormalizedVariant {
                pos: 0,
                ref_allele: b"G".to_vec().into_boxed_slice(),
                alt_allele: b"GCA".to_vec().into_boxed_slice(),
            }
        );
    }

    #[test]
    fn concrete_allele_filter_rejects_symbolic_and_star() {
        assert!(is_concrete_allele(b"ACGTN"));
        assert!(!is_concrete_allele(b""));
        assert!(!is_concrete_allele(b"*"));
        assert!(!is_concrete_allele(b"."));
        assert!(!is_concrete_allele(b"<DEL>"));
        assert!(!is_concrete_allele(b"A[chr2:100["));
    }
}
