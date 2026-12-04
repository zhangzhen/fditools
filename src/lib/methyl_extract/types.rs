//! Core typed domain primitives for `fdi methyl-extract`.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::{self, Write as _};
use std::str::FromStr;

/// Concrete DNA base (`A`, `C`, `G`, or `T`).
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Base {
    /// Adenine.
    A,
    /// Cytosine.
    C,
    /// Guanine.
    G,
    /// Thymine.
    T,
}

impl Base {
    /// Parse an ASCII nucleotide byte (`A`/`C`/`G`/`T`, case-insensitive).
    #[inline]
    pub const fn from_ascii(byte: u8) -> Option<Self> {
        match byte {
            b'A' | b'a' => Some(Self::A),
            b'C' | b'c' => Some(Self::C),
            b'G' | b'g' => Some(Self::G),
            b'T' | b't' => Some(Self::T),
            _ => None,
        }
    }

    /// Uppercase ASCII representation.
    #[inline]
    pub const fn to_ascii(self) -> u8 {
        match self {
            Self::A => b'A',
            Self::C => b'C',
            Self::G => b'G',
            Self::T => b'T',
        }
    }

    /// Uppercase `char` representation.
    #[inline]
    pub const fn as_char(self) -> char {
        match self {
            Self::A => 'A',
            Self::C => 'C',
            Self::G => 'G',
            Self::T => 'T',
        }
    }

    /// Watson-Crick complement.
    #[inline]
    #[must_use]
    pub const fn complement(self) -> Self {
        match self {
            Self::A => Self::T,
            Self::C => Self::G,
            Self::G => Self::C,
            Self::T => Self::A,
        }
    }

    /// Legacy `tag_dict` axis order: `A=0, T=1, C=2, G=3`.
    #[inline]
    pub(crate) const fn context_axis_index(self) -> u8 {
        match self {
            Self::A => 0,
            Self::T => 1,
            Self::C => 2,
            Self::G => 3,
        }
    }
}

impl fmt::Display for Base {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_char(self.as_char())
    }
}

/// Converted strand identity carried by BAM `XG` / `XR` tags.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Strand {
    /// Top (C-to-T conversion) strand.
    Ct,
    /// Bottom (G-to-A conversion) strand.
    Ga,
}

impl Strand {
    /// Parse `"CT"` or `"GA"`.
    #[inline]
    pub fn from_tag(tag: &str) -> Option<Self> {
        match tag {
            "CT" => Some(Self::Ct),
            "GA" => Some(Self::Ga),
            _ => None,
        }
    }

    /// Unconverted target base on this strand (`C` for `CT`, `G` for `GA`).
    #[inline]
    pub const fn conv_from(self) -> Base {
        match self {
            Self::Ct => Base::C,
            Self::Ga => Base::G,
        }
    }

    /// Converted base on this strand (`T` for `CT`, `A` for `GA`).
    #[inline]
    pub const fn conv_to(self) -> Base {
        match self {
            Self::Ct => Base::T,
            Self::Ga => Base::A,
        }
    }

    /// Opposite strand's unconverted target base (`G` for `CT`, `C` for `GA`).
    #[inline]
    pub const fn other_from(self) -> Base {
        match self {
            Self::Ct => Base::G,
            Self::Ga => Base::C,
        }
    }

    /// Opposite strand's converted base (`A` for `CT`, `T` for `GA`).
    #[inline]
    pub const fn other_to(self) -> Base {
        match self {
            Self::Ct => Base::A,
            Self::Ga => Base::T,
        }
    }

    /// Canonical string representation (`"CT"` or `"GA"`).
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Ct => "CT",
            Self::Ga => "GA",
        }
    }
}

impl fmt::Display for Strand {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Paired-end mate index (`R1` or `R2`).
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ReadNum {
    /// First segment in template.
    R1,
    /// Second segment in template.
    R2,
}

impl ReadNum {
    /// Opposite mate number.
    #[inline]
    #[must_use]
    pub const fn other(self) -> Self {
        match self {
            Self::R1 => Self::R2,
            Self::R2 => Self::R1,
        }
    }
}

/// Typed `Y`/`N` toggle replacing boolean CLI flags.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum YesNo {
    /// Enabled (`Y`).
    Yes,
    /// Disabled (`N`).
    No,
}

impl FromStr for YesNo {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "y" | "yes" | "true" | "1" => Ok(Self::Yes),
            "n" | "no" | "false" | "0" => Ok(Self::No),
            _ => Err(format!(
                "expected Y/N (or yes/no/true/false/1/0), got `{s}`"
            )),
        }
    }
}

impl fmt::Display for YesNo {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Yes => f.write_str("Y"),
            Self::No => f.write_str("N"),
        }
    }
}

/// Trinucleotide methylation context around a `C` (`CT`) or `G` (`GA`) site.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MethylContext {
    /// Valid `XCX` context index `0..16` corresponding to `A..P`.
    Context(u8),
    /// Flanking base is `N` or another non-ACGT IUPAC code (legacy `U`).
    UnknownN,
    /// Position lies at contig start/end so a flanking reference base is absent (legacy `.`).
    OutOfBounds,
}

impl MethylContext {
    /// Resolve trinucleotide context from optional flanking uppercase ASCII bases.
    #[inline]
    pub const fn from_flanks(left: Option<u8>, strand: Strand, right: Option<u8>) -> Self {
        let (Some(left_byte), Some(right_byte)) = (left, right) else {
            return Self::OutOfBounds;
        };
        let (Some(left_base), Some(right_base)) =
            (Base::from_ascii(left_byte), Base::from_ascii(right_byte))
        else {
            return Self::UnknownN;
        };
        let (eff_left, eff_right) = match strand {
            Strand::Ct => (left_base, right_base),
            Strand::Ga => (right_base.complement(), left_base.complement()),
        };
        Self::Context(eff_left.context_axis_index() * 4 + eff_right.context_axis_index())
    }
}

/// Methylation conversion state at a cytosine/guanine site.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MethylState {
    /// Unconverted (`C` on `CT` or `G` on `GA`, score `0`, uppercase context `A..P`).
    Unconverted,
    /// Converted (`T` on `CT` or `A` on `GA`, score `1`, lowercase context `a..p`).
    Converted,
}

impl MethylState {
    /// BED score character (`'0'` for unconverted, `'1'` for converted).
    #[inline]
    pub const fn score_char(self) -> char {
        match self {
            Self::Unconverted => '0',
            Self::Converted => '1',
        }
    }
}

/// 32-bin context counter in exact legacy order `AaBbCcDdEeFfGgHhIiJjKkLlMmNnOoPp`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct ContextCounts([u64; 32]);

impl ContextCounts {
    /// Construct an all-zero counter table.
    #[inline]
    pub const fn new() -> Self {
        Self([0; 32])
    }

    /// Increment the counter for `context_idx` (`0..16`) and `state`.
    #[inline]
    pub fn increment(&mut self, context_idx: u8, state: MethylState) {
        if context_idx < 16 {
            let offset = match state {
                MethylState::Unconverted => 0usize,
                MethylState::Converted => 1usize,
            };
            let idx = usize::from(context_idx) * 2 + offset;
            if let Some(slot) = self.0.get_mut(idx) {
                *slot = slot.saturating_add(1);
            }
        }
    }

    /// Add another counter table element-wise into `self`.
    #[inline]
    pub fn merge(&mut self, other: &Self) {
        for (dst, src) in self.0.iter_mut().zip(other.0.iter()) {
            *dst = dst.saturating_add(*src);
        }
    }

    /// Borrow the underlying 32 counts.
    #[inline]
    pub const fn as_slice(&self) -> &[u64; 32] {
        &self.0
    }

    /// Format the 32 counts as tab-separated integers with no trailing newline.
    pub fn format_tsv(&self) -> String {
        let mut out = String::with_capacity(128);
        for (idx, count) in self.0.iter().enumerate() {
            if idx > 0 {
                out.push('\t');
            }
            let _ = write!(out, "{count}");
        }
        out
    }
}

/// Variant reconciliation provenance tag.
///
/// Variant declaration order intentionally matches ASCII lexicographical order
/// of [`MutationTag::as_str`] so derived [`Ord`] on [`VariantCall`] matches
/// Python's `(pos, ref, alt, tag)` tuple sort order.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MutationTag {
    /// Ordinary substitution corroborated on both strands (`"duplex"`).
    Duplex,
    /// Ordinary substitution seen on one strand while the other strand disagreed (`"r2-disagree"`).
    R2Disagree,
    /// Conversion-ambiguous position corroborated as `T`/`T` or `A`/`A` (`"r3-agree"`).
    R3Agree,
    /// Conversion-ambiguous position with conflicting `T` vs `A` across strands (`"r3-conflict"`).
    R3Conflict,
    /// Non-ref `-> C`/`-> G` call corroborated by a converted opposite strand (`"r3-conv"`).
    R3Conv,
    /// Conversion-ambiguous call uncorroborated by a reference-matching opposite strand (`"r3-uncorrob"`).
    R3Uncorrob,
    /// Single-strand substitution or indel (`"simplex"`).
    Simplex,
}

impl MutationTag {
    /// Canonical BED wire label.
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Duplex => "duplex",
            Self::R2Disagree => "r2-disagree",
            Self::R3Agree => "r3-agree",
            Self::R3Conflict => "r3-conflict",
            Self::R3Conv => "r3-conv",
            Self::R3Uncorrob => "r3-uncorrob",
            Self::Simplex => "simplex",
        }
    }
}

impl fmt::Display for MutationTag {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Left-anchored indel observation in original BAM coordinates.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct IndelCall {
    /// 0-based anchor position on the reference.
    pub pos: u64,
    /// Reference allele starting at `pos`.
    pub ref_allele: String,
    /// Alternate allele starting at `pos`.
    pub alt_allele: String,
}

/// Tagged variant call formatted into post-reconciliation BED column 11.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct VariantCall {
    /// 0-based reference position.
    pub pos: u64,
    /// Reference allele.
    pub ref_allele: String,
    /// Alternate allele.
    pub alt_allele: String,
    /// Reconciliation provenance tag.
    pub tag: MutationTag,
}

/// Parsimoniously left-normalized variant key for truth VCF lookup.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct NormalizedVariant {
    /// 0-based left-normalized reference position.
    pub pos: u64,
    /// Uppercase parsimonious reference allele bytes.
    pub ref_allele: Box<[u8]>,
    /// Uppercase parsimonious alternate allele bytes.
    pub alt_allele: Box<[u8]>,
}

/// Trimmed genomic span and optional `cD` family size of a single mate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MateSpan {
    /// 0-based trimmed inclusive start coordinate.
    pub ref_start: u64,
    /// 0-based trimmed exclusive end coordinate.
    pub ref_end: u64,
    /// Optional consensus family size from BAM `cD` tag.
    pub family_size: Option<i64>,
}

/// Overlap-merged, filter-passing evidence for a single paired-end fragment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FragmentEvidence {
    /// BAM target id.
    pub tid: u32,
    /// Contig name.
    pub contig: String,
    /// Canonical trimmed fragment start (`min(read1.ref_start, read2.ref_start)`).
    pub frag_start: u64,
    /// Canonical trimmed fragment exclusive end (`max(read1.ref_end, read2.ref_end)`).
    pub frag_end: u64,
    /// Normalized query name (`/` replaced with `_`).
    pub read_name: String,
    /// Cell barcode extracted after `_CB:Z:`.
    pub barcode: String,
    /// Conversion strand from BAM `XG` tag.
    pub xg: Strand,
    /// Trimmed span of read 1.
    pub read1: MateSpan,
    /// Trimmed span of read 2.
    pub read2: MateSpan,
    /// Usable base observations keyed by 0-based genomic position: `(ref_if_acgt, called)`.
    pub calls_by_pos: BTreeMap<u64, (Option<Base>, Base)>,
    /// Genomic positions where `ref == C` and `called == T`.
    pub ct_pos: BTreeSet<u64>,
    /// Genomic positions where `ref == G` and `called == A`.
    pub ga_pos: BTreeSet<u64>,
    /// Deduplicated, sorted indels anchored inside either mate's trimmed span.
    pub indels: Vec<IndelCall>,
}

impl FragmentEvidence {
    /// Return `(left, right)` mates ordered by `ref_start` (`read1` wins ties).
    #[inline]
    pub const fn ordered_mates(&self) -> (MateSpan, MateSpan) {
        if self.read1.ref_start <= self.read2.ref_start {
            (self.read1, self.read2)
        } else {
            (self.read2, self.read1)
        }
    }
}

/// Single methylation observation relative to `frag_start`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MethylSite {
    /// Offset from `frag_start` (`pos - frag_start`).
    pub offset: u64,
    /// Unconverted (`0`) or converted (`1`) state.
    pub state: MethylState,
}

/// 10-column pre-reconciliation BED row (`--output-all`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BedRowPre {
    /// BAM target id for deterministic contig ordering.
    pub tid: u32,
    /// Contig name.
    pub contig: String,
    /// Canonical trimmed fragment start.
    pub frag_start: u64,
    /// Canonical trimmed fragment exclusive end.
    pub frag_end: u64,
    /// Normalized read name.
    pub read_name: String,
    /// Cell barcode.
    pub barcode: String,
    /// Cell prefix prepended to barcode in column 10.
    pub cell_prefix: String,
    /// Conversion strand.
    pub xg: Strand,
    /// Ordered methylation sites.
    pub sites: Vec<MethylSite>,
    /// Leftmost mate span.
    pub left_mate: MateSpan,
    /// Rightmost mate span.
    pub right_mate: MateSpan,
}

/// Deterministic global BED sort key borrowed from a row.
pub type BedSortKey<'a> = (
    u32,
    u64,
    u64,
    &'a str,
    Strand,
    &'a str,
    (u64, u64, u64, u64),
);

impl BedRowPre {
    /// Four-coordinate mate span tuple `(left_start, left_end, right_start, right_end)`.
    #[inline]
    pub const fn start_quad(&self) -> (u64, u64, u64, u64) {
        (
            self.left_mate.ref_start,
            self.left_mate.ref_end,
            self.right_mate.ref_start,
            self.right_mate.ref_end,
        )
    }

    /// Borrowed deterministic global sort key.
    #[inline]
    pub fn sort_key(&self) -> BedSortKey<'_> {
        (
            self.tid,
            self.frag_start,
            self.frag_end,
            self.barcode.as_str(),
            self.xg,
            self.read_name.as_str(),
            self.start_quad(),
        )
    }
}

/// 13-column post-reconciliation BED row (`--output`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BedRowPost {
    /// Shared 10-column core fields.
    pub pre: BedRowPre,
    /// Sorted mutations within `[frag_start, frag_end)`.
    pub mutations: Vec<VariantCall>,
    /// Uncovered 0-based positions within the union of the two trimmed mate spans.
    pub covered_gaps: Vec<u64>,
}

impl BedRowPost {
    /// Borrowed deterministic global sort key.
    #[inline]
    pub fn sort_key(&self) -> BedSortKey<'_> {
        self.pre.sort_key()
    }
}

/// Aggregate execution statistics returned by `run`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct ExtractReport {
    /// Unmasked pre-reconciliation 32-bin context counts.
    pub counts: ContextCounts,
    /// Number of owned reads whose mate could not be located.
    pub missing_mates: u64,
    /// Number of 10-column rows written to `--output-all`.
    pub pre_rows_written: u64,
    /// Number of 13-column rows written to `--output`.
    pub post_rows_written: u64,
}
