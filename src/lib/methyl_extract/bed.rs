//! Deterministic BED ordering and exact 10-column / 13-column serialization.

use std::fmt::Write as _;
use std::io::{self, Write};

use super::types::{BedRowPost, BedRowPre, FragmentEvidence, MethylSite};

/// Compute uncovered 0-based genomic positions within the union of a fragment's
/// two trimmed mate intervals.
pub fn compute_covered_gaps(frag: &FragmentEvidence) -> Vec<u64> {
    let (left, right) = frag.ordered_mates();
    let mut gaps = Vec::new();
    if right.ref_start <= left.ref_end {
        let merged_end = left.ref_end.max(right.ref_end);
        for pos in left.ref_start..merged_end {
            if !frag.calls_by_pos.contains_key(&pos) {
                gaps.push(pos);
            }
        }
    } else {
        for pos in left.ref_start..left.ref_end {
            if !frag.calls_by_pos.contains_key(&pos) {
                gaps.push(pos);
            }
        }
        for pos in right.ref_start..right.ref_end {
            if !frag.calls_by_pos.contains_key(&pos) {
                gaps.push(pos);
            }
        }
    }
    gaps
}

/// Build a 10-column pre-reconciliation BED row from a fragment and its sites.
pub fn build_pre_row(
    frag: &FragmentEvidence,
    sites: Vec<MethylSite>,
    cell_prefix: &str,
) -> BedRowPre {
    let (left_mate, right_mate) = frag.ordered_mates();
    BedRowPre {
        tid: frag.tid,
        contig: frag.contig.clone(),
        frag_start: frag.frag_start,
        frag_end: frag.frag_end,
        read_name: frag.read_name.clone(),
        barcode: frag.barcode.clone(),
        cell_prefix: cell_prefix.to_owned(),
        xg: frag.xg,
        sites,
        left_mate,
        right_mate,
    }
}

/// Sort pre-reconciliation BED rows deterministically.
pub fn sort_pre_rows(rows: &mut [BedRowPre]) {
    rows.sort_by(|a, b| a.sort_key().cmp(&b.sort_key()));
}

/// Sort post-reconciliation BED rows deterministically.
pub fn sort_post_rows(rows: &mut [BedRowPost]) {
    rows.sort_by(|a, b| a.sort_key().cmp(&b.sort_key()));
}

/// Format a 10-column pre-reconciliation BED row without trailing newline.
pub fn format_pre_row(row: &BedRowPre) -> String {
    let mut out = String::with_capacity(128);
    append_pre_columns(&mut out, row);
    out
}

/// Format a 13-column post-reconciliation BED row without trailing newline.
pub fn format_post_row(row: &BedRowPost) -> String {
    let mut out = String::with_capacity(192);
    append_pre_columns(&mut out, &row.pre);

    out.push('\t');
    let mut first_mut = true;
    for m in &row.mutations {
        if m.pos < row.pre.frag_start || m.pos >= row.pre.frag_end {
            continue;
        }
        if !first_mut {
            out.push(',');
        }
        first_mut = false;
        let _ = write!(out, "{}:{}>{}/{}", m.pos, m.ref_allele, m.alt_allele, m.tag);
    }

    out.push('\t');
    if row.covered_gaps.is_empty() {
        out.push('.');
    } else {
        for (idx, pos) in row.covered_gaps.iter().enumerate() {
            if idx > 0 {
                out.push(',');
            }
            let _ = write!(out, "{pos}");
        }
    }

    out.push('\t');
    write_family_size(&mut out, row.pre.left_mate.family_size);
    out.push(',');
    write_family_size(&mut out, row.pre.right_mate.family_size);

    out
}

/// Write a 10-column pre-reconciliation BED line terminated by `\n`.
///
/// # Errors
///
/// Returns any underlying I/O error from `writer`.
pub fn write_pre_row(writer: &mut impl Write, row: &BedRowPre) -> io::Result<()> {
    let line = format_pre_row(row);
    writer.write_all(line.as_bytes())?;
    writer.write_all(b"\n")
}

/// Write a 13-column post-reconciliation BED line terminated by `\n`.
///
/// # Errors
///
/// Returns any underlying I/O error from `writer`.
pub fn write_post_row(writer: &mut impl Write, row: &BedRowPost) -> io::Result<()> {
    let line = format_post_row(row);
    writer.write_all(line.as_bytes())?;
    writer.write_all(b"\n")
}

fn append_pre_columns(out: &mut String, row: &BedRowPre) {
    let _ = write!(
        out,
        "{}\t{}\t{}\t{}\t",
        row.contig, row.frag_start, row.frag_end, row.read_name
    );

    for (idx, site) in row.sites.iter().enumerate() {
        if idx > 0 {
            out.push(',');
        }
        let _ = write!(out, "{}", site.offset);
    }

    out.push('\t');
    for (idx, site) in row.sites.iter().enumerate() {
        if idx > 0 {
            out.push(',');
        }
        out.push(site.state.score_char());
    }

    let _ = write!(
        out,
        "\t{}\t{}\t{},{},{},{}\t{}_{}",
        row.xg,
        row.sites.len(),
        row.left_mate.ref_start,
        row.left_mate.ref_end,
        row.right_mate.ref_start,
        row.right_mate.ref_end,
        row.cell_prefix,
        row.barcode,
    );
}

fn write_family_size(out: &mut String, family_size: Option<i64>) {
    match family_size {
        Some(v) => {
            let _ = write!(out, "{v}");
        }
        None => out.push('.'),
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use super::*;
    use crate::methyl_extract::types::{
        Base, MateSpan, MethylState, MutationTag, Strand, VariantCall,
    };

    fn sample_fragment() -> FragmentEvidence {
        let mut calls = BTreeMap::new();
        for pos in [100u64, 101, 103, 120, 122] {
            calls.insert(pos, (Some(Base::C), Base::C));
        }
        FragmentEvidence {
            tid: 0,
            contig: "chr1".to_owned(),
            frag_start: 100,
            frag_end: 123,
            read_name: "r1_CB:Z:AAAC".to_owned(),
            barcode: "AAAC".to_owned(),
            xg: Strand::Ct,
            read1: MateSpan {
                ref_start: 120,
                ref_end: 123,
                family_size: None,
            },
            read2: MateSpan {
                ref_start: 100,
                ref_end: 104,
                family_size: Some(7),
            },
            calls_by_pos: calls,
            ct_pos: BTreeSet::new(),
            ga_pos: BTreeSet::new(),
            indels: Vec::new(),
        }
    }

    #[test]
    fn formats_10_and_13_column_bed_with_ordered_mates_gaps_and_mutation_only_rows() {
        let frag = sample_fragment();
        let gaps = compute_covered_gaps(&frag);
        assert_eq!(gaps, vec![102, 121]);

        let pre = build_pre_row(
            &frag,
            vec![
                MethylSite {
                    offset: 0,
                    state: MethylState::Unconverted,
                },
                MethylSite {
                    offset: 3,
                    state: MethylState::Converted,
                },
            ],
            "SAMPLE",
        );
        assert_eq!(
            format_pre_row(&pre),
            "chr1\t100\t123\tr1_CB:Z:AAAC\t0,3\t0,1\tCT\t2\t100,104,120,123\tSAMPLE_AAAC"
        );

        let post = BedRowPost {
            pre: BedRowPre {
                sites: Vec::new(),
                ..pre
            },
            mutations: vec![VariantCall {
                pos: 101,
                ref_allele: "A".to_owned(),
                alt_allele: "G".to_owned(),
                tag: MutationTag::Duplex,
            }],
            covered_gaps: gaps,
        };
        assert_eq!(
            format_post_row(&post),
            "chr1\t100\t123\tr1_CB:Z:AAAC\t\t\tCT\t0\t100,104,120,123\tSAMPLE_AAAC\t101:A>G/duplex\t102,121\t7,."
        );
    }

    #[test]
    fn sorts_deterministically_by_global_key() {
        let frag = sample_fragment();
        let mut rows = vec![
            BedRowPre {
                xg: Strand::Ga,
                ..build_pre_row(&frag, Vec::new(), "P")
            },
            BedRowPre {
                xg: Strand::Ct,
                ..build_pre_row(&frag, Vec::new(), "P")
            },
        ];
        sort_pre_rows(&mut rows);
        assert_eq!(rows[0].xg, Strand::Ct);
        assert_eq!(rows[1].xg, Strand::Ga);
    }
}
