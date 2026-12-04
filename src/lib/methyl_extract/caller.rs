//! Variant-before-methylation caller, R1/R2/R3 duplex reconciliation, and truth VCF gating.

use std::collections::BTreeSet;

use super::bed::{build_pre_row, compute_covered_gaps};
use super::types::{
    Base, BedRowPost, ContextCounts, FragmentEvidence, MethylContext, MethylSite, MethylState,
    MutationTag, NormalizedVariant, Strand, VariantCall,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DuplexPosOutcome {
    None,
    Shared {
        alt: Base,
        tag: MutationTag,
    },
    CtOnly {
        alt: Base,
        tag: MutationTag,
    },
    GaOnly {
        alt: Base,
        tag: MutationTag,
    },
    Conflict {
        ct_alt: Base,
        ga_alt: Base,
        tag: MutationTag,
    },
}

/// Resolve the trinucleotide methylation context around `pos` using FASTA flanking bases.
#[inline]
pub fn resolve_context(
    pos: u64,
    strand: Strand,
    ref_base_at: &impl Fn(u64) -> Option<u8>,
) -> MethylContext {
    let Some(left_pos) = pos.checked_sub(1) else {
        return MethylContext::OutOfBounds;
    };
    let Some(right_pos) = pos.checked_add(1) else {
        return MethylContext::OutOfBounds;
    };
    MethylContext::from_flanks(ref_base_at(left_pos), strand, ref_base_at(right_pos))
}

/// Call unmasked pre-reconciliation methylation sites and accumulate the 32-bin context counts.
pub fn call_raw_methylation(
    frag: &FragmentEvidence,
    ref_base_at: impl Fn(u64) -> Option<u8>,
) -> (Vec<MethylSite>, ContextCounts) {
    let conv_from = frag.xg.conv_from();
    let conv_to = frag.xg.conv_to();
    let mut sites = Vec::new();
    let mut counts = ContextCounts::new();

    for (&pos, &(ref_opt, called)) in &frag.calls_by_pos {
        let Some(ref_base) = ref_opt else {
            continue;
        };
        if ref_base != conv_from {
            continue;
        }
        let state = if called == conv_from {
            MethylState::Unconverted
        } else if called == conv_to {
            MethylState::Converted
        } else {
            continue;
        };
        if let MethylContext::Context(ctx_idx) = resolve_context(pos, frag.xg, &ref_base_at) {
            counts.increment(ctx_idx, state);
            sites.push(MethylSite {
                offset: pos - frag.frag_start,
                state,
            });
        }
    }

    (sites, counts)
}

/// Reconcile a duplex `(CT, GA)` fragment pair in variant-before-methylation order.
pub fn reconcile_duplex(
    frag_ct: &FragmentEvidence,
    frag_ga: &FragmentEvidence,
    ref_base_at: impl Fn(u64) -> Option<u8>,
    truth_lookup: Option<&dyn Fn(&NormalizedVariant) -> bool>,
    normalizer: &impl Fn(u64, &[u8], &[u8]) -> NormalizedVariant,
    cell_prefix: &str,
) -> Vec<BedRowPost> {
    let mut all_positions = BTreeSet::new();
    all_positions.extend(frag_ct.calls_by_pos.keys().copied());
    all_positions.extend(frag_ga.calls_by_pos.keys().copied());

    let mut ct_subs: Vec<(u64, Base, Base, MutationTag)> = Vec::new();
    let mut ga_subs: Vec<(u64, Base, Base, MutationTag)> = Vec::new();

    for pos in all_positions {
        let ct_entry = frag_ct.calls_by_pos.get(&pos).copied();
        let ga_entry = frag_ga.calls_by_pos.get(&pos).copied();

        match (ct_entry, ga_entry) {
            (Some((Some(ref_base), ct_called)), Some((Some(_), ga_called))) => {
                let outcome = classify_duplex_pos(ref_base, ct_called, ga_called);
                apply_duplex_outcome(
                    pos,
                    ref_base,
                    outcome,
                    truth_lookup,
                    normalizer,
                    &mut ct_subs,
                    &mut ga_subs,
                );
            }
            (Some((Some(ref_base), ct_called)), None)
                if ct_called != ref_base
                    && ct_called != Base::T
                    && sub_passes_truth(pos, ref_base, ct_called, truth_lookup, normalizer) =>
            {
                ct_subs.push((pos, ref_base, ct_called, MutationTag::Simplex));
            }
            (None, Some((Some(ref_base), ga_called)))
                if ga_called != ref_base
                    && ga_called != Base::A
                    && sub_passes_truth(pos, ref_base, ga_called, truth_lookup, normalizer) =>
            {
                ga_subs.push((pos, ref_base, ga_called, MutationTag::Simplex));
            }
            _ => {}
        }
    }

    let mut rows = Vec::with_capacity(2);
    if let Some(row_ct) = build_post_row(
        frag_ct,
        &ct_subs,
        &ref_base_at,
        truth_lookup,
        normalizer,
        cell_prefix,
    ) {
        rows.push(row_ct);
    }
    if let Some(row_ga) = build_post_row(
        frag_ga,
        &ga_subs,
        &ref_base_at,
        truth_lookup,
        normalizer,
        cell_prefix,
    ) {
        rows.push(row_ga);
    }
    rows
}

/// Reconcile an unpaired (simplex) fragment in variant-before-methylation order.
pub fn reconcile_simplex(
    frag: &FragmentEvidence,
    ref_base_at: impl Fn(u64) -> Option<u8>,
    truth_lookup: Option<&dyn Fn(&NormalizedVariant) -> bool>,
    normalizer: &impl Fn(u64, &[u8], &[u8]) -> NormalizedVariant,
    cell_prefix: &str,
) -> Option<BedRowPost> {
    let conv_to = frag.xg.conv_to();
    let mut subs: Vec<(u64, Base, Base, MutationTag)> = Vec::new();

    for (&pos, &(ref_opt, called)) in &frag.calls_by_pos {
        let Some(ref_base) = ref_opt else {
            continue;
        };
        if called != ref_base
            && called != conv_to
            && sub_passes_truth(pos, ref_base, called, truth_lookup, normalizer)
        {
            subs.push((pos, ref_base, called, MutationTag::Simplex));
        }
    }

    build_post_row(
        frag,
        &subs,
        &ref_base_at,
        truth_lookup,
        normalizer,
        cell_prefix,
    )
}

fn classify_duplex_pos(r: Base, ct: Base, ga: Base) -> DuplexPosOutcome {
    let enters_r3 = (ct == Base::T && r != Base::T)
        || (ga == Base::A && r != Base::A)
        || (ct == Base::G && ga == Base::A)
        || (ct == Base::T && ga == Base::C);

    if enters_r3 {
        match (r, ct, ga) {
            (_, Base::T, Base::T) => {
                return DuplexPosOutcome::Shared {
                    alt: Base::T,
                    tag: MutationTag::R3Agree,
                };
            }
            (_, Base::A, Base::A) => {
                return DuplexPosOutcome::Shared {
                    alt: Base::A,
                    tag: MutationTag::R3Agree,
                };
            }
            (Base::C, Base::T, Base::C) | (Base::G, Base::G, Base::A) => {
                return DuplexPosOutcome::None;
            }
            (Base::A | Base::G | Base::T, Base::T, Base::C) => {
                return DuplexPosOutcome::Shared {
                    alt: Base::C,
                    tag: MutationTag::R3Conv,
                };
            }
            (Base::C | Base::T | Base::A, Base::G, Base::A) => {
                return DuplexPosOutcome::Shared {
                    alt: Base::G,
                    tag: MutationTag::R3Conv,
                };
            }
            (Base::C | Base::G, Base::T, Base::A) => {
                return DuplexPosOutcome::Conflict {
                    ct_alt: Base::T,
                    ga_alt: Base::A,
                    tag: MutationTag::R3Conflict,
                };
            }
            (Base::A | Base::G, Base::T, g) if g == r => {
                return DuplexPosOutcome::CtOnly {
                    alt: Base::T,
                    tag: MutationTag::R3Uncorrob,
                };
            }
            (Base::C | Base::T, c, Base::A) if c == r => {
                return DuplexPosOutcome::GaOnly {
                    alt: Base::A,
                    tag: MutationTag::R3Uncorrob,
                };
            }
            _ => {}
        }
    }

    let ct_sub = (ct != r && ct != Base::T).then_some(ct);
    let ga_sub = (ga != r && ga != Base::A).then_some(ga);
    match (ct_sub, ga_sub) {
        (Some(c), Some(g)) if c == g => DuplexPosOutcome::Shared {
            alt: c,
            tag: MutationTag::Duplex,
        },
        (Some(c), Some(g)) => DuplexPosOutcome::Conflict {
            ct_alt: c,
            ga_alt: g,
            tag: MutationTag::R2Disagree,
        },
        (Some(c), None) => DuplexPosOutcome::CtOnly {
            alt: c,
            tag: MutationTag::R2Disagree,
        },
        (None, Some(g)) => DuplexPosOutcome::GaOnly {
            alt: g,
            tag: MutationTag::R2Disagree,
        },
        (None, None) => DuplexPosOutcome::None,
    }
}

fn apply_duplex_outcome(
    pos: u64,
    ref_base: Base,
    outcome: DuplexPosOutcome,
    truth_lookup: Option<&dyn Fn(&NormalizedVariant) -> bool>,
    normalizer: &impl Fn(u64, &[u8], &[u8]) -> NormalizedVariant,
    ct_subs: &mut Vec<(u64, Base, Base, MutationTag)>,
    ga_subs: &mut Vec<(u64, Base, Base, MutationTag)>,
) {
    match outcome {
        DuplexPosOutcome::None => {}
        DuplexPosOutcome::Shared { alt, tag } => {
            if sub_passes_truth(pos, ref_base, alt, truth_lookup, normalizer) {
                ct_subs.push((pos, ref_base, alt, tag));
                ga_subs.push((pos, ref_base, alt, tag));
            }
        }
        DuplexPosOutcome::CtOnly { alt, tag } => {
            if sub_passes_truth(pos, ref_base, alt, truth_lookup, normalizer) {
                ct_subs.push((pos, ref_base, alt, tag));
            }
        }
        DuplexPosOutcome::GaOnly { alt, tag } => {
            if sub_passes_truth(pos, ref_base, alt, truth_lookup, normalizer) {
                ga_subs.push((pos, ref_base, alt, tag));
            }
        }
        DuplexPosOutcome::Conflict {
            ct_alt,
            ga_alt,
            tag,
        } => {
            let Some(lookup) = truth_lookup else {
                ct_subs.push((pos, ref_base, ct_alt, tag));
                ga_subs.push((pos, ref_base, ga_alt, tag));
                return;
            };
            let ct_ok = lookup(&normalizer(
                pos,
                &[ref_base.to_ascii()],
                &[ct_alt.to_ascii()],
            ));
            let ga_ok = lookup(&normalizer(
                pos,
                &[ref_base.to_ascii()],
                &[ga_alt.to_ascii()],
            ));
            match (ct_ok, ga_ok) {
                (true, false) => {
                    // Sole truth match resolves the conflict on both rows.
                    ct_subs.push((pos, ref_base, ct_alt, tag));
                    ga_subs.push((pos, ref_base, ct_alt, tag));
                }
                (false, true) => {
                    ct_subs.push((pos, ref_base, ga_alt, tag));
                    ga_subs.push((pos, ref_base, ga_alt, tag));
                }
                (true, true) => {
                    ct_subs.push((pos, ref_base, ct_alt, tag));
                    ga_subs.push((pos, ref_base, ga_alt, tag));
                }
                (false, false) => {}
            }
        }
    }
}

fn sub_passes_truth(
    pos: u64,
    ref_base: Base,
    alt_base: Base,
    truth_lookup: Option<&dyn Fn(&NormalizedVariant) -> bool>,
    normalizer: &impl Fn(u64, &[u8], &[u8]) -> NormalizedVariant,
) -> bool {
    truth_lookup.is_none_or(|lookup| {
        lookup(&normalizer(
            pos,
            &[ref_base.to_ascii()],
            &[alt_base.to_ascii()],
        ))
    })
}

fn build_post_row(
    frag: &FragmentEvidence,
    surviving_subs: &[(u64, Base, Base, MutationTag)],
    ref_base_at: &impl Fn(u64) -> Option<u8>,
    truth_lookup: Option<&dyn Fn(&NormalizedVariant) -> bool>,
    normalizer: &impl Fn(u64, &[u8], &[u8]) -> NormalizedVariant,
    cell_prefix: &str,
) -> Option<BedRowPost> {
    let sites = call_post_methylation(frag, surviving_subs, ref_base_at);

    let mut mutations: Vec<VariantCall> = surviving_subs
        .iter()
        .filter(|&&(pos, _, _, _)| frag.frag_start <= pos && pos < frag.frag_end)
        .map(|&(pos, ref_base, alt_base, tag)| VariantCall {
            pos,
            ref_allele: ref_base.to_string(),
            alt_allele: alt_base.to_string(),
            tag,
        })
        .collect();

    for indel in &frag.indels {
        if indel.pos < frag.frag_start || indel.pos >= frag.frag_end {
            continue;
        }
        let passes = truth_lookup.is_none_or(|lookup| {
            lookup(&normalizer(
                indel.pos,
                indel.ref_allele.as_bytes(),
                indel.alt_allele.as_bytes(),
            ))
        });
        if passes {
            mutations.push(VariantCall {
                pos: indel.pos,
                ref_allele: indel.ref_allele.clone(),
                alt_allele: indel.alt_allele.clone(),
                tag: MutationTag::Simplex,
            });
        }
    }

    mutations.sort();
    mutations.dedup();

    if sites.is_empty() && mutations.is_empty() {
        return None;
    }

    let pre = build_pre_row(frag, sites, cell_prefix);
    let covered_gaps = compute_covered_gaps(frag);
    Some(BedRowPost {
        pre,
        mutations,
        covered_gaps,
    })
}

fn call_post_methylation(
    frag: &FragmentEvidence,
    surviving_subs: &[(u64, Base, Base, MutationTag)],
    ref_base_at: &impl Fn(u64) -> Option<u8>,
) -> Vec<MethylSite> {
    let conv_from = frag.xg.conv_from();
    let conv_to = frag.xg.conv_to();

    let mut masked_pos = BTreeSet::new();
    let mut mutant_conv_from = BTreeSet::new();
    for &(pos, ref_base, alt_base, tag) in surviving_subs {
        if tag == MutationTag::R3Agree && ref_base == conv_from && alt_base == conv_to {
            masked_pos.insert(pos);
        }
        if ref_base != conv_from && alt_base == conv_from {
            mutant_conv_from.insert(pos);
        }
    }

    let mut sites = Vec::new();
    for (&pos, &(ref_opt, called)) in &frag.calls_by_pos {
        let Some(ref_base) = ref_opt else {
            continue;
        };
        if masked_pos.contains(&pos) {
            continue;
        }
        if ref_base != conv_from && !mutant_conv_from.contains(&pos) {
            continue;
        }
        let state = if called == conv_from {
            MethylState::Unconverted
        } else if called == conv_to {
            MethylState::Converted
        } else {
            continue;
        };
        if let MethylContext::Context(_) = resolve_context(pos, frag.xg, ref_base_at) {
            sites.push(MethylSite {
                offset: pos - frag.frag_start,
                state,
            });
        }
    }

    sites
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet, HashSet};

    use super::*;
    use crate::methyl_extract::truth::normalize_variant;
    use crate::methyl_extract::types::{IndelCall, MateSpan};

    fn make_frag(
        xg: Strand,
        calls: &[(u64, Base, Base)],
        indels: Vec<IndelCall>,
        start: u64,
        end: u64,
    ) -> FragmentEvidence {
        let mut calls_by_pos = BTreeMap::new();
        let mut ct_pos = BTreeSet::new();
        let mut ga_pos = BTreeSet::new();
        for &(pos, r, c) in calls {
            calls_by_pos.insert(pos, (Some(r), c));
            if r == Base::C && c == Base::T {
                ct_pos.insert(pos);
            } else if r == Base::G && c == Base::A {
                ga_pos.insert(pos);
            }
        }
        FragmentEvidence {
            tid: 0,
            contig: "chr1".to_owned(),
            frag_start: start,
            frag_end: end,
            read_name: format!("r_{xg}_CB:Z:BC1"),
            barcode: "BC1".to_owned(),
            xg,
            read1: MateSpan {
                ref_start: start,
                ref_end: end,
                family_size: Some(2),
            },
            read2: MateSpan {
                ref_start: start,
                ref_end: end,
                family_size: Some(2),
            },
            calls_by_pos,
            ct_pos,
            ga_pos,
            indels,
        }
    }

    type ExpectedMut = Option<(Base, MutationTag)>;

    #[derive(Clone, Copy)]
    struct DuplexMatrixRow {
        ref_base: Base,
        ct: Base,
        ga: Base,
        ct_mut: ExpectedMut,
        ga_mut: ExpectedMut,
        ct_methyl_unfiltered: Option<MethylState>,
        ga_methyl_unfiltered: Option<MethylState>,
    }

    #[derive(Debug, Clone, Copy)]
    enum TruthRegime {
        None,
        Empty,
        OnlyCtAlt,
        OnlyGaAlt,
        BothAlts,
    }

    const DUPLEX_64_MATRIX: [DuplexMatrixRow; 64] = {
        use Base::{A, C, G, T};
        use MethylState::{Converted as Conv, Unconverted as Unconv};
        use MutationTag::{Duplex, R2Disagree as R2, R3Agree, R3Conflict, R3Conv, R3Uncorrob};

        const fn row(
            ref_base: Base,
            ct: Base,
            ga: Base,
            ct_mut: Option<(Base, MutationTag)>,
            ga_mut: Option<(Base, MutationTag)>,
            ct_methyl_unfiltered: Option<MethylState>,
            ga_methyl_unfiltered: Option<MethylState>,
        ) -> DuplexMatrixRow {
            DuplexMatrixRow {
                ref_base,
                ct,
                ga,
                ct_mut,
                ga_mut,
                ct_methyl_unfiltered,
                ga_methyl_unfiltered,
            }
        }

        [
            // ref = A
            row(A, A, A, None, None, None, None),
            row(A, A, C, None, Some((C, R2)), None, None),
            row(A, A, G, None, Some((G, R2)), None, Some(Unconv)),
            row(A, A, T, None, Some((T, R2)), None, None),
            row(A, C, A, Some((C, R2)), None, Some(Unconv), None),
            row(
                A,
                C,
                C,
                Some((C, Duplex)),
                Some((C, Duplex)),
                Some(Unconv),
                None,
            ),
            row(
                A,
                C,
                G,
                Some((C, R2)),
                Some((G, R2)),
                Some(Unconv),
                Some(Unconv),
            ),
            row(A, C, T, Some((C, R2)), Some((T, R2)), Some(Unconv), None),
            row(
                A,
                G,
                A,
                Some((G, R3Conv)),
                Some((G, R3Conv)),
                None,
                Some(Conv),
            ),
            row(A, G, C, Some((G, R2)), Some((C, R2)), None, None),
            row(
                A,
                G,
                G,
                Some((G, Duplex)),
                Some((G, Duplex)),
                None,
                Some(Unconv),
            ),
            row(A, G, T, Some((G, R2)), Some((T, R2)), None, None),
            row(A, T, A, Some((T, R3Uncorrob)), None, None, None),
            row(
                A,
                T,
                C,
                Some((C, R3Conv)),
                Some((C, R3Conv)),
                Some(Conv),
                None,
            ),
            row(A, T, G, None, Some((G, R2)), None, Some(Unconv)),
            row(A, T, T, Some((T, R3Agree)), Some((T, R3Agree)), None, None),
            // ref = C
            row(C, A, A, Some((A, R3Agree)), Some((A, R3Agree)), None, None),
            row(C, A, C, Some((A, R2)), None, None, None),
            row(C, A, G, Some((A, R2)), Some((G, R2)), None, Some(Unconv)),
            row(C, A, T, Some((A, R2)), Some((T, R2)), None, None),
            row(C, C, A, None, Some((A, R3Uncorrob)), Some(Unconv), None),
            row(C, C, C, None, None, Some(Unconv), None),
            row(C, C, G, None, Some((G, R2)), Some(Unconv), Some(Unconv)),
            row(C, C, T, None, Some((T, R2)), Some(Unconv), None),
            row(
                C,
                G,
                A,
                Some((G, R3Conv)),
                Some((G, R3Conv)),
                None,
                Some(Conv),
            ),
            row(C, G, C, Some((G, R2)), None, None, None),
            row(
                C,
                G,
                G,
                Some((G, Duplex)),
                Some((G, Duplex)),
                None,
                Some(Unconv),
            ),
            row(C, G, T, Some((G, R2)), Some((T, R2)), None, None),
            row(
                C,
                T,
                A,
                Some((T, R3Conflict)),
                Some((A, R3Conflict)),
                Some(Conv),
                None,
            ),
            row(C, T, C, None, None, Some(Conv), None),
            row(C, T, G, None, Some((G, R2)), Some(Conv), Some(Unconv)),
            row(C, T, T, Some((T, R3Agree)), Some((T, R3Agree)), None, None),
            // ref = G
            row(G, A, A, Some((A, R3Agree)), Some((A, R3Agree)), None, None),
            row(G, A, C, Some((A, R2)), Some((C, R2)), None, None),
            row(G, A, G, Some((A, R2)), None, None, Some(Unconv)),
            row(G, A, T, Some((A, R2)), Some((T, R2)), None, None),
            row(G, C, A, Some((C, R2)), None, Some(Unconv), Some(Conv)),
            row(
                G,
                C,
                C,
                Some((C, Duplex)),
                Some((C, Duplex)),
                Some(Unconv),
                None,
            ),
            row(G, C, G, Some((C, R2)), None, Some(Unconv), Some(Unconv)),
            row(G, C, T, Some((C, R2)), Some((T, R2)), Some(Unconv), None),
            row(G, G, A, None, None, None, Some(Conv)),
            row(G, G, C, None, Some((C, R2)), None, None),
            row(G, G, G, None, None, None, Some(Unconv)),
            row(G, G, T, None, Some((T, R2)), None, None),
            row(
                G,
                T,
                A,
                Some((T, R3Conflict)),
                Some((A, R3Conflict)),
                None,
                Some(Conv),
            ),
            row(
                G,
                T,
                C,
                Some((C, R3Conv)),
                Some((C, R3Conv)),
                Some(Conv),
                None,
            ),
            row(G, T, G, Some((T, R3Uncorrob)), None, None, Some(Unconv)),
            row(G, T, T, Some((T, R3Agree)), Some((T, R3Agree)), None, None),
            // ref = T
            row(T, A, A, Some((A, R3Agree)), Some((A, R3Agree)), None, None),
            row(T, A, C, Some((A, R2)), Some((C, R2)), None, None),
            row(T, A, G, Some((A, R2)), Some((G, R2)), None, Some(Unconv)),
            row(T, A, T, Some((A, R2)), None, None, None),
            row(T, C, A, Some((C, R2)), None, Some(Unconv), None),
            row(
                T,
                C,
                C,
                Some((C, Duplex)),
                Some((C, Duplex)),
                Some(Unconv),
                None,
            ),
            row(
                T,
                C,
                G,
                Some((C, R2)),
                Some((G, R2)),
                Some(Unconv),
                Some(Unconv),
            ),
            row(T, C, T, Some((C, R2)), None, Some(Unconv), None),
            row(
                T,
                G,
                A,
                Some((G, R3Conv)),
                Some((G, R3Conv)),
                None,
                Some(Conv),
            ),
            row(T, G, C, Some((G, R2)), Some((C, R2)), None, None),
            row(
                T,
                G,
                G,
                Some((G, Duplex)),
                Some((G, Duplex)),
                None,
                Some(Unconv),
            ),
            row(T, G, T, Some((G, R2)), None, None, None),
            row(T, T, A, None, Some((A, R3Uncorrob)), None, None),
            row(
                T,
                T,
                C,
                Some((C, R3Conv)),
                Some((C, R3Conv)),
                Some(Conv),
                None,
            ),
            row(T, T, G, None, Some((G, R2)), None, Some(Unconv)),
            row(T, T, T, None, None, None, None),
        ]
    };

    fn expected_methyl_for_strand(
        strand: Strand,
        ref_base: Base,
        observed: Base,
        surviving_mut: Option<(Base, MutationTag)>,
    ) -> Option<MethylState> {
        let conv_from = strand.conv_from();
        let conv_to = strand.conv_to();
        if ref_base == conv_from {
            if surviving_mut == Some((conv_to, MutationTag::R3Agree)) {
                return None;
            }
            if observed == conv_from {
                Some(MethylState::Unconverted)
            } else if observed == conv_to {
                Some(MethylState::Converted)
            } else {
                None
            }
        } else if matches!(surviving_mut, Some((alt, _)) if alt == conv_from) {
            if observed == conv_from {
                Some(MethylState::Unconverted)
            } else if observed == conv_to {
                Some(MethylState::Converted)
            } else {
                None
            }
        } else {
            None
        }
    }

    fn expected_muts_for_regime(
        cell: DuplexMatrixRow,
        regime: TruthRegime,
    ) -> (ExpectedMut, ExpectedMut) {
        let is_conflict = matches!(
            (cell.ct_mut, cell.ga_mut),
            (Some((c_alt, _)), Some((g_alt, _))) if c_alt != g_alt
        );
        match regime {
            TruthRegime::None | TruthRegime::BothAlts => (cell.ct_mut, cell.ga_mut),
            TruthRegime::Empty => (None, None),
            TruthRegime::OnlyCtAlt => match cell.ct_mut {
                None => (None, None),
                Some((c_alt, c_tag)) if is_conflict => (Some((c_alt, c_tag)), Some((c_alt, c_tag))),
                Some((c_alt, c_tag)) => {
                    let ga_kept = cell.ga_mut.filter(|&(g_alt, _)| g_alt == c_alt);
                    (Some((c_alt, c_tag)), ga_kept)
                }
            },
            TruthRegime::OnlyGaAlt => match cell.ga_mut {
                None => (None, None),
                Some((g_alt, g_tag)) if is_conflict => (Some((g_alt, g_tag)), Some((g_alt, g_tag))),
                Some((g_alt, g_tag)) => {
                    let ct_kept = cell.ct_mut.filter(|&(c_alt, _)| c_alt == g_alt);
                    (ct_kept, Some((g_alt, g_tag)))
                }
            },
        }
    }

    fn assert_strand_outcome(
        rows: &[BedRowPost],
        strand: Strand,
        cell: DuplexMatrixRow,
        regime: TruthRegime,
        exp_mut: ExpectedMut,
        exp_meth: Option<MethylState>,
    ) -> usize {
        let row_opt = rows.iter().find(|r| r.pre.xg == strand);
        if exp_mut.is_none() && exp_meth.is_none() {
            assert!(
                row_opt.is_none(),
                "unexpected {strand} row for ({:?}, {:?}, {:?}) regime {regime:?}",
                cell.ref_base,
                cell.ct,
                cell.ga
            );
            return 0;
        }
        let row = row_opt.unwrap_or_else(|| {
            panic!(
                "missing {strand} row for ({:?}, {:?}, {:?}) regime {regime:?}",
                cell.ref_base, cell.ct, cell.ga
            )
        });
        let exp_muts: Vec<VariantCall> = exp_mut
            .map(|(alt, tag)| VariantCall {
                pos: 1,
                ref_allele: cell.ref_base.to_string(),
                alt_allele: alt.to_string(),
                tag,
            })
            .into_iter()
            .collect();
        let exp_sites: Vec<MethylSite> = exp_meth
            .map(|state| MethylSite { offset: 0, state })
            .into_iter()
            .collect();
        assert_eq!(
            row.mutations, exp_muts,
            "{strand} mutations mismatch for ({:?}, {:?}, {:?}) regime {regime:?}",
            cell.ref_base, cell.ct, cell.ga
        );
        assert_eq!(
            row.pre.sites, exp_sites,
            "{strand} sites mismatch for ({:?}, {:?}, {:?}) regime {regime:?}",
            cell.ref_base, cell.ct, cell.ga
        );
        1
    }

    fn build_regime_truth_set(
        cell: DuplexMatrixRow,
        regime: TruthRegime,
        norm: &impl Fn(u64, &[u8], &[u8]) -> NormalizedVariant,
    ) -> HashSet<NormalizedVariant> {
        let mut truth_set = HashSet::new();
        let rb = [cell.ref_base.to_ascii()];
        match regime {
            TruthRegime::None | TruthRegime::Empty => {}
            TruthRegime::OnlyCtAlt => {
                if let Some((alt, _)) = cell.ct_mut {
                    truth_set.insert(norm(1, &rb, &[alt.to_ascii()]));
                }
            }
            TruthRegime::OnlyGaAlt => {
                if let Some((alt, _)) = cell.ga_mut {
                    truth_set.insert(norm(1, &rb, &[alt.to_ascii()]));
                }
            }
            TruthRegime::BothAlts => {
                if let Some((alt, _)) = cell.ct_mut {
                    truth_set.insert(norm(1, &rb, &[alt.to_ascii()]));
                }
                if let Some((alt, _)) = cell.ga_mut {
                    truth_set.insert(norm(1, &rb, &[alt.to_ascii()]));
                }
            }
        }
        truth_set
    }

    #[test]
    fn full_64_cell_strand_pair_and_truth_reconciliation_matrix() {
        let seen: HashSet<(Base, Base, Base)> = DUPLEX_64_MATRIX
            .iter()
            .map(|c| (c.ref_base, c.ct, c.ga))
            .collect();
        assert_eq!(
            seen.len(),
            64,
            "matrix must cover all 64 unique (ref, ct, ga) triples"
        );

        let regimes = [
            TruthRegime::None,
            TruthRegime::Empty,
            TruthRegime::OnlyCtAlt,
            TruthRegime::OnlyGaAlt,
            TruthRegime::BothAlts,
        ];

        for cell in DUPLEX_64_MATRIX {
            let reference = [b'A', cell.ref_base.to_ascii(), b'A'];
            let ref_fn = |p: u64| {
                usize::try_from(p)
                    .ok()
                    .and_then(|i| reference.get(i).copied())
            };
            let norm = |p: u64, r: &[u8], a: &[u8]| normalize_variant(p, r, a, ref_fn);

            assert_eq!(
                expected_methyl_for_strand(Strand::Ct, cell.ref_base, cell.ct, cell.ct_mut),
                cell.ct_methyl_unfiltered,
                "declarative table CT methyl self-check failed for ({:?}, {:?}, {:?})",
                cell.ref_base,
                cell.ct,
                cell.ga
            );
            assert_eq!(
                expected_methyl_for_strand(Strand::Ga, cell.ref_base, cell.ga, cell.ga_mut),
                cell.ga_methyl_unfiltered,
                "declarative table GA methyl self-check failed for ({:?}, {:?}, {:?})",
                cell.ref_base,
                cell.ct,
                cell.ga
            );

            let ct_frag = make_frag(Strand::Ct, &[(1, cell.ref_base, cell.ct)], Vec::new(), 1, 2);
            let ga_frag = make_frag(Strand::Ga, &[(1, cell.ref_base, cell.ga)], Vec::new(), 1, 2);

            for regime in regimes {
                let truth_set = build_regime_truth_set(cell, regime, &norm);
                let lookup = |v: &NormalizedVariant| truth_set.contains(v);
                let truth_arg: Option<&dyn Fn(&NormalizedVariant) -> bool> = match regime {
                    TruthRegime::None => None,
                    _ => Some(&lookup),
                };

                let rows = reconcile_duplex(&ct_frag, &ga_frag, ref_fn, truth_arg, &norm, "P");
                let (exp_ct_mut, exp_ga_mut) = expected_muts_for_regime(cell, regime);
                let exp_ct_meth =
                    expected_methyl_for_strand(Strand::Ct, cell.ref_base, cell.ct, exp_ct_mut);
                let exp_ga_meth =
                    expected_methyl_for_strand(Strand::Ga, cell.ref_base, cell.ga, exp_ga_mut);

                let exp_rows =
                    assert_strand_outcome(&rows, Strand::Ct, cell, regime, exp_ct_mut, exp_ct_meth)
                        + assert_strand_outcome(
                            &rows,
                            Strand::Ga,
                            cell,
                            regime,
                            exp_ga_mut,
                            exp_ga_meth,
                        );
                assert_eq!(
                    rows.len(),
                    exp_rows,
                    "row count mismatch for ({:?}, {:?}, {:?}) regime {regime:?}",
                    cell.ref_base,
                    cell.ct,
                    cell.ga
                );
            }
        }
    }

    fn assert_single_strand_case(
        covered_strand: Strand,
        ref_base: Base,
        called: Base,
        rows_unfiltered: &[BedRowPost],
        rows_empty_truth: &[BedRowPost],
    ) {
        let uncovered = match covered_strand {
            Strand::Ct => Strand::Ga,
            Strand::Ga => Strand::Ct,
        };
        assert!(
            rows_unfiltered.iter().all(|row| row.pre.xg != uncovered),
            "uncovered {uncovered} strand must never emit a row for {covered_strand}-only ({ref_base:?}, {called:?})"
        );
        let conv_to = covered_strand.conv_to();
        let exp_mut =
            (called != ref_base && called != conv_to).then_some((called, MutationTag::Simplex));
        let exp_meth = expected_methyl_for_strand(covered_strand, ref_base, called, exp_mut);
        let row_opt = rows_unfiltered
            .iter()
            .find(|row| row.pre.xg == covered_strand);

        if exp_mut.is_some() || exp_meth.is_some() {
            let row = row_opt.expect("expected covered strand row");
            let exp_muts: Vec<VariantCall> = exp_mut
                .map(|(alt, tag)| VariantCall {
                    pos: 1,
                    ref_allele: ref_base.to_string(),
                    alt_allele: alt.to_string(),
                    tag,
                })
                .into_iter()
                .collect();
            let exp_sites: Vec<MethylSite> = exp_meth
                .map(|state| MethylSite { offset: 0, state })
                .into_iter()
                .collect();
            assert_eq!(
                row.mutations, exp_muts,
                "{covered_strand}-only mutations for ({ref_base:?}, {called:?})"
            );
            assert_eq!(
                row.pre.sites, exp_sites,
                "{covered_strand}-only sites for ({ref_base:?}, {called:?})"
            );
        } else {
            assert!(
                row_opt.is_none(),
                "expected no {covered_strand} row for ({ref_base:?}, {called:?})"
            );
        }

        let exp_meth_empty = expected_methyl_for_strand(covered_strand, ref_base, called, None);
        if let Some(state) = exp_meth_empty {
            assert_eq!(rows_empty_truth.len(), 1);
            assert!(rows_empty_truth[0].mutations.is_empty());
            assert_eq!(
                rows_empty_truth[0].pre.sites,
                vec![MethylSite { offset: 0, state }]
            );
        } else {
            assert!(rows_empty_truth.is_empty());
        }
    }

    #[test]
    fn single_strand_coverage_inside_duplex_pair_all_16_combinations() {
        let bases = [Base::A, Base::C, Base::G, Base::T];
        let empty = HashSet::<NormalizedVariant>::new();
        let empty_lookup = |v: &NormalizedVariant| empty.contains(v);

        for r in bases {
            let reference = [b'A', r.to_ascii(), b'A'];
            let ref_fn = |p: u64| {
                usize::try_from(p)
                    .ok()
                    .and_then(|i| reference.get(i).copied())
            };
            let norm = |p: u64, rb: &[u8], ab: &[u8]| normalize_variant(p, rb, ab, ref_fn);

            for called in bases {
                let ct_only = make_frag(Strand::Ct, &[(1, r, called)], Vec::new(), 1, 2);
                let ga_gap = make_frag(Strand::Ga, &[], Vec::new(), 1, 2);
                let rows_ct = reconcile_duplex(&ct_only, &ga_gap, ref_fn, None, &norm, "P");
                let rows_ct_empty =
                    reconcile_duplex(&ct_only, &ga_gap, ref_fn, Some(&empty_lookup), &norm, "P");
                assert_single_strand_case(Strand::Ct, r, called, &rows_ct, &rows_ct_empty);

                let ct_gap = make_frag(Strand::Ct, &[], Vec::new(), 1, 2);
                let ga_only = make_frag(Strand::Ga, &[(1, r, called)], Vec::new(), 1, 2);
                let rows_ga = reconcile_duplex(&ct_gap, &ga_only, ref_fn, None, &norm, "P");
                let rows_ga_empty =
                    reconcile_duplex(&ct_gap, &ga_only, ref_fn, Some(&empty_lookup), &norm, "P");
                assert_single_strand_case(Strand::Ga, r, called, &rows_ga, &rows_ga_empty);
            }
        }
    }

    #[test]
    fn all_16_xcx_contexts_increment_exact_legacy_32_bins() {
        const CONTEXT_TABLE: [(&[u8; 3], &[u8; 3], usize); 16] = [
            (b"ACA", b"TGT", 0),
            (b"ACT", b"AGT", 1),
            (b"ACC", b"GGT", 2),
            (b"ACG", b"CGT", 3),
            (b"TCA", b"TGA", 4),
            (b"TCT", b"AGA", 5),
            (b"TCC", b"GGA", 6),
            (b"TCG", b"CGA", 7),
            (b"CCA", b"TGG", 8),
            (b"CCT", b"AGG", 9),
            (b"CCC", b"GGG", 10),
            (b"CCG", b"CGG", 11),
            (b"GCA", b"TGC", 12),
            (b"GCT", b"AGC", 13),
            (b"GCC", b"GGC", 14),
            (b"GCG", b"CGC", 15),
        ];

        for &(ct_tri, ga_tri, ctx_idx) in &CONTEXT_TABLE {
            let ct_ref = |p: u64| usize::try_from(p).ok().and_then(|i| ct_tri.get(i).copied());
            let ga_ref = |p: u64| usize::try_from(p).ok().and_then(|i| ga_tri.get(i).copied());

            for (called, state, bin_offset) in [
                (Base::C, MethylState::Unconverted, 0usize),
                (Base::T, MethylState::Converted, 1usize),
            ] {
                let frag = make_frag(Strand::Ct, &[(1, Base::C, called)], Vec::new(), 1, 2);
                let (sites, counts) = call_raw_methylation(&frag, ct_ref);
                assert_eq!(sites, vec![MethylSite { offset: 0, state }]);
                let mut expected = [0u64; 32];
                expected[ctx_idx * 2 + bin_offset] = 1;
                assert_eq!(
                    counts.as_slice(),
                    &expected,
                    "CT context {:?} ({state:?}) must increment bin {}",
                    std::str::from_utf8(ct_tri),
                    ctx_idx * 2 + bin_offset
                );
            }

            for (called, state, bin_offset) in [
                (Base::G, MethylState::Unconverted, 0usize),
                (Base::A, MethylState::Converted, 1usize),
            ] {
                let frag = make_frag(Strand::Ga, &[(1, Base::G, called)], Vec::new(), 1, 2);
                let (sites, counts) = call_raw_methylation(&frag, ga_ref);
                assert_eq!(sites, vec![MethylSite { offset: 0, state }]);
                let mut expected = [0u64; 32];
                expected[ctx_idx * 2 + bin_offset] = 1;
                assert_eq!(
                    counts.as_slice(),
                    &expected,
                    "GA context {:?} ({state:?}) must increment bin {}",
                    std::str::from_utf8(ga_tri),
                    ctx_idx * 2 + bin_offset
                );
            }
        }
    }

    #[test]
    fn n_flank_and_contig_edges_excluded_from_sites_and_counts() {
        for bad_ref in [b"NCA".as_slice(), b"ACN".as_slice(), b"NGN".as_slice()] {
            let rfn = |p: u64| {
                usize::try_from(p)
                    .ok()
                    .and_then(|i| bad_ref.get(i).copied())
            };
            let ct_frag = make_frag(Strand::Ct, &[(1, Base::C, Base::T)], Vec::new(), 1, 2);
            assert_eq!(
                resolve_context(1, Strand::Ct, &rfn),
                MethylContext::UnknownN
            );
            let (sites, counts) = call_raw_methylation(&ct_frag, rfn);
            assert!(sites.is_empty(), "N-flank must not emit CT site");
            assert_eq!(counts.as_slice(), &[0u64; 32]);

            let ga_frag = make_frag(Strand::Ga, &[(1, Base::G, Base::A)], Vec::new(), 1, 2);
            assert_eq!(
                resolve_context(1, Strand::Ga, &rfn),
                MethylContext::UnknownN
            );
            let (sites, counts) = call_raw_methylation(&ga_frag, rfn);
            assert!(sites.is_empty(), "N-flank must not emit GA site");
            assert_eq!(counts.as_slice(), &[0u64; 32]);
        }

        let edge_ref = b"CGG";
        let edge_fn = |p: u64| {
            usize::try_from(p)
                .ok()
                .and_then(|i| edge_ref.get(i).copied())
        };
        assert_eq!(
            resolve_context(0, Strand::Ct, &edge_fn),
            MethylContext::OutOfBounds
        );
        assert_eq!(
            resolve_context(2, Strand::Ga, &edge_fn),
            MethylContext::OutOfBounds
        );
        let ct_edge = make_frag(Strand::Ct, &[(0, Base::C, Base::T)], Vec::new(), 0, 1);
        let (sites, counts) = call_raw_methylation(&ct_edge, edge_fn);
        assert!(sites.is_empty(), "contig-start site must be excluded");
        assert_eq!(counts.as_slice(), &[0u64; 32]);
        let ga_edge = make_frag(Strand::Ga, &[(2, Base::G, Base::A)], Vec::new(), 2, 3);
        let (sites, counts) = call_raw_methylation(&ga_edge, edge_fn);
        assert!(sites.is_empty(), "contig-end site must be excluded");
        assert_eq!(counts.as_slice(), &[0u64; 32]);
    }

    #[test]
    fn dropped_r3_agree_restores_original_methylation_site() {
        let reference = b"ACAC";
        let ref_fn = |p: u64| {
            usize::try_from(p)
                .ok()
                .and_then(|i| reference.get(i).copied())
        };
        let norm = |p: u64, r: &[u8], a: &[u8]| normalize_variant(p, r, a, ref_fn);

        let ct = make_frag(Strand::Ct, &[(1, Base::C, Base::T)], Vec::new(), 1, 3);
        let ga = make_frag(Strand::Ga, &[(1, Base::C, Base::T)], Vec::new(), 1, 3);

        let rows_no_vcf = reconcile_duplex(&ct, &ga, ref_fn, None, &norm, "P");
        assert_eq!(rows_no_vcf.len(), 2);
        assert!(rows_no_vcf[0].pre.sites.is_empty());
        assert_eq!(rows_no_vcf[0].mutations.len(), 1);
        assert_eq!(rows_no_vcf[0].mutations[0].tag, MutationTag::R3Agree);

        let empty = HashSet::<NormalizedVariant>::new();
        let lookup = |v: &NormalizedVariant| empty.contains(v);
        let rows_empty_vcf = reconcile_duplex(&ct, &ga, ref_fn, Some(&lookup), &norm, "P");
        assert_eq!(rows_empty_vcf.len(), 1);
        assert_eq!(rows_empty_vcf[0].pre.xg, Strand::Ct);
        assert!(rows_empty_vcf[0].mutations.is_empty());
        assert_eq!(
            rows_empty_vcf[0].pre.sites,
            vec![MethylSite {
                offset: 0,
                state: MethylState::Converted
            }]
        );
    }

    #[test]
    fn truth_vcf_conflict_sole_both_and_neither_semantics() {
        let reference = b"ACACAC";
        let ref_fn = |p: u64| {
            usize::try_from(p)
                .ok()
                .and_then(|i| reference.get(i).copied())
        };
        let norm = |p: u64, r: &[u8], a: &[u8]| normalize_variant(p, r, a, ref_fn);

        let ct = make_frag(Strand::Ct, &[(1, Base::C, Base::T)], Vec::new(), 1, 4);
        let ga = make_frag(Strand::Ga, &[(1, Base::C, Base::A)], Vec::new(), 1, 4);

        let mut sole = HashSet::new();
        sole.insert(norm(1, b"C", b"A"));
        let sole_fn = |v: &NormalizedVariant| sole.contains(v);
        let rows_sole = reconcile_duplex(&ct, &ga, ref_fn, Some(&sole_fn), &norm, "P");
        assert_eq!(rows_sole.len(), 2);
        assert_eq!(rows_sole[0].mutations[0].alt_allele, "A");
        assert_eq!(rows_sole[1].mutations[0].alt_allele, "A");

        let mut both = sole.clone();
        both.insert(norm(1, b"C", b"T"));
        let both_fn = |v: &NormalizedVariant| both.contains(v);
        let rows_both = reconcile_duplex(&ct, &ga, ref_fn, Some(&both_fn), &norm, "P");
        assert_eq!(rows_both.len(), 2);
        assert_eq!(rows_both[0].mutations[0].alt_allele, "T");
        assert_eq!(rows_both[1].mutations[0].alt_allele, "A");

        let none_set = HashSet::<NormalizedVariant>::new();
        let none_fn = |v: &NormalizedVariant| none_set.contains(v);
        let rows_none = reconcile_duplex(&ct, &ga, ref_fn, Some(&none_fn), &norm, "P");
        assert_eq!(rows_none.len(), 1);
        assert_eq!(rows_none[0].pre.xg, Strand::Ct);
        assert!(rows_none[0].mutations.is_empty());
    }

    #[test]
    fn indel_normalized_for_truth_lookup_preserves_bam_anchor_in_bed() {
        let reference = b"GAAAAAT";
        let ref_fn = |p: u64| {
            usize::try_from(p)
                .ok()
                .and_then(|i| reference.get(i).copied())
        };
        let norm = |p: u64, r: &[u8], a: &[u8]| normalize_variant(p, r, a, ref_fn);

        let frag = make_frag(
            Strand::Ct,
            &[(4, Base::A, Base::A)],
            vec![IndelCall {
                pos: 4,
                ref_allele: "AA".to_owned(),
                alt_allele: "A".to_owned(),
            }],
            1,
            6,
        );
        let mut truth = HashSet::new();
        truth.insert(norm(0, b"GA", b"G"));
        let lookup = |v: &NormalizedVariant| truth.contains(v);

        let row = reconcile_simplex(&frag, ref_fn, Some(&lookup), &norm, "P").unwrap();
        assert!(row.pre.sites.is_empty());
        assert_eq!(
            row.mutations,
            vec![VariantCall {
                pos: 4,
                ref_allele: "AA".to_owned(),
                alt_allele: "A".to_owned(),
                tag: MutationTag::Simplex,
            }]
        );
    }

    #[test]
    fn non_ref_mutant_c_is_scored_only_when_strand_observes_c_or_t() {
        let reference = b"AAA";
        let ref_fn = |p: u64| {
            usize::try_from(p)
                .ok()
                .and_then(|i| reference.get(i).copied())
        };
        let norm = |p: u64, r: &[u8], a: &[u8]| normalize_variant(p, r, a, ref_fn);

        let ct = make_frag(Strand::Ct, &[(1, Base::A, Base::T)], Vec::new(), 1, 2);
        let ga = make_frag(Strand::Ga, &[(1, Base::A, Base::C)], Vec::new(), 1, 2);
        let rows = reconcile_duplex(&ct, &ga, ref_fn, None, &norm, "P");
        assert_eq!(rows.len(), 2);
        assert_eq!(
            rows[0].pre.sites,
            vec![MethylSite {
                offset: 0,
                state: MethylState::Converted
            }]
        );
        assert!(rows[1].pre.sites.is_empty());
    }
}
