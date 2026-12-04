# Methylation and variant extraction from indexed BAM

Methylation and variant extraction runs `fdi methyl-extract` on a coordinate-sorted, indexed BAM and indexed reference FASTA to emit a 10-column pre-reconciliation BED (`--output-all`), a 13-column post-reconciliation BED (`--output`), and 32 tab-separated context counts on stdout, with optional truth-VCF filtering, strand-pair reconciliation, and fragment filters.

## Sub-features

- `me-core-bed-and-tsv` writes 10-column pre-reconciliation BED rows, 13-column post-reconciliation BED rows (`mutations`, `covered_gaps`, `family_sizes`), and 32 tab-separated `u64` context counts on stdout.
- `me-truth-vcf` filters variant calls against an indexed BGZF truth VCF, keeping matched variants (including de novo methylation sites they create) and restoring filtered `r3-agree` `C>T`/`G>A` calls to methylation.
- `me-determinism` produces byte-for-byte identical BED files and stdout counts across different `--cpu` and `--chunk-size` values.
- `me-filtering` applies `--atac Y/N`, `--remove-chimera Y/N`, strict `-q` (`mapq > threshold`), and `-t` end trimming.
- `me-error-contracts` rejects legacy underscore flags with exit `2` and invalid runtime configs or unindexed truth VCFs with exit `1` and `ERROR fdi` on stderr.

## How to get to it (user POV)

- Run `fdi methyl-extract -a <reads.bam> -r <ref.fa> -o <post.bed> --output-all <pre.bed> --cell-prefix <prefix>` in a terminal.
- Add `--truth-vcf <truth.vcf.gz>` for truth-filtered variant reconciliation, or pass `-c <cpu>`, `--chunk-size <bp>`, `-t <trim>`, `-q <mapq>`, `--min-base-qual <bq>`, `--atac Y|N`, and `--remove-chimera Y|N`.

## Driving it with verify-fdi

Preconditions:

- `launch` succeeded for `$PROFILE` and `$RUN_ID`, creating `$WORK_DIR` and `$EVIDENCE_DIR`.
- `doctor --profile "$PROFILE"` exits `0` and reports `OK methyl-fixtures`. If `doctor` prints `WARN methyl-fixtures`, mark this feature `verified-unreachable` with the missing `pysam` prerequisite rather than skipping silently.

- **Generate synthetic indexed fixtures in `$WORK_DIR`.** Run `eval "$(uv run --offline --with pysam python3 .agents/skills/verify-fdi/scripts/make-methyl-fixtures.py "$WORK_DIR/methyl")"` (or `python3 .agents/skills/verify-fdi/scripts/make-methyl-fixtures.py "$WORK_DIR/methyl"` when system `python3` has `pysam`). Confirm `REF_FA`, `READS_BAM`, `TRUTH_VCF`, `EMPTY_VCF`, and `UNINDEXED_VCF` exist along with `.fai`, `.bai`, and `.tbi` siblings (and no index beside `UNINDEXED_VCF`).
- **Run unfiltered extraction without `--truth-vcf`.** Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature methyl-extract --step no-vcf --expect-exit 0 -- methyl-extract -a "$READS_BAM" -r "$REF_FA" -o "$WORK_DIR/methyl/no_vcf.post.bed" --output-all "$WORK_DIR/methyl/no_vcf.pre.bed" --cell-prefix S1 -t 0`. `stderr.txt` logs a `WARN` about unfiltered mutation calls and `methyl-extract finished: pre_rows=3, post_rows=3, missing_mates=0`. `stdout.txt` has 32 tab-separated integers (`awk -F'\t' '{exit !(NF==32)}'`). `no_vcf.pre.bed` has 3 rows with 10 columns (`dup_ct_CB:Z:BC01`, `dup_ga_CB:Z:BC01`, `unconv_CB:Z:BC02`). `no_vcf.post.bed` has 3 rows with 13 columns: `dup_ct_CB:Z:BC01` masks offset `30` (leaving offset `10`, mutations `30:T>G/duplex,40:C>T/r3-agree`, `covered_gaps` `15`, `family_sizes` `3,2`), `dup_ga_CB:Z:BC01` calls offsets `20,25,40` with `family_sizes` `4,5`, and `unconv_CB:Z:BC02` has empty mutations, `.` gaps, and `.,.` family sizes.
- **Verify truth-VCF filtering and empty-VCF restoration.** Run with `--truth-vcf "$TRUTH_VCF"` (`--step truth-vcf-c1`, `--cpu 1 --chunk-size 10000`) and `--truth-vcf "$EMPTY_VCF"` (`--step empty-vcf`). With `$TRUTH_VCF`, `stderr.txt` has no `WARN`, `dup_ct_CB:Z:BC01` restores offset `30` (`10,30`) and keeps only `30:T>G/duplex`, and `dup_ga_CB:Z:BC01` keeps offset `20` (`20,25,40`). With `$EMPTY_VCF`, all mutations clear (`""`), `dup_ct_CB:Z:BC01` keeps `10,30`, and `dup_ga_CB:Z:BC01` drops the de novo site back to `25,40`.
- **Verify multi-thread and chunk-size determinism.** Rerun the truth-VCF step with `--cpu 2 --chunk-size 40` (`--step truth-vcf-c2`, writing `truth_c2.post.bed` and `truth_c2.pre.bed`). Confirm `diff -u` is empty across `pre.bed`, `post.bed`, and `stdout.txt` against `truth-vcf-c1`.
- **Verify fragment filtering knobs.** Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature methyl-extract --step filter-knobs --expect-exit 0 -- methyl-extract -a "$READS_BAM" -r "$REF_FA" -o "$WORK_DIR/methyl/knobs.post.bed" --output-all "$WORK_DIR/methyl/knobs.pre.bed" --cell-prefix S1 -t 0 --atac N --remove-chimera N -q 4`. `knobs.pre.bed` has 4 rows: `unconv_CB:Z:BC02` is dropped (`--atac N`), while `chimera_CB:Z:BC03` (`--remove-chimera N`) and `lowq_CB:Z:BC04` (`-q 4` vs strict `-q 5`) are kept.
- **Verify error contracts.** Run four failing steps: `--step err-legacy-flag --expect-exit 2` passing `--trimming_Tn5 10`; `--step err-cpu-zero --expect-exit 1` passing `--cpu 0`; `--step err-same-out --expect-exit 1` passing the same path for `-o` and `--output-all`; and `--step err-unindexed-vcf --expect-exit 1` passing `--truth-vcf "$UNINDEXED_VCF"`. Confirm exit `1` steps log `ERROR fdi` in `stderr.txt`.
- **Proof.** Copy `no_vcf.pre.bed`, `no_vcf.post.bed`, `truth_c1.post.bed`, `empty.post.bed`, and `knobs.pre.bed` into `$EVIDENCE_DIR/methyl-extract/` before cleanup and confirm all step directories and BED snapshots survive teardown.

## Gotchas

- `methyl-extract` writes BED outputs via `File::create` and does not treat `-` as stdout. Passing `-o -` creates a literal file named `-`.
- `stdout.txt` contains the 32-bin TSV counts with no trailing newline. Use `awk -F'\t'` or add a newline when printing to a terminal.
- `-q` / `--map-quality-filter` is strict (`mapq > threshold` on both mates), so `mapq=5` is dropped at the default `-q 5`.
- `--remove-chimera Y` checks whether CT and GA conversion spans on a single fragment are disjoint. Synthetic GA fragments carrying an intentional `C>T` variant must flank it with `G>A` conversions or they will be dropped as chimeric.
- The repository `test_data/` directory contains only FASTQ and barcode files; always generate indexed BAM, FASTA, and VCF fixtures into `$WORK_DIR` via `scripts/make-methyl-fixtures.py`.
