# Barcode matching, ambiguity, and drop filtering

Barcode matching, ambiguity, and drop filtering keeps only read pairs where both R1 and R2 uniquely match a whitelist barcode within Hamming distance 1, correcting single-base errors and dropping unmatched or ambiguous pairs from both outputs.

## Sub-features

- `cb-exact-match` keeps a read pair when both R1 and R2 match whitelist barcodes at Hamming distance 0.
- `cb-one-mismatch` keeps and corrects a read pair when R1 or R2 differs from one whitelist barcode by 1 base.
- `cb-drop-unmatched` drops the entire read pair when either R1 or R2 is at Hamming distance 2 or greater from every whitelist entry.
- `cb-drop-ambiguous` drops the entire read pair when either R1 or R2 is within Hamming distance 1 of two or more whitelist entries.

## How to get to it (user POV)

- Run `fdi cell-barcode -a <r1.fastq> -b <r2.fastq> -c <out_r1.fastq> -d <out_r2.fastq> -w <barcodes.txt> -m <match_len> -s <skip_len>` with a whitelist and paired FASTQ files containing exact, 1-mismatch, unmatched, and ambiguous barcodes.

## Driving it with verify-fdi

Preconditions:

- `launch` succeeded for `$PROFILE` and `$RUN_ID`, creating `$WORK_DIR` and `$EVIDENCE_DIR`.
- `doctor --profile "$PROFILE"` exits `0`.

- **Create synthetic fixture in `$WORK_DIR`.** Write `$WORK_DIR/synth_bc.txt` with three 4 bp barcodes (`AAAA`, `AATT`, `CCCC`) and `$WORK_DIR/synth_r1.fastq` plus `$WORK_DIR/synth_r2.fastq` with four read pairs using `match_len=4` and `skip_len=2` (spacer `GG`, payload `ACGTAC`):
  - `read_exact` uses R1 `AAAAGGACGTAC` and R2 `CCCCGGACGTAC` (exact matches `AAAA` and `CCCC`).
  - `read_1mm` uses R1 `AACAGGACGTAC` (distance 1 from `AAAA` only) and R2 `CCCTGGACGTAC` (distance 1 from `CCCC` only).
  - `read_unmatched` uses R1 `TTTTGGACGTAC` (distance >= 2 from all entries) and R2 `CCCCGGACGTAC`.
  - `read_ambiguous` uses R1 `AAATGGACGTAC` (distance 1 from both `AAAA` and `AATT`) and R2 `CCCCGGACGTAC`.
- **Run filtering.** Execute `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cell-barcode-filtering --step filter-cases --expect-exit 0 -- cell-barcode -a "$WORK_DIR/synth_r1.fastq" -b "$WORK_DIR/synth_r2.fastq" -c "$WORK_DIR/filt_r1.fastq" -d "$WORK_DIR/filt_r2.fastq" -w "$WORK_DIR/synth_bc.txt" -m 4 -s 2`. Exit code is `0` and `stderr.txt` contains no `ERROR` or `panicked` lines.
- **Verify kept and dropped pairs.** Inspect `$WORK_DIR/filt_r1.fastq` and `$WORK_DIR/filt_r2.fastq`. Both files contain exactly `8` lines (2 records): `read_exact` and `read_1mm`. Neither file contains `read_unmatched` or `read_ambiguous`. Both kept records carry `CB:Z:AAAACCCC` in R1 and R2 headers and trimmed sequence `ACGTAC` (length 6) with matching 6-character quality strings.
- **Proof.** Copy `synth_bc.txt`, `synth_r1.fastq`, `synth_r2.fastq`, `filt_r1.fastq`, and `filt_r2.fastq` into `$EVIDENCE_DIR/cell-barcode-filtering/` before cleanup so both the inputs and filtered outputs survive teardown.

## Gotchas

- The repository `test_data/` files contain only 10 matching pairs, so they cannot prove unmatched or ambiguous drops on their own.
- Reads shorter than `match_len + skip_len` panic while slicing sequence or quality bytes. Every synthetic read must be at least `match_len + skip_len` bases long.
- Hamming distance 1 is fixed in `cell-barcode`; there is no CLI flag to change the edit-distance threshold.
- Blank lines in the whitelist file are ignored and surrounding whitespace is trimmed, but whitelist barcode lengths should match `-m`.
