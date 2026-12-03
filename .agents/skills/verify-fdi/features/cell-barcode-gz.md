# Cell barcode extraction on gzipped paired FASTQ

Cell barcode extraction on gzipped paired FASTQ reads matched R1 and R2 `.fastq.gz` files, corrects each 5' barcode against a whitelist within Hamming distance 1, appends the concatenated `CB:Z:<bc1><bc2>` tag to both headers, trims `match_len + skip_len` bases from both reads, and writes valid gzipped paired FASTQ outputs.

## Sub-features

- `cb-gz-extract` processes gzipped paired FASTQ inputs and writes gzipped paired FASTQ outputs when `-Z` is set.
- `cb-gz-tag` appends `CB:Z:<bc1><bc2>` with no separator between R1 and R2 barcodes to both mate headers.
- `cb-gz-trim` removes `match_len + skip_len` leading bases and quality scores from both R1 and R2.
- `cb-gz-tuning` produces identical decompressed records across different `-t`, `-n`, `-C`, `-T`, and `-L` settings.

## How to get to it (user POV)

- Run `fdi cell-barcode -a <r1.fastq.gz> -b <r2.fastq.gz> -c <out_r1.fastq.gz> -d <out_r2.fastq.gz> -w <barcodes.txt> -m <match_len> -s <skip_len> -Z` in a terminal.
- Pass optional `-t <threads>`, `-n <num_chunks>`, `-C <chunksize>`, `-T <compression_threads>`, or `-L <compression_level>` flags.

## Driving it with verify-fdi

Preconditions:

- `launch` succeeded for `$PROFILE` and `$RUN_ID`, creating `$WORK_DIR` and `$EVIDENCE_DIR`.
- `doctor --profile "$PROFILE"` exits `0`, confirming `test_data/r1.fastq.gz`, `test_data/r2.fastq.gz`, and `test_data/barcodes.txt` exist.

- **Run extraction on repository fixtures.** Extract and trim the 10 paired reads in `test_data/`. Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cell-barcode-gz --step extract-default --expect-exit 0 -- cell-barcode -a test_data/r1.fastq.gz -b test_data/r2.fastq.gz -c "$WORK_DIR/out_r1.fastq.gz" -d "$WORK_DIR/out_r2.fastq.gz" -w test_data/barcodes.txt -m 11 -s 19 -Z`. Exit code is `0`, `stderr.txt` logs `Finished loading read pairs` and `Processed 1 batches`, and `stderr.txt` contains no `ERROR` or `panicked` lines.
- **Verify gzip integrity and record counts.** Test both output archives and count lines. Run `gzip -t "$WORK_DIR/out_r1.fastq.gz" "$WORK_DIR/out_r2.fastq.gz"`, `gzip -dc "$WORK_DIR/out_r1.fastq.gz" > "$EVIDENCE_DIR/cell-barcode-gz/out_r1.fastq"`, and `gzip -dc "$WORK_DIR/out_r2.fastq.gz" > "$EVIDENCE_DIR/cell-barcode-gz/out_r2.fastq"`. Both decompressed files have `40` lines (10 FASTQ records each).
- **Verify barcode tag and 5' trimming.** Inspect the first R1 and R2 output records. Run `head -n 4 "$EVIDENCE_DIR/cell-barcode-gz/out_r1.fastq"` and `head -n 4 "$EVIDENCE_DIR/cell-barcode-gz/out_r2.fastq"`. First R1 header is `@LH00308:354:22KFJCLT4:8:1101:41008:1028 1:N:0:CNTTATTC+TGTCGCTG CB:Z:TGAAGTATTGTTATATTGTGAG`, first R2 header ends with the identical `CB:Z:TGAAGTATTGTTATATTGTGAG` tag, and both sequence and quality lines have length `120` (150 minus 30 trimmed bases).
- **Verify tuning flags preserve output.** Rerun with small chunks and alternate compression settings. Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cell-barcode-gz --step extract-tuned --expect-exit 0 -- cell-barcode -a test_data/r1.fastq.gz -b test_data/r2.fastq.gz -c "$WORK_DIR/tuned_r1.fastq.gz" -d "$WORK_DIR/tuned_r2.fastq.gz" -w test_data/barcodes.txt -m 11 -s 19 -t 2 -n 2 -C 3 -Z -T 1 -L 1`. Decompressed outputs match `$EVIDENCE_DIR/cell-barcode-gz/out_r1.fastq` and `out_r2.fastq` byte for byte via `diff -u`.
- **Proof.** Record the header check, line counts, and sequence/quality length check into `$EVIDENCE_DIR/cell-barcode-gz/summary.txt`. Confirm `$EVIDENCE_DIR/cell-barcode-gz/` holds `extract-default/`, `extract-tuned/`, `out_r1.fastq`, `out_r2.fastq`, and `summary.txt`.

## Gotchas

- `-Z` / `--gzip` controls both input decompression and output compression. Omitting `-Z` on `.fastq.gz` inputs exits `0`, logs `Error reading paired FASTQ records` on stderr, and writes empty 0-byte output files.
- `test_data/r1.fastq.gz` and `test_data/r2.fastq.gz` contain only 10 matching read pairs, each with one `N` mismatch in the 11 bp barcode. That fixture does not exercise unmatched or ambiguous drops; use [cell-barcode-filtering.md](./cell-barcode-filtering.md) for drop verification.
- Output headers keep the original mate description followed by a single space and `CB:Z:<bc1><bc2>` with no delimiter between `<bc1>` and `<bc2>`.
