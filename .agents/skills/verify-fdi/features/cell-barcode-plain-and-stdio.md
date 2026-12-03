# Plain FASTQ and stdio streaming

Plain FASTQ and stdio streaming lets a user run `fdi cell-barcode` on uncompressed FASTQ files without `-Z`, direct an output stream to standard output using `-`, and pipe stdout into downstream tools that close early without causing a non-zero exit.

## Sub-features

- `cb-plain-io` reads uncompressed paired FASTQ files and writes uncompressed paired FASTQ outputs identical to decompressed `-Z` output.
- `cb-stdout-dash` writes R1 (or R2) records to standard output when `-c -` (or `-d -`) is passed.
- `cb-broken-pipe` exits `0` when a downstream reader closes the stdout pipe early.

## How to get to it (user POV)

- Run `fdi cell-barcode -a <r1.fastq> -b <r2.fastq> -c <out_r1.fastq> -d <out_r2.fastq> -w <barcodes.txt> -m <match_len> -s <skip_len>` without `-Z`.
- Pass `-c -` to stream processed R1 FASTQ records to stdout while writing R2 to a file, optionally piping stdout to another command such as `head`.

## Driving it with verify-fdi

Preconditions:

- `launch` succeeded for `$PROFILE` and `$RUN_ID`, creating `$WORK_DIR` and `$EVIDENCE_DIR`.
- `doctor --profile "$PROFILE"` exits `0`.

- **Prepare uncompressed inputs.** Decompress the repository fixtures into `$WORK_DIR`. Run `gzip -dc test_data/r1.fastq.gz > "$WORK_DIR/in_r1.fastq"` and `gzip -dc test_data/r2.fastq.gz > "$WORK_DIR/in_r2.fastq"`. Both files have `40` lines.
- **Run uncompressed extraction.** Omit `-Z` on the plain inputs. Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cell-barcode-plain-and-stdio --step extract-plain --expect-exit 0 -- cell-barcode -a "$WORK_DIR/in_r1.fastq" -b "$WORK_DIR/in_r2.fastq" -c "$WORK_DIR/plain_r1.fastq" -d "$WORK_DIR/plain_r2.fastq" -w test_data/barcodes.txt -m 11 -s 19`. Exit code is `0`, `stderr.txt` has no `ERROR` or `panicked` lines, and both outputs have `40` lines.
- **Check parity with gzipped mode.** Run gzipped extraction into `$WORK_DIR/gz_r1.fastq.gz` and `$WORK_DIR/gz_r2.fastq.gz` (or reuse `cell-barcode-gz` outputs) and compare with `diff -u <(gzip -dc "$WORK_DIR/gz_r1.fastq.gz") "$WORK_DIR/plain_r1.fastq"` and `diff -u <(gzip -dc "$WORK_DIR/gz_r2.fastq.gz") "$WORK_DIR/plain_r2.fastq"`. Both diffs are empty and exit `0`.
- **Stream R1 to stdout.** Pass `-c -` while writing R2 to disk. Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cell-barcode-plain-and-stdio --step stdout-dash --expect-exit 0 -- cell-barcode -a "$WORK_DIR/in_r1.fastq" -b "$WORK_DIR/in_r2.fastq" -c - -d "$WORK_DIR/dash_r2.fastq" -w test_data/barcodes.txt -m 11 -s 19`. `$EVIDENCE_DIR/cell-barcode-plain-and-stdio/stdout-dash/stdout.txt` matches `$WORK_DIR/plain_r1.fastq` byte for byte and `$WORK_DIR/dash_r2.fastq` matches `$WORK_DIR/plain_r2.fastq`.
- **Verify broken-pipe exit.** Pipe a larger uncompressed input (repeating `$WORK_DIR/in_r1.fastq` and `$WORK_DIR/in_r2.fastq` 200 times into `$WORK_DIR/big_r1.fastq` and `$WORK_DIR/big_r2.fastq` so output exceeds the OS pipe buffer) through `"$FDI_BIN" cell-barcode -a "$WORK_DIR/big_r1.fastq" -b "$WORK_DIR/big_r2.fastq" -c - -d "$WORK_DIR/pipe_r2.fastq" -w test_data/barcodes.txt -m 11 -s 19 2>"$EVIDENCE_DIR/cell-barcode-plain-and-stdio/broken-pipe.stderr" | head -n 4 > "$EVIDENCE_DIR/cell-barcode-plain-and-stdio/broken-pipe.stdout"`. Record `${PIPESTATUS[0]}` and `${PIPESTATUS[1]}` in `$EVIDENCE_DIR/cell-barcode-plain-and-stdio/broken-pipe.status.txt`. Both exit codes are `0` and `broken-pipe.stdout` has `4` lines (1 complete FASTQ record).
- **Proof.** Copy `$WORK_DIR/plain_r1.fastq` and `$WORK_DIR/plain_r2.fastq` into `$EVIDENCE_DIR/cell-barcode-plain-and-stdio/` and confirm all step directories and broken-pipe files exist before cleanup.

## Gotchas

- Passing `-Z` with plain uncompressed FASTQ inputs or omitting `-Z` with `.fastq.gz` inputs breaks reading because `-Z` toggles both reader and writer compression.
- The 10-read `test_data/` fixture produces about 3.3 KB of output per mate (3,370 bytes), which fits inside the Linux pipe buffer. Repeat the fixture to exceed 64 KB when verifying actual `BrokenPipe` handling.
- Do not pass `-` for both `-a` and `-b` (or both `-c` and `-d`) in the same command, because paired reads cannot share a single unmultiplexed stdin or stdout stream.
