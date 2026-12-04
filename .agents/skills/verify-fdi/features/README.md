# fdi verification map

This directory is the maintained source for verifying the user-facing behavior of `fdi`. Read this index before running commands, then follow the matching feature file as the recipe.

## Baseline preconditions

- Pick a unique `RUN_ID` and profile (`release` or `debug`), then run `.agents/skills/verify-fdi/scripts/verify-fdi.sh launch --profile "$PROFILE" --run-id "$RUN_ID"`.
- Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh doctor --profile "$PROFILE"` and require exit code `0`.
- Keep all temporary inputs and outputs under `WORK_DIR=/tmp/fdi-verify-work-$RUN_ID` so concurrent runs stay isolated.
- Keep all proof artifacts under `EVIDENCE_DIR=${FDI_VERIFY_EVIDENCE_DIR:-/tmp/fdi-verify-evidence}/$RUN_ID`.
- Treat `test_data/r1.fastq.gz`, `test_data/r2.fastq.gz`, and `test_data/barcodes.txt` as read-only inputs. Never edit or overwrite files under `test_data/`.

## Driving conventions

- Run every `fdi` invocation through `.agents/skills/verify-fdi/scripts/verify-fdi.sh run` with explicit `--feature` and `--step` names.
- Keep flag names and arguments literal as written in each recipe.
- Inspect `stderr.txt` and generated output files (FASTQ, BED, or 32-bin TSV stdout) alongside `exit_code.txt`.
- Copy small verification snapshots (decompressed FASTQ output, BED files, checksums, or summaries) into `$EVIDENCE_DIR/<feature-id>/` before running cleanup.
- Remove `$WORK_DIR` with `verify-fdi.sh cleanup --run-id "$RUN_ID"` at the end of the run. Do not remove `$EVIDENCE_DIR`.

## Proof and skip reporting

- Record the command, stdout, stderr, exit code, and resulting output state for every verified step.
- Verify side-effect files directly by reading decompressed FASTQ headers, sequence lengths, and quality lengths, or by checking BED row counts, column schemas (10-col pre / 13-col post), and 32-bin TSV stdout counts.
- Record the feature ID and entry point used with every artifact.
- Report an unreachable path with the attempted command and the unmet precondition.
- Do not claim a skipped sub-feature or entry point is verified through another path.

## Feature entry contract

Each feature file starts with an H1 title and one paragraph describing the user-visible behavior. It then uses four H2 sections in this order:

1. `Sub-features` lists short IDs with one line for each behavior.
2. `How to get to it (user POV)` lists every user entry point.
3. `Driving it with verify-fdi` starts with `Preconditions:` and uses labeled bullets that pair each user action with an exact command and observable result.
4. `Gotchas` lists traps that can waste or invalidate a verification run.

Keep implementation details out of the map. Name only user paths, CLI flags, required inputs, commands, and observable proof.

## Features

- [CLI help, version, and error reporting](./cli-basics.md) covers version flags, root and subcommand help (`cell-barcode` and `methyl-extract`), missing required flags, and missing whitelist errors.
- [Cell barcode extraction on gzipped paired FASTQ](./cell-barcode-gz.md) covers `fdi cell-barcode -Z` on `test_data/`, barcode correction, `CB:Z:` tagging, 5' trimming, and gzipped output integrity.
- [Plain FASTQ and stdio streaming](./cell-barcode-plain-and-stdio.md) covers uncompressed FASTQ parity with gzipped mode, stdout output via `-c -`, and broken-pipe exit handling.
- [Barcode matching, ambiguity, and drop filtering](./cell-barcode-filtering.md) covers exact matches, single-mismatch correction, unmatched pair drops, and ambiguous barcode drops on synthetic fixtures.
- [Methylation and variant extraction from indexed BAM](./methyl-extract.md) covers `fdi methyl-extract` 10-col and 13-col BED output, 32-bin TSV stdout, truth-VCF reconciliation, `--cpu`/`--chunk-size` determinism, filtering knobs, and error contracts.
