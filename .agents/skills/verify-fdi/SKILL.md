---
name: verify-fdi
description: Verify the fdi Rust CLI by building the binary, checking instance health, running mapped commands, and capturing command and file evidence. Use when proving fdi behavior, checking CLI regressions, or verifying changes end to end.
---

# Verify fdi

This skill drives the compiled `fdi` binary from this repository and captures proof artifacts outside the disposable scratch workspace. Read [features/README.md](features/README.md) before driving a feature, then follow the matching feature file.

## Launch

`fdi` is a stateless, short-lived Rust CLI with no background server, port, or persistent database. Launch builds the binary once and creates an isolated scratch directory and evidence directory for the run.

Release build (matches `README.md` and `AGENTS.md`, requires `cmake` on `PATH` for a fresh `libz-ng-sys` compile):

```sh
.agents/skills/verify-fdi/scripts/verify-fdi.sh launch --profile release --run-id "$RUN_ID"
```

Fast or cached debug build (uses `target/debug/fdi` when `cmake` is absent or for rapid iteration):

```sh
.agents/skills/verify-fdi/scripts/verify-fdi.sh launch --profile debug --run-id "$RUN_ID"
```

Launch is ready when `cargo build` exits `0`, `${CARGO_TARGET_DIR:-target}/<profile>/fdi --version` prints `fditools <version>` matching `Cargo.toml`, and the script prints `RUN_ID`, `PROFILE`, `FDI_BIN`, `WORK_DIR`, and `EVIDENCE_DIR`.

Concurrent runs are safe as long as each run uses a unique `--run-id`. Each run writes disposable files to `/tmp/fdi-verify-work-<run-id>` and proof artifacts to `${FDI_VERIFY_EVIDENCE_DIR:-/tmp/fdi-verify-evidence}/<run-id>`. If `CARGO_TARGET_DIR` is set (such as in a git worktree sharing a build cache), `verify-fdi.sh` resolves the binary from `$CARGO_TARGET_DIR/<profile>/fdi`.

## Doctor

Run the read-only health check before driving features or whenever a run behaves unexpectedly:

```sh
.agents/skills/verify-fdi/scripts/verify-fdi.sh doctor --profile release
```

Pass `--profile debug` when verifying the debug binary. Doctor writes no files and fails unless all five required checks pass:

- `binary` confirms `${CARGO_TARGET_DIR:-target}/<profile>/fdi` exists and is executable.
- `version` confirms `fdi --version` equals `fditools <version>` from `Cargo.toml`.
- `freshness` confirms no file under `src/` or `Cargo.toml` is newer than the binary.
- `fixtures` confirms `test_data/r1.fastq.gz`, `test_data/r2.fastq.gz`, and `test_data/barcodes.txt` exist and are non-empty.
- `gzip` confirms `gzip` is on `PATH` for inspecting compressed FASTQ outputs.

Doctor also reports two non-fatal checks as `OK` or `WARN`:

- `cmake` warns when `cmake` is absent from `PATH` because a cached binary can still be driven.
- `methyl-fixtures` checks whether `pysam` is available via `python3` or offline `uv` for `scripts/make-methyl-fixtures.py`. Missing `pysam` warns without failing doctor so `cell-barcode` verification remains unblocked.

## Drive

Run every `fdi` command through the helper so the exact invocation, stdout, stderr, and exit code are recorded under the feature's evidence folder:

```sh
.agents/skills/verify-fdi/scripts/verify-fdi.sh run \
  --profile "$PROFILE" \
  --run-id "$RUN_ID" \
  --feature <feature-id> \
  --step <step-id> \
  --expect-exit <code-or-omit> \
  -- <fdi arguments>
```

Use the mapped feature recipes under `features/`:

- [features/README.md](features/README.md) defines baseline preconditions, conventions, and proof rules.
- [features/cli-basics.md](features/cli-basics.md) covers `--version`, `--help`, `cell-barcode` and `methyl-extract` subcommand help, missing flags, and missing whitelist errors.
- [features/cell-barcode-gz.md](features/cell-barcode-gz.md) covers `fdi cell-barcode -Z` on the repository gzipped paired FASTQ fixtures.
- [features/cell-barcode-plain-and-stdio.md](features/cell-barcode-plain-and-stdio.md) covers uncompressed FASTQ parity, stdout output via `-c -`, and broken-pipe exit behavior.
- [features/cell-barcode-filtering.md](features/cell-barcode-filtering.md) covers exact matches, 1-mismatch correction, unmatched drops, and ambiguous barcode drops.
- [features/methyl-extract.md](features/methyl-extract.md) covers `fdi methyl-extract` 10-col/13-col BED output, 32-bin TSV stdout, truth-VCF reconciliation, `--cpu`/`--chunk-size` determinism, filtering knobs, and error contracts.

## Evidence

Proof artifacts live at `${FDI_VERIFY_EVIDENCE_DIR:-/tmp/fdi-verify-evidence}/<run-id>/<feature-id>/<step-id>/`. Each recorded `run` writes:

- `command.txt` with the exact shell-quoted command executed.
- `stdout.txt` and `stderr.txt` with complete command streams.
- `exit_code.txt` with the numeric process exit code.
- `meta.txt` with UTC timestamp, run ID, profile, binary path, version, feature ID, step ID, work directory, and exit code.

Proof standards for `fdi`:

- Exercise the compiled `fdi` binary directly. Unit tests (`cargo test`) do not replace end-to-end CLI proof.
- Capture both the action (`command.txt`, `stderr.txt`, `exit_code.txt`) and the resulting file state (copied output snapshots, line counts, FASTQ headers and sequence/quality lengths, or BED column counts/rows and 32-bin TSV stdout saved into the feature's evidence folder).
- Never trust exit code `0` alone on `fdi cell-barcode`. Missing `-Z` on gzipped inputs and missing input FASTQ paths both exit `0` while logging errors or panics to `stderr.txt` and writing empty outputs. Assert `stderr.txt` contains no `ERROR` or `panicked` lines and inspect the output FASTQ records.
- Do not copy secrets or large production datasets into the repository. Keep evidence in `${FDI_VERIFY_EVIDENCE_DIR:-/tmp/fdi-verify-evidence}/<run-id>/`.

## Cleanup

Remove disposable scratch files after capturing evidence into the evidence directory:

```sh
.agents/skills/verify-fdi/scripts/verify-fdi.sh cleanup --run-id "$RUN_ID"
```

Cleanup deletes only `/tmp/fdi-verify-work-<run-id>`. It is idempotent and never deletes `${FDI_VERIFY_EVIDENCE_DIR:-/tmp/fdi-verify-evidence}/<run-id>/`. Never kill processes by name; `fdi` runs synchronously inside each `run` call and exits before returning.

After cleanup, confirm the evidence directory still holds the recorded files before reporting the run complete.

## Helpers

`scripts/verify-fdi.sh` is an executable helper with four subcommands:

- `launch [--profile release|debug] [--run-id <id>] [--evidence-root <dir>]` builds `fdi`, checks `--version`, creates scratch and evidence directories, and prints run variables.
- `doctor [--profile release|debug]` runs read-only health checks on the binary, version, freshness, fixtures, `gzip`, `cmake`, and `methyl-fixtures`.
- `run [--profile release|debug] [--run-id <id>] [--evidence-root <dir>] --feature <feature-id> --step <step-id> [--expect-exit <code>] [--] <fdi-args...>` invokes `fdi` and writes proof files.
- `cleanup --run-id <id> [--evidence-root <dir>]` removes only `/tmp/fdi-verify-work-<run-id>` and reports the preserved evidence directory.

`scripts/make-methyl-fixtures.py` is an executable fixture generator for `fdi methyl-extract`:

- `uv run --offline --with pysam python3 .agents/skills/verify-fdi/scripts/make-methyl-fixtures.py <out-dir>` (or `python3 .agents/skills/verify-fdi/scripts/make-methyl-fixtures.py <out-dir>` when `pysam` is installed in system Python) writes deterministic indexed `ref.fa`, `reads.bam`, `truth.vcf.gz`, `empty.vcf.gz`, and unindexed `unindexed.vcf.gz` into `<out-dir>` and prints `REF_FA`, `READS_BAM`, `TRUTH_VCF`, `EMPTY_VCF`, and `UNINDEXED_VCF`.
