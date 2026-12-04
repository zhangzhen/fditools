# CLI help, version, and error reporting

CLI basics lets a user inspect the installed `fdi` version, discover available subcommands and flags, and receive clear non-zero exit codes when required arguments or whitelist files are missing.

## Sub-features

- `cli-version` prints the package version for both `--version` and `-V`.
- `cli-help` prints root usage and lists `cell-barcode`, `methyl-extract`, and `help`.
- `cli-subcommand-help` prints all required and optional flags for `cell-barcode` and `methyl-extract`.
- `cli-missing-args` rejects `fdi cell-barcode` and `fdi methyl-extract` with missing required options and exits `2`.
- `cli-missing-whitelist` rejects a nonexistent `-w` whitelist path, logs an error to stderr, and exits `1`.

## How to get to it (user POV)

- Run `fdi --version` or `fdi -V` in a terminal.
- Run `fdi --help`, `fdi -h`, `fdi help <subcommand>`, `fdi cell-barcode --help`, or `fdi methyl-extract --help` in a terminal.
- Run `fdi cell-barcode` or `fdi methyl-extract` with omitted required flags, or `fdi cell-barcode` with an invalid `-w` path.

## Driving it with verify-fdi

Preconditions:

- `launch` succeeded for `$PROFILE` and `$RUN_ID`, creating `$WORK_DIR` and `$EVIDENCE_DIR`.
- `doctor --profile "$PROFILE"` exits `0`.

- **Version flags.** Check both long and short version flags. Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cli-basics --step version-long --expect-exit 0 -- --version` and `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cli-basics --step version-short --expect-exit 0 -- -V`. Both `stdout.txt` files equal `fditools 0.1.0` (matching `Cargo.toml`) and `stderr.txt` is empty.
- **Root help.** Inspect top-level CLI usage. Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cli-basics --step help-root --expect-exit 0 -- --help`. `stdout.txt` lists `Usage: fdi <COMMAND>` and the `cell-barcode`, `methyl-extract`, and `help` subcommands.
- **Subcommand help.** Inspect options for both subcommands. Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cli-basics --step help-cell-barcode --expect-exit 0 -- cell-barcode --help` and `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cli-basics --step help-methyl-extract --expect-exit 0 -- methyl-extract --help`. `help-cell-barcode/stdout.txt` lists `-a`, `-b`, `-c`, `-d`, `-w`, `-m`, `-s`, `-Z`, `-t`, `-n`, `-C`, `-T`, and `-L`; `help-methyl-extract/stdout.txt` lists `-a`, `-r`, `-o`, `--output-all`, `--cell-prefix`, `--truth-vcf`, `-c`, `-t`, `-q`, `--min-base-qual`, `--atac`, `--remove-chimera`, and `--chunk-size`.
- **Missing required flags.** Invoke both subcommands with no options. Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cli-basics --step missing-args --expect-exit 2 -- cell-barcode` and `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cli-basics --step methyl-missing-args --expect-exit 2 -- methyl-extract`. Both exit `2`; `missing-args/stderr.txt` names `--in-reads1`, `--in-reads2`, `--out-reads1`, `--out-reads2`, `--bc-whitelist`, `--match-len`, and `--skip-len`, and `methyl-missing-args/stderr.txt` names `--alignment`, `--reference`, `--output`, `--output-all`, and `--cell-prefix`.
- **Missing whitelist file.** Invoke `cell-barcode` with an absent whitelist path. Run `.agents/skills/verify-fdi/scripts/verify-fdi.sh run --profile "$PROFILE" --run-id "$RUN_ID" --feature cli-basics --step missing-whitelist --expect-exit 1 -- cell-barcode -a test_data/r1.fastq.gz -b test_data/r2.fastq.gz -c "$WORK_DIR/err_r1.fastq.gz" -d "$WORK_DIR/err_r2.fastq.gz" -w "$WORK_DIR/absent-barcodes.txt" -m 11 -s 19 -Z`. Exit code is `1` and `stderr.txt` contains `ERROR fdi` with `No such file or directory`.
- **Proof.** Confirm `$EVIDENCE_DIR/cli-basics/` contains `version-long`, `version-short`, `help-root`, `help-cell-barcode`, `help-methyl-extract`, `missing-args`, `methyl-missing-args`, and `missing-whitelist`, each with `command.txt`, `stdout.txt`, `stderr.txt`, `exit_code.txt`, and `meta.txt`.

## Gotchas

- `fdi --version` prints the Cargo package name `fditools 0.1.0`, not `fdi 0.1.0`.
- Missing `-a` or `-b` input FASTQ files currently exit `0` after printing a background-thread panic to `stderr.txt`. Do not use missing input FASTQ files to assert exit code `1`; check `stderr.txt` for `panicked` instead.
- Default `RUST_LOG` is `info`, so normal runs write progress lines to stderr. Set `RUST_LOG=error` only when specifically testing quiet logging.
