#!/usr/bin/env bash
set -euo pipefail

die() {
  printf 'error: %s\n' "$*" >&2
  exit 1
}

usage() {
  cat <<'EOF'
Usage: verify-fdi.sh <subcommand> [options]

Subcommands:
  launch [--profile release|debug] [--run-id <id>] [--evidence-root <dir>]
      Build fdi, verify --version against Cargo.toml, create work and evidence dirs,
      and print RUN_ID, PROFILE, FDI_BIN, WORK_DIR, and EVIDENCE_DIR.

  doctor [--profile release|debug]
      Run read-only checks on binary, version, freshness, fixtures, gzip, cmake, and methyl-fixtures.

  run [--profile release|debug] [--run-id <id>] [--evidence-root <dir>]
      --feature <feature-id> --step <step-id> [--expect-exit <code>] [--] <fdi-args...>
      Execute fdi, record command/stdout/stderr/exit_code/meta under the evidence step dir,
      and exit with 0/1 when --expect-exit is set or fdi's exit code otherwise.

  cleanup --run-id <id> [--evidence-root <dir>]
      Remove only /tmp/fdi-verify-work-<run-id> idempotently and preserve evidence.

  help | -h | --help
      Show this usage message.

Environment defaults (CLI flags override):
  FDI_VERIFY_PROFILE       release | debug (default: release)
  FDI_VERIFY_RUN_ID        run identifier (default: UTC timestamp + PID; required for cleanup)
  FDI_VERIFY_EVIDENCE_DIR  evidence root directory (default: /tmp/fdi-verify-evidence)
EOF
}

resolve_repo_root() {
  local script_dir root
  script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
  if root="$(git -C "$script_dir" rev-parse --show-toplevel 2>/dev/null)" && [[ -n "$root" ]]; then
    printf '%s\n' "$root"
  else
    (cd -- "$script_dir/../../../.." && pwd -P)
  fi
}

resolve_target_dir() {
  local repo_root="$1"
  local target_dir="${CARGO_TARGET_DIR:-}"
  if [[ -z "$target_dir" ]]; then
    printf '%s/target\n' "$repo_root"
  elif [[ "$target_dir" == /* ]]; then
    strip_trailing_slash "$target_dir"
  else
    strip_trailing_slash "$repo_root/$target_dir"
  fi
}

read_expected_version() {
  local cargo_toml="$1"
  local version
  [[ -r "$cargo_toml" ]] || die "cannot read $cargo_toml"
  version="$(awk '
    /^[[:space:]]*\[package\][[:space:]]*(#.*)?$/ { in_pkg = 1; next }
    /^[[:space:]]*\[/ { if (in_pkg) exit }
    in_pkg && /^[[:space:]]*version[[:space:]]*=[[:space:]]*"[^"]+"/ {
      sub(/^[^"]*"/, "")
      sub(/".*$/, "")
      print
      exit
    }
  ' "$cargo_toml")"
  [[ -n "$version" ]] || die "failed to parse [package] version from $cargo_toml"
  printf '%s\n' "$version"
}

validate_profile() {
  local profile="$1"
  case "$profile" in
    release|debug) ;;
    *) die "invalid profile '$profile' (expected release or debug)" ;;
  esac
}

validate_ident() {
  local label="$1"
  local value="$2"
  if [[ -z "$value" || ! "$value" =~ ^[A-Za-z0-9._-]+$ || "$value" == "." || "$value" == *".."* ]]; then
    die "invalid $label '$value' (must match ^[A-Za-z0-9._-]+$ and not be '.' or contain '..')"
  fi
}

validate_non_empty() {
  local label="$1"
  local value="$2"
  [[ -n "$value" ]] || die "$label must not be empty"
}

validate_exit_code() {
  local value="$1"
  [[ "$value" =~ ^[0-9]+$ ]] || die "invalid --expect-exit '$value' (expected non-negative integer)"
}

strip_trailing_slash() {
  local p="$1"
  while [[ "$p" != "/" && "$p" == */ ]]; do
    p="${p%/}"
  done
  printf '%s\n' "$p"
}

normalize_path() {
  local p="$1"
  if command -v realpath >/dev/null 2>&1; then
    realpath -m -- "$p" 2>/dev/null || strip_trailing_slash "$p"
  else
    strip_trailing_slash "$p"
  fi
}

ensure_disjoint_dirs() {
  local work_dir="$1"
  local evidence_dir="$2"
  local norm_work norm_ev
  norm_work="$(normalize_path "$work_dir")"
  norm_ev="$(normalize_path "$evidence_dir")"
  if [[ "$norm_work" == "$norm_ev" || "$norm_ev" == "$norm_work/"* || "$norm_work" == "$norm_ev/"* ]]; then
    die "work_dir ($work_dir) and evidence_dir ($evidence_dir) must not overlap"
  fi
}

cmd_launch() {
  local profile="${FDI_VERIFY_PROFILE:-release}"
  local run_id="${FDI_VERIFY_RUN_ID:-$(date -u +%Y%m%dT%H%M%SZ)-$$}"
  local evidence_root="${FDI_VERIFY_EVIDENCE_DIR:-/tmp/fdi-verify-evidence}"

  while [[ $# -gt 0 ]]; do
    case "$1" in
      --profile)
        [[ $# -ge 2 ]] || die "missing value for --profile"
        profile="$2"
        shift 2
        ;;
      --run-id)
        [[ $# -ge 2 ]] || die "missing value for --run-id"
        run_id="$2"
        shift 2
        ;;
      --evidence-root)
        [[ $# -ge 2 ]] || die "missing value for --evidence-root"
        evidence_root="$2"
        shift 2
        ;;
      -h|--help)
        usage
        exit 0
        ;;
      *)
        die "unknown argument for launch: $1"
        ;;
    esac
  done

  validate_profile "$profile"
  validate_ident "run-id" "$run_id"
  validate_non_empty "evidence-root" "$evidence_root"
  evidence_root="$(strip_trailing_slash "$evidence_root")"

  local repo_root target_dir expected_version fdi_bin work_dir evidence_dir actual_version
  repo_root="$(resolve_repo_root)"
  target_dir="$(resolve_target_dir "$repo_root")"
  expected_version="$(read_expected_version "$repo_root/Cargo.toml")"
  fdi_bin="$target_dir/$profile/fdi"
  work_dir="/tmp/fdi-verify-work-$run_id"
  evidence_dir="$evidence_root/$run_id"
  ensure_disjoint_dirs "$work_dir" "$evidence_dir"

  if [[ "$profile" == "release" ]]; then
    (cd -- "$repo_root" && cargo build --release --locked >&2)
  else
    (cd -- "$repo_root" && cargo build --locked >&2)
  fi

  [[ -x "$fdi_bin" ]] || die "built binary is missing or not executable: $fdi_bin"
  mkdir -p -- "$work_dir" "$evidence_dir"

  actual_version="$("$fdi_bin" --version)"
  if [[ "$actual_version" != "fditools $expected_version" ]]; then
    die "version mismatch: expected 'fditools $expected_version', got '$actual_version'"
  fi

  printf 'RUN_ID=%s\n' "$run_id"
  printf 'PROFILE=%s\n' "$profile"
  printf 'FDI_BIN=%s\n' "$fdi_bin"
  printf 'WORK_DIR=%s\n' "$work_dir"
  printf 'EVIDENCE_DIR=%s\n' "$evidence_dir"
}

cmd_doctor() {
  local profile="${FDI_VERIFY_PROFILE:-release}"

  while [[ $# -gt 0 ]]; do
    case "$1" in
      --profile)
        [[ $# -ge 2 ]] || die "missing value for --profile"
        profile="$2"
        shift 2
        ;;
      -h|--help)
        usage
        exit 0
        ;;
      *)
        die "unknown argument for doctor: $1"
        ;;
    esac
  done

  validate_profile "$profile"

  local repo_root target_dir expected_version fdi_bin
  repo_root="$(resolve_repo_root)"
  target_dir="$(resolve_target_dir "$repo_root")"
  expected_version="$(read_expected_version "$repo_root/Cargo.toml")"
  fdi_bin="$target_dir/$profile/fdi"

  local failed=0
  local bin_ok=0

  if [[ -x "$fdi_bin" ]]; then
    printf 'OK binary: %s\n' "$fdi_bin"
    bin_ok=1
  else
    printf 'FAIL binary: %s not found or not executable\n' "$fdi_bin"
    failed=1
  fi

  if [[ "$bin_ok" -eq 1 ]]; then
    local actual_version=""
    if actual_version="$("$fdi_bin" --version 2>&1)" && [[ "$actual_version" == "fditools $expected_version" ]]; then
      printf 'OK version: %s\n' "$actual_version"
    else
      printf "FAIL version: expected 'fditools %s', got '%s'\n" "$expected_version" "$actual_version"
      failed=1
    fi

    local newer=""
    if newer="$(find "$repo_root/src" "$repo_root/Cargo.toml" -type f -newer "$fdi_bin" 2>&1)"; then
      if [[ -z "$newer" ]]; then
        printf 'OK freshness: binary is up to date with src and Cargo.toml\n'
      else
        local newer_list
        newer_list="$(printf '%s\n' "$newer" | LC_ALL=C sort | awk 'NR>1{printf ", "} {printf "%s", $0}')"
        printf 'FAIL freshness: binary is older than %s\n' "$newer_list"
        failed=1
      fi
    else
      printf 'FAIL freshness: unable to inspect src and Cargo.toml (%s)\n' "$newer"
      failed=1
    fi
  else
    printf 'FAIL version: skipped because binary is unavailable\n'
    printf 'FAIL freshness: skipped because binary is unavailable\n'
  fi

  local missing_fixtures=()
  local rel_fixture
  for rel_fixture in test_data/r1.fastq.gz test_data/r2.fastq.gz test_data/barcodes.txt; do
    if [[ ! -s "$repo_root/$rel_fixture" ]]; then
      missing_fixtures+=("$rel_fixture")
    fi
  done

  if [[ "${#missing_fixtures[@]}" -eq 0 ]]; then
    printf 'OK fixtures: test_data/r1.fastq.gz, test_data/r2.fastq.gz, test_data/barcodes.txt\n'
  else
    local missing_list
    missing_list="$(printf '%s\n' "${missing_fixtures[@]}" | awk 'NR>1{printf ", "} {printf "%s", $0}')"
    printf 'FAIL fixtures: missing or empty: %s\n' "$missing_list"
    failed=1
  fi

  local gzip_path=""
  if gzip_path="$(command -v gzip 2>/dev/null)"; then
    printf 'OK gzip: %s\n' "$gzip_path"
  else
    printf 'FAIL gzip: gzip not found in PATH\n'
    failed=1
  fi

  local cmake_path=""
  if cmake_path="$(command -v cmake 2>/dev/null)"; then
    printf 'OK cmake: %s\n' "$cmake_path"
  else
    printf 'WARN cmake: cmake not found in PATH (fresh libz-ng-sys builds require cmake; cached --profile debug builds still work)\n'
  fi

  if command -v python3 >/dev/null 2>&1 && python3 -c 'import pysam' >/dev/null 2>&1; then
    printf 'OK methyl-fixtures: python3 (pysam)\n'
  elif command -v uv >/dev/null 2>&1 && uv run --offline --with pysam python3 -c 'import pysam' >/dev/null 2>&1; then
    printf 'OK methyl-fixtures: uv offline pysam\n'
  else
    printf 'WARN methyl-fixtures: pysam unavailable via python3 or offline uv (methyl-extract synthetic fixtures require pysam; cell-barcode verification still works)\n'
  fi

  return "$failed"
}

cmd_run() {
  local profile="${FDI_VERIFY_PROFILE:-release}"
  local run_id="${FDI_VERIFY_RUN_ID:-$(date -u +%Y%m%dT%H%M%SZ)-$$}"
  local evidence_root="${FDI_VERIFY_EVIDENCE_DIR:-/tmp/fdi-verify-evidence}"
  local feature_id=""
  local step_id=""
  local expect_exit=""
  local has_expect_exit=0
  local fdi_args=()

  while [[ $# -gt 0 ]]; do
    case "$1" in
      --profile)
        [[ $# -ge 2 ]] || die "missing value for --profile"
        profile="$2"
        shift 2
        ;;
      --run-id)
        [[ $# -ge 2 ]] || die "missing value for --run-id"
        run_id="$2"
        shift 2
        ;;
      --evidence-root)
        [[ $# -ge 2 ]] || die "missing value for --evidence-root"
        evidence_root="$2"
        shift 2
        ;;
      --feature)
        [[ $# -ge 2 ]] || die "missing value for --feature"
        feature_id="$2"
        shift 2
        ;;
      --step)
        [[ $# -ge 2 ]] || die "missing value for --step"
        step_id="$2"
        shift 2
        ;;
      --expect-exit)
        [[ $# -ge 2 ]] || die "missing value for --expect-exit"
        expect_exit="$2"
        has_expect_exit=1
        shift 2
        ;;
      -h|--help)
        usage
        exit 0
        ;;
      --)
        shift
        fdi_args=("$@")
        break
        ;;
      -*)
        die "unknown option for run: $1 (pass '--' before fdi flags)"
        ;;
      *)
        fdi_args=("$@")
        break
        ;;
    esac
  done

  validate_profile "$profile"
  validate_ident "run-id" "$run_id"
  validate_non_empty "evidence-root" "$evidence_root"
  evidence_root="$(strip_trailing_slash "$evidence_root")"
  validate_ident "feature" "$feature_id"
  validate_ident "step" "$step_id"
  if [[ "$has_expect_exit" -eq 1 ]]; then
    validate_exit_code "$expect_exit"
  fi

  local repo_root target_dir fdi_bin work_dir evidence_dir step_dir
  repo_root="$(resolve_repo_root)"
  target_dir="$(resolve_target_dir "$repo_root")"
  fdi_bin="$target_dir/$profile/fdi"
  work_dir="/tmp/fdi-verify-work-$run_id"
  evidence_dir="$evidence_root/$run_id"
  ensure_disjoint_dirs "$work_dir" "$evidence_dir"

  [[ -x "$fdi_bin" ]] || die "binary is missing or not executable: $fdi_bin"

  step_dir="$evidence_dir/$feature_id/$step_id"
  mkdir -p -- "$work_dir" "$step_dir"

  {
    printf '%q' "$fdi_bin"
    local arg
    for arg in ${fdi_args[@]+"${fdi_args[@]}"}; do
      printf ' %q' "$arg"
    done
    printf '\n'
  } > "$step_dir/command.txt"

  local timestamp_utc bin_version rc=0
  timestamp_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  bin_version="$("$fdi_bin" --version 2>/dev/null || printf 'unknown')"
  bin_version="${bin_version%%$'\n'*}"

  if "$fdi_bin" ${fdi_args[@]+"${fdi_args[@]}"} > "$step_dir/stdout.txt" 2> "$step_dir/stderr.txt"; then
    rc=0
  else
    rc=$?
  fi

  printf '%s\n' "$rc" > "$step_dir/exit_code.txt"
  cat > "$step_dir/meta.txt" <<EOF
timestamp_utc=$timestamp_utc
run_id=$run_id
profile=$profile
binary=$fdi_bin
version=$bin_version
feature=$feature_id
step=$step_id
work_dir=$work_dir
exit_code=$rc
EOF

  printf 'EVIDENCE_STEP_DIR=%s\n' "$step_dir"
  printf 'EXIT_CODE=%s\n' "$rc"

  if [[ "$has_expect_exit" -eq 1 ]]; then
    if [[ "$rc" -eq "$expect_exit" ]]; then
      return 0
    fi
    printf 'error: expected exit code %s, got %s\n' "$expect_exit" "$rc" >&2
    return 1
  fi

  return "$rc"
}

cmd_cleanup() {
  local run_id="${FDI_VERIFY_RUN_ID:-}"
  local evidence_root="${FDI_VERIFY_EVIDENCE_DIR:-/tmp/fdi-verify-evidence}"

  while [[ $# -gt 0 ]]; do
    case "$1" in
      --run-id)
        [[ $# -ge 2 ]] || die "missing value for --run-id"
        run_id="$2"
        shift 2
        ;;
      --evidence-root)
        [[ $# -ge 2 ]] || die "missing value for --evidence-root"
        evidence_root="$2"
        shift 2
        ;;
      -h|--help)
        usage
        exit 0
        ;;
      *)
        die "unknown argument for cleanup: $1"
        ;;
    esac
  done

  [[ -n "$run_id" ]] || die "cleanup requires --run-id or FDI_VERIFY_RUN_ID"
  validate_ident "run-id" "$run_id"
  validate_non_empty "evidence-root" "$evidence_root"
  evidence_root="$(strip_trailing_slash "$evidence_root")"

  local work_dir evidence_dir exists_state
  work_dir="/tmp/fdi-verify-work-$run_id"
  evidence_dir="$evidence_root/$run_id"
  ensure_disjoint_dirs "$work_dir" "$evidence_dir"

  rm -rf -- "$work_dir"

  if [[ -d "$evidence_dir" ]]; then
    exists_state="true"
  else
    exists_state="false"
  fi

  printf 'REMOVED_WORK_DIR=%s\n' "$work_dir"
  printf 'PRESERVED_EVIDENCE_DIR=%s\n' "$evidence_dir"
  printf 'EVIDENCE_DIR_EXISTS=%s\n' "$exists_state"
}

main() {
  if [[ $# -eq 0 ]]; then
    usage >&2
    exit 1
  fi

  local subcommand="$1"
  shift

  case "$subcommand" in
    launch) cmd_launch "$@" ;;
    doctor) cmd_doctor "$@" ;;
    run) cmd_run "$@" ;;
    cleanup) cmd_cleanup "$@" ;;
    -h|--help|help) usage ;;
    *) die "unknown subcommand: $subcommand" ;;
  esac
}

main "$@"
