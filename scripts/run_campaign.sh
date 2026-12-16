#!/bin/bash
# Opt-in 5th-campaign entrypoint (FoldFix Phase 2, Task 2.4).
#
# This script is not run by the canonical run_all_benchmarks.sh / aws_run_all.sh
# flow: it is a separate, opt-in wrapper that adds the campaign-specific
# fail-closed gates (Linux+taskset, IMDSv2 instance/region, clean git tree,
# Release build with BUILD_TESTS=ON, an 18-test CTest manifest), runs the
# CTest suite and the smoke_gate --enforce gate before any benchmark grid,
# then runs the comparison grid in the user-selected --order, and finally
# exports proof_sizes.csv. See docs/superpowers/plans/2026-09-10-foldfix.md
# Task 2.4 and docs/Request_FoldFix_260910.md §6 for the full contract.
#
# There are no test-only bypass switches here: scripts/test_campaign_script.sh
# exercises this exact code path by substituting uname/curl/taskset/ctest on
# PATH, not by adding environment overrides to this script.
set -euo pipefail

script=${BASH_SOURCE[0]}
while [ -h "$script" ]; do
  script_dir=$(cd -P -- "$(dirname -- "$script")" && pwd)
  link=$(readlink -- "$script")
  if [[ "$link" = /* ]]; then
    script=$link
  else
    script="$script_dir/$link"
  fi
done
dev=$(cd -P -- "$(dirname -- "$script")/.." && pwd)

usage() {
  echo "Usage: $0 --order=m1-once|m1-twice [--cpu N] BUILD_DIR NEW_OUTPUT_DIR" >&2
}

order=
cpu=1
positional=()
while [ "$#" -gt 0 ]; do
  case "$1" in
    --order=*)
      order=${1#--order=}
      shift
      ;;
    --cpu)
      [ "$#" -ge 2 ] || { usage; exit 64; }
      cpu=$2
      shift 2
      ;;
    --)
      shift
      while [ "$#" -gt 0 ]; do
        positional+=("$1")
        shift
      done
      ;;
    --*)
      echo "Unknown option: $1" >&2
      usage
      exit 64
      ;;
    *)
      positional+=("$1")
      shift
      ;;
  esac
done

case "$order" in
  m1-once|m1-twice) ;;
  *)
    echo "run_campaign.sh: --order=m1-once|m1-twice is mandatory with no default" \
         "(Request_FoldFix_260910.md §6: the M1-duplication question is still open;" \
         "see docs/superpowers/plans/2026-09-10-foldfix.md, Unresolved inputs #1)" >&2
    usage
    exit 64
    ;;
esac

[[ "$cpu" =~ ^[0-9]+$ ]] || {
  echo "--cpu must be a non-negative integer, got '$cpu'" >&2
  exit 64
}

[ "${#positional[@]}" -eq 2 ] || { usage; exit 64; }
build_arg=${positional[0]}
out=${positional[1]}

# --- Preflight 1/6: campaign host is Linux with taskset available -----------
[ "$(uname -s)" = Linux ] || {
  echo "run_campaign.sh requires Linux (uname -s != Linux); it is not meant to" \
       "run the real pipeline on this host" >&2
  exit 1
}
command -v taskset >/dev/null 2>&1 || {
  echo "taskset not found on PATH (util-linux required on the campaign host)" >&2
  exit 1
}

# --- Preflight 2/6: IMDSv2 instance type and region --------------------------
command -v curl >/dev/null 2>&1 || {
  echo "curl not found on PATH (required for IMDSv2 metadata)" >&2
  exit 1
}
imds_token=$(curl -sS --connect-timeout 2 --max-time 5 -X PUT \
  "http://169.254.169.254/latest/api/token" \
  -H "X-aws-ec2-metadata-token-ttl-seconds: 21600") || {
  echo "IMDSv2 token request failed" >&2
  exit 1
}
[ -n "$imds_token" ] || {
  echo "IMDSv2 token request returned an empty token" >&2
  exit 1
}
instance_type=$(curl -sS --connect-timeout 2 --max-time 5 \
  -H "X-aws-ec2-metadata-token: $imds_token" \
  "http://169.254.169.254/latest/meta-data/instance-type") || {
  echo "IMDSv2 instance-type request failed" >&2
  exit 1
}
region=$(curl -sS --connect-timeout 2 --max-time 5 \
  -H "X-aws-ec2-metadata-token: $imds_token" \
  "http://169.254.169.254/latest/meta-data/placement/region") || {
  echo "IMDSv2 region request failed" >&2
  exit 1
}
[ "$instance_type" = "c8a.2xlarge" ] || {
  echo "Wrong instance type: '$instance_type' (campaign requires exactly c8a.2xlarge)" >&2
  exit 1
}
[ "$region" = "us-east-1" ] || {
  echo "Wrong region: '$region' (campaign requires exactly us-east-1)" >&2
  exit 1
}

# --- Preflight 3/6: clean git tree, record the launch commit -----------------
git -C "$dev" rev-parse --is-inside-work-tree >/dev/null 2>&1 || {
  echo "Source tree is not a git work tree: $dev" >&2
  exit 1
}
[ -z "$(git -C "$dev" status --porcelain)" ] || {
  echo "Source tree is not clean (git status --porcelain is non-empty);" \
       "commit or clean up before launching the campaign" >&2
  exit 1
}
commit_hash=$(git -C "$dev" rev-parse HEAD)

# --- Preflight 4/6: Release build dir, BUILD_TESTS=ON, all nine executables -
build=$(cd -- "$build_arg" && pwd -P)
cache="$build/CMakeCache.txt"
[ -f "$cache" ] || {
  echo "Missing CMake cache: $cache" >&2
  exit 1
}
build_type=$(sed -n 's/^CMAKE_BUILD_TYPE:STRING=//p' "$cache")
[ "$build_type" = Release ] || {
  echo "Campaign requires a Release build (CMAKE_BUILD_TYPE='$build_type')" >&2
  exit 1
}
build_tests=$(sed -n 's/^BUILD_TESTS:BOOL=//p' "$cache")
[ "$build_tests" = ON ] || {
  echo "Campaign requires BUILD_TESTS:BOOL=ON (got '$build_tests'); refusing an" \
       "OFF or absent test build" >&2
  exit 1
}
source_dir=$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' "$cache")
[ -n "$source_dir" ] || {
  echo "Build cache has no CMAKE_HOME_DIRECTORY entry: $cache" >&2
  exit 1
}
source_dir=$(cd -- "$source_dir" && pwd -P)
[ "$source_dir" = "$dev" ] || {
  echo "Build belongs to another source directory" >&2
  exit 1
}
required_execs=(
  aic_comparison
  acc_intersection_comparison
  full_intersection_comparison
  acc_union_comparison
  full_union_comparison
  vsi_verify_breakdown
  smoke_gate
  vsu_verify_breakdown
  proof_sizes_export
)
for exe in "${required_execs[@]}"; do
  [ -x "$build/benchmarks/$exe" ] || {
    echo "Missing executable: $build/benchmarks/$exe" >&2
    exit 1
  }
done

# --- Preflight 5/6: CTest manifest must list exactly 18 tests ----------------
manifest=$(ctest --test-dir "$build" -N) || {
  echo "ctest -N (test manifest query) failed" >&2
  exit 1
}
manifest_total=$(printf '%s\n' "$manifest" | sed -n 's/^Total Tests: //p' | tail -n1)
[ "$manifest_total" = "18" ] || {
  echo "Expected exactly 18 tests in the CTest manifest, found '$manifest_total'" >&2
  exit 1
}
printf '%s\n' "$manifest" | grep -q 'test_vso_intverify_fold' || {
  echo "CTest manifest is missing test_vso_intverify_fold" >&2
  exit 1
}

# --- Preflight 6/6: output directory must not already exist -----------------
if [ -e "$out" ] || [ -L "$out" ]; then
  echo "Refusing existing output path: $out" >&2
  exit 1
fi
mkdir -p -- "$(dirname -- "$out")"
mkdir -- "$out"
out=$(cd -- "$out" && pwd -P)

# Tolerant probe helper (same pattern as run_all_benchmarks.sh): records the
# command and its output, but a missing/failing optional probe is recorded
# and does not abort the campaign.
probe() {
  printf '\n###'
  printf ' %s' "$@"
  printf '\n'
  if "$@"; then
    :
  else
    local rc=$?
    printf 'unavailable or failed (exit %s)\n' "$rc"
  fi
}

{
  printf 'order=%s\n' "$order"
  printf 'source=%s\nbuild=%s\nbuild_type=%s\n' "$dev" "$build" "$build_type"
  printf 'OMP_NUM_THREADS=1\n'
  printf 'instance_type=%s\n' "$instance_type"
  printf 'region=%s\n' "$region"
  printf 'taskset_cpu=%s\n' "$cpu"
  printf 'git_commit=%s\n' "$commit_hash"
  printf 'date_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  probe date -u
  probe uname -a
  probe cat /etc/os-release
  probe lscpu
  probe cmake --version
  compiler=$(sed -n 's/^CMAKE_CXX_COMPILER:FILEPATH=//p' "$cache")
  if [ -n "$compiler" ]; then
    probe "$compiler" --version
  fi
  probe pkg-config --modversion gmp openssl
} >"$out/env.txt" 2>&1

export OMP_NUM_THREADS=1

run_step() {
  local run_id=$1
  shift
  printf 'START %s\n' "$run_id" >>"$out/run.log"
  if "$@" >"$out/$run_id.stdout.txt" 2>"$out/$run_id.stderr.txt"; then
    printf 'DONE %s exit=0\n' "$run_id" >>"$out/run.log"
  else
    local rc=$?
    printf 'FAILED %s exit=%s\n' "$run_id" "$rc" >>"$out/run.log"
    echo "$run_id failed; see $out" >&2
    exit "$rc"
  fi
}

# Fail-closed gate: full CTest suite (incl. T-F1), then the smoke_gate
# --enforce gate. Both must pass before any benchmark in the grid runs.
run_step ctest \
  ctest --test-dir "$build" --no-tests=error --output-on-failure

run_step smoke_gate \
  taskset -c "$cpu" "$build/benchmarks/smoke_gate" --enforce

comparisons=(
  aic_comparison
  acc_intersection_comparison
  full_intersection_comparison
  acc_union_comparison
  full_union_comparison
)

case "$order" in
  m1-once)
    # 5 comparison benches -> vsi_verify_breakdown (M1)
    for b in "${comparisons[@]}"; do
      run_step "$b" taskset -c "$cpu" "$build/benchmarks/$b"
    done
    run_step vsi_verify_breakdown \
      taskset -c "$cpu" "$build/benchmarks/vsi_verify_breakdown"
    ;;
  m1-twice)
    # canonical six (existing runner order, M1 included) -> vsi_verify_breakdown again
    for b in "${comparisons[@]}" vsi_verify_breakdown; do
      run_step "$b" taskset -c "$cpu" "$build/benchmarks/$b"
    done
    run_step vsi_verify_breakdown_repeat \
      taskset -c "$cpu" "$build/benchmarks/vsi_verify_breakdown"
    ;;
esac

# vsu_verify_breakdown (M3) always follows the M1 step(s) in both orders.
run_step vsu_verify_breakdown \
  taskset -c "$cpu" "$build/benchmarks/vsu_verify_breakdown"

# proof_sizes_export writes the campaign CSV directly, not a run-id stdout file.
printf 'START %s\n' proof_sizes_export >>"$out/run.log"
if taskset -c "$cpu" "$build/benchmarks/proof_sizes_export" \
    >"$out/proof_sizes.csv" 2>"$out/proof_sizes_export.stderr.txt"; then
  printf 'DONE %s exit=0\n' proof_sizes_export >>"$out/run.log"
else
  rc=$?
  printf 'FAILED %s exit=%s\n' proof_sizes_export "$rc" >>"$out/run.log"
  echo "proof_sizes_export failed; see $out" >&2
  exit "$rc"
fi

printf 'ALL DONE\n' >>"$out/run.log"
printf 'Results: %s\n' "$out"
