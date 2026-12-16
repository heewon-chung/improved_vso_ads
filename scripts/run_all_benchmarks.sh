#!/bin/bash
set -euo pipefail

if [ "$#" -ne 3 ]; then
  echo "Usage: $0 --quick|--full BUILD_DIR NEW_OUTPUT_DIR" >&2
  exit 64
fi

mode=$1
case "$mode" in
  --quick) args=(--quick); repetitions=1 ;;
  --full)  args=();        repetitions=10 ;;
  *) echo "Invalid mode: $mode" >&2; exit 64 ;;
esac

export OMP_NUM_THREADS=1
dev=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
build=$(cd -- "$2" && pwd -P)
cache="$build/CMakeCache.txt"
[ -f "$cache" ] || {
  echo "Missing CMake cache: $cache" >&2
  exit 1
}

build_type=$(sed -n 's/^CMAKE_BUILD_TYPE:STRING=//p' "$cache")
source_dir=$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' "$cache")
[ -n "$source_dir" ] || exit 1
source_dir=$(cd -- "$source_dir" && pwd -P)
[ "$source_dir" = "$dev" ] || {
  echo "Build belongs to another source directory" >&2
  exit 1
}

if [ "$mode" = --full ] && [ "$build_type" != Release ]; then
  echo "Full benchmark execution requires a Release build" >&2
  exit 1
fi

benches=(
  aic_comparison
  acc_intersection_comparison
  full_intersection_comparison
  acc_union_comparison
  full_union_comparison
  vsi_verify_breakdown
)

for b in "${benches[@]}"; do
  [ -x "$build/benchmarks/$b" ] || {
    echo "Missing executable: $build/benchmarks/$b" >&2
    exit 1
  }
done

out=$3
if [ -e "$out" ] || [ -L "$out" ]; then
  echo "Refusing existing output path: $out" >&2
  exit 1
fi
mkdir -p -- "$(dirname -- "$out")"
mkdir -- "$out"
out=$(cd -- "$out" && pwd -P)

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
  printf 'mode=%s\nrepetitions=%s\n' "$mode" "$repetitions"
  printf 'source=%s\nbuild=%s\nbuild_type=%s\n' \
    "$dev" "$build" "$build_type"
  printf 'OMP_NUM_THREADS=%s\n' "$OMP_NUM_THREADS"
  probe date -u
  probe uname -a
  probe sw_vers
  probe sysctl -n machdep.cpu.brand_string hw.ncpu
  probe cmake --version
  compiler=$(sed -n 's/^CMAKE_CXX_COMPILER:FILEPATH=//p' "$cache")
  if [ -n "$compiler" ]; then
    probe "$compiler" --version
  fi
  probe pkg-config --modversion gmp openssl
  probe brew list --versions pbc gmp openssl@3 libomp

  if command -v git >/dev/null 2>&1 &&
     git -C "$dev" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    probe git -C "$dev" rev-parse HEAD
    probe git -C "$dev" status --short
  else
    printf '\ngit=unavailable-or-non-Git-workspace\n'
  fi
} >"$out/env.txt" 2>&1

cp -- "$cache" "$out/CMakeCache.txt"

for b in "${benches[@]}"; do
  printf 'START %s\n' "$b" >>"$out/run.log"
  if "$build/benchmarks/$b" "${args[@]}" \
      >"$out/$b.stdout.txt" 2>"$out/$b.stderr.txt"; then
    printf 'DONE %s exit=0\n' "$b" >>"$out/run.log"
  else
    rc=$?
    printf 'FAILED %s exit=%s\n' "$b" "$rc" >>"$out/run.log"
    echo "$b failed; see $out" >&2
    exit "$rc"
  fi
done

printf 'ALL DONE\n' >>"$out/run.log"
printf 'Results: %s\n' "$out"
