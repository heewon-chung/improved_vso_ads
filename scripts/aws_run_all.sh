#!/bin/bash
# Run the canonical six-benchmark runner on an AWS build.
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

mode=--full
if [ "$#" -gt 0 ]; then
  case "$1" in
    --quick|--full)
      mode=$1
      shift
      ;;
    --*)
      echo "Invalid mode: $1" >&2
      exit 64
      ;;
  esac
fi
if [ "$#" -gt 2 ]; then
  echo "Usage: $0 [--quick|--full] [BUILD_DIR [NEW_OUTPUT_DIR]]" >&2
  exit 64
fi
if [ "$#" -gt 0 ] && [[ "$1" == --* ]]; then
  echo "Invalid build directory: $1" >&2
  exit 64
fi
if [ "$#" -gt 1 ] && [[ "$2" == --* ]]; then
  echo "Invalid output directory: $2" >&2
  exit 64
fi

build=${1:-$dev/build}
out=${2:-$dev/benchmark_result/$(date -u +%Y%m%dT%H%M%SZ)-aws-benchmark}
exec bash "$dev/scripts/run_all_benchmarks.sh" "$mode" "$build" "$out"
