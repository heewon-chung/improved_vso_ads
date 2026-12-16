#!/bin/bash
set -euo pipefail

scripts=$(cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
for script in aws_setup.sh aws_run_all.sh run_all_benchmarks.sh; do
  bash -n "$scripts/$script"
done

tmp=$(mktemp -d "${TMPDIR:-/tmp}/vso aws scripts.XXXXXX")
trap 'rm -rf -- "$tmp"' EXIT

fail() {
  echo "FAIL: $*" >&2
  exit 1
}

write_exe() {
  local path=$1
  shift
  printf '%s\n' "$@" >"$path"
  chmod +x "$path"
}

tree="$tmp/source tree"
mkdir -p "$tree/scripts" "$tree/benchmarks" "$tree/benchmark_result"
cp "$scripts/aws_setup.sh" "$scripts/aws_run_all.sh" "$scripts/run_all_benchmarks.sh" "$tree/scripts/"

build="$tmp/build dir"
mkdir -p "$build/benchmarks"
printf 'CMAKE_BUILD_TYPE:STRING=Release\nCMAKE_HOME_DIRECTORY:INTERNAL=%s\n' \
  "$tree" >"$build/CMakeCache.txt"
order="$tmp/benchmark order.log"
export ORDER_LOG=$order

benchmarks=(aic_comparison acc_intersection_comparison full_intersection_comparison \
  acc_union_comparison full_union_comparison vsi_verify_breakdown)
for benchmark in "${benchmarks[@]}"; do
  write_exe "$build/benchmarks/$benchmark" \
    '#!/bin/sh' \
    'name=$(basename "$0")' \
    'printf "START %s\\n" "$name" >>"$ORDER_LOG"' \
    'if [ "${FAIL_BENCH:-}" = "$name" ]; then exit 23; fi' \
    'printf "END %s\\n" "$name" >>"$ORDER_LOG"'
done
expected_order="$tmp/expected benchmark order.log"
for benchmark in "${benchmarks[@]}"; do
  printf 'START %s\nEND %s\n' "$benchmark" "$benchmark"
done >"$expected_order"

quick_out="$tmp/results quick"
bash "$tree/scripts/aws_run_all.sh" --quick "$build" "$quick_out" >/dev/null
[ "$(grep -c '^DONE ' "$quick_out/run.log")" -eq 6 ] || fail "quick wrapper did not run all benchmarks"
grep -q '^ALL DONE$' "$quick_out/run.log" || fail "quick wrapper did not finish"
cmp -s "$expected_order" "$order" || fail "benchmarks were not strictly START/END sequential"

full_out="$tmp/results full"
bash "$tree/scripts/aws_run_all.sh" "$build" "$full_out" >/dev/null
grep -q '^repetitions=10$' "$full_out/env.txt" || fail "wrapper default is not full"

bash "$tree/scripts/aws_run_all.sh" --quick "$build" >/dev/null
default_dirs=("$tree"/benchmark_result/*)
[ "${#default_dirs[@]}" -eq 1 ] || fail "default run created unexpected output count"
default_name=${default_dirs[0]##*/}
[[ "$default_name" =~ ^[0-9]{8}T[0-9]{6}Z-aws-benchmark$ ]] || \
  fail "default output name does not follow UTC-environment-purpose grammar"
grep -q '^ALL DONE$' "${default_dirs[0]}/run.log" || fail "default output run did not finish"

if bash "$tree/scripts/aws_run_all.sh" --bogus >/dev/null 2>&1; then
  fail "wrapper accepted an invalid mode"
else
  [ "$?" -eq 64 ] || fail "wrapper returned the wrong invalid-mode status"
fi
if bash "$tree/scripts/aws_run_all.sh" --quick "$build" "$tmp/extra args" extra >/dev/null 2>&1; then
  fail "wrapper accepted extra arguments"
else
  [ "$?" -eq 64 ] || fail "wrapper returned the wrong extra-argument status"
fi

existing_out="$tmp/results existing"
mkdir -p "$existing_out"
if bash "$tree/scripts/run_all_benchmarks.sh" --quick "$build" "$existing_out" >/dev/null 2>&1; then
  fail "runner accepted an existing output directory"
else
  [ "$?" -eq 1 ] || fail "runner returned the wrong existing-output status"
fi

dangling_out="$tmp/results dangling"
ln -s "$tmp/missing results target" "$dangling_out"
if bash "$tree/scripts/run_all_benchmarks.sh" --quick "$build" "$dangling_out" >/dev/null 2>&1; then
  fail "runner accepted a dangling output symlink"
else
  [ "$?" -eq 1 ] || fail "runner returned the wrong dangling-output status"
fi

wrong_source="$tmp/wrong source"
mkdir -p "$wrong_source"
wrong_build="$tmp/wrong source build"
mkdir -p "$wrong_build"
printf 'CMAKE_BUILD_TYPE:STRING=Release\nCMAKE_HOME_DIRECTORY:INTERNAL=%s\n' \
  "$wrong_source" >"$wrong_build/CMakeCache.txt"
wrong_out="$tmp/results wrong source"
if bash "$tree/scripts/run_all_benchmarks.sh" --quick "$wrong_build" "$wrong_out" >/dev/null 2>&1; then
  fail "runner accepted a build from another source"
else
  [ "$?" -eq 1 ] || fail "runner returned the wrong source-mismatch status"
fi

debug_build="$tmp/debug build"
mkdir -p "$debug_build"
printf 'CMAKE_BUILD_TYPE:STRING=Debug\nCMAKE_HOME_DIRECTORY:INTERNAL=%s\n' \
  "$tree" >"$debug_build/CMakeCache.txt"
debug_out="$tmp/results debug full"
if bash "$tree/scripts/run_all_benchmarks.sh" --full "$debug_build" "$debug_out" >/dev/null 2>&1; then
  fail "runner accepted --full for a Debug build"
else
  [ "$?" -eq 1 ] || fail "runner returned the wrong Debug/full status"
fi
[ ! -e "$debug_out" ] && [ ! -L "$debug_out" ] || fail "Debug/full created output"

for caller in run_all_benchmarks.sh aws_run_all.sh; do
  : >"$order"
  output="$tmp/results failure ${caller%.sh}"
  if FAIL_BENCH=full_intersection_comparison bash "$tree/scripts/$caller" \
      --quick "$build" "$output" >/dev/null 2>&1; then
    fail "$caller masked benchmark failure"
  else
    rc=$?
    [ "$rc" -eq 23 ] || fail "$caller returned $rc instead of 23"
  fi
  grep -q '^FAILED full_intersection_comparison exit=23$' "$output/run.log" || \
    fail "$caller omitted FAILED record"
  ! grep -q '^ALL DONE$' "$output/run.log" || fail "$caller emitted ALL DONE after failure"
  ! grep -q '^START acc_union_comparison$' "$order" || \
    fail "$caller ran a benchmark after failure"
done

mock_bin="$tmp/mock bin"
mkdir -p "$mock_bin"
setup_log="$tmp/setup.log"
export MOCK_LOG=$setup_log

write_exe "$mock_bin/sudo" \
  '#!/bin/sh' \
  'printf "sudo %s\\n" "$*" >>"$MOCK_LOG"' \
  'exec "$@"'
for command in apt-get make ldconfig; do
  write_exe "$mock_bin/$command" \
    '#!/bin/sh' \
    'printf "'"$command"' %s\\n" "$*" >>"$MOCK_LOG"'
done
write_exe "$mock_bin/nproc" '#!/bin/sh' 'printf "2\\n"'
write_exe "$mock_bin/wget" \
  '#!/bin/sh' \
  'out=' \
  'while [ "$#" -gt 0 ]; do' \
  '  if [ "$1" = "-O" ]; then out=$2; shift 2; else shift; fi' \
  'done' \
  'printf archive >"$out"'
write_exe "$mock_bin/tar" \
  '#!/bin/sh' \
  'dest=.' \
  'while [ "$#" -gt 0 ]; do' \
  '  if [ "$1" = "-C" ]; then dest=$2; shift 2; else shift; fi' \
  'done' \
  'mkdir -p "$dest/pbc-0.5.14"' \
  'printf "#!/bin/sh\\nexit 0\\n" >"$dest/pbc-0.5.14/configure"' \
  'chmod +x "$dest/pbc-0.5.14/configure"'
write_exe "$mock_bin/cmake" \
  '#!/bin/sh' \
  'case "$1" in -S) stage=configure;; --build) stage=build;; *) stage=other;; esac' \
  'printf "cmake %s\\n" "$stage" >>"$MOCK_LOG"' \
  'if [ "${MOCK_FAIL_STAGE:-}" = "$stage" ]; then exit 23; fi'
write_exe "$mock_bin/ctest" \
  '#!/bin/sh' \
  'printf "ctest\\n" >>"$MOCK_LOG"' \
  'if [ "${MOCK_FAIL_STAGE:-}" = test ]; then exit 23; fi'

setup_build="setup relative build"
setup_output="$tmp/setup success.log"
(
  cd "$tmp"
  PATH="$mock_bin:$PATH" MOCK_FAIL_STAGE= bash "$tree/scripts/aws_setup.sh" "$setup_build"
) >"$setup_output" 2>&1
grep -q '^SETUP DONE$' "$setup_output" || fail "setup success banner missing"
grep -q '^cmake configure$' "$setup_log" || fail "setup did not configure"
grep -q '^cmake build$' "$setup_log" || fail "setup did not build"
grep -q '^ctest$' "$setup_log" || fail "setup did not test"
[ -d "$tmp/$setup_build" ] || fail "relative build path was not kept outside the temp source"

for stage in configure build test; do
  : >"$setup_log"
  setup_output="$tmp/setup $stage.log"
  if (
    cd "$tmp"
    PATH="$mock_bin:$PATH" MOCK_FAIL_STAGE=$stage bash "$tree/scripts/aws_setup.sh" "$setup_build"
  ) >"$setup_output" 2>&1; then
    fail "setup masked $stage failure"
  fi
  ! grep -q '^SETUP DONE$' "$setup_output" || fail "setup announced success after $stage failure"
  case "$stage" in
    configure)
      ! grep -q '^cmake build$' "$setup_log" || fail "build ran after configure failure"
      ! grep -q '^ctest$' "$setup_log" || fail "test ran after configure failure"
      ;;
    build)
      ! grep -q '^ctest$' "$setup_log" || fail "test ran after build failure"
      ;;
    test) : ;;
  esac
done

echo "AWS script mock checks passed"
