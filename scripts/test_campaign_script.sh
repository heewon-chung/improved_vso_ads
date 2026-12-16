#!/bin/bash
# Mock (offline, PATH-stub) tests for scripts/run_campaign.sh (FoldFix Phase 2,
# Task 2.4). No AWS/network calls and no full benchmark execution: uname,
# taskset, ctest, and curl are all PATH stubs, and the "nine binaries" (the
# six canonical benches + smoke_gate + vsu_verify_breakdown +
# proof_sizes_export) are stub executables. There is no test-only bypass in
# run_campaign.sh itself: only PATH substitution is used, so the script's
# real preflight checks (OS, IMDSv2 token/header sequence, clean git tree,
# Release/BUILD_TESTS cache, 18-test manifest, output-dir refusal) and its
# real fail-closed CTest+smoke_gate-before-grid ordering are exercised as
# written.
#
# Process provenance note: run_campaign.sh was originally drafted, then
# temporarily moved aside to capture an absence-RED, then restored (not a
# strict test-first sequence). This revision's additions -- the strengthened
# argument/OMP/sentinel assertions below and the environment-probe checks --
# were written test-first against the then-unfixed production script; see
# the Phase 2 fix-1 report for the recorded RED (probe fields missing from
# env.txt) and GREEN (after the probe fix) runs.
set -euo pipefail

scripts=$(cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
bash -n "$scripts/run_campaign.sh"
bash -n "$scripts/test_campaign_script.sh"

tmp=$(mktemp -d "${TMPDIR:-/tmp}/vso campaign script.XXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
# All bare-relative scratch files below (err.txt, stdout.txt, stderr.txt) are
# written under this temp directory, never the invoking working directory.
cd -- "$tmp"

fail() {
  echo "FAIL: $*" >&2
  exit 1
}

pass() {
  echo "PASS: $*"
}

write_script() {
  local path=$1
  cat >"$path"
  chmod +x "$path"
}

nine_execs=(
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
grid_execs=(
  aic_comparison
  acc_intersection_comparison
  full_intersection_comparison
  acc_union_comparison
  full_union_comparison
  vsu_verify_breakdown
  proof_sizes_export
)

# =============================================================================
# Stub bin/ directory, prepended to PATH (shared across all cases; every stub
# reads its behavior from environment variables set per-case, and every stub
# both *records* the exact invocation it received and *rejects* (nonzero
# exit) a subset of contract violations -- OMP_NUM_THREADS != 1, smoke_gate
# without a sole "--enforce" argument, a grid/export binary given any
# argument, a CTest execution call missing --no-tests=error or
# --output-on-failure, and an IMDSv2 token request that is not a PUT with the
# TTL header or a GET whose token header doesn't match the issued token.
# This is what lets the mutation-rejection cases below work without ever
# touching a real AWS endpoint or the four frozen scripts.
# =============================================================================
stub_bin="$tmp/stub bin"
mkdir -p "$stub_bin"

write_script "$stub_bin/uname" <<'EOF'
#!/bin/sh
printf 'Linux\n'
EOF

write_script "$stub_bin/taskset" <<'EOF'
#!/bin/sh
# taskset -c CPU PROG [ARGS...] -- records one CALL line per invocation with
# the exact cpu, program basename, remaining args, and inherited OMP value,
# then execs the program (so the underlying benchmark stub still runs).
cpu=
if [ "$1" = "-c" ]; then
  cpu=$2
  shift 2
fi
prog=$1
shift
printf 'CALL cpu=%s bin=%s extra=[%s] omp=%s\n' \
  "$cpu" "$(basename "$prog")" "$*" "${OMP_NUM_THREADS:-<unset>}" >>"$TASKSET_LOG"
if [ "${OMP_NUM_THREADS:-}" != 1 ]; then
  printf 'taskset stub: OMP_NUM_THREADS must be 1, got "%s"\n' "${OMP_NUM_THREADS:-<unset>}" >&2
  exit 44
fi
exec "$prog" "$@"
EOF

write_script "$stub_bin/ctest" <<'EOF'
#!/bin/sh
# ctest --test-dir DIR -N                          (manifest query)
# ctest --test-dir DIR --no-tests=error --output-on-failure   (execution)
mode=exec
test_dir=
args="$*"
while [ "$#" -gt 0 ]; do
  case "$1" in
    -N) mode=manifest ;;
    --test-dir) test_dir=$2; shift ;;
  esac
  shift
done
printf 'CTEST_CALL mode=%s test_dir=%s args=[%s] omp=%s\n' \
  "$mode" "$test_dir" "$args" "${OMP_NUM_THREADS:-<unset>}" >>"$CTEST_ARGS_LOG"

if [ "$mode" = manifest ]; then
  total=${CTEST_TOTAL:-18}
  i=1
  while [ "$i" -le "$total" ]; do
    if [ "$i" -eq 1 ] && [ "${CTEST_INCLUDE_FOLD:-1}" = 1 ]; then
      printf '  Test #%d: test_vso_intverify_fold\n' "$i"
    else
      printf '  Test #%d: fake_test_%d\n' "$i" "$i"
    fi
    i=$((i + 1))
  done
  printf 'Total Tests: %d\n' "$total"
  exit 0
fi

case " $args " in
  *' --no-tests=error '*) : ;;
  *)
    printf 'ctest stub: missing --no-tests=error (args=[%s])\n' "$args" >&2
    exit 42
    ;;
esac
case " $args " in
  *' --output-on-failure'*) : ;;
  *)
    printf 'ctest stub: missing --output-on-failure (args=[%s])\n' "$args" >&2
    exit 42
    ;;
esac
if [ "${OMP_NUM_THREADS:-}" != 1 ]; then
  printf 'ctest stub: OMP_NUM_THREADS must be 1, got "%s"\n' "${OMP_NUM_THREADS:-<unset>}" >&2
  exit 43
fi

printf 'START ctest\n' >>"$ORDER_LOG"
if [ "${FAIL_STEP:-}" = ctest ]; then
  printf 'ctest: 17/18 tests passed, 1 failed\n'
  printf 'ctest: failure diagnostics\n' >&2
  exit 23
fi
printf 'ctest: 18/18 tests passed\n'
printf 'ctest: verbose diagnostics\n' >&2
printf 'END ctest\n' >>"$ORDER_LOG"
EOF

write_script "$stub_bin/curl" <<'EOF'
#!/bin/sh
# Mock IMDSv2 endpoint. Records every call (method, url, TTL header, token
# header) to CURL_LOG, then enforces: the token PUT must actually be a PUT
# and must carry a nonempty TTL header; the metadata GETs must carry the
# exact token this stub issued.
method=GET
url=
ttl_header=
token_header=
while [ "$#" -gt 0 ]; do
  case "$1" in
    -X)
      method=$2
      shift 2
      ;;
    -H)
      case "$2" in
        X-aws-ec2-metadata-token-ttl-seconds:*)
          ttl_header=${2#X-aws-ec2-metadata-token-ttl-seconds: }
          ;;
        X-aws-ec2-metadata-token:*)
          token_header=${2#X-aws-ec2-metadata-token: }
          ;;
      esac
      shift 2
      ;;
    --connect-timeout|--max-time)
      shift 2
      ;;
    -sS)
      shift
      ;;
    http*)
      url=$1
      shift
      ;;
    *)
      shift
      ;;
  esac
done
printf 'CALL method=%s url=%s ttl=%s token_header=%s\n' \
  "$method" "$url" "${ttl_header:-<none>}" "${token_header:-<none>}" >>"$CURL_LOG"

case "$url" in
  */api/token)
    if [ "${STUB_IMDS_FAIL_TOKEN:-0}" = 1 ]; then
      exit 1
    fi
    if [ "$method" != PUT ]; then
      printf 'curl stub: token request must use PUT, got %s\n' "$method" >&2
      exit 1
    fi
    if [ -z "$ttl_header" ]; then
      printf 'curl stub: token request missing the TTL header\n' >&2
      exit 1
    fi
    printf '%s' "${STUB_IMDS_TOKEN:-faketoken}"
    ;;
  */meta-data/instance-type)
    if [ "$method" != GET ]; then
      printf 'curl stub: instance-type request must use GET, got %s\n' "$method" >&2
      exit 1
    fi
    [ "$token_header" = "${STUB_IMDS_TOKEN:-faketoken}" ] || exit 1
    printf '%s' "${STUB_INSTANCE_TYPE:-c8a.2xlarge}"
    ;;
  */meta-data/placement/region)
    if [ "$method" != GET ]; then
      printf 'curl stub: region request must use GET, got %s\n' "$method" >&2
      exit 1
    fi
    [ "$token_header" = "${STUB_IMDS_TOKEN:-faketoken}" ] || exit 1
    printf '%s' "${STUB_REGION:-us-east-1}"
    ;;
  *)
    exit 22
    ;;
esac
EOF

# Environment-probe stubs (Task 2.4 fix 2): representative, deterministic
# stdout so env.txt content can be asserted exactly. Each is independently
# optional in production (probe() tolerates absence/failure); the mocks
# always succeed here so the happy-path assertions can check for their
# presence.
write_script "$stub_bin/cmake" <<'EOF'
#!/bin/sh
if [ "$1" = --version ]; then
  printf 'cmake version STUB.0.0\n'
  exit 0
fi
exit 1
EOF

write_script "$stub_bin/pkg-config" <<'EOF'
#!/bin/sh
printf 'stub-gmp-1.0\nstub-openssl-1.0\n'
EOF

write_script "$stub_bin/lscpu" <<'EOF'
#!/bin/sh
printf 'Architecture: stub-x86_64\nCPU(s): 8\n'
EOF

write_script "$stub_bin/stub-compiler" <<'EOF'
#!/bin/sh
printf 'stub-g++ (Stub) 0.0.0\n'
EOF

# --- Fixture builders --------------------------------------------------------

make_tree() {
  local dir=$1
  mkdir -p "$dir/scripts"
  cp "$scripts/run_campaign.sh" "$dir/scripts/run_campaign.sh"
  chmod +x "$dir/scripts/run_campaign.sh"
  git -C "$dir" init -q
  git -C "$dir" -c user.name=test -c user.email=test@example.com \
    add -A
  git -C "$dir" -c user.name=test -c user.email=test@example.com \
    commit -q -m init
}

# Generic stub body shared by all nine benchmark binaries. Branches on its
# own basename: smoke_gate requires exactly one argument, "--enforce"; every
# other binary (the five comparisons, vsi_verify_breakdown,
# vsu_verify_breakdown, proof_sizes_export) requires zero arguments (full
# mode, no --quick). Every call requires OMP_NUM_THREADS=1. Each call is
# counted per-binary-name (COUNTER_DIR/$name.count) so that two invocations
# of the same binary (the m1-twice M1 repeat) produce distinct,
# order-verifiable stdout/stderr payloads.
bench_stub_body() {
  cat <<'EOF'
#!/bin/sh
name=$(basename "$0")
if [ "$name" = smoke_gate ]; then
  if [ "$#" -ne 1 ] || [ "$1" != --enforce ]; then
    printf '%s stub: expected sole argument --enforce, got: %s\n' "$name" "$*" >&2
    exit 40
  fi
else
  if [ "$#" -ne 0 ]; then
    printf '%s stub: expected zero arguments (full mode), got: %s\n' "$name" "$*" >&2
    exit 40
  fi
fi
if [ "${OMP_NUM_THREADS:-}" != 1 ]; then
  printf '%s stub: OMP_NUM_THREADS must be 1, got "%s"\n' "$name" "${OMP_NUM_THREADS:-<unset>}" >&2
  exit 41
fi

counter_file="$COUNTER_DIR/$name.count"
count=0
[ -f "$counter_file" ] && count=$(cat "$counter_file")
count=$((count + 1))
printf '%s\n' "$count" >"$counter_file"

printf 'START %s\n' "$name" >>"$ORDER_LOG"
status=OK
rc=0
if [ "${FAIL_BENCH:-}" = "$name" ]; then
  status=FORCED_FAIL
  rc=23
fi
# pid is a fixed fixture placeholder, not the real $$: this keeps every
# sentinel line fully deterministic so assertions can use exact-line
# matching instead of a numeric wildcard.
printf 'benchmark=%s invocation=%s status=%s pid=stub-pid\n' "$name" "$count" "$status" >&2
if [ "$name" = proof_sizes_export ]; then
  if [ "$status" = OK ]; then
    printf 'config_id,operation,candidate,total_bytes\n'
    printf '%s,intersection,VSO,100\n' "$count"
  fi
else
  printf 'benchmark=%s invocation=%s status=%s pid=stub-pid\n' "$name" "$count" "$status"
fi
if [ "$status" = OK ]; then
  printf 'END %s\n' "$name" >>"$ORDER_LOG"
fi
exit "$rc"
EOF
}

make_build() {
  local dir=$1 tree=$2 build_tests=$3
  mkdir -p "$dir/benchmarks"
  {
    printf 'CMAKE_BUILD_TYPE:STRING=Release\n'
    printf 'CMAKE_HOME_DIRECTORY:INTERNAL=%s\n' "$tree"
    printf 'BUILD_TESTS:BOOL=%s\n' "$build_tests"
    printf 'CMAKE_CXX_COMPILER:FILEPATH=%s/stub-compiler\n' "$stub_bin"
  } >"$dir/CMakeCache.txt"
  for exe in "${nine_execs[@]}"; do
    bench_stub_body | write_script "$dir/benchmarks/$exe"
  done
}

run_campaign() {
  # Runs run_campaign.sh from a case-local tree/build with the stub bin
  # prepended to PATH. Case env (ORDER_LOG, TASKSET_LOG, CURL_LOG,
  # CTEST_ARGS_LOG, COUNTER_DIR, STUB_*, CTEST_*, FAIL_*) must already be
  # exported by the caller.
  PATH="$stub_bin:$PATH" bash "$tree/scripts/run_campaign.sh" "$@"
}

reset_logs() {
  : >"$order_log"
  : >"$taskset_log"
  : >"$curl_log"
  : >"$ctest_args_log"
  rm -rf -- "$counter_dir"
  mkdir -p -- "$counter_dir"
}

# check_happy_path OUT ORDER CPU EXPECTED_BUILD -- strict assertions shared
# by the real happy-path cases and the mutation-rejection cases below. Never
# calls fail()/exit itself: it prints each violation and returns 1 so a
# mutant copy of run_campaign.sh (or a deliberately corrupted artifact copy,
# in the negative checks below) can be checked without aborting the suite.
check_happy_path() {
  local out=$1 order=$2 cpu=$3 expected_build=$4
  local ok=1

  grep -q '^ALL DONE$' "$out/run.log" || { echo "run.log did not end ALL DONE"; ok=0; }

  local expected="$tmp/expected-order-$$-$RANDOM.log"
  {
    printf 'START ctest\nEND ctest\n'
    printf 'START smoke_gate\nEND smoke_gate\n'
    if [ "$order" = m1-once ]; then
      for b in aic_comparison acc_intersection_comparison full_intersection_comparison \
        acc_union_comparison full_union_comparison vsi_verify_breakdown \
        vsu_verify_breakdown proof_sizes_export; do
        printf 'START %s\nEND %s\n' "$b" "$b"
      done
    else
      for b in aic_comparison acc_intersection_comparison full_intersection_comparison \
        acc_union_comparison full_union_comparison vsi_verify_breakdown; do
        printf 'START %s\nEND %s\n' "$b" "$b"
      done
      printf 'START vsi_verify_breakdown\nEND vsi_verify_breakdown\n'
      printf 'START vsu_verify_breakdown\nEND vsu_verify_breakdown\n'
      printf 'START proof_sizes_export\nEND proof_sizes_export\n'
    fi
  } >"$expected"
  cmp -s "$expected" "$order_log" || { echo "ORDER_LOG sequence mismatch for $order"; ok=0; }
  rm -f "$expected"

  grep -q '^instance_type=c8a.2xlarge$' "$out/env.txt" || { echo "env.txt missing instance_type"; ok=0; }
  grep -q "^taskset_cpu=${cpu}\$" "$out/env.txt" || { echo "env.txt missing taskset_cpu=$cpu"; ok=0; }
  grep -Eq '^git_commit=[0-9a-f]{40}$' "$out/env.txt" || { echo "env.txt missing a 40-hex git hash"; ok=0; }

  # Environment probe pattern (fix 2): reused probe()-style block must be
  # present, tolerant, and capture representative stdout for each probe.
  grep -q '^### date -u$' "$out/env.txt" || { echo "env.txt missing the 'date -u' probe header"; ok=0; }
  grep -q '^### uname -a$' "$out/env.txt" || { echo "env.txt missing the 'uname -a' probe header"; ok=0; }
  grep -q '^### cmake --version$' "$out/env.txt" || { echo "env.txt missing the 'cmake --version' probe header"; ok=0; }
  grep -q '^cmake version STUB.0.0$' "$out/env.txt" || { echo "env.txt missing actual cmake --version payload"; ok=0; }
  grep -q 'stub-g++ (Stub) 0.0.0' "$out/env.txt" || { echo "env.txt missing the cached-compiler --version payload"; ok=0; }
  grep -q '^### pkg-config --modversion gmp openssl$' "$out/env.txt" || { echo "env.txt missing the pkg-config probe header"; ok=0; }
  grep -q '^stub-gmp-1.0$' "$out/env.txt" || { echo "env.txt missing pkg-config gmp payload"; ok=0; }
  grep -q '^### lscpu$' "$out/env.txt" || { echo "env.txt missing the lscpu probe header"; ok=0; }
  grep -q '^Architecture: stub-x86_64$' "$out/env.txt" || { echo "env.txt missing lscpu payload"; ok=0; }

  # (fix-1 rereview, finding 1a) CTest: both the -N manifest query and the
  # execution call must target exactly the fixture's build directory, and
  # carry exactly the expected argument vector -- not just the flag
  # substrings anywhere in the log.
  grep -qF "CTEST_CALL mode=manifest test_dir=${expected_build} args=[--test-dir ${expected_build} -N]" \
    "$ctest_args_log" \
    || { echo "ctest -N manifest call did not target the expected build dir '$expected_build' with the exact args [--test-dir $expected_build -N]"; ok=0; }
  grep -qF "CTEST_CALL mode=exec test_dir=${expected_build} args=[--test-dir ${expected_build} --no-tests=error --output-on-failure] omp=1" \
    "$ctest_args_log" \
    || { echo "ctest execution call did not target the expected build dir '$expected_build' with the exact args [--test-dir $expected_build --no-tests=error --output-on-failure] and OMP=1"; ok=0; }

  grep -q "^CALL cpu=${cpu} bin=smoke_gate extra=\[--enforce\] omp=1\$" "$taskset_log" \
    || { echo "smoke_gate was not invoked via taskset -c $cpu with sole arg --enforce and OMP=1"; ok=0; }

  local b
  for b in "${grid_execs[@]}"; do
    grep -q "^CALL cpu=${cpu} bin=${b} extra=\[\] omp=1\$" "$taskset_log" \
      || { echo "benchmark $b was not invoked via taskset -c $cpu with zero args and OMP=1"; ok=0; }
  done
  local vsi_calls
  vsi_calls=$(grep -c "^CALL cpu=${cpu} bin=vsi_verify_breakdown extra=\[\] omp=1\$" "$taskset_log" || true)
  if [ "$order" = m1-once ]; then
    [ "$vsi_calls" -eq 1 ] || { echo "expected exactly one vsi_verify_breakdown taskset call for m1-once, found $vsi_calls"; ok=0; }
  else
    [ "$vsi_calls" -eq 2 ] || { echo "expected exactly two vsi_verify_breakdown taskset calls for m1-twice, found $vsi_calls"; ok=0; }
  fi

  # (fix-1 rereview, finding 1c) exact, deterministic sentinel content for
  # CTest's own stdout/stderr, and for every once-invoked binary's
  # stdout/stderr (invocation=1) -- not just non-emptiness. proof_sizes_export
  # is special-cased: its stdout is the real CSV payload (no sentinel there
  # by design), so only its stderr carries the sentinel.
  grep -qxF 'ctest: 18/18 tests passed' "$out/ctest.stdout.txt" || { echo "ctest.stdout.txt missing exact pass sentinel"; ok=0; }
  grep -qxF 'ctest: verbose diagnostics' "$out/ctest.stderr.txt" || { echo "ctest.stderr.txt missing exact diagnostics sentinel"; ok=0; }

  local once_execs=(aic_comparison acc_intersection_comparison full_intersection_comparison \
    acc_union_comparison full_union_comparison vsu_verify_breakdown smoke_gate vsi_verify_breakdown)
  for b in "${once_execs[@]}"; do
    [ -e "$out/$b.stdout.txt" ] || { echo "$b.stdout.txt missing"; ok=0; }
    grep -qxF "benchmark=$b invocation=1 status=OK pid=stub-pid" "$out/$b.stdout.txt" \
      || { echo "$b.stdout.txt missing the exact invocation=1 OK sentinel"; ok=0; }
    [ -e "$out/$b.stderr.txt" ] || { echo "$b.stderr.txt missing"; ok=0; }
    grep -qxF "benchmark=$b invocation=1 status=OK pid=stub-pid" "$out/$b.stderr.txt" \
      || { echo "$b.stderr.txt missing the exact invocation=1 OK sentinel"; ok=0; }
  done
  [ -e "$out/proof_sizes_export.stderr.txt" ] || { echo "proof_sizes_export.stderr.txt missing"; ok=0; }
  grep -qxF 'benchmark=proof_sizes_export invocation=1 status=OK pid=stub-pid' "$out/proof_sizes_export.stderr.txt" \
    || { echo "proof_sizes_export.stderr.txt missing the exact invocation=1 OK sentinel"; ok=0; }

  if [ "$order" = m1-twice ]; then
    [ -e "$out/vsi_verify_breakdown_repeat.stdout.txt" ] || { echo "vsi_verify_breakdown_repeat.stdout.txt missing"; ok=0; }
    grep -qxF 'benchmark=vsi_verify_breakdown invocation=2 status=OK pid=stub-pid' \
      "$out/vsi_verify_breakdown_repeat.stdout.txt" \
      || { echo "vsi_verify_breakdown_repeat.stdout.txt missing the exact invocation=2 sentinel"; ok=0; }
    [ -e "$out/vsi_verify_breakdown_repeat.stderr.txt" ] || { echo "vsi_verify_breakdown_repeat.stderr.txt missing"; ok=0; }
    grep -qxF 'benchmark=vsi_verify_breakdown invocation=2 status=OK pid=stub-pid' \
      "$out/vsi_verify_breakdown_repeat.stderr.txt" \
      || { echo "vsi_verify_breakdown_repeat.stderr.txt missing the exact invocation=2 sentinel"; ok=0; }
    cmp -s "$out/vsi_verify_breakdown.stdout.txt" "$out/vsi_verify_breakdown_repeat.stdout.txt" \
      && { echo "first and repeat M1 stdout payloads are identical (not distinct)"; ok=0; }
    cmp -s "$out/vsi_verify_breakdown.stderr.txt" "$out/vsi_verify_breakdown_repeat.stderr.txt" \
      && { echo "first and repeat M1 stderr payloads are identical (not distinct)"; ok=0; }
    [ "$(grep -c '^DONE vsi_verify_breakdown ' "$out/run.log")" -eq 1 ] \
      || { echo "run.log should have exactly one vsi_verify_breakdown DONE entry"; ok=0; }
    [ "$(grep -c '^DONE vsi_verify_breakdown_repeat ' "$out/run.log")" -eq 1 ] \
      || { echo "run.log should have exactly one vsi_verify_breakdown_repeat DONE entry"; ok=0; }
  fi

  grep -q '^config_id,operation,candidate,total_bytes$' "$out/proof_sizes.csv" || { echo "proof_sizes.csv missing header"; ok=0; }
  [ -s "$out/proof_sizes.csv" ] || { echo "proof_sizes.csv empty"; ok=0; }

  # (fix-1 rereview, finding 1b) exact, ordered IMDSv2 sequence: PUT token
  # (with the TTL header value) -> GET instance-type -> GET region, each
  # with the correct method, URL, and the issued token in its header.
  local expected_curl="$tmp/expected-curl-$$-$RANDOM.log"
  {
    printf 'CALL method=PUT url=http://169.254.169.254/latest/api/token ttl=21600 token_header=<none>\n'
    printf 'CALL method=GET url=http://169.254.169.254/latest/meta-data/instance-type ttl=<none> token_header=%s\n' \
      "${STUB_IMDS_TOKEN:-faketoken}"
    printf 'CALL method=GET url=http://169.254.169.254/latest/meta-data/placement/region ttl=<none> token_header=%s\n' \
      "${STUB_IMDS_TOKEN:-faketoken}"
  } >"$expected_curl"
  cmp -s "$expected_curl" "$curl_log" \
    || { echo "curl call sequence/headers did not match the exact ordered PUT token -> GET instance-type -> GET region"; ok=0; }
  rm -f "$expected_curl"

  [ "$ok" -eq 1 ]
}

# =============================================================================
# Case setup common to most cases: a clean tree, a Release+BUILD_TESTS=ON
# build with all nine executables, and a correct IMDSv2/manifest stub config.
# =============================================================================
tree="$tmp/source tree"
make_tree "$tree"
build="$tmp/build dir"
make_build "$build" "$tree" ON
# run_campaign.sh resolves its BUILD_DIR argument via `cd -- ARG && pwd -P`
# before ever invoking ctest, so the expected --test-dir value used in
# check_happy_path must be that same resolved path, not the raw literal
# (they can differ if any path segment, e.g. $TMPDIR, is itself a symlink).
build_resolved=$(cd -- "$build" && pwd -P)

order_log="$tmp/order.log"
taskset_log="$tmp/taskset.log"
curl_log="$tmp/curl.log"
ctest_args_log="$tmp/ctest_args.log"
counter_dir="$tmp/counters"
export ORDER_LOG=$order_log
export TASKSET_LOG=$taskset_log
export CURL_LOG=$curl_log
export CTEST_ARGS_LOG=$ctest_args_log
export COUNTER_DIR=$counter_dir
export STUB_IMDS_TOKEN=faketoken
export STUB_INSTANCE_TYPE=c8a.2xlarge
export STUB_REGION=us-east-1
export STUB_IMDS_FAIL_TOKEN=0
export CTEST_TOTAL=18
export CTEST_INCLUDE_FOLD=1
unset FAIL_STEP FAIL_BENCH 2>/dev/null || true
reset_logs

# --- Case: missing --order --------------------------------------------------
out="$tmp/out missing order"
if run_campaign "$build" "$out" >/dev/null 2>err.txt; then
  fail "accepted a run with no --order"
else
  rc=$?
  [ "$rc" -eq 64 ] || fail "missing --order returned $rc instead of 64"
fi
[ ! -s "$order_log" ] || fail "missing --order started a step"
[ ! -e "$out" ] || fail "missing --order created the output directory"
pass "missing --order -> exit 64, no step started"

# --- Case: invalid --order value --------------------------------------------
reset_logs
out="$tmp/out invalid order"
if run_campaign --order=bogus "$build" "$out" >/dev/null 2>/dev/null; then
  fail "accepted an invalid --order value"
else
  [ "$?" -eq 64 ] || fail "invalid --order returned the wrong status"
fi
[ ! -s "$order_log" ] || fail "invalid --order started a step"
pass "invalid --order value -> exit 64"

# --- Case: wrong instance type ----------------------------------------------
reset_logs
STUB_INSTANCE_TYPE=m7a.2xlarge
export STUB_INSTANCE_TYPE
out="$tmp/out wrong instance"
if run_campaign --order=m1-once "$build" "$out" >/dev/null 2>err.txt; then
  fail "accepted a wrong instance type"
fi
[ ! -s "$order_log" ] || fail "wrong instance type ran a step before aborting"
grep -q 'Wrong instance type' err.txt || fail "no wrong-instance-type message"
STUB_INSTANCE_TYPE=c8a.2xlarge
export STUB_INSTANCE_TYPE
pass "wrong instance type -> abort before ctest/grid"

# --- Case: wrong region ------------------------------------------------------
reset_logs
STUB_REGION=eu-west-1
export STUB_REGION
out="$tmp/out wrong region"
if run_campaign --order=m1-once "$build" "$out" >/dev/null 2>err.txt; then
  fail "accepted a wrong region"
fi
[ ! -s "$order_log" ] || fail "wrong region ran a step before aborting"
grep -q 'Wrong region' err.txt || fail "no wrong-region message"
STUB_REGION=us-east-1
export STUB_REGION
pass "wrong region -> abort before ctest/grid"

# --- Case: IMDSv2 token request failure --------------------------------------
reset_logs
STUB_IMDS_FAIL_TOKEN=1
export STUB_IMDS_FAIL_TOKEN
out="$tmp/out imds token fail"
if run_campaign --order=m1-once "$build" "$out" >/dev/null 2>err.txt; then
  fail "accepted a failed IMDSv2 token request"
fi
[ ! -s "$order_log" ] || fail "IMDSv2 token failure ran a step before aborting"
grep -qi 'IMDSv2 token' err.txt || fail "no IMDSv2 token failure message"
STUB_IMDS_FAIL_TOKEN=0
export STUB_IMDS_FAIL_TOKEN
pass "IMDSv2 token failure -> abort before ctest/grid"

# --- Case: dirty git tree ----------------------------------------------------
reset_logs
touch "$tree/dirty.txt"
out="$tmp/out dirty tree"
if run_campaign --order=m1-once "$build" "$out" >/dev/null 2>err.txt; then
  fail "accepted a dirty tree"
fi
[ ! -s "$order_log" ] || fail "dirty tree ran a step before aborting"
grep -qi 'not clean' err.txt || fail "no dirty-tree message"
rm -f "$tree/dirty.txt"
pass "dirty tree -> abort before ctest/grid (clean tree required)"

# --- Case: BUILD_TESTS not ON ------------------------------------------------
reset_logs
build_off="$tmp/build off"
make_build "$build_off" "$tree" OFF
out="$tmp/out build tests off"
if run_campaign --order=m1-once "$build_off" "$out" >/dev/null 2>err.txt; then
  fail "accepted BUILD_TESTS:BOOL=OFF"
fi
[ ! -s "$order_log" ] || fail "BUILD_TESTS=OFF ran a step before aborting"
grep -q 'BUILD_TESTS:BOOL=ON' err.txt || fail "no BUILD_TESTS=ON message"
pass "BUILD_TESTS:BOOL=OFF -> abort before any execution"

build_absent="$tmp/build absent"
mkdir -p "$build_absent/benchmarks"
printf 'CMAKE_BUILD_TYPE:STRING=Release\nCMAKE_HOME_DIRECTORY:INTERNAL=%s\n' \
  "$tree" >"$build_absent/CMakeCache.txt"
for exe in "${nine_execs[@]}"; do
  write_script "$build_absent/benchmarks/$exe" <<'EOF'
#!/bin/sh
exit 0
EOF
done
reset_logs
out="$tmp/out build tests absent"
if run_campaign --order=m1-once "$build_absent" "$out" >/dev/null 2>err.txt; then
  fail "accepted an absent BUILD_TESTS cache entry"
fi
[ ! -s "$order_log" ] || fail "absent BUILD_TESTS ran a step before aborting"
pass "absent BUILD_TESTS -> abort before any execution"

# --- Case: manifest has the wrong test count --------------------------------
reset_logs
CTEST_TOTAL=17
export CTEST_TOTAL
out="$tmp/out manifest count"
if run_campaign --order=m1-once "$build" "$out" >/dev/null 2>err.txt; then
  fail "accepted a 17-test manifest"
fi
[ ! -s "$order_log" ] || fail "wrong manifest count ran a step before aborting"
grep -q 'Expected exactly 18 tests' err.txt || fail "no manifest-count message"
CTEST_TOTAL=18
export CTEST_TOTAL
pass "17-test manifest -> abort before any execution"

# --- Case: manifest is missing test_vso_intverify_fold ----------------------
reset_logs
CTEST_INCLUDE_FOLD=0
export CTEST_INCLUDE_FOLD
out="$tmp/out manifest fold"
if run_campaign --order=m1-once "$build" "$out" >/dev/null 2>err.txt; then
  fail "accepted a manifest missing test_vso_intverify_fold"
fi
[ ! -s "$order_log" ] || fail "manifest without fold test ran a step before aborting"
grep -q 'test_vso_intverify_fold' err.txt || fail "no missing-fold-test message"
CTEST_INCLUDE_FOLD=1
export CTEST_INCLUDE_FOLD
pass "manifest missing test_vso_intverify_fold -> abort before any execution"

# --- Case: output directory already exists (no overwrite) -------------------
reset_logs
out="$tmp/out existing"
mkdir -p "$out"
if run_campaign --order=m1-once "$build" "$out" >/dev/null 2>err.txt; then
  fail "accepted an existing output directory"
fi
[ ! -s "$order_log" ] || fail "existing output dir ran a step before aborting"
grep -q 'Refusing existing output path' err.txt || fail "no existing-output message"
pass "existing output directory -> refused, no overwrite"

# --- Case: ctest (execution) fails -> smoke_gate/grid never start ----------
reset_logs
FAIL_STEP=ctest
export FAIL_STEP
out="$tmp/out ctest fails"
if run_campaign --order=m1-once "$build" "$out" >/dev/null 2>err.txt; then
  fail "ctest failure did not abort the campaign"
fi
grep -q '^START ctest$' "$order_log" || fail "ctest step never started"
grep -q '^START smoke_gate$' "$order_log" && fail "smoke_gate ran after ctest failure"
[ "$(wc -l <"$order_log" | tr -d ' ')" -eq 1 ] || fail "ORDER_LOG has entries beyond the started ctest step"
grep -q '^FAILED ctest exit=23$' "$out/run.log" || fail "run.log missing FAILED ctest"
[ "$(cat "$out/run.log")" = "START ctest
FAILED ctest exit=23" ] || fail "run.log has unexpected content after ctest failure (not a clean two-line abort)"
unset FAIL_STEP
pass "ctest failure -> abort; smoke_gate/grid never start; run.log has no following-step entries"

# --- Case: smoke_gate fails -> grid never runs ------------------------------
reset_logs
FAIL_BENCH=smoke_gate
export FAIL_BENCH
out="$tmp/out smoke_gate fails"
if run_campaign --order=m1-once "$build" "$out" >/dev/null 2>err.txt; then
  fail "smoke_gate failure did not abort the campaign"
fi
grep -q '^END ctest$' "$order_log" || fail "ctest did not complete before smoke_gate"
grep -q '^START smoke_gate$' "$order_log" || fail "smoke_gate never started"
grep -q '^END smoke_gate$' "$order_log" && fail "smoke_gate should have failed, not completed"
grep -q '^START aic_comparison$' "$order_log" && fail "grid ran after smoke_gate failure"
[ "$(cat "$order_log")" = "START ctest
END ctest
START smoke_gate" ] || fail "ORDER_LOG has entries beyond the started (failed) smoke_gate step"
[ "$(cat "$out/run.log")" = "START ctest
DONE ctest exit=0
START smoke_gate
FAILED smoke_gate exit=23" ] || fail "run.log has unexpected content after smoke_gate failure"
unset FAIL_BENCH
pass "smoke_gate failure -> grid never runs; run.log has no following-step entries"

# --- Case: happy path --order=m1-once ---------------------------------------
reset_logs
out="$tmp/out happy once"
run_campaign --cpu 3 --order=m1-once "$build" "$out" >stdout.txt 2>stderr.txt \
  || fail "happy-path m1-once campaign failed: $(cat stderr.txt)"
check_happy_path "$out" m1-once 3 "$build_resolved" \
  || fail "happy path (m1-once) strict argument/OMP/probe/sentinel checks failed (see above)"
pass "happy path --order=m1-once: exact args/OMP/order/probe/sentinel checks"

# --- Negative check: check_happy_path must reject a mismatched --test-dir --
# (fix-1 rereview, finding 1a follow-up) Re-checks the already-produced
# m1-once artifacts against a deliberately wrong expected build path; the
# CTest --test-dir assertion added above must catch it.
if check_happy_path "$tmp/out happy once" m1-once 3 "$tmp/an obviously wrong build path" \
    >"$tmp/negcheck-wrong-testdir.log" 2>&1; then
  fail "check_happy_path did not reject a mismatched CTest --test-dir (see $tmp/negcheck-wrong-testdir.log)"
fi
pass "negative check: check_happy_path rejects a mismatched CTest --test-dir"

# --- Negative check: check_happy_path must reject a missing first-M1 stderr
# (fix-1 rereview, finding 1c follow-up) Corrupts a copy of the m1-once
# artifacts by emptying the first M1 invocation's stderr sentinel; the exact
# invocation=1 sentinel assertion added above must catch it.
corrupt_out="$tmp/out happy once corrupted"
rm -rf -- "$corrupt_out"
cp -R "$tmp/out happy once" "$corrupt_out"
: >"$corrupt_out/vsi_verify_breakdown.stderr.txt"
if check_happy_path "$corrupt_out" m1-once 3 "$build_resolved" \
    >"$tmp/negcheck-missing-m1-stderr.log" 2>&1; then
  fail "check_happy_path did not reject a missing/empty first-M1 stderr sentinel (see $tmp/negcheck-missing-m1-stderr.log)"
fi
pass "negative check: check_happy_path rejects a missing/empty first-M1 stderr sentinel"

# --- Case: happy path --order=m1-twice (M1 duplication, no overwrite) ------
reset_logs
out="$tmp/out happy twice"
run_campaign --order=m1-twice "$build" "$out" >stdout.txt 2>stderr.txt \
  || fail "happy-path m1-twice campaign failed: $(cat stderr.txt)"
check_happy_path "$out" m1-twice 1 "$build_resolved" \
  || fail "happy path (m1-twice) strict checks failed (see above)"
pass "happy path --order=m1-twice: six-then-M1-again-then-M3, distinct M1 payloads, no overwrite"

# =============================================================================
# Mutation-rejection cases (Phase 2 fix 1): each mutant is an isolated copy
# of run_campaign.sh under $tmp with exactly one production line altered.
# The strengthened stubs above must reject every one of them -- either the
# campaign itself exits nonzero (the stub catches the violation directly),
# or, if it exits 0, check_happy_path must still catch the discrepancy. No
# real AWS/network is touched; nothing outside $tmp is written.
# =============================================================================
mutants_dir="$tmp/mutants"
mkdir -p "$mutants_dir"

make_mutant() {
  local label=$1 expr=$2
  local mutant_script="$mutants_dir/$label.sh"
  cp "$scripts/run_campaign.sh" "$mutant_script"
  sed -i.bak -e "$expr" "$mutant_script"
  rm -f "$mutant_script.bak"
  chmod +x "$mutant_script"
  printf '%s' "$mutant_script"
}

expect_mutant_rejected() {
  local label=$1 mutant_script=$2
  local mtree="$tmp/mutant tree $label"
  local mbuild="$tmp/mutant build $label"
  mkdir -p "$mtree/scripts"
  cp "$mutant_script" "$mtree/scripts/run_campaign.sh"
  chmod +x "$mtree/scripts/run_campaign.sh"
  git -C "$mtree" init -q
  git -C "$mtree" -c user.name=test -c user.email=test@example.com add -A
  git -C "$mtree" -c user.name=test -c user.email=test@example.com commit -q -m init
  make_build "$mbuild" "$mtree" ON
  local mbuild_resolved
  mbuild_resolved=$(cd -- "$mbuild" && pwd -P)

  reset_logs
  local mout="$tmp/mutant out $label"
  local rc=0
  PATH="$stub_bin:$PATH" bash "$mtree/scripts/run_campaign.sh" --order=m1-once "$mbuild" "$mout" \
    >"$tmp/mutant $label.stdout.txt" 2>"$tmp/mutant $label.stderr.txt" || rc=$?

  if [ "$rc" -ne 0 ]; then
    pass "mutation '$label' rejected (campaign exited $rc)"
    return
  fi
  if check_happy_path "$mout" m1-once 1 "$mbuild_resolved" >"$tmp/mutant $label.assert.log" 2>&1; then
    fail "mutation '$label' was NOT caught: campaign exited 0 and strict checks also passed"
  fi
  pass "mutation '$label' rejected (campaign exited 0 but strict checks failed)"
}

mutant=$(make_mutant no_enforce 's/ --enforce$//')
expect_mutant_rejected no_enforce "$mutant"

mutant=$(make_mutant no_notests_error 's/--no-tests=error //')
expect_mutant_rejected no_notests_error "$mutant"

mutant=$(make_mutant omp4 's/export OMP_NUM_THREADS=1/export OMP_NUM_THREADS=4/')
expect_mutant_rejected omp4 "$mutant"

mutant=$(make_mutant bad_put_method 's/-X PUT/-X GET/')
expect_mutant_rejected bad_put_method "$mutant"

mutant=$(make_mutant bad_ttl_header 's/X-aws-ec2-metadata-token-ttl-seconds: 21600/X-wrong-header: 21600/')
expect_mutant_rejected bad_ttl_header "$mutant"

# --- Regression: the existing AWS script test suite is untouched -----------
bash "$scripts/test_aws_scripts.sh" >/dev/null \
  || fail "regression: scripts/test_aws_scripts.sh no longer passes"
pass "regression: scripts/test_aws_scripts.sh still passes"

echo "Campaign script mock checks passed"
