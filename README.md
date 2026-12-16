# ADS-Based Verifiable Set Operations

논문 알고리즘의 구현이다. 목적은 correctness와 공정한 PTT/VSO 속도 비교이며
production cryptography가 아니다. 논문 표의 원 측정 출력은
`benchmark_result/20260910T082313Z-aws-foldfix/`에 있다.

## 현재 알고리즘

- VSI intersection: `S_dot_i = S_i/G` 계수 벡터를 전송한다. 검증자는 transcript에서 얻은
  weight `rho_i`로 계수 벡터를 합친 뒤(`Σ rho_i·S_dot_i`) 하나의 multi-exponentiation으로
  commitment를 계산한다. 1차 심사에서 리뷰어가 제시한 두 반례는 `tests/test_vso_randomized_intverify.cpp`의
  T2/T3 regression test로 들어 있다.
- VSU union: `Y`를 직접 만들고 `Q_i=Y/S_i`를 exact division한다. shared bounded Bézout가
  `Σ Q_iT_i=1`을 만들며, zero coefficient/identity witness도 유효하다.
- Full verifier: safe shape preflight → `AIC → accumulator binding → ACC`.

최종 성공 verifier의 actual pairing terms는 각각 PTT/VSO AIC `2m(d+1)` / `4M-2`,
intersection ACC `3m+1` / `2`, union ACC `N+3m+2` / `2m+1`이다. full response에서
accumulator answer `a`는 한 번만 센다. individual pairing만 사용하며
`product_pairing_calls=0`이어야 한다.

## Payload 정의

`proofBytes(...)`, `answerBytes(...)`, `responseBytes(...)`는 transport framing이 아닌
canonical payload metric이다. G1은 각 객체의 실제 `sizeInBytes()`, scalar는
`w=ceil(bit_length(r)/8)`, PTT union index는 U64 big-endian 8 bytes를 사용한다.
root, pk, transcript, `m`, vector length와 answer 중복은 포함하지 않는다. AIC proof는
digest/witness, ACC proof는 proof witness, answer는 `a`와 y만 포함한다.

## 의도적으로 분리된 old-to-paper 차이

| old 기록/fixture | current implementation |
|---|---|
| queried subset 또는 first-m extraction | 전체 real collection `m`과 trusted root/count |
| generated/provisional parameter text | checked-in Type-A profile with validated 128-byte G1 and 20-byte scalar widths |
| old union complement/product 경로 | Y-direct exact division + bounded Bézout |
| PTT intersection `3m` 표기 | online RHS를 포함한 `3m+1` |
| benchmark별 setup/전역 q | shared deterministic helper와 row별 bounded q |

기존 benchmark_result 산출물의 내용과 historical 문서의 수치는 보존한다. 결과 폴더 정리 시 경로와 경로 참조만 갱신할 수 있다. AWS scripts는 현재 실행
계약을 제공하지만 기존 AWS 결과와 현재 smoke는 같은 측정 결과라고 해석하지 않는다.

## 의존성 및 빌드

macOS 의존성: `brew install cmake gmp pbc openssl googletest libomp`.

```bash
VSO_DEV='/path/to/improved_vso_ads'
VSO_DEBUG='/tmp/improved-vso-paper-debug'
cmake -S "$VSO_DEV" -B "$VSO_DEBUG" \
  -DCMAKE_BUILD_TYPE=Debug -DCMAKE_PREFIX_PATH=/opt/homebrew \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DBUILD_TESTS=ON -DBUILD_BENCHMARKS=ON
cmake --build "$VSO_DEBUG" -j4
OMP_NUM_THREADS=1 ctest --test-dir "$VSO_DEBUG" --output-on-failure
```

Debug acceptance에서는 compile commands에 `NDEBUG`가 없어야 한다. 테스트는 18개 target이다.

## Benchmarks

`benchmarks/benchmark_common.h`가 deterministic intersection/union/AIC/quick dataset,
true answer, `n=max`, row cardinality/range, quick parser와 repetition 상수를 공유한다.
여섯 executable은 한 번의 pairing setup을 사용하고, row 안에서 PTT와 VSO에 같은 SRS,
accumulator, root/context를 전달한다. setup, parameter export, public precomputation,
serialization과 logging은 timed scope 밖이다. alpha는 shared `setupAlpha()`의
`123456789`이며 비밀 setup이나 보안 주장으로 쓰지 않는다.

모든 benchmark는 `benchmarks/params/paper_type_a_160_512.param`의 raw bytes를 startup에
읽는다. 이 고정 Type-A profile은 `r=160` bits, `q=512` bits, G1 API와 실제 serialization
128 bytes, Zr API와 실제 serialization 20 bytes를 검증하며, 잘못된 profile은 warmup 전에
거부한다. metadata의 `parameter_sha256`는 파일의 raw bytes에 대한 SHA-256이다.

quick은 모든 benchmark에서 `{{1,2,10},{2,3,11},{2,4,12}}`, `m=3,n=3,M=4,d=2`를 사용한다.
intersection `q=4,t=1`, union `q=7,N=7`, warmup 1회/측정 1회다. full mode는 정확한
paper rows, warmup 1회/측정 10회이며 실행 결과는 새 output directory에만 쓴다.

```bash
VSO_DEV='/path/to/improved_vso_ads'
VSO_RELEASE='/tmp/improved-vso-paper-release'
VSO_SMOKE_PARENT=$(mktemp -d '/tmp/improved vso smoke.XXXXXX')
bash "$VSO_DEV/scripts/run_all_benchmarks.sh" \
  --quick "$VSO_RELEASE" "$VSO_SMOKE_PARENT/results"
```

위 quick은 bounded correctness smoke이며 speedup 또는 publishable timing claim이 아니다.
전체 grid가 별도로 승인된 뒤의 정확한 명령은 다음과 같다.

```bash
bash "$VSO_DEV/scripts/run_all_benchmarks.sh" \
  --full "$VSO_RELEASE" '/absolute/path/to/new-full-results'
```

runner는 `--quick|--full BUILD_DIR NEW_OUTPUT_DIR`, `OMP_NUM_THREADS=1`, sequential six
logs, strict source/build/output checks와 complete `exportParams()` metadata를 제공한다.
Git checkout에서 실행하면 metadata에 commit과 status를 기록한다.

## AWS와 source-only transfer

source directory 자체를 전송하는 준비 예시이며
원격 전송이나 실행은 수행하지 않는다. build/results와 로컬 agent 설정·링크는 제외하고,
checked-in `.param` 파일은 포함한다.

On the local machine:
```bash
VSO_SOURCE=$(cd "$VSO_DEV" && pwd -P)
VSO_NAME=$(basename "$VSO_SOURCE")
tar -C "$(dirname "$VSO_SOURCE")" \
  --exclude='build' --exclude='benchmark_result' \
  --exclude='.agent' --exclude='.claude' --exclude='.codex' \
  -czf "/tmp/${VSO_NAME}.tar.gz" "$VSO_NAME"
```

Copy `/tmp/${VSO_NAME}.tar.gz` to the destination as `/tmp/improved_vso_ads.tar.gz`, then run:

```bash
VSO_NAME=improved_vso_ads
VSO_ROOT="$HOME/vso"
mkdir -p "$VSO_ROOT"
tar -xzf "/tmp/${VSO_NAME}.tar.gz" -C "$VSO_ROOT"
# Setup provisions Ubuntu/PBC, configures the destination source tree, builds, and runs CTest:
bash "$VSO_ROOT/${VSO_NAME}/scripts/aws_setup.sh" "$VSO_ROOT/build"
bash "$VSO_ROOT/${VSO_NAME}/scripts/aws_run_all.sh" --quick \
  "$VSO_ROOT/build" "$VSO_ROOT/quick-results"
```

Then use the setup and wrapper commands above, or the canonical runner directly for a bounded
quick smoke. Reconfiguration on the destination is required because the profile path is a source
tree compile definition.

## 미결정 integration 항목

identity serialization의 최종 encoding/round-trip 정책만 parent integration 결정으로 남아
있다. core `toBytes/fromBytes`는 이 batch에서 수정하지 않으며, 고정 profile의 실제 G1
128-byte validation은 identity encoding 정책과 별개다.
