# Verifiable Set Operations on Authenticated Data Structures

A repository for "Optimizing verification complexity for authenticated set queries".

## Installation and Build

The build needs CMake 3.15 or later, a C++17 compiler, GMP, PBC, and OpenSSL.
GoogleTest and OpenMP are optional.

On macOS with Homebrew:

```bash
brew install cmake gmp pbc openssl googletest libomp
```

On Ubuntu, `scripts/aws_setup.sh` installs the dependencies, including PBC.

To build and run the tests:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

To run a short benchmark smoke test (the output directory must not exist yet):

```bash
bash scripts/run_all_benchmarks.sh --quick build results-quick
```

To run the full benchmark grid that the paper reports (this takes a long time):

```bash
bash scripts/run_all_benchmarks.sh --full build results-full
```
