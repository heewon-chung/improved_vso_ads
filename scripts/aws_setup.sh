#!/bin/bash
# Provision an Ubuntu 24.04 host, build the source tree, and run its tests.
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

if [ "$#" -gt 1 ]; then
  echo "Usage: $0 [BUILD_DIR]" >&2
  exit 64
fi
build=${1:-$dev/build}
if [[ "$build" != /* ]]; then
  build="$(pwd -P)/$build"
fi

export DEBIAN_FRONTEND=noninteractive
sudo apt-get update
sudo apt-get install -y build-essential cmake pkg-config libgmp-dev libssl-dev \
  libgtest-dev flex bison wget util-linux tmux

pbc_tmp=$(mktemp -d "${TMPDIR:-/tmp}/vso-pbc.XXXXXX")
cleanup() {
  rm -rf -- "$pbc_tmp"
}
trap cleanup EXIT

pbc_archive="$pbc_tmp/pbc-0.5.14.tar.gz"
wget -O "$pbc_archive" https://crypto.stanford.edu/pbc/files/pbc-0.5.14.tar.gz
tar -xzf "$pbc_archive" -C "$pbc_tmp"
pbc_dir="$pbc_tmp/pbc-0.5.14"
cd -- "$pbc_dir"
./configure
make -j"$(nproc)"
sudo make install
sudo ldconfig

mkdir -p -- "$build"
cmake -S "$dev" -B "$build" \
  -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON -DBUILD_BENCHMARKS=ON
cmake --build "$build" --parallel "$(nproc)"
OMP_NUM_THREADS=1 ctest --test-dir "$build" --output-on-failure
echo "SETUP DONE"
