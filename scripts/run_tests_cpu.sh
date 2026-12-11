#!/usr/bin/env bash
set -euo pipefail

# Run the four standalone tests. Optional compiler/linker flags follow --kernels.
if [[ ${1:-} == --kernels ]]; then
  shift
fi
cd -- "$(dirname -- "$0")/.."
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
compile_test() {
  local name="$1"
  shift
  "${CXX:-c++}" -std=c++20 -O2 -Iinclude -IOGN -IOGN/sw/include "$@" -o "$tmp/$name"
  "$tmp/$name"
  echo "$name passed"
}
compile_test sw tests/sw/test_sw_cpu.cpp src/cpu/sw_affine_cpu.cpp "$@"
compile_test wfa tests/wfa/test_wfa_cpu.cpp src/cpu/wfa_affine_cpu.cpp "$@"
compile_test pairhmm tests/test_pairhmm_cpu.cpp src/cpu/pairhmm_cpu.cpp "$@"
compile_test fm tests/fm/test_fm_index.cpp src/fm/fm_index.cpp "$@" -ldivsufsort
