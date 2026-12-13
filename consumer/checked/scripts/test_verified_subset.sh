#!/usr/bin/env bash
# Local fallback for systems lacking libdivsufsort. No downloads, no repo writes.
set -euo pipefail
if [[ $# != 1 ]]; then echo "usage: $0 /path/to/ogn-compute-v0.1.0" >&2; exit 2; fi
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
upstream=$(cd -- "$1" && pwd)
(cd "$upstream" && sha256sum --check "$root/scripts/upstream-v0.1.0.sha256")
compiler=${CXX:-c++}
"$compiler" --version | head -n 1
build=$(mktemp -d)
trap 'rm -rf -- "$build"' EXIT
flags=(-std=c++20 -Wall -Wextra -Wpedantic -Werror -O2)
if [[ ${SANITIZE:-0} == 1 ]]; then
    flags+=(-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
fi
includes=(-I"$root/include" -I"$upstream/include" -I"$upstream/OGN/sw/include" -I"$upstream/OGN")
for primitive in sw_affine pairhmm; do
    "$compiler" "${flags[@]}" "${includes[@]}" -c "$upstream/src/cpu/${primitive}_cpu.cpp" -o "$build/$primitive.o"
done
ar rcs "$build/libogn_subset.a" "$build/sw_affine.o" "$build/pairhmm.o"
"$compiler" "${flags[@]}" "${includes[@]}" "$root/tests/checked_tests.cpp" "$build/libogn_subset.a" -o "$build/tests"
for group in malformed boundaries equivalence; do "$build/tests" "$group"; done
"$compiler" "${flags[@]}" "${includes[@]}" "$root/tests/preflight_tests.cpp" -o "$build/preflight"
"$build/preflight"
for example in sw pairhmm; do
    "$compiler" "${flags[@]}" "${includes[@]}" "$root/examples/$example.cpp" "$build/libogn_subset.a" -o "$build/$example"
    "$build/$example"
done
echo "Verified-kernel subset: all 6 test invocations passed."
