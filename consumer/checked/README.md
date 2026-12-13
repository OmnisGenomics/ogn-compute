# OGN Compute Checked — OGN-COMPUTE-CHECKED-001

Standalone optional C++20 consumer-side wrapper for **OGN Compute v0.1.0**.
Status: `PASS_LOCAL_SUBSET` (verified Smith–Waterman and PairHMM kernels).
Review candidate only. No repository changes or release publication authorized or performed.

## Build against the real installed package

Install OGN Compute 0.1.0 according to its README (CMake 3.20+, C++20,
libdivsufsort development headers/library). Then, from this wrapper directory:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH=/path/to/ogn-install -DBUILD_TESTING=ON
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
```

The CMake project uses `find_package(OGNCompute 0.1.0 EXACT CONFIG REQUIRED)`.
It has an interface-only target `OGN::ComputeChecked`, which links the original
`OGN::Compute` target. For another CMake application, add this directory with
`add_subdirectory` and link your application to `OGN::ComputeChecked`.
Alternatively, add `include/` to your consumer include path and link the original
library normally. No new compiled wrapper library, binary ABI, or engine changes.
Use normal floating-point semantics (no `-ffast-math`/`-ffinite-math-only` or
equivalent) for the wrapper and the original library.

## Single alignment

```cpp
#include <ogn/checked/compute.hpp>
#include <iostream>

int main() {
    using namespace ogn::checked;
    const auto hit = align(bytes("TACG"), bytes("ACGT"));
    std::cout << hit.score << ' ' << hit.read_end << ' ' << hit.ref_end << '\n';
    // 6 4 3
}
```

## Packed Smith–Waterman batch

```cpp
#include <ogn/checked/compute.hpp>
#include <array>

using namespace ogn::checked;
constexpr std::array read_off{0, 4}, read_len{4, 2};
constexpr std::array ref_off{0, 4}, ref_len{4, 4};
const auto result = smith_waterman(
    {bytes("TACGGT"), read_off, read_len},
    {bytes("ACGTGGTT"), ref_off, ref_len});
// result.scores = {6,4}; read_end = {4,2}; ref_end = {3,3}
```

`PackedSequences` holds three non-owning spans: bytes, signed `int` offsets,
signed `int` lengths. One descriptor per pair per side. Repeated offsets and
overlapping slices are permitted. Empty sequences and an empty batch are supported.
The convenience `bytes(std::string_view)` neither copies nor normalizes the input.

`smith_waterman_indexed` accepts a separate `span<const int>` of task indices.
Results are sized to the complete descriptor count and stay pair-indexed. All
three fields are `-1` for unselected slots (scores are otherwise nonnegative).
Repeated indices are allowed and charged for every task. An empty task span
selects no pairs. All descriptors, including unselected ones, are validated.
The raw `ogn::sw::Scoring` is passed unchanged. A negative band is rejected;
zero and positive bands retain their published meanings. X-drop fields are
still ignored by the frozen CPU kernel. The wrapper does not add traceback.

## PairHMM

```cpp
#include <ogn/checked/compute.hpp>
#include <cmath>

using namespace ogn::checked;
const PairHmmWeights model(
    std::log(0.97f), std::log(0.01f),  // equal, unequal emission
    std::log(0.90f), std::log(0.05f), std::log(0.05f), // M->M,I,D
    std::log(0.90f), std::log(0.10f), // I->M,I
    std::log(0.90f), std::log(0.10f)  // D->M,D
);
const float ll = likelihood(bytes("A"), bytes("A"), model);
// approximately log(0.90 * 0.97)
```

Use `pair_hmm(reads, haps, model)` for packed batches. The returned vector has
one natural-log `float` likelihood per pair. All nine weights must be supplied;
there is no default model. Finite nonpositive logs are accepted, subject to a
conservative sentinel-magnitude guard. Explicit zero is valid (log(1)); the
wrapper does not normalize weights or impose a probabilistic model. Consumers
remain responsible for choosing appropriate weights and their interpretation.
The frozen CPU algorithm ignores base qualities and is not a genotype caller.

## Resource policy and rejection contract

All checks complete before allocating result vectors or calling the kernel.
Limits are per invocation; users may supply a different `Limits` object.

| Limit | Default | Interpretation |
|---|---:|---|
| Pair descriptors | 100,000 | Each side |
| Tasks | 100,000 | Includes repeated SW indices |
| Packed input bytes | 64 MiB | Each side, existing caller storage |
| Sequence length | 16,384 | Each individual sequence |
| DP work | 100,000,000 | Sum of `(m+1)*(n+1)` across tasks |
| Result payload | 16 MiB | Three int arrays for SW; one float array for PairHMM |
| Kernel workspace payload | 8 MiB | Largest requested logical rolling-row payload |

- Malformed descriptor counts, negative/out-of-range offsets and lengths, bad
  task indices, negative bands and invalid log weights throw `std::invalid_argument`.
- Budget breaches, integer score-overflow risk and unsafe cumulative log-weight
  magnitudes throw `std::length_error`. Allocation failure may still propagate
  as `std::bad_alloc` or a container exception. No partial result is returned.
- Independently of configured limits, buffers and pair/task counts must fit a
  32-bit `int`; sequence length must be strictly less than `INT_MAX` to keep the
  SW loop increment safe. Range checks use subtraction, not unchecked addition.
- SW score upper bound: `(m+n) * max(0, match, mismatch, gap_open, gap_extend)`
  must fit `int`. This is intentionally conservative and permits safe unusual
  positive increments. Empty pairs skip the score and row checks.
- PairHMM uses a v0.1.0 sentinel of `-1e30f`, with an internal cutoff near
  `-5e29`. Reject individual weight magnitude above `1e29` and per-pair
  `2*(m+n)*max_weight_magnitude` above `1e29`. This is a consumer policy,
  not a new scoring model. No accepted input is clamped or modified.
- SW workspace estimate is `(min(m,n)+1)*sizeof(two-int column) + min(m,n)`;
  PairHMM is `(hap_len+1)*sizeof(three-float cell)`, including empty pairs.
  Work is budgeted as full DP even for banded SW. These limits bound logical
  payload sizes, not exact process RSS: allocator metadata, vector capacity
  growth, temporary reallocation, caller buffers and concurrent calls are extra.
  Applications needing hard memory or time isolation should enforce OS-level
  budgets and bound input acquisition before constructing containers.
- Spans cannot prove that pointers designate real storage. Callers must supply
  valid, live, immutable input storage through the synchronous call; fabricated
  spans, concurrent mutation, data races, and use-after-free are outside scope.
  The wrapper supplies real dummy byte storage for entirely empty buffers.

## Semantic preservation

No changes to alphabet handling, orientation, gap convention, tie ordering,
exclusive endpoints, emission handling or terminal-state calculation. SW retains
case folding and the fifth unknown symbol; PairHMM retains exact byte equality.
No FASTA/FASTQ parsing, quality scoring, reverse complement, biological
validation, WFA or FM-index wrapper is introduced.

## Verified-kernel fallback (Linux)

If libdivsufsort is unavailable, use an extracted copy of the original v0.1.0
source to test only the two relevant primitives. The script checks all four
required headers and both kernel source files against the release manifest
before building an isolated static archive. It downloads nothing, creates a
temporary build directory, and makes no writes to the upstream source.

```sh
CXX=g++ scripts/test_verified_subset.sh /path/to/ogn-compute-v0.1.0
CXX=clang++ scripts/test_verified_subset.sh /path/to/ogn-compute-v0.1.0
SANITIZE=1 CXX=clang++ scripts/test_verified_subset.sh /path/to/ogn-compute-v0.1.0
```

The fallback is not a full package build or installed-package qualification.
See `evidence/QUALIFICATION.md` and the retained execution logs.

## Source references

- [v0.1.0 API guide](https://github.com/OmnisGenomics/ogn-compute/blob/v0.1.0/docs/API.md)
- [Smith–Waterman example](https://github.com/OmnisGenomics/ogn-compute/blob/v0.1.0/examples/sw.cpp)
- [PairHMM example](https://github.com/OmnisGenomics/ogn-compute/blob/v0.1.0/examples/pairhmm.cpp)
- [Release manifest](https://github.com/OmnisGenomics/ogn-compute/blob/v0.1.0/MANIFEST.json)
- [Security guidance](https://github.com/OmnisGenomics/ogn-compute/blob/v0.1.0/SECURITY.md)
- [Upstream Apache 2.0 license](https://github.com/OmnisGenomics/ogn-compute/blob/v0.1.0/LICENSE)

The examples reproduce the upstream example inputs and weights. No upstream
source or binaries are bundled. The wrapper is a review candidate; its eventual
repository placement and distribution licensing are subject to maintainer approval.
