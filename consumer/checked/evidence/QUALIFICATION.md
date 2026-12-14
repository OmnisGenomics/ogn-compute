# OGN-COMPUTE-CHECKED-001 — PASS_LOCAL_SUBSET

## Provenance and scope

The authenticated GitHub connector returned files at the public `v0.1.0` tag,
including `docs/API.md`, the two original examples, security guidance and
`MANIFEST.json` (Git blob `5bd8b9409b2e46b9f53267e2e5709914d34c5efd`).
Direct Git transport from this execution environment failed DNS resolution.
The six necessary original headers and source units were reproduced in a
local scratch directory from connector content and verified byte-for-byte via
SHA-256 against the published manifest (6/6). They were compiled unchanged.
The hash list is included in `scripts/upstream-v0.1.0.sha256`. No private source
was used, no repository was written to, and no hosted workflow was triggered.

## Executed configurations

| Configuration | Outcome |
|---|---|
| GCC 14.2.0, C++20, -O2, warnings as errors | 6/6 invocations PASS |
| Clang 17.0.0, C++20, -O2, warnings as errors | 6/6 invocations PASS |
| Clang 17.0.0, ASan+UBSan, -O1, no recovery | 6/6 invocations PASS |
| Exact installed package CMake integration | UNRUN: package not installed; libdivsufsort unavailable |

The initial compile exposed test-fixture syntax errors (mixed array CTAD in
one declaration and an eight-argument model fixture). These were corrected
before all three successful final runs. No upstream source changes were needed.

## Per-configuration results (not multiplied across compilers)

- 100 expected malformed-input and budget rejections (typed exceptions).
- 96 boundary assertions, including 16 SW result slots and 14 bitwise HMM comparisons.
- 10,336 assertions in the fixed-seed randomized equivalence suite, including
  6,752 SW result slots and 3,376 bitwise HMM likelihood comparisons.
- Total 6,768 SW result slots (score and both endpoints; indexed tests include
  unselected sentinel slots), 3,390 bitwise HMM comparisons. No discrepancies.
- 8 pre-dispatch assertions using instrumented functions rather than real
  kernels: late malformed input, bad task index, cumulative budget, invalid
  weight, empty task behavior and exactly-once valid dispatch.
- Both adapted original consumer examples pass: SW scores 6 and 4; endpoints
  (4,3) and (2,3); PairHMM likelihood ratio 97.
- No ASan or UBSan diagnostics in the completed sanitizer run.

The equivalence suite uses seed `0x4f474e`, 256 deterministic batches and
multiple SW scoring settings (including bands and positive gap increments),
repeated indices, variable-length and overlapping slices, empty sequences,
non-ACGT bytes, lowercase, embedded NUL, and two explicit HMM weight sets.
Boundary tests cover shared input slices, one-past-end empty slices, default
empty spans, 1,025-base HMM input, and hand-checkable example results.

## Limitations and next gate

These tests demonstrate wrapper integration equivalence over the tested
fixtures, not universal numerical correctness, biological validity, a full
security audit, an exact memory-usage ceiling, or new qualification of the
underlying engine. They do not test WFA/FM, the installed OGN::Compute target,
Windows or macOS. CMake configuration was attempted and stopped at the missing
OGNCompute package. The environment also lacks libdivsufsort. Do not claim full
package qualification until a clean installed v0.1.0 consumer build and CTest
suite succeed. Keep the release unchanged; seek explicit approval before any
repository change. If adopted, prefer an optional examples/consumer layer or a
separate package, not a replacement library ABI.
