# OGN Compute

OGN Compute is a C++20 static library for local alignment, pairwise likelihoods
and exact substring search on the CPU. The examples run on short strings in
memory. They require no sequencing data, GPU, CUDA toolkit or network access.

## Version 0.1.0

Authorized distributions use the [Apache License, Version 2.0](LICENSE).
A private review copy confers no new rights before authorization.
See [NOTICE](NOTICE) and [third-party notices](THIRD_PARTY_NOTICES.md).
[SBOM.spdx.json](SBOM.spdx.json) identifies source files and the external
dependency. [MANIFEST.json](MANIFEST.json) records file sizes, modes and
SHA-256 hashes, excluding the manifest itself.

## Choose a primitive

| Task | Entry point | Runnable example |
| --- | --- | --- |
| Score a batch of Smith–Waterman alignments | `ogn::cpu::run_sw_affine_cpu` | [Two packed sequence pairs](examples/sw.cpp) |
| Recover a local alignment path | `ogn::cpu::run_wfa_affine_cpu` | [Score and traceback](examples/wfa.cpp) |
| Compare read–haplotype likelihoods | `ogn::cpu::run_pairhmm_cpu` | [One-base likelihood ratio](examples/pairhmm.cpp) |
| Count and locate exact matches | `ogn::fm::build_cpu` | [Suffix-array order](examples/fm.cpp) |

The package excludes read mapping, variant calling and GPU execution.
See the [API guide](docs/API.md) for input layouts, scoring, memory costs and
failure modes.

## Build and test

Use a C++20 compiler, CMake 3.20 or later, Make or Ninja, and the 32-bit
index interface of libdivsufsort. On Debian and Ubuntu, `libdivsufsort-dev`
provides `divsufsort.h` and the `divsufsort` library. The build resolves
installed dependencies locally.

Run these commands from the extracted source root with a single-configuration
generator on Linux.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_TESTING=ON -DOGN_COMPUTE_BUILD_EXAMPLES=ON
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
cmake --install build --prefix "$PWD/local"
```

For a direct build of the four tests without CMake, run
`bash scripts/run_tests_cpu.sh`. The compiler still needs the development
headers and library for libdivsufsort.

## Link an application

For an existing CMake target named `my_app`, use the installed package.

```cmake
find_package(OGNCompute 0.1.0 EXACT CONFIG REQUIRED)
target_link_libraries(my_app PRIVATE OGN::Compute)
```

The exported target supplies the include paths, C++20 requirement and link
dependency. To check the installation, build the examples as a separate
application using a compatible compiler and C++ standard library.

```sh
cmake -S examples -B consumer -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$PWD/local"
cmake --build consumer --parallel 2
ctest --test-dir consumer --output-on-failure
./consumer/ogn_example_fm
```

The last command prints `occurrences=2 positions=4,0`. Both offsets point
to `ACG` in `ACGTACGT$`. The shorter suffix `ACGT$` sorts first.

For a custom libdivsufsort installation, add
`-DCMAKE_PREFIX_PATH=/path/to/prefix` to the library configuration and use
`-DCMAKE_PREFIX_PATH="$PWD/local;/path/to/prefix"` for the consumer.

## Before using the results

- The aligners return exclusive end offsets. Smith–Waterman charges the
  opening score for the first gap base. The local affine API charges the
  opening score plus one extension. Its historical `wfa` name refers here
  to full-matrix local dynamic programming, with quadratic time for equal
  sequence lengths. Traceback adds one byte per cell. Use
  `score_wfa_affine_cpu` to skip that allocation.
- Smith–Waterman treats every non-ACGT byte as the same fifth symbol,
  so two unknown bases match. The local affine API compares bytes exactly.
- PairHMM uses fixed natural-log weights and ignores base qualities.
  Its likelihoods alone give no genotype confidence.
- FM-index text requires uppercase A/C/G/T followed by one `$`. Locations
  are zero-based and returned in suffix-array order.
- Check packed buffer bounds and integer score ranges in the caller.
  Read the [security guidance](SECURITY.md) before processing untrusted input.

See [contributing](CONTRIBUTING.md) for review instructions and the
[changelog](CHANGELOG.md) for candidate changes.
