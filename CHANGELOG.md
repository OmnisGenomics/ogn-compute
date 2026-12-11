# Changelog

## v0.1.0

### Included

- A C++20 static library with batched Smith–Waterman, local affine alignment
  with optional traceback, fixed-weight PairHMM and exact FM-index search.
- CMake installation and the `OGN::Compute` target, four primitive test
  suites and four [examples](README.md) that also exercise the installed package.

### Corrections during private review

- Affine traceback now follows gap states across extensions so the recovered
  path reproduces the selected score in the multi-base gap regression.
  The CPU algorithm still evaluates the full query-by-reference matrix.
- FM-index builders and searches reject unsupported symbols and misplaced
  terminal markers. Callers must supply uppercase A/C/G/T and terminate
  indexed text with exactly one `$`. See the [API guide](docs/API.md).
