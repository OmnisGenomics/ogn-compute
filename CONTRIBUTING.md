# Contributing to OGN Compute

Submit only work you have permission to contribute. Identify coauthors,
third-party material and any restrictions during review. Contributions
to an authorized Apache-2.0 release are subject to [LICENSE](LICENSE).
Keep any pre-release review materials in their authorized channel.

## Report a problem

For a suspected vulnerability, follow [SECURITY.md](SECURITY.md). For other
defects, provide the revision, compiler, operating system, libdivsufsort
version, exact command and a small synthetic input. Include expected and
observed results. For alignment differences, specify the scoring parameters
and sequence order.

## Prepare a change

1. Keep the change focused on one CPU primitive or packaging concern.
   Add a regression case that fails before the fix. Derive the expected
   result independently, for example by replaying a traceback or counting
   overlapping matches directly.
2. Update the [API guide](docs/API.md), affected [examples](examples/)
   and [changelog](CHANGELOG.md) when behavior changes. Identify the
   source and terms of any proposed third-party material.
3. Run the [build, tests and installed consumer](README.md) from a clean
   source directory. Include command output, toolchain versions, skipped
   checks and remaining limitations in the review.

Use synthetic fixtures small enough to inspect by hand. Exclude private
datasets, credentials, machine-specific paths and build artifacts.
