# Security

This policy covers the v0.1.0 CPU source package. Report issues with a
version identifier and the affected primitive. There is no guaranteed
patch schedule.

## Report a suspected vulnerability

Use the project's GitHub **Security → Report a vulnerability** option if
private vulnerability reporting is enabled. Otherwise, ask a maintainer
through an existing project contact for a private reporting channel.
Keep that request nonsensitive. A sufficient message is “How can I send
a confidential security report for OGN Compute?”

Keep technical details out of public issues, pull requests and build logs.
Once a private channel is confirmed, include the affected revision, platform,
compiler, dependency versions, observed impact and a minimal synthetic
reproducer. Remove personal data, real sequencing reads, credentials and
private paths from all attachments.

## Handle input safely

- Validate packed buffer capacities, offsets, lengths, pair indices and
  output sizes before calling Smith–Waterman or PairHMM. The library
  accepts raw pointers and cannot verify the size of the underlying storage.
- Bound sequence lengths, pair counts and score magnitudes before allocation
  and arithmetic. Account for the product of both sequence lengths when
  budgeting for affine traceback.
- Search only intact indexes produced by the FM-index builders. Use
  `backward_search` to count hits without allocating a position for each one.
  An empty pattern selects every suffix, including the terminal marker.

The [API guide](docs/API.md) documents input requirements and exceptions.
