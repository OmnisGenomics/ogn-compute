# OGN Compute CPU API

The four public headers can be included independently. Link your target with
`OGN::Compute` as shown in the [build guide](../README.md).

## Input conventions

Use uppercase ASCII A, C, G and T for comparable results across the four
primitives. No routine reverse-complements a sequence or interprets FASTA or
FASTQ records. Supply sequences in the orientation you want to compare.

| Operation | Symbol handling | Result coordinates |
| --- | --- | --- |
| Smith–Waterman | Case-insensitive A/C/G/T. Every other byte maps to the same fifth symbol. Two unknowns match. | Exclusive read and reference ends |
| Local affine score or traceback | Exact byte equality, including case | Exclusive query and reference ends |
| PairHMM | Exact byte equality | One natural-log likelihood per pair |
| FM-index | Uppercase A/C/G/T and a terminal `$` marker | Half-open suffix-array intervals or zero-based text positions |

### Packed host buffers

Smith–Waterman and PairHMM read a parameter struct by const reference and
write into caller-owned buffers through its output pointers. Value-initialize
the struct with `{}`. Keep all buffers alive until the synchronous call returns.
Provide writable output arrays separate from the input. Use nonnegative
lengths, offsets and pair counts that fit in `int`.

- Concatenate sequence bytes without separators. Each `*_off[k]` counts
  bytes from the start of its buffer. Each `*_len[k]` counts bases in the
  individual sequence. The two sequences of a pair may differ in length.
- Ensure each offset plus length fits the corresponding allocated buffer.
  Use valid storage even for an empty sequence. Offsets may repeat when
  several pairs share the same sequence.
- Validate indices, lengths, pointers and buffer capacities in your application.
  These raw-pointer APIs do not bounds-check them. Invalid descriptors can
  cause undefined behavior. A nonpositive pair count or missing required
  output pointer returns without writing results.

## Batched Smith–Waterman

Include `<ogn/cpu/sw_affine_cpu.hpp>`. See [sw.cpp](../examples/sw.cpp).

```cpp
void ogn::cpu::run_sw_affine_cpu(const ogn::sw::Params& params,
                                const ogn::sw::Scoring& scoring);
```

Set `reads`, `refs`, `read_off`, `ref_off`, `read_len`, `ref_len`, `n_pairs`
and `scores`. Optionally provide either or both of `best_i` and `best_j`.
The result for pair k is written at index k. If `pair_idx` is supplied,
task t processes k = `pair_idx[t]`. Size every pair-indexed array for the
largest referenced index. Unselected results remain untouched.

Default scores are +2 for a match, −4 for a mismatch, −4 to open a gap and
−2 per additional gap base. Use a positive `band` to restrict the calculation
to cells where `abs(i - j) <= band`. A narrow band can miss the best alignment.
The default of zero evaluates the full matrix. Empty or nonpositive local
matches return score 0 and ends (0, 0). Equal positive scores prefer the
smallest i + j, then the smallest read endpoint i.

The CPU implementation ignores `use_xdrop`, `xdrop_threshold`, `next_task`
and the traceback fields. It uses one row of working storage proportional
to the shorter sequence. Unbanded time is proportional to the product of
the two sequence lengths.

## Local affine alignment and traceback

Include `<ogn/cpu/wfa_affine_cpu.hpp>`. See [wfa.cpp](../examples/wfa.cpp).

```cpp
ogn::cpu::WfaAffineResult ogn::cpu::score_wfa_affine_cpu(
    std::string_view query, std::string_view reference,
    int match, int mismatch, int gap_open, int gap_extend);

ogn::cpu::WfaAffineResult ogn::cpu::run_wfa_affine_cpu(
    const std::string& query, const std::string& reference,
    int match, int mismatch, int gap_open, int gap_extend);
```

Both functions implement local affine dynamic programming. Despite the
WFA name, the CPU implementation visits the full query-by-reference matrix.
For query length m and reference length n, both require O(m × n) time and
O(n) rolling state. The traceback version additionally stores m × n bytes
and the returned path. The score-only version leaves `cigar` empty.

Use signed score increments, typically a positive match and nonpositive
penalties. Ensure every intermediate score fits in `int`. In particular,
these gap scores differ for a gap of length k ≥ 1.

| Primitive | Gap score | One-base gap with open −4, extend −2 |
| --- | --- | ---: |
| Smith–Waterman | `gap_open + (k - 1) * gap_extend` | −4 |
| Local affine WFA API | `gap_open + k * gap_extend` | −6 |

The result holds `score`, `best_i`, `best_j` and `cigar`. The first maximum
in query-major order wins. Empty inputs or no positive score yield zero
and (0, 0). Oversized endpoints or unaddressable traceback storage can
raise `std::length_error`. Memory allocation may fail at smaller sizes.

The traceback uses one character per step, in forward order. It is an
uncompressed local path. M consumes both sequences, including a mismatch.
I consumes query only. D consumes reference only. Ties at a cell prefer
M, then I, then D. To recover the start of each half-open interval, subtract the
number of M and I steps from `best_i` and the number of M and D steps
from `best_j`. The surrounding unaligned bases have no clipping operators.

## PairHMM

Include `<ogn/cpu/pairhmm_cpu.hpp>`. See [pairhmm.cpp](../examples/pairhmm.cpp).

```cpp
void ogn::cpu::run_pairhmm_cpu(const ogn::phmm::Params& params);
```

Set `reads`, `haps`, `read_off`, `hap_off`, `read_len`, `hap_len`, `n_pairs`
and `ll`. The output is one `float` per pair. Initialize **all nine**
model weights explicitly in natural-log units. A zero log weight left by value
initialization represents probability one.

| Input | Meaning |
| --- | --- |
| `log_match_prob`, `log_mismatch_prob` | Match-state emission for equal or unequal bytes. The caller supplies the per-mismatch weight directly. |
| `log_trans_M_to_M`, `log_trans_M_to_I`, `log_trans_M_to_D` | Remain in match, open insertion or open deletion |
| `log_trans_I_to_M`, `log_trans_I_to_I` | Leave or extend insertion |
| `log_trans_D_to_M`, `log_trans_D_to_D` | Leave or extend deletion |

Use finite logs of positive probabilities. The example sets match to 0.97
and each alternative to 0.01, then uses transition probabilities summing
to one in each state. A one-base pair has just one valid path, so its log
likelihood equals the M-to-M log transition plus the selected log emission.

The forward calculation starts in M at the origin, consumes both sequences
and sums the three terminal states. Empty versus empty yields log likelihood
zero. Only the match state has a base emission. The CPU code ignores
`quals`, `mismatch_ratio_threshold`, `prefilter_log_threshold` and
`next_task`. Its fixed weights apply to the entire batch. The score
alone provides no genotype posterior or variant-confidence estimate.

For read length m and haplotype length n, the recurrence takes O(m × n)
time and O(n) working storage for nonempty sequences. The CPU routine
does not enforce the shared header's `PAIRHMM_MAX_SEQ_LEN` constant.

## Exact FM-index search

Include `<ogn/fm/fm_index.hpp>`. See [fm.cpp](../examples/fm.cpp).
All functions below are in `ogn::fm`. Keep the returned index intact.
Searching a default-constructed or manually altered index is unsupported.

| Function | Result |
| --- | --- |
| `build_cpu(text, checkpoint_rate = 32)` | Checkpoint-only `FmIndex`. Each rank can rescan at most rate − 1 symbols. |
| `build(text, checkpoint_rate = 32)` | Adds dense ranks for constant-time lookup at each step. |
| `backward_search(index, pattern)` | Pair of suffix-array bounds [lo, hi). The count is hi − lo. |
| `locate(index, pattern)` | Vector of all start positions in suffix-array order, including overlapping occurrences |
| `locate_first(index, pattern)` | First position in that order or −1 on a miss. The first position can exceed the smallest coordinate. |

Both builders accept a `std::string` ending in exactly one `$`. Include
that marker in the size limit of `INT_MAX` bytes. The index owns the text,
suffix array, BWT and rank checkpoints. Dense ranks add five arrays of
`text.size() + 1` integers. `has_dense_occ()` reports the presence of
the expected dense dimensions.

Use a nonempty uppercase DNA pattern for ordinary searches. A terminal
`$` restricts a query to a suffix. An empty pattern selects the entire
suffix array, including the sentinel. Calling `locate` on it materializes
all positions. Use `backward_search` when only a count is needed.
`locate_first` takes `std::string_view`. The other searches take a
`const std::string&`.

| Failure | Exception |
| --- | --- |
| Nonpositive checkpoint rate or unsupported alphabet | `std::invalid_argument` |
| Nonterminal or repeated query sentinel | `std::invalid_argument` |
| Empty text or missing, interior or repeated text sentinel | `std::runtime_error` |
| Text exceeds the interval representation | `std::length_error` |
| Suffix-array construction fails | `std::runtime_error` |
