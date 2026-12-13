#pragma once

#include <ogn/cpu/sw_affine_cpu.hpp>
#include <ogn/cpu/pairhmm_cpu.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <vector>

namespace ogn::checked {

// Consumer-only policy; not part of the OGN Compute ABI.
struct Limits {
    std::uint64_t max_pairs = 100'000;         // descriptors on either side
    std::uint64_t max_tasks = 100'000;         // includes repeated indices
    std::uint64_t max_buffer_bytes = 64ULL * 1024 * 1024; // per side
    std::uint64_t max_sequence_length = 16'384;
    std::uint64_t max_dp_cells = 100'000'000; // sum of (m+1)*(n+1)
    std::uint64_t max_output_bytes = 16ULL * 1024 * 1024;
    std::uint64_t max_workspace_bytes = 8ULL * 1024 * 1024;
};

struct PackedSequences {
    std::span<const std::uint8_t> bytes;
    std::span<const int> offsets;
    std::span<const int> lengths;
};

// Non-owning, no normalization, no C-string truncation. Keep the string alive.
inline std::span<const std::uint8_t> bytes(std::string_view s) noexcept {
    static_assert(std::is_same_v<std::uint8_t, unsigned char>);
    return {reinterpret_cast<const std::uint8_t*>(s.data()), s.size()};
}

struct SwResults {
    std::vector<int> scores, read_end, ref_end;
    // For indexed launches, all three fields are -1 at unselected indices.
};
struct SwHit { int score, read_end, ref_end; };

// No default constructor and no optional weights. Values are natural logs.
// Order: emissions (equal, unequal), M row, I row, D row.
struct PairHmmWeights {
    float log_match_prob, log_mismatch_prob;
    float log_trans_M_to_M, log_trans_M_to_I, log_trans_M_to_D;
    float log_trans_I_to_M, log_trans_I_to_I;
    float log_trans_D_to_M, log_trans_D_to_D;
    explicit constexpr PairHmmWeights(float match, float mismatch,
        float mm, float mi, float md, float im, float ii, float dm, float dd) noexcept
        : log_match_prob(match), log_mismatch_prob(mismatch),
          log_trans_M_to_M(mm), log_trans_M_to_I(mi), log_trans_M_to_D(md),
          log_trans_I_to_M(im), log_trans_I_to_I(ii),
          log_trans_D_to_M(dm), log_trans_D_to_D(dd) {}
};

namespace detail {
static_assert(std::numeric_limits<int>::digits == 31,
              "OGN Compute checked consumer requires 32-bit signed int");
inline constexpr std::uint64_t int_max = std::numeric_limits<int>::max();
inline constexpr std::uint8_t empty_storage = 0;

inline const std::uint8_t* data_or_dummy(std::span<const std::uint8_t> b) noexcept {
    return b.empty() ? &empty_storage : b.data();
}

inline void validate_packed(PackedSequences p, const Limits& lim) {
    if (p.offsets.size() != p.lengths.size())
        throw std::invalid_argument("offset and length counts differ");
    if (p.offsets.size() > int_max || p.offsets.size() > lim.max_pairs)
        throw std::length_error("pair descriptor count exceeds limit");
    if (p.bytes.size() > int_max || p.bytes.size() > lim.max_buffer_bytes)
        throw std::length_error("packed buffer exceeds byte limit");
    for (std::size_t k = 0; k < p.offsets.size(); ++k) {
        const int off = p.offsets[k], len = p.lengths[k];
        if (off < 0 || len < 0)
            throw std::invalid_argument("negative sequence offset or length");
        const auto uoff = static_cast<std::size_t>(off);
        const auto ulen = static_cast<std::size_t>(len);
        // Subtract after checking offset, so off + len never overflows.
        if (uoff > p.bytes.size() || ulen > p.bytes.size() - uoff)
            throw std::invalid_argument("sequence slice exceeds packed buffer");
        // SW's inclusive int loop cannot increment INT_MAX safely.
        if (ulen >= int_max || ulen > lim.max_sequence_length)
            throw std::length_error("sequence length exceeds limit");
    }
}

inline std::size_t validate_batch(PackedSequences a, PackedSequences b, const Limits& lim) {
    if (a.offsets.size() != b.offsets.size())
        throw std::invalid_argument("read and target descriptor counts differ");
    validate_packed(a, lim);
    validate_packed(b, lim);
    return a.offsets.size();
}

inline void check_tasks(std::size_t n, const Limits& lim) {
    if (n > int_max || n > lim.max_tasks)
        throw std::length_error("task count exceeds limit");
}
inline void check_output(std::size_t n, std::uint64_t stride, const Limits& lim) {
    if (n > lim.max_output_bytes / stride ||
        n > std::numeric_limits<std::size_t>::max() / stride)
        throw std::length_error("output payload exceeds byte limit");
}
inline void charge_work(std::uint64_t m, std::uint64_t n, std::uint64_t& remaining) {
    // m,n < INT_MAX, so each product fits uint64_t. Boundary work included.
    const auto cells = (m + 1) * (n + 1);
    if (cells > remaining)
        throw std::length_error("batch dynamic-programming work exceeds limit");
    remaining -= cells;
}
inline void check_workspace(std::uint64_t payload, const Limits& lim) {
    if (payload > lim.max_workspace_bytes || payload > std::numeric_limits<std::size_t>::max())
        throw std::length_error("kernel workspace payload exceeds byte limit");
}
inline void check_sw_pair(int m, int n, const sw::Scoring& s,
                          const Limits& lim, std::uint64_t& remaining) {
    charge_work(static_cast<std::uint64_t>(m), static_cast<std::uint64_t>(n), remaining);
    if (m == 0 || n == 0) return;
    const auto width = static_cast<std::uint64_t>(std::min(m, n));
    struct Column { int score, gap; };
    check_workspace((width + 1) * sizeof(Column) + width * sizeof(std::uint8_t), lim);
    // Each dependency edge consumes at least one coordinate. Even unusual
    // positive gap increments are allowed if the conservative bound fits int.
    const auto positive = static_cast<std::uint64_t>(std::max({0, int(s.match),
        int(s.mismatch), int(s.gap_open), int(s.gap_extend)}));
    const auto steps = static_cast<std::uint64_t>(m) + static_cast<std::uint64_t>(n);
    if (positive != 0 && steps > int_max / positive)
        throw std::length_error("possible Smith-Waterman integer score overflow");
}

inline SwResults run_sw(PackedSequences reads, PackedSequences refs,
                         const sw::Scoring& scoring, const Limits& lim,
                         std::optional<std::span<const int>> indices) {
    const auto count = validate_batch(reads, refs, lim);
    if (scoring.band < 0)
        throw std::invalid_argument("Smith-Waterman band must be nonnegative");
    const auto tasks = indices ? indices->size() : count;
    check_tasks(tasks, lim);
    check_output(count, 3 * sizeof(int), lim);
    auto remaining = lim.max_dp_cells;
    for (std::size_t t = 0; t < tasks; ++t) {
        const int k = indices ? (*indices)[t] : static_cast<int>(t);
        if (k < 0 || static_cast<std::size_t>(k) >= count)
            throw std::invalid_argument("Smith-Waterman pair index out of range");
        check_sw_pair(reads.lengths[k], refs.lengths[k], scoring, lim, remaining);
    }
    // No output allocation or raw kernel call before every check passes.
    SwResults out{std::vector<int>(count, -1), std::vector<int>(count, -1),
                  std::vector<int>(count, -1)};
    if (tasks == 0) return out;
    sw::Params p{};
    p.n_pairs = static_cast<int>(tasks);
    p.reads = data_or_dummy(reads.bytes); p.refs = data_or_dummy(refs.bytes);
    p.read_off = reads.offsets.data(); p.ref_off = refs.offsets.data();
    p.read_len = reads.lengths.data(); p.ref_len = refs.lengths.data();
    p.scores = out.scores.data(); p.best_i = out.read_end.data(); p.best_j = out.ref_end.data();
    p.pair_idx = indices ? indices->data() : nullptr;
    cpu::run_sw_affine_cpu(p, scoring);
    return out;
}

inline double validate_weights(const PairHmmWeights& w) {
    const std::array logs{w.log_match_prob, w.log_mismatch_prob,
        w.log_trans_M_to_M, w.log_trans_M_to_I, w.log_trans_M_to_D,
        w.log_trans_I_to_M, w.log_trans_I_to_I, w.log_trans_D_to_M, w.log_trans_D_to_D};
    double max_magnitude = 0;
    for (float x : logs) {
        if (!std::isfinite(x) || x > 0.0f)
            throw std::invalid_argument("PairHMM weights must be finite natural logs <= 0");
        max_magnitude = std::max(max_magnitude, -static_cast<double>(x));
    }
    // v0.1.0 uses -1e30f as a sentinel with a -5e29 cutoff.
    // Refuse extreme weights/paths conservatively; never clamp or renormalize.
    if (max_magnitude > 1e29)
        throw std::invalid_argument("PairHMM weight approaches kernel sentinel");
    return max_magnitude;
}
inline int single_length(std::span<const std::uint8_t> b, const Limits& lim) {
    if (b.size() >= int_max || b.size() > lim.max_sequence_length || b.size() > lim.max_buffer_bytes)
        throw std::length_error("single sequence exceeds limit");
    return static_cast<int>(b.size());
}
} // namespace detail

[[nodiscard]] inline SwResults smith_waterman(PackedSequences reads, PackedSequences refs,
    const sw::Scoring& scoring = {}, const Limits& lim = {}) {
    return detail::run_sw(reads, refs, scoring, lim, std::nullopt);
}

// Output stays pair-indexed, not task-indexed. Repeated indices are allowed.
// An empty index span means no selected tasks (not an unindexed launch).
[[nodiscard]] inline SwResults smith_waterman_indexed(PackedSequences reads, PackedSequences refs,
    std::span<const int> indices, const sw::Scoring& scoring = {}, const Limits& lim = {}) {
    return detail::run_sw(reads, refs, scoring, lim, indices);
}

[[nodiscard]] inline std::vector<float> pair_hmm(PackedSequences reads, PackedSequences haps,
    const PairHmmWeights& w, const Limits& lim = {}) {
    const auto count = detail::validate_batch(reads, haps, lim);
    detail::check_tasks(count, lim);
    detail::check_output(count, sizeof(float), lim);
    const double max_magnitude = detail::validate_weights(w);
    auto remaining = lim.max_dp_cells;
    for (std::size_t k = 0; k < count; ++k) {
        const auto m = static_cast<std::uint64_t>(reads.lengths[k]);
        const auto n = static_cast<std::uint64_t>(haps.lengths[k]);
        detail::charge_work(m, n, remaining);
        struct Cell { float match, ins, del; };
        detail::check_workspace((n + 1) * sizeof(Cell), lim);
        // At most two log weights per consumed coordinate; keep all finite
        // valid paths well above the kernel's sentinel threshold.
        if (2.0 * static_cast<double>(m + n) * max_magnitude > 1e29)
            throw std::length_error("PairHMM path weight may approach kernel sentinel");
    }
    std::vector<float> ll(count);
    if (count == 0) return ll;
    phmm::Params p{};
    p.n_pairs = static_cast<int>(count);
    p.reads = detail::data_or_dummy(reads.bytes); p.haps = detail::data_or_dummy(haps.bytes);
    p.read_off = reads.offsets.data(); p.hap_off = haps.offsets.data();
    p.read_len = reads.lengths.data(); p.hap_len = haps.lengths.data(); p.ll = ll.data();
    p.log_match_prob = w.log_match_prob; p.log_mismatch_prob = w.log_mismatch_prob;
    p.log_trans_M_to_M = w.log_trans_M_to_M; p.log_trans_M_to_I = w.log_trans_M_to_I;
    p.log_trans_M_to_D = w.log_trans_M_to_D; p.log_trans_I_to_M = w.log_trans_I_to_M;
    p.log_trans_I_to_I = w.log_trans_I_to_I; p.log_trans_D_to_M = w.log_trans_D_to_M;
    p.log_trans_D_to_D = w.log_trans_D_to_D;
    cpu::run_pairhmm_cpu(p);
    return ll;
}

// Single-pair convenience: no caller-managed offsets or result arrays.
[[nodiscard]] inline SwHit align(std::span<const std::uint8_t> read,
    std::span<const std::uint8_t> ref, const sw::Scoring& scoring = {}, const Limits& lim = {}) {
    const int offset = 0, m = detail::single_length(read, lim), n = detail::single_length(ref, lim);
    const auto r = smith_waterman({read, {&offset, 1}, {&m, 1}},
                                 {ref, {&offset, 1}, {&n, 1}}, scoring, lim);
    return {r.scores[0], r.read_end[0], r.ref_end[0]};
}
[[nodiscard]] inline float likelihood(std::span<const std::uint8_t> read,
    std::span<const std::uint8_t> hap, const PairHmmWeights& w, const Limits& lim = {}) {
    const int offset = 0, m = detail::single_length(read, lim), n = detail::single_length(hap, lim);
    return pair_hmm({read, {&offset, 1}, {&m, 1}}, {hap, {&offset, 1}, {&n, 1}}, w, lim)[0];
}
} // namespace ogn::checked
