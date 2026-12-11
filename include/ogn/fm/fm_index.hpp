#pragma once

#include <cstdint>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace ogn::fm {

struct FmIndex {
  std::string text;              // original text with a single trailing '$'
  std::vector<int> suffix_array; // SA
  std::string bwt;
  std::vector<int> C;                     // cumulative counts for $,A,C,G,T
  std::vector<std::vector<int>> occ;      // dense ranks, empty for build_cpu()
  std::vector<std::vector<int>> occ_ckpt; // checkpoints every ckpt_rate
  int ckpt_rate = 32;

  bool has_dense_occ() const noexcept {
    if (occ.size() != 5)
      return false;
    for (const auto &row : occ)
      if (row.size() != bwt.size() + 1)
        return false;
    return true;
  }
};

// Both builders accept uppercase A/C/G/T followed by exactly one terminal '$'.
// An invalid alphabet or nonpositive rate throws std::invalid_argument.
// A missing, repeated or nonterminal '$' throws std::runtime_error.
// The existing entry point retains dense ranks for FMIX v1 / GPU upload.
FmIndex build(const std::string &text, int checkpoint_rate = 32);

// Checkpoints only. Saves five int arrays of length text.size()+1.
// CPU searches rescan at most checkpoint_rate-1 BWT symbols per rank.
FmIndex build_cpu(const std::string &text, int checkpoint_rate = 32);

// All three search functions accept uppercase A/C/G/T with an optional single
// terminal '$'. Invalid queries throw std::invalid_argument. The empty pattern
// matches every suffix, including the terminal suffix.
// Return the SA interval [l,r) for pattern. No hits means l>=r.
std::pair<int, int> backward_search(const FmIndex &fm,
                                    const std::string &pattern);

// Locate all occurrences in suffix-array order.
std::vector<int> locate(const FmIndex &fm, const std::string &pattern);

// Same as the first element of locate(), or -1. No pattern or hit-list copy.
int locate_first(const FmIndex &fm, std::string_view pattern);

} // namespace ogn::fm
