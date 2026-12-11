#include "ogn/fm/fm_index.hpp"

#include <algorithm>
#include <array>
#include <climits>
#include <divsufsort.h>
#include <stdexcept>

namespace ogn::fm {

namespace {

// The suffix array is sorted by the original bytes. Its rank alphabet must
// preserve that same ordering, with one distinct code per accepted symbol.
constexpr unsigned char invalid_code = 5;
constexpr auto codes = [] {
  std::array<unsigned char, 256> values{};
  values.fill(invalid_code);
  values['$'] = 0;
  values['A'] = 1;
  values['C'] = 2;
  values['G'] = 3;
  values['T'] = 4;
  return values;
}();

int encode(char c) { return codes[static_cast<unsigned char>(c)]; }

FmIndex build_index(const std::string &text, int checkpoint_rate, bool dense) {
  if (checkpoint_rate <= 0)
    throw std::invalid_argument("FM checkpoint rate must be positive");
  // Every position and count, including the exclusive upper bound, is int.
  const auto n = text.size();
  if (n > static_cast<std::size_t>(INT_MAX))
    throw std::length_error("FM index length exceeds the 32-bit interval limit");
  if (text.empty() || text.back() != '$' || text.find('$') != n - 1)
    throw std::runtime_error("FM index requires one terminal '$'");
  for (const char base : text)
    if (encode(base) == invalid_code)
      throw std::invalid_argument("FM text requires uppercase A/C/G/T before '$'");

  FmIndex fm{};
  fm.text = text;
  fm.ckpt_rate = checkpoint_rate;
  fm.suffix_array.resize(n);
  const int ret =
      divsufsort(reinterpret_cast<const unsigned char *>(text.data()),
                 fm.suffix_array.data(), static_cast<int>(n));
  if (ret != 0)
    throw std::runtime_error("divsufsort failed with code " + std::to_string(ret));

  const auto rate = static_cast<std::size_t>(checkpoint_rate);
  if (dense) {
    fm.occ.resize(5);
    for (auto &row : fm.occ)
      row.resize(n + 1);
  }
  fm.occ_ckpt.resize(5);
  for (auto &row : fm.occ_ckpt)
    row.resize(n / rate + 2);

  // BWT is a permutation of text. Its running counts provide both OCC and C.
  fm.bwt.resize(n);
  std::array<int, 5> counts{};
  std::size_t next = rate, checkpoint = 1;
  for (std::size_t i = 0; i < n; ++i) {
    const int sa = fm.suffix_array[i];
    const char base = sa == 0 ? '$' : text[sa - 1];
    fm.bwt[i] = base;
    ++counts[encode(base)];
    if (dense) {
      for (int a = 0; a < 5; ++a)
        fm.occ[a][i + 1] = counts[a];
    }
    if (i + 1 == next) {
      for (int a = 0; a < 5; ++a)
        fm.occ_ckpt[a][checkpoint] = counts[a];
      ++checkpoint;
      next += rate;
    }
  }
  fm.C.resize(5);
  for (int a = 1; a < 5; ++a)
    fm.C[a] = fm.C[a - 1] + counts[a - 1];
  return fm;
}

std::pair<int, int> search(const FmIndex &fm, std::string_view pattern) {
  int l = 0, r = static_cast<int>(fm.bwt.size());
  for (auto it = pattern.rbegin(); it != pattern.rend(); ++it) {
    const int a = encode(*it);
    // An interior sentinel can otherwise produce a hit that wraps around
    // the end of the text. Check all bytes even after an unmatched suffix.
    if (a == invalid_code || (a == 0 && it != pattern.rbegin()))
      throw std::invalid_argument("FM query requires uppercase A/C/G/T with optional terminal '$'");
    if (l >= r)
      continue;
    const int start = fm.C[a];
    if (!fm.occ.empty()) {
      const auto &row = fm.occ[a];
      l = start + row[l];
      r = start + row[r];
    } else {
      const auto &row = fm.occ_ckpt[a];
      const int left = l / fm.ckpt_rate;
      const int right = r / fm.ckpt_rate;
      int lo = start + row[left];
      for (int j = left * fm.ckpt_rate; j < l; ++j)
        lo += encode(fm.bwt[j]) == a;
      // When both ends share a checkpoint, reuse the lower prefix.
      int hi = left == right ? lo : start + row[right];
      for (int j = left == right ? l : right * fm.ckpt_rate; j < r; ++j)
        hi += encode(fm.bwt[j]) == a;
      l = lo;
      r = hi;
    }
  }
  return {l, r};
}

} // namespace

FmIndex build(const std::string &text, int checkpoint_rate) {
  return build_index(text, checkpoint_rate, true);
}

FmIndex build_cpu(const std::string &text, int checkpoint_rate) {
  return build_index(text, checkpoint_rate, false);
}

std::pair<int, int> backward_search(const FmIndex &fm,
                                    const std::string &pattern) {
  return search(fm, pattern);
}

std::vector<int> locate(const FmIndex &fm, const std::string &pattern) {
  const auto [l, r] = search(fm, pattern);
  return std::vector<int>(fm.suffix_array.begin() + l,
                          fm.suffix_array.begin() + r);
}

int locate_first(const FmIndex &fm, std::string_view pattern) {
  const auto [l, r] = search(fm, pattern);
  return l < r ? fm.suffix_array[l] : -1;
}

} // namespace ogn::fm
