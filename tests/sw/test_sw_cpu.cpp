#include "ogn/cpu/sw_affine_cpu.hpp"

#include <array>
#include <cstdint>
#include <cstdio>
#include <string_view>
#include <vector>

namespace {
struct Example {
  std::string_view read, ref;
  std::array<int, 3> expected;
  std::array<int, 3> band_one;
};
constexpr Example examples[]{
    {"ACGT", "ACGT", {8, 4, 4}, {8, 4, 4}},
    {"TACGT", "ACGT", {8, 5, 4}, {8, 5, 4}},
    {"ACGT", "TACGT", {8, 4, 5}, {8, 4, 5}},
    {"aCgT", "ACGT", {8, 4, 4}, {8, 4, 4}},
    {"TTTT", "AAAA", {}, {}},
    {"", "A", {}, {}},
    {"A", "", {}, {}},
    {"AG", "GA", {2, 1, 2}, {2, 1, 2}},
    {"TTA", "A", {2, 3, 1}, {}},
    {"A", "TTA", {2, 1, 3}, {}},
    {"AAAAAACCCCCC", "AAAAAAGGGCCCCCC", {14, 12, 15}, {12, 6, 6}},
    {"GATTACA", "GATTACA", {14, 7, 7}, {14, 7, 7}},
};
} // namespace

int main() {
  constexpr int n = std::size(examples);
  std::vector<std::uint8_t> reads, refs;
  int ro[n], fo[n], rl[n], fl[n], scores[n], is[n], js[n], order[n];
  for (int k = 0; k < n; ++k) {
    const auto &[read, ref, full, band] = examples[k];
    ro[k] = static_cast<int>(reads.size());
    fo[k] = static_cast<int>(refs.size());
    rl[k] = static_cast<int>(read.size());
    fl[k] = static_cast<int>(ref.size());
    reads.insert(reads.end(), read.begin(), read.end());
    refs.insert(refs.end(), ref.begin(), ref.end());
    order[k] = n - 1 - k;
  }

  ogn::sw::Params p{};
  p.reads = reads.data();
  p.refs = refs.data();
  p.read_off = ro;
  p.ref_off = fo;
  p.read_len = rl;
  p.ref_len = fl;
  p.scores = scores;
  p.best_i = is;
  p.best_j = js;
  p.n_pairs = n;
  ogn::sw::Scoring s{};
  s.gap_open = -6;
  for (int band : {0, 1}) {
    s.band = band;
    p.pair_idx = band ? order : nullptr;
    ogn::cpu::run_sw_affine_cpu(p, s);
    for (int k = 0; k < n; ++k) {
      const auto &expected = band ? examples[k].band_one : examples[k].expected;
      if (std::array{scores[k], is[k], js[k]} != expected) {
        std::fprintf(stderr, "SW case %d band %d got %d at (%d,%d)\n",
                     k, band, scores[k], is[k], js[k]);
        return 1;
      }
    }
  }
  scores[0] = scores[n - 1] = -1;
  p.n_pairs = 1;
  p.best_i = p.best_j = nullptr;
  ogn::cpu::run_sw_affine_cpu(p, s);
  return scores[0] != -1 || scores[n - 1] != 14;
}
