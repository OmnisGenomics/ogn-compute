#include "ogn/cpu/sw_affine_cpu.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <vector>

namespace ogn::cpu {

void run_sw_affine_cpu(const ogn::sw::Params &p, const ogn::sw::Scoring &s) {
  if (p.n_pairs <= 0 || !p.scores)
    return;

  // A row stores the previous H and vertical gap values. Horizontal gaps
  // and the previous diagonal travel in registers. Reuse storage per batch.
  constexpr int neg_inf = std::numeric_limits<int>::min() / 4;
  struct Column {
    int score;
    int gap;
  };
  std::vector<Column> row;
  std::vector<std::uint8_t> bases;
  for (int task = 0; task < p.n_pairs; ++task) {
    const int pair = p.pair_idx ? p.pair_idx[task] : task;
    const int m = p.read_len[pair], n = p.ref_len[pair];
    int best = 0, best_i = 0, best_j = 0;
    if (m > 0 && n > 0) {
      const auto *read = p.reads + p.read_off[pair];
      const auto *ref = p.refs + p.ref_off[pair];
      const bool transpose = m < n;
      const int height = std::max(m, n), width = std::min(m, n);
      const auto *outer = transpose ? ref : read;
      const auto *inner = transpose ? read : ref;
      row.assign(static_cast<std::size_t>(width) + 1, {0, neg_inf});
      bases.resize(width);
      std::transform(inner, inner + width, bases.begin(), ogn::sw::encode_base);
      const int band = s.band;

      for (int i = 1; i <= height; ++i) {
        const int first = band > 0 ? std::max(1, i - band) : 1;
        if (first > width)
          break;
        const int last = band > 0 && width - i > band ? i + band : width;
        const auto base = ogn::sw::encode_base(outer[i - 1]);
        int diagonal = row[first - 1].score;
        int left = 0, gap_left = neg_inf;
        for (int j = first; j <= last; ++j) {
          auto &up = row[j];
          const int sub = base == bases[j - 1] ? s.match : s.mismatch;
          const int gap_up = std::max(up.score + s.gap_open, up.gap + s.gap_extend);
          gap_left = std::max(left + s.gap_open, gap_left + s.gap_extend);
          left = std::max({0, diagonal + sub, gap_up, gap_left});
          diagonal = up.score;
          up = {left, gap_up};

          // Preserve the original anti-diagonal tie order in read coordinates.
          if (left >= best && left > 0) {
            const int ri = transpose ? j : i;
            const int rj = transpose ? i : j;
            if (ogn::sw::better_endpoint(left, ri, rj, best, best_i, best_j)) {
              best = left;
              best_i = ri;
              best_j = rj;
            }
          }
        }
      }
    }
    p.scores[pair] = best;
    if (p.best_i)
      p.best_i[pair] = best_i;
    if (p.best_j)
      p.best_j[pair] = best_j;
  }
}

} // namespace ogn::cpu
