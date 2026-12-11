#include "ogn/cpu/wfa_affine_cpu.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <vector>

namespace ogn::cpu {
namespace {

// A deletion extends horizontally, so only its left-hand value is needed.
// The next row needs the overall score for the diagonal transition.
struct Column {
  int match = 0;
  int insertion = 0;
  int best = 0;
};

// The low bits select the best state. Each gap also needs its own
// predecessor, including when that gap was not the cell's best state.
enum State : unsigned char { stop, aligned, insertion, deletion };
constexpr unsigned char state_mask = 3;
constexpr unsigned char extend_insertion = 4;
constexpr unsigned char extend_deletion = 8;

template <bool Traceback>
WfaAffineResult align(std::string_view q, std::string_view r, int match,
                      int mismatch, int gap_open, int gap_extend) {
  WfaAffineResult out;
  if (q.empty() || r.empty())
    return out;
  if (q.size() > std::numeric_limits<int>::max() ||
      r.size() > std::numeric_limits<int>::max())
    throw std::length_error("WFA endpoints exceed int range");

  std::vector<unsigned char> trace;
  if constexpr (Traceback) {
    if (q.size() > trace.max_size() / r.size())
      throw std::length_error("WFA traceback exceeds addressable storage");
    trace.resize(q.size() * r.size());
  }
  std::vector<Column> row(r.size());
  for (std::size_t i = 0; i < q.size(); ++i) {
    int diagonal = 0, left_match = 0, left_deletion = 0;
    for (std::size_t j = 0; j < r.size(); ++j) {
      auto &up = row[j];
      const int sub = (q[i] == r[j]) ? match : mismatch;
      const int m = std::max(0, diagonal + sub);
      const int open_ins = up.match + gap_open + gap_extend;
      const int open_del = left_match + gap_open + gap_extend;
      const int ins = std::max({0, open_ins, up.insertion + gap_extend});
      const int del = std::max({0, open_del, left_deletion + gap_extend});
      const int best = std::max({m, ins, del});
      diagonal = up.best;
      up = {m, ins, best};
      left_match = m;
      left_deletion = del;

      if constexpr (Traceback) {
        // Prefer M > I > D and opening from M over extending on ties.
        const State op = !best ? stop : best == m ? aligned
                                  : best == ins ? insertion : deletion;
        trace[i * r.size() + j] =
            op | (ins > open_ins ? extend_insertion : 0) |
            (del > open_del ? extend_deletion : 0);
      }
      if (best > out.score) {
        out.score = best;
        out.best_i = static_cast<int>(i + 1);
        out.best_j = static_cast<int>(j + 1);
      }
    }
  }

  if constexpr (Traceback) {
    std::size_t i = out.best_i, j = out.best_j;
    auto cell = [&] { return trace[(i - 1) * r.size() + (j - 1)]; };
    auto best_state = [&] {
      return i && j ? static_cast<State>(cell() & state_mask) : stop;
    };
    State state = best_state();
    while (state != stop && i && j) {
      const auto bits = cell();
      if (state == aligned) {
        out.cigar.push_back('M');
        --i;
        --j;
        state = best_state();
      } else if (state == insertion) {
        out.cigar.push_back('I');
        --i;
        state = (bits & extend_insertion) ? insertion : aligned;
      } else {
        out.cigar.push_back('D');
        --j;
        state = (bits & extend_deletion) ? deletion : aligned;
      }
    }
    std::reverse(out.cigar.begin(), out.cigar.end());
  }
  return out;
}

} // namespace

WfaAffineResult run_wfa_affine_cpu(const std::string &q, const std::string &r,
                                   int match, int mismatch, int gap_open,
                                   int gap_extend) {
  return align<true>(q, r, match, mismatch, gap_open, gap_extend);
}

WfaAffineResult score_wfa_affine_cpu(std::string_view q, std::string_view r,
                                     int match, int mismatch, int gap_open,
                                     int gap_extend) {
  return align<false>(q, r, match, mismatch, gap_open, gap_extend);
}

} // namespace ogn::cpu
