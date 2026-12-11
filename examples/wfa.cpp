#include <ogn/cpu/wfa_affine_cpu.hpp>

#include <iostream>
#include <string>

int main() {
  const std::string query = "CGTAC", reference = "CGTTAC";
  constexpr int match = 3, mismatch = -3, gap_open = -1, gap_extend = -1;
  const auto best = ogn::cpu::score_wfa_affine_cpu(
      query, reference, match, mismatch, gap_open, gap_extend);

  // Five matches and a one-base gap consume both sequences.
  const int expected = 5 * match + gap_open + gap_extend;
  if (best.score != expected || best.best_i != 5 || best.best_j != 6 ||
      !best.cigar.empty()) {
    std::cerr << "Unexpected affine-gap score or endpoint\n";
    return 1;
  }

  // Request the path only when needed. Each D consumes a reference base.
  const auto path = ogn::cpu::run_wfa_affine_cpu(
      query, reference, match, mismatch, gap_open, gap_extend);
  if (path.score != best.score || path.best_i != best.best_i ||
      path.best_j != best.best_j || path.cigar != "MMDMMM") {
    std::cerr << "Unexpected traceback\n";
    return 1;
  }
  std::cout << "score=" << path.score << " end=(" << path.best_i << ','
            << path.best_j << ") path=" << path.cigar << '\n';
}
