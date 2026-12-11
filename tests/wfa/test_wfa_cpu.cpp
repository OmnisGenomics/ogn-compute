#include "ogn/cpu/wfa_affine_cpu.hpp"

#include <algorithm>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

namespace {

struct Case {
  std::string query;
  std::string ref;
  int score;
  int i;
  int j;
  std::string cigar;
};

struct Scores {
  int match, mismatch, open, extend;
};

// Independent short-input oracle. Store only alignments ending in a pair,
// then enumerate every possible length of the preceding gap. With nonpositive
// gap scores the earliest optimum must end in an aligned pair.
ogn::cpu::WfaAffineResult oracle(const std::string &q, const std::string &r,
                                 Scores s) {
  const int n = static_cast<int>(q.size()), m = static_cast<int>(r.size());
  std::vector<std::vector<int>> paired(n + 1, std::vector<int>(m + 1));
  ogn::cpu::WfaAffineResult best;
  for (int i = 1; i <= n; ++i) {
    for (int j = 1; j <= m; ++j) {
      int prev = paired[i - 1][j - 1];
      for (int k = 1; k < i - 1; ++k)
        prev = std::max(prev, paired[i - 1 - k][j - 1] + s.open + k * s.extend);
      for (int k = 1; k < j - 1; ++k)
        prev = std::max(prev, paired[i - 1][j - 1 - k] + s.open + k * s.extend);
      const int sub = q[i - 1] == r[j - 1] ? s.match : s.mismatch;
      paired[i][j] = std::max(0, prev + sub);
      if (paired[i][j] > best.score)
        best = {paired[i][j], i, j, {}};
    }
  }
  return best;
}

bool rescores(const std::string &q, const std::string &r, Scores s,
              const ogn::cpu::WfaAffineResult &a) {
  int i = a.best_i, j = a.best_j;
  for (const char op : a.cigar) {
    i -= op != 'D';
    j -= op != 'I';
  }
  if (i < 0 || j < 0 || a.cigar.empty() != (a.score == 0))
    return false;
  int total = 0;
  char previous = 0;
  for (const char op : a.cigar) {
    if (op == 'M') {
      total += q.at(i++) == r.at(j++) ? s.match : s.mismatch;
    } else {
      if ((op != 'I' && op != 'D') || (previous != 'M' && previous != op))
        return false;
      i += op == 'I';
      j += op == 'D';
      total += (op == previous ? 0 : s.open) + s.extend;
    }
    previous = op;
  }
  return total == a.score && i == a.best_i && j == a.best_j;
}

bool randomized() {
  std::mt19937 rng(310031);
  auto sequence = [&] {
    std::string bases(rng() % 25, 'A');
    for (char &c : bases)
      c = "ACGT"[rng() % 4];
    return bases;
  };
  for (int trial = 0; trial < 4096; ++trial) {
    const std::string q = sequence(), r = sequence();
    const Scores s{1 + int(rng() % 6), -int(rng() % 8), -int(rng() % 5),
                   -int(rng() % 4)};
    const auto ref = oracle(q, r, s);
    const auto full = ogn::cpu::run_wfa_affine_cpu(
        q, r, s.match, s.mismatch, s.open, s.extend);
    const auto score = ogn::cpu::score_wfa_affine_cpu(
        q, r, s.match, s.mismatch, s.open, s.extend);
    if (full.score != ref.score || full.best_i != ref.best_i ||
        full.best_j != ref.best_j || score.score != ref.score ||
        score.best_i != ref.best_i || score.best_j != ref.best_j ||
        !score.cigar.empty() || !rescores(q, r, s, full)) {
      std::fprintf(stderr, "CPU WFA oracle mismatch on trial %d (%s vs %s)\n",
                   trial, q.c_str(), r.c_str());
      return false;
    }
  }
  return true;
}

} // namespace

int main() {
  // Frozen score, earliest endpoint and exact traceback from the matrix version.
  const Case cases[] = {
      {"", "T", 0, 0, 0, ""},
      {"ACGT", "", 0, 0, 0, ""},
      {"TTTT", "AAAA", 0, 0, 0, ""},
      {"AAA", "AAAAA", 9, 3, 3, "MMM"},
      {"GACGTG", "TACGTA", 12, 5, 5, "MMMM"},
      {"CGTAC", "CGTTAC", 13, 5, 6, "MMDMMM"},
      {"CGTTAC", "CGTAC", 13, 6, 5, "MMIMMM"},
      {"ACGTACGT", "ACGTTTTACGT", 20, 8, 11, "MMMDDDMMMMM"},
      {std::string("A\0T", 3), std::string("A\0T", 3), 9, 3, 3, "MMM"},
      // Taking the best operation at every visited cell would instead
      // split the length-two gap into two openings and rescore to 8.
      {"CACA", "CAACCA", 9, 4, 6, "MMDDMM"},
      {"CAACCA", "CACA", 9, 6, 4, "MMIIMM"},
  };

  for (const Case &c : cases) {
    const auto full =
        ogn::cpu::run_wfa_affine_cpu(c.query, c.ref, 3, -3, -1, -1);
    const auto score =
        ogn::cpu::score_wfa_affine_cpu(c.query, c.ref, 3, -3, -1, -1);
    if (full.score != c.score || full.best_i != c.i || full.best_j != c.j ||
        full.cigar != c.cigar || score.score != c.score || score.best_i != c.i ||
        score.best_j != c.j || !score.cigar.empty() ||
        !rescores(c.query, c.ref, {3, -3, -1, -1}, full)) {
      std::fprintf(stderr, "CPU WFA regression in case %td\n", &c - cases);
      return 1;
    }
  }

  // Equal-scoring transitions must retain the original M, I, D preference.
  const auto tied = ogn::cpu::run_wfa_affine_cpu("ACCAT", "ACT", 1, -1, 0, 0);
  if (tied.score != 3 || tied.best_i != 5 || tied.best_j != 3 ||
      tied.cigar != "MIMIM") {
    std::fprintf(stderr, "CPU WFA tie-breaking regression\n");
    return 1;
  }
  return randomized() ? 0 : 1;
}
