#include "ogn/cpu/pairhmm_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace ogn::cpu {

namespace {

constexpr float kNegInf = -1.0e30f;

inline float logsumexp2(float a, float b) {
  const float m = std::max(a, b);
  if (m <= kNegInf / 2) {
    return kNegInf;
  }
  return m + std::log1pf(std::exp(a - m) + std::exp(b - m) - 1.0f);
}

inline float logsumexp3(float a, float b, float c) {
  const float m = std::max(a, std::max(b, c));
  if (m <= kNegInf / 2) {
    return kNegInf;
  }
  return m + std::log(std::exp(a - m) + std::exp(b - m) + std::exp(c - m));
}

} // namespace

void run_pairhmm_cpu(const ogn::phmm::Params &p) {
  const int n = p.n_pairs;
  if (n <= 0 || !p.ll) {
    return;
  }

  struct Cell {
    float match, ins, del;
  };
  const auto insertion = [&p](const Cell &above) {
    return logsumexp2(above.match + p.log_trans_M_to_I,
                      above.ins + p.log_trans_I_to_I);
  };
  const auto deletion = [&p](const Cell &left) {
    return logsumexp2(left.match + p.log_trans_M_to_D,
                      left.del + p.log_trans_D_to_D);
  };

  // Keep one row of the three states. Reuse its storage across pairs.
  std::vector<Cell> row;
  for (int pair = 0; pair < n; ++pair) {
    const int rlen = p.read_len[pair];
    const int hlen = p.hap_len[pair];
    const auto *reads = p.reads + p.read_off[pair];
    const auto *haps = p.haps + p.hap_off[pair];

    row.resize(static_cast<std::size_t>(hlen) + 1);
    row[0] = {0.0f, kNegInf, kNegInf};
    for (int j = 0; j < hlen; ++j) {
      row[j + 1] = {kNegInf, kNegInf, deletion(row[j])};
    }

    for (int i = 0; i < rlen; ++i) {
      Cell diagonal = row[0];
      row[0] = {kNegInf, insertion(diagonal), kNegInf};
      for (int j = 0; j < hlen; ++j) {
        // row[j] is already current. Save the old column for the next match.
        const Cell above = row[j + 1];
        const float emit = reads[i] == haps[j] ? p.log_match_prob
                                               : p.log_mismatch_prob;
        const float match = logsumexp3(diagonal.match + p.log_trans_M_to_M,
                                       diagonal.ins + p.log_trans_I_to_M,
                                       diagonal.del + p.log_trans_D_to_M);
        row[j + 1] = {match + emit, insertion(above), deletion(row[j])};
        diagonal = above;
      }
    }
    const Cell &end = row.back();
    p.ll[pair] = logsumexp3(end.match, end.ins, end.del);
  }
}

} // namespace ogn::cpu
