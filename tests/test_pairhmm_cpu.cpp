#include "ogn/cpu/pairhmm_cpu.hpp"

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

int main() {
  // Mix different offsets and shrinking, empty and growing rows in one batch.
  const std::vector<std::uint8_t> reads = {'A', 'A', 'C', 'A'};
  const std::vector<std::uint8_t> haps = {'A', 'A', 'A', 'C', 'A'};
  const std::vector<std::uint8_t> quals(reads.size(), 30);
  const int read_off[] = {0, 0, 0, 0, 0, 2, 2, 0};
  const int hap_off[] = {0, 0, 0, 0, 0, 0, 0, 3};
  const int read_len[] = {1, 2, 0, 2, 0, 1, 2, 1};
  const int hap_len[] = {1, 2, 3, 0, 0, 1, 1, 2};

  // Sum the valid paths in probability space, independent of the log DP.
  constexpr float hit = 0.9f * 0.99f;
  constexpr float miss = 0.9f * 0.01f;
  const std::vector<float> expected = {
      hit,                                 // A / A
      hit * hit + 2 * 0.05f * hit * 0.05f, // AA / AA (MM, IMD, DMI)
      0.05f * 0.1f * 0.1f,                 // empty / AAA
      0.05f * 0.1f,                        // AA / empty
      1.0f,                                // empty / empty
      miss,                                // C / A
      0.05f * hit + miss * 0.05f,          // CA / A
      0.05f * hit + miss * 0.05f,          // A / CA
  };
  std::vector<float> ll(expected.size(), std::numeric_limits<float>::quiet_NaN());

  ogn::phmm::Params p{};
  p.reads = reads.data();
  p.haps = haps.data();
  p.quals = quals.data();
  p.read_off = read_off;
  p.hap_off = hap_off;
  p.read_len = read_len;
  p.hap_len = hap_len;
  p.ll = ll.data();
  p.n_pairs = static_cast<int>(ll.size());

  p.log_match_prob = std::log(0.99f);
  p.log_mismatch_prob = std::log(0.01f);
  // Simple symmetric transitions.
  p.log_trans_M_to_M = std::log(0.9f);
  p.log_trans_M_to_I = std::log(0.05f);
  p.log_trans_M_to_D = std::log(0.05f);
  p.log_trans_I_to_M = std::log(0.9f);
  p.log_trans_I_to_I = std::log(0.1f);
  p.log_trans_D_to_M = std::log(0.9f);
  p.log_trans_D_to_D = std::log(0.1f);

  ogn::cpu::run_pairhmm_cpu(p);

  for (int i = 0; i < p.n_pairs; ++i) {
    if (!std::isfinite(ll[i]) || std::abs(ll[i] - std::log(expected[i])) > 1e-5f) {
      return i + 1;
    }
  }
  return 0;
}
