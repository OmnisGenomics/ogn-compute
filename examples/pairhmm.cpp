#include <ogn/cpu/pairhmm_cpu.hpp>

#include <cmath>
#include <cstdint>
#include <iostream>

int main() {
  // Reuse a one-base read for two candidate haplotypes. Each pair has
  // exactly one valid path, so its likelihood is easy to check by hand.
  constexpr std::uint8_t read[] = {'A'}, haps[] = {'A', 'C'};
  constexpr int read_off[] = {0, 0}, hap_off[] = {0, 1};
  constexpr int read_len[] = {1, 1}, hap_len[] = {1, 1};
  float ll[2]{};
  ogn::phmm::Params p{};
  p.n_pairs = 2;
  p.reads = read;
  p.haps = haps;
  p.read_off = read_off;
  p.hap_off = hap_off;
  p.read_len = read_len;
  p.hap_len = hap_len;
  p.ll = ll;
  p.log_match_prob = std::log(0.97f);
  p.log_mismatch_prob = std::log(0.01f); // Per alternative nucleotide.
  p.log_trans_M_to_M = std::log(0.90f);
  p.log_trans_M_to_I = std::log(0.05f);
  p.log_trans_M_to_D = std::log(0.05f);
  p.log_trans_I_to_M = p.log_trans_D_to_M = std::log(0.90f);
  p.log_trans_I_to_I = p.log_trans_D_to_D = std::log(0.10f);
  ogn::cpu::run_pairhmm_cpu(p);

  if (!std::isfinite(ll[0]) || !std::isfinite(ll[1]) ||
      std::abs(ll[0] - std::log(0.90 * 0.97)) > 1e-5 ||
      std::abs(ll[1] - std::log(0.90 * 0.01)) > 1e-5) {
    std::cerr << "Unexpected log likelihood\n";
    return 1;
  }
  std::cout << "likelihood ratio=" << std::exp(ll[0] - ll[1]) << '\n';
}
