#include <ogn/cpu/sw_affine_cpu.hpp>

#include <array>
#include <cstdint>
#include <iostream>

int main() {
  // Two local alignments with sequences packed back to back.
  constexpr std::uint8_t reads[] = {'T', 'A', 'C', 'G', 'G', 'T'};
  constexpr std::uint8_t refs[] = {'A', 'C', 'G', 'T', 'G', 'G', 'T', 'T'};
  constexpr int read_off[] = {0, 4}, read_len[] = {4, 2};
  constexpr int ref_off[] = {0, 4}, ref_len[] = {4, 4};
  std::array<int, 2> scores{}, read_end{}, ref_end{};

  ogn::sw::Params p{};
  p.n_pairs = 2;
  p.reads = reads;
  p.refs = refs;
  p.read_off = read_off;
  p.read_len = read_len;
  p.ref_off = ref_off;
  p.ref_len = ref_len;
  p.scores = scores.data();
  p.best_i = read_end.data();
  p.best_j = ref_end.data();
  ogn::cpu::run_sw_affine_cpu(p, ogn::sw::Scoring{});

  // TACG vs ACGT shares ACG. GT vs GGTT shares GT.
  if (scores != std::array{6, 4} || read_end != std::array{4, 2} ||
      ref_end != std::array{3, 3}) {
    std::cerr << "Unexpected local alignment\n";
    return 1;
  }
  for (int i = 0; i < p.n_pairs; ++i)
    std::cout << "pair=" << i << " score=" << scores[i]
              << " end=(" << read_end[i] << ',' << ref_end[i] << ")\n";
}
