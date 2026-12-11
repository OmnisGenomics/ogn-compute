#pragma once

#include <cstdint>

namespace ogn::sw {

struct Scoring {
  std::int16_t match = 2;
  std::int16_t mismatch = -4;
  std::int16_t gap_open = -4;
  std::int16_t gap_extend = -2;
  std::int16_t band = 0; // half-band width; 0 = full matrix
  bool use_xdrop = false;
  std::int16_t xdrop_threshold = 0;
};

struct Params {
  const std::uint8_t *__restrict__ reads = nullptr;
  const std::uint8_t *__restrict__ refs = nullptr;
  const int *__restrict__ read_off = nullptr;
  const int *__restrict__ ref_off = nullptr;
  const int *__restrict__ read_len = nullptr;
  const int *__restrict__ ref_len = nullptr;
  int *__restrict__ scores = nullptr;
  int *__restrict__ best_i = nullptr;
  int *__restrict__ best_j = nullptr;
  int *__restrict__ next_task = nullptr;
  int n_pairs = 0;

  // Traceback buffers (optional).
  std::uint8_t *__restrict__ tb = nullptr;
  int tb_max_d = 0;
  int tb_max_diag = 0;

  // Optional indirection (bucketed launches).
  const int *__restrict__ pair_idx = nullptr;
};

// SW treats unknown bases as a fifth symbol on both processors.
#if defined(__CUDACC__)
__host__ __device__
#endif
inline std::uint8_t encode_base(std::uint8_t c) {
  switch (c) {
  case 'A':
  case 'a':
    return 0;
  case 'C':
  case 'c':
    return 1;
  case 'G':
  case 'g':
    return 2;
  case 'T':
  case 't':
    return 3;
  default:
    return 4;
  }
}

// Break positive ties by the earliest anti-diagonal, then the read row.
#if defined(__CUDACC__)
__host__ __device__
#endif
inline bool better_endpoint(int score, int i, int j, int best, int bi, int bj) {
  if (score != best)
    return score > best;
  const auto d = static_cast<unsigned>(i) + j;
  const auto prev = static_cast<unsigned>(bi) + bj;
  return d < prev || (d == prev && i < bi);
}

} // namespace ogn::sw
