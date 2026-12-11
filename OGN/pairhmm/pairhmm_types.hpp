#pragma once

#include <cstdint>

namespace ogn::phmm {

constexpr int PAIRHMM_MAX_SEQ_LEN = 1024;

struct Params {
  const std::uint8_t *__restrict__ reads;
  const std::uint8_t *__restrict__ haps;
  const std::uint8_t *__restrict__ quals;
  const int *__restrict__ read_off;
  const int *__restrict__ hap_off;
  const int *__restrict__ read_len;
  const int *__restrict__ hap_len;
  float *__restrict__ ll;
  int *__restrict__ next_task;
  int n_pairs;
  float mismatch_ratio_threshold;
  float prefilter_log_threshold;
  float log_match_prob;
  float log_mismatch_prob;
  float log_trans_M_to_M;
  float log_trans_M_to_I;
  float log_trans_M_to_D;
  float log_trans_I_to_M;
  float log_trans_I_to_I;
  float log_trans_D_to_M;
  float log_trans_D_to_D;
};

} // namespace ogn::phmm
