#pragma once

#include "pairhmm/pairhmm_types.hpp"

namespace ogn::cpu {

// Minimal, correctness-first PairHMM in log space (natural log),
// mirroring the GPU Params layout. Expects the same offsets/lengths
// and writes per-pair log-likelihoods into params.ll (host memory).
void run_pairhmm_cpu(const ogn::phmm::Params &params);

} // namespace ogn::cpu
