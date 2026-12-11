#pragma once

#include "OGN/sw/sw_types.hpp"

namespace ogn::cpu {

// Smith–Waterman with affine gaps. Writes scores/best_i/best_j into params.
void run_sw_affine_cpu(const ogn::sw::Params &params, const ogn::sw::Scoring &scoring);

} // namespace ogn::cpu
