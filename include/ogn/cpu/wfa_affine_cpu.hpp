#pragma once

#include <string>
#include <string_view>

namespace ogn::cpu {

struct WfaAffineResult {
  int score = 0;
  int best_i = 0;
  int best_j = 0;
  std::string cigar; // simple M/I/D string
};

// Local alignment with exclusive query/reference endpoints. M consumes both
// bases (match or mismatch), I consumes query, D consumes reference. A gap
// of length k scores gap_open + k * gap_extend. Use nonpositive gap scores
// and parameters that keep intermediate scores in int range for both APIs.
// Traceback storage uses one byte per query/reference cell.
WfaAffineResult run_wfa_affine_cpu(const std::string &query,
                                   const std::string &reference,
                                   int match, int mismatch, int gap_open,
                                   int gap_extend);

// Same score and endpoints, with linear working storage and an empty CIGAR.
WfaAffineResult score_wfa_affine_cpu(std::string_view query,
                                     std::string_view reference, int match,
                                     int mismatch, int gap_open, int gap_extend);

} // namespace ogn::cpu
