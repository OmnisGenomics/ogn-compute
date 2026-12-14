#include <ogn/checked/compute.hpp>
#include <array>
#include <iostream>

int main() {
    using namespace ogn::checked;
    // Same packed pairs as the upstream v0.1.0 Smith-Waterman example.
    constexpr std::array read_off{0, 4}, read_len{4, 2};
    constexpr std::array ref_off{0, 4}, ref_len{4, 4};
    const auto out = smith_waterman({bytes("TACGGT"), read_off, read_len},
                                    {bytes("ACGTGGTT"), ref_off, ref_len});
    for (std::size_t k = 0; k < out.scores.size(); ++k)
        std::cout << "pair=" << k << " score=" << out.scores[k]
                  << " end=(" << out.read_end[k] << ',' << out.ref_end[k] << ")\n";
    const auto single = align(bytes("TACG"), bytes("ACGT"));
    return out.scores == std::vector{6, 4} && out.read_end == std::vector{4, 2} &&
           out.ref_end == std::vector{3, 3} && single.score == 6 &&
           single.read_end == 4 && single.ref_end == 3 ? 0 : 1;
}
