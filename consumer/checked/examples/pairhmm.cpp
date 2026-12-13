#include <ogn/checked/compute.hpp>
#include <array>
#include <cmath>
#include <iostream>

int main() {
    using namespace ogn::checked;
    // Same one-base read shared across two candidate haplotypes as upstream.
    constexpr std::array read_off{0, 0}, hap_off{0, 1}, len{1, 1};
    const PairHmmWeights w(std::log(0.97f), std::log(0.01f),
        std::log(0.90f), std::log(0.05f), std::log(0.05f),
        std::log(0.90f), std::log(0.10f), std::log(0.90f), std::log(0.10f));
    const auto ll = pair_hmm({bytes("A"), read_off, len}, {bytes("AC"), hap_off, len}, w);
    std::cout << "likelihood ratio=" << std::exp(ll[0] - ll[1]) << '\n';
    return std::isfinite(ll[0]) && std::isfinite(ll[1]) &&
        std::abs(ll[0] - std::log(0.90 * 0.97)) < 1e-5 &&
        std::abs(ll[1] - std::log(0.90 * 0.01)) < 1e-5 &&
        likelihood(bytes("A"), bytes("A"), w) == ll[0] ? 0 : 1;
}
