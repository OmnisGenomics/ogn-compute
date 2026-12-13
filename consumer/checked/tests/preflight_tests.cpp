// Instrumented dispatch test only: these are NOT numerical kernel substitutes.
// Link without the real kernel objects; all equivalence tests link the real ones.
#include <ogn/checked/compute.hpp>
#include <array>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
int sw_calls = 0, hmm_calls = 0, checks = 0;
template<class E, class F> void no_dispatch(F f) {
    try { f(); } catch (const E&) {
        if (sw_calls || hmm_calls) throw std::runtime_error("kernel reached on rejected input");
        ++checks;
        return;
    }
    throw std::runtime_error("expected preflight rejection");
}
}
namespace ogn::cpu {
void run_sw_affine_cpu(const sw::Params& p, const sw::Scoring&) {
    ++sw_calls;
    for (int t = 0; t < p.n_pairs; ++t) {
        const int k = p.pair_idx ? p.pair_idx[t] : t;
        p.scores[k] = 42; p.best_i[k] = 1; p.best_j[k] = 1;
    }
}
void run_pairhmm_cpu(const phmm::Params& p) {
    ++hmm_calls;
    for (int k = 0; k < p.n_pairs; ++k) p.ll[k] = -42.0f;
}
}
int main() {
    using namespace ogn::checked;
    try {
        constexpr std::array offsets{0, 0}, lengths{1, 1}, bad_lengths{1, 2}, bad_index{0, 2};
        const PackedSequences p{bytes("A"), offsets, lengths};
        const PackedSequences bad{bytes("A"), offsets, bad_lengths};
        const PairHmmWeights w(0,0,0,0,0,0,0,0,0);
        no_dispatch<std::invalid_argument>([&]{ (void)smith_waterman(p,bad); });
        no_dispatch<std::invalid_argument>([&]{ (void)pair_hmm(p,bad,w); });
        no_dispatch<std::invalid_argument>([&]{ (void)smith_waterman_indexed(p,p,bad_index); });
        Limits lim; lim.max_dp_cells = 7; // only the second pair exceeds the budget
        no_dispatch<std::length_error>([&]{ (void)smith_waterman(p,p,{},lim); });
        no_dispatch<std::length_error>([&]{ (void)pair_hmm(p,p,w,lim); });
        auto invalid = w; invalid.log_trans_D_to_D = std::numeric_limits<float>::quiet_NaN();
        no_dispatch<std::invalid_argument>([&]{ (void)pair_hmm(p,p,invalid); });
        (void)smith_waterman({},{}); (void)pair_hmm({},{},w);
        (void)smith_waterman_indexed(p,p,{});
        if (sw_calls || hmm_calls) throw std::runtime_error("empty task dispatched");
        ++checks;
        const auto sw = smith_waterman(p,p); const auto hmm = pair_hmm(p,p,w);
        if (sw_calls != 1 || hmm_calls != 1 || sw.scores != std::vector{42,42} ||
            hmm != std::vector{-42.0f,-42.0f}) throw std::runtime_error("valid dispatch did not occur exactly once");
        ++checks;
        std::cout << "preflight: PASS; checks=" << checks << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << '\n'; return 1;
    }
}
