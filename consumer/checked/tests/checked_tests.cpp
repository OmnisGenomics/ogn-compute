#include <ogn/checked/compute.hpp>
#include <array>
#include <bit>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <type_traits>

namespace {
using namespace ogn::checked;
static_assert(!std::is_default_constructible_v<PairHmmWeights>);
static_assert(!std::is_constructible_v<PairHmmWeights, float, float>);
int checks = 0;
std::uint64_t sw_pairs = 0, hmm_pairs = 0;
void check(bool value, std::string_view name) {
    if (!value) throw std::runtime_error(std::string(name));
    ++checks;
}
template<class Exception, class F> void rejects(std::string_view name, F f) {
    try { f(); } catch (const Exception&) { ++checks; return; }
    throw std::runtime_error("expected rejection: " + std::string(name));
}
PairHmmWeights weights() {
    return PairHmmWeights(std::log(0.97f), std::log(0.01f), std::log(0.90f),
        std::log(0.05f), std::log(0.05f), std::log(0.90f), std::log(0.10f),
        std::log(0.90f), std::log(0.10f));
}
PairHmmWeights distinct_weights() {
    return PairHmmWeights(std::log(0.91f), std::log(0.03f), std::log(0.71f),
        std::log(0.12f), std::log(0.17f), std::log(0.63f), std::log(0.37f),
        std::log(0.82f), std::log(0.18f));
}
// Independent raw-call fixtures. No checked wrapper helpers used here.
SwResults raw_sw(PackedSequences a, PackedSequences b, const ogn::sw::Scoring& s,
                  std::optional<std::span<const int>> indices = std::nullopt) {
    const auto count = a.offsets.size();
    SwResults r{std::vector<int>(count, -1), std::vector<int>(count, -1), std::vector<int>(count, -1)};
    static const std::uint8_t dummy_a = 0, dummy_b = 0;
    ogn::sw::Params p{};
    p.reads = a.bytes.empty() ? &dummy_a : a.bytes.data();
    p.refs = b.bytes.empty() ? &dummy_b : b.bytes.data();
    p.read_off = a.offsets.data(); p.ref_off = b.offsets.data();
    p.read_len = a.lengths.data(); p.ref_len = b.lengths.data();
    p.n_pairs = static_cast<int>(indices ? indices->size() : count);
    p.pair_idx = indices ? indices->data() : nullptr;
    p.scores = r.scores.data(); p.best_i = r.read_end.data(); p.best_j = r.ref_end.data();
    ogn::cpu::run_sw_affine_cpu(p, s);
    return r;
}
std::vector<float> raw_hmm(PackedSequences a, PackedSequences b, const PairHmmWeights& w) {
    std::vector<float> r(a.offsets.size());
    static const std::uint8_t dummy_a = 0, dummy_b = 0;
    ogn::phmm::Params p{};
    p.n_pairs = static_cast<int>(a.offsets.size());
    p.reads = a.bytes.empty() ? &dummy_a : a.bytes.data();
    p.haps = b.bytes.empty() ? &dummy_b : b.bytes.data();
    p.read_off = a.offsets.data(); p.hap_off = b.offsets.data();
    p.read_len = a.lengths.data(); p.hap_len = b.lengths.data(); p.ll = r.data();
    p.log_match_prob = w.log_match_prob;
    p.log_mismatch_prob = w.log_mismatch_prob;
    p.log_trans_M_to_M = w.log_trans_M_to_M;
    p.log_trans_M_to_I = w.log_trans_M_to_I;
    p.log_trans_M_to_D = w.log_trans_M_to_D;
    p.log_trans_I_to_M = w.log_trans_I_to_M;
    p.log_trans_I_to_I = w.log_trans_I_to_I;
    p.log_trans_D_to_M = w.log_trans_D_to_M;
    p.log_trans_D_to_D = w.log_trans_D_to_D;
    ogn::cpu::run_pairhmm_cpu(p);
    return r;
}
void same_sw(const SwResults& a, const SwResults& b) {
    check(a.scores == b.scores, "SW scores differ");
    check(a.read_end == b.read_end, "SW read ends differ");
    check(a.ref_end == b.ref_end, "SW reference ends differ");
    sw_pairs += a.scores.size();
}
void same_hmm(const std::vector<float>& a, const std::vector<float>& b) {
    check(a.size() == b.size(), "HMM result count differs");
    for (std::size_t k = 0; k < a.size(); ++k) {
        check(std::isfinite(a[k]), "HMM fixture nonfinite");
        check(std::bit_cast<std::uint32_t>(a[k]) == std::bit_cast<std::uint32_t>(b[k]), "HMM bits differ");
        ++hmm_pairs;
    }
}
void malformed() {
    const std::array one{1}, zero{0}, neg{-1}, two{2}, huge{std::numeric_limits<int>::max()};
    const std::array two_off{0, 0}, two_len{1, 1};
    const PackedSequences p{bytes("A"), zero, one}, twice{bytes("A"), two_off, two_len};
    const auto w = weights();
    const auto both = [&](PackedSequences a, PackedSequences b, std::string_view label) {
        rejects<std::invalid_argument>(label, [&]{ (void)smith_waterman(a,b); });
        rejects<std::invalid_argument>(label, [&]{ (void)pair_hmm(a,b,w); });
    };
    both({bytes("A"), zero, {}}, p, "short read length array");
    both(p, {bytes("A"), zero, {}}, "short target length array");
    both(p, twice, "different pair counts");
    both({bytes("A"), neg, one}, p, "negative read offset");
    both(p, {bytes("A"), neg, one}, "negative target offset");
    both({bytes("A"), zero, neg}, p, "negative read length");
    both(p, {bytes("A"), zero, neg}, "negative target length");
    both({bytes("A"), two, zero}, p, "offset past end even with zero length");
    both({bytes("A"), one, one}, p, "nonempty slice at end");
    both(p, {bytes("A"), zero, two}, "target length exceeds storage");
    both({bytes("A"), huge, huge}, p, "offset plus length would overflow int");
    both({{}, zero, one}, p, "nonempty slice in empty storage");
    both(p, {{}, zero, one}, "empty target storage");
    rejects<std::invalid_argument>("negative pair index", [&]{ (void)smith_waterman_indexed(p,p,neg); });
    rejects<std::invalid_argument>("out-of-range pair index", [&]{ (void)smith_waterman_indexed(p,p,one); });
    const std::array late_bad{0, 1};
    rejects<std::invalid_argument>("bad final pair index", [&]{ (void)smith_waterman_indexed(p,p,late_bad); });
    rejects<std::invalid_argument>("malformed unselected descriptor", [&]{
        const std::array offsets{0, -1};
        (void)smith_waterman_indexed({bytes("A"), offsets, two_len}, twice, zero);
    });
    ogn::sw::Scoring s{}; s.band = -1;
    rejects<std::invalid_argument>("negative band", [&]{ (void)smith_waterman(p,p,s); });
    const auto limits_both = [&](Limits lim, std::string_view label, PackedSequences a, PackedSequences b) {
        rejects<std::length_error>(label, [&]{ (void)smith_waterman(a,b,{},lim); });
        rejects<std::length_error>(label, [&]{ (void)pair_hmm(a,b,w,lim); });
    };
    Limits lim; lim.max_pairs = 1; limits_both(lim,"pair limit",twice,twice);
    lim = {}; lim.max_tasks = 1; limits_both(lim,"task limit",twice,twice);
    rejects<std::length_error>("duplicate indexed tasks count", [&]{ (void)smith_waterman_indexed(p,p,two_off,{},lim); });
    lim = {}; lim.max_buffer_bytes = 0; limits_both(lim,"buffer limit",p,p);
    lim = {}; lim.max_sequence_length = 0; limits_both(lim,"sequence limit",p,p);
    lim = {}; lim.max_dp_cells = 3; limits_both(lim,"work limit",p,p);
    lim = {}; lim.max_dp_cells = 7; limits_both(lim,"cumulative work limit",twice,twice);
    rejects<std::length_error>("repeated tasks charged", [&]{ (void)smith_waterman_indexed(p,p,two_off,{},lim); });
    lim = {}; lim.max_output_bytes = 3; limits_both(lim,"output limit",p,p);
    lim = {}; lim.max_workspace_bytes = 0; limits_both(lim,"workspace limit",p,p);
    lim = {}; lim.max_dp_cells = 3; s = {}; s.band = 1;
    rejects<std::length_error>("banded work uses conservative full budget", [&]{ (void)smith_waterman(p,p,s,lim); });
    const std::string long_seq(40'000, 'A'); const std::array long_len{40'000};
    const PackedSequences lp{bytes(long_seq), zero, long_len};
    lim = {}; lim.max_sequence_length = 40'000; lim.max_dp_cells = 2'000'000'000;
    s = {}; s.match = std::numeric_limits<std::int16_t>::max();
    rejects<std::length_error>("possible score overflow", [&]{ (void)smith_waterman(lp,lp,s,lim); });
    s = {}; s.gap_open = std::numeric_limits<std::int16_t>::max();
    rejects<std::length_error>("positive gap overflow", [&]{ (void)smith_waterman(lp,lp,s,lim); });
    const std::array members{&PairHmmWeights::log_match_prob, &PairHmmWeights::log_mismatch_prob,
        &PairHmmWeights::log_trans_M_to_M, &PairHmmWeights::log_trans_M_to_I,
        &PairHmmWeights::log_trans_M_to_D, &PairHmmWeights::log_trans_I_to_M,
        &PairHmmWeights::log_trans_I_to_I, &PairHmmWeights::log_trans_D_to_M,
        &PairHmmWeights::log_trans_D_to_D};
    for (auto member : members) {
        for (float bad : {std::numeric_limits<float>::quiet_NaN(), std::numeric_limits<float>::infinity(),
                          -std::numeric_limits<float>::infinity(), 0.01f, -1e30f}) {
            auto invalid = w; invalid.*member = bad;
            rejects<std::invalid_argument>("invalid model weight", [&]{ (void)pair_hmm(p,p,invalid); });
        }
    }
    auto extreme = w; extreme.log_match_prob = -4e28f;
    rejects<std::length_error>("cumulative path approaches sentinel", [&]{ (void)pair_hmm(p,p,extreme); });
    lim = {}; lim.max_sequence_length = 0;
    rejects<std::length_error>("single SW sequence limit", [&]{ (void)align(bytes("A"),bytes("A"),{},lim); });
    rejects<std::length_error>("single HMM sequence limit", [&]{ (void)likelihood(bytes("A"),bytes("A"),w,lim); });
}
void boundaries() {
    const std::array z{0}, o{1}, t{2}; const std::array duplicate{0, 0};
    const PackedSequences empty{{},z,z}, p{bytes("A"),z,o}, end{bytes("A"),o,z};
    const PackedSequences no_pairs{};
    const auto w = weights();
    check(smith_waterman(no_pairs,no_pairs).scores.empty(), "SW empty batch");
    check(pair_hmm(no_pairs,no_pairs,w).empty(), "HMM empty batch");
    same_sw(smith_waterman(empty,empty),raw_sw(empty,empty,{}));
    same_hmm(pair_hmm(empty,empty,w),raw_hmm(empty,empty,w));
    check(likelihood({}, {}, w) == 0.0f, "empty/empty HMM");
    check(align({},bytes("A")).score == 0, "empty SW read");
    for (auto a : {empty, p, end}) for (auto b : {empty, p, end}) {
        same_sw(smith_waterman(a,b),raw_sw(a,b,{}));
        same_hmm(pair_hmm(a,b,w),raw_hmm(a,b,w));
    }
    const auto none = smith_waterman_indexed(p,p,{});
    check(none.scores == std::vector{-1} && none.read_end == std::vector{-1} && none.ref_end == std::vector{-1}, "empty selection");
    same_sw(smith_waterman_indexed(p,p,duplicate),raw_sw(p,p,{},std::span<const int>(duplicate)));
    const std::array offs{0,1}, lens{1,1}; const std::array select{1,1,0,1};
    const PackedSequences q{bytes("Aa"),offs,lens};
    same_sw(smith_waterman_indexed(q,q,select),raw_sw(q,q,{},std::span<const int>(select)));
    same_sw(smith_waterman_indexed(q,q,o),raw_sw(q,q,{},std::span<const int>(o)));
    check(smith_waterman_indexed(q,q,o).scores[0] == -1, "unselected result");
    check(align(bytes("a"),bytes("A")).score == 2, "SW case folding preserved");
    check(align(bytes("N"),bytes("?")).score == 2, "SW unknown match preserved");
    check(likelihood(bytes("a"),bytes("A"),w) == likelihood(bytes("A"),bytes("C"),w), "HMM byte equality preserved");
    const std::string nul("A\0",2); const PackedSequences nul_p{bytes(nul),z,t};
    same_sw(smith_waterman(nul_p,nul_p),raw_sw(nul_p,nul_p,{}));
    same_hmm(pair_hmm(nul_p,nul_p,w),raw_hmm(nul_p,nul_p,w));
    check(std::abs(likelihood(bytes("A"),bytes("A"),w) - std::log(.90 * .97)) < 1e-5,"one-base hand check");
    const PairHmmWeights all_zero(0,0,0,0,0,0,0,0,0);
    same_hmm(pair_hmm(p,p,all_zero),raw_hmm(p,p,all_zero)); // explicitly supplied log(1), not normalized
    Limits lim; lim.max_pairs = 1; lim.max_tasks = 1; lim.max_sequence_length = 1;
    lim.max_buffer_bytes = 1; lim.max_dp_cells = 4; lim.max_output_bytes = 3 * sizeof(int);
    lim.max_workspace_bytes = 2 * 3 * sizeof(float);
    check(smith_waterman(p,p,{},lim).scores[0] == 2, "exact SW budget boundary");
    check(pair_hmm(p,p,w,lim).size() == 1, "exact HMM work boundary");
    // The CPU API does not enforce the shared GPU length constant of 1024.
    const std::string long_hap(1025,'A'); const std::array len{1025};
    const PackedSequences long_p{bytes(long_hap),z,len};
    same_hmm(pair_hmm(p,long_p,w),raw_hmm(p,long_p,w));
    same_hmm(pair_hmm(long_p,p,w),raw_hmm(long_p,p,w));
}
void equivalence() {
    std::mt19937 rng(0x4f474eU);
    constexpr std::array<std::uint8_t,10> alphabet{'A','C','G','T','a','c','N','?',0,255};
    for (int batch = 0; batch < 256; ++batch) {
        std::vector<std::uint8_t> a(1 + rng()%64), b(1 + rng()%64);
        for (auto& x : a) x = alphabet[rng()%alphabet.size()];
        for (auto& x : b) x = alphabet[rng()%alphabet.size()];
        const auto n = 1 + rng()%12;
        std::vector<int> ao(n), al(n), bo(n), bl(n);
        for (std::size_t k = 0; k < n; ++k) {
            ao[k] = static_cast<int>(rng()%(a.size()+1));
            bo[k] = static_cast<int>(rng()%(b.size()+1));
            al[k] = static_cast<int>(rng()%(a.size()-static_cast<std::size_t>(ao[k])+1));
            bl[k] = static_cast<int>(rng()%(b.size()-static_cast<std::size_t>(bo[k])+1));
            if (k > 0 && k%4 == 0) { ao[k] = ao[k-1]; al[k] = al[k-1]; }
        }
        const PackedSequences pa{a,ao,al}, pb{b,bo,bl};
        ogn::sw::Scoring s{};
        same_sw(smith_waterman(pa,pb,s),raw_sw(pa,pb,s));
        s.band = static_cast<std::int16_t>(1 + rng()%9);
        s.match = 5; s.mismatch = -3; s.gap_open = -7; s.gap_extend = -1;
        same_sw(smith_waterman(pa,pb,s),raw_sw(pa,pb,s));
        s.band = 0; s.match = 1; s.mismatch = 2; s.gap_open = 3; s.gap_extend = 1;
        s.use_xdrop = true; s.xdrop_threshold = 1; // ignored by CPU
        same_sw(smith_waterman(pa,pb,s),raw_sw(pa,pb,s));
        std::vector<int> tasks(1 + rng()%(n+2));
        for (auto& k : tasks) k = static_cast<int>(rng()%n);
        same_sw(smith_waterman_indexed(pa,pb,tasks,s),raw_sw(pa,pb,s,std::span<const int>(tasks)));
        auto w = (batch%2 == 0) ? weights() : distinct_weights();
        same_hmm(pair_hmm(pa,pb,w),raw_hmm(pa,pb,w));
        same_hmm(pair_hmm(pb,pa,w),raw_hmm(pb,pa,w));
    }
}
}
int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("expected malformed, boundaries or equivalence");
        const std::string_view group = argv[1];
        if (group == "malformed") malformed();
        else if (group == "boundaries") boundaries();
        else if (group == "equivalence") equivalence();
        else throw std::runtime_error("unknown test group");
        std::cout << group << ": PASS; checks=" << checks << "; SW compared result slots=" << sw_pairs
                  << "; PairHMM bitwise comparisons=" << hmm_pairs << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << '\n'; return 1;
    }
}
