// WP-R part B, the SPAdes resolver ports of the port specification 5.14 that decide who votes at a contested
// chain end (all default off):
//   TESSERACT_SPADES_RR_AMBIGUOUS_ALL + TESSERACT_SPADES_RR_SUPPORT_RATIO   rules 24 + 25
//   TESSERACT_SPADES_RR_REACH_ALL                                           rule 23
//   TESSERACT_SPADES_RR_TRIVIAL_SUFFIX                                      rule 22
//   TESSERACT_SPADES_RR_WEIGHT                                              rule 26
// The numbers of the port specification tests are tested on the pure functions (src/resolve_evidence.h);
// the resolver is then run on the collapsed-core fixture to see the wiring, the counters and
// the ledger rows.
#include "resolve_evidence.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;
using ts::detail::BranchEvidence;
using ts::detail::Voter;

namespace {

BranchEvidence row(uint64_t source, bool repeat, std::vector<double> observed, std::vector<double> expected,
                   bool silent = false) {
    BranchEvidence r;
    r.source = source;
    r.repeat = repeat;
    r.scores = std::move(observed);
    r.expected = std::move(expected);
    r.silent = silent;
    return r;
}

void expectedPairsChecks() {
    using namespace ts::detail;
    // A flat window: every fragment is 300 bp long.
    std::vector<uint64_t> hist(400, 0);
    hist[300] = 5000;
    expect(!centralInsertWindow(std::vector<uint64_t>(400, 1), 100000).usable(), "window: too few pairs is unusable");
    const InsertWindow w = centralInsertWindow(hist);
    expect(w.usable() && w.lo == 300 && w.hi == 300 && std::fabs(w.mass - 1.0) < 1e-9, "window: a spike is its own 10th-90th percentile");
    // Two long unitigs joined directly (interLen 0): fragments of 300 with 100 bp reads put read 1
    // in the source and read 2 in the destination for starts in a window of about 300 - 100 = 200 bases
    // minus the k-1 overlap geometry; the expectation scales linearly with depth.
    const double e1 = expectedPairs(w, 3000, 3000, 0, 31, 100, 40.0);
    const double e2 = expectedPairs(w, 3000, 3000, 0, 31, 100, 80.0);
    expect(e1 > 50 && e1 < 80, "expected pairs: ~230 fragment starts x 40/140 = 66 pairs at 40x across a direct junction (" + std::to_string(e1) + ")");
    expect(std::fabs(e2 - 2 * e1) < 1e-9, "expected pairs: linear in depth");
    expect(expectedPairs(w, 3000, 3000, 400, 31, 100, 40.0) == 0.0, "expected pairs: a destination 400 bases away cannot be reached by a 300 bp fragment");
    expect(expectedPairs(w, 3000, 3000, 0, 31, 100, 0.0) == 0.0, "expected pairs: no depth, no expectation");
    expect(expectedPairs(InsertWindow(), 3000, 3000, 0, 31, 100, 40.0) == 0.0, "expected pairs: no window, no expectation");
    // A shorter source gives fewer placements.
    expect(expectedPairs(w, 120, 3000, 0, 31, 100, 40.0) < e1, "expected pairs: a short source holds fewer read starts");
}

void ambiguousAllChecks() {
    // the port specification test: observed {14, 5} of expected {20, 20} is dropped at any depth (both are
    // above 0.3 x expected = 6? 5 < 6: so at ratio 0.2 the source supports both and is dropped;
    // at 0.3 it supports only the first and decides). The two ship together: the second half of
    // the test uses a stray pair.
    const std::vector<uint64_t> dest{10, 20};
    {
        std::vector<BranchEvidence> ev{row(1, false, {14, 5}, {20, 20})};
        ts::detail::VoterRules r;
        r.ambiguousAll = true;
        r.supportRatio = 0.2;
        const auto out = ts::detail::applyVoterRules(dest, ev, r);
        expect(out.state[0] == Voter::Shared && out.scores[0] == 0 && out.scores[1] == 0,
               "AMBIGUOUS_ALL: {14,5} of {20,20} supports both at ratio 0.2 and is dropped, whatever its depth");
        r.supportRatio = 0.3;
        const auto out3 = ts::detail::applyVoterRules(dest, ev, r);
        expect(out3.state[0] == Voter::Votes && out3.scores[0] == 14 && out3.scores[1] == 5,
               "AMBIGUOUS_ALL: at ratio 0.3 the 5 of 20 is not support and the source decides");
        r.ambiguousAll = false;
        r.supportRatio = 0.0;
        const auto release = ts::detail::applyVoterRules(dest, ev, r);
        expect(release.state[0] == Voter::Votes, "release: a unique-depth source is never dropped as shared");
    }
    {   // {0, 2} of {2.5, 2.5} decides: the 2 pairs are 80 % of the expectation, the 0 supports nothing.
        std::vector<BranchEvidence> ev{row(1, false, {0, 2}, {2.5, 2.5})};
        ts::detail::VoterRules r;
        r.ambiguousAll = true;
        r.supportRatio = 0.3;
        const auto out = ts::detail::applyVoterRules(dest, ev, r);
        expect(out.state[0] == Voter::Votes && out.scores[1] == 2, "AMBIGUOUS_ALL: {0,2} of {2.5,2.5} decides (src/resolve.cpp 1333-1341)");
    }
    {   // one stray pair: with "score > 0" it silences a good voter, with the ratio it does not.
        std::vector<BranchEvidence> ev{row(1, false, {30, 1}, {40, 40})};
        ts::detail::VoterRules r;
        r.ambiguousAll = true;
        expect(ts::detail::applyVoterRules(dest, ev, r).state[0] == Voter::Shared,
               "AMBIGUOUS_ALL without a ratio: one stray pair silences a decisive voter (why the two ship together)");
        r.supportRatio = 0.3;
        expect(ts::detail::applyVoterRules(dest, ev, r).state[0] == Voter::Votes, "AMBIGUOUS_ALL with the ratio: the stray pair is noise");
    }
    {   // without an expectation the ratio falls back to "at least one pair"
        std::vector<BranchEvidence> ev{row(1, false, {30, 1}, {})};
        ts::detail::VoterRules r;
        r.ambiguousAll = true;
        r.supportRatio = 0.3;
        expect(ts::detail::applyVoterRules(dest, ev, r).state[0] == Voter::Shared, "no expectation model: one pair supports");
    }
    {   // the rule needs a contested end
        std::vector<BranchEvidence> ev{row(1, false, {14, 5}, {20, 20})};
        ts::detail::VoterRules r;
        r.ambiguousAll = true;
        r.supportRatio = 0.1;
        const auto out = ts::detail::applyVoterRules({10, 10}, ev, r);
        expect(out.distinctDestinations == 1 && out.state[0] == Voter::Votes, "AMBIGUOUS_ALL: routes to one destination are one alternative, nothing to drop");
    }
}

void reachAllChecks() {
    // A source that reaches the near exit (expected 12) but not one 185 bases further (expected 0).
    const std::vector<uint64_t> dest{10, 20};
    std::vector<BranchEvidence> ev{row(1, false, {9, 0}, {12, 0}), row(2, false, {6, 5}, {10, 9})};
    ts::detail::VoterRules r;
    const auto off = ts::detail::applyVoterRules(dest, ev, r);
    expect(off.state[0] == Voter::Votes && off.scores[0] == 15, "release: the source that cannot reach the far exit votes");
    r.reachAll = true;
    const auto on = ts::detail::applyVoterRules(dest, ev, r);
    expect(on.state[0] == Voter::OutOfReach && on.state[1] == Voter::Votes, "REACH_ALL: the source that cannot reach the far exit is dropped");
    expect(on.scores[0] == 6 && on.scores[1] == 5, "REACH_ALL: only the source that can reach both counts");
    std::vector<BranchEvidence> noModel{row(1, false, {9, 0}, {})};
    expect(ts::detail::applyVoterRules(dest, noModel, r).state[0] == Voter::Votes, "REACH_ALL: no expectation model, no verdict");
}

void trivialSuffixChecks() {
    // a1 and a2 merge into r, which forks to c1 and c2: chain [a1, r]. Junction ahead of r: only r
    // enters it. Junction ahead of a1: a1 and a2 enter it (r is the merge).
    using ts::detail::trivialSuffix;
    for (double thetaX : {1.2, 1.5, 2.0}) {
        (void)thetaX;   // the rule reads topology, not depth: the verdict is the same at any multiple
        const auto silent = trivialSuffix({2, 1}, {0, 0});
        expect(silent.size() == 2 && silent[0] == 0 && silent[1] == 1, "TRIVIAL_SUFFIX: r never votes, a1 (behind the merge) does");
    }
    expect(trivialSuffix({1, 1, 1}, {0, 0, 0}) == std::vector<char>({1, 1, 1}), "TRIVIAL_SUFFIX: a chain with no merge at all is all suffix");
    expect(trivialSuffix({1, 2, 1}, {0, 0, 0}) == std::vector<char>({0, 0, 1}), "TRIVIAL_SUFFIX: the walk stops at the first merge");
    // a simple bubble (arm x of x|y) is stepped over: the arm keeps its vote and the walk continues behind it
    expect(trivialSuffix({1, 2, 1}, {0, 1, 0}) == std::vector<char>({1, 0, 1}), "TRIVIAL_SUFFIX: a simple bubble is stepped over");
    // the evidence rows
    const std::vector<uint64_t> dest{10, 20};
    std::vector<BranchEvidence> ev{row(1, false, {10, 1}, {12, 12}, true), row(2, false, {3, 7}, {12, 12})};
    ts::detail::VoterRules r;
    const auto out = ts::detail::applyVoterRules(dest, ev, r);
    expect(out.state[0] == Voter::TrivialSuffix && out.scores[0] == 3 && out.scores[1] == 7, "TRIVIAL_SUFFIX: a silent row does not vote");
    const auto one = ts::detail::applyVoterRules({10}, ev, r);
    expect(one.state[0] == Voter::Votes, "TRIVIAL_SUFFIX: nothing is contested with one destination, every row votes");
}

void weightChecks() {
    // Three voters with expected 10, 10, 30 (the port specification test).
    const std::vector<uint64_t> dest{10, 20};
    const std::vector<Voter> votes(3, Voter::Votes);
    // row i supports destination 10 (support[i] = 1), destination 20 (2) or neither (0).
    auto weights = [&](int a, int b, int c) {
        auto r = [&](uint64_t src, int to, double exp) {
            return row(src, false, {to == 1 ? 0.8 * exp : 0.0, to == 2 ? 0.8 * exp : 0.0}, {exp, exp});
        };
        std::vector<BranchEvidence> ev{r(1, a, 10), r(2, b, 10), r(3, c, 30)};
        return ts::detail::rrWeights(dest, ev, votes, 0.3);
    };
    const auto all = weights(1, 1, 1);
    expect(all.accepted && all.best == 0 && std::fabs(all.weight[0] - 1.0) < 1e-9 && all.weight[1] == 0,
           "WEIGHT: all three voters for 10 -> weight 1, accepted");
    const auto big = weights(2, 0, 1);   // the voter with expected 30 for 10; one 10-voter for 20; one silent
    expect(std::fabs(big.weight[0] - 0.6) < 1e-9 && std::fabs(big.weight[1] - 0.2) < 1e-9 && big.accepted && big.best == 0,
           "WEIGHT: expected 30 for 10 against expected 10 for 20: 30/50 = 0.6 vs 10/50 = 0.2, accepted (0.2 < 0.6 / 1.5)");
    const auto contested = weights(2, 2, 1);   // 0.6 for 10, 0.4 for 20
    expect(std::fabs(contested.weight[0] - 0.6) < 1e-9 && std::fabs(contested.weight[1] - 0.4) < 1e-9,
           "WEIGHT: two 10-voters for 20 and the 30-voter for 10: weights 0.6 and 0.4");
    expect(contested.rival == contested.weight[1], "WEIGHT: the rival is the heaviest other destination");
    const auto two = weights(1, 1, 2);    // 20/50 = 0.4 for 10, 0.6 for 20: destination 20 is the heaviest
    expect(two.best == 1 && two.weight[0] < 0.5, "WEIGHT: the heaviest destination is found whichever it is");
    const auto split = weights(1, 0, 0);
    expect(!split.accepted && std::string(split.refusal) == "rr_weight_below_threshold", "WEIGHT: one voter of expected 10 in 50 is far below 0.6");
    const auto dead = weights(2, 2, 2);
    expect(dead.accepted && dead.best == 1, "WEIGHT: unanimous for the second destination is accepted");
    // a silenced voter is not in the denominator
    std::vector<Voter> silenced{Voter::Votes, Voter::TrivialSuffix, Voter::Votes};
    std::vector<BranchEvidence> ev{row(1, false, {8, 0}, {10, 10}), row(2, false, {0, 8}, {10, 10}), row(3, false, {24, 0}, {30, 30})};
    const auto s = ts::detail::rrWeights(dest, ev, silenced, 0.3);
    expect(s.accepted && std::fabs(s.weight[0] - 1.0) < 1e-9 && s.ideal[0] == 40.0, "WEIGHT: a silent source leaves the denominator");
}

long long counter(const wpr::Run& r, const char* tag, const char* key) {
    const auto l = lines(r.log, tag);
    return l.size() == 1 ? field(l[0], key) : -1;
}

void resolverWiring() {
    const wpr::CoreFixture fx;
    const auto reads = store(fx.pairs, "rr");
    const wpr::Run off = wpr::resolve(fx.graph, reads);
    expect(lines(off.log, "[rr-rules]").empty() && lines(off.log, "[pair-model]").empty(), "release prints no [rr-rules] or [pair-model] line");
    setFlag("TESSERACT_SPADES_RR_AMBIGUOUS_ALL", "0");
    setFlag("TESSERACT_SPADES_RR_SUPPORT_RATIO", "0");
    const wpr::Run zero = wpr::resolve(fx.graph, reads);
    expect(zero.contigs == off.contigs && zero.log == off.log, "flags =0 are the unset path, contigs and log");

    setFlag("TESSERACT_SPADES_RR_AMBIGUOUS_ALL", "1");
    setFlag("TESSERACT_SPADES_RR_SUPPORT_RATIO", "0.3");
    setFlag("TESSERACT_SPADES_RR_REACH_ALL", "1");
    setFlag("TESSERACT_SPADES_RR_TRIVIAL_SUFFIX", "1");
    setFlag("TESSERACT_SPADES_RR_WEIGHT", "1");
    const wpr::Run on = wpr::resolve(fx.graph, reads);
    expect(lines(on.log, "[rr-rules]").size() == 1 && counter(on, "[pair-model]", "usable") == 1, "all five rules on: counters printed, the pair model is usable");
    expect(counter(on, "[rr-rules]", "contestedEvals") > 0, "all five rules on: contested chain ends were evaluated");
    expect(!on.contigs.empty(), "all five rules on: contigs are produced");
    std::printf("rr rules on: %s\n", lines(on.log, "[rr-rules]").empty() ? "(no line)" : lines(on.log, "[rr-rules]")[0].c_str());
    // the release's mosaic A1.C.B2 must not appear with these rules on
    const std::string wrong = fx.through(fx.a1, fx.b2);
    expect(!on.has(wrong), "all five rules on: the mosaic A1.C.B2 is not built");

    // ledger rows carry the per-source verdicts
    const auto rows = wpr::withLedger("rr", [&] { wpr::resolve(fx.graph, reads); });
    size_t pairRows = 0;
    for (const auto& r : wpr::joinRows(rows, "pair")) { (void)r; ++pairRows; }
    expect(pairRows > 0, "ledger: pair decisions are recorded with the rules on");
    for (const char* f : {"TESSERACT_SPADES_RR_AMBIGUOUS_ALL", "TESSERACT_SPADES_RR_SUPPORT_RATIO", "TESSERACT_SPADES_RR_REACH_ALL",
                          "TESSERACT_SPADES_RR_TRIVIAL_SUFFIX", "TESSERACT_SPADES_RR_WEIGHT"})
        setFlag(f, nullptr);
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();
    expectedPairsChecks();
    ambiguousAllChecks();
    reachAllChecks();
    trivialSuffixChecks();
    weightChecks();
    resolverWiring();
    return finish("test_v18_rr_voters (PORT 5.14 rules 22-26)");
}
