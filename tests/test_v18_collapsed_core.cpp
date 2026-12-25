// M2 (v1.8, TESSERACT_COLLAPSED_CORE, default off): a short unitig whose both ends branch and
// whose depth is above 1.3x its expected single-copy depth is a collapsed repeat, whatever the
// 1.6x depth test says.
//
// Fixture: wpr::CoreFixture (tests/test_v18_wpr_fixtures.h), E. coli library 2 NODE_140 in miniature.
//   release  C passes as unique, is joined to A1 (20 pairs against 4), and the chain [A1, C]
//            then follows C's pairs to B2 (20 + 0 against 4 + 6): the contig A1.C.B2 exists in
//            neither copy of the genome. The pairs of the one unique member say B1.
//   M2       C is a repeat: it seeds no chain and casts no vote; A1 and A2 look through it and
//            the spanning pairs join A1.C.B1 and A2.C.B2.
// Also the predicate itself (detail::isCollapsedCore), and that the rule leaves a core at
// single-copy depth, a core no fragment can span and a core with an unbranched end alone.
#include "resolve_evidence.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;

namespace {

// The log without its elapsed times ("seconds=0.00"): on a busy machine two equal runs differ there.
std::string noTimes(std::string s) {
    for (size_t at = 0; (at = s.find("seconds=", at)) != std::string::npos;) {
        const size_t from = at + 8, to = s.find_first_not_of("0123456789.", from);
        s.erase(from, (to == std::string::npos ? s.size() : to) - from);
        at = from;
    }
    return s;
}

void predicateChecks() {
    using ts::detail::isCollapsedCore;
    const double thr = 64.0, mult = 1.6, reach = 400.0;   // single-copy depth 40
    expect(isCollapsedCore(150, 60.0, thr, mult, 2, 2, reach), "predicate: 1.5x single, both ends branch, spannable -> core");
    expect(!isCollapsedCore(150, 52.0, thr, mult, 2, 2, reach), "predicate: exactly 1.3x single is not over the bar");
    expect(isCollapsedCore(150, 52.1, thr, mult, 2, 2, reach), "predicate: just over 1.3x single is");
    expect(!isCollapsedCore(150, 65.0, thr, mult, 2, 2, reach), "predicate: above the repeat threshold is the depth test's, not a core");
    expect(isCollapsedCore(150, 64.0, thr, mult, 3, 2, reach), "predicate: at the repeat threshold (not above it) still a core");
    expect(!isCollapsedCore(150, 60.0, thr, mult, 1, 2, reach) && !isCollapsedCore(150, 60.0, thr, mult, 2, 1, reach) &&
           !isCollapsedCore(150, 60.0, thr, mult, 0, 0, reach), "predicate: an unbranched end is not a core");
    expect(!isCollapsedCore(401, 60.0, thr, mult, 2, 2, reach) && isCollapsedCore(400, 60.0, thr, mult, 2, 2, reach),
           "predicate: longer than a fragment can span is not a core");
    // The bar follows the unitig's own threshold (theta x the GC expectation when that applies).
    expect(!isCollapsedCore(150, 60.0, 128.0, mult, 2, 2, reach) && isCollapsedCore(150, 110.0, 128.0, mult, 2, 2, reach),
           "predicate: relative to the unitig's own expected depth");
    expect(!isCollapsedCore(150, 60.0, 0.0, mult, 2, 2, reach), "predicate: no threshold, no call");
}

wpr::Run run(const wpr::CoreFixture& fx, const ts::SequenceStore& reads, const char* flag) {
    setFlag("TESSERACT_COLLAPSED_CORE", flag);
    return wpr::resolve(fx.graph, reads);
}
long long cores(const wpr::Run& r) {
    const auto l = lines(r.log, "[collapsed-core]");
    return l.size() == 1 ? field(l[0], "cores") : -1;
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();
    predicateChecks();

    {
        const wpr::CoreFixture fx;
        expect(fx.graph.validate().empty(), "fixture: valid bidirected graph with k-1 overlaps");
        const auto reads = store(fx.pairs, "core");
        const std::string wrong = fx.through(fx.a1, fx.b2), right1 = fx.through(fx.a1, fx.b1),
                          right2 = fx.through(fx.a2, fx.b2);
        const wpr::Run off = run(fx, reads, nullptr), zero = run(fx, reads, "0"), on = run(fx, reads, "1");
        std::printf("release: %zu contigs, A1.C.B2=%d A1.C.B1=%d A2.C.B2=%d | M2: %zu contigs, A1.C.B2=%d A1.C.B1=%d A2.C.B2=%d\n",
                    off.contigs.size(), off.has(wrong), off.has(right1), off.has(right2), on.contigs.size(),
                    on.has(wrong), on.has(right1), on.has(right2));
        expect(off.has(wrong) && !off.has(right1), "release: the core's pairs carry the chain into the wrong copy (the defect)");
        expect(lines(off.log, "[collapsed-core]").empty(), "release: no [collapsed-core] line");
        expect(off.contigs == zero.contigs && noTimes(off.log) == noTimes(zero.log), "flag =0 is the unset path, contigs and log");
        expect(cores(on) == 1, "M2: exactly the core is flagged");
        expect(!on.has(wrong), "M2: the chimeric contig is gone");
        expect(on.has(right1) && on.has(right2), "M2: both copies are joined through the core by their spanning pairs");
        expect(on.contigs.size() == 2, "M2: two contigs, one per copy");
    }
    {   // a core at single-copy depth is left alone: the rule needs the depth signal
        const wpr::CoreFixture fx(44.0);
        const auto reads = store(fx.pairs, "core-flat");
        const wpr::Run off = run(fx, reads, nullptr), on = run(fx, reads, "1");
        expect(cores(on) == 0 && on.contigs == off.contigs, "M2: a both-ends-branching unitig at 1.1x single is not a core");
    }
    {   // an unbranched end: the same unitig with one way in is ordinary unique sequence
        wpr::CoreFixture fx;
        fx.graph.nodes[wpr::CoreFixture::A2].ends[1].clear();
        fx.graph.nodes[wpr::CoreFixture::C].ends[0] = {{wpr::CoreFixture::A1, 1}};
        expect(fx.graph.validate().empty(), "fixture: valid graph after removing A2's link");
        const auto reads = store(fx.pairs, "core-one-in");
        const wpr::Run off = run(fx, reads, nullptr), on = run(fx, reads, "1");
        expect(cores(on) == 0 && on.contigs == off.contigs, "M2: one way in, two ways out is a fork, not a collapsed core");
    }
    setFlag("TESSERACT_COLLAPSED_CORE", nullptr);
    return finish("test_v18_collapsed_core (M2)");
}
