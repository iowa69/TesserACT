// M5 (v1.8, TESSERACT_SCAF_RUNNERUP, default off): a scaffold join must beat the runner-up
// partner of BOTH of its ports by --tie-ratio.
//
// The release joins two ports that are each other's best partner above a support floor
// (min(10, max(3, 0.06 x theta)) pairs) and never asks how close the second-best partner was.
//
// Fixtures: unitigs with no graph link between them (k = 31, theta = 40, floor 3, tie ratio 2),
// pairs spelled from P.gap.Q, P.gap.R (and S.gap.Q): read 1 at the end of the first, read 2 at
// the start of the second, 60 bases apart.
//   7 / 6    P's end holds 7 pairs to Q and 6 to R     release joins P-Q; M5 refuses (7 < 2 x 6)
//   9 / 1    9 to Q, 1 to R                            joined either way (9 >= 2 x 1)
//   7 / 0    no second partner                         joined either way
//   8 / 5 at the other port: Q's start is reached by P (8) and by S (5): P's port has no
//            runner-up, Q's has -- refused with M5 (the rule reads both ports).
#include "resolve_evidence.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;

namespace {

struct ScafFixture {
    std::string p = dna(3000, 401), q = dna(3000, 402), r = dna(3000, 403), s = dna(3000, 404);
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;
    ScafFixture() {
        graph.setK(31);
        for (const std::string* seq : {&p, &q, &r, &s}) {
            ts::Unitig n;
            n.seq = *seq;
            n.coverage = 40.0;
            graph.nodes.push_back(n);
            wpr::within(pairs, *seq);
        }
    }
    // `n` pairs across a 60-base gap from the end of `from` into the start of `to`.
    void link(const std::string& from, const std::string& to, size_t n, unsigned seed) {
        const std::string hap = from + dna(60, seed) + to;
        for (size_t i = 0; i < n; ++i) wpr::fragment(pairs, hap, from.size() - 130 - i, 300);
    }
    bool scaffolded(const wpr::Run& run, const std::string& a, const std::string& b) const {
        const std::string tail = a.substr(a.size() - 80), head = b.substr(100, 80);   // the release drops k-1 bases after a gap
        for (const std::string& c : run.contigs) {
            if (c.find('N') == std::string::npos) continue;
            for (const std::string& x : {c, rc(c)}) {
                const size_t at = x.find(tail), bt = x.find(head);
                if (at != std::string::npos && bt != std::string::npos && at < bt) return true;
            }
        }
        return false;
    }
};

wpr::Run run(const ScafFixture& fx, const ts::SequenceStore& reads, const char* flag) {
    setFlag("TESSERACT_SCAF_RUNNERUP", flag);
    return wpr::resolve(fx.graph, reads, 2.0, true);
}
long long refused(const wpr::Run& r) {
    const auto l = lines(r.log, "[scaf-runnerup]");
    return l.size() == 1 ? field(l[0], "refused") : -1;
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();

    using ts::detail::scaffoldBeatsRunnerUp;
    expect(scaffoldBeatsRunnerUp(7, 0, 3.0) && scaffoldBeatsRunnerUp(7, -1, 3.0), "predicate: no runner-up passes");
    expect(!scaffoldBeatsRunnerUp(7, 6, 2.0) && scaffoldBeatsRunnerUp(12, 6, 2.0) && !scaffoldBeatsRunnerUp(11.9, 6, 2.0),
           "predicate: best >= ratio x runner-up, the ratio included");
    expect(scaffoldBeatsRunnerUp(9, 3, 3.0) && !scaffoldBeatsRunnerUp(9, 3.1, 3.0), "predicate: the default --tie-ratio 3");
    expect(scaffoldBeatsRunnerUp(6, 6, 1.0) && !scaffoldBeatsRunnerUp(5, 6, 1.0), "predicate: ratio 1 is plain best-of-two");

    struct Case { const char* name; size_t toQ, toR, sToQ; bool m5Joins; };
    for (const Case& c : {Case{"7/6", 7, 6, 0, false}, Case{"9/1", 9, 1, 0, true}, Case{"7/0", 7, 0, 0, true},
                          Case{"8/5 at the other port", 8, 0, 5, false}}) {
        ScafFixture fx;
        fx.link(fx.p, fx.q, c.toQ, 411);
        if (c.toR) fx.link(fx.p, fx.r, c.toR, 412);
        if (c.sToQ) fx.link(fx.s, fx.q, c.sToQ, 413);
        expect(fx.graph.validate().empty(), std::string(c.name) + ": valid graph");
        const auto reads = store(fx.pairs, "scaf");
        const wpr::Run off = run(fx, reads, nullptr), zero = run(fx, reads, "0"), on = run(fx, reads, "1");
        const std::string tag = std::string(c.name) + ": ";
        std::printf("%srelease scaffoldJoins=%zu, M5 scaffoldJoins=%zu refused=%lld\n", tag.c_str(),
                    off.stats.scaffoldJoins, on.stats.scaffoldJoins, refused(on));
        expect(off.stats.scaffoldJoins == 1 && fx.scaffolded(off, fx.p, fx.q), tag + "release scaffolds P to Q");
        expect(lines(off.log, "[scaf-runnerup]").empty(), tag + "release prints no [scaf-runnerup] line");
        expect(off.contigs == zero.contigs && off.log == zero.log, tag + "flag =0 is the unset path, contigs and log");
        if (c.m5Joins) {
            expect(on.contigs == off.contigs && refused(on) == 0, tag + "M5 keeps a join that beats its runner-up");
        } else {
            expect(on.stats.scaffoldJoins == 0 && !fx.scaffolded(on, fx.p, fx.q) && refused(on) == 1,
                   tag + "M5 refuses the join: the runner-up is within the tie ratio");
            expect(on.contigs.size() == off.contigs.size() + 1, tag + "M5: one contig more, no other change");
        }
    }
    {   // the ratio is --tie-ratio: at 1.1 the 7/6 join passes
        ScafFixture fx;
        fx.link(fx.p, fx.q, 7, 411);
        fx.link(fx.p, fx.r, 6, 412);
        const auto reads = store(fx.pairs, "scaf-ratio");
        setFlag("TESSERACT_SCAF_RUNNERUP", "1");
        const wpr::Run loose = wpr::resolve(fx.graph, reads, 1.1, true);
        expect(loose.stats.scaffoldJoins == 1 && refused(loose) == 0, "M5 with --tie-ratio 1.1: 7 >= 1.1 x 6, joined");
    }
    setFlag("TESSERACT_SCAF_RUNNERUP", nullptr);
    return finish("test_v18_scaf_runnerup (M5)");
}
