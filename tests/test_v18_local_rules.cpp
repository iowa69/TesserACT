// WP-R part B, the three local-expectation rules of PLAN 1.2 (all default off):
//   R4  TESSERACT_LOCAL_UNIQUE     a unitig the depth test calls a repeat but whose neighbourhood
//                                  continues its depth is anchorable
//   R5  TESSERACT_DROPOUT_LOCAL    dropout-bridge eligibility around the unitig's own expected
//                                  single-copy depth
//   R6  TESSERACT_PAIR_BAR_LOCAL   the pair bar is a fraction of the pairs expected at the local
//                                  depth, never raised globally
#include <filesystem>
#include <fstream>

#include "dropout_bridge.h"
#include "resolve.h"
#include "resolve_evidence.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;

namespace {

void predicateChecks() {
    using namespace ts::detail;
    const size_t one[2] = {1, 1};
    const double mid[2] = {1.0, 1.2};
    const bool none[2] = {false, false};
    expect(localUniqueness(1000, 31, one, mid, none) == LocalUnique::Unique, "R4 predicate: one non-weak neighbour each side at 1.0x and 1.2x");
    expect(localUniqueness(61, 31, one, mid, none) == LocalUnique::TooShort, "R4 predicate: shorter than 2k never");
    expect(localUniqueness(62, 31, one, mid, none) == LocalUnique::Unique, "R4 predicate: exactly 2k is long enough");
    const size_t fork[2] = {1, 2};
    expect(localUniqueness(1000, 31, fork, mid, none) == LocalUnique::Neighbours, "R4 predicate: a strong branch on one side refuses");
    const size_t dead[2] = {0, 1};
    expect(localUniqueness(1000, 31, dead, mid, none) == LocalUnique::Neighbours, "R4 predicate: a side with no non-weak neighbour refuses");
    const double half[2] = {0.5, 1.0};
    expect(localUniqueness(1000, 31, one, half, none) == LocalUnique::Depth, "R4 predicate: a flank at half the depth is a collapsed repeat's flank");
    const double wide[2] = {1.0, 1.7};
    expect(localUniqueness(1000, 31, one, wide, none) == LocalUnique::Depth, "R4 predicate: 1.7x is outside 0.75-1.6x");
    const double edge[2] = {0.75, 1.6};
    const double lowish[2] = {0.65, 1.0};
    expect(localUniqueness(1000, 31, one, lowish, none) == LocalUnique::Depth, "R4 predicate: 0.65x (GC-biased flank of a 2-copy repeat) refuses");
    expect(localUniqueness(1000, 31, one, edge, none) == LocalUnique::Unique, "R4 predicate: the band includes both ends");
    const bool core[2] = {false, true};
    expect(localUniqueness(1000, 31, one, mid, core) == LocalUnique::Core, "R4 predicate: a collapsed-core neighbour proves nothing");
    expect(std::string(localUniqueReason(LocalUnique::Depth)).find("0.75-1.6x") != std::string::npos, "R4: the ledger reason names the band");

    expect(dropoutDepthEligible(40, 40) && dropoutDepthEligible(16, 40) && dropoutDepthEligible(64, 40), "R5 predicate: 0.4 to 1.6 x the expectation, ends included");
    expect(!dropoutDepthEligible(15.9, 40) && !dropoutDepthEligible(64.1, 40), "R5 predicate: outside the band");
    expect(dropoutDepthEligible(250, 200) && !dropoutDepthEligible(250, 40), "R5 predicate: the band moves with the local expectation");

    expect(localPairBar(2, 0) == 2 && localPairBar(2, 3) == 2 && localPairBar(2, 5) == 2, "R6 predicate: the floor holds where the expectation is low");
    expect(std::fabs(localPairBar(2, 66) - 23.1) < 1e-9 && std::fabs(localPairBar(6, 300) - 105.0) < 1e-9 && localPairBar(6, 10) == 6, "R6 predicate: 35 % of the expectation where it is high, never below the release bar");
    expect(localPairBar(3, -5) == 3, "R6 predicate: a negative expectation is no expectation");
}

// ---- R4 ---------------------------------------------------------------------------------
//   refs: four 3000 bp unitigs at depth 40 (theta 40, repeat threshold 64)
//   chain A - U - B at depth `d`: A and B have a free end, so they cannot be locally unique;
//   U (1000 bp) is above the threshold and has one neighbour of depth `dn` on each side.
struct UniqueFixture {
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;
    UniqueFixture(double depthU, double depthNeighbour, bool sideBranch = false) {
        graph.setK(31);
        const size_t ov = 30;
        for (unsigned i = 0; i < 4; ++i) {
            ts::Unitig n;
            n.seq = dna(3000, 600 + i);
            n.coverage = 40.0;
            graph.nodes.push_back(n);
            wpr::within(pairs, graph.nodes.back().seq, 3);
        }
        const std::string a = dna(1500, 610), u = dna(1000, 611), b = dna(1500, 612), x = dna(800, 613);
        ts::Unitig A, U, B;
        A.seq = a + u.substr(0, ov);
        U.seq = u;
        B.seq = u.substr(u.size() - ov) + b;
        A.coverage = depthNeighbour;
        U.coverage = depthU;
        B.coverage = depthNeighbour;
        graph.nodes.push_back(A);   // 4
        graph.nodes.push_back(U);   // 5
        graph.nodes.push_back(B);   // 6
        wpr::edge(graph, 4, 5);
        wpr::edge(graph, 5, 6);
        if (sideBranch) {   // a second strong exit off U's end
            ts::Unitig X;
            X.seq = u.substr(u.size() - ov) + x;
            X.coverage = depthNeighbour;
            graph.nodes.push_back(X);
            wpr::edge(graph, 5, 7);
        }
    }
};

long long unique(const wpr::Run& r, const char* key) {
    const auto l = lines(r.log, "[local-unique]");
    return l.size() == 1 ? field(l[0], key) : -1;
}

void localUniqueChecks() {
    {
        UniqueFixture fx(100.0, 100.0);
        expect(fx.graph.validate().empty(), "R4 fixture: valid graph");
        const auto reads = store(fx.pairs, "lu");
        const wpr::Run off = wpr::resolve(fx.graph, reads);
        setFlag("TESSERACT_LOCAL_UNIQUE", "0");
        const wpr::Run zero = wpr::resolve(fx.graph, reads);
        expect(lines(off.log, "[local-unique]").empty() && off.contigs == zero.contigs && off.log == zero.log, "R4: unset and =0 are the release, no counter line");
        setFlag("TESSERACT_LOCAL_UNIQUE", "1");
        const wpr::Run on = wpr::resolve(fx.graph, reads);
        std::printf("%s\n", lines(on.log, "[local-unique]").empty() ? "(none)" : lines(on.log, "[local-unique]")[0].c_str());
        expect(unique(on, "anchorable") == 1, "R4: U (above 1.6 theta, one neighbour of its own depth each side) is anchorable");
        expect(unique(on, "neighbours") >= 2, "R4: A and B (a free end) stay repeats");

        // the ledger carries the verdict
        const auto rows = wpr::withLedger("lu", [&] { wpr::resolve(fx.graph, reads); });
        size_t keeps = 0;
        for (const auto& r : rows)
            if (r.type() == "graph" && r.at(4) == "local_unique" && r.decision() == "keep") ++keeps;
        expect(keeps == 1, "R4 ledger: one graph row (rule local_unique, keep) for U");
    }
    {   // flanks at half the depth: the signature of two collapsed copies
        UniqueFixture fx(100.0, 50.0);
        const auto reads = store(fx.pairs, "lu-half");
        setFlag("TESSERACT_LOCAL_UNIQUE", "1");
        const wpr::Run on = wpr::resolve(fx.graph, reads);
        expect(unique(on, "anchorable") == 0 && unique(on, "depth") >= 1, "R4: neighbours at half the depth -> not unique (a collapsed two-copy repeat)");
    }
    {   // a strong second branch
        UniqueFixture fx(100.0, 100.0, true);
        const auto reads = store(fx.pairs, "lu-fork");
        setFlag("TESSERACT_LOCAL_UNIQUE", "1");
        const wpr::Run on = wpr::resolve(fx.graph, reads);
        expect(unique(on, "anchorable") == 0, "R4: a strong branch touching U refuses");
    }
    setFlag("TESSERACT_LOCAL_UNIQUE", nullptr);
}

// ---- R5 ---------------------------------------------------------------------------------
void dropoutChecks() {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / ("tesseract-wpr-dropout-" + std::to_string(getpid()));
    fs::create_directories(dir);
    const std::string G = dna(1200, 701);
    const std::string U = G.substr(0, 500), V = G.substr(525, 500);
    auto build = [&](double flankDepth, double bigDepth, size_t bigLen) {
        ts::UnitigGraph g;
        g.setK(61);
        for (const std::string* s : {&U, &V}) {
            ts::Unitig n;
            n.seq = *s;
            n.coverage = flankDepth;
            g.nodes.push_back(n);
        }
        if (bigLen) {   // a long unrelated unitig that sets the genome-wide median
            ts::Unitig n;
            n.seq = dna(bigLen, 702);
            n.coverage = bigDepth;
            g.nodes.push_back(n);
        }
        return g;
    };
    auto load = [&](const std::string& tag) {
        const std::string base = (dir / tag).string();
        {
            std::ofstream a(base + "_1.fa"), b(base + "_2.fa");
            size_t i = 0;
            for (int s : {380, 390, 400}) {
                a << ">p" << i << "/1\n" << G.substr(static_cast<size_t>(s), 200) << '\n';
                b << ">p" << i << "/2\n" << dna(200, 800 + static_cast<unsigned>(i)) << '\n';
                ++i;
            }
        }
        ts::Library lib;
        lib.r1 = base + "_1.fa";
        lib.r2 = base + "_2.fa";
        ts::SequenceStore reads;
        std::string error;
        expect(reads.load({lib}, 2, error), "R5 fixture: reads load " + error);
        return reads;
    };
    auto bridge = [&](ts::UnitigGraph& g, const ts::SequenceStore& reads) {
        StderrCapture cap;
        cap.start();
        const auto st = ts::bridgeDropouts(g, reads, 2, 2, false);
        const std::string log = cap.stop();
        return std::make_pair(st, log);
    };
    const ts::SequenceStore reads = load("r5");
    {   // no GC model: the local expectation is theta, the same band as the genome-wide median here
        ts::UnitigGraph a = build(30.0, 0, 0), b = build(30.0, 0, 0);
        const auto off = bridge(a, reads);
        setFlag("TESSERACT_DROPOUT_LOCAL", "1");
        const auto on = bridge(b, reads);
        setFlag("TESSERACT_DROPOUT_LOCAL", nullptr);
        expect(off.first.bridged == 1 && on.first.bridged == 1 && a.nodes.size() == b.nodes.size(), "R5: without a GC model the local band is the global band; bridged either way");
        expect(off.second.find("[dropout-local]") == std::string::npos, "R5: release prints no [dropout-local] line");
        expect(on.second.find("[dropout-local] enabled=1") != std::string::npos, "R5: the rule prints its counters");
        std::printf("%s", on.second.substr(on.second.find("[dropout-local]")).substr(0, 120).c_str());
    }
    {   // the two estimators differ: the bridge's global median is per unitig, the resolver's theta is
        // length-weighted. Many short unitigs at depth 100 and one long unitig at 30: median 100,
        // theta 30. The flanks sit at 30 -- below 0.4 x 100 globally, at 1.0 x theta locally.
        auto crowded = [&] {
            ts::UnitigGraph g = build(30.0, 30.0, 20000);
            for (unsigned i = 0; i < 6; ++i) {
                ts::Unitig n;
                n.seq = dna(200, 900 + i);
                n.coverage = 100.0;
                g.nodes.push_back(n);
            }
            return g;
        };
        ts::UnitigGraph a = crowded(), b = crowded();
        const auto off = bridge(a, reads);
        setFlag("TESSERACT_DROPOUT_LOCAL", "1");
        const auto on = bridge(b, reads);
        setFlag("TESSERACT_DROPOUT_LOCAL", nullptr);
        std::printf("R5 crowded: release eligible=%zu bridged=%zu; local eligible=%zu bridged=%zu\n", off.first.eligible, off.first.bridged,
                    on.first.eligible, on.first.bridged);
        expect(off.first.bridged == 0, "R5: the global median 100 leaves the flanks (depth 30) ineligible: no bridge");
        expect(on.first.bridged == 1 && b.validate().empty(), "R5: the local expectation (theta 30) makes them eligible and the dropout is bridged");
        expect(on.second.find("local_only=6 global_only=12") != std::string::npos, "R5: the counter line: 6 ends only the local band admits (4 flanks, 2 of the long unitig), 12 only the global band (the short unitigs at depth 100)");
    }
    {   // expectedSingleCopyDepths of a plain graph is theta for every unitig
        const ts::UnitigGraph g = build(30.0, 0, 0);
        bool gc = true;
        const std::vector<double> single = ts::expectedSingleCopyDepths(g, reads, &gc);
        expect(!gc && single.size() == g.nodes.size() && std::fabs(single[0] - 30.0) < 1e-6 && std::fabs(single[1] - 30.0) < 1e-6,
               "R5: expectedSingleCopyDepths = theta without a GC model");
    }
    fs::remove_all(dir);
}

// ---- R6 ---------------------------------------------------------------------------------
void pairBarChecks() {
    const wpr::CoreFixture fx;
    const auto reads = store(fx.pairs, "r6");
    const wpr::Run off = wpr::resolve(fx.graph, reads);
    setFlag("TESSERACT_PAIR_BAR_LOCAL", "0");
    const wpr::Run zero = wpr::resolve(fx.graph, reads);
    expect(off.contigs == zero.contigs && off.log == zero.log && lines(off.log, "[pair-bar-local]").empty(), "R6: unset and =0 are the release");
    setFlag("TESSERACT_PAIR_BAR_LOCAL", "1");
    const wpr::Run on = wpr::resolve(fx.graph, reads);
    const auto l = lines(on.log, "[pair-bar-local]");
    expect(l.size() == 1 && field(l[0], "evals") > 0, "R6: the rule prints counters and evaluated chain ends");
    if (!l.empty()) std::printf("%s\n", l[0].c_str());
    expect(!on.contigs.empty() && lines(on.log, "[pair-model]").size() == 1, "R6: contigs are produced, the pair model is reported");
    setFlag("TESSERACT_PAIR_BAR_LOCAL", nullptr);
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();
    predicateChecks();
    localUniqueChecks();
    dropoutChecks();
    pairBarChecks();
    return finish("test_v18_local_rules (R4, R5, R6)");
}
