// M4 (v1.8, TESSERACT_THREAD_SUPPORT, default off): an exact-read-thread join needs real support.
//
// The release nominates a thread join on linkBar "fresh" molecules whatever the depth, joins it
// when the other side merely agrees, and never asks the chain's own pairs. With the flag:
//   (b) the molecules threading the route must reach max(linkBar, 3, a tenth of the reads
//       expected to thread it at the local depth);
//   (e) the nomination is refused when the chain's unique members put at least two pairs, and
//       more than on the thread's target, on another destination;
//   (c) each side of the join must be thread-nominated, or hold linkBar pairs, or have a thread
//       of its own naming the partner.
//
// Fixture: the read-thread fixture of tests/test_read_thread_evidence.cpp (k = 127; left and
// otherLeft enter a 140-base two-copy repeat, right and otherRight leave it; a "molecule" is a
// pair of 301-base reads that both run left -> repeat -> right).
#define main helper_unit_main_not_called
#include "test_read_thread_evidence.cpp"
#undef main
#include "resolve.h"
#include "resolve_evidence.h"
#include "test_v3_resolve_util.h"

namespace {

using Molecules = std::vector<std::pair<std::string, std::string>>;

struct Out {
    std::vector<ts::ResolvedPath> paths;
    std::string log;
    bool joined(ts::ReadThreadPath path) const {
        for (const auto& p : paths) {
            const auto rev = ts::reverseReadThreadPath(p.oriented);
            if (std::search(p.oriented.begin(), p.oriented.end(), path.begin(), path.end()) != p.oriented.end() ||
                std::search(rev.begin(), rev.end(), path.begin(), path.end()) != rev.end()) return true;
        }
        return false;
    }
    long long counter(const char* key) const {
        const auto l = v3r::lines(log, "[thread-support]");
        return l.size() == 1 ? v3r::field(l[0], key) : -1;
    }
};
Out run(const ts::UnitigGraph& graph, const ts::SequenceStore& input, const char* flag, uint32_t minLink = 2) {
    v3r::setFlag("TESSERACT_THREAD_SUPPORT", flag);
    v3r::StderrCapture cap;
    cap.start();
    Out out;
    {
        ts::PairedResolver resolver(graph, input, 1, minLink, 1.02, 0.0);
        resolver.buildSupport();
        std::vector<std::string> contigs;
        std::vector<double> coverage;
        resolver.resolve(contigs, coverage);
        out.paths = resolver.paths();
    }
    out.log = cap.stop();
    return out;
}
// `n` short pairs from the body of unitig `a` into the body of unitig `b` (ordinary paired support).
void addPairs(Molecules& m, const ts::UnitigGraph& g, uint32_t a, uint32_t b, int n) {
    for (int i = 0; i < n; ++i)
        m.push_back({g.nodes[a].seq.substr(100 + i, 70), ts::reverseComplement(g.nodes[b].seq.substr(200 + i, 70))});
}
const ts::ReadThreadPath kLeftRight{0, 4, 6}, kLeftOtherRight{0, 4, 8};

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_COMMON_PREFIX", "0", 1);

    // ---- the predicates ----
    using namespace ts::detail;
    v3r::expect(std::fabs(expectedThreadingReads(20.0, 301.0, 127, 14.0) - 20.0 * 158.0 / 175.0) < 1e-9,
                "predicate: expected threading reads = depth x (readLen - k - 2 - interior) / (readLen - k + 1)");
    v3r::expect(expectedThreadingReads(20.0, 150.0, 127, 40.0) == 0.0 && expectedThreadingReads(0.0, 301.0, 127, 0.0) == 0.0 &&
                expectedThreadingReads(20.0, 100.0, 127, 0.0) == 0.0,
                "predicate: an interior no read can span, no depth, or reads shorter than k expect nothing");
    v3r::expect(threadSupportBar(2.0, 18.0) == 3.0 && threadSupportBar(4.0, 18.0) == 4.0 &&
                std::fabs(threadSupportBar(2.0, 180.0) - 18.0) < 1e-9 && threadSupportBar(6.0, 0.0) == 6.0,
                "predicate: bar = max(linkBar, 3, 10% of the expectation)");
    v3r::expect(uniquePairsContradictThread(0.0, 2.0) && !uniquePairsContradictThread(0.0, 1.0) &&
                !uniquePairsContradictThread(2.0, 2.0) && uniquePairsContradictThread(2.0, 3.0) &&
                !uniquePairsContradictThread(9.0, 3.0),
                "predicate: contradicted by >= 2 unique-member pairs elsewhere and more than on the thread's target");

    // ---- (b) molecules against the local expectation ----
    {
        Fixture f;
        const auto mol = f.pair(301);
        const auto two = reads(Molecules(2, mol)), three = reads(Molecules(3, mol));
        const Out off2 = run(f.graph, two, nullptr), zero2 = run(f.graph, two, "0"), on2 = run(f.graph, two, "1");
        const Out on3 = run(f.graph, three, "1");
        v3r::expect(off2.joined(kLeftRight), "(b) 20x, 2 molecules: release joins on linkBar = 2 molecules");
        v3r::expect(v3r::lines(off2.log, "[thread-support]").empty() && off2.log == zero2.log && zero2.joined(kLeftRight),
                    "(b) flag =0 is the unset path; no [thread-support] line");
        v3r::expect(!on2.joined(kLeftRight) && on2.counter("belowExpected") >= 1,
                    "(b) 20x, 2 molecules: M4 refuses (floor of 3 molecules)");
        v3r::expect(on3.joined(kLeftRight) && on3.counter("belowExpected") == 0, "(b) 20x, 3 molecules: M4 joins");

        // The same junction at ten times the depth: 181 reads are expected to thread it, so 18.1 are asked.
        Fixture deep;
        for (auto& n : deep.graph.nodes) n.coverage *= 10.0;
        const auto m18 = reads(Molecules(18, mol)), m19 = reads(Molecules(19, mol));
        const Out offDeep = run(deep.graph, m18, nullptr), on18 = run(deep.graph, m18, "1"), on19 = run(deep.graph, m19, "1");
        v3r::expect(offDeep.joined(kLeftRight), "(b) 200x, 18 molecules: release joins");
        v3r::expect(!on18.joined(kLeftRight) && on18.counter("belowExpected") >= 1,
                    "(b) 200x, 18 molecules: M4 refuses -- under a tenth of the 180.6 expected");
        v3r::expect(on19.joined(kLeftRight), "(b) 200x, 19 molecules: M4 joins");
    }

    // ---- (e) the chain's unique members contradict the thread ----
    {
        Fixture f;
        const auto mol = f.pair(301);
        Molecules contrary(4, mol), agreeing(4, mol);
        addPairs(contrary, f.graph, 0, 4, 3);    // left's pairs go to otherRight: 3, under linkBar = 4
        addPairs(agreeing, f.graph, 0, 3, 3);    // left's pairs go to right, the thread's target
        const auto rc = reads(contrary), ra = reads(agreeing);
        const Out off = run(f.graph, rc, nullptr, 4), on = run(f.graph, rc, "1", 4);
        v3r::expect(off.joined(kLeftRight) && !off.joined(kLeftOtherRight),
                    "(e) release: 4 molecules thread left->right while left's 3 pairs say otherRight; joined on the thread");
        v3r::expect(!on.joined(kLeftRight) && !on.joined(kLeftOtherRight) && on.counter("contradicted") >= 1,
                    "(e) M4: the unique member's pairs contradict the thread; no join either way");
        const Out offA = run(f.graph, ra, nullptr, 4), onA = run(f.graph, ra, "1", 4);
        v3r::expect(offA.joined(kLeftRight) && onA.joined(kLeftRight) && onA.counter("contradicted") == 0,
                    "(e) pairs that agree with the thread: joined with and without M4");
    }

    // ---- (c) both sides must stand on their own evidence ----
    {
        // right's only way back is left (otherLeft removed): a lone candidate, nominated by the
        // release on its single pair. left has two ways on and is thread-nominated.
        Fixture f;
        f.graph.nodes[1].deleted = true;
        f.graph.nodes[1].ends[1].clear();
        f.graph.nodes[2].ends[0] = {{0, 1}};
        check(f.graph.validate().empty(), "fork fixture");
        Molecules m(3, f.pair(301));
        addPairs(m, f.graph, 0, 3, 1);
        const auto in = reads(m);
        const Out off = run(f.graph, in, nullptr), on = run(f.graph, in, "1");
        setenv("TESSERACT_LONE_EVIDENCE", "1", 1);
        const Out both = run(f.graph, in, "1");
        unsetenv("TESSERACT_LONE_EVIDENCE");
        v3r::expect(off.joined(kLeftRight), "(c) fork: release joins (thread on one side, a 1-pair lone candidate on the other)");
        v3r::expect(on.joined(kLeftRight) && on.counter("partnerBelowBar") == 0,
                    "(c) fork: M4 keeps it -- the pair-nominated side's own thread names the partner");
        v3r::expect(both.joined(kLeftRight), "(c) fork: the same with M3 on (the side is then thread-nominated outright)");
    }
    {
        // right is reached by threads from BOTH left (3 molecules) and otherLeft (1): its port has
        // two observed routes, so its thread names nobody; with the 1.3.0 fallbacks it is
        // nominated towards left by coverage continuity alone, on zero pairs.
        testenv::pinRelease130Flags();
        if (std::getenv("WPR_DEBUG")) setenv("TESSERACT_JOIN_TRACE", "1", 1);
        setenv("TESSERACT_COMMON_PREFIX", "0", 1);
        Fixture f;
        f.graph.nodes[1].coverage = 6.0;   // well off right's 20x: the coverage fallback then names left
        Molecules m(3, f.pair(301));
        auto other = f.pair(301);
        const std::string frag = f.otherLeft.substr(f.otherLeft.size() - 145) + f.repeat + f.right.substr(0, 36);
        other = {frag.substr(0, 301), ts::reverseComplement(frag.substr(20, 301))};
        m.push_back(other);
        const auto in = reads(m);
        const Out off = run(f.graph, in, nullptr), on = run(f.graph, in, "1");
        if (std::getenv("WPR_DEBUG")) std::fprintf(stderr, "---- off ----\n%s---- on ----\n%s", off.log.c_str(), on.log.c_str());
        v3r::expect(off.joined(kLeftRight), "(c) 1.3.0 fallbacks: release joins a thread on one side to a coverage guess on the other");
        v3r::expect(!on.joined(kLeftRight) && on.counter("partnerBelowBar") == 1,
                    "(c) M4 refuses: that side has no thread of its own and no pairs");
    }
    v3r::setFlag("TESSERACT_THREAD_SUPPORT", nullptr);
    return v3r::finish("test_v18_thread_support (M4)");
}
