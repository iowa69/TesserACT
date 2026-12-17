// M3 (v1.8, TESSERACT_LONE_EVIDENCE, default off): a lone candidate -- the only route the graph
// offers from a chain end -- needs the paired bar (linkBar) like a contested one.
//
// The release joins a lone candidate on any support, zero pairs included: "the only way through"
// is a statement about the graph after tips and bubbles were removed, not about the reads.
//
// Fixture (k = 31, theta = 40, linkBar = max(2, min(6, 0.10 x 40)) = 4):
//
//   U (3 kb) --+-- A (3 kb)        U's end has two exits: A, and a 45-base dead-end tip T
//              +-- T (45 bp)       (not anchorable, so it is no candidate): A is U's lone
//                                  candidate, U is A's.
//   n = 0   no pair crosses U|A    release joins, M3 refuses on both sides
//   n = 2   two pairs cross        release joins, M3 refuses (2 < 4)
//   n = 6   six pairs cross        joined either way (6 >= 4)
// Also the predicate, and that a contested end is not the rule's business.
#include "resolve_evidence.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;

namespace {

struct LoneFixture {
    static constexpr int k = 31;
    std::string u = dna(3000, 201), a = dna(3000, 202), t = dna(15, 203);
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;

    explicit LoneFixture(size_t crossing) {
        const size_t ov = k - 1;
        if (t[0] == a[0]) t[0] = a[0] == 'A' ? 'C' : 'A';   // the two exits differ at their first base
        graph.setK(k);
        graph.nodes.resize(3);
        graph.nodes[0].seq = u;
        graph.nodes[1].seq = u.substr(u.size() - ov) + a;
        graph.nodes[2].seq = u.substr(u.size() - ov) + t;
        for (auto& n : graph.nodes) n.coverage = 40.0;
        wpr::edge(graph, 0, 1);
        wpr::edge(graph, 0, 2);
        wpr::within(pairs, u);
        wpr::within(pairs, a);
        const std::string hap = u + a;
        // read 1 wholly in U (ends >= 40 bases before the junction), read 2 wholly in A
        for (size_t i = 0; i < crossing; ++i) wpr::fragment(pairs, hap, u.size() - 150 - 3 * i, 300 + 5 * i);
    }
    std::string junction() const { return u.substr(u.size() - 60) + a.substr(0, 60); }
};

template <typename Fx>
wpr::Run run(const Fx& fx, const ts::SequenceStore& reads, const char* flag) {
    setFlag("TESSERACT_LONE_EVIDENCE", flag);
    return wpr::resolve(fx.graph, reads);
}
long long refused(const wpr::Run& r) {
    const auto l = lines(r.log, "[lone-evidence]");
    return l.size() == 1 ? field(l[0], "refused") : -1;
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();

    using ts::detail::loneCandidateSupported;
    expect(!loneCandidateSupported(0.0, 4.0) && !loneCandidateSupported(3.0, 4.0) && loneCandidateSupported(4.0, 4.0) &&
           loneCandidateSupported(40.0, 4.0), "predicate: a lone candidate needs linkBar pairs, the bar included");
    expect(!loneCandidateSupported(-1.0, 2.0), "predicate: an unscored candidate (-1) is unsupported");

    for (size_t n : {size_t(0), size_t(2), size_t(6)}) {
        const LoneFixture fx(n);
        expect(fx.graph.validate().empty(), "fixture: valid graph, " + std::to_string(n) + " crossing pairs");
        const auto reads = store(fx.pairs, "lone" + std::to_string(n));
        const wpr::Run off = run(fx, reads, nullptr), zero = run(fx, reads, "0"), on = run(fx, reads, "1");
        const std::string tag = std::to_string(n) + " crossing pairs: ";
        std::printf("%srelease joined=%d (linking pairs %zu), M3 joined=%d refused=%lld\n", tag.c_str(),
                    off.has(fx.junction()), off.stats.pairsLinking, on.has(fx.junction()), refused(on));
        expect(off.stats.pairsLinking == n, tag + "the support table holds exactly these pairs");
        expect(off.has(fx.junction()), tag + "release joins the lone candidate");
        expect(lines(off.log, "[lone-evidence]").empty(), tag + "release prints no [lone-evidence] line");
        expect(off.contigs == zero.contigs && off.log == zero.log, tag + "flag =0 is the unset path, contigs and log");
        if (n < 4) {
            expect(!on.has(fx.junction()), tag + "M3 leaves the junction open");
            expect(refused(on) >= 2, tag + "M3 counts the refusal on both sides");
            expect(on.contigs.size() == off.contigs.size() + 1, tag + "M3: one contig more, nothing else changes");
        } else {
            expect(on.has(fx.junction()) && refused(on) == 0, tag + "M3 joins a lone candidate holding linkBar pairs");
            expect(on.contigs == off.contigs, tag + "M3 and release give the same contigs");
        }
    }
    {   // a contested end is not the rule's business: the collapsed-core fixture's contigs do not move
        const wpr::CoreFixture fx;
        const auto reads = store(fx.pairs, "lone-contested");
        const wpr::Run off = run(fx, reads, nullptr), on = run(fx, reads, "1");
        expect(on.contigs == off.contigs && refused(on) == 0, "M3: contested ends (two candidates each) are untouched");
    }
    setFlag("TESSERACT_LONE_EVIDENCE", nullptr);
    return finish("test_v18_lone_evidence (M3)");
}
