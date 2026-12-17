// Resolver review fixes (resolver-1 to resolver-5, resolver-8, resolver-9): each fixture failed
// before the fix with its flag on and passes now; with the flag off the release behaviour is
// asserted unchanged.
//   R2 short rivals     rival entry/exit with no linkage window must not read as PA = AP = 0
//   R4 interior chain   the interior of a two-copy repeat X.U.Y must not become anchorable
//   R3 bubble           a SNP bubble's arms have no window; depth agreement still decides
//   F4a molecules       molecules already paired by their mates remain visible vetoes
//   linkage counter     a label that lost its k-mers is not a usable window
#include "linkage.h"
#include "resolve_core.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;
using wpr::fragment; using wpr::within; using wpr::edge;

namespace {
struct ShortRivalFixture {
    static constexpr int k = 31;
    std::string a1 = dna(3000, 101), a2 = dna(3000, 102), c = dna(150, 103), b1 = dna(3000, 104), b2 = dna(3000, 105);
    std::string m2 = dna(20, 106), m1 = dna(20, 107);   // own bases of the short rival arms
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;
    enum : unsigned { A1 = 0, A2 = 1, C = 2, B1 = 3, B2 = 4, A2S = 5, B1S = 6 };
    ShortRivalFixture(bool shortRivals, size_t chimeric) {
        const size_t ov = k - 1;
        graph.setK(k);
        graph.nodes.resize(shortRivals ? 7 : 5);
        graph.nodes[A1].seq = a1 + c.substr(0, ov);
        graph.nodes[C].seq = c;
        graph.nodes[B2].seq = c.substr(c.size() - ov) + b2;
        std::string h2pre = a2, h1post = b1;
        if (shortRivals) {
            graph.nodes[A2].seq = a2;                                  // a2 ends; A2S carries its last ov
            graph.nodes[A2S].seq = a2.substr(a2.size() - ov) + m2 + c.substr(0, ov);
            graph.nodes[B1S].seq = c.substr(c.size() - ov) + m1 + b1.substr(0, ov);
            graph.nodes[B1].seq = b1;
            h2pre = a2 + m2;
            h1post = m1 + b1;
        } else {
            graph.nodes[A2].seq = a2 + c.substr(0, ov);
            graph.nodes[B1].seq = c.substr(c.size() - ov) + b1;
        }
        for (auto& n : graph.nodes) n.coverage = 40.0;
        graph.nodes[C].coverage = 60.0;
        edge(graph, A1, C);
        edge(graph, C, B2);
        if (shortRivals) {
            edge(graph, A2, A2S); edge(graph, A2S, C);
            edge(graph, C, B1S); edge(graph, B1S, B1);
        } else {
            edge(graph, A2, C); edge(graph, C, B1);
        }
        for (const std::string* s : {&a1, &a2, &b1, &b2}) within(pairs, *s);
        const std::string h1 = a1 + c + h1post, h2 = h2pre + c + b2, hx = a1 + c + b2;
        auto left = [&](const std::string& h, size_t cs, size_t n) {
            for (size_t i = 0; i < n; ++i) {
                const size_t end = cs + 100 + (i * 50) / n;
                const size_t len = 260 + (i * 7) % 40;
                fragment(pairs, h, end - len, len);
            }
        };
        auto right = [&](const std::string& h, size_t cs, size_t n) {
            for (size_t i = 0; i < n; ++i) fragment(pairs, h, cs + (i * 50) / n, 280 + (i * 7) % 40);
        };
        auto span = [&](const std::string& h, size_t cs, size_t n) {
            for (size_t i = 0; i < n; ++i) {
                const size_t x = (i * 5) % 20, y = (i * 3) % 20;
                fragment(pairs, h, cs - 100 - x, 100 + x + c.size() + y + 100);
            }
        };
        const size_t cs1 = a1.size(), cs2 = h2pre.size();
        left(h1, cs1, 20); left(h2, cs2, 4); right(h1, cs1, 4); right(h2, cs2, 20);
        span(h1, cs1, 6); span(h2, cs2, 6);
        span(hx, cs1, chimeric);   // templates that spell the wrong pairing
    }
    std::string through(const std::string& a, const std::string& b) const { return a.substr(a.size() - 60) + c + b.substr(0, 60); }
};
}  // namespace

namespace {

void r2ShortRivals() {
    for (int shortRivals = 0; shortRivals < 2; ++shortRivals) {
        const ShortRivalFixture fx(shortRivals != 0, 4);
        const auto reads = store(fx.pairs, shortRivals ? "rvf-short" : "rvf-long");
        setFlag("TESSERACT_LINKAGE_VETO", "1");
        const wpr::Run on = wpr::resolve(fx.graph, reads);
        const std::string wrong = fx.through(fx.a1, fx.b2);
        expect(!on.has(wrong), shortRivals ? "R2: rivals without a window are looked through; the chimera A1.C.B2 is refused"
                                           : "R2: windowed rivals veto the chimera");
        const auto jg = lines(on.log, "[join-guards]");
        expect(!jg.empty() && field(jg[0], "vetoed") + field(jg[0], "unconfirmed") + field(jg[0], "tooLong") >= 1,
               "R2: the crossing is counted as refused, not linked");
    }
    setFlag("TESSERACT_LINKAGE_VETO", nullptr);
}

void tile(std::vector<Pair>& out, const std::string& hap, size_t mid, size_t stepLeft, size_t stepRight) {
    for (size_t p = 0; p + 350 <= hap.size();) { fragment(out, hap, p, 250 + (p * 37) % 101); p += (p < mid ? stepLeft : stepRight); }
}

void r4Chain() {
    wpr::resolverBaseline();
    const int k = 31; const size_t ov = k - 1;
    const std::string e1 = dna(3000, 301), e2 = dna(3000, 302), x = dna(60, 303), u = dna(400, 304), y = dna(60, 305),
                      f1 = dna(3000, 306), f2 = dna(3000, 307);
    ts::UnitigGraph g; g.setK(k); g.nodes.resize(7);
    enum : unsigned { E1, E2, X, U, Y, F1, F2 };
    g.nodes[E1].seq = e1 + x.substr(0, ov); g.nodes[E2].seq = e2 + x.substr(0, ov);
    g.nodes[X].seq = x; g.nodes[U].seq = x.substr(x.size() - ov) + u; g.nodes[Y].seq = u.substr(u.size() - ov) + y;
    g.nodes[F1].seq = y.substr(y.size() - ov) + f1; g.nodes[F2].seq = y.substr(y.size() - ov) + f2;
    for (unsigned n : {E1, E2, F1, F2}) g.nodes[n].coverage = 40;
    for (unsigned n : {X, U, Y}) g.nodes[n].coverage = 80;
    edge(g, E1, X); edge(g, E2, X); edge(g, X, U); edge(g, U, Y); edge(g, Y, F1); edge(g, Y, F2);
    std::vector<Pair> pairs;
    const std::string h1 = e1 + x + u + y + f1, h2 = e2 + x + u + y + f2;
    const size_t mid = e1.size() + x.size() + u.size() / 2;
    tile(pairs, h1, mid, 3, 12);   // copy 1: dense left, sparse right
    tile(pairs, h2, mid, 12, 3);   // copy 2: sparse left, dense right
    const auto reads = store(pairs, "rv-r4b");
    const std::string chim12 = e1.substr(e1.size() - 40) + x + u + y + f2.substr(0, 40);
    const std::string chim21 = e2.substr(e2.size() - 40) + x + u + y + f1.substr(0, 40);
    const std::string ok1 = e1.substr(e1.size() - 40) + x + u + y + f1.substr(0, 40);
    const std::string ok2 = e2.substr(e2.size() - 40) + x + u + y + f2.substr(0, 40);
    for (const char* v : {static_cast<const char*>(nullptr), "1"}) {
        setFlag("TESSERACT_LOCAL_UNIQUE", v);
        const wpr::Run r = wpr::resolve(g, reads);
        const auto lu = lines(r.log, "[local-unique]");
        expect(!r.has(chim12) && !r.has(chim21), "R4: the interior of a two-copy repeat never joins the crossed copies");
        expect(v == nullptr || (!lu.empty() && field(lu[0], "anchorable") == 0), "R4: X, U and Y are not locally unique (the unary chain ends at collapsed-repeat nodes)");
        (void)ok1; (void)ok2;
    }
    setFlag("TESSERACT_LOCAL_UNIQUE", nullptr);
}

void r3Bubble() {
    wpr::resolverBaseline();
    const int k = 31; const size_t ov = k - 1;
    const std::string a = dna(3000, 201), b = dna(3000, 202);
    const std::string genome = a + "C" + b;
    ts::UnitigGraph g; g.setK(k); g.nodes.resize(4);
    enum : unsigned { A = 0, X = 1, Y = 2, B = 3 };
    g.nodes[A].seq = a; g.nodes[B].seq = b;
    g.nodes[X].seq = a.substr(a.size() - ov) + "C" + b.substr(0, ov);
    g.nodes[Y].seq = a.substr(a.size() - ov) + "G" + b.substr(0, ov);
    g.nodes[A].coverage = 40; g.nodes[B].coverage = 40; g.nodes[X].coverage = 38; g.nodes[Y].coverage = 4;
    edge(g, A, X); edge(g, X, B); edge(g, A, Y); edge(g, Y, B);
    std::vector<Pair> pairs;
    within(pairs, genome, 3);
    const auto reads = store(pairs, "rv-r3");
    for (const char* v : {static_cast<const char*>(nullptr), "1"}) {
        setFlag("TESSERACT_ROUTE_LINKED", v);
        const wpr::Run r = wpr::resolve(g, reads);
        const auto jg = lines(r.log, "[join-guards]");
        const auto lk = lines(r.log, "[linkage]");
        (void)lk; (void)jg;
        expect(r.has(a.substr(a.size() - 60) + "C" + b.substr(0, 60)) && r.contigs.size() == 2,
               "R3: the SNP bubble's arms have no window; depth agreement (38x against 4x) decides, A.X.B is joined");
    }
    setFlag("TESSERACT_ROUTE_LINKED", nullptr);
}

void f4aMolecules() {
    wpr::resolverBaseline();
    const int K = 31; const size_t ov = K - 1;
    const std::string e = dna(2000, 401), r = dna(50, 402), w = dna(2000, 404), w2 = dna(2000, 405);
    ts::UnitigGraph g; g.setK(K); g.nodes.resize(4);
    enum : unsigned { E, R, W, W2 };
    g.nodes[E].seq = e + r.substr(0, ov); g.nodes[R].seq = r;
    g.nodes[W].seq = r.substr(r.size() - ov) + w; g.nodes[W2].seq = r.substr(r.size() - ov) + w2;
    for (auto& n : g.nodes) n.coverage = 40;
    g.nodes[R].coverage = 80;
    wpr::edge(g, E, R); wpr::edge(g, R, W); wpr::edge(g, R, W2);
    std::vector<Pair> pairs;
    for (const std::string* s : {&e, &w, &w2}) wpr::within(pairs, *s);
    const std::string hw = e + r + w, hw2 = e + r + w2;
    const size_t cut = e.size() - 60;   // 60 E + 50 R + 40 exit = a 150-base read
    for (int i = 0; i < 5; ++i) pairs.push_back({hw.substr(cut, 150), dna(100, 900 + static_cast<unsigned>(i))});
    for (int i = 0; i < 16; ++i) pairs.push_back({hw2.substr(cut, 150), rc(hw2.substr(e.size() + 50 + 150 + 5 * i, 100))});
    // pair-level tie at E: 9 non-threading pairs to W as well
    for (int i = 0; i < 16; ++i) pairs.push_back({e.substr(e.size() - 200 + 5 * i, 100), rc(w.substr(150 + 5 * i, 100))});
    const auto reads = store(pairs, "rv-f4a");
    const std::string joinEW = e.substr(e.size() - 50) + r + w.substr(0, 50), joinEW2 = e.substr(e.size() - 50) + r + w2.substr(0, 50);
    setenv("TESSERACT_EXACT_READ_THREADS", "1", 1);
    for (const char* v : {static_cast<const char*>(nullptr), "1"}) {
        setFlag("TESSERACT_LOOP_DOMINANCE", v);
        const wpr::Run run = wpr::resolve(g, reads);
        const auto rt = lines(run.log, "[readthread]");
        const auto res = lines(run.log, "[readthread-result]");
        const auto jg = lines(run.log, "[join-guards]");
        (void)rt; (void)res; (void)jg;
        expect(!run.has(joinEW), "F4a: 16 molecules spell E.R.W2 (their mates already paired it); E.R.W with 5 fresh molecules must not be joined");
    }
    setFlag("TESSERACT_LOOP_DOMINANCE", nullptr);
    unsetenv("TESSERACT_EXACT_READ_THREADS");
}

void r2TandemLoop() {
    // Resolver-3: A -> C -> B with a spacer L that loops from C's exit back to C's entry
    // (Salmonella library 2: 31+, 419-, 274+, 419-, 34+). C is both a predecessor's and a successor's
    // neighbour of L, so the spacer's own templates are not rival linkage and R2 must leave the
    // node to the loop rules: the loop walk A.C.L.C.B is joined with the flag as without it.
    const int k = 31; const size_t ov = k - 1;
    const std::string a = dna(3000, 601), c = dna(150, 602), l = dna(300, 603), b = dna(3000, 604);
    ts::UnitigGraph g; g.setK(k); g.nodes.resize(4);
    enum : unsigned { A, C, L, B };
    g.nodes[A].seq = a + c.substr(0, ov);
    g.nodes[C].seq = c;
    g.nodes[L].seq = c.substr(c.size() - ov) + l + c.substr(0, ov);
    g.nodes[B].seq = c.substr(c.size() - ov) + b;
    g.nodes[A].coverage = 40; g.nodes[B].coverage = 40; g.nodes[L].coverage = 40; g.nodes[C].coverage = 80;
    edge(g, A, C); edge(g, C, L); edge(g, L, C); edge(g, C, B);
    std::vector<Pair> pairs;
    within(pairs, a); within(pairs, b);
    const std::string hap = a + c + l + c + b;
    for (size_t p = 0; p + 320 <= hap.size(); p += 3) fragment(pairs, hap, p, 260 + (p * 37) % 101);
    const auto reads = store(pairs, "rvf-loop");
    const std::string window = a.substr(a.size() - 60) + c + l + c + b.substr(0, 60);
    setFlag("TESSERACT_LINKAGE_VETO", nullptr);
    const wpr::Run off = wpr::resolve(g, reads);
    setFlag("TESSERACT_LINKAGE_VETO", "1");
    const wpr::Run on = wpr::resolve(g, reads);
    const auto jg = lines(on.log, "[join-guards]");
    std::printf("tandem loop: off has loop walk=%d on=%d contigs %zu/%zu %s\n", off.has(window) ? 1 : 0, on.has(window) ? 1 : 0,
                off.contigs.size(), on.contigs.size(), jg.empty() ? "-" : jg[0].c_str());
    expect(off.has(window), "R2 loop: fixture -- the release joins the loop walk A.C.L.C.B");
    expect(on.has(window) && on.contigs == off.contigs, "R2 loop: the linkage rule leaves the tandem-loop node to the loop rules");
    setFlag("TESSERACT_LINKAGE_VETO", nullptr);
}

void linkageLabels() {
    // Resolver-9: with the table full, a label added later holds no k-mers and must not count as a window.
    ts::LinkageCounter c(40);
    const std::string a = dna(80, 11), b = dna(200, 12);
    c.addWindow(a, 0);            // 50 k-mers wanted, bound 40: truncated
    c.addWindow(b, 1);            // nothing fits
    expect(c.truncated(), "linkage: the memory bound was reached");
    expect(c.labelKmers(0) == 40 && c.labelKmers(1) == 0, "linkage: the label added after truncation owns no k-mers");
    expect(c.usable(0) && !c.usable(1), "linkage: it is not a usable window");
    ts::LinkageCounter d;
    const std::string s = dna(60, 13);
    d.addWindow(s, 0);
    d.addWindow(s, 1);            // every k-mer shared: both labels are ambiguous
    expect(!d.usable(0) && !d.usable(1), "linkage: labels whose k-mers are all shared are not usable");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();
    r2ShortRivals();
    r4Chain();
    r3Bubble();
    f4aMolecules();
    r2TandemLoop();
    linkageLabels();
    return finish("test_v18_resolver_fixes");
}
