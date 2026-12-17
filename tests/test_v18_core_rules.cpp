// WP-R part C, graph and join rules (default off), each on a hand-built graph with real k-1 overlaps:
//   R1  TESSERACT_ARM_CORE           a collapsed core defined by its own arms
//   F5  TESSERACT_CORE_LOOKTHROUGH   a short / relatively deep / looping core is looked through
//   F2  TESSERACT_ANCHOR_NONCORE     a read hitting a core and a flank is anchored on the flank
//   F1  TESSERACT_WEAK_CORE_GUARD    no weak (near-tied) join at a core port
//   R8  TESSERACT_DIRECT_REPEAT_GUARD  a direct join may not skip a segment looping on the repeat
//   F4  TESSERACT_LOOP_DOMINANCE     thread routes by dominance; a pruned loop-back is a rival
//   R5  TESSERACT_THREAD_REACH       a lone thread route needs equally reachable rival exits
//   R9  TESSERACT_REPEAT_END_MARK    ends.tsv columns (the flag itself is read in p2_ends.cpp)
#include "resolve_core.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;

namespace {

constexpr int K = 31;

// ---- the core fixture with chosen pair counts ---------------------------------------------
std::vector<Pair> corePairs(const wpr::CoreFixture& fx, int nA1, int nA2, int nB1, int nB2, int straddle = 0) {
    std::vector<Pair> pairs;
    for (const std::string* s : {&fx.a1, &fx.a2, &fx.b1, &fx.b2}) wpr::within(pairs, *s);
    const std::string h1 = fx.a1 + fx.c + fx.b1, h2 = fx.a2 + fx.c + fx.b2;
    const size_t cs = fx.a1.size();
    auto left = [&](const std::string& h, int n) {
        for (int i = 0; i < n; ++i) {
            const size_t end = cs + 100 + (static_cast<size_t>(i) * 50) / static_cast<size_t>(n);
            const size_t len = 260 + (static_cast<size_t>(i) * 7) % 40;
            wpr::fragment(pairs, h, end - len, len);
        }
    };
    auto right = [&](const std::string& h, int n) {
        for (int i = 0; i < n; ++i)
            wpr::fragment(pairs, h, cs + (static_cast<size_t>(i) * 50) / static_cast<size_t>(n), 280 + (static_cast<size_t>(i) * 7) % 40);
    };
    left(h1, nA1); left(h2, nA2); right(h1, nB1); right(h2, nB2);
    // read 1 straddles the flank / core boundary (30 bases flank, 70 core), read 2 lies in the exit flank
    for (const std::string* h : {&h1, &h2})
        for (int i = 0; i < straddle; ++i)
            pairs.push_back({h->substr(cs - 30, 100), rc(h->substr(cs + fx.c.size() + 120 + static_cast<size_t>(i) % 30, 100))});
    return pairs;
}

wpr::Run runWith(const ts::UnitigGraph& g, const ts::SequenceStore& reads, std::initializer_list<std::pair<const char*, const char*>> flags) {
    for (const auto& f : flags) setFlag(f.first, f.second);
    wpr::Run r = wpr::resolve(g, reads);
    for (const auto& f : flags) setFlag(f.first, nullptr);
    return r;
}
long long guard(const wpr::Run& r, const char* key) {
    const auto l = lines(r.log, "[join-guards]");
    return l.size() == 1 ? field(l[0], key) : -1;
}

// ---- predicates on hand graphs ------------------------------------------------------------
void predicates() {
    // U -> {X, Y} -> C -> {P, Q} -> V : bubbles on both sides of a core
    ts::UnitigGraph g;
    g.setK(K);
    g.nodes.resize(8);
    enum { U, X, Y, C, P, Q, V, T };
    for (auto& n : g.nodes) { n.seq = std::string(500, 'A'); n.coverage = 40; }
    g.nodes[C].seq = std::string(150, 'A');
    g.nodes[C].coverage = 60;
    for (auto e : {std::pair<int, int>{U, X}, {U, Y}, {X, C}, {Y, C}, {C, P}, {C, Q}, {P, V}, {Q, V}})
        wpr::edge(g, e.first, e.second);
    expect(ts::detail::isTopoCore(g, C, 1000) && !ts::detail::isTopoCore(g, X, 1000), "topology: the unitig branching at both ends is a core, a bubble arm is not");
    expect(!ts::detail::isTopoCore(g, C, 100), "topology: longer than the reach is not");
    expect(!ts::detail::isArmCore(g, C, 1000), "R1: arms that rejoin on both sides are bubbles, not a collapsed core");
    // the exit side now comes from different places (P and Q no longer meet)
    g.nodes[V].ends[0].clear();
    g.nodes[P].ends[1].clear();
    g.nodes[Q].ends[1].clear();
    expect(ts::detail::isArmCore(g, C, 1000), "R1: arms 40 + 40 against 60 from different places are a collapsed core");
    g.nodes[Q].coverage = 5;   // a weak second arm
    g.nodes[Y].coverage = 5;
    expect(!ts::detail::isArmCore(g, C, 1000), "R1: one strong arm and a weak one is a fork");

    // F5 reasons
    ts::UnitigGraph h;
    h.setK(K);
    h.nodes.resize(5);
    for (auto& n : h.nodes) { n.seq = std::string(500, 'A'); n.coverage = 40; }
    h.nodes[2].seq = std::string(150, 'A');
    h.nodes[2].coverage = 44;
    for (auto e : {std::pair<int, int>{0, 2}, {1, 2}, {2, 3}, {2, 4}}) wpr::edge(h, e.first, e.second);
    expect(std::string(ts::detail::lookthroughReason(h, 2, K, 1000)).empty(), "F5: 150 bp at 1.1 x its neighbours, no loop: anchorable");
    h.nodes[2].coverage = 60;
    expect(std::string(ts::detail::lookthroughReason(h, 2, K, 1000)) == "deep", "F5: 1.5 x its strongest neighbour is looked through");
    h.nodes[2].coverage = 44;
    h.nodes[2].seq = std::string(80, 'A');
    expect(std::string(ts::detail::lookthroughReason(h, 2, K, 1000)) == "short", "F5: 80 - 2 x 30 = 20 own bases < 31 is looked through");
    h.nodes[2].seq = std::string(150, 'A');
    h.nodes[2].ends[1].push_back({2, 0});
    h.nodes[2].ends[0].push_back({2, 1});
    expect(std::string(ts::detail::lookthroughReason(h, 2, K, 1000)) == "loop", "F5: a self-link is a loop-back");
    expect(std::string(ts::detail::lookthroughReason(h, 0, K, 1000)).empty(), "F5: a unitig that is no core is never touched");

    // R8
    ts::UnitigGraph r8;
    r8.setK(K);
    r8.nodes.resize(4);
    enum { E, R, W, XL };
    for (auto& n : r8.nodes) { n.seq = std::string(2000, 'A'); n.coverage = 40; }
    r8.nodes[R].coverage = 80;
    wpr::edge(r8, E, R); wpr::edge(r8, R, W); wpr::edge(r8, R, XL); wpr::edge(r8, XL, R);
    expect(ts::detail::skippedLoopSegment(r8, R, 28.0, {E, R, W}) == static_cast<uint32_t>(XL), "R8: the segment attached to R at both ends is found");
    expect(ts::detail::skippedLoopSegment(r8, R, 28.0, {E, R, XL, W}) == UINT32_MAX, "R8: a route that visits it skips nothing");
    expect(ts::detail::skippedLoopSegment(r8, R, 41.0, {E, R, W}) == UINT32_MAX, "R8: a segment under 0.7 x the entry depth does not count");
}

// ---- E - R - W with a loop segment X on R (SPAdes NODE_12 in miniature) -----------------------
struct LoopSegment {
    std::string e = dna(2000, 301), r = dna(150, 302), x = dna(2000, 303), w = dna(2000, 304);
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;
    enum : unsigned { E, R, W, X };
    LoopSegment() {
        const size_t ov = K - 1;
        graph.setK(K);
        graph.nodes.resize(4);
        graph.nodes[E].seq = e + r.substr(0, ov);
        graph.nodes[R].seq = r;
        graph.nodes[W].seq = r.substr(r.size() - ov) + w;
        graph.nodes[X].seq = r.substr(r.size() - ov) + x + r.substr(0, ov);
        for (auto& n : graph.nodes) n.coverage = 40;
        graph.nodes[R].coverage = 80;
        wpr::edge(graph, E, R); wpr::edge(graph, R, W); wpr::edge(graph, R, X); wpr::edge(graph, X, R);
        for (const std::string* s : {&e, &w, &x}) wpr::within(pairs, *s);
        const std::string hw = e + r + w, hx = e + r + x;   // E.R.W and E.R.X haplotypes
        for (int i = 0; i < 8; ++i) wpr::fragment(pairs, hw, e.size() - 150 + static_cast<size_t>(i) * 4, 380);
        for (int i = 0; i < 2; ++i) wpr::fragment(pairs, hx, e.size() - 150 + static_cast<size_t>(i) * 4, 380);
    }
    std::string joinEW() const { return e.substr(e.size() - 50) + r + w.substr(0, 50); }
};

// ---- thread fixtures ----------------------------------------------------------------------
// E - R - {W, W2}: R is a short repeat (80x against 40x), so E and W only join through reads that
// thread E-R-W exactly. `viaQ` puts a second repeat Q (245 bp) between R and the rival exit.
struct ThreadFixture {
    std::string e = dna(2000, 401), r = dna(50, 402), q = dna(185, 403), w = dna(2000, 404), w2 = dna(2000, 405);
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;
    enum : unsigned { E, R, W, W2, Q };
    ThreadFixture(int toW, int toW2, bool viaQ) {
        const size_t ov = K - 1;
        graph.setK(K);
        graph.nodes.resize(viaQ ? 5 : 4);
        graph.nodes[E].seq = e + r.substr(0, ov);
        graph.nodes[R].seq = r;
        graph.nodes[W].seq = r.substr(r.size() - ov) + w;
        if (viaQ) {
            graph.nodes[W2].seq = w2;
            graph.nodes[Q].seq = r.substr(r.size() - ov) + q + w2.substr(0, ov);
        } else {
            graph.nodes[W2].seq = r.substr(r.size() - ov) + w2;
        }
        for (auto& n : graph.nodes) n.coverage = 40;
        graph.nodes[R].coverage = 80;
        wpr::edge(graph, E, R);
        wpr::edge(graph, R, W);
        if (viaQ) { graph.nodes[Q].coverage = 80; wpr::edge(graph, R, Q); wpr::edge(graph, Q, W2); }
        else wpr::edge(graph, R, W2);
        for (const std::string* s : {&e, &w, &w2}) wpr::within(pairs, *s);
        const std::string hw = e + r + w, hw2 = viaQ ? e + r + q + w2 : e + r + w2;
        const size_t cut = e.size() - 50;   // 50 flank + 50 R + 50 flank = a 150-base read
        for (int i = 0; i < toW; ++i) pairs.push_back({hw.substr(cut, 150), dna(100, 900 + static_cast<unsigned>(i))});
        for (int i = 0; i < toW2; ++i) pairs.push_back({hw2.substr(cut, 150), dna(100, 950 + static_cast<unsigned>(i))});
    }
    std::string joinEW() const { return e.substr(e.size() - 50) + r + w.substr(0, 50); }
};

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();
    predicates();

    // ---- R1 ARM_CORE and F5 CORE_LOOKTHROUGH on the NODE_140 miniature ----------------------
    {
        const wpr::CoreFixture fx;
        const auto reads = store(fx.pairs, "rules-core");
        const std::string wrong = fx.through(fx.a1, fx.b2), right1 = fx.through(fx.a1, fx.b1), right2 = fx.through(fx.a2, fx.b2);
        const wpr::Run off = wpr::resolve(fx.graph, reads);
        const wpr::Run arm = runWith(fx.graph, reads, {{"TESSERACT_ARM_CORE", "1"}});
        const wpr::Run arm0 = runWith(fx.graph, reads, {{"TESSERACT_ARM_CORE", "0"}, {"TESSERACT_CORE_LOOKTHROUGH", "0"}});
        const wpr::Run look = runWith(fx.graph, reads, {{"TESSERACT_CORE_LOOKTHROUGH", "1"}});
        expect(off.has(wrong), "release: the core carries A1 into B2 (the defect)");
        expect(off.contigs == arm0.contigs && off.log == arm0.log, "R1/F5 =0 is the unset path, contigs and log");
        expect(lines(off.log, "[arm-core]").empty() && lines(off.log, "[core-lookthrough]").empty(), "release: no [arm-core] or [core-lookthrough] line");
        expect(!lines(arm.log, "[arm-core]").empty() && field(lines(arm.log, "[arm-core]")[0], "cores") == 1, "R1: exactly the core is found by its arms (40 + 40 against 60)");
        expect(!arm.has(wrong) && arm.has(right1) && arm.has(right2) && arm.contigs.size() == 2, "R1: both copies joined through the core, no chimera");
        expect(!lines(look.log, "[core-lookthrough]").empty() && field(lines(look.log, "[core-lookthrough]")[0], "deep") == 1, "F5: the core is looked through for its depth (1.5 x its neighbours)");
        expect(!look.has(wrong) && look.has(right1) && look.has(right2), "F5: looking through the core joins the true pairs on their spanning reads");
        // a core at 1.1 x is no arm core (arms sum to 1.8 x) and not deep
        wpr::CoreFixture flat(44.0);
        const auto flatReads = store(flat.pairs, "rules-flat");
        const wpr::Run flatOff = wpr::resolve(flat.graph, flatReads);
        const wpr::Run flatOn = runWith(flat.graph, flatReads, {{"TESSERACT_ARM_CORE", "1"}, {"TESSERACT_CORE_LOOKTHROUGH", "1"}});
        expect(field(lines(flatOn.log, "[arm-core]")[0], "cores") == 0 && field(lines(flatOn.log, "[core-lookthrough]")[0], "deep") == 0 &&
               flatOn.contigs == flatOff.contigs, "R1/F5: a single-copy-depth core is left alone");
    }

    // ---- F2 ANCHOR_NONCORE -----------------------------------------------------------------
    {
        const wpr::CoreFixture fx;
        const auto reads = store(corePairs(fx, 0, 0, 0, 0, 24), "rules-anchor");
        const std::string right1 = fx.through(fx.a1, fx.b1), right2 = fx.through(fx.a2, fx.b2);
        const wpr::Run arm = runWith(fx.graph, reads, {{"TESSERACT_ARM_CORE", "1"}});
        const wpr::Run both = runWith(fx.graph, reads, {{"TESSERACT_ARM_CORE", "1"}, {"TESSERACT_ANCHOR_NONCORE", "1"}});
        std::printf("F2: ARM_CORE only %zu contigs (A1.C.B1=%d A2.C.B2=%d) | + ANCHOR_NONCORE %zu contigs (%d %d)\n", arm.contigs.size(),
                    arm.has(right1), arm.has(right2), both.contigs.size(), both.has(right1), both.has(right2));
        expect(lines(arm.log, "[anchor-noncore]").empty() && !lines(both.log, "[anchor-noncore]").empty(), "F2: [anchor-noncore] only with the flag");
        expect(field(lines(both.log, "[anchor-noncore]")[0], "cores") == 1, "F2: the one topological core is the hint");
        expect(!arm.has(right1) && !arm.has(right2), "F2 control: reads straddling the core boundary are anchored on the core, which casts no vote: nothing joins");
        expect(both.has(right1) && both.has(right2), "F2: anchored on the flank, the same reads join A1-B1 and A2-B2");
    }

    // ---- F1 WEAK_CORE_GUARD ----------------------------------------------------------------
    {
        wpr::CoreFixture fx(40.0, 0);
        const auto reads = store(corePairs(fx, 20, 4, 5, 4), "rules-weak");
        setenv("TESSERACT_ONE_SIDED_TIE", "1", 1);
        setenv("TESSERACT_ONE_SIDED_TIE_LONG", "100000000", 1);
        const wpr::Run off = wpr::resolve(fx.graph, reads);
        const wpr::Run zero = runWith(fx.graph, reads, {{"TESSERACT_WEAK_CORE_GUARD", "0"}});
        const wpr::Run on = runWith(fx.graph, reads, {{"TESSERACT_WEAK_CORE_GUARD", "1"}});
        const auto wj = [](const wpr::Run& r) { return field(lines(r.log, "[onesidedtie]")[0], "weakJoins"); };
        std::printf("F1: weakJoins off=%lld on=%lld refused=%lld\n", wj(off), wj(on), guard(on, "weakCoreRefused"));
        expect(off.contigs == zero.contigs && off.log == zero.log, "F1 =0 is the unset path");
        expect(wj(off) >= 1, "F1 control: a near-tied (5 against 4) pick at the core port is joined weakly");
        expect(wj(on) == 0 && guard(on, "weakCoreRefused") >= 1, "F1: the weak join at a core port is refused");
        expect(on.contigs.size() > off.contigs.size(), "F1: the refused join leaves the contig ends open");
        unsetenv("TESSERACT_ONE_SIDED_TIE");
        unsetenv("TESSERACT_ONE_SIDED_TIE_LONG");
    }

    // ---- R8 DIRECT_REPEAT_GUARD ------------------------------------------------------------
    {
        const LoopSegment fx;
        expect(fx.graph.validate().empty(), "R8 fixture: valid graph");
        const auto reads = store(fx.pairs, "rules-r8");
        const wpr::Run off = wpr::resolve(fx.graph, reads);
        const wpr::Run on = runWith(fx.graph, reads, {{"TESSERACT_DIRECT_REPEAT_GUARD", "1"}});
        expect(off.has(fx.joinEW()), "R8 control: the direct join E.R.W skips the 2 kb segment on R");
        expect(!on.has(fx.joinEW()) && guard(on, "directRepeatRefused") >= 1, "R8: the guard refuses it");
    }

    // ---- R5 THREAD_REACH and F4a ----------------------------------------------------------
    {
        setenv("TESSERACT_EXACT_READ_THREADS", "1", 1);
        const ThreadFixture a(9, 0, true);
        expect(a.graph.validate().empty(), "R5 fixture: valid graph");
        const auto readsA = store(a.pairs, "rules-reach");
        const wpr::Run off = wpr::resolve(a.graph, readsA);
        const wpr::Run on = runWith(a.graph, readsA, {{"TESSERACT_THREAD_REACH", "1"}});
        expect(off.has(a.joinEW()), "R5 control: nine molecules thread E.R.W and nothing contradicts them: joined");
        expect(!on.has(a.joinEW()) && guard(on, "threadReachRefused") >= 1,
               "R5: the rival exit is 235 bp out, beyond 150-bp reads: the single observed route says nothing, no join");
        // the rival close enough for a read to reach: the rule does not interfere
        const ThreadFixture near(9, 0, false);
        const auto readsN = store(near.pairs, "rules-reach-near");
        const wpr::Run nearOff = wpr::resolve(near.graph, readsN);
        const wpr::Run nearOn = runWith(near.graph, readsN, {{"TESSERACT_THREAD_REACH", "1"}});
        expect(nearOn.contigs == nearOff.contigs && guard(nearOn, "threadReachRefused") == 0, "R5: a rival exit within the reads' reach is no reason to refuse");

        // F4a: nine against one, same fixture with the rival also threaded once
        const ThreadFixture b(9, 1, false);
        const auto readsB = store(b.pairs, "rules-dom");
        const wpr::Run domOff = wpr::resolve(b.graph, readsB);
        const wpr::Run domOn = runWith(b.graph, readsB, {{"TESSERACT_LOOP_DOMINANCE", "1"}});
        std::printf("F4a: off joined=%d on joined=%d accepted=%lld refused=%lld\n", domOff.has(b.joinEW()), domOn.has(b.joinEW()),
                    guard(domOn, "dominanceAccepted"), guard(domOn, "dominanceRefused"));
        expect(!domOff.has(b.joinEW()), "F4a control: one contrary molecule vetoes the nine (the absolute rule)");
        expect(domOn.has(b.joinEW()) && guard(domOn, "dominanceAccepted") >= 1, "F4a: 9 against 1 dominates, with a dominant diagonal: joined");
        const ThreadFixture c(9, 7, false);
        const auto readsC = store(c.pairs, "rules-dom-tie");
        const wpr::Run tieOn = runWith(c.graph, readsC, {{"TESSERACT_LOOP_DOMINANCE", "1"}});
        expect(!tieOn.has(c.joinEW()) && guard(tieOn, "dominanceRefused") >= 1, "F4a: 9 against 7 does not dominate: refused");
        unsetenv("TESSERACT_EXACT_READ_THREADS");
        setenv("TESSERACT_EXACT_READ_THREADS", "0", 1);
    }

    return finish("test_v18_core_rules (R1 R5 R8 F1 F2 F4a F5)");
}
