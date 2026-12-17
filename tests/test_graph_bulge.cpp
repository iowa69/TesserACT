// v1.8 WP-G part B: TESSERACT_PATH_BULGE (G1) and TESSERACT_BUBBLE_GUARDS (F7, R7).
// UnitigGraph::removePathBulges and UnitigGraph::bubbleGuard (src/graph_bulge.cpp), reached
// from simplify() when the flags are on. Hand-built graphs with real (k-1) overlaps, validate()
// and the overlap check of the fixture after every operation.
//
// G1 (review/v18/understand/graph.md 4.3, PLAN.md 1.1):
//   1. The nested example of graph.md 4.3: true path 435 -> 706 (317x) -> 1031 (372x) -> 256,
//      error path 435 -> 1374 (32x) -> {1656 (16x) -> 256 | 2155 (24x) -> 1031}, all routes
//      the same length. The three error unitigs go at ratio 0.2; popBubbles pops none of them;
//      the true path merges into one unitig; no dead end is created.
//   2. Ratio 0.04 keeps all three (the weakest is above 0.04 x 317).
//   3. NO DEAD END: at ratio 0.1 the candidates are 1656 and 2155 but 1374 (32x) would be left
//      with nothing at its exit; nothing is removed.
//   4. A balanced bubble (arms 100x and 100x) is kept, at any ratio up to 1 except 1.
//   5. Over the length tolerance: arms 100 bp and 130 bp, the weak one is kept.
//   6. Identity: an equal-length arm that is 70% identical is kept.
//   7. An exit of a collapsed core is never removed: the sink branches at both ends at 3x the
//      expected depth.
//   8. Region limits: more than 30 unitigs inside, and a tip inside, leave the graph alone.
//   9. Through simplify(): the flag removes the structure, flags off leave it; every unitig
//      that remains is a whole input unitig.
//
// TESSERACT_BUBBLE_GUARDS:
//  10. R7 on popBubbles (TESSERACT_BUBBLE_RELATIVE): arms 100x and 40x between flanks at 40x
//      are a copy difference and stay; with flanks at 100x the same arms are popped.
//  11. R7 on SPADES_BULGE_RATIO and on PATH_BULGE.
//  12. F7(a): the relative branch pops a single-substitution bubble and keeps a two-edit one
//      when the guards are on; without them both go.
//  13. F7(b): two strong entering flanks (20x and 12.77x), arms 14x and 8.7x: 8.7 is 0.68 of
//      the weaker flank, kept; without the guards the pop happens.
//  14. A true error bubble (loser 5x, everything else 100x) is still popped with the guards on.
//  15. Guards off: bubbleGuard is never consulted (popBubbles result equals its release result).
//  16. withinOneEdit.
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "graph.h"
#include "spades_graph_fixture.h"
#include "test_env.h"

using namespace ts;
using sgf::expect;

namespace {

const int kK = 21;

// The nested structure of graph.md 4.3. Junction (k-1)-mers J0..J3 and the cut points
// P2 < P1 < P3 along a base sequence: 706 = J0..J1, 1031 = J1..J3, 1374 = J0..J2,
// 2155 = J2..J1, 1656 = J2..J3. Every route from 435 to 256 spells P3 + (k-1) bases.
struct Nested {
    sgf::Builder b;
    uint32_t n435 = 0, n706 = 0, n1031 = 0, n1374 = 0, n1656 = 0, n2155 = 0, n256 = 0;
    std::string base;
    Nested(unsigned seed, double c706, double c1031, double c1374, double c1656, double c2155,
           double cFlank = 100.0, double cSink = 100.0)
        : b(kK, seed) {
        const size_t K1 = b.K1;
        const size_t P2 = 40, P1 = 90, P3 = 200;
        base = b.rnd(P3 + K1 + 60);
        auto seg = [&](size_t from, size_t to) { return base.substr(from, to - from + K1); };
        std::string e1374 = seg(0, P2);
        e1374[25] = Builder_other(e1374[25]);   // the error of the error path: one substitution
        n435 = b.add(b.rnd(300) + base.substr(0, K1), cFlank);
        n706 = b.add(seg(0, P1), c706);
        n1031 = b.add(seg(P1, P3), c1031);
        n1374 = b.add(e1374, c1374);
        n1656 = b.add(seg(P2, P3), c1656);
        n2155 = b.add(seg(P2, P1), c2155);
        n256 = b.add(base.substr(P3, K1 + 60), cSink);
        b.linkAll();
    }
    static char Builder_other(char c) { return sgf::Builder::other(c); }
    UnitigGraph& g() { return b.g; }
};

void nestedExample() {
    setenv("TESSERACT_PATH_BULGE", "0.2", 1);
    Nested f(11, 317, 372, 32, 16, 24);
    UnitigGraph& g = f.g();
    expect(sgf::broken(g).empty(), "1: fixture valid: " + sgf::broken(g));
    expect(g.nodes[f.n435].ends[1].size() == 2 && g.nodes[f.n256].ends[0].size() == 2,
           "1: source forks into 706 and 1374, sink has 1031 and 1656 entering");
    UnitigGraph plain = g;
    expect(plain.popBubbles(600, 0.95, 1e9) == 0, "1 release: popBubbles pops none of the nested structure");
    const size_t dead = g.totalDeadEnds();
    PathBulgeStats st;
    expect(g.removePathBulges(0.2, 600, 0.95, 100.0, false, &st) == 3, "1: the three error unitigs are removed");
    expect(g.nodes[f.n1374].deleted && g.nodes[f.n1656].deleted && g.nodes[f.n2155].deleted,
           "1: 1374, 1656 and 2155 are the ones removed");
    expect(!g.nodes[f.n706].deleted && !g.nodes[f.n1031].deleted, "1: the true path stays");
    expect(st.bubbles >= 1 && st.removedNodes == 3, "1: stats count the bubble and the nodes");
    g.compact();
    expect(sgf::live(g) == 1 && sgf::mergeablePairs(g) == 0, "1: the true path merges into one unitig");
    expect(g.totalDeadEnds() <= dead, "1: no dead end created");
    expect(sgf::broken(g).empty(), "1: valid after: " + sgf::broken(g));
}

void toleranceOfRatio() {
    Nested f(11, 317, 372, 32, 16, 24);
    UnitigGraph& g = f.g();
    expect(g.removePathBulges(0.04, 600, 0.95, 100.0, false) == 0, "2: ratio 0.04 keeps all three (16 > 0.04 x 317)");
    expect(sgf::live(g) == 7 && sgf::broken(g).empty(), "2: graph untouched");
}

void noDeadEnd() {
    Nested f(11, 317, 372, 32, 16, 24);
    UnitigGraph& g = f.g();
    const size_t dead = g.totalDeadEnds();
    PathBulgeStats st;
    // 0.1 x 317 = 31.7: 1656 (16) and 2155 (24) qualify, 1374 (32) does not -- and 1374 would
    // be left with no exit if both went.
    expect(g.removePathBulges(0.1, 600, 0.95, 100.0, false, &st) == 0, "3: nothing removed at 0.1");
    expect(st.vetoed >= 2, "3: both candidates refused for stranding 1374");
    expect(g.totalDeadEnds() == dead && sgf::live(g) == 7 && sgf::broken(g).empty(), "3: no dead end, graph whole");
}

// A bubble of two single-unitig arms between a source and a sink.
struct Simple {
    sgf::Builder b;
    uint32_t src = 0, a = 0, w = 0, snk = 0;
    std::string strong, weak;
    // armLen bases between the junctions for the strong arm; weakExtra bases more on the weak
    // one; weakRandom replaces the weak arm's middle by random bases.
    Simple(unsigned seed, double cStrong, double cWeak, double cFlank, size_t armLen = 100,
           size_t weakExtra = 0, bool weakRandom = false, double cSink = -1)
        : b(kK, seed) {
        const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1);
        const std::string mid = b.rnd(armLen);
        strong = j1 + mid + j2;
        std::string wm = mid;
        if (weakRandom) wm = b.rnd(armLen);
        else wm[armLen / 2] = sgf::Builder::other(wm[armLen / 2]);
        wm += b.rnd(weakExtra);
        weak = j1 + wm + j2;
        src = b.add(b.rnd(500) + j1, cFlank);
        a = b.add(strong, cStrong);
        w = b.add(weak, cWeak);
        snk = b.add(j2 + b.rnd(500), cSink < 0 ? cFlank : cSink);
        b.linkAll();
    }
};

void balancedLengthIdentity() {
    {
        Simple f(21, 100, 100, 100);
        expect(f.b.g.removePathBulges(0.99, 600, 0.95, 100.0, false) == 0, "4: balanced bubble (100x / 100x) kept at 0.99");
    }
    {
        Simple f(22, 100, 15, 100);
        expect(f.b.g.removePathBulges(0.2, 600, 0.95, 100.0, false) == 1, "4 control: the 15x arm of the same bubble goes");
        expect(sgf::broken(f.b.g).empty(), "4 control: valid");
    }
    {
        Simple f(23, 100, 15, 100, 100, 30);
        expect(f.b.g.removePathBulges(0.2, 600, 0.95, 100.0, false) == 0,
               "5: arms of 100 and 130 bases (over max(3, 5%)): the weak one is kept");
        Simple g(24, 100, 15, 100, 100, 3);
        expect(g.b.g.removePathBulges(0.2, 600, 0.95, 100.0, false) == 1, "5 control: 3 bases longer is within the tolerance");
    }
    {
        Simple f(25, 100, 15, 100, 100, 0, true);
        expect(f.b.g.removePathBulges(0.2, 600, 0.95, 100.0, false) == 0, "6: an arm only ~25% identical is kept");
        expect(sgf::live(f.b.g) == 4, "6: all four unitigs remain");
    }
    {
        Simple f(26, 100, 15, 100);
        expect(f.b.g.removePathBulges(0.2, 100, 0.95, 100.0, false) == 0, "5b: region longer than maxLen is left alone");
    }
}

void collapsedCoreClosed() {
    // source and sink both branch outward; the sink is also a core (cov 300 >= 1.3 x 100) when
    // it has two links at each end, which needs the arms to be its two entries.
    sgf::Builder b(kK, 32);
    const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1), mid = b.rnd(100);
    std::string wm = mid;
    wm[50] = sgf::Builder::other(wm[50]);
    b.add(b.rnd(500) + j1, 100);
    b.add(j1 + mid + j2, 100);
    b.add(j1 + wm + j2, 15);
    const uint32_t snk = b.add(j2 + b.rnd(500), 300);
    b.linkAll();
    // give the sink a second link at its far end (an exit pair) and mark it a core by hand:
    // two links at the far end make it branch at both ends
    const std::string out = b.tail(b.g.nodes[snk].seq);
    b.add(out + b.rnd(300), 100);
    b.add(out + b.rnd(300), 100);
    b.linkAll();
    expect(sgf::broken(b.g).empty(), "7: fixture valid: " + sgf::broken(b.g));
    UnitigGraph weakGone = b.g;
    expect(weakGone.removePathBulges(0.2, 600, 0.95, 400.0, false) == 1,
           "7: expected depth 400, sink at 300 is not a core: the weak arm goes");
    UnitigGraph kept = b.g;
    PathBulgeStats st;
    expect(kept.removePathBulges(0.2, 600, 0.95, 100.0, false, &st) == 0,
           "7: expected depth 100, sink at 300 branches at both ends: its exit is never removed");
    expect(st.vetoed >= 1 && sgf::live(kept) == 6, "7: refused, nothing deleted (vetoed=" + std::to_string(st.vetoed) + " live=" + std::to_string(sgf::live(kept)) + ")");
}

void regionLimits() {
    // 16 diamonds in series, a one-unitig connector between neighbours. A source sees at most
    // 30 inner unitigs (3r - 1 for r diamonds), so the first sources cannot close their region;
    // the later ones can, and the call cleans every diamond.
    sgf::Builder b(kK, 41);
    std::string prev = b.rnd(b.K1);
    b.add(b.rnd(300) + prev, 100);
    for (int d = 0; d < 16; ++d) {
        const std::string nxt = b.rnd(b.K1), mid = b.rnd(30), nxt2 = b.rnd(b.K1);
        std::string wm = mid;
        wm[15] = sgf::Builder::other(wm[15]);
        b.add(prev + mid + nxt, 100);
        b.add(prev + wm + nxt, 10);
        b.add(nxt + b.rnd(40) + nxt2, 100);   // the connector, which is the next diamond's source
        prev = nxt2;
    }
    b.linkAll();
    expect(sgf::broken(b.g).empty(), "8: chain fixture valid: " + sgf::broken(b.g));
    const size_t before = sgf::live(b.g);
    const size_t n = b.g.removePathBulges(0.2, 600, 0.95, 100.0, false);
    expect(n == 16, "8: every diamond is cleaned by its own source (got " + std::to_string(n) + ")");
    expect(sgf::live(b.g) == before - 16 && sgf::broken(b.g).empty(), "8: valid");
    // a tip inside: the weak arm dead-ends
    sgf::Builder t(kK, 42);
    const std::string j1 = t.rnd(t.K1), j2 = t.rnd(t.K1), mid = t.rnd(100);
    t.add(t.rnd(300) + j1, 100);
    t.add(j1 + mid + j2, 100);
    t.add(j1 + t.rnd(100), 10);   // a tip
    t.add(j2 + t.rnd(300), 100);
    t.linkAll();
    expect(t.g.removePathBulges(0.2, 600, 0.95, 100.0, false) == 0, "8: a tip inside the region: not a bubble, left to the tip rule");
}

void throughSimplify() {
    const char* off = nullptr;
    (void)off;
    {
        unsetenv("TESSERACT_PATH_BULGE");
        Nested f(11, 317, 372, 32, 16, 24);
        std::vector<SimplifyRoundStats> rounds;
        f.g().simplify(100.0, 150, false, 0.35, 12, &rounds, 0.0);
        expect(sgf::broken(f.g()).empty(), "9 off: valid");
    }
    {
        setenv("TESSERACT_PATH_BULGE", "0.2", 1);
        Nested f(11, 317, 372, 32, 16, 24);
        const size_t dead = f.g().totalDeadEnds();
        std::vector<SimplifyRoundStats> rounds;
        f.g().simplify(100.0, 150, false, 0.35, 12, &rounds, 0.0);
        expect(sgf::broken(f.g()).empty(), "9 on: valid: " + sgf::broken(f.g()));
        size_t bubbles = 0;
        for (const SimplifyRoundStats& r : rounds) bubbles += r.bubblesPopped;
        expect(bubbles >= 3, "9 on: the rounds count the removed unitigs as bubbles");
        expect(sgf::live(f.g()) == 1, "9 on: one unitig left (the true path)");
        expect(f.g().totalDeadEnds() <= dead, "9 on: no dead end created");
        unsetenv("TESSERACT_PATH_BULGE");
    }
}

// ---- guards ------------------------------------------------------------------------------

void r7PopBubbles() {
    setenv("TESSERACT_BUBBLE_RELATIVE", "0.5", 1);
    {
        // arms 100x and 40x, flanks 40x: region raised 2.5x over its flanks, loser 0.4 of the winner
        Simple f(51, 100, 40, 40);
        UnitigGraph plain = f.b.g;
        expect(plain.popBubbles(600, 0.95, 5.0, false) == 1, "10 release: the relative branch pops 40x against 100x");
        UnitigGraph guarded = f.b.g;
        expect(guarded.popBubbles(600, 0.95, 5.0, true) == 0, "10: R7 keeps it: both arms >= 0.3 of the stronger, 100 >= 1.3 x 40");
        expect(sgf::live(guarded) == 4 && sgf::broken(guarded).empty(), "10: nothing removed, graph valid");
    }
    {
        Simple f(52, 100, 40, 100);
        UnitigGraph guarded = f.b.g;
        expect(guarded.popBubbles(600, 0.95, 5.0, true) == 1, "10: flanks at 100x: not a raised region, popped under the guards");
    }
    {
        // the absolute cap pops this too: R7 applies to every pop, not only the relative one
        Simple f(53, 100, 40, 40);
        UnitigGraph guarded = f.b.g;
        expect(guarded.popBubbles(600, 0.95, 50.0, true) == 0, "10: R7 also stops the absolute-cap pop");
        UnitigGraph plain = f.b.g;
        expect(plain.popBubbles(600, 0.95, 50.0, false) == 1, "10 release: the cap pops it");
    }
    unsetenv("TESSERACT_BUBBLE_RELATIVE");
}

void r7Others() {
    {
        Simple f(61, 100, 40, 40);
        BulgeOptions go;
        go.guards = true;
        UnitigGraph a = f.b.g;
        expect(a.removeBulgesSpades(0.5, 0.95, nullptr, go) == 0, "11: SPADES_BULGE_RATIO 0.5 + guards keeps the copy difference");
        UnitigGraph c = f.b.g;
        expect(c.removeBulgesSpades(0.5, 0.95) == 1, "11 release: it pops");
    }
    {
        Simple f(62, 100, 40, 40);
        UnitigGraph a = f.b.g;
        expect(a.removePathBulges(0.5, 600, 0.95, 100.0, true) == 0, "11: PATH_BULGE 0.5 + guards keeps it");
        UnitigGraph c = f.b.g;
        expect(c.removePathBulges(0.5, 600, 0.95, 100.0, false) == 1, "11 release: it pops");
    }
    {
        // default ratio 0.2: the 15x arm is below 0.3 x the 100x winner, yet the region is raised
        // 2.5x over its 40x flanks: R7 must still hold it (raised-region test alone)
        Simple f(63, 100, 15, 40);
        UnitigGraph a = f.b.g;
        expect(a.removePathBulges(0.2, 600, 0.95, 100.0, true) == 0, "11b: PATH_BULGE 0.2 + guards keeps a raised region's minor path");
        UnitigGraph c = f.b.g;
        expect(c.removePathBulges(0.2, 600, 0.95, 100.0, false) == 1, "11b release: it pops");
        Simple e(64, 100, 15, 100);
        UnitigGraph d = e.b.g;
        expect(d.removePathBulges(0.2, 600, 0.95, 100.0, true) == 1, "11b: flanks at 100x: not raised, popped");
    }
}

void f7SingleEdit() {
    setenv("TESSERACT_BUBBLE_RELATIVE", "0.2", 1);
    {
        Simple f(71, 100, 10, 100);   // one substitution
        UnitigGraph guarded = f.b.g;
        expect(guarded.popBubbles(600, 0.95, 5.0, true) == 1, "12: a single-substitution bubble is popped under the guards");
    }
    {
        sgf::Builder b(kK, 72);
        const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1), mid = b.rnd(100);
        std::string wm = mid;
        wm[30] = sgf::Builder::other(wm[30]);
        wm[70] = sgf::Builder::other(wm[70]);   // two edits
        b.add(b.rnd(500) + j1, 100);
        b.add(j1 + mid + j2, 100);
        b.add(j1 + wm + j2, 10);
        b.add(j2 + b.rnd(500), 100);
        b.linkAll();
        UnitigGraph plain = b.g;
        expect(plain.popBubbles(600, 0.95, 5.0, false) == 1, "12 release: the relative branch pops a two-edit bubble");
        UnitigGraph guarded = b.g;
        expect(guarded.popBubbles(600, 0.95, 5.0, true) == 0, "12: kept under the guards (F7: relative branch for single edits only)");
        // but the absolute cap still pops it: only the relative branch is restricted
        UnitigGraph capped = b.g;
        expect(capped.popBubbles(600, 0.95, 50.0, true) == 1, "12: a loser under the absolute cap is popped as before");
    }
    unsetenv("TESSERACT_BUBBLE_RELATIVE");
}

void f7WeakerFlank() {
    // the fork has two entries (20x and 12.77x) into both arms (14x and 8.7x)
    sgf::Builder b(kK, 81);
    const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1), mid = b.rnd(100);
    std::string wm = mid;
    wm[50] = sgf::Builder::other(wm[50]);
    b.add(b.rnd(500) + j1, 20);
    b.add(b.rnd(500) + j1, 12.77);
    b.add(j1 + mid + j2, 14);
    b.add(j1 + wm + j2, 8.7);
    b.add(j2 + b.rnd(500), 20);
    b.add(j2 + b.rnd(500), 12.77);
    b.linkAll();
    // popBubbles cannot see this shape at all (its arms have two entering links), so the weaker-
    // flank test is exercised where it can matter: the one-unitig-alternative bulge rule.
    BulgeOptions plainOpt, guardOpt;
    guardOpt.guards = true;
    UnitigGraph plain = b.g;
    expect(plain.removeBulgesSpades(0.65, 0.95, nullptr, plainOpt) == 1, "13 release: 8.7 <= 0.65 x 14, popped");
    UnitigGraph guarded = b.g;
    expect(guarded.removeBulgesSpades(0.65, 0.95, nullptr, guardOpt) == 0,
           "13: 8.7 against the weaker entering flank 12.77 is 0.68 > 0.65: kept");
    expect(sgf::live(guarded) == 6 && sgf::broken(guarded).empty(), "13: graph whole");
    UnitigGraph lower = b.g;
    expect(lower.removeBulgesSpades(0.5, 0.95, nullptr, guardOpt) == 0, "13: ratio 0.5 keeps it with or without the guard (8.7 > 7)");
    // a weaker loser (4x) is below 0.65 x 12.77 too: popped under the guards
    UnitigGraph strongLoss = b.g;
    for (Unitig& u : strongLoss.nodes) {
        if (u.coverage == 8.7) u.coverage = 4.0;
    }
    expect(strongLoss.removeBulgesSpades(0.65, 0.95, nullptr, guardOpt) == 1, "13: a 4x loser is popped under the guards");
}

void trueErrorStillPopped() {
    setenv("TESSERACT_BUBBLE_RELATIVE", "0.2", 1);
    Simple f(91, 100, 5, 100);
    UnitigGraph g2 = f.b.g;
    expect(g2.popBubbles(600, 0.95, 3.0, true) == 1, "14: a 5x loser beside 100x is popped with the guards on (relative branch)");
    BulgeOptions go;
    go.guards = true;
    UnitigGraph g3 = f.b.g;
    expect(g3.removeBulgesSpades(0.5, 0.95, nullptr, go) == 1, "14: and by SPADES_BULGE_RATIO");
    UnitigGraph g4 = f.b.g;
    expect(g4.removePathBulges(0.2, 600, 0.95, 100.0, true) == 1, "14: and by PATH_BULGE");
    unsetenv("TESSERACT_BUBBLE_RELATIVE");
}

void guardsOffIsRelease() {
    setenv("TESSERACT_BUBBLE_RELATIVE", "0.5", 1);
    Simple f(95, 100, 40, 40);
    UnitigGraph a = f.b.g, b = f.b.g;
    expect(a.popBubbles(600, 0.95, 5.0) == b.popBubbles(600, 0.95, 5.0, false), "15: default argument is guards off");
    expect(sgf::snapshot(a) == sgf::snapshot(b), "15: same graph");
    unsetenv("TESSERACT_BUBBLE_RELATIVE");
}

void oneEdit() {
    expect(UnitigGraph::withinOneEdit("ACGTACGT", "ACGTACGT"), "16: equal");
    expect(UnitigGraph::withinOneEdit("ACGTACGT", "ACGAACGT"), "16: one substitution");
    expect(!UnitigGraph::withinOneEdit("ACGTACGT", "ACGAACGA"), "16: two substitutions");
    expect(UnitigGraph::withinOneEdit("ACGTACGT", "ACGTCGT"), "16: one deletion");
    expect(UnitigGraph::withinOneEdit("ACGTACGT", "ACGTAACGT"), "16: one insertion");
    expect(!UnitigGraph::withinOneEdit("ACGTACGT", "ACGT"), "16: four bases apart");
    expect(!UnitigGraph::withinOneEdit("ACGTACGT", "ACTTCGT"), "16: a substitution plus a deletion");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    nestedExample();
    toleranceOfRatio();
    noDeadEnd();
    balancedLengthIdentity();
    collapsedCoreClosed();
    regionLimits();
    throughSimplify();
    r7PopBubbles();
    r7Others();
    f7SingleEdit();
    f7WeakerFlank();
    trueErrorStillPopped();
    guardsOffIsRelease();
    oneEdit();
    return sgf::finish("test_graph_bulge");
}
