// v1.8 PORT 5.2: TESSERACT_SPADES_BULGE_RATIO (the port specification).
//
// SPAdes' bulge rule with a one-unitig alternative (UnitigGraph::removeBulgesSpades,
// src/graph_spades.cpp): B goes iff a parallel unitig A of nearly the same length exists and
// cov(B) <= ratio * cov(A). Purely relative -- the absolute cap popBubbles applies is not
// consulted -- with TesserACT's 0.95 identity guard kept, lowest coverage first, and junctions
// with extra trunks or exits qualifying. The ratio is a parameter (the port specification proposes 0.5,
// PLAN says no more than 0.2 on E. coli library 2); the tests fix the mechanism, not the value.
//
//   1. A bubble between a two-trunk junction and a two-exit junction, sides 60x and 20x:
//      popped, and the flanks stay branch points. popBubbles never pops it.
//   2. Through simplify(), peak 40, sides 200x and 60x: the release cap (0.35 x peak = 14)
//      keeps the 60x error; the flag pops it.
//   3. Peak 100, sides 12x and 10x: the release cap collapses two near-equal paths; the flag
//      keeps both.
//   4. Loser exactly 0.5 x winner popped, 0.51 x kept. Ratio 0.2 keeps what 0.5 pops.
//   5. Length difference above the window max(3, floor(0.1 x kmers(B))) kept (tested with the
//      identity guard off, since at 0.95 the guard is the stricter of the two).
//   6. The identity guard: a parallel unitig that is 80% identical is not an alternative.
//   7. Lowest coverage first, with the merged unitig put back: a weak bulge inside a weak
//      path is removed, the path merges, and the merged path is then removed against the
//      strong parallel unitig, in one call.
//   8. SPAdes' absolute cap on the removed side (1000x); B longer than the bound is kept.
//   9. The alternative must hang on every unitig B hangs on: nothing is stranded.
//  10. Off values: ratio 0 removes nothing.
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

// A single-substitution bubble as a de Bruijn graph spells it: both arms are the junction
// (k-1)-mer, one base, the next junction (k-1)-mer. `trunks` unitigs run into it and `exits`
// run out of it.
struct Bubble {
    sgf::Builder b;
    std::string strong, weak;
    uint32_t a = 0, w = 0;
    Bubble(unsigned seed, double covStrong, double covWeak, int trunks, int exits, double covFlank)
        : b(kK, seed) {
        const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1);
        strong = j1 + "A" + j2;
        weak = j1 + "C" + j2;
        for (int i = 0; i < trunks; ++i) b.add(b.rnd(700) + "ACGT"[i] + j1, covFlank);
        a = b.add(strong, covStrong);
        w = b.add(weak, covWeak);
        for (int i = 0; i < exits; ++i) b.add(j2 + "ACGT"[i] + b.rnd(700), covFlank);
        b.linkAll();
    }
};

void twoTrunksTwoExits() {
    Bubble f(61, 60, 20, 2, 2, 40);
    UnitigGraph release = f.b.g;
    UnitigGraph& g = f.b.g;
    expect(sgf::broken(g).empty(), "1: fixture valid: " + sgf::broken(g));
    expect(g.nodes[f.a].ends[0].size() == 2 && g.nodes[f.a].ends[1].size() == 2 &&
               g.nodes[f.w].ends[0].size() == 2 && g.nodes[f.w].ends[1].size() == 2,
           "1: both arms hang on two trunks and two exits");
    expect(release.popBubbles(200, 0.95, 1e9) == 0, "1 release: popBubbles cannot pop a bubble at a branching junction");
    const size_t dead = g.totalDeadEnds();
    QueuedPassStats st;
    expect(g.removeBulgesSpades(0.5, 0.95, &st) == 1, "1: the 20x side is popped against the 60x side");
    expect(sgf::find(g, f.weak) < 0 && sgf::find(g, f.strong) >= 0, "1: the weak arm is gone, the strong arm stays");
    const long a = sgf::find(g, f.strong);
    expect(a >= 0 && g.nodes[static_cast<size_t>(a)].ends[0].size() == 2 &&
               g.nodes[static_cast<size_t>(a)].ends[1].size() == 2 && st.merged == 0,
           "1: the flanks stay branch points; nothing merges");
    expect(g.totalDeadEnds() == dead && sgf::broken(g).empty(), "1: valid, no dead end created");
    expect(sgf::live(g) == 5, "1: five unitigs left");
}

struct Run {
    bool valid = false, weakKept = false, strongKept = false;
    size_t live = 0, deadBefore = 0, deadAfter = 0;
};

Run throughSimplify(double peak, double covStrong, double covWeak, double covFlank) {
    // One trunk and one exit: the only shape popBubbles pops, so that the two rules can be
    // compared on the same graph.
    Bubble f(62, covStrong, covWeak, 1, 1, covFlank);
    Run r;
    r.deadBefore = f.b.g.totalDeadEnds();
    f.b.g.simplify(peak, 100, false, 0.35, 12, nullptr, 0.0);
    r.valid = sgf::broken(f.b.g).empty();
    // After the pop the surviving arm is merged into its trunk: look for the arm's 2k-1 bases.
    r.weakKept = sgf::contains(f.b.g, f.weak);
    r.strongKept = sgf::contains(f.b.g, f.strong);
    r.live = sgf::live(f.b.g);
    r.deadAfter = f.b.g.totalDeadEnds();
    return r;
}

void highCoverageError() {
    testenv::clearTesseractEnv();
    const Run off = throughSimplify(40, 200, 60, 260);
    expect(off.valid && off.weakKept && off.strongKept, "2: flag off, peak 40: the 60x side is above the cap of 14 and stays");
    setenv("TESSERACT_SPADES_BULGE_RATIO", "0", 1);
    const Run zero = throughSimplify(40, 200, 60, 260);
    expect(zero.valid && zero.weakKept && zero.strongKept && zero.live == off.live, "2: ratio 0 is the release path");
    setenv("TESSERACT_SPADES_BULGE_RATIO", "0.5", 1);
    const Run on = throughSimplify(40, 200, 60, 260);
    expect(on.valid && !on.weakKept && on.strongKept, "2: ratio 0.5: the 60x side is popped beside 200x");
    expect(on.deadAfter <= on.deadBefore, "2: no dead end created");
    setenv("TESSERACT_SPADES_BULGE_RATIO", "0.2", 1);
    const Run strict = throughSimplify(40, 200, 60, 260);
    expect(strict.valid && strict.weakKept && strict.strongKept, "2: ratio 0.2 keeps it (60 > 0.2 x 200)");
    testenv::clearTesseractEnv();
}

void nearEqualLowCoverage() {
    testenv::clearTesseractEnv();
    const Run off = throughSimplify(100, 12, 10, 22);
    expect(off.valid && !off.weakKept && off.strongKept, "3: flag off, peak 100: the cap of 35 collapses 12x / 10x");
    setenv("TESSERACT_SPADES_BULGE_RATIO", "0.5", 1);
    const Run on = throughSimplify(100, 12, 10, 22);
    expect(on.valid && on.weakKept && on.strongKept, "3: ratio 0.5 keeps both near-equal paths");
    testenv::clearTesseractEnv();
    // The same decision at the function: no absolute cap is consulted at all.
    Bubble f(62, 12, 10, 1, 2, 22);
    expect(f.b.g.removeBulgesSpades(0.5, 0.95) == 0 && sgf::find(f.b.g, f.weak) >= 0, "3: removeBulgesSpades keeps 10x beside 12x");
}

void atTheRatio() {
    Bubble half(63, 100, 50, 1, 2, 150);
    expect(half.b.g.removeBulgesSpades(0.5, 0.95) == 1 && !sgf::contains(half.b.g, half.weak),
           "4: loser exactly 0.5 x winner is popped");
    Bubble over(63, 100, 51, 1, 2, 150);
    QueuedPassStats st;
    expect(over.b.g.removeBulgesSpades(0.5, 0.95, &st) == 0 && sgf::find(over.b.g, over.weak) >= 0,
           "4: loser at 0.51 x winner is kept");
    expect(st.candidates == 2 && st.kept == 2 && st.removed == 0, "4: both arms were candidates, neither removable");
    Bubble strict(63, 100, 50, 1, 2, 150);
    expect(strict.b.g.removeBulgesSpades(0.2, 0.95) == 0, "4: ratio 0.2 keeps 50x beside 100x");
    Bubble strict2(63, 100, 20, 1, 2, 150);
    expect(strict2.b.g.removeBulgesSpades(0.2, 0.95) == 1, "4: ratio 0.2 pops 20x beside 100x");
}

// Two parallel unitigs between one trunk and two exits: A of `kmersA` k-mers and B of `kmersB`.
struct Parallel {
    sgf::Builder b{kK, 64};
    std::string aSeq, bSeq;
    Parallel(size_t kmersA, size_t kmersB, double covA, double covB, bool related) {
        const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1);
        // n k-mers = n + k - 1 bases = two junction (k-1)-mers and n - k + 1 bases between.
        const std::string midA = b.rnd(kmersA - b.K1);
        std::string midB;
        if (related) {
            // B is A with bases added or dropped in the middle, first base changed.
            midB = midA;
            const size_t d = kmersB > kmersA ? kmersB - kmersA : kmersA - kmersB;
            if (kmersB > kmersA) midB.insert(midB.size() / 2, b.rnd(d));
            else midB.erase((midB.size() - d) / 2, d);
        } else {
            midB = b.rnd(kmersB - b.K1);
        }
        midB[0] = sgf::Builder::other(midA[0]);
        aSeq = j1 + midA + j2;
        bSeq = j1 + midB + j2;
        b.add(b.rnd(700) + j1, 100);
        b.add(aSeq, covA);
        b.add(bSeq, covB);
        b.add(j2 + "A" + b.rnd(700), 100);
        b.add(j2 + "C" + b.rnd(700), 100);
        b.linkAll();
    }
};

void lengthWindow() {
    // B has 40 k-mers: window max(3, 4) = 4.
    Parallel in(44, 40, 100, 10, true);
    expect(sgf::broken(in.b.g).empty(), "5: fixture valid: " + sgf::broken(in.b.g));
    expect(in.b.g.removeBulgesSpades(0.5, 0.0) == 1 && sgf::find(in.b.g, in.bSeq) < 0,
           "5: 4 k-mers apart, inside the window of 4: popped (identity guard off)");
    Parallel out(45, 40, 100, 10, true);
    expect(out.b.g.removeBulgesSpades(0.5, 0.0) == 0 && sgf::find(out.b.g, out.bSeq) >= 0,
           "5: 5 k-mers apart, above the window: kept");
    // The window is measured on the candidate: B of 21 k-mers allows 3.
    Parallel small(24, 21, 100, 10, true);
    expect(small.b.g.removeBulgesSpades(0.5, 0.0) == 1, "5: window is at least 3 k-mers");
    Parallel small4(25, 21, 100, 10, true);
    expect(small4.b.g.removeBulgesSpades(0.5, 0.0) == 0, "5: 4 k-mers apart with a window of 3: kept");
    // With the guard at 0.95 a difference at the edge of the window is refused anyway.
    Parallel guarded(44, 40, 100, 10, true);
    expect(guarded.b.g.removeBulgesSpades(0.5, 0.95) == 0, "5: with the guard at 0.95 the same pair is kept (4 bases dropped and 1 changed in 64)");
}

void identityGuard() {
    Parallel far(60, 60, 100, 10, false);   // same length, unrelated sequence between the junctions
    UnitigGraph noGuard = far.b.g;
    QueuedPassStats st;
    expect(far.b.g.removeBulgesSpades(0.5, 0.95, &st) == 0 && sgf::find(far.b.g, far.bSeq) >= 0,
           "6: a parallel unitig of unrelated sequence is not an alternative (identity < 0.95)");
    expect(noGuard.removeBulgesSpades(0.5, 0.0) == 1, "6: without the guard SPAdes' rule would pop it");
}

void requeueMergedPath() {
    // X forks into U1 (20x) and W (100x). U1 forks into A (20x) and B (5x), which rejoin into
    // U2 (20x); U2 and W rejoin into Z. The path U1-A-U2 spells P; W is P with a substitution
    // every k-1 bases, so the two share no k-mer and are 95.9% identical.
    sgf::Builder b(kK, 65);
    const size_t L = 20 * 5 + 21;                       // 121 bases, 101 k-mers
    const std::string P = b.rnd(L);
    std::string Wseq = P;
    for (size_t p = 20; p + 21 <= L; p += 20) Wseq[p] = sgf::Builder::other(P[p]);
    const size_t cut = 50;                               // A is P[30..70], its middle base P[50]
    const std::string U1 = P.substr(0, cut), A = P.substr(cut - 20, 41), U2 = P.substr(cut + 1);
    std::string B = A;
    B[20] = sgf::Builder::other(A[20], 2);
    const uint32_t x = b.add(b.rnd(700) + P.substr(0, 20), 120);
    const uint32_t u1 = b.add(U1, 20);
    b.add(A, 20);
    b.add(B, 5);
    b.add(U2, 20);
    b.add(Wseq, 100);
    b.add(P.substr(L - 20) + b.rnd(700), 120);
    b.linkAll();
    UnitigGraph& g = b.g;
    expect(sgf::broken(g).empty(), "7: fixture valid: " + sgf::broken(g));
    expect(g.nodes[x].ends[1].size() == 2 && g.nodes[u1].ends[1].size() == 2 && sgf::mergeablePairs(g) == 0,
           "7: X forks, U1 forks, and the graph is compact");
    const size_t dead = g.totalDeadEnds();
    QueuedPassStats st;
    const size_t removed = g.removeBulgesSpades(0.5, 0.95, &st);
    expect(removed == 2, "7: one call removes B and then the merged path, got " + std::to_string(removed));
    expect(st.requeued >= 1, "7: the merged unitig was put back in the queue");
    expect(sgf::live(g) == 1 && sgf::contains(g, Wseq) && !sgf::contains(g, A),
           "7: what is left is one unitig through W");
    expect(g.totalDeadEnds() == dead && sgf::broken(g).empty() && sgf::mergeablePairs(g) == 0,
           "7: valid, compact, no dead end created");
    // Lowest coverage first: B (5x) is judged before the 20x path exists as one unitig. Had W
    // been weaker than the path, it would have stayed: its turn came before the merge.
}

void capsAndBounds() {
    Bubble capped(66, 5000, 1001, 1, 2, 6000);
    expect(capped.b.g.removeBulgesSpades(0.5, 0.95) == 0, "8: a side above 1000x is not a candidate");
    Bubble atCap(66, 5000, 1000, 1, 2, 6000);
    expect(atCap.b.g.removeBulgesSpades(0.5, 0.95) == 1, "8: at 1000x it is");
    expect(UnitigGraph::spadesBulgeMaxKmers(21) == 120 && UnitigGraph::spadesBulgeMaxKmers(77) == 228 &&
               UnitigGraph::spadesBulgeMaxKmers(99) == 294 && UnitigGraph::spadesBulgeMaxKmers(127) == 378,
           "8: length bound max(3K, K + 100) k-mers with K = k - 1");
    Parallel atBound(120, 120, 100, 10, true);
    expect(atBound.b.g.removeBulgesSpades(0.5, 0.0) == 1, "8: a bulge of exactly 120 k-mers at k = 21 is a candidate");
    Parallel tooLong(121, 121, 100, 10, true);
    expect(tooLong.b.g.removeBulgesSpades(0.5, 0.0) == 0, "8: 121 k-mers is not");
}

void nothingStranded() {
    // Trunks t1 and t2 both run into B; only t1 runs into A (not a complete block).
    sgf::Builder b(kK, 67);
    const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1);
    const uint32_t t1 = b.add(b.rnd(500) + "A" + j1, 60);
    const uint32_t t2 = b.add(b.rnd(500) + "C" + j1, 60);
    const uint32_t a = b.add(j1 + "A" + j2, 100);
    const uint32_t w = b.add(j1 + "C" + j2, 10);
    const uint32_t z = b.add(j2 + b.rnd(500), 60);
    b.link(t1, 1, a, 0);
    b.link(t1, 1, w, 0);
    b.link(t2, 1, w, 0);      // t2 -> a deliberately missing
    b.link(a, 1, z, 0);
    b.link(w, 1, z, 0);
    UnitigGraph& g = b.g;
    expect(sgf::broken(g).empty(), "9: fixture valid: " + sgf::broken(g));
    const size_t dead = g.totalDeadEnds();
    expect(g.removeBulgesSpades(0.5, 0.95) == 0 && !g.nodes[w].deleted && g.totalDeadEnds() == dead,
           "9: B stays: removing it would strand the trunk that reaches only B");
    (void)t2; (void)a; (void)z;
}

void offValues() {
    Bubble f(68, 100, 5, 1, 2, 105);
    const auto before = sgf::snapshot(f.b.g);
    expect(f.b.g.removeBulgesSpades(0.0, 0.95) == 0 && sgf::snapshot(f.b.g) == before, "10: ratio 0 removes nothing");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    twoTrunksTwoExits();
    highCoverageError();
    nearEqualLowCoverage();
    atTheRatio();
    lengthWindow();
    identityGuard();
    requeueMergedPath();
    capsAndBounds();
    nothingStranded();
    offValues();
    return sgf::finish("test_spades_bulge_ratio");
}
