// v1.8 PORT 5.3 and 5.4: TESSERACT_SPADES_TIP_TOPOLOGY and TESSERACT_SPADES_TIP_REQUEUE
// (review/v18/spades/PORT_SPEC.md; UnitigGraph::removeTipsSpades, src/graph_spades.cpp).
//
// 5.3 TIP_TOPOLOGY. SPAdes' tip topology: one end dead, and at the other end a sibling on the
// junction, whatever the number of trunks. removeTips requires exactly one link at the
// attached end, so a tip on a junction with two trunks is never clipped and blocks compaction.
//   1. Two trunks into a junction with exits Y (40x) and tip t (5x, 50 bases): removeTips
//      leaves t, the flag clips it. The coverage rule is unchanged.
//   2. A dead end with no sibling is never clipped (it is the trunks' continuation).
//   3. With a self-loop as the only sibling the unitig is a tip, but its competitor coverage
//      is 0: the relative rule does not clip it, however well covered the loop.
//   4. No trunk is stranded: on an incomplete block the tip stays.
//   5. Through simplify() with the flag off, 0 and 1.
//
// 5.4 TIP_REQUEUE. Shortest first, re-test when taken, compress after each clip, merged unitig
// put back.
//   6. Y and t1 leave one junction; t1 ends in two dead branches t2 (shorter) and t3. One call
//      clips t2, merges t1 with t3, re-queues it, clips it against Y, and the trunk merges with
//      Y. removeTips needs two calls with a compaction between them.
//   7. Through simplify(): one round instead of two.
//   8. A merged unitig longer than the bound is not put back; a stale queue entry is void.
//   9. Both flags together.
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

// `trunks` unitigs into one junction; out of it Y and a 50-base tip t.
struct TwoTrunkTip {
    sgf::Builder b{kK, 71};
    std::string tSeq, ySeq;
    uint32_t t = 0, y = 0;
    explicit TwoTrunkTip(int trunks, double covTip = 5.0, bool withY = true) {
        const std::string j = b.rnd(b.K1);
        for (int i = 0; i < trunks; ++i) b.add(b.rnd(800) + "ACGT"[i] + j, 40);
        ySeq = j + "A" + b.rnd(900);
        tSeq = j + "C" + b.rnd(29);                      // 50 bases
        if (withY) y = b.add(ySeq, 40);
        t = b.add(tSeq, covTip);
        b.linkAll();
    }
};

void twoTrunks() {
    TwoTrunkTip f(2);
    UnitigGraph release = f.b.g;
    UnitigGraph& g = f.b.g;
    expect(sgf::broken(g).empty(), "1: fixture valid: " + sgf::broken(g));
    expect(g.nodes[f.t].ends[0].size() == 2 && g.nodes[f.t].ends[1].empty() && f.tSeq.size() == 50,
           "1: t is 50 bases, dead at one end, on two trunks at the other");
    expect(release.removeTips(100, 1.0) == 0 && !release.nodes[f.t].deleted,
           "1 release: removeTips leaves a tip that hangs on two trunks");
    const size_t dead = g.totalDeadEnds();
    QueuedPassStats st;
    expect(g.removeTipsSpades(100, 1.0, 0, 0.0, true, false, &st) == 1 && g.nodes[f.t].deleted,
           "1: with the topology of 5.3 t is clipped");
    expect(g.totalDeadEnds() == dead - 1 && sgf::broken(g).empty(), "1: one dead end fewer, graph valid");
    // The coverage rule is removeTips' own: a tip as covered as its sibling stays.
    TwoTrunkTip strong(2, 40.0);
    expect(strong.b.g.removeTipsSpades(100, 1.0, 0, 0.0, true, false) == 0, "1: cov 40 is not < 1.0 x 40: kept");
    TwoTrunkTip lng(2);
    expect(lng.b.g.removeTipsSpades(49, 1.0, 0, 0.0, true, false) == 0, "1: longer than maxLen: kept");
    // One trunk: the two topologies agree.
    TwoTrunkTip one(1);
    UnitigGraph oneRelease = one.b.g;
    expect(one.b.g.removeTipsSpades(100, 1.0, 0, 0.0, true, false) == 1 && oneRelease.removeTips(100, 1.0) == 1,
           "1: on a single trunk both rules clip the tip");
}

void noSibling() {
    TwoTrunkTip f(2, 5.0, false);                        // t is the only exit of the junction
    UnitigGraph& g = f.b.g;
    expect(sgf::broken(g).empty() && g.nodes[f.t].ends[0].size() == 2, "2: t continues two trunks and nothing else does");
    const auto before = sgf::snapshot(g);
    expect(g.removeTipsSpades(100, 1.0, 210, 1e9, true, true) == 0 && sgf::snapshot(g) == before,
           "2: a dead end with no sibling is never clipped, by either rule");
}

void selfLoop() {
    // Junction j: trunk X runs in; a loop L leaves j and comes back to j; t leaves j and dies.
    sgf::Builder b(kK, 72);
    const std::string j = b.rnd(b.K1);
    const uint32_t x = b.add(b.rnd(800) + "A" + j, 40);
    const uint32_t loop = b.add(j + "C" + b.rnd(100) + "C" + j, 500);
    const uint32_t t = b.add(j + "G" + b.rnd(29), 5);
    b.linkAll();
    UnitigGraph& g = b.g;
    expect(sgf::broken(g).empty(), "3: fixture valid: " + sgf::broken(g));
    expect(g.nodes[t].ends[0].size() == 2 && g.nodes[loop].ends[1].size() == 2 && g.nodes[x].ends[1].size() == 2,
           "3: t hangs on X and on the loop; the loop returns to the junction");
    UnitigGraph abs = g;
    expect(g.removeTipsSpades(100, 1.0, 0, 0.0, true, false) == 0 && !g.nodes[t].deleted,
           "3: the loop (500x) is not a competitor: competitor coverage 0, relative rule does not clip");
    // It is a tip all the same (SPAdes counts the loop for the topology): the absolute rule,
    // which asks for no competitor, clips it.
    expect(abs.removeTipsSpades(100, 1.0, 210, 6.0, true, false) == 1 && abs.nodes[t].deleted,
           "3: the absolute rule (cov <= 6) clips it");
    (void)x;
}

void noStrandedTrunk() {
    // t hangs on t1 and t2; only t1 has another exit.
    sgf::Builder b(kK, 73);
    const std::string j = b.rnd(b.K1);
    const uint32_t t1 = b.add(b.rnd(500) + "A" + j, 40);
    const uint32_t t2 = b.add(b.rnd(500) + "C" + j, 40);
    const uint32_t y = b.add(j + "A" + b.rnd(500), 40);
    const uint32_t t = b.add(j + "C" + b.rnd(29), 5);
    b.link(t1, 1, y, 0);
    b.link(t1, 1, t, 0);
    b.link(t2, 1, t, 0);      // t2 -> y deliberately missing
    UnitigGraph& g = b.g;
    expect(sgf::broken(g).empty(), "4: fixture valid: " + sgf::broken(g));
    const size_t dead = g.totalDeadEnds();
    expect(g.removeTipsSpades(100, 1.0, 0, 0.0, true, true) == 0 && !g.nodes[t].deleted && g.totalDeadEnds() == dead,
           "4: t stays: it is the only continuation of one of its trunks");
}

struct Run {
    bool valid = false, tipKept = false;
    size_t live = 0, rounds = 0, deadBefore = 0, deadAfter = 0;
};

Run topologyThroughSimplify() {
    TwoTrunkTip f(2);
    Run r;
    r.deadBefore = f.b.g.totalDeadEnds();
    std::vector<SimplifyRoundStats> rounds;
    f.b.g.simplify(40.0, 100, false, 0.35, 12, &rounds, 0.0);
    r.valid = sgf::broken(f.b.g).empty();
    r.tipKept = sgf::contains(f.b.g, f.tSeq);
    r.live = sgf::live(f.b.g);
    r.rounds = rounds.size();
    r.deadAfter = f.b.g.totalDeadEnds();
    return r;
}

void topologyViaSimplify() {
    testenv::clearTesseractEnv();
    const Run off = topologyThroughSimplify();
    expect(off.valid && off.tipKept && off.live == 4, "5: flag off, the two-trunk tip survives simplify()");
    setenv("TESSERACT_SPADES_TIP_TOPOLOGY", "0", 1);
    const Run zero = topologyThroughSimplify();
    expect(zero.valid && zero.tipKept && zero.live == 4 && zero.rounds == off.rounds, "5: flag 0 is the release path");
    setenv("TESSERACT_SPADES_TIP_TOPOLOGY", "1", 1);
    const Run on = topologyThroughSimplify();
    expect(on.valid && !on.tipKept && on.live == 3, "5: TESSERACT_SPADES_TIP_TOPOLOGY=1 clips it");
    expect(on.deadAfter == on.deadBefore - 1, "5: one dead end fewer");
    testenv::clearTesseractEnv();
}

// X forks into Y and t1; t1 forks into two dead branches, t2 (the shorter) and t3.
struct Nested {
    sgf::Builder b{kK, 74};
    std::string xy;                                      // X and Y as one unitig
    std::string t1Seq, t2Seq, t3Seq;
    Nested(double covT1, double covT2, double covT3, size_t lenT3 = 35) {
        const std::string X = b.rnd(1000);
        const std::string Y = b.tail(X) + "A" + b.rnd(900);
        t1Seq = b.tail(X) + "C" + b.rnd(19);             // 40 bases
        t2Seq = b.tail(t1Seq) + "A" + b.rnd(9);          // 30 bases
        t3Seq = b.tail(t1Seq) + "C" + b.rnd(lenT3 - 21);
        xy = X + Y.substr(b.K1);
        b.add(X, 40);                                    // 0
        b.add(Y, 40);                                    // 1
        b.add(t1Seq, covT1);                             // 2
        b.add(t2Seq, covT2);                             // 3
        b.add(t3Seq, covT3);                             // 4
        b.linkAll();
    }
};

void nestedTips() {
    {   // release: two calls
        Nested f(6, 3, 4);
        UnitigGraph& g = f.b.g;
        expect(sgf::broken(g).empty(), "6: fixture valid: " + sgf::broken(g));
        expect(g.removeTips(100, 1.0) == 1 && sgf::find(g, f.t2Seq) < 0 && sgf::find(g, f.t3Seq) >= 0,
               "6 release: the first call clips t2 only");
        g.compact();
        expect(sgf::live(g) == 3, "6 release: t1 and t3 compact; the trunk still forks");
        expect(g.removeTips(100, 1.0) == 1, "6 release: a second call clips the merged tip");
        g.compact();
        expect(sgf::live(g) == 1 && sgf::find(g, f.xy) >= 0, "6 release: after two rounds X and Y are one unitig");
    }
    {   // queued: one call
        Nested f(6, 3, 4);
        UnitigGraph& g = f.b.g;
        const size_t dead = g.totalDeadEnds();
        QueuedPassStats st;
        const size_t clipped = g.removeTipsSpades(100, 1.0, 0, 0.0, false, true, &st);
        expect(clipped == 2, "6: one call clips t2 and then the merged t1+t3, got " + std::to_string(clipped));
        expect(st.candidates == 2 && st.requeued == 1, "6: t2 and t3 queued by the scan, the merged tip put back once");
        expect(st.merged == 2, "6: two merges inside the pass (t1+t3, X+Y), got " + std::to_string(st.merged));
        expect(sgf::live(g) == 1 && sgf::find(g, f.xy) >= 0 && g.nodes.size() == 1,
               "6: the trunk merged with Y; one unitig left, deleted ones dropped");
        expect(g.totalDeadEnds() == dead - 2 && sgf::broken(g).empty(), "6: valid; two dead ends fewer");
    }
    {   // re-test when taken: once t2 is clipped t3 has no sibling and is not a tip any more
        Nested f(6, 3, 100);
        UnitigGraph& g = f.b.g;
        QueuedPassStats st;
        expect(g.removeTipsSpades(100, 1.0, 0, 0.0, false, true, &st) == 1,
               "6: with t3 at 100x the merged tip (cov > Y) is put back and then kept");
        expect(st.requeued == 1 && st.kept == 1 && sgf::live(g) == 3 && sgf::broken(g).empty(),
               "6: three unitigs left: X, Y and the merged tip");
    }
}

Run requeueThroughSimplify() {
    Nested f(6, 2, 10);
    Run r;
    r.deadBefore = f.b.g.totalDeadEnds();
    std::vector<SimplifyRoundStats> rounds;
    f.b.g.simplify(40.0, 100, false, 0.35, 12, &rounds, 0.0);
    r.valid = sgf::broken(f.b.g).empty();
    r.live = sgf::live(f.b.g);
    r.rounds = rounds.size();
    r.tipKept = sgf::find(f.b.g, f.xy) < 0;
    r.deadAfter = f.b.g.totalDeadEnds();
    return r;
}

void requeueViaSimplify() {
    testenv::clearTesseractEnv();
    const Run off = requeueThroughSimplify();
    expect(off.valid && off.live == 1 && !off.tipKept && off.rounds == 3,
           "7: flag off: two rounds of clipping and a quiet one, got " + std::to_string(off.rounds));
    setenv("TESSERACT_SPADES_TIP_REQUEUE", "1", 1);
    const Run on = requeueThroughSimplify();
    expect(on.valid && on.live == 1 && !on.tipKept && on.rounds == 2,
           "7: TESSERACT_SPADES_TIP_REQUEUE=1: one round of clipping and a quiet one, got " + std::to_string(on.rounds));
    expect(on.deadAfter <= on.deadBefore, "7: no dead end created");
    testenv::clearTesseractEnv();
}

void requeueBounds() {
    // t3 is 90 bases: t1+t3 is 110, longer than maxLen 100, so it is not put back.
    Nested f(6, 3, 4, 90);
    UnitigGraph& g = f.b.g;
    QueuedPassStats st;
    expect(g.removeTipsSpades(100, 1.0, 0, 0.0, false, true, &st) == 1 && st.requeued == 0 && sgf::live(g) == 3,
           "8: a merged tip longer than the bound is not put back");
    expect(sgf::broken(g).empty() && sgf::mergeablePairs(g) == 0, "8: valid and compact");
    // Shortest first even without the absolute rule (removeTips sorts only when it is on).
    sgf::Builder b(kK, 75);
    const std::string X = b.rnd(600);
    b.add(X, 40);
    const std::string longTip = b.tail(X) + "A" + b.rnd(59);     // 80 bases, 28x, node 1
    const std::string shortTip = b.tail(X) + "C" + b.rnd(19);    // 40 bases, 20x, node 2
    b.add(longTip, 28);
    b.add(shortTip, 20);
    b.linkAll();
    UnitigGraph release = b.g, queued = b.g;
    // At ratio 1.5 each is a tip beside the other (28 < 1.5 x 20, 20 < 1.5 x 28), so whichever
    // is taken first is clipped and leaves the other with no sibling.
    expect(release.removeTips(100, 1.5, 100, 1e-9) == 1 && sgf::find(release, shortTip) < 0,
           "8 release: with the absolute rule on removeTips sorts by length");
    UnitigGraph releaseIdx = b.g;
    expect(releaseIdx.removeTips(100, 1.5) == 1 && sgf::find(releaseIdx, longTip) < 0,
           "8 release: without it removeTips goes by index and clips the longer tip");
    expect(queued.removeTipsSpades(100, 1.5, 0, 0.0, false, true) == 1 && sgf::contains(queued, longTip) &&
               !sgf::contains(queued, shortTip),
           "8: the queued pass is shortest first whatever the rule");
}

void bothFlags() {
    // The nested tips of 6, hanging on two trunks.
    sgf::Builder b(kK, 76);
    const std::string j = b.rnd(b.K1);
    b.add(b.rnd(800) + "A" + j, 40);
    b.add(b.rnd(800) + "C" + j, 40);
    const std::string Y = j + "A" + b.rnd(900);
    const std::string t1 = j + "C" + b.rnd(19);
    const std::string t2 = b.tail(t1) + "A" + b.rnd(9);
    const std::string t3 = b.tail(t1) + "C" + b.rnd(14);
    b.add(Y, 40);
    b.add(t1, 6);
    b.add(t2, 3);
    b.add(t3, 4);
    b.linkAll();
    UnitigGraph only54 = b.g, both = b.g;
    expect(sgf::broken(both).empty(), "9: fixture valid: " + sgf::broken(both));
    expect(only54.removeTipsSpades(100, 1.0, 0, 0.0, false, true) == 1 && sgf::live(only54) == 4,
           "9: 5.4 alone clips t2 and merges t1+t3, but the merged tip hangs on two trunks");
    const size_t dead = both.totalDeadEnds();
    expect(both.removeTipsSpades(100, 1.0, 0, 0.0, true, true) == 2 && sgf::live(both) == 3,
           "9: with 5.3 as well the merged tip is clipped in the same call");
    expect(both.totalDeadEnds() < dead && sgf::broken(both).empty(), "9: valid, fewer dead ends");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    twoTrunks();
    noSibling();
    selfLoop();
    noStrandedTrunk();
    topologyViaSimplify();
    nestedTips();
    requeueViaSimplify();
    requeueBounds();
    bothFlags();
    return sgf::finish("test_spades_tips");
}
