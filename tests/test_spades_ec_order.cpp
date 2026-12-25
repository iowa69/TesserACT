// v1.8 PORT 5.1: TESSERACT_SPADES_EC_ORDER (the port specification).
//
// Erroneous connections are removed in ascending coverage, each re-tested when its turn comes,
// with the neighbourhood of every removal compressed at once (UnitigGraph::
// removeErroneousConnectionsOrdered, src/graph_spades.cpp). The order is the rule: a connector
// is removed only if a sibling at both of its junctions outlasts it.
//
//   1. the port specification's case. Trunk T (40x) forks into g (8x, node 1) and x (3x, node 5); g and x
//      each end at a junction with a second trunk. Bound 10.
//        release (index order): g is deleted, the gate then protects x, and T compacts with x.
//        ordered: x is deleted, T and g merge, g survives. Dead ends unchanged in both.
//   2. Bound 2 removes neither; both stay queued, and a later pass at bound 10 still removes x.
//   3. The same through simplify(): flag off loses g, TESSERACT_SPADES_EC_ORDER=1 keeps it.
//   4. With TESSERACT_EC_RELATIVE's ratio the queue is run out past the bound, still in
//      ascending coverage.
//   5. The gate looks at every link: a connector whose removal would strand a unitig that is
//      attached through it alone stays (the release rule reads the first link only and cuts).
//   6. The test is "<= bound", as in SPAdes; the release rule is "< bound".
//   7. Equal coverage: the lower unitig id first.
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

struct Fork {
    sgf::Builder b{kK, 51};
    std::string gMid, xMid;       // sequence only g / only x carries
    uint32_t T = 0, g = 0, x = 0;
};

// T forks into g and x; g runs into G2 beside a second trunk P, x into X2 beside Q.
// Node order as the port specification gives it: g is node 1, x is node 5.
Fork fork(double covG, double covX, double covTrunks = 40.0) {
    Fork f;
    sgf::Builder& b = f.b;
    const std::string Tseq = b.rnd(1000);
    const std::string j2 = b.rnd(b.K1), j3 = b.rnd(b.K1);
    f.gMid = b.rnd(40);
    f.xMid = b.rnd(40);
    const std::string gSeq = b.tail(Tseq) + "A" + f.gMid + "A" + j2;
    const std::string xSeq = b.tail(Tseq) + "C" + f.xMid + "A" + j3;
    f.T = b.add(Tseq, covTrunks);                       // 0
    f.g = b.add(gSeq, covG);                            // 1
    b.add(j2 + b.rnd(900), covTrunks);                  // 2  G2
    b.add(b.rnd(900) + "C" + j2, covTrunks);            // 3  P, the second trunk at g's far end
    b.add(b.rnd(900) + "C" + j3, covTrunks);            // 4  Q, the second trunk at x's far end
    f.x = b.add(xSeq, covX);                            // 5
    b.add(j3 + b.rnd(900), covTrunks);                  // 6  X2
    b.linkAll();
    return f;
}

void portSpecCase() {
    {   // release order
        Fork f = fork(8, 3);
        UnitigGraph& g = f.b.g;
        expect(sgf::broken(g).empty(), "1: fixture is a valid unitig graph: " + sgf::broken(g));
        expect(f.g == 1 && f.x == 5, "1: g is node 1 and x is node 5");
        expect(g.nodes[f.T].ends[1].size() == 2 && g.nodes[2].ends[0].size() == 2 &&
                   g.nodes[6].ends[0].size() == 2,
               "1: T forks into g and x, and each ends beside a second trunk");
        const size_t dead = g.totalDeadEnds();
        const size_t removed = g.removeErroneousConnections(10.0, 500);
        expect(removed == 1 && g.nodes[f.g].deleted && !g.nodes[f.x].deleted,
               "1 release: index order deletes the genuine connector g and keeps the error x");
        expect(g.totalDeadEnds() == dead, "1 release: dead ends unchanged");
        g.compact();
        expect(sgf::broken(g).empty(), "1 release: still valid");
        expect(sgf::contains(g, f.xMid) && !sgf::contains(g, f.gMid),
               "1 release: the trunk now continues through x; g's sequence is gone");
    }
    {   // ordered
        Fork f = fork(8, 3);
        UnitigGraph& g = f.b.g;
        const size_t dead = g.totalDeadEnds();
        const std::string Tseq = g.nodes[f.T].seq, gSeq = g.nodes[f.g].seq;
        QueuedPassStats st;
        const size_t removed = g.removeErroneousConnectionsOrdered(10.0, 10.0, 500, 0.0, &st);
        expect(removed == 1 && st.removed == 1, "1 ordered: one connector removed");
        expect(st.candidates == 2, "1 ordered: g and x were both queued, got " + std::to_string(st.candidates));
        expect(!sgf::contains(g, f.xMid), "1 ordered: the lower-covered x is the one removed");
        expect(sgf::find(g, Tseq + gSeq.substr(f.b.K1)) >= 0, "1 ordered: T and g merged into one unitig");
        expect(st.merged == 2, "1 ordered: two merges inside the pass (T+g, X2+Q), got " + std::to_string(st.merged));
        expect(g.totalDeadEnds() == dead, "1 ordered: totalDeadEnds() unchanged");
        expect(sgf::broken(g).empty(), "1 ordered: valid, every link a (k-1) overlap: " + sgf::broken(g));
        expect(sgf::mergeablePairs(g) == 0, "1 ordered: nothing left for compact() to merge");
        expect(sgf::live(g) == 4 && g.nodes.size() == 4, "1 ordered: deleted unitigs dropped once, at the end of the pass");
        // The merged unitig carries the k-mer-weighted mean of its parts.
        const long m = sgf::find(g, Tseq + gSeq.substr(f.b.K1));
        const double nT = static_cast<double>(Tseq.size() - f.b.K1), nG = static_cast<double>(gSeq.size() - f.b.K1);
        const double want = (40.0 * nT + 8.0 * nG) / (nT + nG);
        expect(m >= 0 && std::abs(g.nodes[static_cast<size_t>(m)].coverage - want) < 1e-9,
               "1 ordered: merged coverage is the k-mer-weighted mean");
    }
}

void boundTooLow() {
    Fork f = fork(8, 3);
    UnitigGraph& g = f.b.g;
    const auto before = sgf::snapshot(g);
    QueuedPassStats st;
    const size_t removed = g.removeErroneousConnectionsOrdered(2.0, 10.0, 500, 0.0, &st);
    expect(removed == 0, "2: bound 2 removes neither");
    expect(st.candidates == 2 && st.leftQueued == 2, "2: both stay queued (candidates " +
                                                         std::to_string(st.candidates) + ", left " +
                                                         std::to_string(st.leftQueued) + ")");
    expect(sgf::snapshot(g) == before && g.nodes.size() == 7, "2: the graph is untouched");
    // Between the two: only x is below the bound, g stays queued.
    QueuedPassStats mid;
    expect(g.removeErroneousConnectionsOrdered(5.0, 10.0, 500, 0.0, &mid) == 1 && !sgf::contains(g, f.xMid) &&
               sgf::contains(g, f.gMid),
           "2: at bound 5 only x goes");
    expect(mid.leftQueued == 0, "2: g merged with T and is no longer a candidate, left " + std::to_string(mid.leftQueued));
    // A candidate above the round's bound is not lost: the next pass, at the full bound, finds
    // what is still a connector. (g is not one any more: it has no sibling left.)
    QueuedPassStats last;
    expect(g.removeErroneousConnectionsOrdered(10.0, 10.0, 500, 0.0, &last) == 0 && sgf::contains(g, f.gMid),
           "2: at the full bound g is protected by the merge, as SPAdes' re-test protects it");
}

struct Run {
    bool valid = false, hasG = false, hasX = false;
    size_t deadBefore = 0, deadAfter = 0;
};

Run throughSimplify() {
    // peak 100: round 1 cuts below 4.8, and both g (4x) and x (3x) are below it.
    Fork f = fork(4, 3, 100.0);
    Run r;
    r.deadBefore = f.b.g.totalDeadEnds();
    f.b.g.simplify(100.0, 100, false, 0.35, 12, nullptr, 0.0);
    r.valid = sgf::broken(f.b.g).empty();
    r.hasG = sgf::contains(f.b.g, f.gMid);
    r.hasX = sgf::contains(f.b.g, f.xMid);
    r.deadAfter = f.b.g.totalDeadEnds();
    return r;
}

void viaSimplify() {
    testenv::clearTesseractEnv();
    const Run off = throughSimplify();
    expect(off.valid && !off.hasG && off.hasX, "3: flag off, simplify() deletes g and keeps the error x");
    setenv("TESSERACT_SPADES_EC_ORDER", "0", 1);
    const Run zero = throughSimplify();
    expect(zero.valid && !zero.hasG && zero.hasX, "3: TESSERACT_SPADES_EC_ORDER=0 is the release path");
    setenv("TESSERACT_SPADES_EC_ORDER", "1", 1);
    const Run on = throughSimplify();
    expect(on.valid && on.hasG && !on.hasX, "3: TESSERACT_SPADES_EC_ORDER=1 deletes x and keeps g");
    expect(on.deadAfter <= on.deadBefore, "3: no dead end created");
    testenv::clearTesseractEnv();
}

void withRelativeRatio() {
    // Two connectors between heavy junctions: one below the bound, one far above it but below
    // a tenth of its siblings. A third, at 60x, is neither.
    sgf::Builder b(kK, 52);
    const std::string T = b.rnd(1000), j2 = b.rnd(b.K1), j3 = b.rnd(b.K1), j4 = b.rnd(b.K1);
    const std::string lowMid = b.rnd(40), relMid = b.rnd(40), keepMid = b.rnd(40);
    b.add(T, 500);
    b.add(b.tail(T) + "A" + lowMid + "A" + j2, 3);       // below the bound
    b.add(b.tail(T) + "C" + relMid + "A" + j3, 30);      // above the bound, 6% of its siblings
    b.add(b.tail(T) + "G" + keepMid + "A" + j4, 60);     // 12% of its siblings
    b.add(b.tail(T) + "T" + b.rnd(900), 500);            // the real continuation
    for (const std::string& j : {j2, j3, j4}) {
        b.add(j + b.rnd(900), 500);
        b.add(b.rnd(900) + "C" + j, 500);
    }
    b.linkAll();
    UnitigGraph plain = b.g, rel = b.g;
    expect(sgf::broken(plain).empty(), "4: fixture valid: " + sgf::broken(plain));
    QueuedPassStats st;
    expect(plain.removeErroneousConnectionsOrdered(10.0, 10.0, 500, 0.0, &st) == 1 && !sgf::contains(plain, lowMid) &&
               sgf::contains(plain, relMid),
           "4: without the ratio only the connector below the bound goes");
    expect(st.candidates == 1, "4: without the ratio only it is queued");
    const size_t dead = rel.totalDeadEnds();
    expect(rel.removeErroneousConnectionsOrdered(10.0, 10.0, 500, 0.1, &st) == 2, "4: ratio 0.1 also removes the 30x connector beside 500x");
    expect(!sgf::contains(rel, lowMid) && !sgf::contains(rel, relMid) && sgf::contains(rel, keepMid),
           "4: the 60x connector (12% of its siblings) stays");
    expect(st.leftQueued == 0, "4: with the ratio the queue is run out");
    expect(rel.totalDeadEnds() == dead && sgf::broken(rel).empty(), "4: valid, no dead end created");
}

void gateOnEveryLink() {
    // u hangs on a1 and a2 at its start. a1 has a second exit s; a2 has none (not a complete
    // block: such a graph comes from gap closing or by hand, never from build()).
    sgf::Builder b(kK, 53);
    const std::string j = b.rnd(b.K1), j2 = b.rnd(b.K1);
    const uint32_t a1 = b.add(b.rnd(500) + "A" + j, 40);
    const uint32_t a2 = b.add(b.rnd(500) + "C" + j, 40);
    const uint32_t u = b.add(j + "A" + b.rnd(40) + "A" + j2, 3);
    const uint32_t s = b.add(j + "C" + b.rnd(500), 40);
    const uint32_t z = b.add(j2 + b.rnd(500), 40);
    const uint32_t p = b.add(b.rnd(500) + "C" + j2, 40);
    b.link(a1, 1, u, 0);
    b.link(a2, 1, u, 0);
    b.link(a1, 1, s, 0);      // a2 -> s deliberately missing
    b.link(u, 1, z, 0);
    b.link(p, 1, z, 0);
    UnitigGraph release = b.g, ordered = b.g;
    expect(sgf::broken(release).empty(), "5: fixture valid: " + sgf::broken(release));
    const size_t dead = release.totalDeadEnds();
    release.removeErroneousConnections(10.0, 500);
    expect(release.nodes[u].deleted && release.totalDeadEnds() == dead + 1,
           "5 release: the first-link gate cuts u and strands a2");
    QueuedPassStats st;
    expect(ordered.removeErroneousConnectionsOrdered(10.0, 10.0, 500, 0.0, &st) == 0 && !ordered.nodes[u].deleted &&
               ordered.totalDeadEnds() == dead,
           "5 ordered: u stays, because a2 is attached through it alone");
    (void)a2; (void)s; (void)z; (void)p;
}

void atTheBound() {
    Fork f = fork(8, 3);
    UnitigGraph release = f.b.g;
    Fork f2 = fork(8, 3);
    expect(release.removeErroneousConnections(3.0, 500) == 0, "6 release: cov 3 is not < 3");
    expect(f2.b.g.removeErroneousConnectionsOrdered(3.0, 10.0, 500) == 1 && !sgf::contains(f2.b.g, f2.xMid),
           "6 ordered: cov 3 is <= 3");
    Fork f3 = fork(8, 3);
    expect(f3.b.g.removeErroneousConnectionsOrdered(10.0, 10.0, 60) == 0,
           "6: a connector longer than maxLen is never a candidate");
}

void tiesByUnitigId() {
    // g and x at the same coverage: the lower id (g, node 1) is taken first, and x is then
    // protected. Which of two equals goes is arbitrary; that it is the same one in every run
    // is not.
    Fork f = fork(3, 3);
    expect(f.b.g.removeErroneousConnectionsOrdered(10.0, 10.0, 500) == 1 && !sgf::contains(f.b.g, f.gMid) &&
               sgf::contains(f.b.g, f.xMid),
           "7: equal coverage: the lower unitig id is removed first");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    portSpecCase();
    boundTooLow();
    viaSimplify();
    withRelativeRatio();
    gateOnEveryLink();
    atTheBound();
    tiesByUnitigId();
    return sgf::finish("test_spades_ec_order");
}
