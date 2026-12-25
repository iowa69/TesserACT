// v1.8 PORT 5.6 and 5.7: TESSERACT_SPADES_ISOLATED_FINAL and TESSERACT_SPADES_CLEANUP
// (the port specification; UnitigGraph::removeIsolatedFinal and
// UnitigGraph::simplifyAfterGapClose, src/graph_spades.cpp; called from Assembler::iterate
// right after the gap closer).
//
// 5.6 ISOLATED_FINAL. The per-round removeIsolated (isolated, short and below a quarter of the
// peak) is dropped; after gap closing every isolated unitig of at most max(RL, 150) k-mers
// goes, whatever its coverage.
//   1. removeIsolatedFinal: 300 and 301 k-mers at 200x removed, 302 kept (RL 301); the floor
//      of 150 k-mers when reads are shorter; a linked unitig is never touched.
//   2. An isolated low-coverage unitig is deleted by the rounds today; with the flag it
//      survives them, the gap closer bridges it into its two neighbours, and it is kept.
//   3. simplifyAfterGapClose applies it once at the end; RL + 1 k-mers kept; flag off: no-op.
//
// 5.7 CLEANUP. Tips and bubbles again on the graph the gap closer left: two full passes
// always, then until one removes nothing, ten at most; no connection removal.
//   4. the port specification's case: the gap closer bridges two dead ends so that the bridged path runs
//      parallel to a weaker unitig; the pass removes the weaker one. Flag off: nothing runs.
//   5. Two passes on a graph with nothing to remove; ten at most.
//   6. No connection, isolated or locally-weak removal in the pass.
//   7. Both flags: cleanup first, then the isolated rule, on what the cleanup left.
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

void finalRule() {
    {
        sgf::Builder b(kK, 91);
        const std::string s300 = b.rnd(300 + b.K1), s301 = b.rnd(301 + b.K1), s302 = b.rnd(302 + b.K1);
        b.add(s300, 200);
        b.add(s301, 200);
        b.add(s302, 200);
        // A short unitig that is linked, and its two neighbours.
        const std::string mid = b.rnd(40);
        b.add(b.rnd(400) + mid.substr(0, b.K1), 3);
        b.add(mid, 3);
        b.add(mid.substr(mid.size() - b.K1) + b.rnd(400), 3);
        b.linkAll();
        UnitigGraph& g = b.g;
        expect(sgf::broken(g).empty(), "1: fixture valid: " + sgf::broken(g));
        expect(g.removeIsolatedFinal(301) == 2, "1: RL 301: the 300- and the 301-k-mer unitigs are removed");
        expect(sgf::find(g, s300) < 0 && sgf::find(g, s301) < 0 && sgf::find(g, s302) >= 0,
               "1: 302 k-mers (RL + 1) is kept, at any coverage");
        expect(sgf::contains(g, mid) && sgf::live(g) == 4 && g.nodes.size() == 4,
               "1: a linked unitig is not isolated, however short and thin; deleted ones are dropped");
        expect(sgf::broken(g).empty(), "1: valid afterwards");
    }
    {
        sgf::Builder b(kK, 92);
        const std::string s150 = b.rnd(150 + b.K1), s151 = b.rnd(151 + b.K1);
        b.add(s150, 2);
        b.add(s151, 2);
        UnitigGraph& g = b.g;
        expect(g.removeIsolatedFinal(100) == 1 && sgf::find(g, s150) < 0 && sgf::find(g, s151) >= 0,
               "1: RL 100: the bound is max(RL, 150) k-mers; 150 removed, 151 kept");
        expect(g.removeIsolatedFinal(100) == 0, "1: a second call removes nothing");
    }
}

// A (1000 bases, 40x), a short thin piece I (60 bases, 2x) and B (1000 bases, 40x) are three
// stretches of one sequence; A and I overlap by 15 bases and I and B by 14, so nothing links
// them (k - 1 = 20) and the gap closer can bridge both gaps.
struct Dropout {
    sgf::Builder b{kK, 93};
    std::string full, piece;
    explicit Dropout(double pieceCov) {
        full = b.rnd(2100);
        piece = full.substr(985, 60);
        b.add(full.substr(0, 1000), 40);
        b.add(piece, pieceCov);   // graph-1: 2 is error-level (below max(3, 0.1 x 40)); 6 is plausible
        b.add(full.substr(1031), 40);
        b.linkAll();
    }
};

struct Flow {
    bool valid = false, pieceAfterRounds = false, pieceAtEnd = false, oneContig = false;
    size_t bridged = 0, liveAtEnd = 0;
    PostGapCloseStats post;
};

// simplify -> gap close -> compact -> simplifyAfterGapClose, as Assembler::iterate runs them.
Flow dropoutFlow(double pieceCov = 2.0) {
    Dropout f(pieceCov);
    UnitigGraph& g = f.b.g;
    Flow r;
    if (!sgf::broken(g).empty() || g.totalDeadEnds() != 6) return r;
    g.simplify(40.0, 100, false, 0.35, 12, nullptr, 0.0);
    r.pieceAfterRounds = sgf::find(g, f.piece) >= 0;
    r.bridged = g.closeGapsByOverlap(10, nullptr);
    if (r.bridged) g.compact();
    r.post = g.simplifyAfterGapClose(40.0, 100, false);
    r.valid = sgf::broken(g).empty();
    r.pieceAtEnd = sgf::contains(g, f.piece);
    r.oneContig = sgf::find(g, f.full) >= 0;
    r.liveAtEnd = sgf::live(g);
    return r;
}

void survivesToBeBridged() {
    testenv::clearTesseractEnv();
    const Flow off = dropoutFlow();
    expect(off.valid && !off.pieceAfterRounds, "2: flag off, the rounds delete the thin isolated piece");
    expect(off.bridged == 0 && off.liveAtEnd == 2 && !off.oneContig && !off.post.ran,
           "2: flag off, the gap closer has nothing to bridge with: two contigs");
    setenv("TESSERACT_SPADES_ISOLATED_FINAL", "0", 1);
    const Flow zero = dropoutFlow();
    expect(zero.valid && !zero.pieceAfterRounds && zero.liveAtEnd == 2 && !zero.post.ran, "2: flag 0 is the release path");
    setenv("TESSERACT_SPADES_ISOLATED_FINAL", "1", 1);
    const Flow err = dropoutFlow(2.0);
    expect(err.valid && !err.pieceAfterRounds && err.bridged == 0 && err.liveAtEnd == 2,
           "2: graph-1: with the flag an error-level (2x) piece still goes in the rounds, and is never bridged");
    const Flow on = dropoutFlow(6.0);
    expect(on.valid && on.pieceAfterRounds, "2: with the flag a plausible-depth piece survives the rounds");
    expect(on.bridged == 2, "2: the gap closer bridges it to both neighbours, got " + std::to_string(on.bridged));
    expect(on.post.ran && on.post.isolatedRemoved == 0 && on.pieceAtEnd && on.oneContig && on.liveAtEnd == 1,
           "2: bridged, it is kept: one contig spelling the whole sequence");
    testenv::clearTesseractEnv();
}

void appliedOnceAtTheEnd() {
    auto run = [](double thinCov, int readLength, bool& has300, bool& has302, bool& hasThin, PostGapCloseStats& post) {
        sgf::Builder b(kK, 94);
        const std::string s300 = b.rnd(300 + b.K1), s302 = b.rnd(302 + b.K1), thin = b.rnd(60);
        b.add(s300, 200);
        b.add(s302, 200);
        b.add(thin, thinCov);
        b.add(b.rnd(3000), 40);
        UnitigGraph& g = b.g;
        g.simplify(40.0, readLength, false, 0.35, 12, nullptr, 0.0);
        const bool thinAfterRounds = sgf::find(g, thin) >= 0;
        post = g.simplifyAfterGapClose(40.0, readLength, false);
        has300 = sgf::find(g, s300) >= 0;
        has302 = sgf::find(g, s302) >= 0;
        hasThin = thinAfterRounds;
        return sgf::broken(g).empty() ? sgf::live(g) : static_cast<size_t>(0);
    };
    testenv::clearTesseractEnv();
    bool h300 = false, h302 = false, thin = false;
    PostGapCloseStats post;
    size_t live = run(2.0, 301, h300, h302, thin, post);
    expect(live == 3 && h300 && h302 && !thin && !post.ran,
           "3: flag off: the 200x unitigs stay, the thin one goes in the rounds, nothing runs after gap closing");
    setenv("TESSERACT_SPADES_ISOLATED_FINAL", "1", 1);
    live = run(6.0, 301, h300, h302, thin, post);
    expect(thin, "3: with the flag no isolated unitig is removed in the rounds");
    expect(post.ran && post.isolatedRemoved == 2 && post.cleanupPasses == 0,
           "3: the final rule removes two (300 k-mers at 200x, and the thin one); no cleanup pass ran");
    expect(live == 2 && !h300 && h302, "3: 300 k-mers at 200x removed, RL + 1 = 302 k-mers kept");
    live = run(2.0, 301, h300, h302, thin, post);
    expect(!thin && post.isolatedRemoved == 1 && live == 2,
           "3: graph-1: a 2x island goes in the rounds; the final rule removes only the 300-k-mer one");
    testenv::clearTesseractEnv();
}

// X forks into P1 and W; P2 and W run into Z. P1 and P2 are the two halves of the strong arm
// of a one-base bubble, with a 13-base stretch of it missing from the graph between them; they
// overlap by 15 bases. W is the weak arm, whole.
struct BrokenArm {
    sgf::Builder b{kK, 95};
    std::string strong, weak;
    BrokenArm() {
        const std::string X = b.rnd(800), j2 = b.rnd(b.K1);
        strong = b.tail(X) + "A" + j2;                   // 41 bases
        weak = b.tail(X) + "C" + j2;
        b.add(X, 50);
        b.add(strong.substr(0, 28), 40);                 // P1: dead at its far end
        b.add(strong.substr(13), 40);                    // P2: dead at its near end
        b.add(weak, 10);
        b.add(j2 + b.rnd(800), 50);
        b.linkAll();
    }
};

void bridgedPathBeatsWeakParallel() {
    auto run = [](PostGapCloseStats& post, bool& hasWeak, bool& hasStrong, size_t& live, size_t& dead) {
        BrokenArm f;
        UnitigGraph& g = f.b.g;
        if (!sgf::broken(g).empty() || g.totalDeadEnds() != 4) return false;
        const size_t bridged = g.closeGapsByOverlap(10, nullptr);
        if (bridged) g.compact();
        if (bridged != 1 || sgf::find(g, f.strong) < 0 || sgf::live(g) != 4) return false;
        post = g.simplifyAfterGapClose(40.0, 100, false);
        hasWeak = sgf::contains(g, f.weak);
        hasStrong = sgf::contains(g, f.strong);
        live = sgf::live(g);
        dead = g.totalDeadEnds();
        return sgf::broken(g).empty();
    };
    testenv::clearTesseractEnv();
    PostGapCloseStats post;
    bool weak = false, strong = false;
    size_t live = 0, dead = 0;
    expect(run(post, weak, strong, live, dead), "4: the gap closer bridges P1 and P2 into the strong arm");
    expect(!post.ran && weak && strong && live == 4, "4: flag off: nothing runs, the weak arm stays");
    setenv("TESSERACT_SPADES_CLEANUP", "0", 1);
    expect(run(post, weak, strong, live, dead) && !post.ran && weak && live == 4, "4: flag 0 is the release path");
    setenv("TESSERACT_SPADES_CLEANUP", "1", 1);
    expect(run(post, weak, strong, live, dead), "4: valid after the cleanup pass");
    expect(post.ran && post.bubblesPopped == 1 && !weak && strong,
           "4: TESSERACT_SPADES_CLEANUP=1: the weaker parallel unitig is removed");
    expect(post.cleanupPasses == 2, "4: two passes: one that pops, one that finds nothing, got " +
                                        std::to_string(post.cleanupPasses));
    expect(live == 1 && dead == 2 && post.merged == 2, "4: what is left is one unitig through the strong arm");
    expect(post.isolatedRemoved == 0, "4: the isolated rule belongs to the other flag");
    testenv::clearTesseractEnv();
}

void passCount() {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_SPADES_CLEANUP", "1", 1);
    {   // nothing to remove: two passes all the same
        sgf::Builder b(kK, 96);
        const std::string T = b.rnd(800);
        b.add(T, 40);
        b.add(b.tail(T) + "A" + b.rnd(800), 40);
        b.add(b.tail(T) + "C" + b.rnd(800), 38);
        b.linkAll();
        const auto before = sgf::snapshot(b.g);
        const PostGapCloseStats post = b.g.simplifyAfterGapClose(40.0, 100, false);
        expect(post.ran && post.cleanupPasses == 2 && post.tipsRemoved + post.bubblesPopped == 0 &&
                   sgf::snapshot(b.g) == before,
               "5: two forced passes on a graph with nothing to remove; the graph is unchanged");
    }
    {   // one level of nested tips per pass: stops at ten
        sgf::Builder b(kK, 84);
        sgf::addNestedTips(b, 25);
        const PostGapCloseStats post = b.g.simplifyAfterGapClose(40.0, 100, false);
        expect(sgf::broken(b.g).empty(), "5: nested tips valid after the pass");
        expect(post.cleanupPasses == 10 && post.tipsRemoved == 10,
               "5: ten passes at most, got " + std::to_string(post.cleanupPasses) + " passes, " +
                   std::to_string(post.tipsRemoved) + " tips");
    }
    {   // three levels: three passes of clipping, the chain's own tip at four, quiet at five
        sgf::Builder b(kK, 84);
        sgf::addNestedTips(b, 3);
        const PostGapCloseStats post = b.g.simplifyAfterGapClose(40.0, 100, false);
        expect(post.cleanupPasses == 5 && post.tipsRemoved == 4 && sgf::live(b.g) == 1,
               "5: until a pass removes nothing, got " + std::to_string(post.cleanupPasses));
    }
    testenv::clearTesseractEnv();
}

void tipsAndBubblesOnly() {
    testenv::clearTesseractEnv();
    // A 3x connector between two two-trunk junctions (peak 100), a thin isolated unitig, and a
    // locally weak unitig: simplify() removes all three, the cleanup pass none of them.
    auto build = [](sgf::Builder& b, std::string& cMid, std::string& iso, std::string& weakMid) {
        const std::string T = b.rnd(1000), j2 = b.rnd(b.K1);
        cMid = b.rnd(40);
        b.add(T, 100);
        b.add(b.tail(T) + "C" + cMid + "A" + j2, 3);
        b.add(b.tail(T) + "A" + b.rnd(900), 100);
        b.add(j2 + b.rnd(900), 100);
        b.add(b.rnd(900) + "C" + j2, 100);
        iso = b.rnd(60);
        b.add(iso, 2);
        // Two unitigs into `weak` and two out of it: not a connection (it has no sibling), and
        // a fiftieth of its neighbours.
        const std::string jl = b.rnd(b.K1), jr = b.rnd(b.K1);
        weakMid = b.rnd(300);
        b.add(b.rnd(600) + "A" + jl, 100);
        b.add(b.rnd(600) + "C" + jl, 100);
        b.add(jl + weakMid + jr, 2);
        b.add(jr + "A" + b.rnd(600), 100);
        b.add(jr + "C" + b.rnd(600), 100);
        b.linkAll();
    };
    std::string cMid, iso, weakMid;
    {
        sgf::Builder b(kK, 97);
        build(b, cMid, iso, weakMid);
        expect(sgf::broken(b.g).empty(), "6: fixture valid: " + sgf::broken(b.g));
        b.g.simplify(100.0, 100, false, 0.35, 12, nullptr, 0.0);
        expect(!sgf::contains(b.g, cMid) && !sgf::contains(b.g, iso) && !sgf::contains(b.g, weakMid),
               "6: simplify() removes the connector, the isolated unitig and the locally weak one");
    }
    setenv("TESSERACT_SPADES_CLEANUP", "1", 1);
    {
        sgf::Builder b(kK, 97);
        build(b, cMid, iso, weakMid);
        const auto before = sgf::snapshot(b.g);
        const PostGapCloseStats post = b.g.simplifyAfterGapClose(100.0, 100, false);
        expect(post.ran && post.cleanupPasses == 2, "6: the cleanup pass ran");
        expect(sgf::contains(b.g, cMid), "6: no connection removal after gap closing");
        expect(sgf::contains(b.g, iso), "6: no isolated removal in the cleanup pass");
        expect(sgf::contains(b.g, weakMid), "6: no locally-weak removal in the cleanup pass");
        expect(sgf::snapshot(b.g) == before, "6: the graph is unchanged");
    }
    testenv::clearTesseractEnv();
}

void bothFlags() {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_SPADES_CLEANUP", "1", 1);
    setenv("TESSERACT_SPADES_ISOLATED_FINAL", "1", 1);
    // A 100-base trunk with a tip and its continuation Y (60 bases): the cleanup clips the tip,
    // trunk and Y merge into one isolated unitig of 140 bases = 120 k-mers, and the isolated
    // rule, which runs second, removes it. Beside it a long contig that stays.
    sgf::Builder b(kK, 98);
    const std::string X = b.rnd(100), keep = b.rnd(2000);
    b.add(X, 40);
    b.add(b.tail(X) + "A" + b.rnd(39), 40);
    b.add(b.tail(X) + "C" + b.rnd(9), 3);
    b.add(keep, 40);
    b.linkAll();
    const PostGapCloseStats post = b.g.simplifyAfterGapClose(40.0, 100, false);
    expect(post.ran && post.tipsRemoved == 1 && post.cleanupPasses == 2, "7: the cleanup clips the tip");
    expect(post.isolatedRemoved == 1 && sgf::live(b.g) == 1 && sgf::find(b.g, keep) >= 0,
           "7: the isolated rule then judges what the cleanup left: the merged 120-k-mer unitig goes");
    expect(sgf::broken(b.g).empty(), "7: valid");
    testenv::clearTesseractEnv();
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    finalRule();
    survivesToBeBridged();
    appliedOnceAtTheEnd();
    bridgedPathBeatsWeakParallel();
    passCount();
    tipsAndBubblesOnly();
    bothFlags();
    return sgf::finish("test_spades_post_gapclose");
}
