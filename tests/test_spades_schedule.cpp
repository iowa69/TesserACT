// v1.8 PORT 5.5: TESSERACT_SPADES_SCHEDULE (the port specification; the round loop of
// UnitigGraph::simplifyRun, src/graph.cpp).
//
// SPAdes' schedule: ten iterations of tips, bubbles, connections that all run whatever they
// remove, the connection bound at i/10 of its full value and the tip and bubble rules at full
// strength from the first; then the same iteration at the full bound until one removes
// nothing, ten more at most. The release loop ramps every rule from 0.4 and stops at the first
// quiet round, wherever the ramp then stands.
//
//   1. the port specification's case: a connection that only becomes removable at iteration 9 while
//      iterations 2-8 remove nothing. With the flag it is removed; without it the loop ends at
//      the first quiet round and the connection stays.
//   2. All ten ramped iterations run on a graph with nothing to remove, plus the one quiet
//      iteration that ends the loop: 11 rounds, against 1.
//   3. Tips are not ramped: a tip at 0.6 x its sibling is clipped in iteration 1 under the
//      flag; the release ramp (0.4) leaves it and stops.
//   4. At most ten more: nested tips that need one iteration per level stop at 20.
//   5. maxRounds is not consulted under the flag.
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

struct Result {
    bool valid = false;
    std::vector<SimplifyRoundStats> rounds;
    size_t live = 0, deadBefore = 0, deadAfter = 0;
    bool has = false;       // the sequence the case watches is still in the graph
};

// T forks into Y and a connector c (4.2x); c ends beside a second trunk. Y forks into Y2 and a
// 2x tip. Peak 40: the full connection bound is 4.8, so c is below 4.8 x i/10 from i = 9.
Result lateConnector(int maxRounds = 12) {
    sgf::Builder b(kK, 81);
    const std::string T = b.rnd(1000), j2 = b.rnd(b.K1), cMid = b.rnd(40);
    const std::string Y = b.tail(T) + "A" + b.rnd(900);
    b.add(T, 40);
    b.add(b.tail(T) + "C" + cMid + "A" + j2, 4.2);
    b.add(Y, 40);
    b.add(j2 + b.rnd(900), 40);
    b.add(b.rnd(900) + "C" + j2, 40);
    b.add(b.tail(Y) + "A" + b.rnd(900), 40);
    b.add(b.tail(Y) + "C" + b.rnd(9), 2);
    b.linkAll();
    Result r;
    if (!sgf::broken(b.g).empty()) return r;
    r.deadBefore = b.g.totalDeadEnds();
    b.g.simplify(40.0, 100, false, 0.35, maxRounds, &r.rounds, 0.0);
    r.valid = sgf::broken(b.g).empty();
    r.live = sgf::live(b.g);
    r.has = sgf::contains(b.g, cMid);
    r.deadAfter = b.g.totalDeadEnds();
    return r;
}

size_t removals(const SimplifyRoundStats& s) {
    return s.tipsRemoved + s.bubblesPopped + s.chimerasRemoved + s.isolatedRemoved + s.lowDepthRemoved;
}

void portSpecCase() {
    testenv::clearTesseractEnv();
    const Result off = lateConnector();
    expect(off.valid && off.has, "1: flag off, the connection survives");
    expect(off.rounds.size() == 2 && off.rounds[0].tipsRemoved == 1 && removals(off.rounds[1]) == 0,
           "1: flag off, the loop ends at the first quiet round (round 2), got " + std::to_string(off.rounds.size()));
    setenv("TESSERACT_SPADES_SCHEDULE", "0", 1);
    const Result zero = lateConnector();
    expect(zero.valid && zero.has && zero.rounds.size() == 2, "1: flag 0 is the release loop");

    setenv("TESSERACT_SPADES_SCHEDULE", "1", 1);
    const Result on = lateConnector();
    expect(on.valid && !on.has, "1: with the flag the connection is removed");
    expect(on.rounds.size() == 11, "1: ten ramped iterations and one quiet one, got " + std::to_string(on.rounds.size()));
    bool quiet = on.rounds.size() == 11;
    for (size_t i = 1; quiet && i <= 7; ++i) quiet = removals(on.rounds[i]) == 0;
    expect(quiet, "1: iterations 2-8 remove nothing, and the loop goes on");
    expect(on.rounds.size() == 11 && on.rounds[0].tipsRemoved == 1 && on.rounds[0].chimerasRemoved == 0,
           "1: iteration 1 clips the tip and leaves the connection (bound 0.48)");
    expect(on.rounds.size() == 11 && on.rounds[8].chimerasRemoved == 1,
           "1: the connection goes at iteration 9 (4.2 < 4.8 x 9/10)");
    expect(on.rounds.size() == 11 && removals(on.rounds[9]) == 0 && removals(on.rounds[10]) == 0,
           "1: iterations 10 and 11 are quiet; 11 ends the loop");
    expect(on.deadAfter <= on.deadBefore, "1: no dead end created");

    // The ordered connection pass (5.1) is given the same ramped bound.
    setenv("TESSERACT_SPADES_EC_ORDER", "1", 1);
    const Result ordered = lateConnector();
    expect(ordered.valid && !ordered.has && ordered.rounds.size() == 11 && ordered.rounds[8].chimerasRemoved == 1,
           "1: with TESSERACT_SPADES_EC_ORDER as well the connection still goes at iteration 9");
    bool quietOrdered = ordered.rounds.size() == 11;
    for (size_t i = 1; quietOrdered && i <= 7; ++i) quietOrdered = removals(ordered.rounds[i]) == 0;
    expect(quietOrdered, "1: and iterations 2-8 still remove nothing");
    testenv::clearTesseractEnv();
}

Result nothingToRemove() {
    sgf::Builder b(kK, 82);
    const std::string T = b.rnd(800);
    b.add(T, 40);
    b.add(b.tail(T) + "A" + b.rnd(800), 40);
    b.add(b.tail(T) + "C" + b.rnd(800), 38);
    b.linkAll();
    Result r;
    b.g.simplify(40.0, 100, false, 0.35, 12, &r.rounds, 0.0);
    r.valid = sgf::broken(b.g).empty();
    r.live = sgf::live(b.g);
    return r;
}

void allTenRun() {
    testenv::clearTesseractEnv();
    const Result off = nothingToRemove();
    expect(off.valid && off.rounds.size() == 1 && off.live == 3, "2: flag off, one quiet round");
    setenv("TESSERACT_SPADES_SCHEDULE", "1", 1);
    const Result on = nothingToRemove();
    expect(on.valid && on.rounds.size() == 11 && on.live == 3,
           "2: with the flag all ten iterations run and the eleventh ends the loop, got " + std::to_string(on.rounds.size()));
    bool numbered = on.rounds.size() == 11;
    for (size_t i = 0; numbered && i < on.rounds.size(); ++i) numbered = on.rounds[i].round == static_cast<int>(i) + 1;
    expect(numbered, "2: rounds are numbered 1..11");
    testenv::clearTesseractEnv();
}

// X forks into Y (40x) and a 50-base tip at `covTip`.
Result plainTip(double covTip) {
    sgf::Builder b(kK, 83);
    const std::string X = b.rnd(800);
    const std::string tip = b.tail(X) + "C" + b.rnd(29);
    b.add(X, 40);
    b.add(b.tail(X) + "A" + b.rnd(800), 40);
    b.add(tip, covTip);
    b.linkAll();
    Result r;
    b.g.simplify(40.0, 100, false, 0.35, 12, &r.rounds, 0.0);
    r.valid = sgf::broken(b.g).empty();
    r.live = sgf::live(b.g);
    r.has = sgf::contains(b.g, tip);
    return r;
}

void tipsNotRamped() {
    testenv::clearTesseractEnv();
    // 24x beside 40x: 24 < ratio x 41 needs ratio > 0.585. Release round 1 has 0.4.
    const Result off = plainTip(24);
    expect(off.valid && off.has && off.rounds.size() == 1, "3: flag off, ramp 0.4 keeps the tip and the loop stops");
    setenv("TESSERACT_SPADES_SCHEDULE", "1", 1);
    const Result on = plainTip(24);
    expect(on.valid && !on.has && on.rounds.size() == 11 && on.rounds[0].tipsRemoved == 1,
           "3: with the flag the tip rule is at full strength in iteration 1");
    const Result strong = plainTip(45);
    expect(strong.valid && strong.has, "3: a tip above its sibling (45 >= 41) is kept at full strength too");
    testenv::clearTesseractEnv();
}

// Nested tips, one level clipped per round (sgf::addNestedTips).
Result nestedLevels(int levels) {
    sgf::Builder b(kK, 84);
    sgf::addNestedTips(b, levels);
    Result r;
    if (!sgf::broken(b.g).empty()) return r;
    b.g.simplify(40.0, 100, false, 0.35, 12, &r.rounds, 0.0);
    r.valid = sgf::broken(b.g).empty();
    r.live = sgf::live(b.g);
    return r;
}

void atMostTenMore() {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_SPADES_SCHEDULE", "1", 1);
    const Result deep = nestedLevels(25);
    expect(deep.valid, "4: fixture valid before and after");
    expect(deep.rounds.size() == 20, "4: the loop stops at 20 iterations, got " + std::to_string(deep.rounds.size()));
    bool onePerRound = deep.rounds.size() == 20;
    for (size_t i = 0; onePerRound && i < 20; ++i) onePerRound = deep.rounds[i].tipsRemoved == 1;
    expect(onePerRound, "4: one level clipped per iteration, all twenty of them");
    // 20 levels gone: X, Y, a1..a5, b1..b5 and the merged tail are left.
    expect(deep.live == 13, "4: five levels left, got " + std::to_string(deep.live) + " unitigs");
    const Result shallow = nestedLevels(12);
    expect(shallow.valid && shallow.rounds.size() == 14,
           "4: 12 levels: 12 iterations of clipping, the trunk's own tip at 13, quiet at 14, got " +
               std::to_string(shallow.rounds.size()));
    testenv::clearTesseractEnv();
}

void maxRoundsIgnored() {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_SPADES_SCHEDULE", "1", 1);
    const Result three = lateConnector(3);
    expect(three.valid && !three.has && three.rounds.size() == 11, "5: maxRounds = 3 is not consulted under the flag");
    testenv::clearTesseractEnv();
    const Result off = lateConnector(3);
    expect(off.valid && off.has && off.rounds.size() == 2, "5: flag off, maxRounds = 3 still bounds the release loop");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    portSpecCase();
    allTenRun();
    tipsNotRamped();
    atMostTenMore();
    maxRoundsIgnored();
    return sgf::finish("test_spades_schedule");
}
