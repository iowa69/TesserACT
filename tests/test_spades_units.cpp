// v1.8 PORT 5.8: TESSERACT_SPADES_UNITS (the port specification section 3 and 5.8;
// UnitigGraph::spadesLengthBound, src/graph_spades.cpp, and the bounds in
// UnitigGraph::simplifyRun, src/graph.cpp).
//
// SPAdes measures a length in k-mers and its K is TesserACT's k - 1; it takes RL/2 as an
// integer and rounds the scaled bound half up. With the flag the tip, connection and isolated
// length bounds of simplify() are SPAdes' bounds: bound in k-mers + (k - 1) bases.
//
//   1. spadesLengthBound: k = 99, RL = 151 gives 263 (not 264); the values of the port specification
//      section 3 at k = 127, RL = 301 (441, 1260, connection 1259).
//   2. A tip of exactly the bound in k-mers is clipped and one more is not (k = 21, RL = 100:
//      100 k-mers = 120 bases; and k = 99, RL = 151: 263 k-mers = 361 bases). Without the flag
//      the bound is read in bases and the same tip survives.
//   3. The same for the long-tip (absolute) bound: 200 k-mers at k = 21, RL = 100.
//   4. Connections: 2 x bound(5) - 1 k-mers.
//   5. Isolated unitigs follow the tip bound.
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

void bounds() {
    expect(UnitigGraph::spadesLengthBound(99, 151, 3.5) == 263,
           "1: k = 99, RL = 151: min(98, 75) x 3.5 = 262.5 rounds to 263, got " +
               std::to_string(UnitigGraph::spadesLengthBound(99, 151, 3.5)));
    expect(UnitigGraph::spadesLengthBound(127, 301, 3.5) == 441, "1: k = 127, RL = 301: short tips 441 k-mers");
    expect(UnitigGraph::spadesLengthBound(127, 301, 10.0) == 1260, "1: k = 127, RL = 301: long tips 1260 k-mers");
    expect(2 * UnitigGraph::spadesLengthBound(127, 301, 5.0) - 1 == 1259, "1: k = 127, RL = 301: connections 1259 k-mers");
    expect(UnitigGraph::spadesLengthBound(21, 100, 3.5) == 100 && UnitigGraph::spadesLengthBound(21, 100, 10.0) == 200,
           "1: k = 21, RL = 100: the read length is the floor (100), long tips 200");
    expect(UnitigGraph::spadesLengthBound(55, 150, 3.5) == 189 && UnitigGraph::spadesLengthBound(55, 150, 5.0) == 270,
           "1: k = 55, RL = 150: K = 54: 189 and 270");
    expect(UnitigGraph::spadesLengthBound(22, 50, 3.5) == 74, "1: 21 x 3.5 = 73.5 rounds half up to 74");
    expect(UnitigGraph::spadesLengthBound(77, 151, 3.5) == 263, "1: RL/2 is an integer: min(76, 75) = 75");
    expect(UnitigGraph::spadesLengthBound(127, 250, 3.5) == 438, "1: RL 250: min(126, 125) x 3.5 = 437.5 -> 438");
    expect(UnitigGraph::spadesLengthBound(21, 0, 3.5) == 0 && UnitigGraph::spadesLengthBound(1, 100, 3.5) == 100,
           "1: degenerate arguments do not wrap");
}

// X forks into Y (40x) and a dead-end tip of `tipBases` at `covTip`.
bool tipSurvives(int k, int readLength, size_t tipBases, double covTip) {
    sgf::Builder b(k, 101);
    const std::string X = b.rnd(1500);
    const std::string tip = b.tail(X) + "C" + b.rnd(tipBases - b.K1 - 1);
    b.add(X, 40);
    b.add(b.tail(X) + "A" + b.rnd(1500), 40);
    b.add(tip, covTip);
    b.linkAll();
    if (!sgf::broken(b.g).empty() || tip.size() != tipBases) {
        expect(false, "tip fixture is not valid");
        return true;
    }
    b.g.simplify(40.0, readLength, false, 0.35, 12, nullptr, 0.0);
    expect(sgf::broken(b.g).empty(), "tip fixture valid after simplify()");
    return sgf::contains(b.g, tip);
}

void tipBound() {
    testenv::clearTesseractEnv();
    // k = 21, RL = 100. Release: max(min(21, 50) x 3.5, 100) = 100 bases. SPAdes: 100 k-mers =
    // 120 bases. The tip is at 10x: above the absolute rule's coverage bound (4.8), so only
    // the relative rule and its length bound decide.
    expect(!tipSurvives(21, 100, 100, 10), "2: flag off: a tip of 100 bases is clipped");
    expect(tipSurvives(21, 100, 101, 10), "2: flag off: 101 bases is above the release bound");
    expect(tipSurvives(21, 100, 120, 10), "2: flag off: a tip of 100 k-mers (120 bases) survives");
    setenv("TESSERACT_SPADES_UNITS", "0", 1);
    expect(tipSurvives(21, 100, 120, 10), "2: flag 0 is the release bound");
    setenv("TESSERACT_SPADES_UNITS", "1", 1);
    expect(!tipSurvives(21, 100, 120, 10), "2: with the flag a tip of exactly 100 k-mers is clipped");
    expect(tipSurvives(21, 100, 121, 10), "2: and one of 101 k-mers is not");
    testenv::clearTesseractEnv();

    // k = 99, RL = 151. Release: min(99, 75.5) x 3.5 = 264.25 -> 264 bases = 166 k-mers.
    // SPAdes: 263 k-mers = 361 bases.
    expect(!tipSurvives(99, 151, 264, 10) && tipSurvives(99, 151, 265, 10), "2: k = 99 flag off: 264 bases clipped, 265 not");
    setenv("TESSERACT_SPADES_UNITS", "1", 1);
    expect(!tipSurvives(99, 151, 263 + 98, 10), "2: k = 99, RL = 151, flag on: 263 k-mers clipped");
    expect(tipSurvives(99, 151, 264 + 98, 10), "2: k = 99, RL = 151, flag on: 264 k-mers not (the bound is 263, not 264)");
    testenv::clearTesseractEnv();
}

void longTipBound() {
    testenv::clearTesseractEnv();
    // The absolute rule: coverage at most max(0.12 x 40, 3) x ramp = 1.92 in round 1, length
    // at most max(10 x min(k, RL/2), RL). Release at k = 21: 210 bases. SPAdes: 200 k-mers =
    // 220 bases. The tip is at 1.5x and longer than the short-tip bound, so the relative rule
    // does not apply to it.
    auto survives = [](size_t tipBases) {
        sgf::Builder b(21, 102);
        const std::string X = b.rnd(1500);
        const std::string tip = b.tail(X) + "C" + b.rnd(tipBases - b.K1 - 1);
        b.add(X, 40);
        b.add(b.tail(X) + "A" + b.rnd(1500), 40);
        b.add(tip, 1.5);
        b.linkAll();
        b.g.simplify(40.0, 100, false, 0.35, 1, nullptr, 0.0);
        return sgf::contains(b.g, tip);
    };
    expect(!survives(210) && survives(211), "3: flag off: long tips up to 210 bases");
    setenv("TESSERACT_SPADES_UNITS", "1", 1);
    expect(!survives(220), "3: with the flag a long tip of exactly 200 k-mers (220 bases) is clipped");
    expect(survives(221), "3: and one of 201 k-mers is not");
    testenv::clearTesseractEnv();
}

// T (100x) forks into a connector of `bases` at 3x and its real continuation; the connector
// ends beside a second trunk.
bool connectorSurvives(size_t bases) {
    sgf::Builder b(21, 103);
    const std::string T = b.rnd(1000), j2 = b.rnd(b.K1);
    const std::string mid = b.rnd(bases - 2 * b.K1 - 2);
    const std::string c = b.tail(T) + "C" + mid + "A" + j2;
    b.add(T, 100);
    b.add(c, 3);
    b.add(b.tail(T) + "A" + b.rnd(900), 100);
    b.add(j2 + b.rnd(900), 100);
    b.add(b.rnd(900) + "C" + j2, 100);
    b.linkAll();
    if (!sgf::broken(b.g).empty() || c.size() != bases) {
        expect(false, "connector fixture is not valid");
        return true;
    }
    b.g.simplify(100.0, 100, false, 0.35, 12, nullptr, 0.0);
    expect(sgf::broken(b.g).empty(), "connector fixture valid after simplify()");
    return sgf::contains(b.g, mid);
}

void connectionBound() {
    testenv::clearTesseractEnv();
    // removeLocallyWeak would take a 3x unitig between 100x neighbours whatever its length.
    setenv("TESSERACT_LOCAL_WEAK", "0", 1);
    // Release: 2 x max(5 x min(21, 50), 100) - 1 = 209 bases. SPAdes: 2 x 100 - 1 = 199
    // k-mers = 219 bases.
    expect(!connectorSurvives(209) && connectorSurvives(210), "4: flag off: connections up to 209 bases");
    expect(connectorSurvives(219), "4: flag off: 199 k-mers (219 bases) survives");
    setenv("TESSERACT_SPADES_UNITS", "1", 1);
    expect(!connectorSurvives(219), "4: with the flag a connection of exactly 199 k-mers is removed");
    expect(connectorSurvives(220), "4: and one of 200 k-mers is not");
    // The ordered pass takes the same bound.
    setenv("TESSERACT_SPADES_EC_ORDER", "1", 1);
    expect(!connectorSurvives(219) && connectorSurvives(220), "4: the same bound under TESSERACT_SPADES_EC_ORDER");
    testenv::clearTesseractEnv();
}

void isolatedBound() {
    testenv::clearTesseractEnv();
    auto survives = [](size_t bases) {
        sgf::Builder b(21, 104);
        const std::string iso = b.rnd(bases);
        b.add(iso, 2);
        b.add(b.rnd(3000), 40);
        b.g.simplify(40.0, 100, false, 0.35, 12, nullptr, 0.0);
        return sgf::find(b.g, iso) >= 0;
    };
    expect(!survives(100) && survives(101), "5: flag off: thin isolated unitigs up to 100 bases are removed");
    setenv("TESSERACT_SPADES_UNITS", "1", 1);
    expect(!survives(120) && survives(121), "5: with the flag up to 100 k-mers (120 bases)");
    testenv::clearTesseractEnv();
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    bounds();
    tipBound();
    longTipBound();
    connectionBound();
    isolatedBound();
    return sgf::finish("test_spades_units");
}
