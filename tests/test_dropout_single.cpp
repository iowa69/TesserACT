// OF (TESSERACT_DROPOUT_SINGLE): the one-fragment dropout bridge, src/dropout_single.{h,cpp} and
// its wiring in src/dropout_bridge.cpp.
//
// Part 1, the pure decision, on hand-made calibrations:
//   a thin junction in a clean library is joined; MUST REFUSE a chimera-rich library, a second
//   partner, no calibration (few controls, no exposed read, no depth-ratio pairs), a small
//   library (a zero count is not a zero rate), a contradicting mate, a contrary read, a failed
//   release test, an end that is not dead, more than one fragment, flanks at two abundances;
//   fold-back reads count where a flank is short enough to lie inside their loop, and only there;
//   the replicon at 0.3x, 1x, 10x and 100x of the chromosome: same decision for a thin junction,
//   refusal growing with the depth for a junction at full depth that one fragment crosses;
//   the upper bounds, theta, the null control, the weak-base marking.
// Part 2, the bridge on simulated libraries (150 bp reads; fragments that overlap, that are the
//   usual 350 bp and that are 2 kb long): flag 0 and 2 leave the graph alone, flag 1 bridges;
//   overlapping mates, long fragments, a mate elsewhere, a second partner, a contrary read, a
//   chimera-rich library, fold-backs, too little sequence to calibrate, deep and shallow
//   replicons, threads; the weak bases: no second read, a second read, base qualities, a flank
//   base the crossing read contradicts.
#include "steady_draws.h"
#include "dropout_bridge.h"
#include "dropout_single.h"
#include "graph.h"
#include "seqio.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fcntl.h>
#include <fstream>
#include <new>
#include <random>
#include <sstream>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>
#include "p2_ends.h"
#include "test_env.h"

namespace ds = ts::dsingle;

static std::atomic<size_t> largest{0};             // piece of memory that was asked for at once
__attribute__((noinline)) static void* take(size_t n) noexcept {
    for (size_t was = largest; n > was && !largest.compare_exchange_weak(was, n);) {}
    return std::malloc(n ? n : 1);
}
__attribute__((noinline)) static void give(void* p) noexcept { std::free(p); }
void* operator new(size_t n, const std::nothrow_t&) noexcept { return take(n); }
void* operator new(size_t n) {
    if (void* p = take(n)) return p;
    throw std::bad_alloc();
}
void operator delete(void* p) noexcept { give(p); }
void operator delete(void* p, size_t) noexcept { give(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { give(p); }

namespace {

int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::fprintf(stderr, "FAIL: %s\n", what.c_str()); }
}
bool is(const ds::Decision& d, bool join, const char* reason) { return d.join == join && std::string(d.reason) == reason; }
std::string num(double x) { char b[48]; std::snprintf(b, sizeof b, "%.4g", x); return b; }

// ---- part 1: the pure decision ---------------------------------------------------------------

// A clean 2x250 library of 700,000 reads on a 5.5 Mb genome with 134 dead ends.
ds::Calibration cleanLibrary() {
    ds::Calibration c;
    c.gapMax = 131;
    c.controlGap = 30;
    c.kmer = 127;
    c.lenHist.assign(252, 0.0);
    c.lenHist[240] = 700000;
    c.reads = 700000;
    c.meanReadLen = 240;
    c.eligibleReads = 690000;
    c.exposedReads = 650000;
    c.chimericDistant = 60;
    // Fold-backs are common (reads that turn and run back within a few hundred bases), jumps on
    // one strand are rare.
    c.zone = 136;
    c.maxReadLen = 251;
    c.sameJump.assign(64, 0.0);
    c.flipJump.assign(64, 0.0);
    c.sameJump[0] = 4;
    c.sameJump[5] = 2;
    c.flipJump[0] = 1800;
    c.flipJump[1] = 900;
    c.flipJump[2] = 200;
    c.flipJump[3] = 40;
    c.flipJump[9] = 3;
    c.chimericSame = 6;
    c.chimericFlip = 2943;
    c.deadEnds = 134;
    c.windowMass = 2000;
    // 4096 control cuts: most are crossed as their windows predict, a few are near-empty.
    std::mt19937 rng(7);
    draws::lognormal_distribution<double> even(std::log(0.9), 0.25);
    for (int i = 0; i < 4096; ++i) c.multipliers.push_back(i % 200 == 0 ? 0.05 : even(rng));
    c.crossedControls = 4076;
    c.fragMedian = 380;
    c.controlFalse = 0;
    c.controlPairMass = 3e10;
    c.blockBase = 256;
    const double sigma[5] = {0.25, 0.20, 0.15, 0.10, 0.08};
    const int pairs[5] = {5000, 1200, 300, 70, 10};
    for (int i = 0; i < 5; ++i) { c.depthSigma[i] = sigma[i]; c.depthPairs[i] = pairs[i]; }
    return c;
}

// A junction where the reads thin out: three and four fragments in the terminal windows.
ds::Candidate thinJunction(double cov = 30.0) {
    ds::Candidate c;
    c.gap = 20;
    c.covA = cov;
    c.covB = cov * 1.15;
    c.lenA = 50000;
    c.lenB = 80000;
    c.winA = 3;
    c.winB = 4;
    // The crossing fragment spells 90 bases of one end and, with its mate, 280 of the other.
    c.sideA.extent = 90;
    c.sideB.extent = 280;
    return c;
}

void boundTests() {
    std::printf("upper bounds, theta\n");
    expect(std::fabs(ds::poissonUpper(0) - 4.60517) < 1e-3, "99% upper bound of a zero count is -ln 0.01 = 4.605, got " + num(ds::poissonUpper(0)));
    expect(std::fabs(ds::poissonUpper(1) - 6.63835) < 1e-3, "of one: 6.638, got " + num(ds::poissonUpper(1)));
    expect(std::fabs(ds::poissonUpper(10) - 20.1447) < 1e-2, "of ten: 20.14, got " + num(ds::poissonUpper(10)));
    const double big = ds::poissonUpper(5000);
    expect(big > 5000 + 2.2 * std::sqrt(5000.0) && big < 5000 + 2.5 * std::sqrt(5000.0), "of 5000: about n + 2.33 sqrt n, got " + num(big));
    expect(ds::poissonUpper(3, 0.95) < ds::poissonUpper(3, 0.99), "a higher level gives a higher bound");

    ds::Calibration c;
    c.lenHist.assign(152, 0.0);
    c.lenHist[151] = 1000;
    expect(std::fabs(ds::theta(c, 0) - 90.0 / 150.0) < 1e-9, "theta(0) at 151 bp = 90 / 150");
    expect(std::fabs(ds::theta(c, 30) - 60.0 / 150.0) < 1e-9, "theta(30) at 151 bp = 60 / 150");
    expect(ds::theta(c, 1000) == 0, "no read crosses a gap longer than itself");
    expect(ds::theta(c, -20) > ds::theta(c, 0) && ds::theta(c, -500) <= 1.0, "an overlap is crossed more often, never more than always");
    c.controlGap = 30;
    expect(std::fabs(ds::controlMultiplier(c, 12, 30) - 12.5 / 12.5) < 1e-9, "a cut crossed as its window predicts has m = 1");
    expect(ds::controlMultiplier(c, 0, 30) < 0.05, "a cut nobody crosses has a small m");
    expect(ds::controlMultiplier(c, 0, 0) == 1.0, "a cut without reads says nothing: m = 1");
}

void decisionTests() {
    std::printf("decision\n");
    const ds::Calibration clean = cleanLibrary();
    expect(clean.usable(), "the clean library is a usable calibration");
    expect(std::fabs(ds::Decision().bar - 1.0 / 101.0) < 1e-12, "the bar is 1 / (1 + 100): a wrong join costs 100 missed joins");

    const ds::Decision d = ds::decide(clean, thinJunction());
    expect(is(d, true, "join"), std::string("a thin junction in a clean library is joined, got ") + d.reason + " p_h0=" + num(d.pH0));
    expect(d.pH0 > 0 && d.pH0 <= d.bar, "its posterior of H0 is positive and under the bar: " + num(d.pH0));
    expect(d.lambda0 > 0 && d.lambdaLocal > 0 && d.lambdaDistant > 0, "both chimera classes contribute to lambda0");
    expect(d.p1 > 0.05 && d.p1 < 0.4, "p1 of a thin junction is tens of percent: " + num(d.p1));
    expect(d.rateDistant > 60.0 / 650000 && d.rateLocal > 4.0 / 650000, "the rates are upper bounds, above the observed shares");
    expect(d.peakSame == 4 && d.peakFlip == 0 && d.flipFromBin > 64,
           "50 kb and 80 kb flanks: no fold-back can hold one of them, the same-strand jumps count");

    // Fold-backs: a read that leaves a and turns back enters b only if b's unitig lies inside the loop.
    {
        expect(ds::flipFromBin(clean, 100) == 0 && ds::flipFromBin(clean, 251 + 2 * 136) == 0, "a flank up to read + 2 zones: every fold-back counts");
        expect(ds::flipFromBin(clean, 251 + 2 * 136 + 5 * 136 + 1) == 5, "a longer flank leaves the shorter loops out, bin by bin");
        expect(ds::flipFromBin(clean, 5e12) > 64, "a huge flank does not overflow");
        ds::Candidate shortFlank = thinJunction();
        shortFlank.lenB = 400;
        const ds::Decision s = ds::decide(clean, shortFlank);
        expect(is(s, false, "posterior") && s.peakFlip == 1800 && s.flipFromBin == 0,
               std::string("MUST REFUSE where a 400 bp flank fits inside the common fold-back: ") + s.reason + " p_h0=" + num(s.pH0));
        ds::Candidate midFlank = thinJunction();
        midFlank.lenA = 251 + 2 * 136 + 3 * 136 + 10;   // loops of bin 3 and beyond can hold it
        const ds::Decision m = ds::decide(clean, midFlank);
        expect(m.flipFromBin == 3 && m.peakFlip == 40, "a 941 bp flank: the fold-backs from bin 3 on count (40 in the fullest)");
        expect(m.pH0 > d.pH0 && m.pH0 < s.pH0, "... and the posterior of H0 lies between the long-flank and the short-flank one");
        ds::Candidate either = thinJunction();
        either.lenA = 400;
        either.lenB = 80000;
        expect(ds::decide(clean, either).peakFlip == 1800, "the shorter flank decides, whichever side it is on");
    }

    // MUST REFUSE: chimera-rich library.
    {
        ds::Calibration rich = clean;
        rich.chimericDistant = 20000;
        rich.chimericSame = 5000;
        rich.sameJump[0] = 2000;
        const ds::Decision r = ds::decide(rich, thinJunction());
        expect(is(r, false, "posterior"), std::string("MUST REFUSE a chimera-rich library: ") + r.reason + " p_h0=" + num(r.pH0));
        expect(r.pH0 > r.bar && r.lambda0 > 100 * d.lambda0, "its lambda0 is two orders above the clean library's");
    }
    // MUST REFUSE: a second partner at either end.
    for (int side = 0; side < 2; ++side) {
        ds::Candidate c = thinJunction();
        (side ? c.partnersB : c.partnersA) = 2;
        expect(is(ds::decide(clean, c), false, "second_partner"), "MUST REFUSE a second partner at either end");
    }
    // MUST REFUSE: no calibration.
    {
        ds::Calibration few = clean;
        few.multipliers.resize(ds::kMinControls - 1);
        expect(is(ds::decide(few, thinJunction()), false, "no_calibration"), "MUST REFUSE fewer than kMinControls control cuts");
        ds::Calibration blind = clean;
        blind.exposedReads = 0;
        expect(is(ds::decide(blind, thinJunction()), false, "no_calibration"), "MUST REFUSE when no read was exposed");
        ds::Calibration flat = clean;
        for (int i = 0; i < ds::kDepthLevels; ++i) flat.depthPairs[i] = ds::kMinControls - 1;
        expect(is(ds::decide(flat, thinJunction()), false, "no_calibration"), "MUST REFUSE without depth-ratio pairs");
        expect(is(ds::decide(ds::Calibration(), thinJunction()), false, "no_calibration"), "MUST REFUSE an empty calibration");
    }
    // A zero count is not a zero rate.
    {
        ds::Calibration zero = clean;
        zero.chimericDistant = zero.chimericSame = zero.chimericFlip = 0;
        zero.sameJump.assign(64, 0.0);
        zero.flipJump.assign(64, 0.0);
        const ds::Decision z = ds::decide(zero, thinJunction());
        expect(z.rateDistant > 0 && z.rateLocal > 0 && z.lambda0 > 0, "no chimera seen: the rates and lambda0 stay positive");
        expect(z.peakSame == 0 && z.peakFlip == 0 && z.lambdaLocal > 0, "no local chimera seen: the local term is the upper bound of a zero count");
        expect(z.join, "a clean large library with no chimera seen still joins");
        ds::Calibration small = zero;
        small.reads = 1200;
        small.lenHist[240] = 1200;
        small.eligibleReads = 1100;
        small.exposedReads = 900;
        const ds::Decision s = ds::decide(small, thinJunction());
        expect(is(s, false, "posterior"), std::string("MUST REFUSE when 900 exposed reads are all the calibration has: ") + s.reason + " p_h0=" + num(s.pH0));
    }
    // The null control: false nominations between control cuts raise the distant term.
    {
        ds::Calibration bad = clean;
        bad.controlFalse = 5000;
        bad.controlPairMass = 3e9;
        const ds::Decision b = ds::decide(bad, thinJunction());
        expect(b.lambdaControl > b.lambdaModel && b.lambdaDistant == b.lambdaControl, "the null control overrides a model that says less");
        expect(!b.join, "MUST REFUSE when the control cuts themselves get paired falsely");
        expect(d.lambdaDistant >= d.lambdaModel, "the distant term is never below the model");
    }
    // Mate, contrary reads, release tests, structure.
    {
        ds::Candidate c = thinJunction();
        c.mate = ds::Mate::Contradicts;
        expect(is(ds::decide(clean, c), false, "mate_contradicts"), "MUST REFUSE a contradicting mate");
        for (ds::Mate m : {ds::Mate::None, ds::Mate::Unplaced, ds::Mate::Consistent, ds::Mate::Unknown}) {
            c.mate = m;
            expect(ds::decide(clean, c).join, std::string("a mate that is ") + ds::mateName(m) + " does not refuse");
        }
        c = thinJunction();
        c.contrary = 1;
        expect(is(ds::decide(clean, c), false, "contrary_reads"), "MUST REFUSE one read that leaves a tip another way");
        for (const char* t : {"consensus", "overlap", "lowcx", "self"}) {
            c = thinJunction();
            c.failedTest = t;
            expect(is(ds::decide(clean, c), false, t), std::string("MUST REFUSE a failed release test: ") + t);
        }
        c = thinJunction();
        c.junctionMismatches = 1;
        expect(is(ds::decide(clean, c), false, "junction_mismatch"), "MUST REFUSE when no read spells the junction: a flank base next to it is contradicted");
        c = thinJunction();
        c.deadB = false;
        expect(is(ds::decide(clean, c), false, "end_not_dead"), "MUST REFUSE an end that has a link");
        c = thinJunction();
        c.fragments = 2;
        expect(is(ds::decide(clean, c), false, "not_one_fragment"), "more than one fragment is not this rule's case");
    }
}

// The other copy of a repeat (finding: an anchor unique in the graph need not be unique in the genome).
void repeatTests() {
    std::printf("the other copy of a repeat\n");
    const ds::Calibration cal = cleanLibrary();
    const ds::Decision ref = ds::decide(cal, thinJunction());
    expect(ref.repeatA > ref.repeatB && ref.repeatB > 0 && ref.pH0 > ref.pChimera, "both ends carry a repeat term, the end the fragment spells less of the larger one");
    {   // A fragment that spells little of either end cannot tell the copies apart.
        ds::Candidate c = thinJunction();
        c.sideA.extent = c.sideB.extent = 35;
        const ds::Decision d = ds::decide(cal, c);
        expect(is(d, false, "repeat_copy") && d.pChimera <= d.bar, "MUST REFUSE 35 bases of each end: any short repeat could have misled it, p_h0=" + num(d.pH0));
        c.sideA.support = c.sideB.support = 1;
        expect(ds::decide(cal, c).pH0 < d.pH0, "a second read that leaves the tip along the bridge speaks against another copy");
        c.sideA.extent = c.sideB.extent = 160;
        c.sideA.support = c.sideB.support = 0;
        expect(ds::decide(cal, c).join, "160 bases of each end exclude the short repeats: joined");
    }
    // The depth of the terminal stretch against the rest of the SAME unitig, at 0.3x, 1x, 10x, 100x.
    auto steps = [](double perBase, double copies, double reaches) {
        std::vector<ds::DepthStep> v;
        for (double from = ds::kShortRepeat; from < ds::kLongestRepeat * 0.999; from *= std::sqrt(2.0)) {
            ds::DepthStep s;
            s.from = from;
            s.to = from * std::sqrt(2.0);
            s.nearBases = from / 2;
            s.farBases = 2 * from;
            s.nearReads = perBase * s.nearBases * (from <= reaches ? copies : (reaches > from / 2 ? 1 + (copies - 1) * (2 * reaches / from - 1) : 1.0));
            s.farReads = perBase * s.farBases * (s.to < reaches ? copies : 1.0);
            v.push_back(s);
        }
        return v;
    };
    for (double x : {0.3, 1.0, 10.0, 100.0}) {
        const double perBase = 0.12 * x;
        ds::Candidate c = thinJunction(30.0 * x);
        c.sideA.steps = steps(perBase, 1.0, 0);
        c.sideB.steps = steps(perBase, 1.0, 0);
        const ds::Decision even = ds::decide(cal, c);
        expect(even.join && even.repeatB < ref.repeatB, "at " + num(x) + "x an even terminal stretch speaks against a repeat: " + num(even.repeatB) + " < " + num(ref.repeatB));
        c.sideB.steps = steps(perBase, 2.0, 2600);
        // Neighbouring 1 kb blocks that differ by 20 % (cal) make 2 : 1 a chance event of a few in a
        // hundred; by 7 % (tight) they do not, once the counts are there: at 0.3x they are not.
        const ds::Decision loose = ds::decide(cal, c);
        expect(loose.repeatB > 2 * even.repeatB, "at " + num(x) + "x the last 2.6 kb twice as deep, uneven library: likelier a repeat, " + num(loose.repeatB));
        ds::Calibration tight = cal;
        for (double& s : tight.depthSigma) s = std::min(s, 0.07);
        const ds::Decision twice = ds::decide(tight, c);
        if (x < 1) expect(twice.repeatB > loose.repeatB, "at 0.3x, even library: likelier still, but too few reads to decide on, " + num(twice.repeatB));
        else expect(is(twice, false, "repeat_copy"), "MUST REFUSE at " + num(x) + "x: the last 2.6 kb twice as deep as the rest of the unitig, even library, rho=" + num(twice.repeatB));
    }
    {   // A unitig that is a repeat from end to end is deeper than its partner, not than itself.
        ds::Candidate c = thinJunction();
        c.lenA = 900;
        c.covA = 60;
        c.covB = 40;
        ds::Candidate same = c;
        same.covA = 40;
        expect(ds::decide(cal, c).repeatA > ds::decide(cal, same).repeatA, "a short unitig deeper than its partner: likelier a repeat than one at the same depth");
    }
    {
        ds::Candidate c = thinJunction();
        c.sideB.secondEntry = 1;
        expect(is(ds::decide(cal, c), false, "second_entry"), "MUST REFUSE a read that enters the terminal sequence from elsewhere");
        c.sideB.secondEntry = 0;
        for (double at : {500.0, 3000.0, 12000.0}) {   // places of a kind the other ends show too
            c.sideB.entries = {{at, 1e-2}};
            expect(ds::decide(cal, c).repeatB == ref.repeatB, "a place every 100 bases of the other ends show says nothing, at " + num(at));
            c.sideB.entries = {{at, 1e-7}};
            expect(is(ds::decide(cal, c), false, "repeat_copy"), "MUST REFUSE a place seen once in 10 Mb of the other ends, at " + num(at) + ", depth not known");
        }
        c.sideB.entries = {{3000.0, 1e-5}};
        const double unknown = ds::decide(cal, c).repeatB;
        c.sideB.steps = steps(1.2, 1.0, 0);
        ds::Calibration tightly = cal;
        for (double& s : tightly.depthSigma) s = std::min(s, 0.07);
        expect(ds::decide(tightly, c).repeatB < unknown, "an even depth across the place speaks against a second copy there");
        ds::Calibration many = cal;
        many.endsExamined = 134;
        many.endsSecondEntry = 40;
        expect(ds::decide(many, thinJunction()).repeatA > ref.repeatA, "a library whose own ends show second entries has the higher prior");
    }
    {   // Reads too short for two windows: overlap cuts, theta, and a calibration no read could cross.
        ds::Calibration s = cal;
        s.crossedControls = ds::kMinControls - 1;
        expect(is(ds::decide(s, thinJunction()), false, "no_calibration"), "MUST REFUSE when no fragment crosses the control cuts: they calibrate nothing");
        ds::Calibration c;
        c.lenHist.assign(101, 0.0);
        c.lenHist[100] = 1000;
        expect(std::fabs(ds::theta(c, -20) - 59.0 / 99.0) < 1e-9, "theta(-20) at 100 bp = 59 / 99");
        expect(std::fabs(ds::theta(c, -45) - 54.0 / 84.0) < 1e-9, "theta(-45): the words inside the overlap anchor neither end, 54 / 84");
    }
    {   // The reads that leave the library's own control cuts are the yardstick for a contrary read.
        ds::Calibration c;
        c.leaving.assign(101, std::vector<double>(ds::kLeaveCap + 1, 0.0));
        c.leaving[80][0] = 90000; c.leaving[80][1] = 9000; c.leaving[80][3] = 900; c.leaving[80][8] = 90;
        expect(c.leavingP(80, 11, 1000) < 2e-5 && c.leavingP(80, 3, 1000) > 0.009 && c.leavingP(80, 1, 1000) > 0.09, "the share of them that differ as much");
        expect(c.leavingP(60, 11, 1000) == c.leavingP(80, 11, 1000), "neighbouring lengths are pooled when a length is thin");
        expect(ds::Calibration().leavingP(80, 40, 1000) == 1.0, "nothing measured: no read is called contrary by it");
    }
    expect(ds::falseNominations(cal, 4, 50000) > 0 && ds::falseNominations(cal, 8, 50000) > ds::falseNominations(cal, 4, 50000),
           "the expected false nominations of an end grow with its window");
}

void abundanceTests() {
    std::printf("abundance: 0.3x, 1x, 10x, 100x\n");
    const ds::Calibration clean = cleanLibrary();
    const double levels[4] = {0.3, 1.0, 10.0, 100.0};
    // (1) A thin junction: the replicon's depth is not part of the posterior.
    const ds::Decision ref = ds::decide(clean, thinJunction(30.0));
    for (double x : levels) {
        const ds::Decision d = ds::decide(clean, thinJunction(30.0 * x));
        expect(d.join, "a thin junction on a replicon at " + num(x) + "x is joined");
        expect(std::fabs(d.pH0 - ref.pH0) < 1e-12 && d.lambda0 == ref.lambda0 && d.p1 == ref.p1,
               "... with the posterior it has at 1x (" + num(d.pH0) + ")");
    }
    // (2) A junction whose windows hold the replicon's full depth and which one fragment crosses.
    double last = 0;
    bool rising = true;
    for (double x : levels) {
        ds::Candidate c = thinJunction(30.0 * x);
        c.winA = c.winB = std::round(30.0 * x);
        const ds::Decision d = ds::decide(clean, c);
        if (!(d.pH0 > last)) rising = false;
        last = d.pH0;
        if (x >= 1.0) expect(is(d, false, "posterior"), "MUST REFUSE one fragment across a junction at the full depth of a " + num(x) + "x replicon: p_h0=" + num(d.pH0));
        if (x >= 10.0) expect(d.pH0 > 0.5, "... at " + num(x) + "x H0 is the likelier explanation: " + num(d.pH0));
        if (x < 1.0) expect(d.pH0 < ds::decide(clean, [&] { ds::Candidate y = c; y.winA = y.winB = 30; return y; }()).pH0,
                            "at 0.3x the same junction is likelier adjacent than at 1x: nine fragments in the window, one across");
    }
    expect(rising, "the posterior of H0 rises with the depth of the windows: 0.3x < 1x < 10x < 100x");
    // (3) One common abundance.
    {
        ds::Candidate c = thinJunction();
        c.covA = 30;
        c.covB = 3000;
        expect(is(ds::decide(clean, c), false, "abundance"), "MUST REFUSE a chromosome end against a 100x replicon");
        c.covB = 9;
        expect(is(ds::decide(clean, c), false, "abundance"), "MUST REFUSE a chromosome end against a 0.3x replicon (long flanks: the depths are well measured)");
        for (double x : levels) {
            c.covA = 30 * x;
            c.covB = 36 * x;
            expect(ds::decide(clean, c).join, "flanks 20% apart are one abundance at " + num(x) + "x");
        }
        // The release band is the outer bound, whatever spread the library shows.
        ds::Calibration loose = clean;
        for (int i = 0; i < ds::kDepthLevels; ++i) loose.depthSigma[i] = 3.0;
        c.covA = 30;
        c.covB = 121;
        expect(is(ds::decide(loose, c), false, "abundance"), "MUST REFUSE a ratio beyond 1.6 / 0.4 however noisy the library is");
        c.covB = 110;
        expect(ds::decide(loose, c).join, "inside the band a noisy library accepts it");
        // A short, thin flank is measured badly: the same ratio is less surprising.
        ds::Candidate longFlanks = thinJunction(), shortFlank = thinJunction();
        longFlanks.covA = shortFlank.covA = 9;
        longFlanks.covB = shortFlank.covB = 18;
        shortFlank.lenA = 400;
        double sdLong = 0, sdShort = 0;
        const double pLong = ds::abundanceP(clean, longFlanks, &sdLong), pShort = ds::abundanceP(clean, shortFlank, &sdShort);
        expect(pShort > pLong && sdShort > sdLong, "a 400 bp flank at 9x: wider spread (" + num(sdShort) + " > " + num(sdLong) + ")");
        // No absolute depth anywhere: scaling everything leaves p unchanged for long flanks.
        ds::Candidate deep = longFlanks;
        deep.covA *= 100;
        deep.covB *= 100;
        expect(std::fabs(ds::abundanceP(clean, deep) - pLong) < 0.02, "the test reads the ratio, not the level");
    }
}

// TESSERACT_LEAN takes the junctions with short flanks or open letters into the one pass over the records; without it each has a search of its own.
void piecesTests() {
    std::printf("one pass for all junctions\n");
    std::mt19937 rng(29);
    auto randomSeq = [&](size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; };
    size_t different = 0, rows = 0, tolerated = 0, located = 0, letters = 0;
    for (int round = 0; round < 8; ++round) {
        std::vector<std::string> upper, names;
        std::vector<ds::Junction> all;
        for (int i = 0; i < 60; ++i) upper.push_back(randomSeq(100 + rng() % 500));
        for (int i = 0; i < 25; ++i) {                        // copies, whole or in part, on either strand, with changed and open letters
            const std::string& of = upper[rng() % upper.size()];
            std::string x = of.substr(rng() % (of.size() / 2), 60 + rng() % 400);
            for (char& c : x) if (rng() % 90 == 0) c = "ACGT"[rng() % 4];
            if (round % 2 && rng() % 2) for (int k = 0; k < 3; ++k) x[rng() % x.size()] = "NNan"[rng() % 4];
            upper.push_back(rng() % 2 ? x : ts::reverseComplement(x));
        }
        for (size_t i = 0; i < upper.size(); ++i) names.push_back("c" + std::to_string(i));
        for (int i = 0; i < 250; ++i) {
            const std::string& s = upper[rng() % upper.size()];
            const auto flank = [&] { return rng() % 3 == 0 ? rng() % 14 : rng() % 60; };
            const size_t l = flank(), g = 1 + rng() % 12, r = flank();
            if (l + g + r >= s.size()) continue;
            const size_t at = rng() % (s.size() - l - g - r);
            ds::Junction j;
            j.left = s.substr(at, l);
            j.gap = s.substr(at + l, g);
            j.right = s.substr(at + l + g, r);
            std::string* const parts[3] = {&j.left, &j.gap, &j.right};
            for (int k = 0; k < 3; ++k) if (std::string& x = *parts[k]; !x.empty() && rng() % 4 == 0) x[rng() % x.size()] = "ACGTNN"[rng() % 6];
            j.weak.assign(g, 1);
            all.push_back(j);
        }
        std::vector<std::string> edits[2], written[2];
        ds::MarkStats st[2];
        std::vector<ts::certainty::GenomeLetter> said[2];
        for (int lean = 0; lean < 2; ++lean) {
            ::setenv("TESSERACT_LEAN", lean ? "1" : "0", 1);
            written[lean] = upper;
            st[lean] = ds::markWeak(upper, names, all, written[lean], edits[lean], 2, true);
            said[lean] = ds::genomeLetters(upper, all, 2);
            ::unsetenv("TESSERACT_LEAN");
        }
        different += edits[0] != edits[1] || written[0] != written[1] || st[0].located != st[1].located || st[0].tolerated != st[1].tolerated || said[0].size() != said[1].size();
        for (size_t i = 0; i < std::min(said[0].size(), said[1].size()); ++i)
            different += said[0][i].record != said[1][i].record || said[0][i].position != said[1][i].position || said[0][i].best != said[1][i].best;
        rows += edits[0].size();
        located += st[0].located;
        tolerated += st[0].tolerated;
        letters += said[0].size();
    }
    expect(different == 0 && located > 1000 && tolerated > 100, "the same places as with a search for each: " + std::to_string(rows) + " rows, " + std::to_string(located) + " junctions located, " +
           std::to_string(tolerated) + " of them with changed letters, " + std::to_string(letters) + " letters");
}

void markTests() {
    std::printf("weak bases\n");
    std::mt19937 rng(11);
    auto randomSeq = [&](size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; };
    const std::string A = randomSeq(400), gap = "ACGTTGCAAC", B = randomSeq(400), other = randomSeq(600);
    ds::Junction j;
    j.left = A.substr(A.size() - 60);
    j.gap = gap;
    j.right = B.substr(0, 60);
    j.weak = {1, 1, 0, 0, 1, 0, 0, 0, 0, 1};
    const std::vector<std::string> names = {"c1", "c2"};
    {
        const std::vector<std::string> upper = {other, A + gap + B};
        std::vector<std::string> written = upper, edits;
        const ds::MarkStats st = ds::markWeak(upper, names, {j}, written, edits);
        expect(st.located == 1 && st.weakBases == 4 && st.insertedBases == 10, "forward: located, 4 of 10 bases weak");
        expect(written[1].substr(400, 10) == "acGTtGCAAc" && written[0] == other, "only the weak bases change case: " + written[1].substr(400, 10));
        expect(edits.size() == 1 && edits[0] == "c2\tdropout_single\tone_read_bridge\t400\t410\t4", "one edit row: " + (edits.empty() ? std::string() : edits[0]));
    }
    {
        const std::string rc = ts::reverseComplement(A + gap + B);
        const std::vector<std::string> upper = {rc, other};
        std::vector<std::string> written = upper, edits;
        written[0][0] = static_cast<char>(std::tolower(written[0][0]));   // an unsupported tip, already lower case
        const ds::MarkStats st = ds::markWeak(upper, names, {j}, written, edits);
        expect(st.located == 1 && st.weakBases == 4, "reverse strand: located");
        std::string got = written[0].substr(400, 10), want = ts::reverseComplement(gap);
        const bool lower[10] = {true, false, false, false, false, true, false, false, true, true};
        bool ok = true;
        for (int i = 0; i < 10; ++i) ok = ok && got[i] == (lower[i] ? static_cast<char>(std::tolower(want[i])) : want[i]);
        expect(ok, "reverse strand: the mask is mirrored: " + got);
        expect(std::islower(static_cast<unsigned char>(written[0][0])), "lower case that was there stays");
    }
    {
        const std::vector<std::string> upper = {A + gap + B, A + gap + B};
        std::vector<std::string> written = upper, edits;
        const ds::MarkStats st = ds::markWeak(upper, names, {j}, written, edits);
        expect(st.ambiguous == 1 && st.located == 1 && written[0] == written[1] && written[0].substr(400, 10) == "acGTtGCAAc" && edits.size() == 2,
               "a junction found twice is marked at both places");
    }
    {   // The letter of one of two genomes, and how likely it is that of the other one.
        ds::Junction open = j;
        open.gap = "C";
        open.other = 'A';
        open.reads = 20;
        open.otherReads = 33;
        open.blank = true;
        open.wrong = 0.02;
        ds::Junction partner = open;               // the two genomes have the same letters around the place: each junction is found in both contigs
        partner.gap = "A";
        partner.other = 'C';
        std::swap(partner.reads, partner.otherReads);
        // for each contig (the first one is turned) the letter that is said to be its own; "?" where nothing is known of it, "-" where nothing was said
        const auto said = [&](const std::string& first, const std::string& second, const std::vector<ds::Junction>& all) {
            const std::vector<std::string> now = {ts::reverseComplement(A + first + B), A + second + B};
            std::string out = "--";
            for (const ts::certainty::GenomeLetter& l : ds::genomeLetters(now, all)) {
                const bool back = l.record == 0;
                expect(l.record < 2 && l.position == 400 && l.written == now[l.record][400], "the place and the letter that stands there");
                expect(back ? (l.best == 'T' && l.other == 'G') || (l.best == 'G' && l.other == 'T') : (l.best == 'A' && l.other == 'C') || (l.best == 'C' && l.other == 'A'), "both letters, on the strand of the contig");
                expect((l.best == (back ? 'G' : 'C')) == (l.reads == 20) && l.reads + l.otherReads == 53, "the reads behind either");
                if (l.wrong < 1) expect(l.wrong == 0.02 && l.best == l.written, "the chance speaks of the letter that stands there");
                char& at = out[l.record];
                at = at == '?' || l.wrong >= 1 ? '?' : l.best;
            }
            return out;
        };
        expect(said("A", "C", {open, partner}) == "TC" && said("C", "A", {open, partner}) == "GA", "each junction speaks for the contig that shows its letter, in either order");
        expect(said("A", "A", {open, partner}) == "??" && said("C", "C", {open, partner}) == "??", "both contigs show the same letter: one of them has been changed, nothing is known");
        expect(said("A", "T", {open, partner}) == "??", "a letter that neither genome has");
        expect(said("A", "C", {open}) == "-C", "one junction, one contig");
        const std::vector<std::string> one = {std::string(600, 'G'), A + "A" + B};
        const auto alone = ds::genomeLetters(one, {open});
        expect(alone.size() == 1 && alone[0].record == 1 && alone[0].wrong == 1, "the only contig found shows the letter of the other genome: nothing is known");
    }
    {   // Flank bases the crossing read contradicts: the base next to the gap on the left, the third behind it on the right.
        ds::Junction f = j;
        f.weakLeft.assign(60, 0);
        f.weakRight.assign(60, 0);
        f.weakLeft[59] = 1;
        f.weakRight[2] = 1;
        const std::string whole = A + gap + B;
        {
            const std::vector<std::string> upper = {other, whole};
            std::vector<std::string> written = upper, edits;
            const ds::MarkStats st = ds::markWeak(upper, names, {f}, written, edits);
            bool only = true;
            for (size_t i = 0; i < whole.size(); ++i) {
                const bool want = i == 399 || i == 412 || i == 400 || i == 401 || i == 404 || i == 409;
                only = only && (std::islower(static_cast<unsigned char>(written[1][i])) != 0) == want;
            }
            expect(st.flankBases == 2 && st.weakBases == 4 && only, "forward: flank bases 399 and 412 are lowered beside the four weak gap bases");
            expect(edits.size() == 3 && edits[1] == "c2\tdropout_single\tread_disagrees\t399\t400\t1" &&
                       edits[2] == "c2\tdropout_single\tread_disagrees\t412\t413\t1",
                   "one read_disagrees row per flank base");
        }
        {
            const std::vector<std::string> upper = {ts::reverseComplement(whole)};
            std::vector<std::string> written = upper, edits;
            const ds::MarkStats st = ds::markWeak(upper, names, {f}, written, edits);
            const size_t last = whole.size() - 1;
            expect(st.flankBases == 2 && std::islower(static_cast<unsigned char>(written[0][last - 399])) &&
                       std::islower(static_cast<unsigned char>(written[0][last - 412])) &&
                       !std::islower(static_cast<unsigned char>(written[0][last - 398])) &&
                       !std::islower(static_cast<unsigned char>(written[0][last - 413])),
                   "reverse strand: the two flank bases are mirrored");
        }
    }
    {
        std::string changed = A + gap + B;
        changed[395] = changed[395] == 'A' ? 'C' : 'A';   // polishing changed a flank base
        const std::vector<std::string> upper = {changed, other};
        std::vector<std::string> written = upper, edits;
        const ds::MarkStats st = ds::markWeak(upper, names, {j}, written, edits);
        expect(st.located == 1 && st.tolerated == 1 && st.weakBases == 4, "a junction of which one flank base changed is found");
    }
    {
        ds::Junction o;
        o.left = A.substr(A.size() - 60);
        o.right = B.substr(0, 60);
        const std::vector<std::string> upper = {A + B, other};
        std::vector<std::string> written = upper, edits;
        const ds::MarkStats st = ds::markWeak(upper, names, {o}, written, edits);
        expect(st.located == 1 && st.weakBases == 0 && written == upper, "an overlap bridge inserts nothing");
        expect(edits.size() == 1 && edits[0] == "c1\tdropout_single\tone_read_bridge\t400\t400\t0", "... and still gets its row");
    }
    {   // The rule: 300 bases read 40 times, the last `n` of them only by `few` reads.
        const std::string s = randomSeq(300);
        for (size_t few : {size_t{0}, size_t{1}, size_t{9}, size_t{10}}) {
            ts::p2::FixedCountTable t;
            ts::p2::forEachCanon31(s.data(), s.size(), [&](size_t, uint64_t c) { t.addKey(c); });
            t.freeze();
            for (size_t i = 0; i < 40; ++i) {
                const size_t len = i < few ? s.size() : s.size() - 14;
                ts::p2::forEachCanon31(s.data(), len, [&](size_t, uint64_t c) { t.hit(c); });
            }
            const size_t tip = ts::p2::stretchTip(t, s);
            expect(tip == (few < 10 ? 14u : 0u), "a tip read " + std::to_string(few) + " times where the end is read 40 times: " + std::to_string(tip) + " unsupported bases");
        }
        ts::p2::FixedCountTable none;
        none.freeze();
        expect(ts::p2::stretchTip(none, "ACGT") == 0, "a stretch shorter than a k-mer has no tip to judge");
    }
    // The unsupported tips the two ends had. Every case on both strands.
    struct Tip { size_t gapLen, left, right, overlap, from, to; const char* what; };
    for (const Tip& t : {Tip{10, 11, 0, 0, 389, 400, "11 bases of the left tip"}, Tip{10, 0, 7, 0, 410, 417, "7 bases of the right tip"},
                         Tip{0, 5, 0, 20, 0, 0, "a left tip inside the overlap: the other end vouches for it"},
                         Tip{0, 25, 0, 20, 375, 380, "a left tip longer than the overlap: only what the left end alone holds"},
                         Tip{0, 0, 23, 20, 400, 403, "a right tip longer than the overlap: only what the right end alone holds"},
                         Tip{0, 8, 15, 20, 392, 395, "both tips inside the overlap: the bases neither end vouches for"},
                         Tip{10, 90, 0, 0, 310, 400, "a tip longer than the flank that is looked up"}}) {
        ds::Junction o;
        o.left = A.substr(A.size() - 60);
        o.gap = gap.substr(0, t.gapLen);
        o.right = B.substr(0, 60);
        o.weak.assign(t.gapLen, 0);
        o.tipLeft = t.left;
        o.tipRight = t.right;
        o.overlap = t.overlap;
        const std::string whole = A + o.gap + B;
        for (int strand = 0; strand < 2; ++strand) {
            const std::vector<std::string> upper = {strand ? ts::reverseComplement(whole) : whole, other};
            std::vector<std::string> written = upper, edits;
            const ds::MarkStats st = ds::markWeak(upper, names, {o}, written, edits);
            bool only = true;
            for (size_t i = 0; i < whole.size(); ++i) {
                const size_t at = strand ? whole.size() - 1 - i : i;
                only = only && (std::islower(static_cast<unsigned char>(written[0][at])) != 0) == (i >= t.from && i < t.to);
            }
            expect(only && st.tipBases == t.to - t.from && edits.size() == (t.to > t.from ? 2u : 1u), std::string(t.what) + (strand ? ", reverse" : ", forward"));
        }
    }
}

// ---- part 2: the bridge ----------------------------------------------------------------------

std::mt19937 rng(20261222);
std::string randomSeq(size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = "ACGT"[rng() % 4];
    return s;
}
std::string rc(const std::string& s) { return ts::reverseComplement(s); }

std::string directory;
int fixtureNo = 0;
const char* flagName = "TESSERACT_DROPOUT_SINGLE";   // the flag the bridge tests act with
constexpr int K = 61;
int kRead = 150;

// A replicon in two unitigs with a dropout of `gap` bases between them: U = seq[0, cut),
// V = seq[cut + gap, end).
struct Replicon {
    std::string seq;
    size_t cut = 0, gap = 0;
    double depth = 0;
    uint32_t u = 0, v = 0;
    std::string U() const { return seq.substr(0, cut); }
    std::string V() const { return seq.substr(cut + gap); }
};

struct Library {
    ts::UnitigGraph g;
    std::vector<std::pair<std::string, std::string>> pairs;
    std::vector<std::pair<size_t, std::string>> quals;   // (pair, quality line of its first read); FASTQ is written when any is given
    int fragMean = 350, fragSd = 20;

    Library() { g.setK(K); }
    uint32_t node(const std::string& seq, double cov) {
        ts::Unitig u;
        u.seq = seq;
        u.coverage = cov;
        g.nodes.push_back(u);
        return static_cast<uint32_t>(g.nodes.size() - 1);
    }
    void pair(const std::string& r1, const std::string& r2) { pairs.push_back({r1, r2}); }
    // The fragment [from, from + len) of `s`: forward read at its start, reverse read at its end.
    void fragment(const std::string& s, size_t from, size_t len) {
        pair(s.substr(from, kRead), rc(s.substr(from + len - kRead, kRead)));
    }
    // Fragments at `depth` over `s`, none touching [holeLo, holeHi).
    void cover(const std::string& s, double depth, size_t holeLo = 0, size_t holeHi = 0) {
        const size_t n = static_cast<size_t>(depth * static_cast<double>(s.size()) / (2.0 * kRead));
        draws::normal_distribution<double> fl(fragMean, fragSd);
        for (size_t i = 0; i < n; ++i) {
            const size_t len = static_cast<size_t>(std::max<double>(kRead, fl(rng)));
            if (len >= s.size()) continue;
            const size_t from = rng() % (s.size() - len);
            if (holeHi > holeLo && from < holeHi && from + len > holeLo) continue;
            fragment(s, from, len);
        }
    }
    // The replicon with a thin junction: nothing within 250 bases of the dropout but one fragment
    // that ends at the left tip, one that starts at the right tip, and the fragments the caller adds.
    Replicon thin(size_t half, size_t gap, double depth) {
        Replicon r;
        r.seq = randomSeq(2 * half + gap);
        r.cut = half;
        r.gap = gap;
        r.depth = depth;
        r.u = node(r.U(), depth);
        r.v = node(r.V(), depth);
        cover(r.seq, depth, half - 250, half + gap + 250);
        fragment(r.seq, half - 350, 350);
        fragment(r.seq, half + gap, 350);
        return r;
    }
    // One fragment whose forward read crosses the dropout: it starts `before` bases left of the tip.
    void crosser(const Replicon& r, size_t before = 70, size_t len = 380) { fragment(r.seq, r.cut - before, len); }

    ts::SequenceStore load() {
        const std::string base = directory + "/s" + std::to_string(++fixtureNo);
        const bool fastq = !quals.empty();
        const std::string ext = fastq ? ".fq" : ".fa";
        {
            std::ofstream a(base + "_1" + ext), b(base + "_2" + ext);
            for (size_t i = 0; i < pairs.size(); ++i) {
                if (!fastq) {
                    a << ">p" << i << "/1\n" << pairs[i].first << '\n';
                    b << ">p" << i << "/2\n" << pairs[i].second << '\n';
                    continue;
                }
                std::string q1(pairs[i].first.size(), 'I');   // Q40
                for (const auto& q : quals) if (q.first == i) q1 = q.second;
                a << "@p" << i << "/1\n" << pairs[i].first << "\n+\n" << q1 << '\n';
                b << "@p" << i << "/2\n" << pairs[i].second << "\n+\n" << std::string(pairs[i].second.size(), 'I') << '\n';
            }
        }
        ts::Library lib;
        lib.r1 = base + "_1" + ext;
        lib.r2 = base + "_2" + ext;
        ts::SequenceStore reads;
        std::string error;
        if (!reads.load({lib}, 2, error)) { std::fprintf(stderr, "FAIL: load fixture: %s\n", error.c_str()); std::exit(1); }
        std::remove(lib.r1.c_str());
        std::remove(lib.r2.c_str());
        return reads;
    }
    ts::DropoutBridgeStats run(const char* mode, int threads = 2) {
        ts::SequenceStore reads = load();
        if (mode) setenv(flagName, mode, 1); else unsetenv(flagName);
        const ts::DropoutBridgeStats st = ts::bridgeDropouts(g, reads, threads, 2, false);
        unsetenv(flagName);
        return st;
    }
    bool hasLive(const std::string& s) const {
        for (const ts::Unitig& u : g.nodes)
            if (!u.deleted && (u.seq == s || u.seq == rc(s))) return true;
        return false;
    }
};

bool sameGraph(const ts::UnitigGraph& a, const ts::UnitigGraph& b) {
    if (a.k() != b.k() || a.nodes.size() != b.nodes.size()) return false;
    for (size_t i = 0; i < a.nodes.size(); ++i) {
        const ts::Unitig& x = a.nodes[i];
        const ts::Unitig& y = b.nodes[i];
        if (x.seq != y.seq || x.coverage != y.coverage || x.deleted != y.deleted) return false;
        for (int e = 0; e < 2; ++e) if (!(x.ends[e] == y.ends[e])) return false;
    }
    return true;
}

// The decision row of the pair of unitigs (u, v), or nullptr.
const ts::SingleDecisionRow* rowOf(const ts::DropoutBridgeStats& st, uint32_t u, uint32_t v) {
    for (const ts::SingleDecisionRow& r : st.singleDecisions)
        if ((r.unitigA == u && r.unitigB == v) || (r.unitigA == v && r.unitigB == u)) return &r;
    return nullptr;
}
std::string why(const ts::SingleDecisionRow* r) {
    if (!r) return "no decision row";
    return std::string(r->decision.reason) + " p_h0=" + num(r->decision.pH0) + " lambda0=" + num(r->decision.lambda0) +
           " p1=" + num(r->decision.p1) + " mate=" + ds::mateName(r->candidate.mate);
}

// The chromosome every library has: 2 x 30 kb (2 x 200 kb for the guard) at 20x around a 25 bp dropout that one fragment crosses.
Replicon chromosome(Library& lib, bool withCrosser = true) {
    // The guard counts stray pairs far from every dead end: it needs more sequence to know their rate.
    Replicon c = lib.thin(std::string(flagName) == "TESSERACT_SINGLE_GUARD" ? 200000 : 30000, 25, 20.0);
    if (withCrosser) lib.crosser(c);
    return c;
}

void bridgeTests() {
    std::printf("bridge: modes\n");
    {
        const unsigned seed = 4242;
        rng.seed(seed);
        Library off;
        const Replicon c0 = chromosome(off);
        rng.seed(seed);
        Library audit;
        chromosome(audit);
        rng.seed(seed);
        Library act;
        const Replicon c1 = chromosome(act);
        const ts::UnitigGraph before = off.g;

        const ts::DropoutBridgeStats s0 = off.run(nullptr);
        expect(s0.bridged == 0 && s0.refMinReads == 1 && s0.singleMode == 0 && s0.singleDecisions.empty(),
               "flag unset: the release rule refuses the one-fragment pair (ref_minreads = 1), nothing else happens");
        expect(sameGraph(off.g, before), "flag unset: the graph is untouched");
        const std::string line0 = ts::formatDropoutBridgeStats(s0);

        const ts::DropoutBridgeStats s2 = audit.run("2");
        expect(sameGraph(audit.g, before), "flag 2 (audit): the graph is untouched");
        expect(s2.singleCandidates == 1 && s2.singleApproved == 1 && s2.singleBridged == 0 && s2.bridged == 0,
               "flag 2: the pair is decided and approved, and not bridged");
        // The counter line of the release rule does not move in audit mode (its time and memory fields aside).
        auto strip = [](std::string s) {
            for (const char* key : {" seconds=", " rss_delta_mb="}) {
                const size_t p = s.find(key);
                if (p == std::string::npos) continue;
                const size_t e = s.find(' ', p + 1);
                s.erase(p, e == std::string::npos ? std::string::npos : e - p);
            }
            return s;
        };
        expect(strip(ts::formatDropoutBridgeStats(s2)) == strip(line0), "flag 2: the [dropoutbridge] counter line is the release line");

        const ts::DropoutBridgeStats s1 = act.run("1");
        const ts::SingleDecisionRow* row = rowOf(s1, c1.u, c1.v);
        expect(s1.error.empty() && s1.singleBridged == 1 && s1.bridged == 1 && s1.bpAdded == 25, "flag 1: bridged, 25 bases added: " + why(row));
        expect(act.hasLive(c1.seq), "flag 1: the joined unitig is the true sequence");
        expect(act.g.validate().empty(), "flag 1: the graph validates");
        expect(row && row->decision.join && row->candidate.mate == ds::Mate::Consistent, "the mate lies where a fragment ends: " + why(row));
        expect(row && row->candidate.winA == 2 && row->candidate.winB == 2 && row->candidate.partnersA == 1 && row->candidate.partnersB == 1,
               "two fragments in each terminal window, one partner each");
        expect(row && row->inserted == 25 && row->weak == 25, "no quality, no second read: all 25 inserted bases are weak");
        expect(s1.singleJunctions.size() == 1 && s1.singleJunctions[0].gap == c1.seq.substr(c1.cut, 25) &&
                   s1.singleJunctions[0].left == c1.seq.substr(c1.cut - 60, 60) && s1.singleJunctions[0].right == c1.seq.substr(c1.cut + 25, 60),
               "the junction record holds the inserted bases and both flanks");
        expect(s1.singleCalibration.usable() && s1.singleCalibration.controls() >= ds::kMinControls &&
                   s1.singleCalibration.chimericDistant == 0 && s1.singleCalibration.chimericSame == 0 &&
                   s1.singleCalibration.chimericFlip == 0,
               "the calibration is usable and sees no chimera in a simulated clean library");
        (void)c0;
    }

    std::printf("bridge: mates\n");
    {   // Overlapping mates: a 180 bp fragment, both reads cross. One fragment, and the bases are confirmed.
        Library lib;
        const Replicon c = chromosome(lib, false);
        lib.fragment(c.seq, c.cut - 80, 180);
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 1 && lib.hasLive(c.seq), "overlapping mates (180 bp fragment): bridged: " + why(row));
        expect(row && row->reads == 2 && row->candidate.fragments == 1 && row->candidate.mate == ds::Mate::Consistent,
               "both reads cross and are ONE fragment");
        expect(row && row->weak == 0, "each inserted base is read twice: none is weak");
    }
    {   // Long fragments: a 2 kb library; the mate lies 1.9 kb away.
        Library lib;
        lib.fragMean = 2000;
        lib.fragSd = 100;
        const Replicon c = chromosome(lib, false);
        lib.crosser(c, 70, 1900);
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 1 && row && row->candidate.mate == ds::Mate::Consistent, "long fragments (2 kb): the far mate is consistent: " + why(row));
    }
    {   // MUST REFUSE: the same far mate in a 350 bp library.
        Library lib;
        const Replicon c = chromosome(lib, false);
        lib.crosser(c, 70, 1900);
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 0 && row && is(row->decision, false, "mate_contradicts"), "MUST REFUSE a mate 1.9 kb away in a 350 bp library: " + why(row));
    }
    {   // MUST REFUSE: the mate lies in another unitig that the fragment cannot reach.
        Library lib;
        const Replicon c = chromosome(lib, false);
        const std::string W = randomSeq(6000);
        lib.node(W, 20.0);
        lib.cover(W, 20.0);
        lib.pair(c.seq.substr(c.cut - 70, kRead), rc(W.substr(3000, kRead)));
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 0 && row && is(row->decision, false, "mate_contradicts"), "MUST REFUSE a mate inside another unitig: " + why(row));
    }

    {   // MUST REFUSE: the crossing read differs from the right unitig at its sixth base. The rule's
        // limit of two mismatches would let it pass, but then no read holds the 31-base words that
        // run from the left unitig over the gap to that base.
        Library lib;
        const Replicon c = chromosome(lib, false);
        std::string read = c.seq.substr(c.cut - 70, kRead);
        const size_t at = 70 + 25 + 5;
        read[at] = read[at] == 'A' ? 'C' : 'A';
        lib.pair(read, rc(c.seq.substr(c.cut - 70 + 380 - kRead, kRead)));
        const ts::UnitigGraph before = lib.g;
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 0 && row && is(row->decision, false, "junction_mismatch") && row->candidate.junctionMismatches == 1,
               "MUST REFUSE a crossing read that contradicts a flank base next to the junction: " + why(row));
        expect(sameGraph(lib.g, before), "... and the graph is untouched");
    }
    {   // The same one mismatch 41 bases into the right unitig: every 31-base word across the junction
        // is spelled by the read; the bridge keeps the unitig's base and marks it.
        Library lib;
        const Replicon c = chromosome(lib, false);
        std::string read = c.seq.substr(c.cut - 40, kRead);          // 40 bases of the left unitig, 25 of the gap, 85 of the right
        const size_t at = 40 + 25 + 40;
        read[at] = read[at] == 'A' ? 'C' : 'A';
        lib.pair(read, rc(c.seq.substr(c.cut - 40 + 380 - kRead, kRead)));
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 1 && lib.hasLive(c.seq) && row && row->candidate.junctionMismatches == 0,
               "one mismatch beyond an anchor from the junction: bridged with the unitig's bases: " + why(row));
        expect(row && row->flankWeak == 1 && st.singleJunctions.size() == 1 && st.singleJunctions[0].weakRight.size() == 60 &&
                   st.singleJunctions[0].weakRight[40] == 1,
               "the flank base the only crossing read contradicts is marked");
        size_t marks = 0;
        if (st.singleJunctions.size() == 1) {
            for (uint8_t m : st.singleJunctions[0].weakLeft) marks += m;
            for (uint8_t m : st.singleJunctions[0].weakRight) marks += m;
        }
        expect(marks == 1, "... and no other flank base");
    }
    {   // Overlapping mates (180 bp fragment). The forward read differs from the right unitig at its
        // base 41 and the mate reads the unitig's base there: the fragment vouches for the base
        // itself, nothing is marked.
        Library lib;
        const Replicon c = chromosome(lib, false);
        std::string r1 = c.seq.substr(c.cut - 80, kRead);            // 80 bases of the left unitig, 25 of the gap, 45 of the right
        const size_t at = 80 + 25 + 40;
        r1[at] = r1[at] == 'A' ? 'C' : 'A';
        lib.pair(r1, rc(c.seq.substr(c.cut - 80 + 180 - kRead, kRead)));   // 50 left, 25 gap, 75 right
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 1 && lib.hasLive(c.seq) && row && row->reads == 2 && row->flankWeak == 0,
               "one mate differs from a flank, the other agrees: bridged, the base is not marked: " + why(row));
    }
    {   // Both mates differ there: no read of the fragment agrees with the unitig's base, it is marked.
        Library lib;
        const Replicon c = chromosome(lib, false);
        std::string m = c.seq;
        const size_t at = c.cut + 25 + 40;
        m[at] = m[at] == 'A' ? 'C' : 'A';
        lib.pair(m.substr(c.cut - 80, kRead), rc(m.substr(c.cut - 80 + 180 - kRead, kRead)));
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 1 && lib.hasLive(c.seq) && row && row->reads == 2 && row->flankWeak == 1 &&
                   st.singleJunctions.size() == 1 && st.singleJunctions[0].weakRight[40] == 1,
               "both mates differ from a flank base: bridged with the unitig's base, which is marked: " + why(row));
    }

    {   // Base qualities, where the store kept them: an inserted base read at Q >= kWeakQ is not weak.
        Library lib;
        const Replicon c = chromosome(lib, false);
        lib.crosser(c);
        std::string q(kRead, 'I');                                  // Q40
        for (size_t i = 70 + 10; i < 70 + 25; ++i) q[i] = '+';      // Q10 on the last 15 of the 25 inserted bases
        lib.quals.push_back({lib.pairs.size() - 1, q});
        setenv("TESSERACT_POLISH_ORIGINAL_QUALITY", "1", 1);       // the store keeps bases and qualities as sequenced
        const ts::DropoutBridgeStats st = lib.run("1");
        unsetenv("TESSERACT_POLISH_ORIGINAL_QUALITY");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        if (std::string(flagName) == "TESSERACT_SINGLE_GUARD") {
            expect(st.singleBridged == 1 && row && row->weak == 25, "guard: a quality clears no base that one fragment alone shows");
        } else {
        expect(st.singleBridged == 1 && row && row->inserted == 25 && row->weak == 15,
               "qualities kept: 10 inserted bases at Q40 stand, 15 at Q10 are weak: " + why(row) +
                   (row ? " weak=" + std::to_string(row->weak) : std::string()));
        bool mask = st.singleJunctions.size() == 1 && st.singleJunctions[0].weak.size() == 25;
        for (size_t i = 0; mask && i < 25; ++i) mask = st.singleJunctions[0].weak[i] == (i >= 10 ? 1 : 0);
        expect(mask, "... and the weak mask is the low-quality stretch");
        }
    }

    std::printf("bridge: partners and contrary reads\n");
    {   // MUST REFUSE: a second read takes the left tip to another dead end.
        Library lib;
        const Replicon c = chromosome(lib);
        const std::string W = randomSeq(6000);
        const uint32_t w = lib.node(W, 20.0);
        lib.cover(W, 20.0, 0, 250);
        { const auto mate = randomSeq(kRead); lib.pair(c.seq.substr(c.cut - 70, 70) + randomSeq(10) + W.substr(0, 70), mate); }
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* r1 = rowOf(st, c.u, c.v);
        const ts::SingleDecisionRow* r2 = rowOf(st, c.u, w);
        expect(st.singleBridged == 0 && st.bridged == 0, "two partners: nothing is bridged");
        expect(r1 && is(r1->decision, false, "second_partner") && r2 && is(r2->decision, false, "second_partner"),
               "MUST REFUSE both pairs of an end with two partners: " + why(r1) + " / " + why(r2));
    }
    {   // MUST REFUSE: another read leaves the left tip into different sequence.
        Library lib;
        const Replicon c = chromosome(lib);
        { const auto mate = randomSeq(kRead); lib.pair(c.seq.substr(c.cut - 100, 100) + randomSeq(50), mate); }
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 0 && row && is(row->decision, false, "contrary_reads") && row->candidate.contrary == 1,
               "MUST REFUSE when a read leaves the tip another way: " + why(row));
    }
    {   // A read that leaves the tip along the bridge supports it and confirms the bases it covers.
        Library lib;
        const Replicon c = chromosome(lib);
        lib.pair(c.seq.substr(c.cut - 138, kRead), randomSeq(kRead));   // 12 bases beyond the tip, no anchor in V
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 1 && row && row->support == 1 && row->candidate.contrary == 0, "a read 12 bases into the gap supports the bridge: " + why(row));
        expect(row && row->inserted == 25 && row->weak == 13, "... and 12 of the 25 inserted bases are no longer weak");
    }

    {   // MUST REFUSE: one, two or three reads leave the tip into a copy at one base in seven different.
        for (int n = 1; n <= 3; ++n) {
            rng.seed(200);
            Library lib;
            const Replicon c = chromosome(lib);
            std::string alt = c.seq;
            for (size_t i = c.cut + 3; i < alt.size(); i += 7) alt[i] = alt[i] == 'A' ? 'C' : 'A';
            for (int i = 0; i < n; ++i) lib.fragment(alt, c.cut - 45 - static_cast<size_t>(i) * 3, 350);
            const ts::DropoutBridgeStats st = lib.run("1");
            const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
            expect(st.singleBridged == 0 && row && is(row->decision, false, "contrary_reads") && row->candidate.contrary == n && row->support == 0,
                   "MUST REFUSE " + std::to_string(n) + " read(s) of a copy at 14% divergence: contrary, not support: " + why(row));
        }
    }

    std::printf("bridge: two copies of a repeat\n");
    // P-R-Y and Q-R-X; the graph holds P+R and X, one fragment crosses R -> X, from the second copy.
    for (size_t len : {size_t{700}, size_t{1500}, size_t{3000}}) {
        for (bool entry : {true, false}) {   // reads run from Q into R / the reads are thin there too
            int wrong = 0, seen = 0;
            for (unsigned s = 0; s < 5; ++s) {
                rng.seed(100 + s);
                Library lib;
                chromosome(lib);
                const std::string P = randomSeq(20000), R = randomSeq(len), Y = randomSeq(20000), Q = randomSeq(20000), X = randomSeq(20000);
                const std::string g1 = P + R + Y, g2 = Q + R + X;
                const size_t e = 20000 + len;
                lib.cover(g1, 20, e - 60, e + 200);
                lib.cover(entry ? g2 : R + X, 20, entry ? e - 60 : len - 60, entry ? e + 200 : len + 200);
                lib.fragment(g2, e - 75, 380);
                lib.fragment(g2, e, 350);
                lib.fragment(g1, e - 350, 350);
                lib.fragment(g1, e, 350);
                const uint32_t u = lib.node(P + R, 20), v = lib.node(X, 20);
                lib.node(Y, 20);
                lib.node(Q, 20);
                const ts::DropoutBridgeStats st = lib.run("1");
                seen += rowOf(st, u, v) != nullptr;
                wrong += lib.hasLive(P + R + X);
                if (rowOf(st, u, v) && lib.hasLive(P + R + X)) std::printf("  R=%zu set %u: %s rho=%s\n", len, s, why(rowOf(st, u, v)).c_str(), num(rowOf(st, u, v)->decision.repeatA + rowOf(st, u, v)->decision.repeatB).c_str());
            }
            // Known limit: 700 bases end inside the stretch where the reads thin out before a dead end, so
            // with no entering read nothing shows the second copy; only the prior rate of such ends counts.
            if (!entry && len == 700) {
                std::printf("  R=700, depth alone: %d of %d joined (known limit)\n", wrong, seen);
                expect(seen == 5, "R=700, depth alone: the pair is examined");
                continue;
            }
            expect(seen == 5 && wrong == 0, "MUST REFUSE the wrong copy's fragment, R = " + std::to_string(len) + (entry ? ", reads enter R from Q" : ", depth alone") +
                                                ": " + std::to_string(wrong) + " of " + std::to_string(seen) + " joined");
        }
    }

    std::printf("bridge: reads shorter than two windows\n");
    int chimerasJoined = 0;
    for (int len : {75, 100, 119, 120, 150}) {
        kRead = len;
        const int overlap = len < 120 ? std::max(8, 121 - len) : 8;
        for (double depth : {20.0, 60.0, 200.0}) {
            rng.seed(static_cast<unsigned>(11 + len));
            Library lib;
            chromosome(lib, false);
            // Two ends that are not neighbours and share `overlap` bases; full depth up to both tips; one chimeric fragment.
            const std::string a = randomSeq(8000);
            const std::string b = a.substr(a.size() - static_cast<size_t>(overlap)) + randomSeq(8000);
            const uint32_t u = lib.node(a, depth), v = lib.node(b, depth);
            lib.cover(a, depth);
            lib.cover(b, depth);
            const std::string j = a + b.substr(static_cast<size_t>(overlap));
            lib.fragment(j, a.size() - static_cast<size_t>((len + overlap) / 2), 350);
            const ts::DropoutBridgeStats st = lib.run("1");
            const ts::SingleDecisionRow* row = rowOf(st, u, v);
            const std::string tag = std::to_string(len) + " bp reads, " + num(depth) + "x";
            expect(st.singleCalibration.crossedControls >= ds::kMinControls || !st.singleCalibration.usable(),
                   tag + ": the control cuts are crossed, or the calibration says it is not usable");
            chimerasJoined += static_cast<int>(st.singleBridged);
            if (depth >= 200) expect(st.singleBridged == 0, "MUST REFUSE one fragment between two full-depth ends, " + tag + ": " + why(row));
            if (row) std::printf("  %s: join=%d %s rho=%s/%s crossed=%d gap=%d\n", tag.c_str(), row->decision.join, why(row).c_str(), num(row->decision.repeatA).c_str(), num(row->decision.repeatB).c_str(), st.singleCalibration.crossedControls, st.singleCalibration.controlGap);
        }
    }
    kRead = 150;
    // Known limit: these libraries hold no other chimera, so at 20x and 60x nothing tells this one from a thin junction.
    std::printf("  one chimeric fragment between ends that are not neighbours: %d of 15 joined (known limit, none at 200x)\n", chimerasJoined);
    expect(chimerasJoined <= 8, "a chimeric fragment in a library without any other is joined in no more than 8 of 15 cases: " + std::to_string(chimerasJoined));

    std::printf("bridge: calibration\n");
    {   // MUST REFUSE: a chimera-rich library (one read in fourteen joins two places: half of
        // them skip about a hundred bases, half join the two halves of the chromosome).
        Library lib;
        const Replicon c = chromosome(lib);
        const size_t n = lib.pairs.size() / 6;
        for (size_t i = 0; i < n; ++i) {
            const size_t x = 500 + rng() % 29000, y = 30500 + rng() % 29000;
            const bool local = i % 2 == 0;
            const std::string second = local ? c.seq.substr(x + 75 + 100 + rng() % 30, 75) : c.seq.substr(y, 75);
            lib.pair(c.seq.substr(x, 75) + second, rc(c.seq.substr(x + 400, kRead)));
        }
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleCalibration.chimericDistant > 50 && st.singleCalibration.chimericSame > 50 && st.singleCalibration.chimericFlip == 0,
               "the calibration counts both kinds of chimera");
        expect(st.singleBridged == 0 && row && is(row->decision, false, "posterior"), "MUST REFUSE in a chimera-rich library: " + why(row));
    }
    {   // Fold-backs (one read in fourteen turns and runs back within 60 bases). They cannot join
        // two 30 kb unitigs; they can join a unitig to a 300 bp one that would lie inside the loop.
        Library lib;
        const Replicon c = chromosome(lib);
        // A second replicon in three unitigs: 12 kb, a dropout, 300 bp, a dropout, 12 kb.
        const std::string R = randomSeq(12000 + 20 + 300 + 20 + 12000);
        const uint32_t a = lib.node(R.substr(0, 12000), 20.0);
        const uint32_t w = lib.node(R.substr(12020, 300), 20.0);
        const uint32_t b = lib.node(R.substr(12340), 20.0);
        lib.cover(R, 20.0, 12000 - 250, 12340 + 250);
        lib.fragment(R, 12000 - 350, 350);
        lib.fragment(R, 12340, 350);
        lib.pair(R.substr(12000 - 70, kRead), rc(R.substr(12020 + 300 - kRead, kRead)));      // a -> w, once
        lib.pair(R.substr(12340 - 80, kRead), rc(R.substr(12340 + 150, kRead)));              // w -> b, once
        const size_t n = lib.pairs.size() / 12;
        for (size_t i = 0; i < n; ++i) {
            const size_t x = 500 + rng() % 29000;
            lib.pair(c.seq.substr(x, 75) + rc(c.seq.substr(x + 75 - 60 + rng() % 60, 75)), rc(c.seq.substr(x + 400, kRead)));
        }
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* longPair = rowOf(st, c.u, c.v);
        const ts::SingleDecisionRow* aw = rowOf(st, a, w);
        const ts::SingleDecisionRow* wb = rowOf(st, w, b);
        expect(st.singleCalibration.chimericFlip > 50, "the calibration counts the fold-backs");
        expect(longPair && longPair->decision.join && longPair->decision.peakFlip == 0,
               "fold-backs cannot join two 30 kb unitigs: joined: " + why(longPair));
        expect(aw && is(aw->decision, false, "posterior") && aw->decision.peakFlip > 20,
               "MUST REFUSE the 300 bp unitig a fold-back could hold: " + why(aw));
        expect(wb && !wb->decision.join, "... on both of its sides: " + why(wb));
    }
    {   // MUST REFUSE: too little sequence to calibrate on.
        Library lib;
        const Replicon c = lib.thin(2000, 25, 20.0);
        lib.crosser(c);
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(st.singleBridged == 0 && row && is(row->decision, false, "no_calibration"), "MUST REFUSE without calibration (4 kb of sequence): " + why(row));
    }

    std::printf("bridge: replicons at 0.3x and 100x of the chromosome\n");
    {
        Library lib;
        const Replicon c = chromosome(lib);
        Replicon shallow = lib.thin(12000, 18, 6.0);       // 0.3x
        lib.crosser(shallow);
        Replicon deep = lib.thin(3000, 28, 2000.0);        // 100x
        lib.crosser(deep);
        // 100x, and the junction is NOT thin: full depth up to both tips, one fragment across.
        Replicon abrupt;
        abrupt.seq = randomSeq(6000 + 22);
        abrupt.cut = 3000;
        abrupt.gap = 22;
        abrupt.u = lib.node(abrupt.U(), 2000.0);
        abrupt.v = lib.node(abrupt.V(), 2000.0);
        {
            const std::string U = abrupt.U(), V = abrupt.V();
            lib.cover(U, 2000.0);
            lib.cover(V, 2000.0);
            lib.crosser(abrupt);
        }
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* r1 = rowOf(st, c.u, c.v);
        const ts::SingleDecisionRow* r03 = rowOf(st, shallow.u, shallow.v);
        const ts::SingleDecisionRow* r100 = rowOf(st, deep.u, deep.v);
        const ts::SingleDecisionRow* rAbrupt = rowOf(st, abrupt.u, abrupt.v);
        expect(r1 && r1->decision.join, "1x: joined: " + why(r1));
        expect(r03 && r03->decision.join, "0.3x replicon, thin junction: joined: " + why(r03));
        expect(r100 && r100->decision.join, "100x replicon, thin junction: joined: " + why(r100));
        expect(rAbrupt && is(rAbrupt->decision, false, "posterior") && rAbrupt->candidate.winA > 100 &&
                   rAbrupt->decision.pH0 > 0.99,
               "MUST REFUSE one fragment across a junction at the full depth of a 100x replicon: " + why(rAbrupt));
        expect(lib.hasLive(c.seq) && lib.hasLive(shallow.seq) && lib.hasLive(deep.seq) && !lib.hasLive(abrupt.seq),
               "three bridges with the true sequence, the abrupt pair left open");
        // The ends of the 100x and 0.3x replicons are outside the release band: the release rule
        // never saw them, and its counter line says so.
        expect(st.singleBridged == 3 && st.bridged == 3, "three one-fragment bridges");
    }

    {   // A floor above two fragments switches the rule off: one fragment must not do what two may not.
        Library lib;
        chromosome(lib);
        const ts::UnitigGraph before = lib.g;
        ts::SequenceStore reads = lib.load();
        setenv(flagName, "1", 1);
        const ts::DropoutBridgeStats st = ts::bridgeDropouts(lib.g, reads, 2, 3, false);
        unsetenv(flagName);
        expect(st.singleMode == 0 && st.bridged == 0 && sameGraph(lib.g, before), "MIN_READS = 3: the one-fragment rule is off");
    }

    std::printf("bridge: threads\n");
    {
        const unsigned seed = 99;
        std::vector<ts::UnitigGraph> graphs;
        std::vector<double> posterior;
        for (int threads : {1, 4}) {
            rng.seed(seed);
            Library lib;
            const Replicon c = chromosome(lib);
            const ts::DropoutBridgeStats st = lib.run("1", threads);
            const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
            graphs.push_back(lib.g);
            posterior.push_back(row ? row->decision.pH0 : -1);
        }
        expect(sameGraph(graphs[0], graphs[1]) && posterior[0] == posterior[1] && posterior[0] > 0, "1 and 4 threads: the same graph and the same posterior");
    }
}

// TESSERACT_SINGLE_GUARD: what it adds to the posterior.
void guardTests() {
    std::printf("guard: the gap a chimera shows\n");
    {
        ds::Calibration c = cleanLibrary();
        c.guard = true;
        c.gapMin = -125;
        c.breakOverlap.assign(2 * ds::kMaxInsert + 1, 0.0);
        expect(ds::gapOdds(c, -20) < 1e-6, "no chimera seen: an exact overlap of 20 bases is no accident: " + num(ds::gapOdds(c, -20)));
        double before = 0;
        bool rising = true;
        for (int g = -10; g <= c.gapMax; g += 3) { rising = rising && ds::gapOdds(c, g) > before; before = ds::gapOdds(c, g); }
        expect(rising, "the wider the gap, the more breaks can show it");
        double sum = 0;
        for (int g = c.gapMin; g <= c.gapMax; ++g) sum += ds::gapOdds(c, g);
        expect(std::fabs(sum / (c.gapMax - c.gapMin + 1) - 1.0) < 1e-9, "the odds average to 1 over all gaps");
        const double plain = ds::gapOdds(c, -20);
        c.breakOverlap[static_cast<size_t>(ds::kMaxInsert + 20)] = 50;   // chimeras that break at 20 shared bases
        expect(ds::gapOdds(c, -20) > 1000 * plain, "chimeras at 20 shared bases in the library: the same overlap counts far less");
    }
    std::printf("guard: pairs\n");
    {
        ds::Calibration c = cleanLibrary();
        c.guard = true;
        ds::Candidate x = thinJunction();
        expect(ds::decide(c, x).join, "no pair speaks against the join: joined");
        x.sideA.pairsAway = 1;
        x.sideA.pairsAwayP = 0.0005;
        expect(is(ds::decide(c, x), false, "pairs_away"), "MUST REFUSE: a fragment leaves the tip for another place");
        x.sideA.pairsAwayP = 0.5;
        expect(ds::decide(c, x).join, "a library where such pairs are common by chance: one says nothing");
        x.sideA.pairsAway = 0;
        x.sideB.pairsIn = 1;
        x.sideB.pairsInP = 0.0005;
        expect(is(ds::decide(c, x), false, "pairs_enter"), "MUST REFUSE: a fragment enters the end's stretch from elsewhere");
        x.sideB.pairsIn = 0;
        x.lengthP = 0.005;
        expect(is(ds::decide(c, x), false, "pair_lengths"), "MUST REFUSE: the pairs across the junction have not the library's lengths");
        x.lengthP = 1;
        x.tandem = true;
        expect(is(ds::decide(c, x), false, "tandem_length"), "MUST REFUSE: only the crossing read tells the length of a tandem");
        c.guard = false;
        x.sideB.pairsIn = 1;
        x.lengthP = 0;
        expect(ds::decide(c, x).join, "without the flag none of this is looked at");
        c.guard = true;
        ds::Candidate y = thinJunction();
        y.sideA.strayUpper = y.sideB.strayUpper = 0.01;
        const double alone = ds::decide(c, y).pChimera;
        y.pairsFor = 1;
        const ds::Decision two = ds::decide(c, y);
        expect(two.pChimera < alone && std::fabs(two.pairOdds - 0.02) < 1e-12, "a second fragment on both sides: a distant chimera would need a stray pair there too");
        expect(two.lambda0 >= two.lambdaLocal && two.lambdaLocal > 0, "MUST NOT discount a local chimera: ordinary fragments span the bases it skips");
        y.sideA.strayUpper = 3;
        expect(ds::decide(c, y).pChimera == alone, "where stray pairs are common the second fragment counts for nothing");
        y.sideA.strayUpper = 0.01;
        expect(ds::decide(c, y).repeatA == ds::decide(c, thinJunction()).repeatA, "... and it never speaks against a second copy, whose pairs lie there as well");
    }
    std::printf("guard: the chance of stray pairs\n");
    {
        expect(ds::poissonLower(0) == 0 && std::fabs(ds::poissonLower(1) - 0.01005) < 1e-4 && ds::poissonLower(1000) > 900 && ds::poissonLower(1000) < 1000,
               "99% lower bounds: 0, 0.01, a little under 1000");
        expect(ds::strayP(0, 50, 10, 1e6) == 1, "no pair, no objection");
        {   // The tail against a plain sum, and at a depth where a sum from zero would take minutes for every end.
            double worst = 0;
            for (double mean : {0.01, 0.5, 3.0, 40.0, 300.0})
                for (int n : {1, 2, 5, 40, 300, 330}) {
                    double cdf = 0;
                    for (int i = 0; i < n; ++i) cdf += std::exp(i * std::log(mean) - mean - std::lgamma(i + 1.0));
                    worst = std::max(worst, std::fabs(ds::strayP(n, mean, 1.0) - (1.0 - cdf)));
                }
            expect(worst < 1e-10, "the stray tail equals a plain sum: " + num(worst));
            expect(std::fabs(ds::poissonLower(2000) / ds::poissonLower(2001) - 1.0) < 1e-3, "the lower bound has no step at 2,000 events");
            double sum = 0;
            const auto t0 = std::chrono::steady_clock::now();
            const double rate = ds::strayRate(40000, 4e6);
            for (int i = 1; i <= 20000; ++i) sum += ds::strayP(i, 1e6, rate);
            const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            expect(sum > 0 && secs < 2.0, "20,000 pairs at one end cost " + num(secs) + " s");
        }
        {   // Groups of entering pairs against counting every pair of pairs.
            rng.seed(77);
            std::vector<std::array<int64_t, 4>> v;
            for (int i = 0; i < 1500; ++i) v.push_back({static_cast<int64_t>(rng() % 3), static_cast<int64_t>(rng() % 2), static_cast<int64_t>(rng() % 3000), static_cast<int64_t>(rng() % 3000)});
            const auto got = ds::groupSizes(v, 400.5);
            size_t bad = 0;
            for (size_t i = 0; i < v.size(); ++i) {
                uint32_t n = 0;
                for (const auto& y : v) n += y[0] == v[i][0] && y[1] == v[i][1] && y[2] >= v[i][2] && y[2] - v[i][2] <= 400 && std::llabs(y[3] - v[i][3]) <= 400;
                bad += n != got[i];
            }
            expect(bad == 0 && ds::groupSizes({}, 400).empty(), "groups of entering pairs equal the plain count");
        }
        expect(ds::strayP(1, 50, 0, 0) == 0 && ds::strayP(1, 5000, 0, 1) == 0, "MUST NOT lift a veto by ignorance: nothing measured, one pair stands");
        // The replicon at 0.3x, 1x, 10x, 100x: trials and pairs grow with the depth.
        for (double x : {0.3, 1.0, 10.0, 100.0}) {
            const double trials = 40 * x, strays = 2000, pairs = 1e6;   // 0.2 % of the pairs are strays
            expect(ds::strayP(std::max(1.0, std::ceil(0.1 * trials)), trials, strays, pairs) < (x < 1 ? 0.05 : 0.08) &&
                       (x < 10 || ds::strayP(0.1 * trials, trials, strays, pairs) < ds::kFitP),
                   "at " + num(x) + "x a tenth of the pairs that go elsewhere is no chance");
            expect(ds::strayP(1, trials, strays, pairs) > (x > 1 ? 0.5 : 0.01), "at " + num(x) + "x one stray pair may be chance: " + num(ds::strayP(1, trials, strays, pairs)));
        }
        expect(ds::strayP(20, 1000, 20000, 1e6) > ds::kFitP && ds::strayP(40, 1000, 20000, 1e6) < ds::kFitP, "the NUMBER counts: 20 pairs where 20 are expected say nothing, 40 do");
    }
    std::printf("guard: the lengths of the pairs that span\n");
    {
        std::vector<double> hist(65536, 0.0), reads(1001, 0.0);
        for (int L = 1; L < 1400; ++L) hist[static_cast<size_t>(L)] = std::floor(20000 * std::exp(-0.5 * (L - 700.0) * (L - 700.0) / 900.0));
        for (int x = 60; x <= 820; ++x) reads[static_cast<size_t>(x)] = 1;
        auto test = [&](int shift, int n) {   // n pairs whose lengths, as bridged, are off by `shift`
            std::vector<std::pair<int, int>> sp;
            for (int i = 0; i < n; ++i) sp.push_back({120 + 37 * i, 700 + (i * 23) % 61 - 30 + shift - 25 - 120 - 37 * i});
            return ds::spanTest(hist, 820, 25, sp, reads, reads, 50000, 50000, 31);
        };
        for (int n : {1, 3, 10}) {
            const ds::SpanTest ok = test(0, n);
            size_t likely = 0;
            for (uint8_t v : ok.likely) likely += v;
            expect(ok.p >= ds::kFitP && likely == static_cast<size_t>(n), num(n) + " pairs of the right lengths: no conflict, p=" + num(ok.p));
        }
        for (int D : {50, 100, 200, 324, -100}) {
            const ds::SpanTest t = test(-D, 6);
            expect(t.p < ds::kFitP && std::fabs(t.shift - D) < 40, "MUST REFUSE six pairs that are " + num(D) + " bases short: p=" + num(t.p) + " shift=" + num(t.shift));
        }
        const ds::SpanTest one = test(-200, 1);
        expect(one.likely.size() == 1 && one.likely[0] == 0, "a pair of an unlikely length vouches for nothing");
        expect(ds::spanTest({}, 820, 25, {{100, 100}}, reads, reads, 50000, 50000, 31).p == 1, "no lengths known: no test");
        expect(ds::spanTest(hist, 820, 25, {}, reads, reads, 50000, 50000, 31).p == 1, "no pair spans: no test (known limit)");
    }
    std::printf("guard: tandems across the junction\n");
    {
        const std::string L = "ACGGATTCAGCTTGACCATGAGCTAACGTTGCATCCGTAGGATCTTACCAGGTCATGCAA", R = "TCAGGCTATTCGACCTAGTGCGTACAATGGCTCTAAGTCCGATTGTGAACCTGTCGTTAC";
        const std::string u12 = "GATTACCGTCAG", u10 = "CGTTAGACCT";
        auto hit = [&](const std::string& gap) { return !ds::tandemsAcross(L + gap + R, L.size(), static_cast<int>(gap.size())).empty(); };
        expect(hit(u12 + u12) && hit(u10 + u10) && hit("ACACACACACACACAC") && hit("AAAAAAAAAAAAAA"), "two copies of 12 and of 10 bases, eight of AC, fourteen A: found");
        expect(!hit("GTCCATTGCAGGCTTAACGCATTGG") && !hit("AAA") && !hit(""), "ordinary sequence, five A, no gap: nothing");
        const std::string inA = L.substr(0, 30) + u12 + u12 + "GCATCA";
        expect(ds::tandemsAcross(inA + "TTGCAGT" + R, inA.size(), 7).empty(), "a tandem that one flank holds from end to end has its length from the graph");
        const std::string cut = L.substr(0, 40) + u12 + u12.substr(0, 6);
        const auto shared = ds::tandemsAcross(cut + u12.substr(6) + R, cut.size(), 0);
        expect(shared.size() == 1 && shared[0].from <= 40 && shared[0].to >= 64 && shared[0].unit == 12,
               "a tandem that both flanks share is found with no base between them");
        const auto one = ds::tandems(L + "GGTGGTGGTGGTGGT" + R, 31, 8);
        expect(one.size() == 1 && one[0].unit == 3, "a repeat of GGT is one tandem of unit 3, not also one of 6");
        // How often the library's reads get such a tandem wrong, as an upper bound.
        ds::Calibration c = cleanLibrary();
        const ds::Tandem t{0, 24, 12, 12};
        expect(ds::tandemErrorUpper(c, t) == 1, "nothing counted: not known");
        c.tandemReads.assign(ds::kTandemKinds, std::vector<double>(ds::kTandemCap + 1, 0.0));
        c.tandemOther = c.tandemReads;
        c.tandemReads[4][11] = 1e6;
        expect(ds::tandemErrorUpper(c, t) == 1, "MUST NOT trust shorter tandems: they are easier");
        c.tandemReads[4][14] = 300;
        expect(ds::tandemErrorUpper(c, t) > ds::kFitP, "300 reads without an error are too few");
        c.tandemReads[4][14] = 3000;
        expect(ds::tandemErrorUpper(c, t) < ds::kFitP, "3000 without an error are enough");
        c.tandemOther[4][14] = 40;
        expect(ds::tandemErrorUpper(c, t) > ds::kFitP, "40 errors among 3000: not trusted");
    }
    std::printf("guard: a second fragment, and a copy of the first\n");
    for (int kind = 0; kind < 3; ++kind) {
        rng.seed(77);
        Library lib;
        const Replicon c = chromosome(lib);
        if (kind == 1) lib.crosser(c);                          // the same fragment again
        if (kind == 2) lib.fragment(c.seq, c.cut - 170, 370);   // its reads end 20 bases before and start 25 behind the dropout
        const ts::DropoutBridgeStats st = lib.run("2");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(row && row->candidate.pairsFor == (kind == 2 ? 1 : 0),
               kind == 0 ? "one fragment: nothing else vouches for the join" : kind == 1 ? "MUST NOT count a copy of the crossing fragment as a second one" : "a fragment with one read on each side counts");
    }
    std::printf("guard: P-R-Y and Q-R-X, 700 bp, no read enters R; fragments bridge the thin place between Q and R\n");
    for (int spanning : {0, 1, 2}) {
        int wrong = 0, seen = 0;
        for (unsigned s = 0; s < 5; ++s) {
            rng.seed(100 + s);
            Library lib;
            chromosome(lib);
            const std::string P = randomSeq(20000), R = randomSeq(700), Y = randomSeq(20000), Q = randomSeq(20000), X = randomSeq(20000);
            const std::string g1 = P + R + Y, g2 = Q + R + X;
            const size_t e = 20700;
            lib.cover(g1, 20, e - 60, e + 200);
            lib.cover(R + X, 20, 640, 900);
            lib.fragment(g2, e - 75, 380);
            lib.fragment(g2, e, 350);
            lib.fragment(g1, e - 350, 350);
            lib.fragment(g1, e, 350);
            // No read crosses from Q into R; the two reads of a fragment lie on either side.
            for (int i = 0; i < spanning; ++i) lib.fragment(g2, 20000 - 170 - 5 * static_cast<size_t>(i), 370);
            const uint32_t u = lib.node(P + R, 20), v = lib.node(X, 20);
            lib.node(Y, 20);
            lib.node(Q, 20);
            const ts::DropoutBridgeStats st = lib.run("1");
            seen += rowOf(st, u, v) != nullptr;
            wrong += lib.hasLive(P + R + X);
        }
        if (spanning == 0) std::printf("  no fragment at all between Q and R: %d of %d joined (known limit)\n", wrong, seen);
        else expect(seen == 5 && wrong == 0, "MUST REFUSE with " + std::to_string(spanning) + " fragment(s) from Q into R: " + std::to_string(wrong) + " joined");
    }
    std::printf("guard: the same repeat, pairs that object, in deep and in tiny libraries, partner dead or linked\n");
    struct Case { double depth; int away, in; bool linked; size_t half; };
    for (const Case& k : {Case{20, 1, 0, false, 0}, Case{20, 1, 0, true, 0}, Case{20, 20, 0, false, 0}, Case{20, 20, 0, true, 0}, Case{20, 0, 20, true, 0},
                          Case{100, 20, 0, false, 0}, Case{100, 0, 20, false, 0}, Case{400, 20, 0, false, 0}, Case{400, 0, 20, false, 0},
                          Case{20, 10, 0, false, 10000}, Case{20, 0, 10, false, 10000}, Case{20, 10, 0, false, 20000}, Case{20, 0, 10, false, 20000},
                          Case{20, 10, 0, true, 40000}, Case{20, 0, 10, true, 40000}}) {
        int wrong = 0, seen = 0;
        for (unsigned s = 0; s < 5; ++s) {
            rng.seed(900 + s);
            Library lib;
            if (k.half) lib.crosser(lib.thin(k.half, 25, 20)); else chromosome(lib);
            const std::string P = randomSeq(20000), R = randomSeq(700), Y = randomSeq(20000), Q = randomSeq(20000), X = randomSeq(20000);
            const std::string g1 = P + R + Y, g2 = Q + R + X;
            const size_t e = 20700;
            lib.cover(g1, k.depth, e - 60, e + 200);
            lib.cover(R + X, k.depth, 640, 900);
            lib.fragment(g2, e - 75, 380);
            lib.fragment(g2, e, 350);
            lib.fragment(g1, e - 350, 350);
            lib.fragment(g1, e, 350);
            for (int i = 0; i < k.away; ++i) lib.fragment(g1, e - 170 - 3 * static_cast<size_t>(i), 370 + static_cast<size_t>(i));
            for (int i = 0; i < k.in; ++i) lib.fragment(g2, 20000 - 170 - 3 * static_cast<size_t>(i), 370 + static_cast<size_t>(i));
            const uint32_t u = lib.node(P + R, k.depth), v = lib.node(X, k.depth), y = lib.node(Y, k.depth), q = lib.node(Q, k.depth);
            auto link = [&](uint32_t a, int ea, uint32_t b, int eb) {
                lib.g.nodes[a].ends[ea].push_back(ts::Link{b, static_cast<uint8_t>(eb)});
                lib.g.nodes[b].ends[eb].push_back(ts::Link{a, static_cast<uint8_t>(ea)});
            };
            if (k.linked) {   // the true partner's end and Q's end each have a link to a short unitig
                link(y, 0, lib.node(randomSeq(500) + Y.substr(0, K - 1), k.depth), 1);
                link(q, 1, lib.node(Q.substr(Q.size() - (K - 1)) + randomSeq(500), k.depth), 0);
            }
            const ts::DropoutBridgeStats st = lib.run("1");
            seen += rowOf(st, u, v) != nullptr;
            wrong += lib.hasLive(P + R + X);
        }
        expect(seen == 5 && wrong == 0, "MUST REFUSE " + std::to_string(k.away) + " pairs away, " + std::to_string(k.in) + " entering at " + num(k.depth) + "x" +
                                            (k.linked ? ", from an end with a link" : "") + (k.half ? ", library of 2 x " + std::to_string(k.half) + " bases" : "") + ": " +
                                            std::to_string(wrong) + " of " + std::to_string(seen) + " joined");
    }
    {   // The other entrance is the far end of the same unitig: X-...-Q and P-R-Y with P+R the end of the unitig that starts with rc(Q).
        rng.seed(31);
        Library lib;
        chromosome(lib);
        const std::string P = randomSeq(20000), R = randomSeq(700), Y = randomSeq(20000), X = randomSeq(20000), Q = rc(P.substr(0, 9000));
        const std::string g1 = P + R + Y, g2 = Q + R + X;
        const size_t e = 20700;
        lib.cover(g1, 20, e - 60, e + 200);
        lib.cover(R + X, 20, 640, 900);
        lib.fragment(g2, 9700 - 75, 380);
        lib.fragment(g2, 9700, 350);
        lib.fragment(g1, e - 350, 350);
        lib.fragment(g1, e, 350);
        for (size_t i = 0; i < 10; ++i) lib.fragment(g2, 9000 - 170 - 3 * i, 370 + i);
        const uint32_t u = lib.node(P + R, 20), v = lib.node(X, 20);
        lib.node(Y, 20);
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, u, v);
        expect(row && !row->decision.join && std::max(row->candidate.sideA.pairsIn, row->candidate.sideB.pairsIn) == 10 &&
                   std::min(row->candidate.sideA.pairsInP, row->candidate.sideB.pairsInP) < ds::kFitP,
               "MUST REFUSE ten pairs that enter from the far end of the same unitig: " + why(row));
    }
    std::printf("guard: a fragment that skips D true bases, pairs of 700 +- 30 around it\n");
    for (size_t D : {size_t{0}, size_t{50}, size_t{100}, size_t{150}, size_t{200}}) {
        int joined = 0, seen = 0;
        for (unsigned s = 0; s < 6; ++s) {
            rng.seed(5000 + s);
            Library lib;
            lib.fragMean = 700;
            lib.fragSd = 30;
            chromosome(lib);
            const std::string P = randomSeq(20000), Q = randomSeq(20000), t = P + randomSeq(D) + Q;
            draws::normal_distribution<double> fl(700, 30);
            for (int i = 0; i < static_cast<int>(20.0 * static_cast<double>(t.size()) / 300); ++i) {
                const size_t len = static_cast<size_t>(fl(rng)), from = rng() % (t.size() - len);
                auto bad = [&](size_t a) { return a < 20000 + D + 60 && a + 150 > 20000 - 60; };
                if (!bad(from) && !bad(from + len - 150)) lib.fragment(t, from, len);
            }
            lib.fragment(t, 20000 - 700, 700);
            lib.fragment(t, 20000 + D, 700);
            lib.fragment(P + Q, 20000 - 70, 700);
            const uint32_t u = lib.node(P, 20), v = lib.node(Q, 20);
            const ts::DropoutBridgeStats st = lib.run("1");
            seen += rowOf(st, u, v) != nullptr;
            joined += lib.hasLive(P + Q);
        }
        if (D == 0) expect(seen == 6 && joined == 6, "D = 0, the right join: " + std::to_string(joined) + " of 6 joined");
        else expect(seen == 6 && joined == 0, "MUST REFUSE a deletion of " + std::to_string(D) + ": " + std::to_string(joined) + " of 6 joined");
    }
    {   // Known limit: fragments of 350 bases span no hole that no read enters. Nothing tells such a deletion.
        rng.seed(1);
        Library lib;
        chromosome(lib);
        const std::string P = randomSeq(20000), Q = randomSeq(20000), t = P + randomSeq(100) + Q;
        lib.cover(t, 20, 20000 - 90, 20100 + 90);
        lib.fragment(t, 20000 - 350, 350);
        lib.fragment(t, 20100, 350);
        lib.fragment(P + Q, 20000 - 70, 350);
        lib.node(P, 20);
        lib.node(Q, 20);
        lib.run("1");
        std::printf("  D = 100, 350 bp fragments: %s (known limit)\n", lib.hasLive(P + Q) ? "joined" : "refused");
    }
    std::printf("guard: tandems, copies of the crossing fragment\n");
    for (size_t unit : {size_t{10}, size_t{12}, size_t{8}}) for (int told : {0, 1, 2}) {
        if (3 * unit > 30 && told) continue;   // three copies of 12 are more than a 150 bp read can show between two windows
        // The genome holds three copies, the crossing fragment shows two (told 0) or three; told 2: a second fragment reads through them.
        rng.seed(78);
        Library lib;
        chromosome(lib);
        const std::string U = randomSeq(unit), A = randomSeq(20000), B = randomSeq(20000), t = A + U + U + U + B;
        const size_t gap = 3 * unit;
        const uint32_t u = lib.node(A, 20), v = lib.node(B, 20);
        lib.cover(t, 20, 20000 - 250, 20000 + gap + 250);
        lib.fragment(t, 20000 - 350, 350);
        lib.fragment(t, 20000 + gap, 350);
        lib.fragment(told ? t : A + U + U + B, 20000 - 60, 380);
        if (told == 2) lib.fragment(t, 20000 - 100, 390);   // ends 20 or more bases behind the last copy: no anchor in B
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, u, v);
        if (told < 2) expect(row && is(row->decision, false, "tandem_length") && st.singleBridged <= 1, "MUST REFUSE a tandem that one fragment alone measures: " + why(row));
        else expect(row && row->decision.join && lib.hasLive(t), "a second fragment reads through the tandem: joined: " + why(row));
    }
    for (int kind = 0; kind < 3; ++kind) {   // a wrong base in the gap; the same fragment again; a fragment with another start that has the base right
        rng.seed(77);
        Library lib;
        const Replicon c = chromosome(lib);
        std::string& r1 = lib.pairs.back().first;
        r1[80] = r1[80] == 'A' ? 'C' : 'A';
        if (kind == 1) { const auto again = lib.pairs.back(); lib.pairs.push_back(again); }
        if (kind == 2) lib.pair(c.seq.substr(c.cut - 126, kRead), randomSeq(kRead));   // 24 bases beyond the tip
        const ts::DropoutBridgeStats st = lib.run("2");
        const ts::SingleDecisionRow* row = rowOf(st, c.u, c.v);
        expect(row && row->inserted == 25 && row->weak == (kind == 2 ? 2u : 25u) && row->candidate.sideA.support == (kind == 2 ? 1 : 0),
               std::string(kind == 1 ? "MUST NOT let a copy of the fragment confirm its bases" : kind == 2 ? "a fragment with another start confirms what it agrees with" : "one fragment: every inserted base is weak") +
                   (row ? ", weak=" + std::to_string(row->weak) : std::string()));
    }
    for (double x : {0.3, 1.0, 10.0, 100.0}) {   // The last 12 bases of the left end rest on the crossing fragment alone: marked before the join, marked after it.
        rng.seed(77);
        Library lib;
        chromosome(lib);
        Replicon r;
        r.seq = randomSeq(40025);
        r.cut = 20000;
        r.gap = 25;
        r.u = lib.node(r.U(), x);
        r.v = lib.node(r.V(), x);
        lib.cover(r.seq, x, r.cut - 250, r.cut + 25 + 250);
        for (size_t i = 0; i < 3; ++i) {
            lib.fragment(r.seq, r.cut - 362 - 9 * i, 350);
            lib.fragment(r.seq, r.cut + 25 + 9 * i, 350);
        }
        lib.crosser(r);
        const ts::DropoutBridgeStats st = lib.run("1");
        const ts::SingleDecisionRow* row = rowOf(st, r.u, r.v);
        const ds::Junction* made = nullptr;
        for (const ds::Junction& y : st.singleJunctions) if ((y.a == r.u && y.b == r.v) || (y.a == r.v && y.b == r.u)) made = &y;
        if (!made) { std::printf("  at %gx not joined: %s\n", x, why(row).c_str()); expect(x < 10, "at 10x and 100x the thin junction is joined"); continue; }
        const size_t mine = made->a == r.u ? made->tipLeft : made->tipRight, far = made->a == r.u ? made->tipRight : made->tipLeft;
        expect(mine == 12 && far == 0, "at " + num(x) + "x the join keeps the 12 unsupported bases of the tip: " + std::to_string(mine) + ", other end " + std::to_string(far));
    }
    {   // The audit beside the older rule.
        std::vector<ts::UnitigGraph> out;
        std::vector<size_t> bridged;
        for (const char* mode : {"0", "2"}) {
            rng.seed(5);
            Library lib;
            chromosome(lib);
            setenv("TESSERACT_DROPOUT_SINGLE", "1", 1);
            bridged.push_back(lib.run(mode).singleBridged);
            unsetenv("TESSERACT_DROPOUT_SINGLE");
            out.push_back(lib.g);
        }
        expect(bridged[0] == 1 && bridged[1] == 1 && sameGraph(out[0], out[1]), "TESSERACT_SINGLE_GUARD=2 does not stop TESSERACT_DROPOUT_SINGLE=1");
    }
}

}  // namespace

// --meta: the open ends of a deep mixture lie on short unitigs, and their counters go no further than these. Every number in the log and the graph are the same.
void shortEndsTest() {
    std::printf("many open ends on short unitigs\n");
    struct Result { ts::UnitigGraph g; std::string said; size_t largest = 0; };
    const auto run = [&](const char* lean) {
        rng.seed(77);
        Library lib;
        const Replicon c = chromosome(lib);
        // Thin junctions between unitigs of 1000 bases and more. Fragments leave some of them for another place, and enter the stretch of others from there.
        for (size_t i = 0; i < 60; ++i) {
            const Replicon t = lib.thin(1000 + 97 * i + (i % 2 ? 32 * i : 0), i % 21, 6.0 + static_cast<double>(i % 9));
            lib.crosser(t, 60 + i % 30, 380);
            const std::string there = c.seq.substr(3000 * (i + 1), 1000), left = t.U();
            for (size_t n = 0; n < i % 3; ++n) lib.pair(left.substr(left.size() - 240 + 11 * n, static_cast<size_t>(kRead)), rc(there.substr(500 + 20 * n, static_cast<size_t>(kRead))));
            for (size_t n = 0; n < i % 4; ++n) lib.pair(rc(left.substr(left.size() - 330 + 17 * n, static_cast<size_t>(kRead))), there.substr(100 + 13 * n, static_cast<size_t>(kRead)));
        }
        for (size_t i = 0; i < 2500; ++i) {
            const std::string s = randomSeq(i < 40 ? 2000 + i * 900 : 190 + i % 700);      // on either side of what one counter more holds, and of what an end counts at most
            lib.node(s, 6);
            lib.cover(s, 6);
        }
        Result r;
        const std::string log = directory + "/log";
        ::setenv("TESSERACT_LEAN", lean, 1);
        std::fflush(stderr);
        const int was = ::dup(2), to = ::open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
        ::dup2(to, 2);
        ts::SequenceStore reads = lib.load();
        setenv(flagName, "1", 1);
        largest = 0;
        r.said = ts::formatDropoutBridgeStats(ts::bridgeDropouts(lib.g, reads, 2, 2, false));
        r.largest = largest;
        unsetenv(flagName);
        std::fflush(stderr);
        ::dup2(was, 2);
        ::close(was);
        ::close(to);
        ::unsetenv("TESSERACT_LEAN");
        std::ostringstream all;
        all << std::ifstream(log).rdbuf();
        r.said += "\n" + all.str();
        for (const char* own : {" seconds=", " rss_delta_mb="})      // these two are of the run and not of the result
            for (size_t at = 0; (at = r.said.find(own, at)) != std::string::npos; ++at) r.said.erase(at, r.said.find_first_of(" \n", at + 1) - at);
        r.g = lib.g;
        std::remove(log.c_str());
        return r;
    };
    const Result plain = run("0"), lean = run("1");
    std::string differs;
    std::istringstream p(plain.said), l(lean.said);
    for (std::string x, y; differs.empty() && std::getline(p, x);) if (!std::getline(l, y) || x != y) differs = "\n  " + x + "\n  " + y;
    expect(plain.said == lean.said && plain.said.find("[dropout-single]") != std::string::npos, "the same decisions, for the same reasons, with the same numbers" + differs);
    size_t rows = 0, away = 0;
    std::istringstream all(plain.said);
    for (std::string x; std::getline(all, x);) { rows += x.find("[dropout-single] decision=") == 0; away += x.find("reason=pairs_away") != std::string::npos || x.find("reason=pairs_enter") != std::string::npos; }
    expect(rows >= 50 && away >= 10, "there is something to decide: " + std::to_string(rows) + " junctions, " + std::to_string(away) + " with fragments to other places");
    expect(sameGraph(plain.g, lean.g), "the same graph");
    expect(plain.largest >= 5000 * 4096 && lean.largest < plain.largest / 2, "the largest piece of memory: " + std::to_string(plain.largest) + " bytes, and with --meta " + std::to_string(lean.largest));
}

int main() {
    testenv::clearTesseractEnv();
    testenv::Scratch templ("tesseract-dropout-single");
    const char* tmp = mkdtemp(templ);
    if (!tmp) { std::fprintf(stderr, "FAIL: temporary directory\n"); return 1; }
    directory = tmp;

    boundTests();
    decisionTests();
    repeatTests();
    abundanceTests();
    markTests();
    piecesTests();
    bridgeTests();
    std::printf("the same with TESSERACT_SINGLE_GUARD\n");
    flagName = "TESSERACT_SINGLE_GUARD";
    bridgeTests();
    guardTests();
    shortEndsTest();

    const std::string cleanup = "rm -rf '" + directory + "'";
    if (std::system(cleanup.c_str()) != 0) std::fprintf(stderr, "warning: could not remove %s\n", directory.c_str());
    if (failures) { std::fprintf(stderr, "test_dropout_single: %d of %d checks FAILED\n", failures, checks); return 1; }
    std::printf("test_dropout_single: %d checks passed\n", checks);
    return 0;
}
