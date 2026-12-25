// v1.8 SC: the self-calibration stage v1 (src/strand_evidence.{h,cpp}, src/selfcal.{h,cpp}, and the
// decisions they drive in src/graph*.cpp).
//
//   1. Orientation: a unitig merged from parts facing opposite ways is counted per k-mer in ITS
//      spelling; reversing the spelling swaps forward and reverse and nothing else; a one-strand error
//      run in each of two parts that face opposite ways is still one-strand (block-wise minor strand),
//      where the pooled forward/reverse counts are balanced.
//   2. The Bayes factor depends on the number of reads: five reads on one strand are undecided, forty
//      are an error; a balanced arm is real from five reads on; BF falls as reads accumulate on one strand.
//   3. The gate (short single-copy unitigs at arm size, one-sided): a clean synthetic library fits and
//      opens it; a strand-skewed, a single-strand, a LOCUS-skewed (long unitigs balanced, short ones
//      one-strand) and a shallow library close it, and a closed gate still lets a REAL call protect an
//      arm while it pops nothing the release would not; a q05 of 0.2 to 0.3 is the flat fallback.
//      Also: the classifier in the regime fitted on E. coli library 2 (kappa 93, eps 0.01): a leaky arm is undecided.
//   4. popBubbles: a REAL arm (balanced) at ratio 0.25 is never popped (release pops it at 0.3); an ERROR
//      arm (one strand) at 0.45 is popped (release keeps it); an UNDECIDED arm is popped at 0.167 and
//      kept at 0.25; the floor pops any class at 0.04; switches off (no Rung, or the switch off) = release.
//   5. Collapsed-core veto (removePathBulges): an error-class exit of a core that keeps both ends
//      branching without it goes; with only two exits the veto stands; a real exit is kept.
//   6. Tips and connectors: a balanced tip/connector is not cut by the RELATIVE coverage rule above the
//      floor, a one-strand one is cut above the release ratio (tip cap 0.5, connector cap 0.3), and an
//      absolute-bound (chimera) cut is NEVER vetoed, balanced or not; no relative rule in the release = no
//      strand connector cut. An undecided popBubbles pop does not remove an exit of a collapsed core.
//   9. Isolation and scope: the ladder writes no ledger row and leaves the counters as they were; a
//      library with no paired reads builds no table.
//   7. The flags: unset = off; SELFCAL = the three switches; tunables read only when a switch is on.
#include <unistd.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

#include "graph.h"
#include "ledger.h"
#include "seqio.h"
#include "selfcal.h"
#include "spades_graph_fixture.h"
#include "strand_evidence.h"
#include "test_env.h"
#include "v18_flags.h"

using namespace ts;
using sgf::expect;

namespace {

struct SiteCounts_ { uint64_t eval, pe, cv, cb; };
const int kK = 21;

std::string rcs(const std::string& s) { return reverseComplement(s); }

// nF reads of `s` as it is spelled and nR reads of its reverse complement, every k-mer once per read.
void feed(strand::Table& t, const std::string& s, int nF, int nR) {
    for (int i = 0; i < nF; ++i) t.countRead(s.data(), s.size());
    const std::string r = rcs(s);
    for (int i = 0; i < nR; ++i) t.countRead(r.data(), r.size());
}

std::unique_ptr<strand::Table> makeTable(const UnitigGraph& g) {
    std::unique_ptr<strand::Table> t(new strand::Table());
    uint64_t total = 0;
    for (const Unitig& u : g.nodes) if (!u.deleted && u.seq.size() >= static_cast<size_t>(g.k())) total += u.seq.size() - g.k() + 1;
    t->init(g.k(), 0, total);
    t->addGraph(g);
    return t;
}

bool gAdditive = false;   // the mode the fixtures' rung is built in (sections 4 to 6: veto; section 10: additive)
selfcal::Config cfgOn() {
    selfcal::Config c;
    c.bubbles = c.tips = c.ec = true;
    c.additive = gAdditive;   // the round-3 (veto) behaviour: sections 4 to 6 pin it; section 10 pins the additive default
    return c;
}

// A gate-open model of a clean library (the decision tests do not depend on the fit).
void openGate(selfcal::Rung& r) {
    selfcal::Model& m = r.model();
    m.fitted = true;
    m.gate = true;
    m.protect = true;
    m.gateWhy = "on";
    m.kappa = 400;
    m.eps = 0.05;
    m.depth = 60;
    m.realChunks = 100;
    m.realFloorShare = 0.3;   // the n-dependent REAL floor is active in every opened-gate fixture (R4-6)
}

// ---------------------------------------------------------------------------
void orientation() {
    sgf::Builder b(kK, 5);
    const std::string A = b.rnd(300), B = b.rnd(300);
    // The unitig spells A then the reverse complement of B.
    const std::string S = A + rcs(B);
    b.add(S, 50);
    auto t = makeTable(b.g);
    feed(*t, A, 50, 0);    // every read of A reads it forwards
    feed(*t, B, 50, 0);    // every read of B reads it as B, i.e. against the unitig's spelling
    strand::ArmEvidence ev, evRc;
    t->evidence(S, ev);
    t->evidence(rcs(S), evRc);
    expect(ev.fwd > 0 && ev.rev > 0, "1: both parts contribute in their own orientation");
    expect(ev.fwd == evRc.rev && ev.rev == evRc.fwd, "1: reversing the spelling swaps forward and reverse and nothing else");
    // Pooled, the two parts look balanced; block-wise each part is one-strand.
    const double pooled = static_cast<double>(std::min(ev.fwd, ev.rev)) / static_cast<double>(ev.fwd + ev.rev);
    expect(pooled > 0.4, "1: the pooled counts of the two opposed parts are balanced (" + std::to_string(pooled) + ")");
    expect(ev.minorShare() < 0.05, "1: but the merged arm is one-strand per block (" + std::to_string(ev.minorShare()) + ")");
    expect(evRc.minorShare() == ev.minorShare(), "1: the same from the other spelling");
    // A truly balanced unitig is balanced whichever way it is spelled.
    sgf::Builder b2(kK, 6);
    const std::string C = b2.rnd(400);
    b2.add(C, 50);
    auto t2 = makeTable(b2.g);
    feed(*t2, C, 25, 25);
    strand::ArmEvidence e1, e2;
    t2->evidence(C, e1);
    t2->evidence(rcs(C), e2);
    expect(e1.minorShare() > 0.45 && e2.minorShare() > 0.45, "1: balanced stays balanced in either spelling");
    // Sampling: a 1/4 query set holds about a quarter of the k-mers, and the same ones every time.
    strand::Table t3;
    t3.init(kK, 2, 400);
    t3.addSequence(C);
    expect(t3.entries() > 40 && t3.entries() < 200, "1: shift 2 keeps about a quarter of the k-mers (" + std::to_string(t3.entries()) + ")");
    expect(strand::Table::chooseShift(8000000, 4000000) == 1 && strand::Table::chooseShift(4000000, 4000000) == 0,
           "1: chooseShift keeps the query set under the cap");
}

// ---------------------------------------------------------------------------
void bayesFactor() {
    selfcal::Model m;
    m.fitted = true;
    m.kappa = 5000;
    m.eps = 0.05;
    auto classOf = [&](uint32_t n, uint32_t minor, bool keptBalanced = true) {
        strand::ArmEvidence arm, kept;
        // build evidence with `sampled` k-mers each at count n and a minor share minor / n
        for (int i = 0; i < 40; ++i) arm.totals.push_back(n);
        arm.fwd = (n - minor) * 40ULL;
        arm.rev = minor * 40ULL;
        arm.blockMinor = arm.rev;
        for (int i = 0; i < 40; ++i) kept.totals.push_back(60);
        kept.fwd = keptBalanced ? 30ULL * 40 : 60ULL * 40;
        kept.rev = keptBalanced ? 30ULL * 40 : 0;
        kept.blockMinor = kept.rev;
        return m.classify(arm, &kept);
    };
    expect(classOf(5, 0).cls == selfcal::Cls::Undecided, "2: 5 reads on one strand are undecided (BF " + std::to_string(std::exp(classOf(5, 0).logBF)) + ")");
    expect(classOf(40, 0).cls == selfcal::Cls::Error, "2: 40 reads on one strand are an error");
    expect(classOf(8, 0).cls == selfcal::Cls::Error, "2: 8 reads on one strand are an error against a balanced kept path");
    expect(classOf(6, 3).cls == selfcal::Cls::Real, "2: 6 reads split 3/3 are real");
    expect(classOf(40, 18).cls == selfcal::Cls::Real, "2: 40 reads split 22/18 are real");
    expect(classOf(2, 1).cls == selfcal::Cls::Undecided && std::string(classOf(2, 1).why) == "n<3", "2: n < 3 is undecided");
    expect(classOf(40, 0, false).cls == selfcal::Cls::Undecided && std::string(classOf(40, 0, false).why) == "kept_unbalanced",
           "2: a one-strand arm beside a one-strand kept path is not an error");
    double prev = 1e9;
    bool mono = true;
    for (uint32_t n : {3u, 5u, 8u, 12u, 20u, 40u, 100u}) {
        const double bf = m.logBF(n, 0);
        if (bf >= prev) mono = false;
        prev = bf;
    }
    expect(mono, "2: ln BF falls monotonically as reads pile up on one strand");
    // the same minor share is firmer at 100 reads than at 10
    expect(m.logBF(100, 10) < m.logBF(10, 1), "2: minor share 0.1 is more error-like at 100 reads than at 10");
    // a library with a loose strand prior (small kappa) calls fewer errors
    selfcal::Model loose = m;
    loose.kappa = 4;
    expect(loose.logBF(12, 1) > m.logBF(12, 1), "2: a loose prior makes the same arm look more real");
    // the regime fitted on E. coli library 2 (kappa 93, eps 0.01): the two-hypothesis BF alone calls a 14 % leak REAL
    selfcal::Model f64;
    f64.fitted = true;
    f64.kappa = 93;
    f64.eps = 0.01;
    f64.realFloorShare = 0.3;
    auto cls64 = [&](uint32_t n, uint32_t minor) {
        strand::ArmEvidence arm, kept;
        for (int i = 0; i < 40; ++i) arm.totals.push_back(n);
        arm.fwd = (n - minor) * 40ULL;
        arm.rev = minor * 40ULL;
        arm.blockMinor = arm.rev;
        for (int i = 0; i < 40; ++i) kept.totals.push_back(60);
        kept.fwd = 30ULL * 40;
        kept.rev = 30ULL * 40;
        kept.blockMinor = kept.rev;
        return f64.classify(arm, &kept);
    };
    // SC-4: the REAL floor follows the read count. Four reads cannot show a leak; sixty-four can.
    expect(std::exp(f64.logBF(4, 1)) > 10 && cls64(4, 1).cls == selfcal::Cls::Real,
           "2: fitted regime: n=4 with 1 minor read is REAL (a few reads cannot show a leak)");
    expect(f64.realFloorM(4) == 0 && f64.realFloorM(64) >= 11 && f64.realFloorM(400) > 40,
           "2: the REAL floor in reads grows with n (n=4: " + std::to_string(f64.realFloorM(4)) + ", n=64: " +
               std::to_string(f64.realFloorM(64)) + ", n=400: " + std::to_string(f64.realFloorM(400)) + ")");
    {
        const uint32_t f8 = f64.realFloorM(8), f16 = f64.realFloorM(16), f30 = f64.realFloorM(30);
        expect(f8 <= 3 && f16 <= 5 && f30 <= 9 && f8 <= f16 && f16 <= f30 && f30 > f8,
               "2: the floor at small n follows n and sits under the share cap (n=8: " + std::to_string(f8) + ", 16: " + std::to_string(f16) + ", 30: " + std::to_string(f30) + ")");
    }
    expect(f64.realFloorM(400) <= 120 && f64.realFloorM(1000) <= 300, "2: and never exceeds the library's own share floor (0.3)");
    expect(cls64(64, 9).cls == selfcal::Cls::Undecided && cls64(32, 5).cls == selfcal::Cls::Undecided,
           "2: fitted regime: a 14 % leak at 64 reads and a 16 % leak at 32 reads are not REAL");
    expect(cls64(10, 4).cls == selfcal::Cls::Real && cls64(60, 0).cls == selfcal::Cls::Error,
           "2: fitted regime: a 40 % arm is real, a one-strand arm at 60 reads is an error");
}

// ---------------------------------------------------------------------------
UnitigGraph libraryGraph(sgf::Builder& b, int nShort = 200, int nLong = 10) {
    for (int i = 0; i < nLong; ++i) b.add(b.rnd(3000), 40);
    for (int i = 0; i < nShort; ++i) b.add(b.rnd(400), 40);   // short single-copy unitigs: the gate's sample (the gate needs about 160)
    return b.g;
}

void gate() {
    auto fitWith = [&](int nF, int nR) {
        sgf::Builder b(kK, 21);
        UnitigGraph g = libraryGraph(b);
        auto t = makeTable(g);
        for (const Unitig& u : g.nodes) feed(*t, u.seq, nF, nR);
        return selfcal::fitModel(g, *t, cfgOn());
    };
    const selfcal::Model clean = fitWith(20, 20);
    expect(clean.gate && clean.gateWhy == "on", "3: a balanced library opens the gate (" + clean.gateWhy + ")");
    expect(clean.realChunks >= 30 && clean.depth >= 39 && clean.kappa > 1000, "3: and fits a tight strand prior");
    expect(clean.falseErrUb <= 0.01 && clean.falseErrHits == 0 && clean.gateObs.size() >= 160,
           "3: measured false-error rate bound " + std::to_string(clean.falseErrUb) + " on " + std::to_string(clean.gateObs.size()));
    expect(clean.modelAlpha >= 0 && clean.modelAlpha <= 0.02 + 1e-9 && clean.kappaArm > 100,
           "3: the model's own alpha is a diagnostic (<= bfError), the arm-scale prior is fitted (" + std::to_string(clean.kappaArm) + ")");
    expect(clean.shortUnitigs >= 20 && clean.shortQ05 > 0.4 && clean.protect && !clean.borderline,
           "3: the gate's statistic is the short-unitig q05 (" + std::to_string(clean.shortQ05) + ", n=" + std::to_string(clean.shortUnitigs) + ")");
    const selfcal::Model skew = fitWith(34, 6);
    expect(!skew.gate && skew.gateWhy == "strand_skew", "3: an 85/15 library closes the gate (" + skew.gateWhy + ")");
    const selfcal::Model single = fitWith(40, 0);
    expect(!single.gate && single.gateWhy == "strand_skew", "3: a single-strand library closes the gate (" + single.gateWhy + ")");
    expect(skew.protect, "3: a closed gate keeps the REAL protection (one-sided gate)");
    const selfcal::Model shallow = fitWith(5, 5);
    expect(!shallow.gate && shallow.gateWhy == "low_depth", "3: a shallow library closes the gate (" + shallow.gateWhy + ")");
    // borderline: a short-unitig q05 of 0.25 opens the gate in its flat fallback
    const selfcal::Model border = fitWith(30, 10);
    expect(border.gate && border.borderline && border.gateWhy == "on(borderline)",
           "3: a q05 of 0.25 is borderline: gate open, flat fallback (" + border.gateWhy + ", q05 " + std::to_string(border.shortQ05) + ")");
    // LOCUS skew: the long unitigs are balanced (chunk averages hide it), a third of the short ones are one-strand
    {
        sgf::Builder bl(kK, 24);
        UnitigGraph gl = libraryGraph(bl);
        auto tl = makeTable(gl);
        int j = 0;
        for (const Unitig& u : gl.nodes) {
            const bool shortOne = u.seq.size() < 700;
            if (shortOne && (j++ % 3 == 0)) feed(*tl, u.seq, 40, 0);
            else feed(*tl, u.seq, 20, 20);
        }
        const selfcal::Model locus = selfcal::fitModel(gl, *tl, cfgOn());
        expect(locus.realQ05 > 0.35, "3: the long chunks of a locus-skewed library read balanced (" + std::to_string(locus.realQ05) + ")");
        expect(!locus.gate && locus.gateWhy == "strand_skew" && locus.protect,
               "3: the short-unitig statistic sees the locus skew and closes the gate (" + locus.gateWhy + ")");
    }
    // GC bias: one-strand error branches hanging on a 4x-deep path sit at single-copy depth. They are the
    // classifier's candidates (below errRatio x their sibling), not the gate's sample of real sequence.
    {
        sgf::Builder bg(kK, 25);
        UnitigGraph gg = libraryGraph(bg);
        std::vector<uint32_t> errs;
        for (int i = 0; i < 20; ++i) {
            const uint32_t h = bg.add(bg.rnd(300), 160), tr = bg.add(bg.rnd(300), 150), er = bg.add(bg.rnd(300), 40);
            bg.link(h, 1, tr, 0);
            bg.link(h, 1, er, 0);
            errs.push_back(er);
        }
        gg = bg.g;
        auto tg = makeTable(gg);
        for (uint32_t u = 0; u < gg.nodes.size(); ++u) {
            const bool err = std::find(errs.begin(), errs.end(), u) != errs.end();
            if (err) feed(*tg, gg.nodes[u].seq, 40, 0);
            else feed(*tg, gg.nodes[u].seq, static_cast<int>(gg.nodes[u].coverage / 2), static_cast<int>(gg.nodes[u].coverage / 2));
        }
        const selfcal::Model gc = selfcal::fitModel(gg, *tg, cfgOn());
        expect(gc.gate && gc.shortUnitigs == 200 && gc.shortQ05 > 0.4,
               "3: one-strand error branches at single-copy depth beside a deep sibling are not the gate's sample (" + gc.gateWhy +
                   ", n=" + std::to_string(gc.shortUnitigs) + ", q05 " + std::to_string(gc.shortQ05) + ")");
    }
    // no long unitigs at all
    sgf::Builder b(kK, 22);
    for (int i = 0; i < 6; ++i) b.add(b.rnd(120), 40);
    auto t = makeTable(b.g);
    const selfcal::Model few = selfcal::fitModel(b.g, *t, cfgOn());
    expect(!few.gate && !few.protect && few.gateWhy == "few_long_unitigs", "3: a graph without long unitigs has no clear cases (" + few.gateWhy + ")");
    // a moderately noisy library: shares vary chunk to chunk; the prior loosens but the gate holds
    sgf::Builder bn(kK, 23);
    UnitigGraph gn = libraryGraph(bn);
    auto tn = makeTable(gn);
    int j = 0;
    for (const Unitig& u : gn.nodes) {
        const int shift = (j++ % 5) - 2;   // 18/22 .. 22/18 around the unitigs
        feed(*tn, u.seq, 20 + shift, 20 - shift);
    }
    const selfcal::Model noisy = selfcal::fitModel(gn, *tn, cfgOn());
    expect(noisy.gate, "3: a mildly skewed library still opens the gate (" + noisy.gateWhy + ")");
}

// ---------------------------------------------------------------------------
// source -> {strong arm, weak arm} -> sink, arms of 2(k-1)+1 bases that differ at their middle base.
struct Bubble {
    sgf::Builder b;
    uint32_t src = 0, strong = 0, weak = 0, snk = 0;
    std::string sw, ww;   // the two arms
    Bubble(unsigned seed, double cStrong, double cWeak, int sF, int sR, int wF, int wR) : b(kK, seed) {
        const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1);
        const char c = b.rnd(1)[0];
        sw = j1 + c + j2;
        ww = j1 + sgf::Builder::other(c) + j2;
        const std::string S = b.rnd(300) + j1, T = j2 + b.rnd(300);
        src = b.add(S, 100);
        strong = b.add(sw, cStrong);
        weak = b.add(ww, cWeak);
        snk = b.add(T, 100);
        b.linkAll();
        auto t = makeTable(b.g);
        feed(*t, S, 50, 50);
        feed(*t, T, 50, 50);
        feed(*t, sw, sF, sR);
        feed(*t, ww, wF, wR);
        rung.reset(new selfcal::Rung(cfgOn()));
        rung->adopt(std::move(t));
        openGate(*rung);
    }
    std::unique_ptr<selfcal::Rung> rung;
    UnitigGraph& g() { return b.g; }
};

size_t popWith(Bubble& f, bool attach) {
    setenv("TESSERACT_BUBBLE_RELATIVE", "0.3", 1);
    f.g().setSelfcal(attach ? f.rung.get() : nullptr);
    const size_t n = f.g().popBubbles(600, 0.95, 1.0 /* absolute cap far below every loser */);
    unsetenv("TESSERACT_BUBBLE_RELATIVE");
    return n;
}

void bubbleDecisions() {
    // REAL: balanced weak arm at ratio 0.25
    {
        Bubble rel(31, 100, 25, 50, 50, 12, 13);
        expect(sgf::broken(rel.g()).empty(), "4: fixture valid");
        Bubble relPlain(31, 100, 25, 50, 50, 12, 13);
        expect(popWith(relPlain, false) == 1, "4 release: the 0.25 arm is popped by the 0.3 relative rule");
        expect(popWith(rel, true) == 0 && !rel.g().nodes[rel.weak].deleted, "4: a REAL (balanced) arm at 0.25 is never popped");
        expect(rel.rung->bubble.keepReal >= 1 && rel.rung->bubble.real >= 1, "4: counted as real/kept (a bubble is met from both ends)");
    }
    // ERROR: one-strand weak arm at ratio 0.45, balanced kept arm
    {
        Bubble err(32, 100, 45, 50, 50, 45, 0);
        Bubble errPlain(32, 100, 45, 50, 50, 45, 0);
        expect(popWith(errPlain, false) == 0, "4 release: the 0.45 arm survives the 0.3 relative rule");
        expect(popWith(err, true) == 1 && err.g().nodes[err.weak].deleted && !err.g().nodes[err.strong].deleted,
               "4: an ERROR (one-strand) arm at 0.45 is popped");
        expect(err.rung->bubble.popError == 1, "4: counted as an error pop");
    }
    // ERROR above the cap stays
    {
        Bubble err(33, 100, 60, 50, 50, 60, 0);
        expect(popWith(err, true) == 0, "4: an ERROR arm at 0.60 is above the 0.5 cap and stays");
    }
    // ERROR but the kept arm is one-strand as well: undecided, kept at 0.45
    {
        Bubble e(34, 100, 45, 100, 0, 45, 0);
        expect(popWith(e, true) == 0, "4: one-strand arm beside a one-strand kept arm is undecided (0.45 > 0.2): kept");
    }
    // UNDECIDED: n = 10, minor 1 -> BF between the bounds; ratio 1/6 popped, ratio 0.25 kept
    {
        Bubble u1(35, 60, 10, 30, 30, 9, 1);
        expect(popWith(u1, true) == 1 && u1.rung->bubble.undecided == 1, "4: an UNDECIDED arm at 0.167 is popped");
        Bubble u2(35, 40, 10, 20, 20, 9, 1);
        expect(popWith(u2, true) == 0 && u2.rung->bubble.keepUndecided >= 1, "4: an UNDECIDED arm at 0.25 is kept");
    }
    // floor: any class at 0.04
    {
        Bubble fl(36, 100, 4, 50, 50, 2, 2);
        expect(popWith(fl, true) == 1 && fl.rung->bubble.popFloor == 1, "4: at 0.04 the floor pops the arm whatever its class");
    }
    // absolute-cap pops are left alone, unless ABS_VETO
    {
        Bubble a(37, 100, 40, 50, 50, 20, 20);
        setenv("TESSERACT_BUBBLE_RELATIVE", "0.3", 1);
        a.g().setSelfcal(a.rung.get());
        const size_t n = a.g().popBubbles(600, 0.95, 50.0);   // cap 50 >= 40: the release pops it
        unsetenv("TESSERACT_BUBBLE_RELATIVE");
        expect(n == 1 && a.rung->bubble.popAbs == 1 && a.rung->bubble.absPopOfReal == 1,
               "4: an absolute-cap pop of a REAL arm is left alone and counted");
        Bubble a2(37, 100, 40, 50, 50, 20, 20);
        a2.rung->cfg().absVeto = true;
        a2.g().setSelfcal(a2.rung.get());
        expect(a2.g().popBubbles(600, 0.95, 50.0) == 0, "4: with ABS_VETO the balanced arm is kept against the cap too");
    }
    // switches off
    {
        Bubble off(31, 100, 25, 50, 50, 12, 13);
        off.rung->cfg().bubbles = false;
        expect(popWith(off, true) == 1, "4: the bubbles switch off = release (the 0.25 arm goes)");
        Bubble closed(31, 100, 25, 50, 50, 12, 13);
        closed.rung->model().gate = false;
        closed.rung->model().protect = false;
        expect(popWith(closed, true) == 1, "4: a closed gate with no model = release");
        // closed gate, model with data: REAL still protects; every other arm is the release's pop, nothing more
        Bubble prot(31, 100, 25, 50, 50, 12, 13);
        prot.rung->model().gate = false;
        expect(popWith(prot, true) == 0 && !prot.g().nodes[prot.weak].deleted, "4: a closed gate still protects a REAL arm (O.4, one-sided)");
        Bubble protErr(32, 100, 45, 50, 50, 45, 0);
        protErr.rung->model().gate = false;
        expect(popWith(protErr, true) == 0, "4: a closed gate makes no ERROR call: the 0.45 arm stays (release keeps it)");
        Bubble protUnd(35, 60, 10, 30, 30, 9, 1);
        protUnd.rung->model().gate = false;
        expect(popWith(protUnd, true) == 1 && protUnd.rung->bubble.popRelease == 1, "4: a closed gate: the release's own relative pop of an UNDECIDED arm");
        // flat fallback: error cap = undecided cap 0.2
        Bubble flat(32, 100, 45, 50, 50, 45, 0);
        flat.rung->model().borderline = true;
        expect(popWith(flat, true) == 0, "4: the flat fallback pops one-strand arms only up to 0.2 (0.45 stays)");
    }
    // SC-5: with no relative rule in the release (BUBBLE_RELATIVE unset) the strand verdict adds none
    {
        Bubble plain(36, 100, 4, 50, 50, 2, 2);   // 0.04: the floor would pop it
        plain.g().setSelfcal(plain.rung.get());
        unsetenv("TESSERACT_BUBBLE_RELATIVE");
        expect(plain.g().popBubbles(600, 0.95, 1.0) == 0, "4: no release relative rule: the strand verdict pops nothing above the absolute cap");
    }
}

// ---------------------------------------------------------------------------
// Collapsed core: s has two entries and forks into exits (A strong, X weak, optionally Z) that
// rejoin at t.
struct Core {
    sgf::Builder b;
    uint32_t s = 0, a = 0, x = 0, z = 0, t = 0;
    std::unique_ptr<selfcal::Rung> rung;
    Core(unsigned seed, bool withZ, int xF, int xR, int zF = 15, int zR = 15) : b(kK, seed) {
        const std::string H = b.rnd(b.K1), J0 = b.rnd(b.K1), J1 = b.rnd(b.K1);
        const std::string P1 = b.rnd(200) + H, P2 = b.rnd(200) + H;
        const std::string S = H + b.rnd(120) + J0;
        const char c = b.rnd(1)[0];
        const std::string A = J0 + c + J1, X = J0 + sgf::Builder::other(c, 1) + J1, Z = J0 + sgf::Builder::other(c, 2) + J1;
        const std::string T = J1 + b.rnd(200);
        b.add(P1, 100);
        b.add(P2, 100);
        s = b.add(S, 100);
        a = b.add(A, 100);
        x = b.add(X, 45);
        if (withZ) z = b.add(Z, 30);
        t = b.add(T, 100);
        b.linkAll();
        auto tab = makeTable(b.g);
        feed(*tab, P1, 50, 50);
        feed(*tab, P2, 50, 50);
        feed(*tab, S, 50, 50);
        feed(*tab, T, 50, 50);
        feed(*tab, A, 50, 50);
        feed(*tab, X, xF, xR);
        if (withZ) feed(*tab, Z, zF, zR);
        rung.reset(new selfcal::Rung(cfgOn()));
        rung->adopt(std::move(tab));
        openGate(*rung);
    }
};

void coreVeto() {
    // release: both weak exits are exits of a core and stay
    {
        Core c(41, true, 45, 0);
        expect(sgf::broken(c.b.g).empty(), "5: fixture valid " + sgf::broken(c.b.g));
        expect(c.b.g.nodes[c.s].ends[0].size() == 2 && c.b.g.nodes[c.s].ends[1].size() == 3, "5: s is a core: 2 entries, 3 exits");
        PathBulgeStats st;
        UnitigGraph plain = c.b.g;
        expect(plain.removePathBulges(0.5, 600, 0.95, 40.0, false, &st) == 0, "5 release: both weak exits of the core are kept");
        c.b.g.setSelfcal(c.rung.get());
        expect(c.b.g.removePathBulges(0.5, 600, 0.95, 40.0, false, &st) == 1, "5: the ERROR exit goes (the core keeps two exits)");
        expect(c.b.g.nodes[c.x].deleted && !c.b.g.nodes[c.z].deleted && !c.b.g.nodes[c.a].deleted,
               "5: X removed; the REAL exit Z and the strong exit A stay");
        expect(c.rung->bubble.coreBypass >= 1, "5: counted as a bypass");
    }
    // only two exits: removing the error exit would leave the core with one exit
    {
        Core c(42, false, 45, 0);
        c.b.g.setSelfcal(c.rung.get());
        expect(c.b.g.removePathBulges(0.5, 600, 0.95, 40.0, false) == 0 && !c.b.g.nodes[c.x].deleted,
               "5: with two exits the veto stands even for an error-class arm");
        expect(c.rung->bubble.coreVeto >= 1, "5: counted as a veto");
        expect(c.b.g.coreStaysBranching(c.s, {c.x}) == false, "5: coreStaysBranching says the core would merge copies");
    }
    {
        Core c(43, true, 45, 0);
        expect(c.b.g.coreStaysBranching(c.s, {c.x}), "5: with three exits it stays branching without one");
        expect(!c.b.g.coreStaysBranching(c.s, {c.x, c.z}), "5: but not without two");
    }
    // a real weak exit is never removed
    {
        Core c(44, true, 22, 23);
        c.b.g.setSelfcal(c.rung.get());
        expect(c.b.g.removePathBulges(0.5, 600, 0.95, 40.0, false) == 0, "5: balanced exits at 0.45 and 0.3 are real: nothing is removed");
    }
}

// ---------------------------------------------------------------------------
void undecidedCoreExit() {
    // s is a core (2 entries, 2 exits A and X); X is undecided (9/1 reads) at 0.15 of A: an UNDECIDED pop must not
    // remove an exit of a collapsed core (LADDER O.4), where the ERROR class may (when the core stays branching).
    Core c(46, false, 9, 1);
    c.b.g.nodes[c.x].coverage = 15;
    setenv("TESSERACT_BUBBLE_RELATIVE", "0.3", 1);
    UnitigGraph plain = c.b.g;
    expect(plain.popBubbles(600, 0.95, 1.0) == 1, "5b release: the 0.3 relative rule pops X");
    c.b.g.setSelfcal(c.rung.get());
    const size_t n = c.b.g.popBubbles(600, 0.95, 1.0);
    unsetenv("TESSERACT_BUBBLE_RELATIVE");
    expect(n == 0 && !c.b.g.nodes[c.x].deleted && c.rung->bubble.coreVeto >= 1,
           "5b: an undecided pop does not remove an exit of a collapsed core");
}

// ---------------------------------------------------------------------------
void tipsAndConnectors() {
    // tip: trunk R forks into the main continuation M and a dead-end tip U
    auto makeTip = [&](unsigned seed, double cTip, int uF, int uR) {
        struct R { sgf::Builder b; uint32_t u = 0; std::unique_ptr<selfcal::Rung> rung; R(unsigned s) : b(kK, s) {} };
        std::unique_ptr<R> r(new R(seed));
        sgf::Builder& b = r->b;
        const std::string J = b.rnd(b.K1);
        const std::string Rr = b.rnd(300) + J, M = J + b.rnd(400), U = J + b.rnd(25);
        b.add(Rr, 100);
        b.add(M, 100);
        r->u = b.add(U, cTip);
        b.linkAll();
        auto tab = makeTable(b.g);
        feed(*tab, Rr, 50, 50);
        feed(*tab, M, 50, 50);
        feed(*tab, U, uF, uR);
        r->rung.reset(new selfcal::Rung(cfgOn()));
        r->rung->adopt(std::move(tab));
        openGate(*r->rung);
        return r;
    };
    {
        auto r = makeTip(51, 60, 30, 30);
        UnitigGraph plain = r->b.g;
        expect(plain.removeTips(200, 1.0, 0, 0) == 1, "6 release: a 60x tip beside 100x goes at tip ratio 1.0");
        r->b.g.setSelfcal(r->rung.get());
        expect(r->b.g.removeTips(200, 1.0, 0, 0) == 0 && !r->b.g.nodes[r->u].deleted, "6: a balanced tip is not clipped by the coverage rule");
        expect(r->rung->tip.strandKeep == 1, "6: counted");
    }
    {
        auto r = makeTip(52, 45, 45, 0);
        UnitigGraph plain = r->b.g;
        expect(plain.removeTips(200, 0.4, 0, 0) == 0, "6 release: at tip ratio 0.4 a 45x tip (0.45) stays");
        r->b.g.setSelfcal(r->rung.get());
        expect(r->b.g.removeTips(200, 0.4, 0, 0) == 1 && r->b.g.nodes[r->u].deleted, "6: a one-strand tip goes above the tip ratio (cap 0.5)");
        auto r2 = makeTip(55, 70, 70, 0);
        r2->b.g.setSelfcal(r2->rung.get());
        expect(r2->b.g.removeTips(200, 0.4, 0, 0) == 0, "6: a one-strand tip above the cap 0.5 (0.7) stays");
    }
    {
        // a balanced tip the absolute rule clips is a clip, not a strand keep
        auto r = makeTip(56, 6, 3, 3);
        r->b.g.setSelfcal(r->rung.get());
        expect(r->b.g.removeTips(200, 1.0, 100, 10.0) == 1 && r->rung->tip.strandKeep == 0, "6: an absolute clip is not counted as a strand keep");
    }
    {
        auto r = makeTip(53, 6, 3, 3);   // 0.06 > floor 0.05, balanced, cov below an absolute bound
        r->b.g.setSelfcal(r->rung.get());
        expect(r->b.g.removeTips(200, 1.0, 100, 10.0) == 1, "6: an absolute-bound clip (cov 6 <= 10) is the release's, whatever the class");
    }
    {
        auto r = makeTip(54, 3, 2, 1);   // ratio 0.03 <= floor: goes
        r->b.g.setSelfcal(r->rung.get());
        expect(r->b.g.removeTips(200, 1.0, 0, 0) == 1, "6: at the floor a tip goes whatever the class");
    }
    // connector: P forks into C and D, which rejoin at Q
    auto makeCon = [&](unsigned seed, double cC, int cF, int cR) {
        struct R { sgf::Builder b; uint32_t c = 0; std::unique_ptr<selfcal::Rung> rung; R(unsigned s) : b(kK, s) {} };
        std::unique_ptr<R> r(new R(seed));
        sgf::Builder& b = r->b;
        const std::string J0 = b.rnd(b.K1), J1 = b.rnd(b.K1);
        const std::string P = b.rnd(300) + J0, Q = J1 + b.rnd(300);
        const std::string C = J0 + b.rnd(60) + J1, D = J0 + b.rnd(60) + J1;
        b.add(P, 100);
        b.add(Q, 100);
        r->c = b.add(C, cC);
        b.add(D, 100);
        b.linkAll();
        auto tab = makeTable(b.g);
        feed(*tab, P, 50, 50);
        feed(*tab, Q, 50, 50);
        feed(*tab, C, cF, cR);
        feed(*tab, D, 50, 50);
        r->rung.reset(new selfcal::Rung(cfgOn()));
        r->rung->adopt(std::move(tab));
        openGate(*r->rung);
        return r;
    };
    {
        // SC-1: the chimera bound is not the strand rule's to veto. A balanced 8x connector under the bound 10 is cut.
        auto r = makeCon(61, 8, 4, 4);   // 0.08 above the floor, balanced, below the bound 10
        UnitigGraph plain = r->b.g;
        expect(plain.removeErroneousConnections(10.0, 600) == 1, "6 release: a 8x connector under the bound 10 is cut");
        r->b.g.setSelfcal(r->rung.get());
        setenv("TESSERACT_EC_RELATIVE", "0.05", 1);   // the release has a relative rule (not met by 0.08)
        expect(r->b.g.removeErroneousConnections(10.0, 600) == 1 && r->b.g.nodes[r->c].deleted,
               "6: a balanced connector under the absolute bound is still cut (the strand rule vetoes relative cuts only)");
        expect(r->rung->ec_.absCutOfReal == 1, "6: and counted as an absolute cut of a REAL connector");
        auto q = makeCon(66, 8, 4, 4);
        q->b.g.setSelfcal(q->rung.get());
        unsetenv("TESSERACT_EC_RELATIVE");
        expect(q->b.g.removeErroneousConnections(10.0, 600) == 1, "6: with no relative rule either, the absolute cut stands");
        // a purely relative cut (above the bound) of a balanced connector is vetoed
        auto v = makeCon(67, 30, 15, 15);   // 0.3 of D; above the bound 10; EC_RELATIVE 0.4 cuts it in the release
        setenv("TESSERACT_EC_RELATIVE", "0.4", 1);
        UnitigGraph vplain = v->b.g;
        expect(vplain.removeErroneousConnections(10.0, 600) == 1, "6 release: EC_RELATIVE 0.4 cuts a 0.3 connector above the bound");
        v->b.g.setSelfcal(v->rung.get());
        expect(v->b.g.removeErroneousConnections(10.0, 600) == 0 && !v->b.g.nodes[v->c].deleted,
               "6: a balanced connector is kept against the RELATIVE cut");
        unsetenv("TESSERACT_EC_RELATIVE");
    }
    {
        auto r = makeCon(62, 25, 25, 0);   // 0.25 above the bound, one strand
        UnitigGraph plain = r->b.g;
        setenv("TESSERACT_EC_RELATIVE", "0.1", 1);
        expect(plain.removeErroneousConnections(10.0, 600) == 0, "6 release: 25x is above the bound: kept");
        r->b.g.setSelfcal(r->rung.get());
        expect(r->b.g.removeErroneousConnections(10.0, 600) == 1 && r->b.g.nodes[r->c].deleted, "6: a one-strand connector at 0.25 is cut above the bound");
    }
    {
        auto r = makeCon(63, 40, 40, 0);   // 0.4 above the 0.3 cap
        r->b.g.setSelfcal(r->rung.get());
        expect(r->b.g.removeErroneousConnections(10.0, 600) == 0, "6: a one-strand connector above the cap (0.4 > 0.3) stays");
        auto q = makeCon(68, 25, 25, 0);
        q->b.g.setSelfcal(q->rung.get());
        unsetenv("TESSERACT_EC_RELATIVE");
        expect(q->b.g.removeErroneousConnections(10.0, 600) == 0, "6: with no relative rule in the release a one-strand connector above the bound stays");
    }
    {
        auto r = makeCon(64, 25, 25, 0);   // ordered pass, same behaviour (relRatio 0.1: the release has a relative rule)
        r->b.g.setSelfcal(r->rung.get());
        expect(r->b.g.removeErroneousConnectionsOrdered(10.0, 10.0, 600, 0.1) == 1, "6: the ordered pass cuts a one-strand connector above the bound too");
        auto q = makeCon(65, 8, 4, 4);
        q->b.g.setSelfcal(q->rung.get());
        expect(q->b.g.removeErroneousConnectionsOrdered(10.0, 10.0, 600, 0.05) == 1,   // (ids are renumbered after a cut)
               "6: and cuts a balanced one under the absolute bound (not vetoed)");
        auto w = makeCon(69, 30, 15, 15);
        w->b.g.setSelfcal(w->rung.get());
        expect(w->b.g.removeErroneousConnectionsOrdered(10.0, 10.0, 600, 0.4) == 0 && !w->b.g.nodes[w->c].deleted,
               "6: a balanced one is kept against the relative cut");
    }
}

// ---------------------------------------------------------------------------
// 10. ADDITIVE mode (the default): the base decision stands, the strand rule only adds ERROR-class removals.
size_t popRel(Bubble& f, double rel, double absCap) {
    if (rel > 0) setenv("TESSERACT_BUBBLE_RELATIVE", std::to_string(rel).c_str(), 1);
    else unsetenv("TESSERACT_BUBBLE_RELATIVE");
    f.g().setSelfcal(f.rung.get());
    const size_t n = f.g().popBubbles(600, 0.95, absCap);
    unsetenv("TESSERACT_BUBBLE_RELATIVE");
    return n;
}

void additiveMode() {
    gAdditive = true;
    expect(selfcal::Config().additive && v18::SelfcalFlags().additive, "10: additive is the default mode");
    // never keeps what the base removes: sweep classes and ratios against the release
    {
        struct Case { const char* name; double cw; int wF, wR; int sF, sR; };
        const Case cases[] = {
            {"real 0.25", 25, 12, 13, 50, 50}, {"real 0.10", 10, 5, 5, 50, 50}, {"error 0.20", 20, 20, 0, 50, 50},
            {"error 0.29", 29, 29, 0, 50, 50}, {"und 0.167", 10, 9, 1, 30, 30}, {"real 0.04", 4, 2, 2, 50, 50},
            {"one-strand beside one-strand 0.25", 25, 25, 0, 100, 0},
        };
        unsigned seed = 70;
        for (const Case& c : cases) {
            const double cs = c.cw == 10 && c.wF == 9 ? 60 : 100;
            for (double rel : {0.3, 0.0, 0.15}) {
                Bubble plain(seed, cs, c.cw, c.sF, c.sR, c.wF, c.wR);
                setenv("TESSERACT_BUBBLE_RELATIVE", rel == 0.15 ? "0.15" : "0.3", 1);
                if (rel == 0) unsetenv("TESSERACT_BUBBLE_RELATIVE");
                const size_t rp = plain.g().popBubbles(600, 0.95, rel == 0.15 ? 5.0 : 1.0);
                unsetenv("TESSERACT_BUBBLE_RELATIVE");
                Bubble add(seed, cs, c.cw, c.sF, c.sR, c.wF, c.wR);
                const size_t ra = popRel(add, rel, rel == 0.15 ? 5.0 : 1.0);
                expect(ra >= rp, std::string("10: additive pops everything the release pops: ") + c.name + (rel > 0 ? " base 0.3" : " no relative base"));
            }
            ++seed;
        }
    }
    // REAL arm at 0.25, base 0.3: popped in additive mode (the base stands), kept in veto mode (section 4)
    {
        Bubble r(31, 100, 25, 50, 50, 12, 13);
        expect(popRel(r, 0.3, 1.0) == 1 && r.g().nodes[r.weak].deleted, "10: a REAL arm at 0.25 is popped by the 0.3 base (veto mode keeps it)");
        expect(r.rung->bubble.popRelease == 1 && r.rung->bubble.keepReal == 0, "10: counted as the release's pop, not a strand keep");
    }
    // ERROR arm at 0.45: popped with the base at 0.3 and with BUBBLE_RELATIVE unset
    {
        Bubble e1(32, 100, 45, 50, 50, 45, 0);
        expect(popRel(e1, 0.3, 1.0) == 1 && e1.rung->bubble.popError == 1, "10: an ERROR arm at 0.45 is popped (base 0.3)");
        Bubble e2(32, 100, 45, 50, 50, 45, 0);
        expect(popRel(e2, 0.0, 1.0) == 1 && e2.g().nodes[e2.weak].deleted && !e2.g().nodes[e2.strong].deleted,
               "10: an ERROR arm at 0.45 is popped with BUBBLE_RELATIVE unset (SC-5)");
        Bubble e3(33, 100, 60, 50, 50, 60, 0);
        expect(popRel(e3, 0.0, 1.0) == 0, "10: an ERROR arm at 0.60 is above the cap 0.5 and stays");
    }
    // REAL and UNDECIDED arms above the base are not touched (only ERROR is added)
    {
        Bubble r(31, 100, 25, 50, 50, 12, 13);
        expect(popRel(r, 0.0, 1.0) == 0, "10: with no relative base a REAL arm at 0.25 stays");
        Bubble u(35, 60, 10, 30, 30, 9, 1);
        expect(popRel(u, 0.0, 1.0) == 0, "10: with no relative base an UNDECIDED arm at 0.167 stays (the strand rule adds ERROR only)");
        Bubble fl(36, 100, 4, 50, 50, 2, 2);
        expect(popRel(fl, 0.0, 1.0) == 1, "10: the floor (0.04) pops with no relative base");
    }
    // closed gate: the base, nothing else, and no REAL protection
    {
        Bubble c(31, 100, 25, 50, 50, 12, 13);
        c.rung->model().gate = false;
        expect(popRel(c, 0.3, 1.0) == 1, "10: a closed gate in additive mode is the release (the REAL arm at 0.25 goes)");
        Bubble c2(32, 100, 45, 50, 50, 45, 0);
        c2.rung->model().gate = false;
        expect(popRel(c2, 0.0, 1.0) == 0, "10: a closed gate adds nothing (the 0.45 ERROR arm stays)");
    }
    // absolute-cap pops stand unless ABS_VETO
    {
        Bubble a(37, 100, 40, 50, 50, 20, 20);
        expect(popRel(a, 0.3, 50.0) == 1 && a.rung->bubble.popAbs == 1, "10: an absolute-cap pop of a REAL arm stands");
        Bubble a2(37, 100, 40, 50, 50, 20, 20);
        a2.rung->cfg().absVeto = true;
        expect(popRel(a2, 0.0, 50.0) == 0, "10: ABS_VETO is its own switch and still keeps it");
    }
    // the collapsed-core veto is unchanged: an error exit goes only if the core keeps both ends branching
    {
        Core c(41, true, 45, 0);
        PathBulgeStats st;
        c.b.g.setSelfcal(c.rung.get());
        expect(c.b.g.removePathBulges(0.5, 600, 0.95, 40.0, false, &st) == 1, "10: the ERROR exit goes (the core keeps two exits)");
        Core c2(42, false, 45, 0);
        c2.b.g.setSelfcal(c2.rung.get());
        expect(c2.b.g.removePathBulges(0.5, 600, 0.95, 40.0, false, &st) == 0, "10: the core veto stands with only two exits");
    }
    // the superbubble pass has no base rule of its own: the full LADDER rule applies, PATH_BULGE unset
    {
        PathBulgeStats st;
        Bubble real(81, 100, 15, 50, 50, 8, 7);
        real.g().setSelfcal(real.rung.get());
        expect(real.g().removePathBulges(0.2, 600, 0.95, 40.0, false, &st, 0.0) == 0 && !real.g().nodes[real.weak].deleted,
               "10: superbubble pass: a REAL arm at 0.15 is never popped (full rule)");
        Bubble und(35, 60, 10, 30, 30, 9, 1);
        und.g().setSelfcal(und.rung.get());
        expect(und.g().removePathBulges(0.2, 600, 0.95, 40.0, false, &st, 0.0) == 1, "10: superbubble pass: an UNDECIDED arm at 0.167 is popped (cap 0.2)");
        Bubble und2(35, 40, 10, 20, 20, 9, 1);
        und2.g().setSelfcal(und2.rung.get());
        expect(und2.g().removePathBulges(0.2, 600, 0.95, 40.0, false, &st, 0.0) == 0, "10: superbubble pass: an UNDECIDED arm at 0.25 stays");
        Bubble err(32, 100, 45, 50, 50, 45, 0);
        err.g().setSelfcal(err.rung.get());
        expect(err.g().removePathBulges(0.2, 600, 0.95, 40.0, false, &st, 0.0) == 1, "10: superbubble pass: an ERROR arm at 0.45 is popped (cap 0.5)");
        Bubble closed(32, 100, 45, 50, 50, 45, 0);
        closed.rung->model().gate = false;
        closed.g().setSelfcal(closed.rung.get());
        expect(closed.g().removePathBulges(0.2, 600, 0.95, 40.0, false, &st, 0.0) == 0, "10: superbubble pass with a closed gate and no PATH_BULGE pops nothing");
    }
    // tips and connectors: the base stands; the strand rule adds ERROR cuts
    {
        struct R { sgf::Builder b; uint32_t u = 0; std::unique_ptr<selfcal::Rung> rung; R(unsigned s) : b(kK, s) {} };
        auto makeTip = [&](unsigned seed, double cTip, int uF, int uR) {
            std::unique_ptr<R> r(new R(seed));
            sgf::Builder& b = r->b;
            const std::string J = b.rnd(b.K1);
            const std::string Rr = b.rnd(300) + J, M = J + b.rnd(400), U = J + b.rnd(25);
            b.add(Rr, 100);
            b.add(M, 100);
            r->u = b.add(U, cTip);
            b.linkAll();
            auto tab = makeTable(b.g);
            feed(*tab, Rr, 50, 50);
            feed(*tab, M, 50, 50);
            feed(*tab, U, uF, uR);
            r->rung.reset(new selfcal::Rung(cfgOn()));
            r->rung->adopt(std::move(tab));
            openGate(*r->rung);
            return r;
        };
        auto t1 = makeTip(51, 60, 30, 30);
        t1->b.g.setSelfcal(t1->rung.get());
        expect(t1->b.g.removeTips(200, 1.0, 0, 0) == 1 && t1->b.g.nodes[t1->u].deleted, "10: a balanced tip the release clips is clipped (not vetoed)");
        auto t2 = makeTip(52, 45, 45, 0);
        t2->b.g.setSelfcal(t2->rung.get());
        expect(t2->b.g.removeTips(200, 0.4, 0, 0) == 1, "10: a one-strand tip above the tip ratio goes (cap 0.5)");
        auto t3 = makeTip(55, 70, 70, 0);
        t3->b.g.setSelfcal(t3->rung.get());
        expect(t3->b.g.removeTips(200, 0.4, 0, 0) == 0, "10: a one-strand tip above the cap stays");
        // SC-9: the removal dump carries the removed tip's sequence
        const std::string dir = (std::filesystem::temp_directory_path() / ("sc_dump_test_" + std::to_string(::getpid()))).string();
        std::filesystem::remove_all(dir);
        auto t4 = makeTip(52, 45, 45, 0);
        t4->rung->cfg().dumpDir = dir;
        t4->rung->k = kK;
        t4->b.g.setSelfcal(t4->rung.get());
        const std::string tipSeq = t4->b.g.nodes[t4->u].seq;
        t4->b.g.removeTips(200, 0.4, 0, 0);
        std::ifstream df(dir + "/k" + std::to_string(kK) + ".removed.tsv");
        std::string all((std::istreambuf_iterator<char>(df)), std::istreambuf_iterator<char>());
        expect(all.find("tip") != std::string::npos && all.find(tipSeq) != std::string::npos && all.find("strand:error_tip") != std::string::npos,
               "10: the removal dump has a row for the removed tip with its sequence and the deciding rule");
        std::filesystem::remove_all(dir);
    }
    {
        struct R { sgf::Builder b; uint32_t c = 0; std::unique_ptr<selfcal::Rung> rung; R(unsigned s) : b(kK, s) {} };
        auto makeCon = [&](unsigned seed, double cC, int cF, int cR) {
            std::unique_ptr<R> r(new R(seed));
            sgf::Builder& b = r->b;
            const std::string J0 = b.rnd(b.K1), J1 = b.rnd(b.K1);
            const std::string P = b.rnd(300) + J0, Q = J1 + b.rnd(300);
            const std::string C = J0 + b.rnd(60) + J1, D = J0 + b.rnd(60) + J1;
            b.add(P, 100);
            b.add(Q, 100);
            r->c = b.add(C, cC);
            b.add(D, 100);
            b.linkAll();
            auto tab = makeTable(b.g);
            feed(*tab, P, 50, 50);
            feed(*tab, Q, 50, 50);
            feed(*tab, C, cF, cR);
            feed(*tab, D, 50, 50);
            r->rung.reset(new selfcal::Rung(cfgOn()));
            r->rung->adopt(std::move(tab));
            openGate(*r->rung);
            return r;
        };
        auto v = makeCon(67, 30, 15, 15);
        setenv("TESSERACT_EC_RELATIVE", "0.4", 1);
        v->b.g.setSelfcal(v->rung.get());
        expect(v->b.g.removeErroneousConnections(10.0, 600) == 1 && v->b.g.nodes[v->c].deleted, "10: a balanced connector the relative rule cuts is cut (not vetoed)");
        unsetenv("TESSERACT_EC_RELATIVE");
        auto e = makeCon(62, 25, 25, 0);
        e->b.g.setSelfcal(e->rung.get());
        expect(e->b.g.removeErroneousConnections(10.0, 600) == 1 && e->b.g.nodes[e->c].deleted,
               "10: a one-strand connector at 0.25 is cut with no relative rule in the release (additive)");
        auto a = makeCon(63, 40, 40, 0);
        a->b.g.setSelfcal(a->rung.get());
        expect(a->b.g.removeErroneousConnections(10.0, 600) == 0, "10: a one-strand connector above the cap 0.3 stays");
        auto w = makeCon(69, 30, 15, 15);
        w->b.g.setSelfcal(w->rung.get());
        expect(w->b.g.removeErroneousConnectionsOrdered(10.0, 10.0, 600, 0.4) == 1, "10: the ordered pass cuts what the relative rule cuts");
    }
    // gate (R4-1): a MEASURED false-error rate, on arm windows of the long single-copy unitigs (real whatever the strand).
    // Real windows read one-strand are false errors: above the 1 % bar they close the gate, whatever the model's own alpha says.
    // One-strand SHORT unitigs are the library's error load (not a sample of real sequence) and do not close that leg.
    {
        // windowOnePct: percent of the long unitigs' 100-k-mer windows read one-strand (real sequence that leaks strand)
        auto fit = [&](int nOne, int nMild, int nShort, int nLong, int windowOnePct) {
            sgf::Builder b(kK, 90 + nOne + nMild + windowOnePct + nLong);
            UnitigGraph g = libraryGraph(b, nShort, nLong);
            auto t = makeTable(g);
            int j = 0, w = 0;
            for (const Unitig& u : g.nodes) {
                const bool shortU = u.seq.size() < 700;
                if (shortU && j < nOne) { feed(*t, u.seq, 40, 0); ++j; }
                else if (shortU && j < nOne + nMild) { feed(*t, u.seq, 30, 10); ++j; }
                else if (!shortU && windowOnePct > 0) {
                    for (size_t pos = 0; pos + kK <= u.seq.size(); pos += 100, ++w) {
                        const std::string piece = u.seq.substr(pos, 100 + kK - 1);
                        if ((w * 7919) % 100 < windowOnePct) feed(*t, piece, 40, 0); else feed(*t, piece, 20, 20);
                    }
                }
                else feed(*t, u.seq, 20, 20);
            }
            return selfcal::fitModel(g, *t, cfgOn());
        };
        const selfcal::Model clean = fit(0, 0, 200, 10, 0);
        expect(clean.gate && clean.gateWhy == "on" && clean.falseErrHits == 0 && clean.gateObs.size() >= 200,
               "10: a clean library opens the gate (" + clean.gateWhy + ", windows " + std::to_string(clean.gateObs.size()) + ")");
        // real windows read one-strand: 2 to 7 % close the gate on the measured rate
        for (int pct : {2, 3, 5, 7}) {
            const selfcal::Model m = fit(0, 0, 200, 10, pct);
            expect(!m.gate && m.gateWhy == "false_error_rate" && m.falseErr > 0.01 && m.modelAlpha < 0.01,
                   "10: " + std::to_string(pct) + " % of the real windows one-strand closes the gate (" + m.gateWhy + ", measured " + std::to_string(m.falseErr) +
                       ", model alpha " + std::to_string(m.modelAlpha) + ")");
        }
        // the library's one-strand short unitigs (3 %: deep systematic errors, in no reference) are not real sequence: the rate is measured elsewhere
        const selfcal::Model errLoad = fit(6, 0, 200, 10, 0);
        expect(errLoad.gate && errLoad.falseErrHits == 0 && errLoad.oneStrandLoad > 0.025 && errLoad.oneStrandLoad < 0.035,
               "10: a 3 % one-strand load of short unitigs does not close the false-error leg (" + errLoad.gateWhy + ", load " + std::to_string(errLoad.oneStrandLoad) + ")");
        // too few windows for the zero-hit bound: closed, not guessed
        const selfcal::Model few = fit(0, 0, 200, 4, 0);
        expect(!few.gate && few.gateWhy == "few_arm_windows" && few.protect, "10: 100 windows cannot show a rate under 1 % (" + few.gateWhy + ")");
        const selfcal::Model misfit = fit(0, 60, 200, 10, 0);   // 30 % of the short sample at a 0.25 share while the long unitigs read balanced
        expect(!misfit.gate && misfit.gateWhy == "prior_misfit", "10: a prior that does not fit the short unitigs closes the gate (" + misfit.gateWhy + ")");
        const selfcal::Model allMild = fit(0, 200, 200, 10, 0);   // the whole short sample at 0.25: the arm-scale prior is the one that fits
        expect(allMild.kappaArm > 0 && allMild.kappaArm < clean.kappaArm, "10: the arm-scale prior follows the short sample, not the long chunks (" + std::to_string(allMild.kappaArm) + " vs " + std::to_string(clean.kappaArm) + ")");
        const selfcal::Model skew = fit(50, 0, 200, 10, 0);   // a quarter of the sample one-strand: locus skew
        expect(!skew.gate && skew.gateWhy == "strand_skew", "10: a strand-skewed sample closes the gate (" + skew.gateWhy + ")");
        expect(skew.pit10 > 0.2, "10: prior check at 10 % of a locus-skewed sample: " + std::to_string(skew.pit10));
        {   // short-sample boundary: the q05 sits at the edge of a 5 % load (open, load reported); 7 % closes it
            const selfcal::Model m5 = fit(10, 0, 200, 10, 0), m7 = fit(14, 0, 200, 10, 0);
            expect(m5.oneStrandLoad > 0.045 && m5.oneStrandLoad < 0.055, "10: a 5 % short-sample load is measured (" + std::to_string(m5.oneStrandLoad) + ", " + m5.gateWhy + ")");
            expect(!m7.gate && (m7.gateWhy == "strand_skew" || m7.gateWhy == "prior_misfit"), "10: a 7 % one-strand short sample closes the gate (" + m7.gateWhy + ")");
        }
        expect(clean.oneStrandLoad == 0 && errLoad.oneStrandLoad > 0, "10: the one-strand load is measured on the short sample");
    }
    // sample cleaning: a short unitig with a Hamming-1 partner (not a tip, not a parallel arm, any coverage ratio) is not a sample
    {
        sgf::Builder b(kK, 120);
        UnitigGraph g0 = libraryGraph(b);
        std::vector<uint32_t> ones;
        for (int i = 0; i < 30; ++i) {
            const std::string A = b.rnd(300);
            std::string A2 = A;
            A2[150] = sgf::Builder::other(A2[150]);
            const uint32_t h = b.add(b.rnd(300), 40), a = b.add(A, 40), a2 = b.add(A2, 25), t1 = b.add(b.rnd(300), 40), t2 = b.add(b.rnd(300), 40);
            b.link(h, 1, a, 0); b.link(h, 1, a2, 0);
            b.link(a, 1, t1, 0); b.link(a2, 1, t2, 0);
            ones.push_back(a2);
        }
        UnitigGraph g = b.g;
        auto t = makeTable(g);
        for (uint32_t u = 0; u < g.nodes.size(); ++u) {
            const bool one = std::find(ones.begin(), ones.end(), u) != ones.end();
            if (one) feed(*t, g.nodes[u].seq, 25, 0); else feed(*t, g.nodes[u].seq, 20, 20);
        }
        const selfcal::Model m = selfcal::fitModel(g, *t, cfgOn());
        expect(m.partnerExcluded >= 60 && m.shortUnitigs == 200 && m.gate && m.falseErrHits == 0,
               "10: Hamming-1 partners (one read from one strand only) stay out of the gate's sample (excluded " + std::to_string(m.partnerExcluded) +
                   ", sample " + std::to_string(m.shortUnitigs) + ", " + m.gateWhy + ")");
        (void)g0;
    }
    // the error leak at its cap closes the gate: the measured rate is then not at the eps the decisions were tuned on
    {
        sgf::Builder b(kK, 121);
        UnitigGraph g0 = libraryGraph(b);
        std::vector<uint32_t> errs;
        for (int i = 0; i < 20; ++i) {
            const uint32_t h = b.add(b.rnd(300), 160), tr = b.add(b.rnd(300), 150), er = b.add(b.rnd(300), 4);
            b.link(h, 1, tr, 0); b.link(h, 1, er, 0);
            errs.push_back(er);
        }
        UnitigGraph g = b.g;
        auto t = makeTable(g);
        for (uint32_t u = 0; u < g.nodes.size(); ++u) {
            const bool err = std::find(errs.begin(), errs.end(), u) != errs.end();
            if (err) feed(*t, g.nodes[u].seq, 10, 10);   // an "error" branch that reads balanced: eps saturates
            else feed(*t, g.nodes[u].seq, std::max(1, static_cast<int>(g.nodes[u].coverage / 2)), std::max(1, static_cast<int>(g.nodes[u].coverage / 2)));
        }
        const selfcal::Model m = selfcal::fitModel(g, *t, cfgOn());
        expect(m.eps >= 0.25 - 1e-9 && !m.gate && m.gateWhy == "eps_at_cap", "10: eps at its cap closes the gate (eps " + std::to_string(m.eps) + ", " + m.gateWhy + ")");
        (void)g0;
    }
    // the superbubble pass pops UNDECIDED arms only on ambiguous evidence, not on none (n<3) or a leak that fits neither model
    {
        selfcal::Config c = cfgOn();
        selfcal::Call none;
        none.evaluated = true; none.why = "n<3"; none.n = 2;
        selfcal::Call leaky = none;
        leaky.why = "leaky"; leaky.n = 30;
        selfcal::Call amb = none;
        amb.why = ""; amb.n = 30;
        expect(!selfcal::decideArm(c, none, 0.1, false, true).pop && selfcal::decideArm(c, none, 0.1, false, false).pop,
               "10: an arm with no evidence (n<3) is popped by the veto-semantics rule but not by the strict (superbubble) tier");
        expect(!selfcal::decideArm(c, leaky, 0.1, false, true).pop && selfcal::decideArm(c, amb, 0.1, false, true).pop,
               "10: a leaky arm is not poppable in the strict tier, an ambiguous one is");
        selfcal::Rung r(c);
        r.adopt(std::unique_ptr<strand::Table>(new strand::Table()));
        r.model().fitted = true; r.model().gate = true; r.model().protect = true; r.model().gateWhy = "on";
        r.bubbleVerdict(none, 0.1, false, false, true, true);
        r.bubbleVerdict(leaky, 0.1, false, false, true, true);
        r.bubbleVerdict(amb, 0.1, false, false, true, true);
        expect(r.undKeptNoEvidence == 1 && r.undKeptLeaky == 1 && r.undPopAmbiguous == 1 && r.undPopNoEvidence == 0, "10: the why-classes are counted");
    }
    // the flat-fallback alarm follows the data: it is not latched by the first 100 ERROR pops
    {
        selfcal::Config c = cfgOn();
        selfcal::Rung r(c);
        r.adopt(std::unique_ptr<strand::Table>(new strand::Table()));
        r.model().fitted = true; r.model().gate = true; r.model().protect = true; r.model().gateWhy = "on";
        selfcal::Call e;
        e.evaluated = true; e.cls = selfcal::Cls::Error; e.n = 40; e.haveKept = true; e.keptN = 40; e.keptMinor = 0.2;
        for (int i = 0; i < 100; ++i) r.bubbleVerdict(e, 0.3, false, false);
        expect(r.alarm(), "10: 100 ERROR pops against kept paths under 0.3 raise the alarm");
        e.keptMinor = 0.45;
        for (int i = 0; i < 20000; ++i) r.bubbleVerdict(e, 0.15, false, false);   // under the flat cap 0.2: pops still count
        expect(!r.alarm(), "10: it clears when the rung's ratio falls under 1 % (" + std::to_string(r.bubble.errPopsLowKept) + "/" + std::to_string(r.bubble.errPops) + ")");
    }
    gAdditive = false;
}

// ---------------------------------------------------------------------------
// 10b. The round-1 override (Rung::refit): on a raw graph a STATISTICAL closing (prior misfit) does not close a gate the
// previous rung opened ("on(seed)"); a STRUCTURAL one (strand skew) does; from round 2 the fit of the rung stands.
struct SeedLib {
    sgf::Builder b;
    UnitigGraph g;
    std::unique_ptr<strand::Table> t;
    // the same libraries as section 10's gate fixtures (fit(nOne, nMild, 200, 10, 0)): same seed, same reads
    SeedLib(int nOne, int nMild) : b(kK, 90 + nOne + nMild + 10), g(libraryGraph(b, 200, 10)) {
        t = makeTable(g);
        int j = 0;
        for (const Unitig& u : g.nodes) {
            const bool shortU = u.seq.size() < 700;
            if (shortU && j < nOne) { feed(*t, u.seq, 40, 0); ++j; }
            else if (shortU && j < nOne + nMild) { feed(*t, u.seq, 30, 10); ++j; }
            else feed(*t, u.seq, 20, 20);
        }
    }
};

void seedOverride() {
    gAdditive = true;
    selfcal::resetReport();
    {   // rung A: a clean library opens the gate; its finish() leaves the library's model as the seed
        SeedLib clean(0, 0);
        selfcal::Rung r(cfgOn());
        r.adopt(std::move(clean.t));
        r.refit(clean.g, 1, false);
        expect(r.model().gate && r.model().gateWhy == "on", "10b: the seed rung opens the gate (" + r.model().gateWhy + ")");
        r.finish(clean.g, false);
    }
    {   // rung B, round 1: a prior misfit is overridden by the open seed; round 2: the rung's own fit closes it
        SeedLib mis(0, 60);
        selfcal::Rung r(cfgOn());
        r.adopt(std::move(mis.t));
        r.refit(mis.g, 1, false);
        expect(r.model().gate && r.model().gateWhy == "on(seed)",
               "10b: round 1: a prior misfit on the raw graph does not close the gate the previous rung opened (" + r.model().gateWhy + ")");
        r.refit(mis.g, 2, false);
        expect(!r.model().gate && r.model().gateWhy == "prior_misfit", "10b: from round 2 the rung's own fit stands (" + r.model().gateWhy + ")");
        expect(r.gateHistory().size() == 2 && r.gateHistory()[0] == "1:on(seed)" && r.gateHistory()[1] == "2:prior_misfit",
               "10b: the gate history records both rounds");
    }
    {   // rung C, round 1: a structural closing (strand skew) is not overridden by the seed
        SeedLib skew(50, 0);
        selfcal::Rung r(cfgOn());
        r.adopt(std::move(skew.t));
        r.refit(skew.g, 1, false);
        expect(!r.model().gate && r.model().gateWhy == "strand_skew", "10b: round 1: strand skew closes the gate whatever the seed (" + r.model().gateWhy + ")");
    }
    {   // rung D, round 1: an error leak at its cap is not overridden either (later rounds reuse that eps and close on it)
        sgf::Builder b(kK, 121);
        UnitigGraph g0 = libraryGraph(b);
        std::vector<uint32_t> errs;
        for (int i = 0; i < 20; ++i) {
            const uint32_t h = b.add(b.rnd(300), 160), tr = b.add(b.rnd(300), 150), er = b.add(b.rnd(300), 4);
            b.link(h, 1, tr, 0); b.link(h, 1, er, 0);
            errs.push_back(er);
        }
        UnitigGraph g = b.g;
        auto t = makeTable(g);
        for (uint32_t u = 0; u < g.nodes.size(); ++u) {
            const bool err = std::find(errs.begin(), errs.end(), u) != errs.end();
            if (err) feed(*t, g.nodes[u].seq, 10, 10);
            else feed(*t, g.nodes[u].seq, std::max(1, static_cast<int>(g.nodes[u].coverage / 2)), std::max(1, static_cast<int>(g.nodes[u].coverage / 2)));
        }
        selfcal::Rung r(cfgOn());
        r.adopt(std::move(t));
        r.refit(g, 1, false);
        expect(!r.model().gate && r.model().gateWhy == "eps_at_cap", "10b: round 1: eps at its cap closes the gate whatever the seed (" + r.model().gateWhy + ")");
        (void)g0;
    }
    selfcal::resetReport();
    gAdditive = false;
}

// ---------------------------------------------------------------------------
void flags() {
    for (const char* f : {"TESSERACT_SELFCAL", "TESSERACT_STRAND_BUBBLES", "TESSERACT_STRAND_TIPS", "TESSERACT_STRAND_EC"}) unsetenv(f);
    v18::SelfcalFlags off = v18::selfcalFlags();
    expect(!off.any() && !off.selfcal, "7: unset = off");
    setenv("TESSERACT_STRAND_TIPS", "1", 1);
    v18::SelfcalFlags t = v18::selfcalFlags();
    expect(t.tips && !t.bubbles && !t.ec && t.any(), "7: STRAND_TIPS alone switches tips only");
    unsetenv("TESSERACT_STRAND_TIPS");
    setenv("TESSERACT_SELFCAL", "1", 1);
    setenv("TESSERACT_STRAND_ERR_RATIO", "0.4", 1);
    v18::SelfcalFlags a = v18::selfcalFlags();
    expect(a.bubbles && a.tips && a.ec && a.selfcal && a.errRatio == 0.4 && a.undRatio == 0.2 && a.floorRatio == 0.05,
           "7: SELFCAL switches the three on; tunables are read, defaults 0.05 / 0.5 / 0.2");
    unsetenv("TESSERACT_SELFCAL");
    v18::SelfcalFlags b = v18::selfcalFlags();
    expect(!b.any() && b.errRatio == 0.5, "7: a tunable alone switches nothing and is not read while off");
    unsetenv("TESSERACT_STRAND_ERR_RATIO");
    // TESSERACT_STRAND_MODE: additive by default, veto on request
    setenv("TESSERACT_SELFCAL", "1", 1);
    expect(v18::selfcalFlags().additive, "7: the strand mode is additive by default under SELFCAL");
    setenv("TESSERACT_STRAND_MODE", "veto", 1);
    expect(!v18::selfcalFlags().additive, "7: TESSERACT_STRAND_MODE=veto selects the round-3 behaviour");
    setenv("TESSERACT_STRAND_MODE", "additive", 1);
    expect(v18::selfcalFlags().additive, "7: TESSERACT_STRAND_MODE=additive");
    unsetenv("TESSERACT_STRAND_MODE");
    unsetenv("TESSERACT_SELFCAL");
}

// ---------------------------------------------------------------------------
void reportBlock() {
    selfcal::resetReport();
    expect(selfcal::reportJson().empty() && selfcal::reportHtml().empty(), "8: nothing is reported unless a strand switch ran");
    Bubble f(71, 100, 45, 50, 50, 45, 0);
    selfcal::report().enabled = true;
    selfcal::report().cfg = cfgOn();
    selfcal::report().bases = "corrected";
    popWith(f, true);
    f.rung->finish(f.g(), false);
    selfcal::runLadder(f.g(), *f.rung, 150, 100.0);
    const std::string j = selfcal::reportJson();
    expect(j.find("\"formula\"") != std::string::npos && j.find("\"strand_prior_kappa\"") != std::string::npos &&
               j.find("\"gate_state\":\"on\"") != std::string::npos && j.find("\"pop_error\":1") != std::string::npos,
           "8: report.json block carries the formula and the counts");
    expect(j.find("\"n50_strand_rule\"") != std::string::npos && selfcal::report().ladder.ran &&
               selfcal::report().ladder.ratios.size() == 10,
           "8: and the ladder curve (ten steps, 0.05 .. 0.5)");
    expect(!selfcal::reportHtml().empty(), "8: and an html body");
    selfcal::resetReport();
}

// ---------------------------------------------------------------------------
void isolation() {
    // 9a: the ladder is a what-if on graph copies: no ledger row, no change to the rung's counters
    {
        const std::string dir = (std::filesystem::temp_directory_path() / ("selfcal_iso_" + std::to_string(::getpid()))).string();
        std::filesystem::create_directories(dir);
        setenv("TESSERACT_LEDGER", "1", 1);
        expect(ledger::open(dir), "9: ledger opens");
        Bubble f(72, 100, 45, 50, 50, 45, 0);
        popWith(f, true);   // a real decision: one row at least, counters move
        const size_t rows0 = ledger::rows();
        const SiteCounts_ c0{f.rung->bubble.eval, f.rung->bubble.popError, f.rung->bubble.coreVeto, f.rung->bubble.coreBypass};
        expect(rows0 > 0 && c0.eval > 0, "9: the real pop wrote a row and counted");
        Bubble g2(73, 100, 45, 50, 50, 45, 0);
        selfcal::runLadder(g2.g(), *g2.rung, 150, 100.0);
        selfcal::runLadder(f.g(), *f.rung, 150, 100.0);
        expect(ledger::rows() == rows0, "9: the ladder wrote no ledger row (" + std::to_string(ledger::rows()) + " vs " + std::to_string(rows0) + ")");
        expect(f.rung->bubble.eval == c0.eval && f.rung->bubble.popError == c0.pe && f.rung->bubble.coreVeto == c0.cv &&
                   f.rung->bubble.coreBypass == c0.cb,
               "9: and left the rung's counters as the real rounds made them");
        expect(g2.rung->bubble.eval == 0 && selfcal::report().ladder.ran, "9: a fresh rung stays at zero through the ladder");
        ledger::close();
        unsetenv("TESSERACT_LEDGER");
        std::filesystem::remove_all(dir);
        selfcal::resetReport();
    }
    // 9b: a library with no paired reads (merged or single-end) builds no table: the verdict is off
    {
        const std::string dir = (std::filesystem::temp_directory_path() / ("selfcal_se_" + std::to_string(::getpid()))).string();
        std::filesystem::create_directories(dir);
        sgf::Builder b(kK, 74);
        const std::string S = b.rnd(300);
        b.add(S, 50);
        const std::string fq = dir + "/se.fq";
        {
            std::FILE* fh = std::fopen(fq.c_str(), "w");
            for (int i = 0; i < 20; ++i) std::fprintf(fh, "@r%d\n%s\n+\n%s\n", i, S.substr(0, 150).c_str(), std::string(150, 'I').c_str());
            std::fclose(fh);
        }
        SequenceStore store;
        Library lib;
        lib.r1 = fq;
        std::string err;
        expect(store.load({lib}, 1, err) && store.size() == 20 && store.pairedReads() == 0, "9: a single-end store has no paired reads (" + err + ")");
        selfcal::Rung r(cfgOn());
        expect(!r.build(b.g, store, 1, false) && !r.active(), "9: no paired reads: the rung builds nothing and is not active");
        std::filesystem::remove_all(dir);
    }
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    orientation();
    bayesFactor();
    gate();
    bubbleDecisions();
    coreVeto();
    undecidedCoreExit();
    tipsAndConnectors();
    additiveMode();
    seedOverride();
    flags();
    reportBlock();
    isolation();
    return sgf::finish("test_selfcal");
}
