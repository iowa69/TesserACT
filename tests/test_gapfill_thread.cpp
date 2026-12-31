// R2 GT (TESSERACT_GAPFILL_THREAD_WORD) and DC (TESSERACT_GAPFILL_DOMINANCE_CAL): the thread-word
// re-search of a gap the release ladder refused, src/gapfill_thread.{h,cpp} and its hook in
// src/gapfill.cpp.
//
// 1. threadWalk() + decide() on pools spelled from hand-made genomes (k = 31, W = 99, 150 bp reads):
//      cycle        the fill holds a 40 bp word twice and eleven other copies of that word lie
//                   elsewhere: at k = 31 every lap count spans the gap; one path has a thread
//      chimera      a diverged copy of the second half of the fill lies elsewhere between 35 bp
//                   of matching sequence: two paths at k = 31, the chimera has no thread
//      MUST REFUSE  a tandem with one read per unit count (0, 1 and 2 units; weakest word 1 each)
//      MUST REFUSE  two real variants, each with threads
//      MUST REFUSE  paths at k = 31 and no thread across the gap at all
//      floor        a path whose weakest word count equals f_W closes; one below it does not
//    and decide() on incomplete searches and on the dominance over single-read paths.
// 2. wordLength(), wordFloorFor(), calibrate(), calibratedDominant().
// 3. closeGaps(): flag unset / 0 identical and silent; 2 = audit (logged, contigs unchanged);
//    1 = decide (closed with the true fill); a gap the ladder closes on its own is not examined;
//    two real variants stay open in decide mode; the calibration on control windows; DC logs and
//    changes nothing.
#include <cmath>

#include <random>

#include "steady_draws.h"
#include "gapfill.h"
#include "gapfill_thread.h"
#include "test_env.h"
#include "test_v3_resolve_util.h"

using namespace v3r;
namespace gt = ts::gapthread;

namespace {

constexpr int kK = 31, kW = 99;
constexpr size_t kRead = 150;

struct Pool {
    gt::Counts kmers, words;
    void read(const std::string& r) {
        gt::addSequence(kmers, r, kK, false);
        gt::addSequence(words, r, kW, true);
    }
    // Reads of `len` bases at every `step`-th position of `seq`.
    void tile(const std::string& seq, size_t step, size_t len = kRead) {
        for (size_t p = 0; p + len <= seq.size(); p += step) read(seq.substr(p, len));
    }
};

char other(char a) { return a == 'A' ? 'C' : a == 'C' ? 'G' : a == 'G' ? 'T' : 'A'; }

struct Searches { gt::Search plain, atFloor, atOne; gt::Verdict v; };
// The ladder's walk (word floor 0 admits everything), the thread walk at `wordFloor` and at 1.
Searches search(const Pool& p, const std::string& leftFlank, const std::string& rightFlank, uint32_t gapLen,
                uint16_t wordFloor = 2, uint16_t minCount = 3) {
    const std::string left = leftFlank.substr(leftFlank.size() - 300), right = rightFlank.substr(0, 300);
    const uint32_t maxLen = gapLen + 900 + kK;
    Searches s;
    s.plain = gt::threadWalk(p.kmers, p.words, kK, kW, left, right, maxLen, minCount, 0, 200000, 24);
    s.atFloor = gt::threadWalk(p.kmers, p.words, kK, kW, left, right, maxLen, minCount, wordFloor, 200000, 24);
    s.atOne = gt::threadWalk(p.kmers, p.words, kK, kW, left, right, maxLen, minCount, 1, 200000, 24);
    s.v = gt::decide(s.atFloor, s.atOne);
    return s;
}
std::string show(const Searches& s) {
    return " [k31 " + std::to_string(s.plain.solutions.size()) + ", fW " + std::to_string(s.atFloor.solutions.size()) +
           ", at 1 " + std::to_string(s.atOne.solutions.size()) + ", " + s.v.name() + ":" + s.v.reason + ", weakestW " +
           std::to_string(s.v.weakestWord) + ", runnerUpW " + std::to_string(s.v.runnerUpWord) + "]";
}

// The cycle fixture: P X a X S, the gap between P and S.
struct Cycle {
    std::string P = dna(400, 11), X = dna(40, 12), a = dna(30, 13), S = dna(400, 14);
    Cycle() { if (a[0] == S[0]) a[0] = other(a[0]); }
    std::string fill() const { return X + a + X; }
    std::string truth() const { return P + fill() + S; }
};

// MUST REFUSE. A tandem of 200-base units in which the gap starts and ends: the first 31-mer of
// the right flank recurs in every unit, so the shortest fill ends at its first occurrence. The
// walk has to go on through it and list the fills with more units; every one of them is
// threaded (no read counts the units), and the gap stays open.
void recurringTargetTest() {
    const std::string X = dna(400, 41), Y = dna(400, 42), U = dna(200, 43);
    const std::string genome = X + U + U + U + Y;
    const std::string left = genome.substr(0, 450), right = genome.substr(400 + 3 * 200 - 50);
    Pool p;
    p.tile(genome, 5);
    const Searches s = search(p, left, right, 500);
    std::vector<size_t> lens;
    for (const auto& sol : s.atFloor.solutions) lens.push_back(sol.fill.size());
    std::sort(lens.begin(), lens.end());
    const bool listed = lens.size() >= 3 && lens[0] == 100 && lens[1] == 300 && lens[2] == 500;
    expect(listed, "recurring target: the walk goes through the right flank's first 31-mer and lists 1, 2 and 3 units" + show(s));
    expect(s.v.kind == gt::Verdict::Ambiguous && std::string(s.v.reason) == "several_thread_paths",
           "recurring target: MUST REFUSE, the unit count is not decided" + show(s));
}

void walkTests() {
    std::printf("threadWalk() and decide()\n");
    recurringTargetTest();
    {   // A word of 40 bases twice in the fill, and eleven other copies of it in other contexts.
        const Cycle c;
        Pool p;
        p.tile(c.truth(), 10);
        for (unsigned i = 0; i < 11; ++i) p.tile(dna(200, 100 + i) + c.X + dna(200, 200 + i), 10);
        const Searches s = search(p, c.P, c.S, 100);
        expect(s.plain.solutions.size() >= 2, "cycle: the 31-mer walk spans the gap with several lap counts" + show(s));
        expect(s.atFloor.solutions.size() == 1 && s.atFloor.complete() && s.atFloor.solutions[0].fill == c.fill(),
               "cycle: one thread path, the search complete, the true fill");
        expect(s.v.kind == gt::Verdict::WouldClose && s.v.fill == c.fill() && std::string(s.v.reason) == "single_thread_path",
               "cycle: closes" + show(s));
        expect(s.atFloor.expansions < s.plain.expansions, "cycle: the thread test prunes the walk");
    }
    {   // The second half of the fill has a diverged copy elsewhere, between 35 matching bases on
        // either side: all its 31-mers exist, no read spells it after the first half of the fill.
        const std::string L = dna(400, 21), m1 = dna(50, 22), m2 = dna(44, 23), R = dna(400, 24);
        std::string v2 = m2;
        for (size_t q : {size_t(5), size_t(20), size_t(35)}) v2[q] = other(v2[q]);
        Pool p;
        p.tile(L + m1 + m2 + R, 10);
        p.tile(dna(200, 25) + m1.substr(15) + v2 + R.substr(0, 35) + dna(200, 26), 10);
        const Searches s = search(p, L, R, 114);
        bool chimera = false;
        for (const auto& sol : s.plain.solutions) chimera = chimera || sol.fill == m1 + v2;
        expect(s.plain.solutions.size() == 2 && chimera, "chimera: the 31-mer walk finds the true fill and the chimera" + show(s));
        expect(s.atFloor.solutions.size() == 1 && s.atFloor.solutions[0].fill == m1 + m2 && s.atOne.solutions.size() == 1,
               "chimera: only the true fill has a thread, at the floor and at 1");
        expect(s.v.kind == gt::Verdict::WouldClose && s.v.fill == m1 + m2, "chimera: closes with the true fill" + show(s));
    }
    {   // MUST REFUSE. A tandem unit of 384 bases; 0, 1 or 2 units fit the gap. Every junction has
        // its 31-mers (short reads) and exactly one chain of single long reads across it.
        const std::string P = dna(400, 31), S = dna(400, 32), U = dna(384, 33);
        Pool p;
        p.tile(P, 10);
        p.tile(S, 10);
        p.tile(U, 6);   // 384 - 150 = 39 x 6: the last read ends at the unit's last base
        auto junction = [&](const std::string& a, const std::string& b) {
            const std::string shortRead = a.substr(a.size() - 30) + b.substr(0, 30);
            for (int i = 0; i < 4; ++i) p.read(shortRead);
            const std::string j = a.substr(a.size() - 100) + b.substr(0, 100);
            p.read(j.substr(0, 150));
            p.read(j.substr(50, 150));
        };
        junction(P, S);
        junction(P, U);
        junction(U, S);
        junction(U, U);
        const Searches s = search(p, P, S, 78);
        std::vector<size_t> lens;
        for (const auto& sol : s.atOne.solutions) lens.push_back(sol.fill.size());
        std::sort(lens.begin(), lens.end());
        expect(lens == std::vector<size_t>({0, 384, 768}), "tandem: at word floor 1 the fills are 0, 1 and 2 units" + show(s));
        bool allOne = !s.atOne.solutions.empty();
        for (const auto& sol : s.atOne.solutions) allOne = allOne && sol.weakestWord == 1;
        expect(allOne, "tandem: each of them rests on one read");
        expect(s.atFloor.solutions.empty() && s.atFloor.complete(), "tandem: no path at the word floor");
        expect(s.v.kind == gt::Verdict::None && std::string(s.v.reason) == "no_thread_path" && s.v.fill.empty(),
               "tandem: MUST REFUSE" + show(s));
    }
    {   // MUST REFUSE. Two variants of the fill, both read through.
        const std::string L = dna(400, 41), V = dna(120, 42), R = dna(400, 43);
        std::string V2 = V;
        for (size_t q : {size_t(30), size_t(60), size_t(90)}) V2[q] = other(V2[q]);
        Pool p;
        p.tile(L + V + R, 10);
        p.tile(L + V2 + R, 15);
        const Searches s = search(p, L, R, 120);
        expect(s.atFloor.solutions.size() == 2 && s.atFloor.solutions[0].weakestWord >= 2 && s.atFloor.solutions[1].weakestWord >= 2,
               "variants: both have threads at the word floor" + show(s));
        expect(s.v.kind == gt::Verdict::Ambiguous && std::string(s.v.reason) == "several_thread_paths" && s.v.fill.empty(),
               "variants: MUST REFUSE" + show(s));
    }
    {   // MUST REFUSE. Two 31-mer paths across the gap, spelled by 60-base reads only: no thread.
        const std::string P = dna(400, 51), F = dna(60, 52), S = dna(400, 53);
        std::string F2 = F;
        F2[30] = other(F2[30]);
        Pool p;
        p.tile(P, 10);
        p.tile(S, 10);
        p.tile(P.substr(P.size() - 60) + F + S.substr(0, 60), 5, 60);
        p.tile(P.substr(P.size() - 60) + F2 + S.substr(0, 60), 5, 60);
        const Searches s = search(p, P, S, 33);
        expect(s.plain.solutions.size() == 2, "no thread: two paths at k = 31" + show(s));
        expect(s.atFloor.solutions.empty() && s.atOne.solutions.empty(), "no thread: none at the word floor, none at 1");
        expect(s.v.kind == gt::Verdict::None && std::string(s.v.reason) == "no_thread_path" && s.v.runnerUpWord == 0,
               "no thread: MUST REFUSE" + show(s));
    }
    {   // The weakest word of the true path is read exactly f_W = 2 times: it closes. At a floor
        // of 3 (what a library with threaded false paths would calibrate) it does not.
        const Cycle c;
        Pool p;
        p.tile(c.truth(), 25);
        const Searches s = search(p, c.P, c.S, 100);
        expect(s.plain.solutions.size() >= 2 && s.atFloor.solutions.size() == 1 && s.atFloor.solutions[0].weakestWord == 2,
               "floor: one thread path, its weakest word count 2" + show(s));
        expect(s.v.kind == gt::Verdict::WouldClose && s.v.weakestWord == 2 && s.v.fill == c.fill(),
               "floor: a weakest word count equal to f_W closes");
        const Searches three = search(p, c.P, c.S, 100, 3);
        expect(three.atFloor.solutions.empty() && three.v.kind != gt::Verdict::WouldClose,
               "floor: at f_W = 3 the same path is refused" + show(three));
    }
    {   // decide() on searches that did not finish, and on single-read rivals.
        gt::Search one, none, two, single, strong;
        one.solutions = {{"ACGT", 20, 6}};
        two.solutions = {{"ACGT", 20, 6}, {"ACGA", 20, 5}};
        single.solutions = {{"ACGT", 20, 6}, {"ACGA", 20, 1}};
        strong.solutions = {{"ACGT", 20, 6}, {"ACGA", 20, 3}};
        expect(gt::decide(one, one).kind == gt::Verdict::WouldClose, "decide: one path at the floor and at 1 closes");
        expect(gt::decide(two, two).kind == gt::Verdict::Ambiguous, "decide: two paths at the floor do not");
        const gt::Verdict dom = gt::decide(one, single);
        expect(dom.kind == gt::Verdict::WouldClose && std::string(dom.reason) == "dominant_thread_path" && dom.runnerUpWord == 1,
               "decide: 6 against a single-read path of 1 dominates (ratio 3)");
        const gt::Verdict notDom = gt::decide(one, strong);
        expect(notDom.kind == gt::Verdict::Ambiguous && std::string(notDom.reason) == "not_dominant_over_single_read_path",
               "decide: 6 against 3 does not");
        gt::Search weak;
        weak.solutions = {{"ACGT", 20, 2}};
        gt::Search weakRival;
        weakRival.solutions = {{"ACGT", 20, 2}, {"ACGA", 20, 1}};
        expect(gt::decide(weak, weakRival).kind == gt::Verdict::Ambiguous, "decide: 2 against a single-read path of 1 does not");
        gt::Search truncated = one;
        truncated.truncated = true;
        expect(gt::decide(truncated, one).kind == gt::Verdict::Ambiguous && gt::decide(one, truncated).kind == gt::Verdict::Ambiguous,
               "decide: a search stopped by the budget never closes");
        gt::Search capped = one;
        capped.capped = true;
        expect(gt::decide(capped, one).kind == gt::Verdict::Ambiguous && gt::decide(one, capped).kind == gt::Verdict::Ambiguous,
               "decide: a search stopped at the solution cap never closes");
        expect(gt::decide(none, none).kind == gt::Verdict::None && gt::decide(none, one).kind == gt::Verdict::None,
               "decide: no path at the floor is no closure, whatever word floor 1 finds");
    }
    {   // weakestWord(): the words that touch the fill or straddle a junction.
        const std::string L = dna(300, 61), F = dna(20, 62), R = dna(300, 63);
        Pool p;
        p.tile(L + F + R, 1);
        expect(gt::weakestWord(p.words, kW, kK, L, F, R) >= 1, "weakestWord: every word of a tiled junction is read");
        std::string bad = F;
        bad[10] = other(bad[10]);
        expect(gt::weakestWord(p.words, kW, kK, L, bad, R) == 0, "weakestWord: a fill no read spells has none");
        expect(gt::weakestWord(p.words, kW, kK, L, "", R) == 0, "weakestWord: nor does the direct junction");
        std::string withN = F;
        withN[3] = 'N';
        expect(gt::weakestWord(p.words, kW, kK, L, withN, R) == 0, "weakestWord: a non-ACGT base has no thread");
    }
}

void calibrationTests() {
    std::printf("wordLength(), wordFloorFor(), calibrate(), calibratedDominant(), certify()\n");
    expect(gt::wordLength(99, 150, 31) == 99, "the word is the assembly k");
    expect(gt::wordLength(99, 100, 31) == 65, "at most 2/3 of the read length, odd");
    expect(gt::wordLength(0, 150, 31) == 99, "no assembly k: bounded by the read length");
    expect(gt::wordLength(127, 250, 31) == 127, "never above the widest k-mer");
    expect(gt::wordLength(99, 40, 31) == 0, "reads too short for a word longer than the walk's k: none");

    double q = 0;
    expect(gt::wordFloorFor(0, 0, gt::kAlpha, &q) == 2 && std::fabs(q - 0.1) < 1e-12, "no data: q = sqrt(alpha), f_W = 2 (the prior)");
    expect(gt::wordFloorFor(13, 0) == 2, "13 false paths, none threaded: f_W = 2");
    expect(gt::wordFloorFor(10, 3) == 4, "3 of 10 false paths threaded: f_W = 4");
    expect(gt::wordFloorFor(40, 40) >= 32, "every false path threaded: the floor is out of reach");

    auto control = [](uint16_t trueWeakest, uint16_t trueWord) {
        gt::ControlGap c;
        c.usable = true;
        c.truePathFound = true;
        c.trueWeakest = trueWeakest;
        c.trueWeakestWord = trueWord;
        return c;
    };
    {
        std::vector<gt::ControlGap> few(63, control(20, 5));
        const gt::Calibration cal = gt::calibrate(few);
        expect(cal.prior && cal.wordFloor == gt::kPriorWordFloor && cal.r99 == gt::kDominanceRatio && cal.usable == 63,
               "fewer than 64 usable controls: the prior (f_W = 2, ratio 3.0)");
        expect(gt::calibratedDominant(9, 3, cal) && !gt::calibratedDominant(8, 3, cal), "the prior decides by the ratio 3.0 alone");
    }
    {
        std::vector<gt::ControlGap> ctl;
        for (int i = 0; i < 100; ++i) ctl.push_back(control(static_cast<uint16_t>(10 + i % 21), static_cast<uint16_t>(i % 10 == 0 ? 0 : 5)));
        ctl[0].falseWeakest = {2, 4};
        ctl[0].falseWeakestWord = {0, 0};
        ctl[1].falseWeakest = {3};
        ctl[1].falseWeakestWord = {0};
        gt::ControlGap unusable;
        ctl.push_back(unusable);
        const gt::Calibration cal = gt::calibrate(ctl);
        expect(!cal.prior && cal.controls == 101 && cal.usable == 100 && cal.falsePaths == 3 && cal.falseThreaded == 0 && cal.wordFloor == 2,
               "100 usable controls, 3 false paths without a thread: calibrated, f_W = 2");
        expect(cal.trueThreadless == 10 && cal.trueWordMedian == 5, "the true paths' threads are summarised");
        expect(cal.n99 == 4 && cal.r99 > 2.5 && cal.r99 <= 3.0, "n99 is the strongest false path, r99 the tail of true/true ratios (30/10 at most)");
        expect(gt::calibratedDominant(12, 4, cal), "runner-up within the false paths' range and ratio 3: dominant");
        expect(!gt::calibratedDominant(20, 9, cal), "runner-up above it and ratio below r99: not dominant");
        expect(gt::calibratedDominant(30, 9, cal), "ratio above r99: dominant");
        ctl[2].falseWeakest = {6, 6, 6};
        ctl[2].falseWeakestWord = {1, 2, 1};
        const gt::Calibration threaded = gt::calibrate(ctl);
        expect(threaded.falseThreaded == 3 && threaded.wordFloor > 2, "false paths with threads raise the word floor");
    }
    {   // certify(): the flanks must be this locus's alone, and the true path must not be hideable.
        // 256 controls, 64 per virtual gap length, flank depth 36-44. The true paths' weakest W-mer
        // count: 6 at 7 and 40 bases; 5 at 114 bases, one control 1; 3 at 300 bases, twelve
        // controls 1 and three 0 (a library of moderate depth).
        std::vector<gt::ControlGap> ctl;
        int n114 = 0, n300 = 0;
        for (int i = 0; i < 256; ++i) {
            gt::ControlGap c = control(20, 6);
            c.gapLen = gt::kVirtualGapLengths[i % 4];
            c.flankDepth = 36 + i % 9;
            if (c.gapLen == 114) c.trueWeakestWord = n114++ == 0 ? 1 : 5;
            if (c.gapLen == 300) { c.trueWeakestWord = n300 < 3 ? 0 : n300 < 15 ? 1 : 3; ++n300; }
            ctl.push_back(c);
        }
        const gt::Calibration cal = gt::calibrate(ctl);
        auto near = [](double a, double b) { return std::fabs(a - b) < 1e-9; };
        expect(!cal.prior && cal.bucketLen == std::vector<int>({7, 40, 114, 300}) && cal.flankControls == 256,
               "calibrate(): one bucket per virtual gap length, the flank depth of every control");
        expect(near(gt::pTrueHidden(cal, 64, 0), 0.5 / 65) && near(gt::pTrueHidden(cal, 64, 1), 1.5 / 65),
               "pTrueHidden: a 64 base fill reads the 114 base controls (none without a thread, one at 1)");
        expect(near(gt::pTrueHidden(cal, 130, 0), 3.5 / 65) && near(gt::pTrueHidden(cal, 130, 1), 15.5 / 65),
               "pTrueHidden: a 130 base fill reads the 300 base controls (3 without a thread, 15 at 1 or less)");
        expect(gt::pTrueHidden(cal, 301, 0) == 1.0 && near(gt::pTrueHidden(cal, 7, 3), 0.5 / 65),
               "pTrueHidden: no calibration beyond the longest virtual gap; the shortest bucket for the shortest fill");
        expect(gt::pFlankShared(cal, 40) < 0.001 && gt::pFlankShared(cal, 46) < 0.01 && gt::pFlankShared(cal, 52) > 0.01 &&
               gt::pFlankShared(cal, 80) > 0.99 && gt::pFlankShared(cal, 480) > 0.999 && gt::pFlankShared(cal, 0) == 1.0,
               "pFlankShared: the control depth is one copy, 1.3 times it is not certified, twice or twelve times it is shared; "
               "no depth, no certificate [" + std::to_string(gt::pFlankShared(cal, 46)) + ", " + std::to_string(gt::pFlankShared(cal, 52)) + "]");
        auto verdict = [](size_t fill, uint16_t best, uint16_t runnerUp) {
            gt::Verdict v;
            v.kind = gt::Verdict::WouldClose;
            v.solutions = 1;
            v.fill = std::string(fill, 'A');
            v.weakestWord = best;
            v.runnerUpWord = runnerUp;
            v.reason = runnerUp ? "dominant_thread_path" : "single_thread_path";
            return v;
        };
        gt::Verdict v = verdict(64, 4, 0);
        gt::certify(v, cal, 40);
        expect(v.kind == gt::Verdict::WouldClose && v.risk <= gt::kAlpha && v.pShared < 0.001,
               "certify: one thread path, single-copy flanks: closes");
        v = verdict(64, 4, 0);
        gt::certify(v, cal, 80);
        expect(v.kind == gt::Verdict::Ambiguous && std::string(v.reason) == "flanks_not_single_copy",
               "certify MUST REFUSE flanks at twice the control depth: the one thread path may be another copy's");
        v = verdict(64, 4, 0);
        gt::certify(v, cal, 480);
        expect(v.kind == gt::Verdict::Ambiguous && std::string(v.reason) == "flanks_not_single_copy",
               "certify MUST REFUSE flanks in a twelve-copy dispersed repeat until fragments tie the fill to this locus");
        v = verdict(64, 4, 0);
        gt::certify(v, cal, 0);
        expect(v.kind == gt::Verdict::Ambiguous, "certify MUST REFUSE flanks whose depth cannot be measured");
        v = verdict(130, 3, 1);
        gt::certify(v, cal, 40);
        expect(v.kind == gt::Verdict::Ambiguous && std::string(v.reason) == "runner_up_may_be_true_path" && v.pHidden > 0.2,
               "certify MUST REFUSE 3 reads against 1 across 130 bases: a true path is that weak in 15 of 64 controls");
        v = verdict(64, 6, 1);
        gt::certify(v, cal, 40);
        expect(v.kind == gt::Verdict::Ambiguous && std::string(v.reason) == "runner_up_may_be_true_path",
               "certify MUST REFUSE a single-read runner-up where one control's true path is as weak");
        v = verdict(30, 6, 1);
        gt::certify(v, cal, 40);
        expect(v.kind == gt::Verdict::WouldClose && v.risk <= gt::kAlpha,
               "certify: the same runner-up closes where no control's true path is that weak (40 base controls)");
        v = verdict(400, 6, 0);
        gt::certify(v, cal, 40);
        expect(v.kind == gt::Verdict::Ambiguous && std::string(v.reason) == "fill_longer_than_calibrated",
               "certify MUST REFUSE a fill longer than every virtual gap");
        std::vector<gt::ControlGap> few(ctl.begin(), ctl.begin() + 63);
        const gt::Calibration prior = gt::calibrate(few);
        v = verdict(64, 4, 0);
        gt::certify(v, prior, 40);
        expect(prior.prior && v.kind == gt::Verdict::Ambiguous && std::string(v.reason) == "no_calibration",
               "certify MUST REFUSE without the calibration: no posterior, the ladder's refusal stands");
        gt::Verdict open;
        open.kind = gt::Verdict::Ambiguous;
        open.solutions = 2;
        open.reason = "several_thread_paths";
        gt::certify(open, cal, 40);
        expect(open.kind == gt::Verdict::Ambiguous && std::string(open.reason) == "several_thread_paths", "certify never turns a refusal into a closure");
    }
}

// ---- closeGaps() ---------------------------------------------------------------------------------

constexpr size_t kFlankLen = 1500;

void pairs(std::vector<Pair>& out, const std::string& seq, size_t step, size_t frag = 350) {
    for (size_t p = 0; p + frag <= seq.size(); p += step) out.push_back({seq.substr(p, kRead), rc(seq.substr(p + frag - kRead, kRead))});
}

struct Closed {
    std::vector<std::string> contigs;
    ts::GapFillStats st;
    std::string log;
};
Closed close(const std::string& scaffold, const ts::SequenceStore& reads, const char* thread, const char* domcal = nullptr,
             const ts::GapFillThreadContext* ctx = nullptr) {
    setFlag("TESSERACT_GAPFILL_THREAD_WORD", thread);
    setFlag("TESSERACT_GAPFILL_DOMINANCE_CAL", domcal);
    Closed c;
    c.contigs = {scaffold};
    StderrCapture cap;
    cap.start();
    c.st = ctx ? ts::closeGaps(c.contigs, reads, 2, 31, 300, nullptr, nullptr, nullptr, ctx) : ts::closeGaps(c.contigs, reads, 2, 31, 300);
    c.log = cap.stop();
    setFlag("TESSERACT_GAPFILL_THREAD_WORD", nullptr);
    setFlag("TESSERACT_GAPFILL_DOMINANCE_CAL", nullptr);
    return c;
}
bool has(const std::string& s, const std::string& what) { return s.find(what) != std::string::npos; }

// MUST REFUSE (review finding 1). A 114 base gap inside a 1,400 base repeat of 2 or 4 copies that
// differ at 3 bases inside the gap only: 150 base reads, inserts 350 +/- 60, 0.2 % errors,
// uniform depth or the gap's own copy thinned to 30 % where a read touches the gap. No read and
// no fragment can tell the copies apart, so the only correct outcomes are the true fill or an
// open gap. Before the certificate GT wrote another copy's sequence in 52 of 65 closures.
void simulatedRepeatTest() {
    int triggered = 0, wrong = 0, closedRight = 0;
    std::string firstWrong;
    for (int mode = 0; mode < 2; ++mode)
        for (const double depth : {20.0, 40.0})
            for (const int copies : {2, 4}) {
                if (mode == 0 && depth > 20.0) continue;        // uniform 40x: GT never closed
                if (mode == 1 && depth > 20.0 && copies == 4) continue;
                for (int t = 0; t < 4; ++t) {
                    std::mt19937_64 rng(static_cast<uint64_t>(1000 * t + copies + static_cast<int>(depth) * 7 + mode * 13));
                    auto rnd = [&](size_t n) { std::string s(n, 'A'); for (auto& ch : s) ch = "ACGT"[rng() & 3]; return s; };
                    const size_t R = 1400, G = 114;
                    const std::string core = rnd(R);
                    std::vector<std::string> cp(static_cast<size_t>(copies), core);
                    for (int c = 1; c < copies; ++c)
                        for (const size_t q : {size_t(20), size_t(57), size_t(90)}) {
                            char& x = cp[static_cast<size_t>(c)][643 + q];
                            const char o = x;
                            while (x == o) x = "ACGT"[rng() & 3];
                        }
                    std::vector<std::string> locus;
                    for (int c = 0; c < copies; ++c) { const std::string behind = rnd(1500); locus.push_back(rnd(1500) + cp[static_cast<size_t>(c)] + behind); }
                    const std::string uniq = rnd(80 * 900);
                    std::vector<Pair> pr;
                    auto sim = [&](const std::string& s, double d, size_t dipLo, size_t dipHi, double keep) {
                        const size_t n = static_cast<size_t>(d * static_cast<double>(s.size()) / 300.0);
                        draws::normal_distribution<double> ins(350, 60);
                        for (size_t i = 0; i < n; ++i) {
                            const size_t f = static_cast<size_t>(std::max(160.0, ins(rng)));
                            if (f >= s.size()) continue;
                            const size_t p = rng() % (s.size() - f);
                            bool hit = false;
                            for (const size_t st : {p, p + f - 150}) hit = hit || (st < dipHi && st + 150 > dipLo);
                            if (hit && static_cast<double>(rng() % 10000) / 10000.0 > keep) continue;
                            std::string a = s.substr(p, 150), b = rc(s.substr(p + f - 150, 150));
                            for (std::string* r : {&a, &b})
                                for (char& ch : *r)
                                    if (rng() % 1000 < 2) ch = "ACGT"[rng() & 3];
                            pr.push_back({a, b});
                        }
                    };
                    const size_t gs = 1500 + 643;
                    for (int c = 0; c < copies; ++c)
                        sim(locus[static_cast<size_t>(c)], depth, c == 0 ? gs : 0, c == 0 ? gs + G : 0, mode ? 0.3 : 1.0);
                    sim(uniq, depth, 0, 0, 1);
                    const ts::SequenceStore reads = store(pr, "gt-sim");
                    const std::string scaf = locus[0].substr(0, gs) + std::string(G, 'N') + locus[0].substr(gs + G);
                    ts::GapFillThreadContext ctx;
                    ctx.assemblyK = 99;
                    for (size_t i = 0; i + 900 <= uniq.size(); i += 900) ctx.controls.push_back(uniq.substr(i, 900));
                    const Closed rel = close(scaf, reads, "0", nullptr, &ctx);
                    if (rel.st.gapsClosed) continue;           // the ladder's own closure: not GT's
                    const Closed d = close(scaf, reads, "1", nullptr, &ctx);
                    if (!has(d.log, "[gapfill-thread] gap=")) continue;
                    ++triggered;
                    if (d.contigs[0] == scaf) continue;
                    if (d.contigs[0] == locus[0]) { ++closedRight; continue; }
                    ++wrong;
                    if (firstWrong.empty()) {
                        const auto l = lines(d.log, "[gapfill-thread]");
                        firstWrong = " | mode " + std::to_string(mode) + " depth " + std::to_string(static_cast<int>(depth)) + " copies " +
                                     std::to_string(copies) + " trial " + std::to_string(t) + (l.empty() ? std::string() : " " + l[0]);
                    }
                }
            }
    expect(triggered >= 8, "simulated repeat: the thread search is triggered (" + std::to_string(triggered) + " gaps)");
    expect(wrong == 0, "simulated repeat: MUST REFUSE, no gap is filled with another copy's sequence (" + std::to_string(wrong) +
                       " wrong, " + std::to_string(closedRight) + " right, of " + std::to_string(triggered) + ")" + firstWrong);
}

void closeGapsTests() {
    std::printf("closeGaps()\n");
    const std::string P = dna(kFlankLen, 71), S = dna(kFlankLen, 74);
    Cycle c;
    c.P = P;
    c.S = S;
    if (c.a[0] == c.S[0]) c.a[0] = other(c.a[0]);
    const std::string truth = c.truth();
    const std::string scaffold = P + std::string(100, 'N') + S;
    std::vector<Pair> pr;
    pairs(pr, truth, 4);
    const ts::SequenceStore reads = store(pr, "gt-cycle");

    const Closed off = close(scaffold, reads, nullptr);
    expect(off.contigs.size() == 1 && off.contigs[0] == scaffold && off.st.gapsAmbiguous == 1 && off.st.gapsClosed == 0,
           "flag unset: the ladder leaves the cycle gap open as ambiguous");
    expect(!has(off.log, "[gapfill-thread") && !has(off.log, "[gapfill-domcal"), "flag unset: no thread or dominance line");
    const Closed zero = close(scaffold, reads, "0", "0");
    expect(zero.contigs == off.contigs && zero.log == off.log && zero.st.gapsAmbiguous == off.st.gapsAmbiguous,
           "flag 0: contigs and log identical to the flag unset");

    const Closed audit = close(scaffold, reads, "2");
    const auto al = lines(audit.log, "[gapfill-thread]");
    expect(audit.contigs == off.contigs && audit.st.gapsAmbiguous == 1 && audit.st.gapsClosed == 0, "audit: contigs and counters unchanged");
    expect(al.size() == 1 && has(al[0], "release=ambiguous_paths") && has(al[0], "verdict=ambiguous") && has(al[0], "reason=no_calibration") &&
           has(al[0], "mode=audit") && field(al[0], "W") == 99 && field(al[0], "fW") == 2 && field(al[0], "solutions") == 1 &&
           field(al[0], "fill") == 110,
           "audit: one line, one thread path with a 110 base fill, not certified without controls" + (al.empty() ? std::string() : " | " + al[0]));
    expect(has(audit.log, "[gapfill-thread-cal]") && has(audit.log, "basis=prior"), "audit: without control windows the prior is used");

    // MUST REFUSE: without the library's controls there is no posterior, and the ladder's refusal stands.
    const Closed decide = close(scaffold, reads, "1");
    expect(decide.contigs == off.contigs && decide.st.gapsClosed == 0 && decide.st.gapsAmbiguous == 1,
           "decide without controls: MUST REFUSE, the gap stays open and is still counted as ambiguous");
    expect(has(decide.log, "[gapfill-thread-result] mode=1") && has(decide.log, "triggered=1 wouldClose=0 closed=0"),
           "decide without controls: the result line counts no closure");

    {   // The calibration on control windows: single-copy sequence the same reads cover at the same depth.
        const std::string genome = dna(70 * 900, 81);
        std::vector<Pair> pr2 = pr;
        pairs(pr2, genome, 4);
        const ts::SequenceStore reads2 = store(pr2, "gt-controls");
        ts::GapFillThreadContext ctx;
        ctx.assemblyK = 99;
        for (size_t i = 0; i + 900 <= genome.size(); i += 900) ctx.controls.push_back(genome.substr(i, 900));
        const Closed cal = close(scaffold, reads2, "1", nullptr, &ctx);
        const auto cl = lines(cal.log, "[gapfill-thread-cal]");
        expect(cl.size() == 1 && has(cl[0], "basis=controls") && field(cl[0], "controls") == 70 && field(cl[0], "usable") >= 64 &&
               field(cl[0], "truePathFound") >= 64 && field(cl[0], "falseThreaded") == 0 && field(cl[0], "fW") == 2 &&
               field(cl[0], "flankControls") >= 64,
               "controls: the true path is found in the virtual gaps, no false path is threaded, f_W = 2" +
               (cl.empty() ? std::string() : " | " + cl[0]));
        const auto gl = lines(cal.log, "[gapfill-thread]");
        expect(cal.contigs.size() == 1 && cal.contigs[0] == truth && cal.st.gapsClosed == 1 && cal.st.gapsAmbiguous == 0,
               "controls: single-copy flanks, one thread path: the gap closes with the true fill" + (gl.empty() ? std::string() : " | " + gl[0]));
        expect(has(cal.log, "triggered=1 wouldClose=1 closed=1"), "controls: the result line counts one closure");
        const Closed aud = close(scaffold, reads2, "2", nullptr, &ctx);
        expect(aud.contigs == off.contigs && has(aud.log, "verdict=would_close") && has(aud.log, "wouldClose=1 closed=0"),
               "controls, audit: the same verdict, contigs unchanged");

        // MUST REFUSE: the same locus read at twice the control depth. Its flanks are then not
        // known to be one copy, and the one thread path may be any copy's.
        std::vector<Pair> pr3 = pr2;
        pairs(pr3, truth, 4);
        const ts::SequenceStore reads3 = store(pr3, "gt-controls-2x");
        const Closed twice = close(scaffold, reads3, "1", nullptr, &ctx);
        const auto tl = lines(twice.log, "[gapfill-thread]");
        expect(twice.contigs == off.contigs && tl.size() == 1 && has(tl[0], "reason=flanks_not_single_copy"),
               "controls: MUST REFUSE flanks at twice the control depth" + (tl.empty() ? std::string() : " | " + tl[0]));
    }
    simulatedRepeatTest();
    {   // DC: audit only.
        const Closed dc = close(scaffold, reads, nullptr, "2");
        const auto dl = lines(dc.log, "[gapfill-domcal]");
        expect(dc.contigs == off.contigs && dc.st.gapsAmbiguous == 1, "dominance audit: contigs unchanged");
        expect(dl.size() == 1 && has(dl[0], "release=ambiguous") && has(dl[0], "calibrated=ambiguous") && !has(dc.log, "[gapfill-thread]"),
               "dominance audit: the ambiguous gap is logged; no thread search without its flag");
    }
    {   // A gap the ladder closes is not examined.
        const std::string fill = dna(60, 91);
        const std::string genome = P + fill + S, scaf = P + std::string(60, 'N') + S;
        std::vector<Pair> q;
        pairs(q, genome, 4);
        const ts::SequenceStore r = store(q, "gt-single");
        const Closed o = close(scaf, r, nullptr), d = close(scaf, r, "1");
        expect(o.contigs.size() == 1 && o.contigs[0] == genome && d.contigs == o.contigs, "single path: closed by the ladder, identically with the flag");
        expect(lines(d.log, "[gapfill-thread]").empty() && has(d.log, "triggered=0 wouldClose=0 closed=0"),
               "single path: the thread search is not triggered");
    }
    {   // MUST REFUSE in decide mode: two real variants of the fill.
        const std::string V = dna(120, 95);
        std::string V2 = V;
        for (size_t q : {size_t(30), size_t(60), size_t(90)}) V2[q] = other(V2[q]);
        const std::string scaf = P + std::string(120, 'N') + S;
        std::vector<Pair> q;
        pairs(q, P + V + S, 6);
        pairs(q, P + V2 + S, 8);
        const ts::SequenceStore r = store(q, "gt-variants");
        const Closed o = close(scaf, r, nullptr), d = close(scaf, r, "1");
        const auto dl = lines(d.log, "[gapfill-thread]");
        expect(o.contigs[0] == scaf && d.contigs == o.contigs, "variants: MUST REFUSE, the gap stays open in decide mode");
        expect(dl.size() == 1 && has(dl[0], "verdict=ambiguous") && has(dl[0], "reason=several_thread_paths"),
               "variants: logged as several thread paths" + (dl.empty() ? std::string() : " | " + dl[0]));
    }
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    walkTests();
    calibrationTests();
    closeGapsTests();
    return finish("test_gapfill_thread");
}
