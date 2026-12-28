// TESSERACT_CIRCLE_LR: circle against linear end (src/circle_lr.*, closureRoutes and the record stage of src/p2_emit.*).
//
// 1. readProb: equal to the sum over every alignment, enumerated by an independent recursion, for the through and
//    the exit model; both are probability distributions over reads (they sum to 1 over all 4^n reads).
// 2. slip rates and the exit background: a zero count is not a zero rate; no calibration = no decision.
// 3. decide() on exact counts at 0.3x, 1x, 10x and 100x: circle accepted, linear end and tandem arrays refused.
// 4. chooseAllele: the majority route; a tie and a half-and-half mixture stay undecided.
// 5. closureRoutes: self, a bubble of several segments, and every kind of open region.
// 6. the record stage on simulated reads with homopolymer slips: off = today, 2 = today plus log lines, 1 = the
//    true circle with the true homopolymer length (at 0.3x: or none); the false circles stay linear.
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <random>
#include <string>
#include <vector>
#include <unistd.h>

#include "rule_count.h"
#include "steady_draws.h"
#include "circle_lr.h"
#include "p2_emit.h"
#include "test_env.h"

namespace {
using namespace ts::circlelr;
int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", what.c_str());
    if (!ok) ++failures;
}
std::mt19937_64 rng(20261222);
double uni() { return draws::uniform_real_distribution<double>(0, 1)(rng); }
std::string dna(size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = "ACGT"[rng() % 4];
    return s;
}
std::string rc(const std::string& s) { return ts::reverseComplement(s); }

// ---- 1. enumeration -------------------------------------------------------------------------------
// Every alignment, written as a walk over states: 'm' ready, 'i' insertion open, 'd' deletion open.
struct Brute {
    const std::vector<uint8_t>& q;
    const Ref& r;
    const ErrorModel& m;
    long b, x0;                        // exit boundary (-1 = through model); start, for the band on the net indel
    double emit(long j, int c) const { return r.code[j] == c ? 1 - m.mismatch : m.mismatch / 3; }
    double insert(long j, int c) const { return !r.inRun[j] ? 0.25 : r.code[j] == c ? 0.97 : 0.01; }
    double go(size_t i, long j, char st, bool arrived) const {
        if (std::labs(j - x0 - static_cast<long>(i)) > kSlipBand) return 0;
        if (i == q.size()) return st == 'd' ? 0 : 1;
        if (b >= 0 && j == b && arrived) return std::pow(0.25, static_cast<double>(q.size() - i));
        const long J = static_cast<long>(r.code.size());
        if (j >= J) return 0;
        double p = 0;
        const double stay = st == 'm' ? 1 - r.ins[j] - r.del[j] : 1 - m.extend;
        p += stay * emit(j, q[i]) * go(i + 1, j + 1, 'm', true);
        if (st == 'm' || st == 'i') p += (st == 'm' ? r.ins[j] : m.extend) * insert(j, q[i]) * go(i + 1, j, 'i', false);
        if (st == 'm' || st == 'd') p += (st == 'm' ? r.del[j] : m.extend) * go(i, j + 1, 'd', true);
        return p;
    }
};

void testReadModel() {
    ErrorModel m;
    m.mismatch = 0.03;
    m.extend = 0.2;
    for (int l = 0; l <= kMaxRun; ++l) { m.ins[l] = 0.02 + 0.03 * l; m.del[l] = 0.01 + 0.04 * l; }
    const Ref r = makeRef("CGAAAAATCCGTAAACGTTACGATTACAGGCAT", m);
    double worst = 0;
    for (int t = 0; t < 300; ++t) {
        std::vector<uint8_t> q(1 + rng() % 7);
        for (auto& c : q) c = static_cast<uint8_t>(rng() % 4);
        const long x0 = static_cast<long>(rng() % 6), b = x0 + 1 + static_cast<long>(rng() % 8);
        const ReadProb p = readProb(q, r, x0, 0, b, b, m);
        const double through = Brute{q, r, m, -1, x0}.go(0, x0, 'm', true), exit = Brute{q, r, m, b, x0}.go(0, x0, 'm', true);
        worst = std::max({worst, std::fabs(std::exp(p.through) / through - 1), std::fabs(std::exp(p.exit) / exit - 1)});
    }
    std::printf("      largest relative error against enumeration: %.2e\n", worst);
    check(worst < 1e-9, "read model: forward sums equal the enumeration of every alignment in the band (300 reads, both models)");

    double sumThrough = 0, sumExit = 0;
    const int n = 6;
    for (int code = 0; code < (1 << (2 * n)); ++code) {
        std::vector<uint8_t> q(n);
        for (int i = 0; i < n; ++i) q[static_cast<size_t>(i)] = static_cast<uint8_t>((code >> (2 * i)) & 3);
        const ReadProb p = readProb(q, r, 2, 1, 5, 7, m);
        sumThrough += std::exp(p.through);
        sumExit += std::exp(p.exit);
    }
    std::printf("      total probability of all reads: through %.9f, exit %.9f\n", sumThrough, sumExit);
    check(std::fabs(sumThrough - 1) < 1e-4, "read model: the through probabilities of all reads sum to 1");
    check(std::fabs(sumExit - 1) < 0.02, "read model: the exit probabilities of all reads sum to 1 (start uncertainty aside)");

    // a read far from the exit says nothing; a slipped read through a homopolymer speaks for the circle
    ErrorModel lib;
    lib.ins[12] = lib.del[12] = 0.04;
    const std::string L = "GCTTACCTACTGTTAACGGCAACGCAGAAG", R = "TTGCAGTCAGGCCGGAACGGCTGCTGAACC";
    const std::string circle = dna(60) + L + std::string(12, 'A') + R + dna(60);
    const Ref ref = makeRef(circle, lib), back = reversed(ref);
    auto codes = [](const std::string& s) {
        std::vector<uint8_t> v;
        for (char c : s) v.push_back(static_cast<uint8_t>(std::string("ACGT").find(c)));
        return v;
    };
    ExitWindow w = exitWindow(0);
    const long J = 60 + 30 + 12;
    w.leftLo += J; w.leftHi += J; w.rightLo += J; w.rightHi += J;
    const ReadEvidence whole = readEvidence(codes(L + std::string(12, 'A') + R), ref, back, 60, 4, w, lib);
    const ReadEvidence slip = readEvidence(codes(L + std::string(11, 'A') + R), ref, back, 60, 4, w, lib);
    const ReadEvidence away = readEvidence(codes(circle.substr(5, 60)), ref, back, 5, 4, w, lib);
    const ReadEvidence out = readEvidence(codes(L + std::string(12, 'A') + dna(30)), ref, back, 60, 4, w, lib);
    std::printf("      log LR of an exit: exact %.1f, slipped %.1f, away %.2g, leaving %.1f\n", whole.crossLr(), slip.crossLr(), away.crossLr(), out.right);
    check(whole.crossLr() < -20 && slip.crossLr() < -15, "read evidence: a read with an 11 in place of the 12 still runs through");
    check(std::fabs(away.crossLr()) < 0.01, "read evidence: a read that never reaches the join says nothing");
    check(out.right > 15 && out.exitLr(false) > 15, "read evidence: foreign sequence read before the join speaks for an exit");
    check(out.exitLr(true) < 0, "read evidence: the same bases read after the join do not");
}

// ---- 2. calibration ----------------------------------------------------------------------------------
Background backgroundOf(size_t sites, double depth, double rate) {
    std::vector<std::vector<double>> l;
    draws::poisson_distribution<int> thr(depth), ex(depth * rate);
    for (size_t i = 0; i < sites; ++i) { const int out = ex(rng); l.push_back(exitLikelihood(thr(rng), out)); }
    return fitBackground(l);
}

void testCalibration() {
    SlipCounts none;
    ErrorModel m;
    fitSlips(none, m);
    check(m.ins[12] > 0 && m.del[12] > 0 && m.ins[12] < 1e-3, "slips: without data the prior, never zero");
    SlipCounts c;
    c.same[8] = 5000; c.less[8] = 25; c.more[8] = 10;
    c.same[12] = 867; c.less[12] = 39; c.more[12] = 33;
    fitSlips(c, m);
    check(std::fabs(m.del[12] - 0.04) < 0.005 && std::fabs(m.ins[12] - 0.034) < 0.005, "slips: the rates of the counts");
    bool rising = true;
    for (int l = 2; l <= kMaxRun; ++l) rising = rising && m.del[l] >= m.del[l - 1] && m.ins[l] >= m.ins[l - 1];
    check(rising && m.del[14] >= m.del[12], "slips: never falling with the length, lengths without data borrow");

    const Background zero = backgroundOf(200, 50, 0);
    check(zero.ready() && zero.mean > 1e-6, "background: no exit in 10,000 fragments is still a positive rate");
    const Background some = backgroundOf(400, 50, 0.01);
    check(some.mean > 0.007 && some.mean < 0.014, "background: a 1 % rate is recovered");
    check(!backgroundOf(kMinSites - 1, 50, 0).ready(), "background: too few sites is no calibration");
    Evidence e;
    e.fragmentLr.assign(100, -20);
    e.through = e.expected = 100;
    check(!decide(e, Background(), Background(), Background()).decided, "no calibration: undecided, the caller keeps today's rule");
}

// ---- 3. decisions -------------------------------------------------------------------------------------
void testDecide() {
    const Background bg = backgroundOf(1000, 40, 0.002), pb = backgroundOf(1000, 60, 0.004);
    const double chrom = 40, shallow = 25;
    for (double level : {0.3, 1.0, 10.0, 100.0}) {
        const double d = chrom * level;
        const std::string at = " at " + std::to_string(level).substr(0, level < 1 ? 3 : level < 10 ? 1 : level < 100 ? 2 : 3) + "x";
        Evidence e;
        e.expected = d;
        e.cv2 = 0.02;
        e.copies = d / shallow;
        const size_t n = static_cast<size_t>(d), noise = static_cast<size_t>(d * 0.002 + 0.5);
        e.fragmentLr.assign(n, -25.0);
        for (size_t i = 0; i < noise; ++i) e.fragmentLr.push_back(25.0);
        e.through = static_cast<double>(n);
        e.pairsThrough = 1.5 * d;
        e.pairsOut = std::floor(1.5 * d * 0.004);
        // At 100x an exit share of 0.2 % is also what an array of 200 copies shows: a circle as noisy as the
        // library's other places may stay open there, but it is never spoken against; a cleaner one is accepted.
        check(level < 100 ? decide(e, bg, pb, pb).circular() : !decide(e, bg, pb, pb).against(), "decide: a circle is accepted" + at);
        Evidence clean = e;
        clean.fragmentLr.assign(n, -25.0);
        clean.pairsOut = 0;
        check(decide(clean, bg, pb, pb).circular(), "decide: a circle without exits is accepted" + at);
        Evidence cut = e;            // nothing crosses, both ends run on into other sequence
        cut.fragmentLr.assign(2 * n, 25.0);
        cut.through = 0;
        cut.pairsThrough = 0;
        cut.pairsOut = 2 * d;
        check(decide(cut, bg, pb, pb).against(), "decide: ends that run on elsewhere are spoken against" + at);
        check(!decide(cut, bg, pb, pb).circular(), "decide: ends that run on elsewhere are refused" + at);
        Evidence quiet = e;          // a linear molecule: its reads simply stop
        quiet.fragmentLr.clear();
        quiet.through = std::floor(0.1 * d);
        quiet.fragmentLr.assign(static_cast<size_t>(quiet.through), -25.0);
        check(decide(quiet, bg, pb, pb).against(), "decide: quiet ends are spoken against" + at);
        check(!decide(quiet, bg, pb, pb).circular(), "decide: a linear molecule's quiet ends are refused" + at);
        // a tandem array of n copies with flanks at the shallowest depth of the library
        const double copies = std::max(2.0, d / shallow);
        Evidence arr = e;
        arr.copies = copies;
        const double flank = d / copies;
        arr.through = std::floor(d - flank);
        arr.fragmentLr.assign(static_cast<size_t>(arr.through), -25.0);
        for (int i = 0; i < static_cast<int>(flank + 0.5); ++i) arr.fragmentLr.push_back(25.0);
        arr.pairsThrough = 1.5 * (d - flank);
        arr.pairsOut = 1.5 * 2 * flank;
        if (level < 100) check(decide(arr, bg, pb, pb).against(), "decide: a tandem array is spoken against" + at);
        check(!decide(arr, bg, pb, pb).circular(), "decide: a tandem array is refused" + at);
    }
    for (double copies : {2.0, 5.0, 10.0, 30.0, 100.0, 300.0}) {
        for (int flanks = 1; flanks <= 2; ++flanks) {
            Evidence arr;
            arr.expected = 40 * copies; arr.cv2 = 0.02; arr.copies = 40 * copies / shallow;
            arr.through = 40 * (copies - 1);
            arr.fragmentLr.assign(static_cast<size_t>(arr.through), -25.0);
            arr.fragmentLr.insert(arr.fragmentLr.end(), static_cast<size_t>(20 * flanks), 25.0);
            const Verdict v = decide(arr, bg, pb, pb);      // no pairs at all: the reads alone must refuse
            std::printf("      array of %.0f, %d flank(s) seen, reads only: llr_exit %.1f\n", copies, flanks, v.exit);
            check(!v.circular(), "decide: reads alone refuse an array of " + std::to_string(static_cast<int>(copies)) + " with " +
                                     std::to_string(flanks) + " flank(s) seen");
        }
    }
    // A circle cleaner than the library's other places, at any depth: never evidence of an end.
    const Background loud = backgroundOf(243, 22, 0.012);
    for (double depth : {12.0, 40.0, 400.0, 4000.0, 16000.0, 60000.0}) for (double q : {0.0, 0.0005, 0.0017, 0.005}) {
        const double x = exitLlr(exitLikelihood(std::round(depth * (1 - q)), std::round(depth * q)), loud, exitShareFloor(2 * depth / 22));
        check(x > -std::log(kLoss), "decide: fewer exits than the background do not take a circle back, depth " + std::to_string(int(depth)) +
                                        " share " + std::to_string(q) + " llr " + std::to_string(x));
    }
    double mass = 0;
    for (size_t g = 0; g < kGrid; ++g) mass += atMostBackground(loud)[g] * qWidth()[g];
    check(std::fabs(mass - 1) < 1e-9, "decide: the circle's exit share is a density");
    // A verified circle is taken back at kLoss : 1, not on a hint.
    Verdict hint;
    hint.decided = true; hint.exit = 14; hint.throughLr = 4000; hint.pair = -0.5;
    check(!hint.against(), "decide: a pair ratio of -0.5 is a hint, not evidence");
    hint.pair = -4.7;
    check(hint.against(), "decide: 100 to 1 is");
    // What today's rule accepts: 9 % of the reads leaving, all through reads present.
    Evidence nine;
    nine.expected = 4000; nine.cv2 = 0.01; nine.copies = 160;
    nine.through = 3640;
    nine.fragmentLr.assign(3640, -25.0);
    nine.fragmentLr.insert(nine.fragmentLr.end(), 360, 25.0);
    check(!decide(nine, bg, pb, pb).circular(), "decide: 9 % coherent exits at 100x are refused (today's clip limit is 10 %)");
    bool rising = true;
    for (double cv2 : {0.0, 0.05, 0.4})
        for (double x = 1; x <= 400; ++x) rising = rising && throughLlr(x, 150, cv2) > throughLlr(x - 1, 150, cv2);
    check(rising, "through: each further fragment across the join speaks for the circle");
    Evidence thin;
    thin.expected = 3; thin.cv2 = 0.02; thin.copies = 1; thin.through = 3;
    thin.fragmentLr.assign(3, -25.0);
    check(!decide(thin, bg, pb, pb).circular(), "decide: three fragments do not make a circle");
    {   // two copies at 12x, flanks not assembled: the mates in the flanks are placed nowhere, few reads show the exit
        Evidence two;
        two.expected = 33; two.cv2 = 0.02; two.copies = 33.0 / 35; two.through = 23;
        two.fragmentLr.assign(23, -25.0);
        two.fragmentLr.push_back(25.0);
        check(!decide(two, bg, pb, pb).circular(), "decide: one exit among 24 reads does not exclude an array of two");
        two.pairsThrough = 22;
        const Background lb = backgroundOf(1000, 60, 0.004);
        check(decide(two, bg, pb, lb).circular(), "decide: with no mate lost the same counts are a circle's");
        two.pairsLost = 14;
        const Verdict v = decide(two, bg, pb, lb);
        std::printf("      two copies, flanks not assembled: llr_exit %.1f llr_pair %.1f llr_lost %.1f\n", v.exit, v.pair, v.pairLost);
        check(!v.circular(), "decide: mates placed nowhere do not vouch for a circle");
        Evidence one = two;                       // a true circle whose mates fail as often as the library's do
        one.through = 30; one.pairsThrough = 30; one.pairsLost = 1;
        one.fragmentLr.assign(30, -25.0);
        check(decide(one, bg, pb, backgroundOf(1000, 60, 0.02)).circular(), "decide: mates lost at the library's rate do not open a circle");
    }
}

void testAllele() {
    auto mixture = [&](size_t a, size_t b) {
        std::vector<std::vector<double>> l(a, {0.0, -3.0});
        l.insert(l.end(), b, {-3.0, 0.0});
        return l;
    };
    const AlleleChoice clear = chooseAllele(mixture(30, 2), 0.002);
    check(clear.decided && clear.best == 0, "allele: 30 against 2 is decided");
    check(chooseAllele(mixture(2, 30), 0.002).best == 1, "allele: whichever way round");
    check(!chooseAllele(mixture(3, 2), 0.002).decided, "allele: 3 against 2 is not");
    check(!chooseAllele(mixture(1030, 970), 0.002).decided, "allele: two routes of equal share stay open however deep");
    check(chooseAllele({{0.0}}, 0.5).decided, "allele: a single route needs no choice");
    check(!chooseAllele(std::vector<std::vector<double>>(50, {0.0, 0.0}), 0.002).decided, "allele: reads that cannot tell decide nothing");
}

// ---- 5. routes ------------------------------------------------------------------------------------------
const int K = 31;
const size_t K1 = K - 1;
struct Net {
    ts::UnitigGraph g;
    Net() { g.setK(K); }
    uint32_t add(const std::string& s, double cov) {
        ts::Unitig u;
        u.seq = s;
        u.coverage = cov;
        g.nodes.push_back(u);
        return static_cast<uint32_t>(g.nodes.size() - 1);
    }
    void link(uint32_t u, uint32_t v) {      // u's 3' end to v's 5' end
        g.nodes[u].ends[1].push_back({v, 0});
        g.nodes[v].ends[0].push_back({u, 1});
    }
};
uint64_t fwd(uint32_t u) { return static_cast<uint64_t>(u) << 1; }

void testRoutes() {
    const std::string P = dna(K1), Q = dna(K1), body = dna(800), A = Q + body + P;
    {
        Net n;
        const std::string S = P + body + P;
        const uint32_t a = n.add(S, 50);
        n.link(a, a);
        const auto r = ts::p2::closureRoutes(S, {fwd(a)}, n.g);
        check(r.closed && r.routes.size() == 1 && r.routes[0].circle == P + body, "routes: a self loop has one route");
    }
    auto bubble = [&](Net& n) {
        // the 12 route is split over two segments, as a third arm splits it
        const uint32_t a = n.add(A, 390);
        const std::string t12 = P + std::string(12, 'A') + Q;
        const uint32_t s1 = n.add(t12.substr(0, K + 5), 340), s2 = n.add(t12.substr(6), 300);
        const uint32_t e11 = n.add(P + std::string(11, 'A') + Q, 17);
        n.link(a, s1); n.link(s1, s2); n.link(s2, a);
        n.link(a, e11); n.link(e11, a);
        return a;
    };
    {
        Net n;
        const uint32_t a = bubble(n);
        const auto r = ts::p2::closureRoutes(A, {fwd(a)}, n.g);
        check(r.closed && r.routes.size() == 2 && r.routes[0].circle == A + std::string(12, 'A') && r.routes[0].segments == 2 &&
                  r.routes[1].circle == A + std::string(11, 'A'),
              "routes: a bubble whose main arm is two segments gives both circles");
        const auto old = ts::p2::closeWalk(A, {fwd(a)}, n.g);
        check(old.closed && old.seq == A + std::string(11, 'A') && old.isolated == 0,
              "routes: (the one-connector closure takes the slip arm and calls the circle not isolated)");
    }
    {
        Net n;
        const uint32_t a = bubble(n), x = n.add(A.substr(A.size() - K1) + dna(400), 20);
        n.link(a, x);
        check(!ts::p2::closureRoutes(A, {fwd(a)}, n.g).closed, "routes: an exit into other sequence is not closed");
    }
    {
        Net n;
        const uint32_t a = bubble(n), x = n.add(dna(400) + A.substr(0, K1), 20);
        n.link(x, a);
        check(!ts::p2::closureRoutes(A, {fwd(a)}, n.g).closed, "routes: an entry from other sequence is not closed");
    }
    {
        Net n;
        const uint32_t a = bubble(n), x = n.add(dna(400) + n.g.nodes[2].seq.substr(0, K1), 20);
        n.link(x, 2);
        check(!ts::p2::closureRoutes(A, {fwd(a)}, n.g).closed, "routes: an entry into the middle of an arm is not closed");
    }
    {
        Net n;
        const std::string S = P + body + P;
        const uint32_t a = n.add(S, 50), t = n.add(P + dna(40) + P, 100);
        n.link(a, a); n.link(a, t); n.link(t, t); n.link(t, a);
        check(!ts::p2::closureRoutes(S, {fwd(a)}, n.g).closed, "routes: a tandem unit at the join has no copy number, not closed");
    }
}

// ---- 6. the record stage on simulated reads --------------------------------------------------------------
double slipRate(size_t run) { return run < 6 ? 0 : std::min(0.15, 0.04 * std::exp(0.4 * (static_cast<double>(run) - 12))); }
// Behind a run of 10 or more, 15 % of the reads lose phase: from there on most C and G are read as the base of the
// run, the same way in every such read. Seen on a real library at the join of a small plasmid, on one strand.
bool phaseLost = false;      // the harsher form: behind the run such a read is noise, different in every read
std::string sequenced(const std::string& t) {
    std::string o;
    char decayed = 0;
    for (size_t i = 0; i < t.size();) {
        size_t j = i + 1;
        while (j < t.size() && t[j] == t[i]) ++j;
        size_t n = j - i;
        const double u = uni(), s = slipRate(n);
        if (u < s) --n; else if (u < 2 * s) ++n;
        for (size_t x = 0; x < n; ++x) o += decayed && phaseLost ? "ACGT"[rng() % 4] : decayed && (t[i] == 'C' || t[i] == 'G') && uni() < 0.8 ? decayed : t[i];
        if (j - i >= 10 && uni() < 0.15) decayed = t[i];
        i = j;
    }
    for (char& c : o) if (uni() < 0.002) c = "ACGT"[rng() % 4];
    return o;
}
double chimera = 0, partnerSelf = 0.1;   // share of chimeric fragments; of these, with a partner from the same molecule
struct Molecule { std::string seq; bool circular; double depth; };
ts::SequenceStore simulate(const std::vector<Molecule>& mols) {
    const auto dir = std::filesystem::temp_directory_path() / ("tesseract-circlelr-" + std::to_string(getpid()));
    std::filesystem::create_directories(dir);
    std::ofstream a(dir / "1.fa"), b(dir / "2.fa");
    size_t id = 0;
    for (const auto& m : mols) {
        std::string ext = m.seq;
        while (m.circular && ext.size() < m.seq.size() + 600) ext += m.seq;
        const size_t n = static_cast<size_t>(m.depth * static_cast<double>(m.seq.size()) / 200 + 0.5);
        for (size_t i = 0; i < n; ++i) {
            const size_t f = 240 + rng() % 161, st = rng() % (m.circular ? m.seq.size() : m.seq.size() - f + 1);
            std::string frag = ext.substr(st, f);
            if (chimera > 0 && uni() < chimera) { const std::string& o = &m == &mols[0] || uni() < partnerSelf ? m.seq : mols[0].seq; const size_t cut = 40 + rng() % (f - 80), q = rng() % (o.size() - f); std::string p = o.substr(q, f - cut); frag = frag.substr(0, cut) + (rng() % 2 ? rc(p) : p); }   // two molecules joined in the library
            if (rng() % 2) frag = rc(frag);
            const std::string x = sequenced(frag.substr(0, 104)).substr(0, 100), y = sequenced(rc(frag).substr(0, 104)).substr(0, 100);
            a << '>' << id << "/1\n" << x << '\n';
            b << '>' << id++ << "/2\n" << y << '\n';
        }
    }
    a.close(); b.close();
    ts::Library l;
    l.r1 = (dir / "1.fa").string();
    l.r2 = (dir / "2.fa").string();
    ts::SequenceStore out;
    std::string err;
    check(out.load({l}, 2, err), "simulated reads load " + err);
    std::filesystem::remove_all(dir);
    return out;
}

struct Outcome { std::string seq, tag, lr, tsv; };
Outcome stage(const std::vector<std::string>& others, const std::string& rec, const Net& n, uint32_t node, const ts::SequenceStore& reads,
              int mode) {
    std::vector<std::string> scaf = others, tags(others.size(), "_chr");
    std::vector<double> cov(others.size() + 1, 40);
    scaf.push_back(rec);
    tags.push_back("_plas_circular");
    std::vector<ts::EmitPiece> pieces = ts::splitAtGaps(scaf, tags, cov);
    std::vector<ts::GfaPath> paths(scaf.size());
    paths.back().oriented = {fwd(node)};
    paths.back().gaps = {0};
    ts::p2::RecordStageIn in;
    in.cfg.circ = ts::p2::CircMode::Verify;
    in.cfg.circleLr = mode;
    in.pieces = &pieces;
    in.scaffolds = &scaf;
    in.scaffoldTags = &tags;
    in.scaffoldPaths = &paths;
    in.graph = &n.g;
    in.reads = &reads;
    in.ladder = {21, K};
    in.threads = 4;
    const auto r = ts::p2::applyRecordStage(in);
    Outcome o;
    o.seq = pieces.back().seq;
    o.tag = pieces.back().tag;
    o.lr = r.rows.back().lr;
    o.tsv = r.rows.back().verdict + " span " + std::to_string(r.rows.back().junction.spanReads) + " clip " +
            std::to_string(r.rows.back().junction.clipReads);
    return o;
}
bool isRotation(const std::string& a, const std::string& b) {
    return a.size() == b.size() && ((b + b).find(a) != std::string::npos || (b + b).find(rc(a)) != std::string::npos);
}
bool circular(const Outcome& o) { return o.tag.find("_circular") != std::string::npos; }

void testStage() {
    // a chromosome with homopolymers of 6 to 14, so that the slip rates can be learnt
    std::string chr;
    for (int i = 0; i < 260; ++i) { const char c = "ACGT"[rng() % 4]; const std::string same(6 + rng() % 9, c); chr += dna(440 + rng() % 40) + same; }
    size_t gained = 0, thinRight = 0;
    for (const size_t run : {size_t(9), size_t(12), size_t(14)}) {
        std::string P = dna(K1), Q = dna(K1);
        P.back() = 'C';
        Q.front() = 'G';
        const std::string rec = Q + dna(2400) + P, truth = rec + std::string(run, 'A');
        for (double level : {0.3, 1.0, 10.0, 100.0}) {
            const double d = 40 * level;
            const ts::SequenceStore reads = simulate({{chr, false, 40}, {truth, true, d}});
            // The graph's own depths point at the wrong arm: the reads must decide.
            Net n;
            const uint32_t a = n.add(rec, d);
            for (size_t x : {run - 1, run, run + 1}) {
                const uint32_t arm = n.add(P + std::string(x, 'A') + Q, x == run + 1 ? d : 0.5 * d);
                n.link(a, arm);
                n.link(arm, a);
            }
            const Outcome off = stage({chr}, rec, n, a, reads, 0), act = stage({chr}, rec, n, a, reads, 1),
                          audit = stage({chr}, rec, n, a, reads, 2);
            const std::string at = " (A" + std::to_string(run) + " at the join, " + std::to_string(static_cast<int>(level * 10)) + "/10 x)";
            std::printf("      off: %s | act: %s | %s\n", off.tsv.c_str(), act.tsv.c_str(), act.lr.c_str());
            const bool right = circular(act) && isRotation(act.seq, truth);
            if (level < 1) {        // a dozen fragments may leave the homopolymer's length undecided: open, never wrong
                thinRight += right;
                check(right || !circular(act), "stage: the true circle or none" + at);
            } else {
                check(right, "stage: the true circle, true homopolymer" + at);
            }
            check(audit.seq == off.seq && audit.tag == off.tag && audit.tsv == off.tsv && off.lr.empty() && !audit.lr.empty(),
                  "stage: audit changes nothing" + at);
            gained += !(circular(off) && isRotation(off.seq, truth));
        }
    }
    {   // 15 % of the reads end in noise behind the A12 at the join: many tails, no common destination
        std::string P = dna(K1), Q = dna(K1);
        P.back() = 'C';
        Q.front() = 'G';
        const std::string rec = Q + dna(2400) + P, truth = rec + std::string(12, 'A');
        phaseLost = true;
        const ts::SequenceStore reads = simulate({{chr, false, 40}, {truth, true, 4000}});
        phaseLost = false;
        Net n;
        const uint32_t a = n.add(rec, 4000), arm = n.add(P + std::string(12, 'A') + Q, 4000);
        n.link(a, arm);
        n.link(arm, a);
        const Outcome act = stage({chr}, rec, n, a, reads, 1);
        std::printf("      phase lost: %s\n", act.lr.c_str());
        check(circular(act) && isRotation(act.seq, truth), "stage: reads that end in noise at the join do not open the circle (100x)");
    }
    std::printf("      circles today's rule misses or closes with a wrong base: %zu of 12\n", gained);
    check(gained > 0, "stage: today's rule fails on some of them");
    check(thinRight >= 1, "stage: at 0.3x the evidence can suffice");

    {   // very deep plasmid in a library with chimeric fragments: a verified circle is not taken back
        chimera = 0.002;
        for (double x : {4000.0, 12000.0}) {
            const std::string c = dna(1600), rec = c + c.substr(0, K1);
            Net n;
            const uint32_t a = n.add(rec, x);
            n.link(a, a);
            const ts::SequenceStore reads = simulate({{chr, false, 40}, {c, true, x}});
            const Outcome off = stage({chr}, rec, n, a, reads, 0), act = stage({chr}, rec, n, a, reads, 1);
            check(circular(off) && circular(act) && isRotation(act.seq, c),
                  "stage: chimeric fragments do not open a circle at " + std::to_string(int(x / 40)) + "x");
        }
        chimera = 0;
    }
    {   // thin data: a circle today's rule verifies is not lost because the test cannot decide
        size_t today = 0, lost = 0, silent = 0;
        for (int i = 0; i < 48; ++i) {
            const double x = i < 16 ? 8 : i < 32 ? 5 : 3;
            const std::string c = dna(2500), rec = c + c.substr(0, K1);
            Net n;
            const uint32_t a = n.add(rec, x);
            n.link(a, a);
            const ts::SequenceStore reads = simulate({{chr, false, 40}, {c, true, x}});
            const Outcome off = stage({chr}, rec, n, a, reads, 0), act = stage({chr}, rec, n, a, reads, 1);
            today += circular(off);
            lost += circular(off) && !circular(act);
            silent += act.lr.find("release_rule_stands") != std::string::npos;
        }
        std::printf("      true circles at 3x to 8x: %zu of 48 verified today, %zu of these lost, %zu kept by today's rule\n", today, lost, silent);
        check(today >= 8 && silent > 0, "stage: on thin data the test is silent on some true circles");
        check(lost <= 1, "stage: silence does not take a verified circle back");
    }

    // ---- false circles ----
    const std::string U = dna(2500), X = dna(30000), Y = dna(30000);
    for (double level : {0.3, 1.0, 10.0, 100.0}) {
        const double d = 40 * level;
        const std::string at = " (" + std::to_string(static_cast<int>(level * 10)) + "/10 x)";
        Net n;
        const std::string rec = U + U.substr(0, K1);
        const uint32_t a = n.add(rec, d);
        n.link(a, a);                          // the graph claims an isolated self loop in every case
        {   // a stretch of a linear replicon
            const auto reads = simulate({{chr, false, 40}, {X + U + Y, false, d}});
            const Outcome o = stage({chr, X, Y}, rec, n, a, reads, 1);
            std::printf("      stretch: %s\n", o.lr.c_str());
            check(!circular(o), "stage: a stretch of a longer replicon stays linear" + at);
        }
        {   // a linear molecule with the k-1 bases repeated at its two ends
            const auto reads = simulate({{chr, false, 40}, {rec, false, d}});
            const Outcome o = stage({chr}, rec, n, a, reads, 1);
            std::printf("      terminal repeat: %s\n", o.lr.c_str());
            check(!circular(o), "stage: a linear molecule with repeated ends stays linear" + at);
        }
        {   // a tandem array in the chromosome, as many copies as the depth asks for
            std::string arr;
            const int copies = std::max(2, static_cast<int>(level + 0.5));
            for (int i = 0; i < copies; ++i) arr += U;
            const auto reads = simulate({{chr, false, 40}, {X + arr + Y, false, level < 1 ? 40 * level : 40}});
            const Outcome o = stage({chr, X, Y}, rec, n, a, reads, 1), was = stage({chr, X, Y}, rec, n, a, reads, 0);
            std::printf("      array of %d: %s | today: %s\n", copies, o.lr.c_str(), was.tsv.c_str());
            const size_t le = o.lr.find("llr_exit=");
            check(le != std::string::npos && std::atof(o.lr.c_str() + le + 9) < std::log(kLoss),
                  "stage: the reads alone do not accept an array of " + std::to_string(copies) + at);
            check(!circular(o), "stage: a tandem array of " + std::to_string(copies) + " copies stays linear" + at);
        }
    }
    {   // a shallow array of two whose flanks were never assembled, several draws
        size_t wrong = 0;
        for (int i = 0; i < 16; ++i) {
            const std::string u = dna(1500 + rng() % 3500), rec = u + u.substr(0, K1);
            Net n;
            const uint32_t a = n.add(rec, 24);
            n.link(a, a);
            const std::string right = dna(20000), left = dna(20000);
            const auto reads = simulate({{chr, false, 40}, {left + u + u + right, false, 12}});
            const Outcome o = stage({chr}, rec, n, a, reads, 1);
            wrong += circular(o);
            if (circular(o)) std::printf("      %s\n", o.lr.c_str());
        }
        std::printf("      arrays of 2 at 12x, flanks not assembled: %zu of 16 called circular\n", wrong);
        check(wrong == 0, "stage: an array of two with unassembled flanks stays linear");
    }
    {   // the same true circle without a chromosome to calibrate on
        Net n;
        const std::string rec = U + U.substr(0, K1);
        const uint32_t a = n.add(rec, 40);
        n.link(a, a);
        const auto reads = simulate({{U, true, 40}});
        const Outcome off = stage({}, rec, n, a, reads, 0), act = stage({}, rec, n, a, reads, 1);
        check(act.seq == off.seq && act.tag == off.tag && act.tsv == off.tsv, "stage: no calibration data = today's behaviour");
    }
}

// TESSERACT_RING_PROOF_ROUTES: a circle with a tandem unit inside, written with one turn where the sample has two. When the ends are closed by
// one segment the ring proof sees the unit; closed through two bubbles the circle is one that only the reads chose, and was never asked.
std::string ringTag(const std::string& chr, bool bubbles, bool tandem, bool routes) {
    const std::string U = dna(90), b1 = dna(1500), b2 = dna(1400), x1 = dna(17), mid = dna(34), x2 = dna(17), turn = U.substr(0, K1);
    auto other = [](std::string s) { s[8] = s[8] == 'A' ? 'C' : 'A'; return s; };
    const std::string truth = b1 + U + (tandem ? U : "") + turn + b2 + x1 + mid + x2, rec = b1 + U + turn + b2;
    const auto reads = simulate({{chr, false, 40}, {truth, true, 200}});
    Net n;
    const uint32_t a = n.add(b1 + turn, 200), r = n.add(U + turn, tandem ? 400 : 200), b = n.add(turn + b2, 200);
    n.link(a, r);
    if (tandem) n.link(r, r);
    n.link(r, b);
    const std::string out = b2.substr(b2.size() - K1), in0 = b1.substr(0, K1);
    if (bubbles) {
        const std::string m0 = mid.substr(0, K1), m1 = mid.substr(mid.size() - K1);
        const uint32_t c = n.add(out + x1 + m0, 180), d = n.add(out + other(x1) + m0, 20), m = n.add(mid, 200), e = n.add(m1 + x2 + in0, 180), f = n.add(m1 + other(x2) + in0, 20);
        n.link(b, c); n.link(b, d); n.link(c, m); n.link(d, m); n.link(m, e); n.link(m, f); n.link(e, a); n.link(f, a);
    } else {
        const uint32_t v = n.add(out + x1 + mid + x2 + in0, 200);
        n.link(b, v); n.link(v, a);
    }
    std::vector<std::string> scaf = {chr, rec}, tags = {"_chr", "_plas_circular"};
    std::vector<double> cov = {40, 200};
    std::vector<ts::EmitPiece> pieces = ts::splitAtGaps(scaf, tags, cov);
    std::vector<ts::GfaPath> paths(2);
    paths[1].oriented = {fwd(a), fwd(r), fwd(b)};
    paths[1].gaps = {0, 0, 0};
    ts::p2::RecordStageIn in;
    in.cfg.circ = ts::p2::CircMode::Verify;
    in.cfg.circleLr = in.cfg.ringProof = 1;
    in.cfg.ringRoutes = routes;
    in.pieces = &pieces; in.scaffolds = &scaf; in.scaffoldTags = &tags; in.scaffoldPaths = &paths;
    in.graph = &n.g; in.reads = &reads; in.ladder = {21, K}; in.threads = 4;
    auto res = ts::p2::applyRecordStage(in);
    ts::p2::takeBackCircles(pieces, tags, res, true);
    return pieces.back().tag;
}
void testRingRoutes() {
    std::string chr;
    for (int i = 0; i < 130; ++i) { const char c = "ACGT"[rng() % 4]; const std::string same(6 + rng() % 9, c); chr += dna(440 + rng() % 40) + same; }
    check(ringTag(chr, false, true, false) == "_plas", "ring proof: a tandem unit in a circle closed by one segment takes the claim back");
    check(ringTag(chr, true, true, false) == "_plas_circular", "ring proof: closed through two bubbles it is not asked without the switch");
    check(ringTag(chr, true, true, true) == "_plas", "ring proof: with the switch it is, and the claim goes");
    check(ts::fired::count(ts::fired::RingProofRoutes) == 1, "ring proof: the log names that circle");
    check(ringTag(chr, true, false, true) == "_plas_circular", "ring proof: with the switch a circle without a unit keeps its name");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    testReadModel();
    testCalibration();
    testDecide();
    testAllele();
    testRoutes();
    testStage();
    testRingRoutes();
    std::printf("test_circle_lr: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
