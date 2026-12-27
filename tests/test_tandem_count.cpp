// TC (TESSERACT_TANDEM_COUNT): the lengths of the pairs that hold a tandem array (src/tandem_count.{h,cpp}) and
// what they do to the copy number (src/tandem_cert.{h,cpp}).
//
// 1. f, the likelihood against a direct sum, the pass over the reads on a small genome (both strands, copies of
//    one molecule, a word that is not unique, one thread or four).
// 2. Simulated loci with known n at 0.3x to 100x: no more wrong certificates than the reads alone give, more right
//    ones, no count above the limit, and nothing changes where no pair can cross.
// 3. Cases that must be refused: a copy that no read shows (the reads alone certify it), two alleles, one pair
//    alone, lengths that fit no n, a written copy of R whose exact reads are missing. One odd pair must not refuse
//    a sound locus.
// 4. What the lengths may not do: decide through one fragment, lose the reads' verdict in a library of long
//    fragments, or be taken as exact where the mean length varies along the genome.
// 5. Audit decides as off.
#include "steady_draws.h"
#include "test_v3_resolve_util.h"
#include "test_env.h"

#include <cmath>
#include <random>

#include "tandem_cert.h"
#include "tandem_count.h"

using namespace v3r;
using namespace ts::tandem;

namespace {

using Pairs = std::vector<std::array<int, 2>>;

struct Lib {
    double mean = 350, sd = 90, stray = 0.0005;
    double perBase = 0.1;   // fragments that start at a base, at single-copy depth
    double local = 0;       // spread of the mean length along the genome, bases
};

int fragment(const Lib& l, std::mt19937& rng) {
    draws::uniform_real_distribution<double> u(0, 1);
    if (u(rng) < l.stray) return 150 + static_cast<int>(u(rng) * 1400);
    return std::max(150, static_cast<int>(std::lround(draws::normal_distribution<double>(l.mean, l.sd)(rng))));
}
int poisson(double m, std::mt19937& rng) { return m > 0 ? draws::poisson_distribution<int>(m)(rng) : 0; }

SpanLibrary library(const Lib& l, unsigned seed) {
    std::mt19937 rng(seed);
    SpanLibrary out;
    std::vector<int> lengths;
    double total = 0, longer = 0;
    for (size_t j = 0; j < kSpanJoins; ++j) {
        const double depth = draws::gamma_distribution<double>(20.0, 1.0 / 20.0)(rng);
        Pairs p;
        const int n = poisson(l.perBase * depth * 2 * kSpanReach, rng);
        const int more = l.local > 0 ? static_cast<int>(std::lround(draws::normal_distribution<double>(0, l.local)(rng))) : 0;
        for (int i = 0; i < n; ++i) {
            const int at = static_cast<int>(rng() % (2 * kSpanReach)), len = std::max(150, fragment(l, rng) + more);
            ++total;
            longer += len > kSpanReach;
            if (at + len > 2 * kSpanReach) continue;
            p.push_back({at, at + len});
            if (at < kSpanReach && len <= kSpanReach) lengths.push_back(len);
        }
        std::sort(p.begin(), p.end());
        p.erase(std::unique(p.begin(), p.end()), p.end());
        out.joins.push_back(p);
        out.depth.push_back(1.0);
    }
    out.fragments = lengths.size();
    out.stray = l.stray;
    out.beyond = longer / std::max(1.0, total);
    out.shift = localShift(out.joins, kAlpha);
    out.readLength = 150;
    out.length = std::make_shared<const std::vector<double>>(lengthDistribution(lengths, out.stray));
    return out;
}

// Pairs that hold an array of `core` bases, at `depth` of the single-copy rate.
Pairs across(const Lib& l, int core, double depth, std::mt19937& rng) {
    Pairs p;
    const int n = poisson(l.perBase * depth * kSpanReach, rng);
    for (int i = 0; i < n; ++i) {
        const int a = 1 + static_cast<int>(rng() % kSpanReach), e = fragment(l, rng) - a - core;
        if (a >= kSpanSeed && e >= kSpanSeed && e <= kSpanReach) p.push_back({a, e});
    }
    std::sort(p.begin(), p.end());
    p.erase(std::unique(p.begin(), p.end()), p.end());
    return p;
}

// Reads through R at a locus with n copies, as decide() gets them; the rest calibrated and unremarkable.
Evidence reads(int n, double lambda, double depth, std::mt19937& rng) {
    Evidence e;
    e.lambda = lambda;
    e.scale = 1.0;
    const double x = lambda * depth;
    e.ab = n >= 1 ? poisson(x, rng) : 0;
    e.be = n >= 1 ? poisson(x, rng) : 0;
    e.bb = n >= 2 ? poisson(x * (n - 1), rng) : 0;
    e.ae = n == 0 ? poisson(x, rng) : 0;
    e.rateShape = 10;
    e.threadWindows = 256;
    e.noise = 0.002;
    e.noiseCarried = 5000;
    e.noiseStray = 10;
    e.flanksSingleCopy = true;
    e.haveNear = true;
    e.nearWindows = 256;
    e.nearRate = 0.02;
    e.exactReads = e.ab + e.be + e.bb + e.ae;
    e.haveRatio = true;
    e.ratio = n ? static_cast<double>(n) / (n + 1) : 0.01;
    e.ratioCenter = std::log(0.5);
    e.ratioSd = 0.28;
    for (int i = 0; i < 256; ++i) e.ratioDev.push_back(0.28 * std::sqrt(3.0) / std::acos(-1.0) * std::log((i + 0.5) / (255.5 - i)));
    return e;
}
void attach(Evidence& e, const SpanLibrary& lib, int repeat, int period, double depth, Pairs p) {
    e.pairs = PairSpan{};
    e.pairs.repeat = repeat;
    e.pairs.period = period;
    e.pairs.maxA = e.pairs.maxE = kSpanReach;
    e.pairs.ae = std::move(p);
    calibrateSpan(lib, depth, kAlpha, kMinSpanJoins, e.pairs);
}
// The same with a calibration for each layout, not for each locus.
class Layouts {
public:
    Layouts(const SpanLibrary& lib, std::mt19937& rng) {
        for (PairSpan& s : s_) {
            s.repeat = 100 + static_cast<int>(rng() % 60);
            s.period = 60 + static_cast<int>(rng() % 200);
            s.maxA = s.maxE = kSpanReach;
            calibrateSpan(lib, 1.0, kAlpha, kMinSpanJoins, s);
        }
    }
    const PairSpan& operator[](int i) const { return s_[static_cast<size_t>(i) % s_.size()]; }
private:
    std::array<PairSpan, 12> s_;
};
Params with(int count) { Params p; p.contrary = 1; p.count = count; return p; }
std::string show(const Verdict& v) {
    char b[200];
    std::snprintf(b, sizeof b, " [n=%d best=%d p=%.4f margin=%.2f fit=%.3f misfit=%.3f %s]", v.copies, v.best, v.pBest, v.pairMargin, v.pairFitP, v.pairMisfitP, v.reason);
    return b;
}

void testLikelihood() {
    std::printf("f and the likelihood\n");
    const std::vector<double> f = lengthDistribution({300, 310, 320, 350, 280, 305}, 0.001);
    double sum = 0, least = 1;
    for (const double x : f) { sum += x; least = std::min(least, x); }
    expect(std::fabs(sum - 1) < 1e-9 && least > 0 && f.size() == static_cast<size_t>(kSpanReach) + 1, "f sums to one and is positive everywhere");
    expect(lengthDistribution({}, 0.001).empty(), "no fragments, no f");
    const SpanLibrary lib = library(Lib{}, 1);
    Evidence e;
    attach(e, lib, 110, 160, 1.0, {{100, 90}, {200, 40}, {60, 60}});
    e.pairs.maxA = 220;
    e.pairs.maxE = 95;
    const std::vector<double> got = pairLogLikelihood(e.pairs, 2);
    auto direct = [&](int n) {
        const std::vector<double>& g = *e.pairs.length;
        const int core = 110 + n * 160;
        auto z = [&](int c) { double s = 0; for (int a = kSpanSeed; a <= 220; ++a) for (int b = kSpanSeed; b <= 95; ++b) s += g[static_cast<size_t>(a + b + c)]; return s; };
        double s = 0;
        for (const auto& p : e.pairs.ae) s += std::log(g[static_cast<size_t>(p[0] + p[1] + core)]);
        return s - (e.pairs.shape + 3) * std::log(e.pairs.shape / e.pairs.mean + z(core) / z(270));
    };
    bool same = true;
    for (int n = 0; n <= 2; ++n) same = same && std::fabs(got[static_cast<size_t>(n)] - direct(n)) < 1e-6;
    expect(same, "log L(n) equals the sum over all positions, written out");
}

void testSimulated() {
    std::printf("simulated loci\n");
    // Reads through R are rare (|R| close to the read length): the lengths have to help.
    const Lib l;
    const SpanLibrary lib = library(l, 2);
    size_t wrongOn = 0, rightOn = 0, wrongOff = 0, rightOff = 0, above = 0, alone = 0;
    for (const double depth : {0.3, 1.0, 5.0, 30.0, 100.0}) {
        size_t w = 0, r = 0, wo = 0, ro = 0;
        std::mt19937 rng(static_cast<unsigned>(depth * 10) + 7);
        const Lib deep{l.mean, l.sd, l.stray, depth / 300};   // two reads of 150 bases a fragment
        const SpanLibrary own = library(deep, static_cast<unsigned>(depth * 10) + 3);
        const Layouts layouts(own, rng);
        for (int i = 0; i < 1200; ++i) {
            const int n = i % 4;
            const PairSpan& at = layouts[i / 4];
            const int repeat = at.repeat, period = at.period;
            // Fragments with a read that holds R and two bases on either side.
            Evidence e = reads(n, depth * (147 - std::min(repeat, 146)) / 150.0, 1.0, rng);
            e.pairs = at;
            e.pairs.ae = across(deep, repeat + n * period, 1.0, rng);
            const Verdict on = decide(e, with(1)), off = decide(e, with(0));
            above += on.copies > kMaxCertified;
            // A verdict that is not the reads' own is one the lengths settled, with two fragments at least.
            alone += on.copies >= 0 && off.copies != on.copies && !(on.byPairs && e.pairs.ae.size() >= 2);
            if (on.copies >= 0) ++(on.copies == n ? r : w);
            if (off.copies >= 0) ++(off.copies == n ? ro : wo);
        }
        std::printf("    depth x%-5g lengths: right %zu wrong %zu    reads alone: right %zu wrong %zu\n", depth, r, w, ro, wo);
        wrongOn += w; rightOn += r; wrongOff += wo; rightOff += ro;
    }
    expect(wrongOn <= wrongOff && static_cast<double>(wrongOn) <= kAlpha * static_cast<double>(rightOn + wrongOn),
           "wrong certificates stay below alpha, and are none that the reads alone would not give");
    expect(rightOn > rightOff, "more right ones than from the reads alone");
    expect(above == 0, "no certificate above the limit");
    expect(alone == 0, "no new certificate without a decision of the lengths");
    // Relatives of R elsewhere in the genome, which make the reads refuse: here the lengths are needed.
    size_t right = 0, wrong = 0, alone2 = 0;
    {
        const Lib deep{l.mean, l.sd, l.stray, 30 / 300.0};
        std::mt19937 rng(77);
        const Layouts layouts(library(deep, 78), rng);
        for (int i = 0; i < 1200; ++i) {
            const int n = 1 + i % 2;
            Evidence e = reads(n, 6, 1.0, rng);
            e.nearReads = 30; e.nearP = 0.004;
            e.pairs = layouts[i / 2];
            e.pairs.ae = across(deep, e.pairs.repeat + n * e.pairs.period, 1.0, rng);
            const Verdict on = decide(e, with(1));
            right += on.copies == n;
            wrong += on.copies >= 0 && on.copies != n;
            alone2 += decide(e, with(0)).copies >= 0;
        }
    }
    std::printf("    relatives of R elsewhere, x30: right %zu wrong %zu    reads alone: %zu\n", right, wrong, alone2);
    expect(alone2 == 0 && right > 100 && static_cast<double>(wrong) <= kAlpha * static_cast<double>(right + wrong), "relatives of R elsewhere: only the lengths certify, and rightly");
    // An array no fragment can cross: the decision is the one without the lengths.
    std::mt19937 rng(5);
    size_t differ = 0;
    for (int i = 0; i < 100; ++i) {
        Evidence e = reads(i % 3, 12, 1, rng);
        attach(e, lib, 120, 5000, 1.0, {});
        const Verdict a = decide(e, with(1)), b = decide(e, with(0));
        differ += a.copies != b.copies || std::string(a.reason) != b.reason;
    }
    expect(differ == 0, "an array beyond the reach of the fragments is decided as before");
}

void testRefusals() {
    std::printf("cases to refuse\n");
    Lib l;
    l.perBase = 0.4;   // about 20 pairs across one copy
    const SpanLibrary lib = library(l, 11);
    std::mt19937 rng(13);
    Evidence e = reads(1, 12, 1, rng);
    e.ab = 12; e.be = 11;
    const int R = 110, P = 160;
    attach(e, lib, R, P, 1.0, across(l, R + P, 1.0, rng));
    Verdict v = decide(e, with(1));
    expect(v.copies == 1 && v.byPairs, "one copy, seen by reads and lengths" + show(v));
    // Near matches of R from elsewhere in the genome veto without the lengths.
    Evidence family = e;
    family.nearReads = 30; family.nearP = 0.004;
    expect(decide(family, with(0)).copies < 0 && decide(family, with(1)).copies == 1, "variants of R elsewhere do not hide a copy the lengths exclude" + show(decide(family, with(1))));
    // A second body that no read shows: same reads, longer fragments. The lengths see it when the body is short against
    // the fragments and many cross it: 80 of 80 draws here, but only 17 of 80 with a body of 160 and half the pairs.
    Lib many = l;
    many.perBase = 0.8;
    const SpanLibrary manyLib = library(many, 11);
    Evidence hidden;
    for (unsigned seed = 1; seed <= 5; ++seed) {
        std::mt19937 own(seed);
        hidden = e;
        attach(hidden, manyLib, R, 100, 1.0, across(many, R + 2 * 100, 1.0, own));
        expect(decide(hidden, with(0)).copies == 1, "a hidden copy: the reads alone certify the wrong number");
        v = decide(hidden, with(1));
        expect(v.copies != 1, "a hidden copy: the lengths refuse it" + show(v));
    }
    // Lengths between two copy numbers.
    Evidence between = e;
    attach(between, lib, R, P, 1.0, across(l, R + P + P / 2, 1.0, rng));
    v = decide(between, with(1));
    expect(v.copies < 0, "lengths that fit no n" + show(v));
    // Two alleles.
    Evidence half = e;
    half.ab = half.be = 11; half.ae = 11;
    Pairs mixed = across(l, R + P, 0.5, rng), other = across(l, R, 0.5, rng);
    mixed.insert(mixed.end(), other.begin(), other.end());
    attach(half, lib, R, P, 1.0, mixed);
    v = decide(half, with(1));
    expect(v.copies < 0, "two alleles of equal share" + show(v));
    Evidence minor = e;
    minor.ab = 30; minor.be = 32; minor.ae = 3;
    minor.lambda = 30;
    expect(decide(minor, with(0)).copies < 0 && decide(minor, with(1)).copies < 0, "a second allele: the allowance for contrary reads holds for the lengths too" + show(decide(minor, with(1))));
    // One written copy of R is in truth the variant: its exact reads are missing.
    Evidence variant = e;
    variant.ab = 30; variant.be = 1; variant.nearReads = 30; variant.nearP = 0.004; variant.lambda = 15;
    v = decide(variant, with(1));
    expect(v.byPairs && v.copies < 0, "the reads of one side are missing" + show(v));
    variant.ab = 2; variant.be = 2; variant.lambda = 40;
    v = decide(variant, with(1));
    expect(v.byPairs && v.copies < 0, "the reads of both sides are missing" + show(v));
    // Two molecules, each read across R on one side and holding the array, are two and not four.
    Evidence two = e;
    two.ab = 1; two.be = 1; two.lambda = 1; two.nearReads = 30; two.nearP = 0.004;
    size_t settled = 0, given = 0;
    attach(two, lib, R, 300, 0.1, {});
    for (int x = 64; x <= 184; x += 10) {   // fragments of 474 to 599 bases across 410
        two.pairs.ae = {{x / 2, x - x / 2}, {x / 2 + 5, x - x / 2}};
        v = decide(two, with(1));
        settled += v.byPairs;
        given += v.copies >= 0;
    }
    expect(settled > 0 && given == 0, "two molecules (the lengths settle " + std::to_string(settled) + " cases, " + std::to_string(given) + " certified)");
    // One pair decides nothing.
    Evidence one = e;
    one.ab = 2; one.be = 1; one.nearReads = 30; one.nearP = 0.004;
    attach(one, lib, R, P, 1.0, {{40, 40}});
    v = decide(one, with(1));
    expect(v.copies < 0 && !v.byPairs, "one pair alone" + show(v));
    // Neither as an addition to reads that are not decisive: the verdict stays that of the reads.
    size_t moved = 0, open = 0;
    for (int ab = 1; ab <= 3; ++ab)
        for (int be = 1; be <= 3; ++be)
            for (int len = 150; len <= 900; len += 50) {
                Evidence x = e;
                x.ab = ab; x.be = be; x.lambda = 5; x.exactReads = ab + be;
                x.pairs.ae.clear();
                const int in = len - (R + P);
                if (in < 2 * kSpanSeed) continue;
                attach(x, lib, R, P, 0.2, {{in / 2, in - in / 2}});
                const Verdict a = decide(x, with(1)), b = decide(x, with(0));
                open += b.copies < 0;
                moved += a.copies != b.copies || std::string(a.reason) != b.reason;
            }
    expect(moved == 0 && open > 10, "one pair of any length changes no verdict (" + std::to_string(moved) + " of " + std::to_string(open) + " open ones)");
    // One odd pair refutes nothing.
    Evidence odd = e;
    odd.pairs.ae.push_back({700, 600});
    v = decide(odd, with(1));
    expect(v.copies == 1, "one odd pair among many" + show(v));
    Evidence oddOnly = e;   // an array that hardly any fragment holds
    attach(oddOnly, lib, R, 900, 1.0, {{300, 250}});
    v = decide(oddOnly, with(1));
    expect(v.copies == 1, "one odd pair where the reads decide" + show(v));
    // Audit.
    v = decide(hidden, with(2));
    expect(v.copies == 1 && v.countedCopies != 1, "audit decides as off and reports what the lengths say");
}

// Certificates among 600 loci with n true copies whose reads decide at `lambda`: right, wrong, right by the reads alone.
std::array<size_t, 3> tally(const Lib& locus, const SpanLibrary& lib, int n, double lambda, unsigned seed) {
    std::mt19937 rng(seed);
    std::array<size_t, 3> out{};
    const Layouts layouts(lib, rng);
    for (int i = 0; i < 600; ++i) {
        const PairSpan& at = layouts[i];
        Evidence e = reads(n, lambda, 1.0, rng);
        e.pairs = at;
        e.pairs.ae = across(locus, at.repeat + n * at.period, 1.0, rng);
        const Verdict on = decide(e, with(1)), off = decide(e, with(0));
        out[0] += on.copies == n;
        out[1] += on.copies >= 0 && on.copies != n;
        out[2] += off.copies == n;
    }
    return out;
}

void testLibraries() {
    std::printf("libraries\n");
    // Fragments near the reach and beyond.
    for (const double mean : {900.0, 1100.0, 1300.0}) {
        Lib l;
        l.mean = mean; l.sd = 0.3 * mean; l.perBase = 40 / 300.0;
        const SpanLibrary lib = library(l, 21);
        const auto t = tally(l, lib, 1, 12, 22);
        std::printf("    mean length %g, beyond the reach %.4f: right %zu wrong %zu    reads alone: right %zu\n", mean, lib.beyond, t[0], t[1], t[2]);
        expect(t[0] * 100 >= t[2] * 95 && t[1] == 0, "long fragments cost no verdict of the reads");
    }
    // The mean length varies along the genome: found, and no variation is found where there is none.
    Lib l;
    l.perBase = 40 / 300.0;
    const SpanLibrary even = library(l, 31);
    l.local = 25;
    const SpanLibrary uneven = library(l, 32);
    std::printf("    local shift: %.1f without, %.1f with a spread of 25 bases\n", even.shift, uneven.shift);
    expect(even.shift < 15 && uneven.shift > 50 && uneven.shift < 80, "the local shift of the mean length");
    expect(localShift({}, kAlpha) == 0 && localShift({{{0, 300}, {5, 400}}}, kAlpha) == 0, "no windows, no shift");
    // Loci where fragments are longer by that much look shorter than they are.
    Lib at = l;
    at.local = 0;
    at.mean = l.mean + uneven.shift;
    SpanLibrary blind = uneven;
    blind.shift = 0;
    size_t wrong = 0, wrongBlind = 0;
    for (const unsigned seed : {41u, 42u, 43u}) { wrong += tally(at, uneven, 2, 1.0, seed)[1]; wrongBlind += tally(at, blind, 2, 1.0, seed)[1]; }
    std::printf("    two copies, few reads, fragments longer by the shift: wrong %zu, taken as exact %zu, of 1800\n", wrong, wrongBlind);
    expect(wrong <= 18 && wrong <= wrongBlind, "wrong certificates stay below alpha at the largest local shift");
    // Too few hidden joins to show a misfit.
    SpanLibrary few = even;
    few.joins.resize(99);
    few.depth.resize(99);
    PairSpan s;
    s.repeat = 110; s.period = 160; s.maxA = s.maxE = kSpanReach;
    calibrateSpan(few, 1.0, kAlpha, kMinSpanJoins, s);
    expect(!s.have, "99 hidden joins are too few");
    // The depth of the locus changes the expected count, not what the hidden joins show.
    PairSpan half = s, full = s;
    calibrateSpan(even, 0.5, kAlpha, kMinSpanJoins, half);
    calibrateSpan(even, 1.0, kAlpha, kMinSpanJoins, full);
    expect(half.have && full.have && std::fabs(half.mean - 0.5 * full.mean) < 1e-9 && half.weight == full.weight && half.freeGain == full.freeGain,
           "hidden joins are judged at their own depth");
}

void testReads() {
    std::printf("the pass over the reads\n");
    const int k = 31, R = 80, B = 100;   // R and B as they lie in the genome, without the overlaps of the graph
    const std::string a = dna(6000, 1), r = dna(R, 2), b = dna(B, 3), e = dna(6000, 4);
    const std::string genome = a + r + b + r + e;
    const size_t ov = k - 1;
    ts::UnitigGraph g;
    g.setK(k);
    auto node = [&](const std::string& s) { ts::Unitig u; u.seq = s; u.coverage = 30; g.nodes.push_back(u); };
    node(a + r.substr(0, ov));
    node(r);
    node(r.substr(R - ov) + b + r.substr(0, ov));
    node(rc(r.substr(R - ov) + e));   // the exit lies on the other strand
    auto link = [&](uint32_t x, int ex, uint32_t y, int ey) {
        ts::Link l; l.to = y; l.toEnd = static_cast<uint8_t>(ey); g.nodes[x].ends[ex].push_back(l);
        ts::Link m; m.to = x; m.toEnd = static_cast<uint8_t>(ex); g.nodes[y].ends[ey].push_back(m);
    };
    link(0, 1, 1, 0); link(1, 1, 2, 0); link(2, 1, 1, 0); link(1, 1, 3, 1);
    const std::vector<Locus> loci = findLoci(g);
    expect(loci.size() == 1, "one loop");
    if (loci.size() != 1) return;
    std::vector<Pair> pairs;
    std::mt19937 rng(9);
    for (int i = 0; i < 6000; ++i) {
        const int len = std::max(100, static_cast<int>(draws::normal_distribution<double>(400, 50)(rng)));
        const size_t at = rng() % (genome.size() - static_cast<size_t>(len));
        const std::string x = genome.substr(at, 90), y = rc(genome.substr(at + static_cast<size_t>(len) - 90, 90));
        pairs.push_back(rng() % 2 ? Pair{x, y} : Pair{y, x});
    }
    // One known molecule, three times, and one more.
    const size_t core = static_cast<size_t>(2 * R + B);
    const Pair known{genome.substr(6000 - 70, 90), rc(genome.substr(6000 + core + 45 - 90, 90))};
    std::vector<Pair> few{known, {known.second, known.first}, known};
    std::vector<PairSpan> spans;
    const std::vector<uint8_t> single(g.nodes.size(), 1);
    collectSpans(g, store(few, "few"), loci, single, 30, 1, spans);
    const bool forward = loci[0].A == 0;
    expect(spans.size() == 1 && spans[0].ae.size() == 1 && spans[0].ae[0][0] == (forward ? 70 : 45) && spans[0].ae[0][1] == (forward ? 45 : 70),
           "ends counted from R, copies of a molecule once, either mate first");
    expect(spans[0].repeat == R && spans[0].period == R + B, "|R| and the period");
    const ts::SequenceStore st = store(pairs, "all");
    std::vector<PairSpan> one, four;
    const SpanLibrary l1 = collectSpans(g, st, loci, single, 30, 1, one), l4 = collectSpans(g, st, loci, single, 30, 4, four);
    expect(one[0].ae == four[0].ae && *l1.length == *l4.length && l1.joins == l4.joins, "one thread or four");
    double mean = 0;
    for (size_t x = 0; x < l1.length->size(); ++x) mean += static_cast<double>(x) * (*l1.length)[x];
    expect(std::fabs(mean - 400) < 10, "the library's mean length (" + std::to_string(mean) + ")");
    expect(l1.joins.size() == 2, "windows that do not overlap (" + std::to_string(l1.joins.size()) + ")");
    expect(l1.beyond == 0, "no fragment beyond the reach");
    calibrateSpan(l1, 1.0, kAlpha, 2, one[0]);   // a genome this small holds two hidden joins
    const std::vector<double> ll = pairLogLikelihood(one[0], 3);
    expect(one[0].have && ll[1] > ll[0] + 5 && ll[1] > ll[2] + 5, "the lengths point to one copy (" + std::to_string(one[0].ae.size()) + " pairs)");
    // An exit flank without a word of its own.
    ts::UnitigGraph stub = g;
    stub.nodes[3].seq = g.nodes[3].seq.substr(g.nodes[3].seq.size() - (2 * ov + kSpanSeed - 1));
    std::vector<PairSpan> blunt;
    collectSpans(stub, st, loci, single, 30, 2, blunt);
    expect((forward ? blunt[0].maxE : blunt[0].maxA) == 0 && blunt[0].ae.empty(), "a flank that can place no mate expects none");
    calibrateSpan(l1, 1.0, kAlpha, 2, blunt[0]);
    expect(!blunt[0].have, "... and the lengths have no say");
    // The exit flank's words elsewhere in the graph: nothing can be placed there.
    ts::UnitigGraph h = g;
    ts::Unitig copy;
    copy.seq = g.nodes[3].seq;
    copy.coverage = 30;
    h.nodes.push_back(copy);
    std::vector<PairSpan> none;
    collectSpans(h, st, loci, std::vector<uint8_t>(h.nodes.size(), 1), 30, 2, none);
    expect(none[0].ae.empty(), "a flank that exists twice places no mate");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    testLikelihood();
    testSimulated();
    testRefusals();
    testLibraries();
    testReads();
    return finish("test_tandem_count");
}
