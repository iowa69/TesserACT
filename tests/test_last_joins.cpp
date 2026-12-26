// LAST_JOINS (TESSERACT_LAST_JOINS): the pairs of overlapping tips that TIPS leaves open, judged with priors
// learned from the library's own breaks and repeats, src/tip_overlap.{h,cpp}.
//
// 1. learnPrior() and vetoOdds(): limits, direction, thin libraries, nothing to learn from.
// 2. decideLast(): pairs with modest evidence are joined, every alternative is refused where it holds, and
//    decideTips() is what it was.
// 3. The chance of the votes given the wrong tip: one read of the wrong base beside its own tip is no
//    evidence for a second copy, several are; two or three differing positions: the read that made the tip is
//    taken out once, and a molecule is one witness however many positions it covers.
// 4. tipov::run(tips) at 0.3, 1, 10 and 100 times the depth of the rest: true overlaps, exact and diverged
//    two-copy repeats, tandems; flag 0, 1 and 2; copies of a tip that are whole, broken on its side, facing it.
#include "steady_draws.h"
#include "tip_overlap.h"

#include <cmath>
#include <random>

#include "graph.h"
#include "seqio.h"
#include "test_env.h"
#include "test_v3_resolve_util.h"

using namespace v3r;
using ts::tipov::Breaks;
using ts::tipov::LastPrior;
using ts::tipov::PairSeen;
using ts::tipov::Stats;
using ts::tipov::TipsEvidence;
using ts::tipov::TipsVerdict;
using ts::tipov::Vote;

namespace {

char other(char c) { return c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A'; }

void show(TipsEvidence& e, int base, int n, double err = 0.001) {
    for (int i = 0; i < n; ++i) e.site[0].push_back({static_cast<int8_t>(base), static_cast<uint8_t>(i & 1), static_cast<float>(err)});
}
// `n` fragments beside flank `link` (1 = tip A's, 2 = tip B's, 3 = both) that show `base` (0 = tip A's, 1 = tip B's).
void vote(TipsEvidence& e, int link, int base, int n) {
    Vote v;
    v.link = static_cast<uint8_t>(link);
    v.at[0] = static_cast<int8_t>(base);
    for (int i = 0; i < n; ++i) e.base.votes.push_back(v);
}
// A place as the development libraries show them: four fragments across, five that stop, one read of the
// wrong base in tip B, 30 decoys at one false link in eighteen.
TipsEvidence modest() {
    TipsEvidence e;
    e.base.sites = 1;
    e.base.covA = e.base.covB = 16;
    e.base.errorRate = 0.003;
    e.base.shape = 20;
    e.base.controls = 128;
    e.base.spanning = 4;
    e.base.oneSided = 5;
    e.base.spanShare = 0.7;
    e.base.spanConc = 50;
    e.decoys.assign(30, {1, 17});
    e.priorTandem = 0.108;
    e.priorApart = 0.137;
    e.direct = 1;
    e.longerOdds = 0.06;
    e.fragments = 120;
    e.leaving = 1;
    e.leavingRate = 0.02;
    show(e, 0, 9);
    show(e, 1, 1);
    vote(e, 1, 0, 6);
    vote(e, 2, 0, 3);
    vote(e, 2, 1, 1);
    return e;
}
const Breaks kBreaks{112, 2, 0, 79, 0.0026};
const LastPrior kLearned = ts::tipov::learnPrior(kBreaks, 12);

std::string say(const TipsVerdict& v) {
    char b[240];
    std::snprintf(b, sizeof b, " [%s best=%d apart=%.2g tandem=%.2g versions=%.2g objections=%.2g pH0=%.2g]", v.reason, v.best, v.pApart, v.pTandem, v.pVersions, v.objections, v.pH0);
    return b;
}

void priorTests() {
    std::printf("learnPrior(), vetoOdds()\n");
    using ts::tipov::learnPrior;
    using ts::tipov::pairPrior;
    const LastPrior a = learnPrior(kBreaks, 12);
    expect(a.apart > 0.001 && a.apart < 0.02 && a.tandem > 0.005 && a.tandem < 0.05, "a library at full depth: rare, never zero (" + std::to_string(a.apart) + ", " + std::to_string(a.tandem) + ")");
    expect(learnPrior({}, 0).apart == 1 && learnPrior({}, 0).tandem == 1, "nothing to learn from: even odds");
    expect(learnPrior({112, 0, 0, 0, 0}, 12).apart > 0 && learnPrior({112, 0, 0, 0, 0}, 12).tandem > 0.005, "no repeat seen, no array seen: not a zero rate");
    expect(learnPrior({3000, 40, 0, 79, 0.15}, 100).apart > 5 * a.apart, "a thin library breaks both copies more often");
    expect(learnPrior(kBreaks, 1).apart > 5 * a.apart, "one pair among many ends is less sure than twelve");
    expect(learnPrior({3000, 40, 0, 79, 0.15}, 3).apart == 1, "fewer pairs than the repeats alone would give: never better than even");
    expect(learnPrior({112, 2, 0, 4000, 0.0026}, 12).tandem > 10 * a.tandem, "a genome full of arrays");
    double before = 0;
    for (double broken : {0.0, 1.0, 2.0, 4.0, 8.0}) {
        const double p = learnPrior({112, 40, broken, 79, 0.0026}, 12).apart;
        expect(p > 1.4 * before, "MUST RISE: " + std::to_string(static_cast<int>(broken)) + " tips whose other copy is broken on the same side: prior " + std::to_string(p));
        before = p;
    }
    // The prior of one pair comes from the others.
    const PairSeen good{0.2, 4, true}, unlinked{0.9, 1, true}, twice{1e6, 4, true}, unweighed{1.0, 0, false};
    auto with = [&](int n, const PairSeen& x, int m) { std::vector<PairSeen> v(static_cast<size_t>(n), good); v.insert(v.end(), static_cast<size_t>(m), x); return v; };
    const double ten = pairPrior(kBreaks, with(11, good, 0), 0).apart;
    expect(std::fabs(ten - learnPrior(kBreaks, 10.5).apart) < 1e-12, "ten others that look true: " + std::to_string(ten));
    for (int m : {1, 3, 10, 20}) {
        const double p = pairPrior(kBreaks, with(11, unlinked, m), 0).apart;
        expect(p >= ten, "MUST NOT FALL: " + std::to_string(m) + " more pairs that at most one fragment crosses: " + std::to_string(p));
    }
    expect(pairPrior(kBreaks, with(5, twice, 6), 0).apart == 1, "MUST RISE: more pairs of two copies than true ones");
    expect(pairPrior(kBreaks, with(5, twice, 1), 0).apart > 0.2 && pairPrior(kBreaks, with(5, twice, 1), 0).apart < 0.3, "one false beside four true: about one to four");
    expect(pairPrior(kBreaks, with(11, unweighed, 5), 0).apart == ten, "pairs whose evidence could not be weighed count on neither side");
    {
        std::vector<PairSeen> v = with(11, good, 0), w = v;
        w[0] = twice;
        expect(pairPrior(kBreaks, v, 0).apart == pairPrior(kBreaks, w, 0).apart && pairPrior(kBreaks, w, 1).apart > pairPrior(kBreaks, v, 1).apart,
               "a pair's own reads do not move its own prior, only that of the others");
    }
    expect(pairPrior(kBreaks, {good}, 0).apart > 10 * ten, "a pair without any other: " + std::to_string(pairPrior(kBreaks, {good}, 0).apart));
    for (double p : {1e-12, 1e-6, 1e-3, 0.01, 0.1, 0.36, 0.5, 1.0})
        expect(ts::tipov::vetoOdds(p) >= 1 && ts::tipov::vetoOdds(p) >= ts::tipov::vetoOdds(std::min(1.0, 2 * p)), "a smaller p objects more, none speaks for the join (" + std::to_string(p) + ")");
    expect(ts::tipov::vetoOdds(0.01) == 1 && std::fabs(ts::tipov::vetoOdds(0.001) - 53.256) < 0.01 && std::isinf(ts::tipov::vetoOdds(0)), "known values: p 0.01 -> 1 (TIPS passes it), 0.001 -> 53.3, 0 -> no limit");
}

void decisionTests() {
    std::printf("decideLast()\n");
    auto last = [](const TipsEvidence& e, LastPrior p = kLearned) { return ts::tipov::decideLast(e, p); };
    auto refuses = [&](const TipsEvidence& e, const char* reason, const std::string& what) {
        const TipsVerdict v = last(e);
        expect(!v.join && std::string(v.reason) == reason, "MUST REFUSE " + what + say(v));
    };
    TipsEvidence e = modest();
    expect(!ts::tipov::decideTips(e).join, "TIPS leaves the pair open" + say(ts::tipov::decideTips(e)));
    TipsVerdict v = last(e);
    expect(v.join && v.best == 0, "the same evidence against learned priors: joined with the true base" + say(v));
    expect(!last(e, {0.5, 0.108}).join, "a library whose repeats alone could give the pair: open" + say(last(e, {0.5, 0.108})));
    e.base.spanning = 0;
    refuses(e, "too_few_spanning", "no fragment across");
    e = modest(); e.base.spanning = 0; e.base.oneSided = 0; e.direct = 0;
    refuses(e, "too_few_spanning", "tips that no pair can reach across");
    e = modest(); e.base.spanning = 1; e.base.oneSided = 0; e.longerOdds = 1e-3;
    refuses(e, "too_few_spanning", "a single fragment across, none that stops");
    e = modest(); e.base.spanning = 2; e.base.oneSided = 200;
    refuses(e, "last_posterior", "two across where two hundred stop (chimeras in a repeat)");
    e = modest(); e.decoys.clear();
    refuses(e, "no_calibration", "a library without a measured rate of false links");
    e = modest(); e.base.controls = 63;
    refuses(e, "no_calibration", "63 control windows");
    e = modest(); e.direct = 0; e.longerOdds = 1; e.base.spanning = 2; e.base.oneSided = 9;
    refuses(e, "last_posterior", "two pairs across, nine that stop, no length to tell a tandem");
    e = modest(); e.otherDistance = 1;
    refuses(e, "another_copy_number", "a read with both flanks at another distance");
    e = modest(); e.shorter = 24; e.direct = 0;
    refuses(e, "shorter_overlap_fits", "an array whose period is shorter than the overlap");
    e = modest(); e.base.flankP = 0;
    refuses(e, "second_version_in_flank", "more variant columns than any control window");
    e = modest(); e.leaving = 40;
    refuses(e, "last_posterior", "a third of the fragments turning into another sequence");
    e = modest(); e.base.covB = 1600;
    refuses(e, "last_posterior", "ends at 1 : 100");
    for (int n : {8, 80, 800}) {
        e = modest(); e.site[0].clear(); show(e, 0, n / 2); show(e, 1, n / 2);
        refuses(e, "two_versions_in_reads", "two versions in like numbers, " + std::to_string(n) + " fragments");
    }
    // A weak objection against strong evidence, and the same against weak evidence.
    e = modest(); e.base.spanning = 30; e.base.oneSided = 15; e.direct = 3; e.longerOdds = 1e-6; e.base.flankP = 0.005;
    expect(!ts::tipov::decideTips(e).join && last(e).join, "thirty across, flankP 0.005: TIPS refuses, the odds do not" + say(last(e)));
    e = modest(); e.base.flankP = 1e-5;
    refuses(e, "last_posterior", "four across, an objection of 1 in 100,000");
}

void tipTests() {
    std::printf("votes given the wrong tip\n");
    // Fragments beside tip B's flank only: k of them show tip B's base, none beside tip A's flank does.
    double before = 0;
    for (int k : {1, 2, 4, 8, 16}) {
        TipsEvidence e = modest();
        e.base.votes.clear();
        vote(e, 1, 0, 20);
        vote(e, 2, 1, k);
        const double tips = ts::tipov::decideTips(e).pApart / e.priorApart, last = ts::tipov::decideLast(e, {1, 1}).pApart;
        if (k == 1) expect(last < 0.5 * tips, "one wrong base beside its own tip: TIPS counts it for a second copy, given the tip it is none (" + std::to_string(tips) + " -> " + std::to_string(last) + ")");
        expect(last > before, std::to_string(k) + " reads of tip B's base beside tip B: odds of two copies " + std::to_string(last));
        before = last;
    }
    TipsEvidence e = modest();
    e.base.votes.clear();
    vote(e, 1, 0, 12);
    vote(e, 2, 1, 12);
    const TipsVerdict v = ts::tipov::decideLast(e, kLearned);
    expect(!v.join, "MUST REFUSE each tip's base beside its own flank, twelve fragments each" + say(v));
    // The true base may be either tip's: the judgement is the same with the tips' names exchanged.
    TipsEvidence x = modest(), y = modest();
    for (Vote& w : y.base.votes) { w.link = static_cast<uint8_t>(w.link == 3 ? 3 : 3 - w.link); w.at[0] = static_cast<int8_t>(1 - w.at[0]); }
    for (auto& b : y.site[0]) b.shows = static_cast<int8_t>(1 - b.shows);
    const TipsVerdict vx = ts::tipov::decideLast(x, kLearned), vy = ts::tipov::decideLast(y, kLearned);
    expect(std::fabs(vx.pH0 - vy.pH0) < 1e-9 && vx.best == 0 && vy.best == 1, "tips exchanged: the same odds, the other tip's base" + say(vy));
}

// `sites` differing positions: right molecules show tip A's base at all of them, wrong ones tip B's; `apart`: every
// wrong base lies on a molecule of its own.
TipsEvidence several(int sites, int right, int wrong, bool apart = false) {
    TipsEvidence e = modest();
    e.base.sites = sites;
    e.base.votes.clear();
    e.site[0].clear();
    for (int m = 0; m < right + wrong; ++m) {
        const bool bad = m < wrong;
        Vote v;
        v.link = static_cast<uint8_t>(bad ? 2 : 1 + (m & 1));
        for (int i = 0; i < sites; ++i) {
            const int m2 = apart ? (m + i * wrong) % (right + wrong) : m;   // position i: the wrong ones shifted on
            v.at[i] = static_cast<int8_t>(bad);
            e.site[i].push_back({static_cast<int8_t>(bad), static_cast<uint8_t>(m2 & 1), 0.001f, static_cast<uint64_t>(m2)});
        }
        e.base.votes.push_back(v);
    }
    return e;
}

void severalTests() {
    std::printf("two and three differing positions\n");
    auto last = [](const TipsEvidence& e) { return ts::tipov::decideLast(e, kLearned); };
    auto reads = [](const TipsEvidence& e) { return ts::tipov::decideLast(e, {1, 1}); };
    // One read made the tip and shows two wrong bases; the reads beside it show the true ones.
    TipsEvidence e = several(2, 12, 1);
    e.base.spanning = 2;
    TipsVerdict v = last(e);
    expect(!ts::tipov::decideTips(e).join && v.join && v.best == 0, "two differing positions, one read with both wrong bases, two across: TIPS leaves it open, joined with the true bases" + say(v));
    // The same read with three wrong bases and no read of the true ones beside tip B: what a diverged copy looks like.
    TipsEvidence d = modest();
    d.base.sites = 3;
    d.base.votes.clear();
    for (int i = 0; i < 3; ++i) d.site[i].clear();
    for (int m = 0; m < 10; ++m) {
        Vote w;
        w.link = m == 0 ? 2 : 1;
        for (int i = 0; i < 3; ++i) { w.at[i] = m == 0; d.site[i].push_back({static_cast<int8_t>(m == 0), static_cast<uint8_t>(m & 1), 0.001f, static_cast<uint64_t>(m)}); }
        d.base.votes.push_back(w);
    }
    TipsEvidence one = d;
    one.base.sites = 1;
    expect(!last(d).join && reads(d).pApart > 5 * reads(one).pApart, "MUST REFUSE three wrong bases on one read beside tip B, none of tip A's there" + say(last(d)));
    // The order of the positions says nothing.
    TipsEvidence x = several(3, 12, 2), y = x;
    for (Vote& w : x.base.votes) if (w.link == 2) w.at[1] = 0;
    for (Vote& w : y.base.votes) if (w.link == 2) w.at[0] = 0;
    expect(std::fabs(last(x).pApart / last(y).pApart - 1) < 1e-9, "positions exchanged: the same odds" + say(last(x)));
    // Two of eleven molecules with both of tip B's bases: one split between two versions, whatever the number of positions.
    const double p1 = last(several(1, 9, 2)).pVersions, p2 = last(several(2, 9, 2)).pVersions, p3 = last(several(3, 9, 2)).pVersions, q2 = last(several(2, 9, 2, true)).pVersions;
    char tag[200];
    std::snprintf(tag, sizeof tag, "2 of 11 molecules with tip B's bases at 1, 2, 3 positions: versions %.2g, %.2g, %.2g; at 2 positions on four molecules %.2g", p1, p2, p3, q2);
    expect(p2 > 0.5 * p1 && p3 > 0.5 * p1 && p2 < 10 * p1 && p3 < 10 * p1 && q2 < 0.1 * p2, tag);
    double before = 0;
    for (int wrong : {1, 2, 3, 4}) {
        const double p = last(several(2, 12 - wrong, wrong)).pVersions;
        expect(p > before, std::to_string(wrong) + " of 12 molecules with both of tip B's bases: versions " + std::to_string(p));
        before = p;
    }
}

void sample(std::vector<Pair>& pairs, const std::string& genome, double depth, unsigned seed, size_t holeLo = 0, size_t holeHi = 0, double keep = 0) {
    std::mt19937 rng(seed);
    const size_t n = static_cast<size_t>(depth * static_cast<double>(genome.size()) / 200.0);
    auto noisy = [&](std::string s) {
        for (char& c : s) if (draws::uniform_real_distribution<double>(0, 1)(rng) < 0.002) c = other(c);
        return s;
    };
    for (size_t i = 0; i < n; ++i) {
        const size_t len = 250 + rng() % 101, at = rng() % (genome.size() - len + 1);
        if (at < holeHi && at + len > holeLo && draws::uniform_real_distribution<double>(0, 1)(rng) >= keep) continue;
        const std::string f = genome.substr(at, len);
        std::string a = f.substr(0, 100), b = rc(f).substr(0, 100);
        if (rng() & 1) std::swap(a, b);
        pairs.push_back({noisy(a), noisy(b)});
    }
}
// 170 kb with 30 repeats of 100 bases, each twice: the decoys.
std::string chromosome() {
    std::string s = dna(170000, 31);
    for (int i = 0; i < 30; ++i) {
        const std::string r = dna(100, 900 + static_cast<unsigned>(i));
        s.replace(3000 + static_cast<size_t>(i) * 2500, 100, r);
        s.replace(90000 + static_cast<size_t>(i) * 2500, 100, r);
    }
    return s;
}
struct G {
    ts::UnitigGraph g;
    G() { g.setK(127); }
    void node(const std::string& s, double cov = 30) {
        ts::Unitig u;
        u.seq = s;
        u.coverage = static_cast<float>(cov);
        g.nodes.push_back(u);
    }
    bool live(const std::string& s) const {
        for (const ts::Unitig& u : g.nodes) if (!u.deleted && (u.seq.find(s) != std::string::npos || rc(u.seq).find(s) != std::string::npos)) return true;
        return false;
    }
};
struct Outcome { Stats st; std::string log; };
Outcome runOn(ts::UnitigGraph& g, const ts::SequenceStore& reads, const char* flag) {
    Outcome o;
    if (flag) setenv("TESSERACT_LAST_JOINS", flag, 1);
    StderrCapture cap;
    cap.start();
    o.st = ts::tipov::run(g, reads, 2, 1, ts::tipov::kAlpha, ts::tipov::kMinControls, true);
    o.log = cap.stop();
    unsetenv("TESSERACT_LAST_JOINS");
    return o;
}

void depthTests() {
    std::printf("run(tips) with LAST_JOINS\n");
    const std::string chrom = chromosome();
    std::vector<Pair> rest;
    sample(rest, chrom, 30, 41);
    int more = 0, fewer = 0;
    for (double depth : {0.3, 1.0, 10.0, 100.0}) {
        const double cov = 30 * depth;
        int joined[2] = {0, 0}, truly = 0, wrong[3] = {0, 0, 0};
        for (unsigned s = 0; s < 4; ++s) {
            {   // a true overlap of 80 where a tenth of the reads is left
                const std::string locus = dna(4200, 320 + s);
                std::vector<Pair> p = rest;
                sample(p, locus, cov, 60 + s, 1990, 2090, 0.1);
                const ts::SequenceStore reads = store(p, "last-true");
                for (int on = 0; on < 2; ++on) {
                    G f;
                    f.node(chrom);
                    std::string a = locus.substr(0, 2080), b = locus.substr(2000);
                    a[a.size() - 7] = other(a[a.size() - 7]);
                    f.node(a, cov); f.node(b, cov);
                    joined[on] += static_cast<int>(runOn(f.g, reads, on ? "1" : nullptr).st.joined);
                    if (on) truly += f.live(locus);
                }
            }
            for (int kind = 0; kind < 3; ++kind) {
                const std::string x1 = dna(1500, 501 + s * 10), y1 = dna(1500, 502 + s * 10), x2 = dna(1500, 503 + s * 10), y2 = dna(1500, 504 + s * 10);
                const std::string r = dna(90, 505 + s * 10);
                std::string r2 = r;
                if (kind == 1) { r2[20] = other(r2[20]); r2[70] = other(r2[70]); }
                std::vector<Pair> p = rest;
                if (kind < 2) {
                    sample(p, x1 + r + y1, cov, 70 + s, 1590, 1610, 0);
                    sample(p, x2 + r2 + y2, cov, 80 + s, 1480, 1500, 0);
                } else {
                    sample(p, x1 + r + r + r + y2, cov, 90 + s);   // three copies; the tips show one
                }
                const ts::SequenceStore reads = store(p, "last-false");
                G f;
                f.node(chrom);
                std::string a = x1 + r;
                if (kind != 1) a[a.size() - 9] = other(a[a.size() - 9]);
                f.node(a, cov); f.node(r2 + y2, cov);
                wrong[kind] += static_cast<int>(runOn(f.g, reads, "1").st.joined);
            }
        }
        more += joined[1] > joined[0];
        fewer += joined[1] < joined[0];
        char tag[240];
        std::snprintf(tag, sizeof tag, "MUST REFUSE at %.1fx: exact repeat %d, diverged repeat %d, tandem %d joined of 4 each", depth, wrong[0], wrong[1], wrong[2]);
        expect(wrong[0] + wrong[1] + wrong[2] == 0, tag);
        std::snprintf(tag, sizeof tag, "true overlaps at %.1fx, of 4: TIPS %d, with LAST_JOINS %d, spelled right %d", depth, joined[0], joined[1], truly);
        expect(joined[1] >= joined[0] && truly == joined[1], tag);
    }
    expect(fewer == 0, "never fewer joins than TIPS at any depth; more at " + std::to_string(more) + " of 4");

    // What the stage counts of the tips' copies: each scene adds one place to two lone tips.
    {
        const std::string r = dna(90, 7001), x = dna(1500, 7002), y = dna(1500, 7003), z = dna(1500, 7004), w = dna(1500, 7005);
        const std::string at = dna(4200, 7006);
        std::vector<Pair> p = rest;
        sample(p, at, 30, 7007, 1990, 2090, 0.25);
        const ts::SequenceStore reads = store(p, "last-copies");
        auto counts = [&](const std::vector<std::string>& more, const std::string& want, const std::string& what) {
            G f;
            f.node(chrom);
            std::string a = at.substr(0, 2080), b = at.substr(2000);
            a[a.size() - 7] = other(a[a.size() - 7]);
            f.node(a); f.node(b);
            for (const std::string& s : more) f.node(s);
            const std::string log = runOn(f.g, reads, "2").log;
            const auto l = lines(log, "[last-joins-cal] ");
            expect(l.size() == 1 && l[0].find(want) != std::string::npos, what + ": " + (l.empty() ? "no line" : l[0].substr(l[0].find("copy_whole"), 27)));
        };
        counts({}, "copy_whole=0 copy_broken=0 ", "no copies; the facing tips of the pair are none");
        counts({x + r, y + r + z}, "copy_whole=1 copy_broken=0 ", "the other copy whole");
        counts({x + r, y + r + w.substr(0, 40)}, "copy_whole=0 copy_broken=1 ", "the other copy ends 40 bases on, on the same side");
        counts({x + r, rc(y + r + w.substr(0, 40))}, "copy_whole=0 copy_broken=1 ", "the same, written on the other strand");
        counts({x + r, w.substr(0, 40) + r + y}, "copy_whole=0 copy_broken=0 ", "the other copy ends on the facing side: a pair, not a copy");
        counts({x + r + r}, "copy_whole=0 copy_broken=0 ", "an array at the tip itself");
        std::string again = (x + r).substr(1190);
        again[300] = other(again[300]);
        counts({x + r, again}, "copy_whole=0 copy_broken=0 ", "the tip's own last 400 bases once more with a wrong one: the same place, no copy");
    }

    // The flag: 0 and unset are the same, 2 logs and changes nothing.
    const std::string locus = dna(4200, 321);
    std::vector<Pair> p = rest;
    sample(p, locus, 30, 61, 1990, 2090, 0.25);
    const ts::SequenceStore reads = store(p, "last-modes");
    auto scene = [&] {
        G f;
        f.node(chrom);
        std::string a = locus.substr(0, 2080), b = locus.substr(2000);
        a[a.size() - 7] = other(a[a.size() - 7]);
        f.node(a); f.node(b);
        return f;
    };
    auto spelled = [](const G& f) { std::string s; for (const ts::Unitig& u : f.g.nodes) if (!u.deleted) s += u.seq + "\n"; return s; };
    auto cut = [](std::string s) { return s.substr(0, s.find(" seconds=")); };
    G unset = scene(), zero = scene(), audit = scene();
    const Outcome u = runOn(unset.g, reads, nullptr), z = runOn(zero.g, reads, "0"), a = runOn(audit.g, reads, "2");
    expect(cut(u.log) == cut(z.log) && spelled(unset) == spelled(zero) && u.log.find("last-joins") == std::string::npos, "flag 0: the same log and graph as without it");
    expect(spelled(unset) == spelled(audit) && a.st.joined == u.st.joined && lines(a.log, "[last-joins] ").size() == 1, "flag 2: judged and logged, the graph as without it");
    // TIPS decides first and as without the flag: all its lines are the same when LAST_JOINS acts.
    G act = scene();
    const Outcome on = runOn(act.g, reads, "1");
    auto same = [&](const std::string& tag) { return lines(on.log, tag) == lines(u.log, tag) && lines(a.log, tag) == lines(u.log, tag); };
    expect(same("[tips] ") && same("[tips-spent] ") && same("[tips-control] ") && same("[tips-decoy] ") && !lines(on.log, "[tips] ").empty(), "flag 1 and 2: every line of TIPS as without the flag");
}

// Eight true overlaps in one library, each where few fragments are left, three of them with depths that differ,
// and one exact repeat whose copies are both broken: the pairs tell each other's prior, and LAST_JOINS adds to
// the joins of TIPS.
void libraryTests() {
    std::printf("a library with several pairs\n");
    const std::string chrom = chromosome();
    std::vector<Pair> p;
    sample(p, chrom, 30, 41);
    std::vector<std::string> loci;
    for (unsigned s = 0; s < 8; ++s) {
        loci.push_back(dna(4200, 8000 + s));
        sample(p, loci.back(), 30, 8100 + s, 1990, 2090, 0.15);
    }
    const std::string r = dna(90, 8200), x1 = dna(1500, 8201), y1 = dna(1500, 8202), x2 = dna(1500, 8203), y2 = dna(1500, 8204);
    sample(p, x1 + r + y1, 30, 8300, 1590, 1610, 0);
    sample(p, x2 + r + y2, 30, 8301, 1480, 1500, 0);
    const ts::SequenceStore reads = store(p, "last-library");
    size_t joined[2] = {0, 0}, truly[2] = {0, 0};
    bool wrong = false;
    for (int on = 0; on < 2; ++on) {
        G f;
        f.node(chrom);
        for (size_t i = 0; i < loci.size(); ++i) {
            std::string a = loci[i].substr(0, 2080);
            a[a.size() - 7] = other(a[a.size() - 7]);
            f.node(a); f.node(loci[i].substr(2000), i < 3 ? 80 : 30);   // three whose depths TIPS refuses outright
        }
        std::string a = x1 + r;
        a[a.size() - 9] = other(a[a.size() - 9]);
        f.node(a); f.node(r + y2);
        const Outcome o = runOn(f.g, reads, on ? "1" : nullptr);
        joined[on] = o.st.joined;
        for (const std::string& l : loci) truly[on] += f.live(l);
        wrong |= f.live(x1.substr(1400) + r + y2.substr(0, 100));
        for (const std::string& l : lines(o.log, "[last-joins")) std::printf("    %s\n", l.substr(0, 330).c_str());
    }
    expect(!wrong && joined[0] == truly[0] && joined[1] == truly[1], "MUST REFUSE the exact repeat among eight true pairs; every join made is a true one");
    expect(joined[1] > joined[0], "of 8 true overlaps: TIPS " + std::to_string(joined[0]) + ", with LAST_JOINS " + std::to_string(joined[1]));
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    priorTests();
    decisionTests();
    tipTests();
    severalTests();
    libraryTests();
    depthTests();
    return finish("last_joins");
}
