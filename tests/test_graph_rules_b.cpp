// v1.8 WP-G part B: the small graph rules and the EC bound.
//
//   G3   TESSERACT_EC_ALL_LINKS      removeErroneousConnections(.., allLinks)
//   M9   TESSERACT_LOCAL_WEAK_GUARD  removeLocallyWeak(.., maxLen, deadEndGuard)
//   S1   TESSERACT_SIMPLIFY_CONVERGE the round loop of simplify() (src/graph.cpp)
//   5.10 TESSERACT_SPADES_TIP_RCTC   tip ratio constant, "<=", sibling + 1
//   5.12 TESSERACT_SPADES_BULGE_PATHS    the alternative may be a path of unitigs
//   5.13 TESSERACT_SPADES_BULGE_PROJECT  coverage mass of a removed bulge moves to the kept path
//   5.9  TESSERACT_SPADES_EC_BOUND   src/ec_fit.{h,cpp}: clamp arithmetic, fit, guard
//
// Cases
//   1. G3: a connector with two links at one end, the second leading to a unitig that hangs on
//      nothing else. 1.7.0 reads the first link only and cuts it (orphaning the second);
//      the flag keeps it. A connector whose every neighbour has another link is cut either way.
//   2. M9: a weak unitig between strong neighbours that hang on nothing else is kept by the
//      guard (cut by 1.7.0); with a parallel path it is removed; a weak unitig longer than the
//      cap is kept.
//   3. S1: stops on the first quiet round as 1.7 does; goes past the 1.7 round budget only while rounds still change something
//      (at most 64) and cleans them; the rounds the loop used are logged in the stats.
//   4. RCTC: tip 60x beside a sibling 40x is clipped in round 1 (60 <= 2 x 41); 83x is kept;
//      identical in round 10; the release ramp keeps both.
//   5. BULGE_PATHS: bulge 10x, alternative of two unitigs (100x and 60x) with a side branch at
//      the middle junction: popped with the flag, kept without; kept when the path's k-mers are
//      outside the window; kept when the ratio fails.
//   6. BULGE_PROJECT: the total of coverage x k-mers is the same before and after the pop and
//      the merge; without it the mass of the bulge is lost.
//   7. EC_BOUND clamp: the six (valley, mean, preliminary) triples of spades.log (E. coli library 1)
//      give 72, 68, 8, 11, 64, 55.
//   8. EC_BOUND fit: a synthetic error + single-copy histogram is fitted (mean near 100) and
//      its bound is the clamp of its own numbers; an error-dominated histogram is not fitted;
//      the guard rejects fits whose mean is far from the reference depth and falls back to the
//      previous ratio, then to the 1.7.0 clamp.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "ec_fit.h"
#include "graph.h"
#include "spades_graph_fixture.h"
#include "test_env.h"

using namespace ts;
using sgf::expect;

namespace {

const int kK = 21;

void g3AllLinks() {
    // A (start junction, two entries: A1 and A2 into C and E), C the connector (3x),
    // C's end 1 links to B1 and B2; B1 also has E as an entry, B2 has C only.
    sgf::Builder b(kK, 101);
    const std::string ja = b.rnd(b.K1), jb = b.rnd(b.K1);
    const uint32_t a1 = b.add(b.rnd(300) + ja, 100);
    const uint32_t c = b.add(ja + b.rnd(100) + jb, 3);
    const uint32_t e = b.add(ja + b.rnd(100) + jb, 100);
    const uint32_t b1 = b.add(jb + b.rnd(300), 100);
    const uint32_t b2 = b.add(jb + b.rnd(300), 100);
    b.link(a1, 1, c, 0);
    b.link(a1, 1, e, 0);
    b.link(c, 1, b1, 0);
    b.link(c, 1, b2, 0);
    b.link(e, 1, b1, 0);   // B1 has another entry; B2 hangs on C alone
    expect(sgf::broken(b.g).empty(), "1: fixture valid: " + sgf::broken(b.g));
    UnitigGraph rel = b.g;
    expect(rel.removeErroneousConnections(10.0, 400) == 1 && rel.nodes[c].deleted,
           "1 release: the first link of each end is tested, C is cut");
    expect(rel.totalDeadEnds() > b.g.totalDeadEnds(), "1 release: ... and B2 is left with a dead end");
    UnitigGraph all = b.g;
    expect(all.removeErroneousConnections(10.0, 400, true) == 0 && !all.nodes[c].deleted,
           "1: with every link tested, C is kept (cutting it would orphan B2)");
    expect(all.removeErroneousConnections(10.0, 400, false) == 1, "1: allLinks=false is the release rule");

    // a complete block: every neighbour keeps another link
    sgf::Builder d(kK, 102);
    const std::string j1 = d.rnd(d.K1), j2 = d.rnd(d.K1);
    d.add(d.rnd(300) + j1, 100);
    d.add(d.rnd(300) + j1, 100);
    const uint32_t cc = d.add(j1 + d.rnd(100) + j2, 3);
    d.add(j1 + d.rnd(100) + j2, 100);
    d.add(j2 + d.rnd(300), 100);
    d.add(j2 + d.rnd(300), 100);
    d.linkAll();
    UnitigGraph x = d.g, y = d.g;
    expect(x.removeErroneousConnections(10.0, 400, false) == 1 && x.nodes[cc].deleted, "1: complete block, release: cut");
    expect(y.removeErroneousConnections(10.0, 400, true) == 1 && y.nodes[cc].deleted, "1: complete block, all links: cut as well");
    expect(sgf::broken(y).empty(), "1: valid");
}

void m9LocalWeak() {
    // X --- W --- Y, W weak, X and Y hanging on nothing else
    auto build = [](bool parallel, size_t wLen) {
        sgf::Builder b(kK, 111);
        const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1);
        b.add(b.rnd(300) + j1, 100);
        b.add(j1 + b.rnd(wLen) + j2, 5);
        b.add(j2 + b.rnd(300), 100);
        if (parallel) b.add(j1 + b.rnd(wLen) + j2, 100);
        b.linkAll();
        return b;
    };
    {
        auto b = build(false, 100);
        UnitigGraph rel = b.g;
        expect(rel.removeLocallyWeak(0.10, 50.0) == 1, "2 release: the weak connector is removed");
        UnitigGraph guarded = b.g;
        expect(guarded.removeLocallyWeak(0.10, 50.0, 400, true) == 0,
               "2: with the guard it is kept: removal would leave X and Y with a dead end");
        expect(sgf::live(guarded) == 3 && sgf::broken(guarded).empty(), "2: graph whole");
    }
    {
        auto b = build(true, 100);
        UnitigGraph guarded = b.g;
        expect(guarded.removeLocallyWeak(0.10, 50.0, 400, true) == 1, "2: with a parallel path the weak unitig goes");
        expect(sgf::broken(guarded).empty(), "2: valid");
    }
    {
        auto b = build(true, 1000);
        UnitigGraph guarded = b.g;
        expect(guarded.removeLocallyWeak(0.10, 50.0, 400, true) == 0, "2: a unitig above the length cap is kept");
        UnitigGraph capOnly = b.g;
        expect(capOnly.removeLocallyWeak(0.10, 50.0, 0, false) == 1, "2 release: no cap, removed");
    }
}

void s1Converge() {
    auto run = [](bool converge, size_t* liveOut, size_t* roundsOut, int maxRounds = 12) {
        sgf::Builder b(kK, 121);
        sgf::addNestedTips(b, 24);
        std::vector<SimplifyRoundStats> rounds;
        if (converge) setenv("TESSERACT_SIMPLIFY_CONVERGE", "1", 1);
        else unsetenv("TESSERACT_SIMPLIFY_CONVERGE");
        b.g.simplify(40.0, 100, false, 0.35, maxRounds, &rounds, 0.0);
        unsetenv("TESSERACT_SIMPLIFY_CONVERGE");
        *liveOut = sgf::live(b.g);
        *roundsOut = rounds.size();
        return sgf::broken(b.g).empty();
    };
    size_t liveOff = 0, roundsOff = 0, liveOn = 0, roundsOn = 0;
    expect(run(false, &liveOff, &roundsOff), "3: release valid");
    expect(run(true, &liveOn, &roundsOn), "3: converge valid");
    std::printf("      s1: release rounds=%zu live=%zu; converge rounds=%zu live=%zu\n", roundsOff, liveOff, roundsOn, liveOn);
    expect(roundsOff <= 12, "3: release loop is capped by the 12 rounds");
    expect(liveOn <= liveOff, "3: converge never leaves more unitigs");
    expect(roundsOn == roundsOff, "3: converge stops where 1.7 stops when 1.7 stops on a quiet round");
    // with a 1.7 budget too small to finish, converge carries on (and the release loop does not)
    size_t liveS = 0, roundsS = 0, liveSc = 0, roundsSc = 0;
    expect(run(false, &liveS, &roundsS, 2), "3: small-budget release valid");
    expect(run(true, &liveSc, &roundsSc, 2), "3: small-budget converge valid");
    expect(roundsS <= 2, "3: release loop capped at its budget");
    expect(roundsSc >= roundsS && roundsSc <= 64 && liveSc <= liveS, "3: converge continues from the budget, at most 64 rounds");
    // a quiet graph (quiet at ramp 0.4) is left alone: one round, exactly as 1.7
    sgf::Builder q(kK, 122);
    q.add(q.rnd(800), 40);
    q.linkAll();
    std::vector<SimplifyRoundStats> rounds;
    setenv("TESSERACT_SIMPLIFY_CONVERGE", "1", 1);
    q.g.simplify(40.0, 100, false, 0.35, 12, &rounds, 0.0);
    unsetenv("TESSERACT_SIMPLIFY_CONVERGE");
    expect(rounds.size() == 1, "3: a quiet graph stops on its first round (ramp 0.4), got " + std::to_string(rounds.size()));
}

size_t tipRound(double tipCov, double ratio, int maxRounds, size_t* whichRound) {
    sgf::Builder b(kK, 131);
    const std::string X = b.rnd(600);
    b.add(X, 100);
    b.add(b.tail(X) + "A" + b.rnd(30), tipCov);                 // the tip
    const std::string S = b.tail(X) + "C" + b.rnd(600);
    b.add(S, 40);                                                // the sibling
    b.add(b.tail(S) + b.rnd(600), 100);
    b.linkAll();
    if (ratio > 0) setenv("TESSERACT_SPADES_TIP_RCTC", std::to_string(ratio).c_str(), 1);
    else unsetenv("TESSERACT_SPADES_TIP_RCTC");
    std::vector<SimplifyRoundStats> rounds;
    b.g.simplify(100.0, 100, false, 0.35, maxRounds, &rounds, 0.0);
    unsetenv("TESSERACT_SPADES_TIP_RCTC");
    size_t total = 0;
    *whichRound = 0;
    for (const SimplifyRoundStats& r : rounds) {
        total += r.tipsRemoved;
        if (r.tipsRemoved && !*whichRound) *whichRound = static_cast<size_t>(r.round);
    }
    expect(sgf::broken(b.g).empty(), "4: valid");
    return total;
}

void rctc() {
    size_t when = 0;
    expect(tipRound(60, 2.0, 12, &when) == 1 && when == 1, "4: tip 60x beside 40x clipped in round 1 at RCTC 2 (60 <= 82)");
    expect(tipRound(83, 2.0, 12, &when) == 0, "4: 83x kept (83 > 82)");
    expect(tipRound(60, 2.0, 10, &when) == 1 && when == 1, "4: identical with 10 rounds (no ramp)");
    expect(tipRound(60, 0.0, 12, &when) == 0, "4 release: the ramped ratio never clips a 60x tip beside 40x");
    expect(tipRound(60, 1.0, 12, &when) == 0, "4: RCTC 1.0 keeps it (60 > 1 x 41)");
    expect(tipRound(41, 1.0, 12, &when) == 1 && when == 1, "4: RCTC 1.0 clips 41x (41 <= 41, the \"<=\")");
}

// ---- bulges with path alternatives ------------------------------------------------------------

struct PathBulge {
    sgf::Builder b;
    uint32_t bulge = 0, p1 = 0, p2 = 0, side = 0;
    PathBulge(unsigned seed, double cBulge, size_t m2 = 40, bool sideBranch = true) : b(kK, seed) {
        const std::string j1 = b.rnd(b.K1), jm = b.rnd(b.K1), j2 = b.rnd(b.K1);
        const std::string m1 = b.rnd(40), mm2 = b.rnd(m2);
        std::string mid = m1 + jm + mm2;
        mid[mid.size() - 5] = sgf::Builder::other(mid[mid.size() - 5]);   // one substitution
        b.add(b.rnd(300) + j1, 100);
        bulge = b.add(j1 + mid + j2, cBulge);
        p1 = b.add(j1 + m1 + jm, 100);
        p2 = b.add(jm + mm2 + j2, 60);
        b.add(j2 + b.rnd(300), 100);
        if (sideBranch) side = b.add(jm + b.rnd(12), 5);
        b.linkAll();
    }
    static double mass(const UnitigGraph& g) {
        double m = 0;
        for (const Unitig& u : g.nodes) {
            if (!u.deleted) m += u.coverage * static_cast<double>(u.seq.size() - static_cast<size_t>(g.k()) + 1);
        }
        return m;
    }
};

void bulgePaths() {
    BulgeOptions off, on;
    on.paths = true;
    {
        PathBulge f(141, 10);
        expect(sgf::broken(f.b.g).empty(), "5: fixture valid: " + sgf::broken(f.b.g));
        UnitigGraph a = f.b.g;
        expect(a.removeBulgesSpades(0.5, 0.95, nullptr, off) == 0, "5 release: no one-unitig alternative, nothing popped");
        UnitigGraph c = f.b.g;
        expect(c.removeBulgesSpades(0.5, 0.95, nullptr, on) == 1, "5: with paths, the bulge is popped against the two-unitig path");
        expect(sgf::find(c, f.b.g.nodes[f.bulge].seq) < 0 && sgf::broken(c).empty(), "5: the bulge is gone, graph valid");
        expect(sgf::contains(c, f.b.g.nodes[f.p1].seq) && sgf::contains(c, f.b.g.nodes[f.p2].seq),
               "5: both path unitigs stay (the side branch keeps the middle junction)");
    }
    {
        PathBulge f(142, 10, 100);   // path of 60 + 120 k-mers against 120: outside the window
        UnitigGraph c = f.b.g;
        expect(c.removeBulgesSpades(0.5, 0.95, nullptr, on) == 0, "5: path outside the length window: kept");
    }
    {
        PathBulge f(143, 80);   // 80 > 0.5 x weighted mean (~84 -> 42)
        UnitigGraph c = f.b.g;
        expect(c.removeBulgesSpades(0.5, 0.95, nullptr, on) == 0, "5: ratio fails: kept");
    }
}

void bulgeProject() {
    BulgeOptions plain, proj;
    plain.paths = true;
    proj.paths = true;
    proj.project = true;
    PathBulge f(151, 10);
    const double before = PathBulge::mass(f.b.g);
    UnitigGraph a = f.b.g, c = f.b.g;
    expect(a.removeBulgesSpades(0.5, 0.95, nullptr, plain) == 1, "6: popped (no projection)");
    expect(c.removeBulgesSpades(0.5, 0.95, nullptr, proj) == 1, "6: popped (projection)");
    c.compact();
    const double lost = f.b.g.nodes[f.bulge].coverage *
                        static_cast<double>(f.b.g.nodes[f.bulge].seq.size() - static_cast<size_t>(kK) + 1);
    expect(std::fabs(PathBulge::mass(a) - (before - lost)) < 1e-6, "6: without the flag the bulge's mass is gone");
    expect(std::fabs(PathBulge::mass(c) - before) < 1e-6,
           "6: with the flag coverage x k-mers is conserved across the pop and the merge");
    // the single-unitig alternative gets the same treatment
    sgf::Builder b(kK, 152);
    const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1), mid = b.rnd(100);
    std::string wm = mid;
    wm[40] = sgf::Builder::other(wm[40]);
    b.add(b.rnd(300) + j1, 100);
    const uint32_t w = b.add(j1 + wm + j2, 10);
    const uint32_t a2 = b.add(j1 + mid + j2, 60);
    b.add(j2 + b.rnd(300), 100);
    b.linkAll();
    const double m0 = PathBulge::mass(b.g);
    BulgeOptions p1;
    p1.project = true;
    expect(b.g.removeBulgesSpades(0.5, 0.95, nullptr, p1) == 1, "6: single alternative popped");
    expect(std::fabs(PathBulge::mass(b.g) - m0) < 1e-6, "6: mass conserved for a one-unitig alternative");
    (void)w;
    (void)a2;
}

void ecClamp() {
    struct T { size_t valley; double mean; size_t pre; double want; };
    const T rows[] = {{7, 138.751, 84, 72}, {6, 131.447, 88, 68}, {6, 69.3785, 8, 8},
                      {8, 54.4751, 11, 11}, {35, 94.5303, 85, 64}, {32, 79.4333, 80, 55}};
    for (const T& r : rows) {
        const double got = ecfit::clampBound(r.valley, r.mean, r.pre);
        expect(got == r.want, "7: clamp(" + std::to_string(r.valley) + ", " + std::to_string(r.mean) + ", " +
                                  std::to_string(r.pre) + ") = " + std::to_string(got) + ", wanted " + std::to_string(r.want));
    }
    expect(ecfit::clampBound(50, 40.0, 60) == 50.0, "7: valley at or above the mean: the valley");
}

std::vector<uint64_t> synthetic(double errMass, double errP, double genomeMass, double mu, double sd, size_t n) {
    std::vector<uint64_t> h(n, 0);
    for (size_t c = 1; c < n; ++c) {
        const double cc = static_cast<double>(c);
        const double e = errMass * errP * std::pow(1.0 - errP, cc - 1.0);
        const double g = genomeMass / (std::sqrt(2.0 * 3.14159265358979) * sd) *
                         std::exp(-(cc - mu) * (cc - mu) / (2.0 * sd * sd));
        h[c] = static_cast<uint64_t>(e + g);
    }
    return h;
}

void ecFit() {
    const std::vector<uint64_t> h = synthetic(5e7, 0.4, 4e6, 100.0, 25.0, 400);
    const ecfit::Fit f = ecfit::fit(h, 100.0);
    expect(f.ok, std::string("8: fit succeeds: ") + f.why);
    expect(f.ok && std::fabs(f.mean - 100.0) < 3.0 && std::fabs(f.sd - 25.0) < 4.0,
           "8: fitted mean " + std::to_string(f.mean) + " sd " + std::to_string(f.sd));
    expect(f.ok && f.valley >= 5 && f.valley <= 40, "8: valley " + std::to_string(f.valley));
    expect(f.ok && f.bound == ecfit::clampBound(f.valley, f.mean, f.preliminary), "8: bound is the clamp of the fit's own numbers");
    expect(f.ok && f.bound > static_cast<double>(f.valley) && f.bound < f.mean, "8: bound between the valley and the mean");
    expect(ecfit::plausible(f, 100.0) && !ecfit::plausible(f, 60.0) && !ecfit::plausible(f, 200.0),
           "8: the guard accepts a mean within the window of the reference only");
    const char* used = "";
    double b = ecfit::chooseBound(f, 100.0, 0.3, 9.2, &used);
    expect(std::string(used) == "fit" && b == f.bound, "8: plausible fit is used");

    // error-dominated: no valley, no fit
    const std::vector<uint64_t> bad = synthetic(5e8, 0.03, 2e5, 100.0, 25.0, 400);
    const ecfit::Fit fb = ecfit::fit(bad, 100.0);
    expect(!fb.ok, "8: an error-dominated histogram is not fitted (" + std::string(fb.why) + ")");
    b = ecfit::chooseBound(fb, 100.0, 0.31, 9.2, &used);
    expect(std::string(used) == "previous_ratio" && std::fabs(b - 31.0) < 1e-9, "8: fall back to the previous rung's ratio");
    b = ecfit::chooseBound(fb, 100.0, 0.0, 9.2, &used);
    expect(std::string(used) == "clamp_1.7" && b == 9.2, "8: with no previous rung, the 1.7.0 clamp");

    // SPAdes' own failure on E. coli library 1: fitted means 69.4 and 54.5 at a true depth near 100
    ecfit::Fit lowMean;
    lowMean.ok = true; lowMean.valley = 6; lowMean.mean = 69.3785; lowMean.preliminary = 8;
    lowMean.bound = ecfit::clampBound(6, 69.3785, 8);
    expect(!ecfit::plausible(lowMean, 100.0), "8: a fit that lands at mean 69 on a depth-100 library is rejected");
    b = ecfit::chooseBound(lowMean, 100.0, 0.5, 9.2, &used);
    expect(std::string(used) == "previous_ratio" && b == 50.0, "8: and the previous ratio decides");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    g3AllLinks();
    m9LocalWeak();
    s1Converge();
    rctc();
    bulgePaths();
    bulgeProject();
    ecClamp();
    ecFit();
    return sgf::finish("test_graph_rules_b");
}
