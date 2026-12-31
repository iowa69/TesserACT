// Deep pass (TESSERACT_DEEP_PASS): the flow certificate, src/flow_cert.{h,cpp}, and the second resolver pass.
//
// 1. The beta function against exact binomial sums; the share bound against simulation of its own model.
// 2. The whole-path fraction against enumeration of every way the copies of a unitig can be paired.
// 3. Refusals: no calibration, no events, an unmeasurable rival, an equal split, a flow deficit.
// 4. The decision at 0.3x, 1x, 10x and 100x of the chromosome, simulated: a repeat shared with another molecule,
//    joined to the wrong partner or not.
//    Then the same with coverage dropouts at the junctions, two replicons of 1 to 10 times each other's depth: without
//    the arms' own depth chimeric joins appear, with it none.
// 5. The resolver on a chromosome with plasmids at those levels. Every contig must be a piece of a molecule. Flag 0, the
//    audit, and a library without control junctions give the same contigs as no flag.
#include "steady_draws.h"
#include "test_v3_resolve_util.h"
#include "test_env.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "flow_cert.h"

using namespace v3r;
using namespace ts::flowcert;

namespace {

Calibration cal(double shape, double rho = 1.0) {
    Calibration c;
    c.ready = true;
    c.controls = 100;
    c.rho = rho;
    c.shape = shape;
    return c;
}

void exactMath() {
    std::printf("beta function, share bound, calibration\n");
    // I_x(a, b) for whole a, b is the binomial tail P(Bin(a + b - 1, x) >= a).
    double worst = 0;
    for (int a = 1; a <= 12; ++a)
        for (int b = 1; b <= 12; ++b)
            for (double x : {0.01, 0.2, 0.5, 0.77, 0.99}) {
                double sum = 0;
                const int m = a + b - 1;
                for (int j = a; j <= m; ++j)
                    sum += std::exp(std::lgamma(m + 1.0) - std::lgamma(j + 1.0) - std::lgamma(m - j + 1.0) + j * std::log(x) + (m - j) * std::log1p(-x));
                worst = std::max(worst, std::fabs(sum - incompleteBeta(a, b, x)));
            }
    expect(worst < 1e-10, "incomplete beta = binomial tail, a and b 1..12");
    worst = 0;
    for (double a : {0.5, 3.0, 40.0}) for (double b : {0.5, 7.0, 90.0}) for (double p : {0.01, 0.5, 0.99})
        worst = std::max(worst, std::fabs(incompleteBeta(a, b, betaQuantile(a, b, p)) - p));
    expect(worst < 1e-9, "the quantile inverts it");

    // Coverage: true flows, local rates gamma(shape), Poisson counts. The bound may exceed the true share in about alpha of the draws.
    std::mt19937 rng(5);
    for (double shape : {4.0, 20.0})
        for (double depth : {0.3, 1.0, 10.0, 100.0}) {
            draws::gamma_distribution<double> rate(shape, 1 / shape);
            int over = 0;
            const int draws = 20000;
            const double exposure = 8;   // events per copy of the chromosome's depth
            for (int i = 0; i < draws; ++i) {
                const double x = depth, y = 1.0;
                const double n = draws::poisson_distribution<int>(exposure * x * rate(rng))(rng);
                const double m = draws::poisson_distribution<int>(exposure * y * rate(rng))(rng);
                over += shareLowerBound({n, exposure, -1}, {{m, exposure, -1}}, cal(shape)) > x / (x + y);
            }
            char what[160];
            std::snprintf(what, sizeof what, "share bound above the true share in %.2f%% of draws (shape %.0f, %.1fx against 1x)", 100.0 * over / draws, shape, depth);
            expect(over <= 0.02 * draws, what);
        }

    // The tail of the negative binomial against its own sum.
    worst = 0;
    for (double mu : {0.5, 8.0, 90.0}) for (int n : {0, 3, 60}) {
        double sum = 0;
        for (int j = 0; j <= n; ++j)
            sum += std::exp(std::lgamma(j + 7.0) - std::lgamma(7.0) - std::lgamma(j + 1.0) + 7 * std::log(7 / (7 + mu)) + j * std::log(mu / (7 + mu)));
        worst = std::max(worst, std::fabs(sum - allCopiesTail({double(n), mu, -1}, 1, cal(7))));
    }
    expect(worst < 1e-10, "events of all copies: the tail is the negative binomial sum");

    std::vector<Control> controls;
    draws::gamma_distribution<double> rate(6.0, 1 / 6.0);
    for (int i = 0; i < 4000; ++i) {
        const double mu = 2 + i % 30;
        controls.push_back({static_cast<double>(draws::poisson_distribution<int>(0.7 * mu * rate(rng))(rng)), mu});
    }
    const Calibration c = calibrate(controls);
    expect(c.ready && std::fabs(c.rho - 0.7) < 0.03 && c.shape > 4.5 && c.shape < 8, "calibration recovers rate 0.7 and shape 6");
    controls.resize(kMinControls - 1);
    for (double shape : {4.0, 12.0}) {
        draws::gamma_distribution<double> depth(shape, 1 / shape);
        std::vector<std::pair<double, double>> pairs;
        for (int i = 0; i < 4000; ++i) { const double level = 1 + i % 50, second = level * depth(rng); pairs.emplace_back(level * depth(rng), second); }
        const double got = depthShape(pairs);
        expect(got > 0.85 * shape && got < 1.05 * shape, "depth spread: shape " + std::to_string(shape) + " comes back as " + std::to_string(got));
        pairs.resize(40);
        expect(depthShape(pairs) < 1.5 * shape && depthShape(pairs) > 0, "  forty pairs do not make a much narrower law: " + std::to_string(depthShape(pairs)));
        pairs.resize(kMinControls - 1);
        expect(depthShape(pairs) == 0, "  one pair short: not measured");
    }
    expect(depthShape(std::vector<std::pair<double, double>>(100, {30, 30})) == kMaxShape, "equal neighbours: never narrower than the limit");
    expect(!calibrate(controls).ready, "one control short: not ready");
    expect(!calibrate(std::vector<Control>(100, {0, 0.5})).ready, "junctions that expect under one event are no controls");
}

void wholePath() {
    std::printf("whole-path fraction\n");
    // u has c copies: the first x came from X. y of the c go on to Y, in every possible choice. The certificate must equal the
    // smallest share of X-u-Y among the u-Y copies.
    bool exact = true;
    for (int c = 1; c <= 10; ++c)
        for (int x = 1; x <= c; ++x)
            for (int y = 1; y <= c; ++y) {
                int fewest = c;
                for (unsigned set = 0; set < (1u << c); ++set) {
                    if (__builtin_popcount(set) != y) continue;
                    fewest = std::min(fewest, __builtin_popcount(set & ((1u << x) - 1)));
                }
                const double got = wholeAtJunction(double(x) / c, double(y) / c, 1, 1);
                exact = exact && std::fabs(got - double(fewest) / y) < 1e-12;
            }
    expect(exact, "equals the worst case over every pairing of up to 10 copies");
    // X-u-Y-Z: the loss at u is carried to Y's far side.
    const double first = wholeAtJunction(0.9, 0.9, 1, 1);
    const double atY = wholeAtFarEnd(1, 1, 1, first);
    expect(std::fabs(first - 0.8 / 0.9) < 1e-12 && std::fabs(atY - first) < 1e-12, "a loss at one unitig is carried to the far end");
    expect(wholeAtJunction(0.5, 0.5, 1, 1) == 0, "an even split on both sides proves nothing");
    expect(wholeAtJunction(1, 1, 1, 1) == 1 && wholeAtFarEnd(1, 1, 1, 1) == 1, "no loss, no change");
}

void refusals() {
    std::printf("refusals\n");
    const Calibration good = cal(20);
    expect(shareLowerBound({50, 5, -1}, {}, Calibration{}) == 0 && allCopiesTail({50, 5, -1}, 10, Calibration{}) == 0, "no calibration: refused");
    expect(shareLowerBound({0, 5, -1}, {}, good) == 0, "no events: refused");
    expect(shareLowerBound({50, 5, -1}, {{0, 0, -1}}, good) == 0, "a rival nothing can measure: refused");
    expect(shareLowerBound({50, 5, -1}, {{0, 0, 10}}, good) < kMajority, "a rival arm as deep as the pick, out of reach of the pairs: no majority");
    expect(shareLowerBound({50, 5, -1}, {{0, 0, 0.5}}, good) > 0.85, "a rival arm at a twentieth of the depth: majority");
    expect(shareLowerBound({50, 5, -1}, {{50, 5, -1}}, good) < kMajority, "an equal rival: no majority");
    expect(shareLowerBound({2, 5, -1}, {{0, 5, -1}}, good) < kMajority, "two events against zero: zero is not a zero rate");
    expect(shareLowerBound({50, 5, -1}, {{0, 5, -1}}, good) > 0.9, "fifty events against zero: majority");
    expect(allCopiesTail({10, 1, -1}, 100, good) < kAlpha, "a tenth of the events the depth predicts: deficit");
    expect(allCopiesTail({90, 1, -1}, 100, good) > kAlpha, "nine tenths of them: no deficit");
    int fewest = 0;   // the number of events the share bound asks for against a destination nobody saw, at the narrowest law
    while (shareLowerBound({double(fewest), 1, -1}, {{0, 1, -1}}, cal(kMaxShape)) < kMajority) ++fewest;
    expect(fewest >= 6, "the share bound alone asks for " + std::to_string(fewest) + " events: no less than any link bar (2 to 6)");
    Calibration arms = cal(4);
    auto armShare = [](double pick, std::vector<double> rivals, const Calibration& c) {
        std::vector<ArmDepth> r;
        for (const double d : rivals) r.push_back(armDepth(d, c));
        return armDepthShareLowerBound(armDepth(pick, c), r, c);
    };
    expect(armShare(30, {10}, arms) == depthShareLowerBound(30, {10}, arms), "arm depth without its own law: the events' law");
    arms.depthShape = 20;
    expect(armShare(30, {10}, arms) == depthShareLowerBound(30, {10}, cal(20)) && armShare(30, {10}, arms) > kMajority, "arm depth with it: three to one is a majority");
    expect(armShare(30, {28}, arms) < kMajority && armShare(10, {30}, arms) < kMajority, "even arms, or the thinner one: no majority");
    expect(armShare(30, {}, arms) == 1 && armShare(30, {10}, Calibration{}) == 0, "no rival arm: whole; no calibration: refused");
    {   // 100 deep, 90 of it seen going elsewhere: 10 are left, give or take 30
        const ArmDepth left = armDepthLeft(100, {{900, 10, -1}}, cal(20));
        expect(std::fabs(left.mean - 10) < 1e-9 && std::fabs(left.var - (500 + 8100 * (1 / 900.0 + 0.05))) < 1e-6, "what is left of an arm carries the errors of both numbers");
        expect(armDepthShareLowerBound(armDepth(60, cal(20)), {left}, cal(20)) < kMajority, "a noisy near-zero rest does not clear a rival away");
        expect(armDepthShareLowerBound(armDepth(100, cal(20)), {armDepthLeft(100, {{1000, 10, -1}}, cal(20))}, cal(20)) > kMajority, "a rival all of which is seen going elsewhere is none");
        expect(armDepthShareLowerBound(left, {armDepth(5, cal(20))}, cal(20)) < kMajority, "a pick that is mostly elsewhere's is no majority");
        std::vector<Control> even(100, {20, 20}), torn(even);
        for (int i = 0; i < 10; ++i) torn[static_cast<size_t>(i)].n = 2;
        const Calibration few = calibrate(even), many = calibrate(torn);
        expect(few.dropout > 0.04 && few.dropout < 0.05, "no junction of 100 without its reads: the share is not zero but up to 4.5%");
        expect(many.dropout > 0.15 && many.dropout < 0.21, "ten of 100: up to " + std::to_string(many.dropout));
        Calibration strict = cal(20), loose = cal(20);
        loose.dropout = 0.1;
        const ArmDepth part = armDepthLeft(100, {{700, 10, -1}}, strict);
        expect(armDepthShareLowerBound(armDepth(100, strict), {part}, strict) < armDepthShareLowerBound(armDepth(100, loose), {part}, loose), "the rarer the dropouts, the less the depth has to prove alone");
        expect(armDepthShareLowerBound(armDepth(30, strict), {armDepth(10, strict)}, strict) == armDepthShareLowerBound(armDepth(30, loose), {armDepth(10, loose)}, loose), "  only where something was taken off");
        expect(!armDepthLeft(100, {{0, 10, 50}}, cal(20)).difference, "nothing is taken off on the word of the graph alone");
    }
    expect(depthShareLowerBound(40, {35}, good) < kMajority && depthShareLowerBound(40, {4}, good) > kMajority, "parallel arms: the deeper one only when it is clearly the deeper one");
}

// The place where the first pass has no answer: unitig u is shared by molecule M (depth x) and the chromosome (1x), longer than
// a fragment. Left of u are m1 and c1, right m2 and c2. A decision is WRONG when it spells m1-u-c2 or c1-u-m2.
// Each side may be wrong with probability kAlpha, a wrong path needs both sides wrong in opposite directions: at most
// 2 x kAlpha^2 = 2e-4 of the contested junctions. That is the guarantee, not zero; it is approached only near 1x.
void levels() {
    std::printf("a repeat shared with the chromosome, longer than a fragment, 200000 draws per level\n");
    std::mt19937 rng(11);
    const double shape = 8, exposure = 8;
    draws::gamma_distribution<double> rate(shape, 1 / shape);
    const Calibration c = cal(shape);
    for (double x : {0.3, 1.0, 3.0, 10.0, 100.0}) {
        int right = 0, wrong = 0;
        const int draws = 200000;
        for (int i = 0; i < draws; ++i) {
            double n[2][2];   // [side][0 = M, 1 = chromosome]
            for (auto& side : n) {
                side[0] = draws::poisson_distribution<int>(exposure * x * rate(rng))(rng);
                side[1] = draws::poisson_distribution<int>(exposure * rate(rng))(rng);
            }
            int pick[2];
            double share[2];
            bool ok = true;
            for (int s = 0; s < 2; ++s) {
                pick[s] = n[s][0] >= n[s][1] ? 0 : 1;
                const Arm p{n[s][pick[s]], exposure, -1}, r{n[s][1 - pick[s]], exposure, -1};
                share[s] = shareLowerBound(p, {r}, c);
                ok = ok && share[s] >= kMajority && allCopiesTail(p, x + 1, c) >= kAlpha;
            }
            ok = ok && wholeAtJunction(share[0], share[1], 1, 1) >= kMajority;
            if (ok) ++(pick[0] == pick[1] ? right : wrong);
        }
        char what[160];
        std::snprintf(what, sizeof what, "%5.1fx: joined %.2f%%, wrong %d of %d", x, 100.0 * right / draws, wrong, draws);
        expect(wrong <= 2 * kAlpha * kAlpha * draws, what);
        if (x >= 10) expect(wrong == 0, "        none wrong at this level");
        if (x == 1.0) expect(right < 0.001 * draws, "  1x against 1x stays open");
        if (x == 100.0) expect(right > 0.95 * draws, "  100x against 1x is joined");
    }
}

// A1-D-B1 and A2-D-B2, D longer than a fragment. A junction loses 50 to 95 % of its reads with probability `drop`, on each arm
// and side alone. Depths of the arms: gamma draws around their replicon's. Chimeric = A1-D-B2 or A2-D-B1.
// elsewhere > 0: the arms are shared too, this many times their replicon's depth goes to other ends, and what the events show of it
// (dropouts included) is taken off the arm's depth, as armDepth() in resolve.cpp does (the same functions).
// blind: no control has a dropout, the worst case of calibrating only on what the first pass could join.
struct Outcome { double joined = 0, chimeric = 0; };
Outcome dropouts(double drop, double ratio, double level, bool armDepth, int draws, double elsewhere = 0, bool blind = false) {
    std::mt19937 rng(29);
    draws::uniform_real_distribution<double> u(0, 1);
    draws::gamma_distribution<double> local(12, 1 / 12.0), spread(12, 1 / 12.0);
    auto events = [&](double mean, bool canDrop = true) {
        double m = mean * local(rng);
        if (canDrop && u(rng) < drop) m *= 0.05 + 0.45 * u(rng);
        return static_cast<double>(draws::poisson_distribution<int>(std::max(1e-9, m))(rng));
    };
    Outcome out;
    constexpr int kLibraries = 40;
    for (int lib = 0; lib < kLibraries; ++lib) {
        std::vector<Control> controls;
        std::vector<std::pair<double, double>> pairs;
        while (controls.size() < 120) {   // what the first pass could join: the dropouts are among them, the empty ones not
            const double e = 20 * (0.3 + 2.7 * u(rng)), n = events(e, !blind);
            if (n < 2) continue;
            controls.push_back({n, e});
            const double second = spread(rng);
            pairs.emplace_back(spread(rng), second);
        }
        Calibration c = calibrate(controls);
        c.depthShape = depthShape(pairs);
        for (int i = 0; i < draws / kLibraries; ++i) {
            const double d[2] = {level * ratio, level};
            int pick[2];
            double share[2];
            bool ok = true;
            for (int s = 0; s < 2; ++s) {
                const double n[2] = {events(d[0]), events(d[1])}, whole[2] = {(1 + elsewhere) * d[0] * spread(rng), (1 + elsewhere) * d[1] * spread(rng)};
                std::vector<Arm> away[2];
                for (int a = 0; elsewhere > 0 && a < 2; ++a) away[a].push_back({events(elsewhere * d[a]), 1, elsewhere * d[a] * spread(rng)});
                pick[s] = n[1] > n[0];
                const Arm p{n[pick[s]], 1, whole[pick[s]]}, r{n[1 - pick[s]], 1, whole[1 - pick[s]]}, unseen{0, 1, -1};
                share[s] = shareLowerBound(p, {r}, c);
                if (armDepth) share[s] = std::min(share[s], armDepthShareLowerBound(armDepthLeft(whole[pick[s]], away[pick[s]], c), {armDepthLeft(whole[1 - pick[s]], away[1 - pick[s]], c)}, c));
                ok = ok && share[s] >= kMajority && shareLowerBound(p, {r, unseen}, c) >= kMajority && allCopiesTail(p, d[0] + d[1], c) >= kAlpha;
            }
            if (ok && wholeAtJunction(share[0], share[1], 1, 1) >= kMajority) ++(pick[0] == pick[1] ? out.joined : out.chimeric);
        }
    }
    out.joined /= draws;
    out.chimeric /= draws;
    return out;
}
void dropoutWorlds() {
    std::printf("two replicons share a unitig longer than a fragment, junctions with coverage dropouts\n");
    const int draws = 40000;
    double before = 0, worst = 0;
    for (double level : {60.0})   // events at a junction of the thinner replicon; at 6 the failure is ten times rarer (checked once with 100,000 draws)
        for (double drop : {0.03, 0.087, 0.15})
            for (double ratio : {1.0, 1.5, 2.5, 10.0}) {
                const Outcome old = dropouts(drop, ratio, level, false, draws), now = dropouts(drop, ratio, level, true, draws);
                char what[200];
                std::snprintf(what, sizeof what, "%4.0fx, %4.1f%% dropouts, %4.1f:1: chimeric %.3f%% -> %.3f%%, joined %.2f%% -> %.2f%%", level, 100 * drop, ratio, 100 * old.chimeric, 100 * now.chimeric, 100 * old.joined, 100 * now.joined);
                expect(now.chimeric <= 2 * kAlpha * kAlpha, what);
                before = std::max(before, old.chimeric);
                worst = std::max(worst, now.chimeric);
                if (level == 60.0 && ratio == 10.0 && drop < 0.1) expect(now.joined > 0.6, "  ten to one is still joined");
            }
    expect(before > 5e-4, "the world does show the failure without the arms' depth");
    for (double elsewhere : {0.3, 1.0, 3.0})
        for (double drop : {0.03, 0.15})
            for (double ratio : {1.0, 2.5, 10.0}) {
                const Outcome now = dropouts(drop, ratio, 60, true, draws, elsewhere);
                char what[200];
                std::snprintf(what, sizeof what, "arms with %.1fx of their depth elsewhere, %4.1f%% dropouts, %4.1f:1: chimeric %.4f%%, joined %.2f%%", elsewhere, 100 * drop, ratio, 100 * now.chimeric, 100 * now.joined);
                expect(now.chimeric <= 2 * kAlpha * kAlpha, what);
            }
    for (double elsewhere : {0.0, 1.0})
        for (double ratio : {1.0, 2.5}) {
            const Outcome now = dropouts(0.3, ratio, 60, true, draws, elsewhere, true);
            char what[200];
            std::snprintf(what, sizeof what, "30%% dropouts the calibration never saw, %.1fx elsewhere, %4.1f:1: chimeric %.4f%%, joined %.2f%%", elsewhere, ratio, 100 * now.chimeric, 100 * now.joined);
            expect(now.chimeric <= 2 * kAlpha * kAlpha, what);
        }
}

// ---- the resolver ------------------------------------------------------------------------------

constexpr int kK = 31;
struct Molecule { std::vector<std::string> parts; double depth; };   // circular: unique, repeat, unique, repeat, ...
struct World {
    std::map<std::string, std::string> seq;   // part name -> bases
    std::vector<Molecule> molecules;
    std::set<std::pair<std::string, std::string>> cut;   // links the graph has lost
    std::set<std::pair<std::string, std::string>> thin;  // junctions where 85 % of the fragments are missing
    std::set<std::pair<std::string, std::string>> empty; // junctions where all of them are
    std::set<std::pair<std::string, std::string>> single;  // ... but one
};
std::string spell(const World& w, const Molecule& m) {
    std::string s;
    for (const std::string& p : m.parts) s += w.seq.at(p);
    return s;
}

World makeWorld(double plasmidDepth, int chromosomeRepeats, bool secondPlasmid) {
    World w;
    unsigned seed = 100;
    auto part = [&](const std::string& name, size_t len) { if (!w.seq.count(name)) w.seq[name] = dna(len, seed++); return name; };
    Molecule chr{{}, 1.0};
    for (int copy = 0; copy < 2; ++copy)
        for (int i = 0; i < chromosomeRepeats; ++i) {
            chr.parts.push_back(part("U" + std::to_string(copy) + "_" + std::to_string(i), 1500));
            chr.parts.push_back(part("R" + std::to_string(i), 150));
        }
    chr.parts.push_back(part("UL", 1500));
    chr.parts.push_back(part("L", 1500));       // shared with the plasmid, longer than a fragment
    Molecule p{{}, plasmidDepth};
    for (const char* name : {"P0", "S", "P1", "T", "P2", "S", "P3", "T", "P4", "L", "P5", "D", "P6", "D"})   // D: two copies, longer than a fragment
        p.parts.push_back(part(name, name[0] == 'P' ? 1200 : name[0] == 'L' || name[0] == 'D' ? 1500 : 150));
    w.molecules = {chr, p};
    if (secondPlasmid) {   // the same depth, and both hold E, longer than a fragment
        w.molecules[1].parts.push_back(part("P7", 1200));
        w.molecules[1].parts.push_back(part("E", 1500));
        Molecule q{{}, plasmidDepth};
        for (const char* name : {"Q0", "E", "Q1", "F"}) q.parts.push_back(part(name, name[0] == 'Q' ? 1200 : 150));
        w.molecules.push_back(q);
    }
    return w;
}

// X (longer than a fragment) stands 16 times in G-X-P<i> and 4 times in H-X-J. G is four times deeper than its only rival
// left of X, J four times deeper than each of its 16 rivals right of X: every pairwise ratio test takes both, and G-X-J is
// nowhere. J holds a fifth of the copies.
World manyPartners() {
    World w = makeWorld(1.0, 20, false);
    w.molecules.resize(1);
    unsigned seed = 900;
    auto part = [&](const std::string& name, size_t len) { if (!w.seq.count(name)) w.seq[name] = dna(len, seed++); return name; };
    Molecule m{{}, 2.0};
    for (int i = 0; i < 16; ++i) for (const std::string& name : {std::string("G"), std::string("X"), "P" + std::to_string(10 + i)}) m.parts.push_back(part(name, 1500));
    for (int i = 0; i < 4; ++i) for (const std::string& name : {std::string("H"), std::string("X"), std::string("J"), "Q" + std::to_string(10 + i)}) m.parts.push_back(part(name, 1500));
    w.molecules.push_back(m);
    return w;
}
// The unitig shared by the 10x plasmid and the chromosome has lost its link to the plasmid on the left: the chromosome's end
// is the only neighbour there, with a tenth of the events the depth of the shared unitig predicts.
World lostLink() {
    World w = makeWorld(10.0, 20, false);
    w.cut.insert({"P4", "L"});
    return w;
}

// Two plasmids of the same depth share E, longer than a fragment: P7-E-P0 and Q0-E-Q1. One has a coverage dropout left of E, the
// other right of it: the events show a clear majority Q0-E on one side and E-P0 on the other.
World oppositeDropouts() {
    World w = makeWorld(10.0, 20, true);
    w.thin = {{"P7", "E"}, {"E", "Q1"}};
    return w;
}

// E again, 10x from one plasmid and 0.5x from the other: P7-E-P0 and Q0-E-Q1. Left of E the graph is open on both, and one
// fragment of Q0 is left there; right of E the majority goes on to P0. TESSERACT_SCAFFOLD_ODDS sees one clear partner for
// the open end, and Q0-E-P0 is nowhere.
World openSharedEnd() {
    World w = makeWorld(10.0, 40, true);
    w.molecules[1].parts = {"P0", "S", "P1", "T", "P7", "E"};   // without repeats: their open junctions look like false links
    w.molecules[2].depth = 0.5;
    w.cut = {{"P7", "E"}, {"Q0", "E"}};
    w.empty = {{"P7", "E"}, {"Q0", "E"}};
    w.single = {{"Q0", "E"}};
    return w;
}

// V holds 1.55x: 1.4x of it goes on to W, 0.15x elsewhere. The depth test calls V single copy; W (1.7x) is a deep anchor.
World leakyFirstPass() {
    World w = makeWorld(1.0, 20, false);
    w.molecules.resize(1);
    unsigned seed = 1500;
    auto part = [&](const std::string& name) { if (!w.seq.count(name)) w.seq[name] = dna(1500, seed++); return name; };
    w.molecules.push_back({{part("P20"), part("V"), part("W"), part("P21")}, 1.4});
    w.molecules.push_back({{part("P30"), part("W"), part("P21")}, 0.3});
    w.molecules.push_back({{part("P20"), part("V"), part("P41")}, 0.15});
    return w;
}

struct Result { std::vector<std::string> seqs; std::string log; };
Result run(const World& w, const char* flag, const char* odds = nullptr) {
    setFlag("TESSERACT_DEEP_PASS", flag);
    setFlag("TESSERACT_SCAFFOLD_ODDS", odds);
    const size_t ov = kK - 1;
    const double theta = 30;   // k-mer depth of the chromosome
    ts::UnitigGraph g;
    g.setK(kK);
    std::map<std::string, uint32_t> id;
    std::vector<Pair> pairs;
    std::mt19937 rng(77);
    auto isUnique = [](const std::string& p) { return p[0] == 'U' || p[0] == 'P' || p[0] == 'Q'; };
    for (const Molecule& m : w.molecules)
        for (size_t i = 0; i < m.parts.size(); ++i) {
            const std::string& name = m.parts[i];
            if (!id.count(name)) {
                id[name] = static_cast<uint32_t>(g.nodes.size());
                const std::string& before = w.seq.at(m.parts[(i + m.parts.size() - 1) % m.parts.size()]);
                const std::string& after = w.seq.at(m.parts[(i + 1) % m.parts.size()]);
                ts::Unitig u;
                u.seq = isUnique(name) ? before.substr(before.size() - ov) + w.seq.at(name) + after.substr(0, ov) : w.seq.at(name);
                g.nodes.push_back(u);
            }
            g.nodes[id[name]].coverage += theta * m.depth;
        }
    for (const Molecule& m : w.molecules) {
        for (size_t i = 0; i < m.parts.size(); ++i) {
            if (w.cut.count({m.parts[i], m.parts[(i + 1) % m.parts.size()]})) continue;
            const uint32_t a = id[m.parts[i]], b = id[m.parts[(i + 1) % m.parts.size()]];
            auto& out = g.nodes[a].ends[1];
            if (std::find(out.begin(), out.end(), ts::Link{b, 0}) != out.end()) continue;
            out.push_back({b, 0});
            g.nodes[b].ends[0].push_back({a, 1});
        }
        const std::string s = spell(w, m), twice = s + s;
        const size_t len = 100;
        const double fragments = theta * m.depth * static_cast<double>(s.size()) / (2.0 * (len - kK + 1));
        draws::normal_distribution<double> size(400, 50);
        std::vector<size_t> dropout, none;   // on the doubled circle
        size_t at = 0;
        for (size_t i = 0; i < m.parts.size(); ++i) {
            at += w.seq.at(m.parts[i]).size();
            if (w.thin.count({m.parts[i], m.parts[(i + 1) % m.parts.size()]})) { dropout.push_back(at); dropout.push_back(at + s.size()); }
            if (w.empty.count({m.parts[i], m.parts[(i + 1) % m.parts.size()]})) { none.push_back(at); none.push_back(at + s.size()); }
        }
        for (size_t i = 0; i < static_cast<size_t>(fragments); ++i) {
            const size_t frag = static_cast<size_t>(std::min(600.0, std::max(150.0, size(rng))));
            const size_t from = rng() % s.size();
            const bool lost = std::any_of(dropout.begin(), dropout.end(), [&](size_t j) { return from < j && j < from + frag; });
            if (lost && rng() % 100 < 85) continue;
            if (std::any_of(none.begin(), none.end(), [&](size_t j) { return from < j && j < from + frag; })) continue;
            const std::string f = twice.substr(from, frag);
            if (rng() % 2) pairs.push_back({f.substr(0, len), rc(f.substr(frag - len))});
            else pairs.push_back({rc(f.substr(frag - len)), f.substr(0, len)});
        }
    }
    for (const auto& j : w.single) {
        const std::string s = w.seq.at(j.first) + w.seq.at(j.second);
        const std::string f = s.substr(w.seq.at(j.first).size() - 200, 400);
        pairs.push_back({f.substr(0, 100), rc(f.substr(300))});
    }
    const ts::SequenceStore reads = store(pairs, "flow");
    StderrCapture cap;
    cap.start();
    ts::PairedResolver r(g, reads, 2, 2, 3.0, 0.10);
    r.setScaffolding(true);
    r.buildSupport();
    Result out;
    std::vector<double> covs;
    r.resolve(out.seqs, covs);
    out.log = cap.stop();
    setFlag("TESSERACT_DEEP_PASS", nullptr);
    setFlag("TESSERACT_SCAFFOLD_ODDS", nullptr);
    return out;
}
// Contigs that are no piece of any molecule.
int wrongContigs(const World& w, const Result& r) {
    std::vector<std::string> truth;
    for (const Molecule& m : w.molecules) { const std::string s = spell(w, m); truth.push_back(s + s); }
    int wrong = 0;
    for (const std::string& s : r.seqs) {
        bool found = false;
        for (const std::string& t : truth) found = found || t.find(s) != std::string::npos || t.find(rc(s)) != std::string::npos;
        wrong += !found;
    }
    return wrong;
}
int contigsWith(const World& w, const Result& r, char kind) {   // contigs that hold a unique part of that kind
    int count = 0;
    for (const std::string& s : r.seqs) {
        bool here = false;
        for (const auto& kv : w.seq)
            if (kv.first[0] == kind) here = here || s.find(kv.second) != std::string::npos || rc(s).find(kv.second) != std::string::npos;
        count += here;
    }
    return count;
}

void resolver() {
    std::printf("the resolver: chromosome with 40 repeat copies, plasmid(s) at four levels\n");
    for (double depth : {0.3, 1.0, 10.0, 100.0})
        for (bool second : {false, true}) {
            if (depth == 100.0 && second) continue;   // same rules, slow
            const World w = makeWorld(depth, 20, second);
            const Result off = run(w, nullptr), zero = run(w, "0"), audit = run(w, "2"), on = run(w, "1");
            char tag[64];
            std::snprintf(tag, sizeof tag, "%.1fx%s: ", depth, second ? ", two plasmids" : "");
            const std::string t(tag);
            expect(off.seqs == zero.seqs && lines(zero.log, "[deep").empty(), t + "flag 0 = no flag, no line in the log");
            expect(off.seqs == audit.seqs && !lines(audit.log, "[deep").empty(), t + "audit: same contigs, decisions logged");
            const int before = contigsWith(w, off, 'P'), after = contigsWith(w, on, 'P');
            expect(wrongContigs(w, on) <= wrongContigs(w, off), t + "no new wrong contig (" + std::to_string(wrongContigs(w, off)) + " -> " + std::to_string(wrongContigs(w, on)) + ")");
            expect(contigsWith(w, on, 'U') == contigsWith(w, off, 'U'), t + "the chromosome's contigs stay");
            if (depth <= 1.0) expect(on.seqs == off.seqs, t + "nothing deep to join: same contigs");
            // Half of the breaks go or more: without armDepth()'s subtraction two copies that cross in a short repeat block each other.
            else expect(2 * (after - (second ? 2 : 1)) <= before - (second ? 2 : 1), t + "plasmid contigs " + std::to_string(before) + " -> " + std::to_string(after));
            if (std::getenv("V3R_DUMP_LOG")) for (const std::string& l : lines(on.log, "[deep")) std::printf("    %s\n", l.c_str());
        }
    for (const bool many : {true, false}) {
        const World w = many ? manyPartners() : lostLink();
        const Result off = run(w, nullptr), on = run(w, "1");
        const int before = wrongContigs(w, off), after = wrongContigs(w, on);
        expect(on.log.find("[deep-result]") != std::string::npos && after <= before,
               std::string(many ? "4:1 against every rival, a fifth of the copies" : "the plasmid's link lost, only the chromosome's end left") +
                   ": no wrong contig (" + std::to_string(before) + " -> " + std::to_string(after) + ")");
        if (std::getenv("V3R_DUMP_LOG")) for (const std::string& l : lines(on.log, "[deep")) std::printf("    %s\n", l.c_str());
    }
    {
        const World w = oppositeDropouts();
        const Result off = run(w, nullptr), on = run(w, "1");
        expect(wrongContigs(w, on) <= wrongContigs(w, off), "equal plasmids, opposite dropouts beside the shared unitig: no wrong contig (" + std::to_string(wrongContigs(w, off)) + " -> " + std::to_string(wrongContigs(w, on)) + ")");
        if (std::getenv("V3R_DUMP_LOG")) for (const std::string& l : lines(on.log, "[deep")) std::printf("    %s\n", l.c_str());
        const World ten = makeWorld(10.0, 20, false);   // L is shared with the chromosome, whose ends stay beside it
        const Result r = run(ten, "1");
        expect(!lines(r.log, "[deep-shared]").empty() && lines(r.log, "[deep-shared]")[0].find("alsoNextTo=") != std::string::npos, "a shared unitig written into the deeper contig is named, with its other neighbours");
    }
    {
        const World w = openSharedEnd();
        const Result both = run(w, "1", "1"), alone = run(w, nullptr, "1");
        auto holds = [&](const std::string& s, const char* part) {
            const std::string core = w.seq.at(part).substr(200, 800);
            return s.find(core) != std::string::npos || rc(s).find(core) != std::string::npos;
        };
        int chimeric = 0, through = 0;
        for (const std::string& s : both.seqs) { chimeric += holds(s, "Q0") && holds(s, "P0"); through += holds(s, "E") && holds(s, "P0"); }
        for (const std::string& s : alone.seqs) chimeric += holds(s, "Q0") && holds(s, "P0");
        if (std::getenv("V3R_DUMP_LOG")) for (const char* tag : {"[deep", "[scaf-odds"}) for (const std::string& l : lines(both.log, tag)) std::printf("    %s\n", l.c_str());
        expect(through == 1 && chimeric == 0 && both.log.find("verdict=shared_end") != std::string::npos,
               "with the scaffold odds: the open end of a shared unitig is not joined (" + std::to_string(through) + " deep join, " + std::to_string(chimeric) + " chimeric)");
    }
    {
        const World w = leakyFirstPass();
        const Result off = run(w, nullptr), on = run(w, "1");
        int looked = 0, whole = 0;
        for (const char* kind : {"[deep-join]", "[deep-refuse]"})
            for (const std::string& l : lines(on.log, kind)) {
                double v[2]; int r[2];
                if (std::sscanf(l.c_str() + l.find("visible="), "visible=%lf/%lf", v, v + 1) != 2 || std::sscanf(l.c_str() + l.find("rivals="), "rivals=%d/%d", r, r + 1) != 2) continue;
                for (int s = 0; s < 2; ++s) if (r[s] > 1) { ++looked; whole += v[s] >= 0.999; }
            }
        if (std::getenv("V3R_DUMP_LOG")) for (const std::string& l : lines(on.log, "[deep")) std::printf("    %s\n", l.c_str());
        expect(looked > 0 && whole == 0 && wrongContigs(w, on) <= wrongContigs(w, off), "a first-pass unitig with two ways on is not taken as whole: " + std::to_string(looked) + " ends, " + std::to_string(whole) + " taken as whole");
    }
    const World small = makeWorld(10.0, 5, false);
    const Result off = run(small, nullptr), on = run(small, "1");
    expect(on.seqs == off.seqs && on.log.find("reason=too_few_control_junctions") != std::string::npos, "10 control junctions: the pass does not run");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    exactMath();
    wholePath();
    refusals();
    levels();
    dropoutWorlds();
    resolver();
    return finish("test_flow_cert");
}
