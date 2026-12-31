// TESSERACT_SCAFFOLD_ODDS: scaffold joins on calibrated odds (src/join_odds.{h,cpp}, src/resolve_odds.cpp).
//
// Pure part: Poisson limit against its definition; the likelihood ratio against an independent evaluation
// (closed-form thinning integral, explicit double loop); refusals; a simulated library at 0.3x to 100x.
// Resolver part: one and two crossing pairs join with the flag, not without; audit and 0 change nothing;
// TESSERACT_SCAFFOLD_CLASSES: rates of false links and fits of the reads by depth, against made-up classes; a pair whose
// reads fit as badly as those of false pairs is refused, the same pair with clean reads joins; 0 changes nothing.
// TESSERACT_SCAFFOLD_PRICE: the bar.
// TESSERACT_ODDS_RIVAL_SUM: a join by 60 links is refused when 40 lead to a rival at either end;
// MUST REFUSE a rival end, a rival inside a chain, a graph continuation, a ring, both sides of a short chain.
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <random>

#include "rule_count.h"
#include "steady_draws.h"
#include "join_odds.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;
namespace jo = ts::joinodds;

namespace {

std::vector<uint64_t> bell(double mean, double sd, int top) {
    std::vector<uint64_t> h(static_cast<size_t>(top) + 1);
    for (int f = 0; f <= top; ++f) h[static_cast<size_t>(f)] = static_cast<uint64_t>(1e6 / sd * std::exp(-0.5 * std::pow((f - mean) / sd, 2)));
    return h;
}

// The same quantity, written independently: the integral in closed form, n! / L^(n+1) * P(Poisson(L) > n).
double slowRatio(const jo::Evidence& e, const jo::Calibration& c) {
    const double n = static_cast<double>(e.spans.size());
    double sum = 0;
    int gaps = 0;
    for (int g = e.minGap; g <= c.maxFragment; ++g, ++gaps) {
        double p = 1;
        for (int s : e.spans) p *= s + g >= 0 && s + g <= c.maxFragment ? c.pdf[static_cast<size_t>(s + g)] : 0;
        double li = 0, lj = 0;
        for (int side = 0; side < 2; ++side)
            for (int x : side ? e.reachJ : e.reachI)
                for (int f = std::max(0, x + g + e.minAnchor); f <= c.maxFragment; ++f) (side ? lj : li) += c.pdf[static_cast<size_t>(f)];
        const double L = std::max(li, lj);
        double integral = 1.0 / (n + 1);
        if (L > 1e-3) {
            double below = 0;
            for (int i = 0; i <= n; ++i) below += std::exp(i * std::log(L) - L - std::lgamma(i + 1.0));
            integral = std::exp(std::lgamma(n + 1) - (n + 1) * std::log(L)) * (1 - below);
        }
        sum += p * integral;
    }
    const double reads = static_cast<double>(std::max(e.reachI.size(), e.reachJ.size()));
    const double first = c.falseRate * reads / c.maxFragment;
    return sum / gaps / (first * std::pow(std::max(first, c.pileUp / c.maxFragment), n - 1));
}

void pureTests() {
    expect(std::fabs(jo::poissonUpper(0) - 2.995732) < 1e-5, "Poisson limit for 0 events is 3.0, not 0");
    for (double n : {1.0, 3.0, 20.0, 400.0}) {
        const double m = jo::poissonUpper(n);
        double cdf = 0;
        for (double i = 0; i <= n; ++i) cdf += std::exp(i * std::log(m) - m - std::lgamma(i + 1));
        expect(std::fabs(cdf - 0.05) < 1e-6, "Poisson limit: P(X <= n) = 0.05 at the limit");
    }
    const auto h = bell(320, 80, 700);
    const jo::Calibration c = jo::calibrate(h, 10, 640, 40, 44, 8, 1e12);
    double total = 0;
    for (double p : c.pdf) total += p;
    expect(c.usable && std::fabs(total - 1) < 1e-9 && std::fabs(c.tail[0] - 1) < 1e-9, "calibration: a proper length distribution");
    expect(c.falseRate > 40 / 1e12 && c.pileUp > 0.1, "calibration: rates are upper limits");
    expect(jo::calibrate(h, 10, 640, 0, 0, 0, 1e12).falseRate > 2.9e-12 && jo::calibrate(h, 10, 640, 0, 0, 0, 1e12).pileUp == 1,
           "calibration: no false pair seen is not a zero rate");

    std::mt19937 rng(5);
    for (int t = 0; t < 40; ++t) {
        jo::Evidence e;
        e.minGap = -30;
        e.minAnchor = 25;
        const int n = 1 + t % 4, depth = 1 + (t * 7) % 60;
        for (int i = 0; i < n; ++i) e.spans.push_back(150 + static_cast<int>(rng() % 150));
        for (int i = 0; i < depth; ++i) { e.reachI.push_back(1 + static_cast<int>(rng() % 640)); if (i % 2) e.reachJ.push_back(1 + static_cast<int>(rng() % 640)); }
        const double a = jo::likelihoodRatio(e, c), b = slowRatio(e, c);
        expect(b > 0 && std::fabs(a / b - 1) < 0.02, "likelihood ratio equals the independent evaluation: " + std::to_string(a / b));
    }

    // Matchings of up to eight ends, with the weight of every partner: the odds never exceed the exact ones.
    bool below = true, same = true;
    for (int t = 0; t < 300; ++t) {
        const int n = 8;
        const double ends = 40;
        double w[8][8] = {};
        for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) w[i][j] = w[j][i] = rng() % 3 ? 0 : std::exp((rng() % 1000) / 100.0 - 2);
        w[0][1] = w[1][0] = std::exp((rng() % 1000) / 100.0 + 2);
        double ri = 0, rj = 0, with = 0, without = 0;
        for (int j = 2; j < n; ++j) { ri += w[0][j]; rj += w[1][j]; }
        const std::function<void(unsigned, double, bool)> walk = [&](unsigned used, double weight, bool joined) {
            int i = 0;
            while (i < n && (used >> i & 1u)) ++i;
            if (i == n) { (joined ? with : without) += weight; return; }
            walk(used | 1u << i, weight, joined);
            for (int j = i + 1; j < n; ++j)
                if (!(used >> j & 1u) && w[i][j] > 0) walk(used | 1u << i | 1u << j, weight * w[i][j] / ends, joined || (i == 0 && j == 1));
        };
        walk(0, 1, false);
        const double odds = jo::posteriorOdds(w[0][1], ri, rj, ends);
        below &= odds <= with / without * (1 + 1e-9);
        if (ri == 0 && rj == 0) same &= std::fabs(odds - with / without) < 1e-6 * odds;
    }
    expect(below && same, "odds are a lower limit of the enumerated ones, and exact without rivals");
    // two ends with one rival each: exact, and far below the sum of the rivals
    expect(std::fabs(jo::posteriorOdds(18500 * 180.0, 90 * 180.0, 90 * 180.0, 180) - 18500 / 91.0 / 91.0) < 1e-6, "rivals at both ends multiply");
    expect(!jo::accept(jo::posteriorOdds(5000 * 180.0, 20 * 180.0, 20 * 180.0, 180)), "MUST REFUSE 5000 against 20 at each end (odds 11, not 122)");

    {   // an overlap, given the join
        jo::Evidence g;
        g.minGap = -76;
        g.minAnchor = 25;
        for (int x = 10; x < 640; x += 10) { g.reachI.push_back(x); g.reachJ.push_back(x); }
        const std::string left = dna(76, 41), right = dna(76, 42);
        g.spans = {330};
        const std::string shared = dna(18, 43);
        const int met = jo::provenOverlap(g, c, left + shared, shared + right, 1e-3);
        expect(met == 18, "a shared end of 18 bases is an overlap");
        expect(jo::provenOverlap(g, c, left + "ACG", "ACG" + right, 1e-3) == 0, "three shared bases are not proven: nothing is cut");
        expect(jo::provenOverlap(g, c, left + shared, shared + right, 0.5) == 0, "where unrelated ends often overlap nothing is cut");
        const double rate = jo::overlapRate({left, right, dna(76, 44), dna(76, 45)}, {});
        expect(std::fabs(rate - 2.9957 / 6) < 1e-3, "no overlap among six pairs: 3 in 6, not zero");
        expect(jo::overlapRate({left + shared, rc(shared + right), dna(76, 44), dna(76, 45)}, {}) > 4.7 / 6 && jo::overlapRate({}, {}) == 1, "an overlap is counted; no ends, no rate");
        expect(jo::overlapRate({left + shared, rc(shared + right), dna(76, 44), dna(76, 45)}, {{0, 1}}) < 3.1 / 5, "but not between ends that may be neighbours");
        std::string at;
        for (int i = 0; i < 38; ++i) at += "AT";
        expect(jo::provenOverlap(g, c, at, at, 1e-3) == 0, "a simple repeat fits at many lengths: nothing is cut");
        g.spans = {40};
        expect(jo::provenOverlap(g, c, left + shared, shared + right, 1e-3) == 0, "a pair that needs a real gap refutes the overlap");
        expect(jo::provenOverlap(g, jo::Calibration(), left + shared, shared + right, 1e-3) == 0, "no calibration, nothing is cut");
    }

    // refusals
    jo::Evidence one;
    one.spans = {200};
    one.minGap = -30;
    one.minAnchor = 25;
    for (int x = 10; x < 640; x += 20) { one.reachI.push_back(x); one.reachJ.push_back(x); }
    const double r1 = jo::likelihoodRatio(one, c);
    expect(jo::accept(jo::posteriorOdds(r1, 0, 0, 300)), "one pair at a quiet pair of ends is accepted");
    expect(!jo::accept(jo::posteriorOdds(r1, r1, 0, 300)), "MUST REFUSE one pair when a rival place has one too");
    expect(!jo::accept(jo::posteriorOdds(r1, 0, 0, r1)), "MUST REFUSE one pair among very many ends");
    expect(jo::likelihoodRatio(one, jo::Calibration()) == 0 && !jo::calibrate({}, 10, 640, 0, 0, 0, 1e12).usable &&
               !jo::calibrate(h, 10, 640, 5, 5, 0, 0).usable && !jo::calibrate(bell(320, 80, 700), 10, 5, 5, 5, 0, 1e9).usable,
           "no calibration data: no ratio, nothing is joined");
    jo::Evidence none = one;
    none.spans.clear();
    expect(jo::likelihoodRatio(none, c) == 0 && !jo::accept(jo::posteriorOdds(0, 0, 0, 10)), "MUST REFUSE without a link");
    jo::Evidence far = one;
    far.spans = {700};
    expect(jo::likelihoodRatio(far, c) == 0, "MUST REFUSE a pair longer than any fragment");
    jo::Evidence split = one;
    split.spans = {30, 660};
    expect(!jo::accept(jo::posteriorOdds(jo::likelihoodRatio(split, c), 0, 0, 300)), "MUST REFUSE two pairs that fit no common gap");
    const jo::Calibration dirty = jo::calibrate(h, 10, 640, 400000, 440000, 80000, 1e12);
    expect(!jo::accept(jo::posteriorOdds(jo::likelihoodRatio(one, dirty), 0, 0, 300)), "MUST REFUSE one pair in a library full of false pairs");
    jo::Evidence two = one;
    two.spans = {200, 230};
    const jo::Calibration piled = jo::calibrate(h, 10, 640, 40, 400, 400, 1e12);
    expect(jo::likelihoodRatio(two, c) > r1 && jo::likelihoodRatio(two, piled) < jo::likelihoodRatio(two, c),
           "a second pair helps, and less where false pairs come in piles");
}

// A replicon at `depth` in a library: 100 ends, half of them with a neighbour across a dropout that lets a
// share t of the fragments through. False pairs strike every pair of reads alike. Wrong = joined, not neighbours.
void levelTests() {
    std::printf("level      right joins   wrong joins   of neighbours\n");
    std::mt19937_64 rng(11);
    const int W = 640;
    const auto h = bell(320, 80, 700);
    draws::normal_distribution<double> length(320, 80);
    draws::uniform_real_distribution<double> U(0, 1);
    for (const double depth : {0.3, 1.0, 10.0, 100.0}) {
        // The rest of the library is a 5 Mb chromosome at 60x; a chimeric mate falls on 1 read in 5000.
        const double readsAll = 5e6 * 60 / 150, falseRate = 2.0 / (5000.0 * readsAll);
        const double deep = 0.45 * readsAll * readsAll;
        long right = 0, wrong = 0, real = 0;
        for (int rep = 0; rep < 12; ++rep) {
            const long long decoys = draws::poisson_distribution<long long>(falseRate * deep)(rng);
            const jo::Calibration c = jo::calibrate(h, 10, W, decoys, decoys, decoys / 50, deep);
            const int P = 100;
            std::vector<std::vector<int>> reach(P);
            for (auto& v : reach) {
                const int n = draws::poisson_distribution<int>(depth * W / 300.0)(rng);
                for (int i = 0; i < n; ++i) v.push_back(1 + static_cast<int>(U(rng) * W));
            }
            std::map<std::pair<int, int>, std::vector<int>> links;
            for (int i = 0; i < P / 2; i += 2) {   // neighbours: 0-1, 2-3, ... of the first half
                ++real;
                const double t = U(rng), gap = -20 + 200 * U(rng);
                for (int x : reach[static_cast<size_t>(i)]) {
                    const double y = length(rng) - x - gap;
                    if (y >= 25 && U(rng) < t) links[{i, i + 1}].push_back(x + static_cast<int>(y));
                }
            }
            for (int i = 0; i < P; ++i)
                for (int j = i + 1; j < P; ++j) {
                    const double mu = falseRate * static_cast<double>(reach[static_cast<size_t>(i)].size() * reach[static_cast<size_t>(j)].size());
                    const int n = mu > 0 ? draws::poisson_distribution<int>(mu)(rng) : 0;
                    for (int q = 0; q < n; ++q) links[{i, j}].push_back(2 + static_cast<int>(U(rng) * W));
                }
            std::vector<double> total(P, 0.0), ratio;
            for (const auto& kv : links) {
                jo::Evidence e;
                e.spans = kv.second;
                e.reachI = reach[static_cast<size_t>(kv.first.first)];
                e.reachJ = reach[static_cast<size_t>(kv.first.second)];
                e.minGap = -126;
                e.minAnchor = 25;
                ratio.push_back(jo::likelihoodRatio(e, c));
                total[static_cast<size_t>(kv.first.first)] += ratio.back();
                total[static_cast<size_t>(kv.first.second)] += ratio.back();
            }
            size_t at = 0;
            for (const auto& kv : links) {
                const double r = ratio[at++];
                const double ri = std::max(0.0, total[static_cast<size_t>(kv.first.first)] - r), rj = std::max(0.0, total[static_cast<size_t>(kv.first.second)] - r);
                if (!jo::accept(jo::posteriorOdds(r, ri, rj, 300))) continue;
                const bool ok = kv.first.first % 2 == 0 && kv.first.second == kv.first.first + 1 && kv.first.first < P / 2;
                ++(ok ? right : wrong);
            }
        }
        std::printf("%5.1fx %12ld %13ld %12ld\n", depth, right, wrong, real);
        expect(wrong * 100 <= right || (right == 0 && wrong == 0), "at most one wrong join per hundred right ones");
        if (depth >= 10) expect(right * 2 > real, "from 10x most neighbours across a dropout are joined");
    }
}

// ---- by class ----

void classTests() {
    bool rises = true;
    for (double x = 0.01; x < 1e6; x *= 1.07) rises &= jo::depthClass(x) <= jo::depthClass(x * 1.07) && jo::depthClass(x) >= 0 && jo::depthClass(x) < jo::kDepthClasses;
    for (int q = 1; q < jo::kDepthClasses; ++q) rises &= jo::depthClass(jo::depthOfClass(q) * 1.001) == q && jo::depthClass(jo::depthOfClass(q) * 0.999) == q - 1;
    expect(rises && jo::depthClass(0) == 0 && jo::depthClass(-1) == 0, "classes of depth: in order, none missing, each begins where it says");
    expect(jo::fitClass(0) == 0 && jo::fitClass(3) == 3 && jo::fitClass(5) == 4 && jo::fitClass(6) == 5 && jo::fitClass(19) == 6 && jo::fitClass(300) == jo::kFits - 1, "classes of fit");

    std::mt19937_64 rng(3);
    draws::uniform_real_distribution<double> U(0, 1);
    {   // the chances at the ends against every pair written out
        std::vector<std::vector<int>> reads(3);
        std::vector<std::vector<double>> at(jo::kDepthClasses, std::vector<double>(101, 0.0));
        const int cls[3] = {4, 9, 30};
        for (int c = 0; c < 3; ++c) for (int i = 0; i < 40; ++i) { reads[static_cast<size_t>(c)].push_back(1 + static_cast<int>(U(rng) * 100)); ++at[static_cast<size_t>(cls[c])][static_cast<size_t>(reads[static_cast<size_t>(c)].back())]; }
        jo::ClassPairs got;
        jo::addEndPairs(got, at, 120);
        bool same = true;
        for (size_t a = 0; a < 3; ++a)
            for (size_t b = a; b < 3; ++b) {
                double n = 0;
                for (const int x : reads[a]) for (const int y : reads[b]) n += x + y >= 120;
                same &= std::fabs(got(cls[a], cls[b]) - 0.5 * n) < 1e-6 && got(cls[a], cls[b]) == got(cls[b], cls[a]);   // unlike classes: half here, half there; of one class n names each pair twice
            }
        expect(same, "pairs of reads that are too long for their ends: as many as counted one by one");
    }

    const int W = 640, thin = jo::depthClass(1.0), deep = jo::depthClass(16.0);
    const auto h = bell(320, 80, 700);
    {   // nothing impossible seen: the one rate of the sample, and the fit says nothing
        jo::ClassCounts n;
        n.deepPairs.add(deep, deep, 1e9);
        n.home[static_cast<size_t>(deep)] = {4000, 2000, 1000, 300, 100, 10, 1, 1};
        const jo::Calibration c = jo::calibrate(h, 10, W, 0, 0, 0, 1e9);
        const jo::ClassOdds k(n, c);
        bool one = k.rate(thin, thin) == c.falseRate && k.rate(deep, deep) == c.falseRate;
        for (int d = 0; d < jo::kFits; ++d) one &= k.fit(deep, deep, d) < 1.05 && k.fit(deep, deep, d) > (d < 5 ? 0.95 : 0.4);   // three fits hold twelve pairs of 7,412
        n.endPairs.add(thin, thin, 1e4);
        n.endPlaces.add(thin, thin, 6);
        expect(one && jo::ClassOdds(n, c).rate(thin, thin) == c.falseRate, "without impossible links, or with a handful, the odds are those of one rate");
    }
    // A mixture: chains at 1x draw 20 times as many false pairs as those at 16x, and the reads of false pairs fit badly.
    const double rate[2][2] = {{2e-5, 5e-6}, {5e-6, 1e-6}}, chances[2][2] = {{1e7, 5e8}, {0, 1e10}};
    const double homeFit[8] = {0.60, 0.25, 0.10, 0.04, 0.01, 0, 0, 0}, falseFit[8] = {0.10, 0.15, 0.15, 0.15, 0.15, 0.15, 0.10, 0.05};
    const auto fitOf = [&](const double* share) { double u = U(rng); int d = 0; while (d < 7 && u >= share[d]) u -= share[d++]; return d; };
    const int cls[2] = {thin, deep};
    jo::ClassCounts n;
    double all = 0, could = 0;
    for (int a = 0; a < 2; ++a)
        for (int b = a; b < 2; ++b)
            for (const bool atEnds : {false, true}) {
                const double x = chances[a][b] * (atEnds ? 0.2 : 1);
                const auto seen = draws::poisson_distribution<long long>(rate[a][b] * x)(rng);
                (atEnds ? n.endPairs : n.deepPairs).add(cls[a], cls[b], x);
                (atEnds ? n.endPlaces : n.deepPlaces).add(cls[a], cls[b], static_cast<double>(seen));
                for (long long i = 0; i < seen; ++i) ++n.strange[static_cast<size_t>(cls[std::min(a, b)])][static_cast<size_t>(fitOf(falseFit))];
                if (!atEnds) { all += static_cast<double>(seen); could += x; }
            }
    for (int i = 0; i < 20000; ++i) ++n.home[static_cast<size_t>(cls[i % 2])][static_cast<size_t>(fitOf(homeFit))];
    const jo::Calibration c = jo::calibrate(h, 10, W, static_cast<long long>(all), static_cast<long long>(all), static_cast<long long>(all / 5), could);
    const jo::ClassOdds k(n, c);
    for (int a = 0; a < 2; ++a)
        for (int b = a; b < 2; ++b) {
            const double got = k.rate(cls[a], cls[b]) / std::max(rate[a][b], c.falseRate);
            expect(got > 0.8 && got < 1.6 && k.rate(cls[a], cls[b]) == k.rate(cls[b], cls[a]), "the rate of a class is found again: " + std::to_string(got));
        }
    bool falls = true, found = true;
    for (int q = 0; q < jo::kDepthClasses; ++q) for (int d = 1; d < jo::kFits; ++d) falls &= k.fit(q, q, d) <= k.fit(q, q, d - 1);
    for (int d = 0; d < 4; ++d) found &= std::fabs(k.fit(thin, deep, d) / (homeFit[d] / falseFit[d]) - 1) < 0.35;
    expect(falls && found && k.fit(thin, thin, 7) < 0.1, "the fit factors are found again and never rise with the letters that differ");

    // 200 ends of each kind, half of them with a neighbour across a dropout.
    draws::normal_distribution<double> length(320, 80);
    struct Tally { long right = 0, wrong = 0; double promised = 0; } one[2], by[2], low[2];      // low: by class, at 10 to 1
    for (int rep = 0; rep < 60; ++rep) {
        const int P = 400;
        const auto kind = [&](int p) { return p / 2 % 2; };
        std::vector<std::vector<int>> reach(P);
        for (int p = 0; p < P; ++p) {
            const int m = draws::poisson_distribution<int>((kind(p) ? 16.0 : 1.0) * W / 300.0)(rng);
            for (int i = 0; i < m; ++i) reach[static_cast<size_t>(p)].push_back(1 + static_cast<int>(U(rng) * W));
        }
        std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> links;       // span, fit
        for (int i = 0; i < P / 2; i += 2) {
            const double t = U(rng), gap = -20 + 200 * U(rng);
            for (const int x : reach[static_cast<size_t>(i)]) {
                const double y = length(rng) - x - gap;
                if (y >= 25 && U(rng) < t) links[{i, i + 1}].push_back({x + static_cast<int>(y), fitOf(homeFit)});
            }
        }
        for (int i = 0; i < P; ++i)
            for (int j = i + 1; j < P; ++j) {
                const double mu = rate[std::min(kind(i), kind(j))][std::max(kind(i), kind(j))] * static_cast<double>(reach[static_cast<size_t>(i)].size() * reach[static_cast<size_t>(j)].size());
                const int m = mu > 0 ? draws::poisson_distribution<int>(mu)(rng) : 0;
                for (int q = 0; q < m; ++q) links[{i, j}].push_back({2 + static_cast<int>(U(rng) * W), fitOf(falseFit)});
            }
        std::vector<double> sumOne(P, 0.0), sumBy(P, 0.0), first, second;
        for (const auto& kv : links) {
            jo::Evidence e;
            std::vector<int> fits;
            for (const auto& l : kv.second) { e.spans.push_back(l.first); fits.push_back(l.second); }
            std::sort(fits.begin(), fits.end());
            const auto i = static_cast<size_t>(kv.first.first), j = static_cast<size_t>(kv.first.second);
            e.reachI = reach[i];
            e.reachJ = reach[j];
            e.minGap = -126;
            e.minAnchor = 25;
            const int a = cls[kind(kv.first.first)], b = cls[kind(kv.first.second)];
            double r1 = 0;
            const double r2 = jo::likelihoodRatio(e, c, k.rate(a, b), &r1) * k.fit(a, b, fits[fits.size() / 2]);
            if (rep == 0 && first.size() < 50) expect(r1 == jo::likelihoodRatio(e, c), "the ratio at one rate is that of the release");
            first.push_back(r1);
            second.push_back(r2);
            for (const size_t p : {i, j}) { sumOne[p] += r1; sumBy[p] += r2; }
        }
        size_t at = 0;
        for (const auto& kv : links) {
            const auto i = static_cast<size_t>(kv.first.first), j = static_cast<size_t>(kv.first.second);
            const bool ok = i % 2 == 0 && j == i + 1 && i < P / 2;
            const int q = std::min(kind(kv.first.first), kind(kv.first.second));
            const auto judge = [&](Tally& t, double r, const std::vector<double>& sum, double price) {
                const double odds = jo::posteriorOdds(r, std::max(0.0, sum[i] - r), std::max(0.0, sum[j] - r), P);
                if (!jo::accept(odds, price)) return;
                ++(ok ? t.right : t.wrong);
                t.promised += 1 / (1 + odds);
            };
            judge(one[q], first[at], sumOne, 100);
            judge(by[q], second[at], sumBy, 100);
            judge(low[q], second[at], sumBy, 10);
            ++at;
        }
    }
    std::printf("class      one rate: right wrong promised   by class: right wrong promised   at 10 to 1: right wrong promised\n");
    for (int q = 0; q < 2; ++q) std::printf("%-10s %15ld %5ld %8.1f %17ld %5ld %8.1f %19ld %5ld %8.1f\n", q ? "16x" : "1x", one[q].right, one[q].wrong, one[q].promised, by[q].right, by[q].wrong, by[q].promised, low[q].right, low[q].wrong, low[q].promised);
    expect(one[0].wrong > 5 * one[0].promised && one[0].wrong * 20 > one[0].right, "one rate for the sample: many more wrong links between thin chains than promised");
    for (int q = 0; q < 2; ++q) {
        expect(by[q].wrong <= 2 * by[q].promised + 3 && by[q].wrong * 50 <= by[q].right, "by class: no more wrong links than promised");
        expect(low[q].wrong <= 2 * low[q].promised + 3, "by class: nor at a bar of 10 to 1");
    }
    expect(by[1].right > one[1].right, "deep chains: the fit of the reads brings right links that one rate leaves open");
    {   // thin chains pay for the bar with right links; at the lower one more of them are made than at one rate, for every wrong one
        expect(low[0].right > 3 * by[0].right && low[0].right * one[0].wrong > one[0].right * low[0].wrong, "thin chains: more right links for each wrong one than at one rate");
    }
    expect(jo::accept(60, 50) && !jo::accept(60) && !jo::accept(60, 200), "the bar is 100 unless another is asked for");
}

// ---- the resolver -----------------------------------------------------------------------------------

struct Fixture {
    std::vector<std::string> s;
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;
    explicit Fixture(std::vector<size_t> sizes) {
        graph.setK(31);
        for (size_t i = 0; i < sizes.size(); ++i) {
            s.push_back(dna(sizes[i], 700 + static_cast<unsigned>(i)));
            ts::Unitig n;
            n.seq = s.back();
            n.coverage = 40.0;
            graph.nodes.push_back(n);
            wpr::within(pairs, s.back());
        }
    }
    void link(size_t a, size_t b, size_t n, size_t into = 0) {   // `into`: bases of b skipped before the mate
        const std::string hap = s[a] + dna(60, 900) + s[b].substr(into);
        for (size_t i = 0; i < n; ++i) wpr::fragment(pairs, hap, s[a].size() - 130 - 7 * i, 300);
    }
    wpr::Run run(const char* flag) const {
        setFlag("TESSERACT_SCAFFOLD_ODDS", flag);
        const wpr::Run r = wpr::resolve(graph, store(pairs, "odds"), 2.0, true);
        setFlag("TESSERACT_SCAFFOLD_ODDS", nullptr);
        return r;
    }
};
bool verdict(const wpr::Run& r, const std::string& v) {
    for (const auto& l : lines(r.log, "[scaf-odds-pair]")) if (l.find("verdict=" + v) != std::string::npos) return true;
    return false;
}

void resolverTests() {
    const std::vector<size_t> four(4, 6000);
    for (size_t n : {1u, 2u}) {
        Fixture fx(four);
        fx.link(0, 1, n);
        const wpr::Run off = fx.run(nullptr), zero = fx.run("0"), on = fx.run("1"), audit = fx.run("2");
        const std::string tag = std::to_string(n) + " pair(s): ";
        expect(off.stats.scaffoldJoins == 0 && off.contigs == zero.contigs && off.log == zero.log, tag + "off and 0 are the release: no join");
        expect(on.stats.scaffoldJoins == 1 && on.contigs.size() == off.contigs.size() - 1, tag + "joined with the flag");
        expect(audit.contigs == off.contigs && audit.stats.scaffoldJoins == 0 && verdict(audit, "join"), tag + "audit reports the join and changes nothing");
        bool ordered = false;
        for (const auto& c : on.contigs)
            for (const std::string& x : {c, rc(c)}) {
                const size_t a = x.find(fx.s[0].substr(5800, 150)), b = x.find(fx.s[1].substr(100, 150));
                ordered |= a != std::string::npos && b != std::string::npos && a < b && x.find('N') != std::string::npos;
            }
        expect(ordered, tag + "end of the first to start of the second, with a marked gap");
    }
    {
        Fixture fx(four);
        fx.link(0, 1, 9);
        const wpr::Run off = fx.run(nullptr), on = fx.run("1");
        expect(off.stats.scaffoldJoins == 1 && on.contigs == off.contigs && verdict(on, "release"), "a join of the release stays as it is");
    }
    {
        Fixture fx(four);
        fx.link(0, 1, 1);
        fx.link(0, 2, 1);
        expect(fx.run("1").stats.scaffoldJoins == 0, "MUST REFUSE: one pair to each of two ends");
    }
    {
        Fixture fx(four);
        fx.link(0, 1, 1);
        fx.link(0, 2, 1, 3000);
        expect(fx.run("1").stats.scaffoldJoins == 0, "MUST REFUSE: the end is also linked to the middle of a chain");
    }
    {
        Fixture fx(four);
        fx.link(0, 0, 2);
        const wpr::Run on = fx.run("1");
        expect(on.stats.scaffoldJoins == 0 && verdict(on, "ring"), "MUST REFUSE: a chain is not joined to itself");
    }
    {
        Fixture fx({6000, 6000, 6000, 300});
        fx.link(0, 3, 2);
        const std::string hap = fx.s[3] + dna(60, 901) + fx.s[1];
        for (size_t i = 0; i < 2; ++i) wpr::fragment(fx.pairs, hap, 170 - 7 * i, 300);
        const wpr::Run on = fx.run("1");
        expect(on.stats.scaffoldJoins == 1 && verdict(on, "short_chain"), "MUST REFUSE: only one side of a chain shorter than a fragment is joined");
    }
    for (const int copies : {1, 2}) {
        // 0 - 3 - 1 with one pair a side, 3 longer than a fragment. At twice the depth of its neighbours it is
        // two copies in one: 0 may enter one copy and 1 leave the other, and no pair can tell. 2 measures the
        // variation of depth.
        Fixture fx({6000, 6000, 60000, 5000});
        for (int extra = 1; extra < copies; ++extra) wpr::within(fx.pairs, fx.s[3]);
        fx.link(0, 3, 1);
        fx.link(3, 1, 1);
        const wpr::Run on = fx.run("1");
        if (copies == 1) expect(on.stats.scaffoldJoins == 2, "a single-copy chain is joined on both sides");
        else expect(on.stats.scaffoldJoins == 1 && verdict(on, "copies"), "MUST REFUSE: only one side of a chain at two-copy depth is joined");
    }
    {
        // the same repeat, joined in the graph to the neighbour of one copy: 3 is repeat and neighbour in one
        Fixture fx({6000, 6000, 60000, 9000});
        wpr::within(fx.pairs, fx.s[3].substr(0, 3000));
        fx.link(0, 3, 1);
        const wpr::Run on = fx.run("1");
        expect(on.stats.scaffoldJoins == 0 && verdict(on, "repeat_at_end"), "MUST REFUSE: a chain that begins with a collapsed repeat");
    }
    for (const bool proven : {true, false}) {
        // ends that share 12 bases, or 4: the first are written once, the others stay whole beside the N
        std::vector<size_t> many(40, 900);
        many[0] = many[1] = 6000;
        Fixture fx(many);
        const size_t shared = proven ? 12 : 4;
        const std::string whole = fx.s[1];
        fx.s[1] = fx.s[0].substr(fx.s[0].size() - shared) + whole.substr(shared);
        fx.graph.nodes[1].seq = fx.s[1];
        const std::string hap = proven ? fx.s[0] + fx.s[1].substr(shared) : fx.s[0] + dna(60, 900) + fx.s[1];
        wpr::fragment(fx.pairs, hap, fx.s[0].size() - 130, 300);
        const wpr::Run on = fx.run("1");
        const auto rows = lines(on.log, "[scaf-odds-pair]");
        expect(on.stats.scaffoldJoins == 1 && rows.size() == 1 && field(rows[0], "overlap") == (proven ? 12 : 0),
               proven ? "a shared end of 12 bases is reported as an overlap" : "four shared bases beside a real gap are not");
    }
    {
        Fixture fx(four);
        // the end of 0 forks in the graph into two dead branches: the graph knows continuations
        for (unsigned i = 0; i < 2; ++i) {
            ts::Unitig n;
            n.seq = fx.s[0].substr(fx.s[0].size() - 30) + (i ? "A" : "C") + dna(40, 950 + i);
            n.coverage = 40;
            fx.graph.nodes.push_back(n);
            wpr::edge(fx.graph, 0, 4 + i);
        }
        fx.link(0, 1, 2);
        const wpr::Run on = fx.run("1");
        expect(on.stats.scaffoldJoins == 0 && verdict(on, "graph_continues"), "MUST REFUSE: an end that continues in the graph");
    }
    {
        Fixture gx(four);
        gx.link(0, 1, 1);
        gx.link(0, 2, 1);
        gx.pairs.push_back(gx.pairs[gx.pairs.size() - 2]);   // two copies: still below the release's three
        const wpr::Run on = gx.run("1");
        expect(on.stats.scaffoldJoins == 0, "MUST REFUSE: a copied fragment is not a second witness against the rival");
        const auto rows = lines(on.log, "[scaf-odds-pair]");
        bool single = rows.size() == 2;
        for (const auto& l : rows) single &= field(l, "links") == 1;
        expect(single, "copies of one fragment count as one link");
    }
}

// Four chains, each with a short unitig at either end, so that the release's count of links to a unitig sees nothing and the odds decide.
// 60 links A-J, 40 A-K and L-J: the rivals are many times the number of ends, and the join is still 1e16 times likelier than they are.
void rivalsAreAddedUp() {
    Fixture fx({100, 19860, 100, 100, 19860, 100, 100, 19860, 100, 100, 19860, 100});
    fx.pairs.clear();
    std::mt19937 rng(7);
    draws::normal_distribution<double> length{400, 50};
    const auto frag = [&] { return static_cast<size_t>(std::clamp(length(rng), 210.0, 590.0)); };
    std::vector<std::string> chain;
    for (unsigned i = 0; i < 4; ++i) {
        chain.push_back(dna(20000, 800 + i));
        const std::string& x = chain.back();
        fx.graph.nodes[3 * i].seq = x.substr(0, 100);
        fx.graph.nodes[3 * i + 1].seq = x.substr(70, x.size() - 140);
        fx.graph.nodes[3 * i + 2].seq = x.substr(x.size() - 100);
        wpr::edge(fx.graph, 3 * i, 3 * i + 1);
        wpr::edge(fx.graph, 3 * i + 1, 3 * i + 2);
        for (size_t n = 0; n < x.size() / 10; ++n) { const size_t f = frag(); wpr::fragment(fx.pairs, x, rng() % (x.size() - f), f); }
    }
    for (int i = 0; i < 12; ++i) {        // false pairs, which the odds are calibrated on
        const std::string a = chain[rng() % 4].substr(1200 + rng() % 17600, 100), b = chain[rng() % 4].substr(1200 + rng() % 17600, 100);
        fx.pairs.push_back({rng() % 2 ? a : rc(a), rng() % 2 ? b : rc(b)});
    }
    const auto link = [&](const std::string& left, const std::string& right, int n) {   // no read lies on the short unitigs
        const std::string hap = left + dna(20, 99) + right;
        while (n > 0) {
            const size_t f = frag(), x = 175 + rng() % 200;
            if (f < x + 20 + 175) continue;
            wpr::fragment(fx.pairs, hap, left.size() - x, f);
            --n;
        }
    };
    link(chain[0], chain[1], 60);
    link(chain[0], chain[2], 40);
    link(rc(chain[3]), chain[1], 40);
    expect(verdict(fx.run("1"), "join"), "all places less the own one: the rivals of the join are lost, and it is made");
    setFlag("TESSERACT_ODDS_RIVAL_SUM", "1");
    const wpr::Run on = fx.run("1");
    expect(on.stats.scaffoldJoins == 0 && !verdict(on, "join"), "MUST REFUSE: 60 links against 40 to a rival at either end, with the rivals added up");
    const size_t told = ts::fired::count(ts::fired::OddsRivalSum);
    expect(told > 0, "the log names the joins that the switch refuses");
    Fixture two({6000, 6000, 6000, 6000});
    two.link(0, 1, 2);
    expect(two.run("1").stats.scaffoldJoins == 1 && ts::fired::count(ts::fired::OddsRivalSum) == told, "a join without a rival is made as before");
    setFlag("TESSERACT_ODDS_RIVAL_SUM", nullptr);
}

// 90 false pairs between insides of the chains, whose reads differ from the text in eight letters; then one pair across a gap.
void badlyFittingReads() {
    const auto spoil = [](std::string read, unsigned seed) {      // the last 45 letters: the words before them still find the place
        for (size_t i = 0; i < 4; ++i) { char& c = read[read.size() - 2 - 11 * i]; c = "ACGT"[(std::string("ACGT").find(c) + 1 + (seed + i) % 3) % 4]; }
        return read;
    };
    const auto made = [&](bool clean) {
        Fixture fx(std::vector<size_t>(6, 20000));
        std::mt19937 rng(21);
        for (unsigned i = 0; i < 90; ++i) {
            const size_t a = rng() % 6, b = (a + 1 + rng() % 5) % 6;
            const std::string x = fx.s[a].substr(1200 + rng() % 17600, 100), y = fx.s[b].substr(1200 + rng() % 17600, 100);
            fx.pairs.push_back({spoil(rng() % 2 ? x : rc(x), i), spoil(rng() % 2 ? y : rc(y), i + 1)});
        }
        fx.link(0, 1, 1);
        if (!clean) { fx.pairs.back().first = spoil(fx.pairs.back().first, 5); fx.pairs.back().second = spoil(fx.pairs.back().second, 6); }
        return fx;
    };
    const Fixture clean = made(true), spoiled = made(false);
    const wpr::Run release = spoiled.run("1");
    setFlag("TESSERACT_SCAFFOLD_CLASSES", "0");
    const wpr::Run zero = spoiled.run("1");
    expect(release.stats.scaffoldJoins == 1 && zero.contigs == release.contigs && zero.log == release.log, "without the switch a badly fitting pair joins, and 0 is the same to the letter");
    setFlag("TESSERACT_SCAFFOLD_CLASSES", "1");
    const size_t told = ts::fired::count(ts::fired::ScaffoldClasses);
    const wpr::Run good = clean.run("1"), bad = spoiled.run("1");
    const auto row = [](const wpr::Run& r) { const auto all = lines(r.log, "[scaf-odds-pair]"); return all.size() == 1 ? all[0] : std::string(); };
    std::printf("%s\n%s\n", row(good).c_str(), row(bad).c_str());
    expect(good.stats.scaffoldJoins == 1 && field(row(good), "fit") == 0, "one pair whose reads fit joins");
    expect(bad.stats.scaffoldJoins == 0 && verdict(bad, "odds") && field(row(bad), "fit") == 5, "MUST REFUSE: one pair whose reads fit like those of false pairs");
    expect(ts::fired::count(ts::fired::ScaffoldClasses) == told + 1, "the log counts the link that the switch refuses");
    expect(lines(bad.log, "[scaf-odds-class]").size() == 1 && lines(bad.log, "[scaf-odds-classes]").size() == 1, "chains of one depth are one class in the log");
    setFlag("TESSERACT_SCAFFOLD_PRICE", "1");
    expect(field(lines(spoiled.run("1").log, "[scaf-odds-classes]")[0], "price") == 1, "the bar can be set");
    setFlag("TESSERACT_SCAFFOLD_PRICE", nullptr);
    setFlag("TESSERACT_SCAFFOLD_CLASSES", nullptr);
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();
    pureTests();
    levelTests();
    classTests();
    resolverTests();
    rivalsAreAddedUp();
    badlyFittingReads();
    // everything the resolver must refuse or join with one rate, it refuses or joins by class too
    setFlag("TESSERACT_SCAFFOLD_CLASSES", "1");
    resolverTests();
    rivalsAreAddedUp();
    setFlag("TESSERACT_SCAFFOLD_CLASSES", nullptr);
    return finish("test_join_odds");
}
