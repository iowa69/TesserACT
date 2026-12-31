#include "join_odds.h"

#include <algorithm>
#include <cmath>
#include <unordered_map>

#include "decision_matrix.h"
#include "graph.h"

namespace ts {
namespace joinodds {

double poissonUpper(double n) {
    if (!(n > 0)) return -std::log(0.05);
    double lo = n, hi = n + 10.0 * std::sqrt(n + 1.0) + 10.0;
    for (int it = 0; it < 100; ++it) {
        const double m = 0.5 * (lo + hi);
        double cdf = 0;
        for (double i = 0; i <= n; ++i) cdf += std::exp(i * std::log(m) - m - std::lgamma(i + 1.0));
        (cdf > 0.05 ? lo : hi) = m;
    }
    return hi;
}

Calibration calibrate(const std::vector<std::uint64_t>& histogram, int lo, int hi, long long falsePlaces,
                      long long falseLinks, long long crowdedLinks, double readPairsDeep) {
    Calibration c;
    c.falsePlaces = falsePlaces;
    hi = std::min<int>(hi, static_cast<int>(histogram.size()) - 1);
    lo = std::max(1, lo);
    if (hi <= lo || !(readPairsDeep > 0) || falsePlaces < 0) return c;
    double total = 0;
    for (int f = lo; f <= hi; ++f) total += static_cast<double>(histogram[static_cast<std::size_t>(f)]);
    if (total < 1000) return c;   // the resolver's own minimum for a fragment model
    // Smooth over a window that holds many fragments, and leave no plausible length at zero.
    const int half = std::max(1, (hi - lo) / 50);
    c.pdf.assign(static_cast<std::size_t>(hi) + 1, 0.0);
    double run = 0, norm = 0;
    for (int f = lo - half; f <= hi; ++f) {
        if (f + half >= lo && f + half <= hi) run += static_cast<double>(histogram[static_cast<std::size_t>(f + half)]);
        if (f - half - 1 >= lo) run -= static_cast<double>(histogram[static_cast<std::size_t>(f - half - 1)]);
        if (f >= lo) norm += c.pdf[static_cast<std::size_t>(f)] = run + 0.5;
    }
    for (double& v : c.pdf) v /= norm;
    c.tail = c.pdf;
    for (std::size_t f = c.tail.size() - 1; f-- > 0;) c.tail[f] += c.tail[f + 1];
    c.maxFragment = hi;
    c.falseRate = poissonUpper(static_cast<double>(falsePlaces)) / readPairsDeep;
    c.pileUp = dm::clopperPearsonUpper(falseLinks, crowdedLinks);   // 1 without false links
    c.usable = true;
    return c;
}

namespace {
// Per gap g = minGap, minGap + 1, ...: log P(links | adjacent at gap g), the surviving share integrated out.
std::vector<double> logWeights(const Evidence& e, const Calibration& c) {
    const std::size_t n = e.spans.size();
    const auto pdf = [&](int f) { return f >= 0 && f <= c.maxFragment ? c.pdf[static_cast<std::size_t>(f)] : 0.0; };
    const auto tail = [&](int f) { return f <= 0 ? 1.0 : f <= c.maxFragment ? c.tail[static_cast<std::size_t>(f)] : 0.0; };
    std::vector<double> out;
    for (int g = e.minGap; g <= c.maxFragment; ++g) {
        double logLinks = 0;
        bool fits = true;
        for (const int s : e.spans) {
            const double p = pdf(s + g);
            if (!(p > 0)) { fits = false; break; }
            logLinks += std::log(p);
        }
        out.push_back(-INFINITY);
        if (!fits) continue;
        // expected links without a dropout, from the side that expects more
        double li = 0, lj = 0;
        for (const int x : e.reachI) li += tail(x + g + e.minAnchor);
        for (const int x : e.reachJ) lj += tail(x + g + e.minAnchor);
        const double lambda = std::max(li, lj);
        // integral over t in 0..1 of t^n exp(-t lambda), midpoint rule on a grid finer than its width 1/lambda
        const int steps = std::min(20000, 50 + static_cast<int>(10.0 * lambda));
        double integral = 0;
        for (int i = 0; i < steps; ++i) {
            const double t = (i + 0.5) / steps;
            integral += std::exp(static_cast<double>(n) * std::log(t) - t * lambda);
        }
        out.back() = logLinks + std::log(integral / steps);
    }
    return out;
}
}  // namespace

namespace {
double ratioOf(const std::vector<double>& w, const Evidence& e, const Calibration& c, double falseRate) {
    const std::size_t n = e.spans.size();
    // Not adjacent: per read of this end, the chance per base of a false mate at the other one. The denser of
    // the two ends is taken; the first link opens the place, later ones follow with the pile-up share.
    const double window = c.maxFragment;
    const double reads = static_cast<double>(std::max<std::size_t>(1, std::max(e.reachI.size(), e.reachJ.size())));
    const double first = falseRate * reads / window;
    const double next = std::max(first, c.pileUp / window);
    const double logNull = std::log(first) + static_cast<double>(n - 1) * std::log(next);
    double sum = 0;
    for (const double v : w) sum += std::exp(v - logNull);
    return sum / static_cast<double>(w.size());
}
}  // namespace

double likelihoodRatio(const Evidence& e, const Calibration& c) {
    if (!c.usable || e.spans.empty()) return 0;
    return ratioOf(logWeights(e, c), e, c, c.falseRate);
}

double likelihoodRatio(const Evidence& e, const Calibration& c, double falseRate, double* oneRate) {
    if (oneRate) *oneRate = 0;
    if (!c.usable || e.spans.empty()) return 0;
    const std::vector<double> w = logWeights(e, c);
    if (oneRate) *oneRate = ratioOf(w, e, c, c.falseRate);
    return ratioOf(w, e, c, falseRate);
}

double posteriorOdds(double ratio, double rivalsI, double rivalsJ, double ends) {
    if (!(ratio > 0) || !(ends > 1)) return 0;
    // weights of one end: no neighbour 1, a partner ratio / ends; the matchings without the join multiply
    return ratio * ends / ((ends + rivalsI) * (ends + rivalsJ));
}

int provenOverlap(const Evidence& e, const Calibration& c, const std::string& tail, const std::string& head, double accident) {
    if (!c.usable || e.spans.empty()) return 0;
    std::vector<double> w = logWeights(e, c);
    // Chance that two bases of these ends agree by accident.
    double x[4] = {1, 1, 1, 1}, y[4] = {1, 1, 1, 1}, nx = 4, ny = 4, q = 0;
    const auto code = [](char b) { return b == 'A' ? 0 : b == 'C' ? 1 : b == 'G' ? 2 : b == 'T' ? 3 : -1; };
    for (const char b : tail) if (code(b) >= 0) { ++x[code(b)]; ++nx; }
    for (const char b : head) if (code(b) >= 0) { ++y[code(b)]; ++ny; }
    for (int b = 0; b < 4; ++b) q += x[b] / nx * y[b] / ny;
    q = std::max(q, 0.25);
    for (int g = e.minGap; g < 0; ++g) {
        double& v = w[static_cast<std::size_t>(g - e.minGap)];
        const std::size_t ov = static_cast<std::size_t>(-g);
        if (ov > tail.size() || ov > head.size() || tail.compare(tail.size() - ov, ov, head, 0, ov) != 0) v = -INFINITY;
        else v -= std::max(static_cast<double>(ov) * std::log(q), std::log(std::min(1.0, accident)));
    }
    const double top = *std::max_element(w.begin(), w.end());
    if (!std::isfinite(top)) return 0;
    double all = 0;
    for (double& v : w) all += v = std::exp(v - top);
    for (int g = e.minGap; g < 0; ++g) if (w[static_cast<std::size_t>(g - e.minGap)] > 0.5 * all) return -g;
    return 0;
}

double overlapRate(const std::vector<std::string>& tails, const std::set<std::pair<std::size_t, std::size_t>>& linked) {
    double ends = 0;
    for (const std::string& t : tails) ends += !t.empty();
    const double possible = 0.5 * ends * (ends - 1) - static_cast<double>(linked.size());
    if (!(possible > 0)) return 1;
    const std::size_t least = static_cast<std::size_t>(std::ceil(std::log(possible + 1) / std::log(4.0))) + 1;
    std::unordered_map<std::string, std::vector<std::size_t>> byHead;
    std::vector<std::string> heads;
    for (const std::string& t : tails) heads.push_back(reverseComplement(t));
    for (std::size_t i = 0; i < heads.size(); ++i) if (heads[i].size() >= least) byHead[heads[i].substr(0, least)].push_back(i);
    std::set<std::pair<std::size_t, std::size_t>> meeting;
    for (std::size_t i = 0; i < tails.size(); ++i)
        for (std::size_t p = 0; p + least <= tails[i].size(); ++p) {
            const auto hit = byHead.find(tails[i].substr(p, least));
            if (hit == byHead.end()) continue;
            const std::size_t ov = tails[i].size() - p;
            for (const std::size_t j : hit->second)
                if (i != j && ov <= heads[j].size() && heads[j].compare(0, ov, tails[i], p, ov) == 0) meeting.insert({std::min(i, j), std::max(i, j)});
        }
    double unlinked = 0;
    for (const auto& m : meeting) unlinked += !linked.count(m);
    return std::min(1.0, poissonUpper(unlinked) / possible);
}

bool accept(double odds, double price) { return odds >= price; }

}  // namespace joinodds
}  // namespace ts
