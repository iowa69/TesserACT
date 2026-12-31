#include "copy_test.h"

#include <algorithm>
#include <cmath>

#include "decision_matrix.h"

namespace ts {
namespace copytest {
namespace {
constexpr double kConfidence = 100.0 / 101.0;   // one wrong join costs a hundred missed ones
constexpr double kZ = 2.3301;                   // the normal quantile of kConfidence
constexpr int kLeast = 30;                      // block pairs that make a variance (as the pseudo-cores)
}  // namespace

double Spread::at(double bases, double neighbourBases) const {
    const double shorter = std::min(bases, neighbourBases);
    if (variance.empty() || !(shorter > 0)) return INFINITY;
    const auto scale = [&](double length) {
        size_t i = 0;
        while (i + 1 < variance.size() && kTile * std::pow(2.0, static_cast<double>(i + 1)) <= length) ++i;
        return i;
    };
    double v = 0;
    for (size_t i = scale(shorter); i <= scale(std::max(bases, neighbourBases)); ++i) v = std::max(v, variance[i]);
    return shorter < kTile ? v * kTile / shorter : v;   // blocks shorter than a tile vary at least as much
}

Spread measure(const std::vector<std::vector<std::uint32_t>>& tracks) {
    Spread out;
    for (size_t size = 1;; size *= 2) {
        // For counts a, b with rates A, B: E[(a - b)^2 - a - b] = (A - B)^2 and E[ab] = AB.
        std::vector<std::pair<double, double>> terms;
        for (const auto& t : tracks) {
            double sum = 0;
            for (const std::uint32_t c : t) sum += c;
            const size_t blocks = t.size() / size;
            const double mean = t.empty() ? 0 : sum / static_cast<double>(t.size()) * static_cast<double>(size);
            if (blocks < 2 || !(mean > 0)) continue;
            const double w = 1.0 / (mean + mean * mean);   // counting noise at low depth, variation at high depth
            for (size_t b = 0; b + 1 < blocks; b += 2) {
                double x = 0, y = 0;
                for (size_t i = 0; i < size; ++i) { x += t[b * size + i]; y += t[(b + 1) * size + i]; }
                terms.push_back({w * ((x - y) * (x - y) - x - y), w * x * y});
            }
        }
        if (terms.size() < static_cast<size_t>(kLeast)) break;
        double up = 0, down = 0;
        for (const auto& t : terms) { up += t.first; down += t.second; }
        if (!(down > 0)) break;
        double error = 0;
        for (const auto& t : terms) error += std::pow(t.first - up / down * t.second, 2);
        out.variance.push_back(std::max(0.0, (up + 1.645 * std::sqrt(error)) / down));
    }
    return out;
}

namespace {
template <class Limit>
bool mayBe(double fragments, double bases, double neighbourFragments, double neighbourBases, const Spread& s, Limit&& limit) {
    if (!s.usable() || !(bases > 0) || !(neighbourBases > 0) || !(neighbourFragments > 0)) return true;
    // Given the sum of the two counts, the stretch's share is binomial with p = r b / (r b + b').
    const double p = limit();
    if (p >= 1) return true;
    const double toRatio = neighbourBases / bases;
    const double seen = std::log((fragments + 0.5) / (neighbourFragments + 0.5) * toRatio);
    const double counting = std::max(0.0, std::log(p / (1 - p) * toRatio) - seen);
    return seen + std::sqrt(counting * counting + kZ * kZ * s.at(bases, neighbourBases)) >= 0.5 * std::log(2.0);
}
double shareLimit(double fragments, double neighbourFragments) {
    return dm::clopperPearsonUpper(static_cast<long long>(fragments + neighbourFragments), static_cast<long long>(fragments), kConfidence);
}
}  // namespace

bool mayBeSeveralCopies(double fragments, double bases, double neighbourFragments, double neighbourBases, const Spread& s) {
    return mayBe(fragments, bases, neighbourFragments, neighbourBases, s, [&] { return shareLimit(fragments, neighbourFragments); });
}

bool CopyLimits::mayBeSeveralCopies(double fragments, double bases, double neighbourFragments, double neighbourBases) {
    return mayBe(fragments, bases, neighbourFragments, neighbourBases, spread_, [&] {
        // The two whole numbers that the limit depends on.
        const long long all = static_cast<long long>(fragments + neighbourFragments), own = static_cast<long long>(fragments);
        if (all < 0 || own < 0 || (all | own) >> 32) return shareLimit(fragments, neighbourFragments);
        const auto it = known_.try_emplace(static_cast<std::uint64_t>(all) << 32 | static_cast<std::uint64_t>(own), -1.0).first;
        if (it->second < 0) it->second = shareLimit(fragments, neighbourFragments);
        return it->second;
    });
}

bool looksLikeSeveralCopies(double fragments, double bases, double neighbourFragments, double neighbourBases, const Spread& s) {
    if (!s.usable() || !(bases > 0) || !(neighbourBases > 0) || !(fragments > 0)) return false;
    const double toRatio = neighbourBases / bases;
    const double seen = std::log((fragments + 0.5) / (neighbourFragments + 0.5) * toRatio);
    // the exact lower limit of the stretch's share is one less the upper limit of the neighbour's
    const double p = 1 - dm::clopperPearsonUpper(static_cast<long long>(fragments + neighbourFragments), static_cast<long long>(neighbourFragments), kConfidence);
    if (!(p > 0)) return false;
    const double counting = std::max(0.0, seen - std::log(p / (1 - p) * toRatio));
    return seen >= 0.5 * std::log(2.0) && seen > std::sqrt(counting * counting + kZ * kZ * s.at(bases, neighbourBases));
}

bool beginsWithRepeat(const std::vector<std::uint32_t>& tiles, size_t skip, const Spread& s) {
    double lead = 0;
    size_t at = skip;
    const size_t last = tiles.size() > skip ? tiles.size() - skip : 0;
    for (size_t size = 1; skip + size < last; size *= 2) {
        for (; at < skip + size; ++at) lead += tiles[at];
        const size_t end = std::min(last, at + 4 * size);
        double rest = 0;
        for (size_t i = at; i < end; ++i) rest += tiles[i];
        if (looksLikeSeveralCopies(lead, static_cast<double>(size) * kTile, rest, static_cast<double>(end - at) * kTile, s)) return true;
    }
    return false;
}

double roomForFragments(double length, const std::vector<double>& fragmentPdf) {
    double room = 0;
    for (size_t f = 0; f < fragmentPdf.size() && static_cast<double>(f) < length; ++f) room += fragmentPdf[f] * (length - static_cast<double>(f));
    return room;
}

}  // namespace copytest
}  // namespace ts
