// See end_relatives.h.
#include "end_relatives.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <tuple>
#include <utility>

#include "steady_sort.h"

namespace ts {
namespace endrelatives {
namespace {

constexpr double kDistance[kDistances] = {0.005, 0.01, 0.02, 0.04, 0.08};   // the ladder over which the unknown distance is summed
constexpr int kSide = 200;                                    // letters beside the seam that are asked, and that the harm is counted in
constexpr int kHarm = 2;                                      // so many of them may differ: another copy of the same, no wrong neighbour
constexpr double kFloor = 1e-3;                               // no letter is surer than this: errors from before the sequencer
constexpr double kPriorShare = 0.05, kPriorWeight = 10;       // before the sample has said anything
constexpr double kClassWeight = 5;                            // a class of few candidates leans on all of them
constexpr int kSources = 1 + 4 * kDistances;                  // the text; a relative on a's side, on b's side; both together, on either side

double wrongLetter(int quality) { return std::min(0.5, std::max(kFloor, std::pow(10.0, -quality / 10.0))); }
double logBeta(double a, double b) { return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b); }

using Column = std::vector<std::pair<uint8_t, uint8_t>>;      // quality, letter
struct Pile { std::map<int, int> cover; std::map<int, Column> other; };

Pile pileOf(const Candidate& c) {
    Pile p;
    std::set<uint32_t> seen;
    for (const auto* side : {&c.a, &c.b}) {                   // a molecule that both ends show counts once
        std::set<uint32_t> here;
        for (const Witness& w : *side) {
            if (seen.count(w.molecule) || !here.insert(w.molecule).second) continue;
            std::set<int> got;
            for (const Read& r : w.reads) {
                std::set<int> open(r.open.begin(), r.open.end());
                for (int x = r.lo; x < r.hi; ++x) if (!open.count(x) && got.insert(x).second) ++p.cover[x];
                for (const Letter& l : r.other) p.other[l.x].push_back({l.quality, l.base});
            }
        }
        seen.insert(here.begin(), here.end());
    }
    for (auto& x : p.other) ::steady::sort(x.second.begin(), x.second.end());
    return p;
}

// One side of the seam, [lo, hi): log odds of "a relative at this distance", alone and beside the text, against the text as it stands.
void side(const Pile& p, int lo, int hi, double* alone, double* both) {
    std::map<int, int> clean;                                 // molecules on a column without another letter -> columns
    std::vector<std::pair<double, double>> odd;
    int columns = 0;
    for (auto it = p.cover.lower_bound(lo); it != p.cover.end() && it->first < hi; ++it) {
        ++columns;
        const auto o = p.other.find(it->first);
        if (o == p.other.end()) { ++clean[it->second]; continue; }
        const Column& v = o->second;
        const int same = std::max(0, it->second - static_cast<int>(v.size()));
        double errors = 0, one = 0, share = 0;
        for (const auto& l : v) errors += std::log(wrongLetter(l.first) / 3);
        for (uint8_t z = 0; z < 4; ++z) {
            double fit = 0;
            int k = 0;
            for (const auto& l : v) {
                k += l.second == z;
                fit += std::log(l.second == z ? 1 - wrongLetter(l.first) : wrongLetter(l.first) / 3);
            }
            if (!k) continue;
            one += std::exp(std::min(600.0, same * std::log(kFloor) + fit - errors)) / 3;
            share += std::exp(std::min(600.0, logBeta(k + 1, same + 1) + fit - errors)) / 3;
        }
        odd.push_back({one, share});
    }
    ::steady::sort(odd.begin(), odd.end());
    for (int i = 0; i < kDistances; ++i) {
        const double d = kDistance[i];
        double x = (columns - static_cast<int>(odd.size())) * std::log(1 - d), y = 0;
        for (const auto& c : clean) y += c.second * std::log(1 - d + d / (c.first + 1));
        for (const auto& o : odd) { x += std::log(1 - d + d * o.first); y += std::log(1 - d + d * o.second); }
        alone[i] = x;
        both[i] = y;
    }
}

double moreThan(int k, double mean) {
    double t = std::exp(-mean), s = 0;
    for (int i = 0; i <= k; ++i) { s += t; t *= mean / (i + 1); }
    return std::max(0.0, 1 - s);
}

}  // namespace

Witness turned(const Witness& w, int gap) {
    Witness t;
    t.molecule = w.molecule;
    for (const Read& r : w.reads) {
        Read q{gap - r.hi, gap - r.lo, {}, {}};
        for (const int x : r.open) q.open.push_back(gap - 1 - x);
        for (const Letter& l : r.other) q.other.push_back({gap - 1 - l.x, l.quality, static_cast<uint8_t>(3 - l.base)});
        t.reads.push_back(std::move(q));
    }
    return t;
}

std::vector<double> judge(const std::vector<Candidate>& all, Learned* learned) {
    struct Row { std::array<double, kSources> odds{}; int cls = 0; };
    const int n = static_cast<int>(all.size());
    std::vector<Row> row(all.size());
    for (int i = 0; i < n; ++i) {
        const Candidate& c = all[i];
        const Pile p = pileOf(c);
        const int lo = std::min(0, c.gap), hi = std::max(0, c.gap);
        double* o = row[i].odds.data();
        side(p, lo - kSide, lo, o + 1, o + 1 + 2 * kDistances);
        side(p, hi, hi + kSide, o + 1 + kDistances, o + 1 + 3 * kDistances);
        const double top = *std::max_element(row[i].odds.begin(), row[i].odds.end());
        for (double& x : row[i].odds) x = std::exp(x - top);
        row[i].cls = c.heardA && c.heardB ? std::min({kMost, static_cast<int>(c.a.size()), static_cast<int>(c.b.size())}) : kMost + 1;
    }
    std::vector<int> order(all.size());                       // summed in one order, whatever that of the candidates
    for (int i = 0; i < n; ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return std::tie(row[x].cls, row[x].odds) < std::tie(row[y].cls, row[y].odds); });
    std::array<double, kMost + 2> relative;
    std::array<double, kDistances> far;
    relative.fill(kPriorShare);
    far.fill(1.0 / kDistances);
    double mixed = kPriorShare;
    auto post = [&](const Row& r, std::array<double, kSources>& p) {
        const double q = relative[r.cls];
        double sum = p[0] = r.odds[0] * (1 - q) * (1 - mixed);
        for (int k = 0; k < 4 * kDistances; ++k) {
            const double w = far[k % kDistances] / 2 * (k < 2 * kDistances ? q : (1 - q) * mixed);
            sum += p[k + 1] = r.odds[k + 1] * w;
        }
        for (double& x : p) x /= sum;
    };
    std::array<double, kSources> p;
    for (int round = 0; round < 1000 && n; ++round) {
        std::array<double, kMost + 2> alone{}, count{};
        std::array<double, kDistances> away{};
        double text = 0, both = 0, lone = 0;
        for (const int i : order) {
            post(row[i], p);
            text += p[0];
            count[row[i].cls] += 1;
            for (int k = 0; k < 4 * kDistances; ++k) {
                away[k % kDistances] += p[k + 1];
                if (k < 2 * kDistances) { alone[row[i].cls] += p[k + 1]; lone += p[k + 1]; } else both += p[k + 1];
            }
        }
        const double mean = (lone + kPriorShare * kPriorWeight) / (n + kPriorWeight);
        double sum = 0, moved = 0;
        for (double& x : away) sum += x += 0.1;
        for (int k = 0; k < kDistances; ++k) far[k] = away[k] / sum;
        mixed = (both + kPriorShare * kPriorWeight) / (both + text + kPriorWeight);
        for (int c = 0; c < kMost + 2; ++c) {
            const double x = (alone[c] + kClassWeight * mean) / (count[c] + kClassWeight);
            moved = std::max(moved, std::fabs(x - relative[c]));
            relative[c] = x;
        }
        if (moved < 1e-7) break;
    }
    std::vector<double> out(all.size(), 0);
    for (int i = 0; i < n; ++i) {
        post(row[i], p);
        for (int k = 0; k < 2 * kDistances; ++k) out[i] += p[k + 1] * moreThan(kHarm, kSide * kDistance[k % kDistances]);
    }
    if (learned) { learned->relative = relative; learned->distance = far; learned->mixed = mixed; learned->candidates = n; }
    return out;
}

}  // namespace endrelatives
}  // namespace ts
