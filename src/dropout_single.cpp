// OF: the one-fragment dropout bridge; see dropout_single.h.
#include "dropout_single.h"
#include "worker_pool.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <functional>
#include <thread>
#include <tuple>

#include "graph.h"
#include "memory_plan.h"
#include "p2_ends.h"
#include "seqio.h"
#include "steady_sort.h"

namespace ts {
namespace dsingle {

const char* mateName(Mate m) {
    switch (m) {
        case Mate::None: return "none";
        case Mate::Unplaced: return "unplaced";
        case Mate::Consistent: return "consistent";
        case Mate::Unknown: return "unknown";
        case Mate::Contradicts: return "contradicts";
    }
    return "";
}

namespace {

// P(X <= n) for X ~ Poisson(mean), n a non-negative integer.
double poissonCdf(long n, double mean) {
    if (!(mean > 0)) return 1.0;
    double term = std::exp(-mean), sum = term;
    if (term == 0) {
        // mean too large for exp(-mean): sum in log space from the mode downwards is not needed
        // here, the caller only bisects where the CDF is not vanishing.
        double s = 0;
        for (long i = 0; i <= n; ++i)
            s += std::exp(static_cast<double>(i) * std::log(mean) - mean - std::lgamma(static_cast<double>(i) + 1.0));
        return std::min(1.0, s);
    }
    for (long i = 1; i <= n; ++i) {
        term *= mean / static_cast<double>(i);
        sum += term;
    }
    return std::min(1.0, sum);
}

// P(X >= n) for X ~ Poisson(mean), summed from n away from the mode: few terms at any depth.
double poissonTail(long n, double mean) {
    if (n <= 0) return 1.0;
    if (!(mean > 0)) return 0.0;
    auto pmf = [&](long i) { return std::exp(static_cast<double>(i) * std::log(mean) - mean - std::lgamma(static_cast<double>(i) + 1.0)); };
    const bool above = static_cast<double>(n) > mean;
    long i = above ? n : n - 1;
    double term = pmf(i), sum = term;
    while (term > sum * 1e-17 && (above || i > 0)) {
        term *= above ? mean / static_cast<double>(i + 1) : static_cast<double>(i) / mean;
        i += above ? 1 : -1;
        sum += term;
    }
    return std::max(0.0, std::min(1.0, above ? sum : 1.0 - sum));
}

// The normal deviate that a share `tail` lies above.
double normalUpper(double tail) {
    double lo = 0, hi = 10;
    for (int i = 0; i < 80; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (0.5 * std::erfc(mid / std::sqrt(2.0)) > tail) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

}  // namespace

double poissonUpper(double count, double level) {
    if (!(count >= 0)) count = 0;
    const long n = static_cast<long>(std::floor(count + 0.5));
    const double tail = 1.0 - level;
    if (n > 2000) {
        // Wilson-Hilferty for the chi-square quantile with 2(n+1) degrees of freedom.
        // z of the level by a rational approximation is not needed for one level: bisect the
        // normal tail instead.
        double lo = 0, hi = 10;
        for (int i = 0; i < 80; ++i) {
            const double mid = 0.5 * (lo + hi);
            if (0.5 * std::erfc(mid / std::sqrt(2.0)) > tail) lo = mid; else hi = mid;
        }
        const double z = 0.5 * (lo + hi), v = static_cast<double>(n) + 1.0;
        const double c = 1.0 - 1.0 / (9.0 * v) + z / (3.0 * std::sqrt(v));
        return v * c * c * c;
    }
    double lo = static_cast<double>(n), hi = static_cast<double>(n) + 10.0 * std::sqrt(static_cast<double>(n) + 1.0) + 20.0;
    for (int i = 0; i < 100; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (poissonCdf(n, mid) > tail) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

double poissonLower(double count, double level) {
    const long n = static_cast<long>(std::floor((count > 0 ? count : 0) + 0.5));
    if (n <= 0) return 0;
    if (n > 2000) {   // Wilson-Hilferty, as in poissonUpper
        const double v = static_cast<double>(n), c = 1.0 - 1.0 / (9.0 * v) - normalUpper(1.0 - level) / (3.0 * std::sqrt(v));
        return v * c * c * c;
    }
    double lo = 0, hi = static_cast<double>(n);
    for (int i = 0; i < 100; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (poissonTail(n, mid) < 1.0 - level) lo = mid; else hi = mid;
    }
    return lo;
}

double strayRate(double strays, double pairs) { return pairs > 0 ? poissonLower(strays) / pairs : -1.0; }

double strayP(double seen, double trials, double rate) {
    if (!(seen > 0)) return 1.0;
    if (rate < 0) return 0.0;   // nothing measured: a pair that objects stands
    return poissonTail(static_cast<long>(seen + 0.5), rate * std::max(0.0, trials));
}

double strayP(double seen, double trials, double strays, double pairs) { return strayP(seen, trials, strayRate(strays, pairs)); }

SpanTest spanTest(const std::vector<double>& lengthHist, double reach, int gap, const std::vector<std::pair<int, int>>& spans,
                  const std::vector<double>& readsA, const std::vector<double>& readsB, double lenA, double lenB, int anchor) {
    SpanTest t;
    t.likely.assign(spans.size(), 0);
    double n = 0, beyond = 0;
    for (size_t L = 0; L < lengthHist.size(); ++L) { n += lengthHist[L]; if (static_cast<double>(L) > reach) beyond += lengthHist[L]; }
    if (spans.empty() || !(n > 0) || !(reach >= 1)) return t;
    const int R = static_cast<int>(reach), N = 2 * R;   // lengths looked at: 1 .. N
    // Density of the lengths: the counts, smoothed over the width their number allows, over a floor for strays.
    std::vector<double> f(static_cast<size_t>(N) + 1, 0.0);
    {
        double mean = 0, var = 0, m = 0;
        for (int L = 1; L <= R && L < static_cast<int>(lengthHist.size()); ++L) { f[L] = lengthHist[L]; m += f[L]; mean += f[L] * L; }
        if (!(m > 0)) return t;
        mean /= m;
        for (int L = 1; L <= R; ++L) var += f[L] * (L - mean) * (L - mean);
        const int half = std::max(1, static_cast<int>(std::sqrt(var / m) * std::pow(m, -0.2)));
        for (int pass = 0; pass < 2; ++pass) {
            std::vector<double> sum(f.size() + 1, 0.0), g(f.size(), 0.0);
            for (size_t i = 0; i < f.size(); ++i) sum[i + 1] = sum[i] + f[i];
            for (int L = 1; L <= N; ++L) g[L] = (sum[std::min(N, L + half) + 1] - sum[std::max(1, L - half)]) / (2.0 * half + 1.0);
            f.swap(g);
        }
        const double floorShare = (beyond + 1.0) / (n + 1.0);
        for (int L = 1; L <= N; ++L) f[L] = (1.0 - floorShare) * f[L] / m + floorShare / N;
        f[0] = floorShare / N;
    }
    auto density = [&](long L) { return L >= 1 && L <= N ? f[static_cast<size_t>(L)] : f[0]; };
    // How many places a fragment of each span a + b can take: any place the two unitigs offer (0), or as the
    // reads near the two tips really lie (1). Which of the two holds for the lost fragments nobody knows; the
    // gap is called wrong only if it is under both.
    double lr[2] = {0, 0}, shift[2] = {0, 0};
    const long step = std::max(1, R / 512);
    for (int way = 0; way < 2; ++way) {
        std::vector<double> places(static_cast<size_t>(N) + 1, 0.0);
        auto weights = [&](const std::vector<double>& reads, double len) {
            std::vector<std::pair<int, double>> w;
            for (int x = 1; x <= R; ++x) {
                const double v = way == 0 ? (x >= anchor && x <= len ? 1.0 : 0.0) : (static_cast<size_t>(x) < reads.size() ? reads[static_cast<size_t>(x)] : 0.0);
                if (v > 0) w.push_back({x, v});
            }
            return w;
        };
        const auto wa = weights(readsA, lenA), wb = weights(readsB, lenB);
        for (const auto& a : wa) for (const auto& b : wb) places[static_cast<size_t>(a.first + b.first)] += a.second * b.second;
        for (const auto& s : spans)   // a place that a pair takes exists
            if (s.first + s.second >= 0 && s.first + s.second <= N) places[static_cast<size_t>(s.first + s.second)] += 1.0;
        auto logLik = [&](long D) {
            double z = 0, sum = 0;
            for (int s = 0; s <= N; ++s) if (places[static_cast<size_t>(s)] > 0) z += places[static_cast<size_t>(s)] * density(s + gap + D);
            for (const auto& s : spans) sum += std::log(density(s.first + s.second + gap + D) / z);
            return sum;
        };
        const double here = logLik(0);
        for (long D = -step * (R / step); D <= R; D += step) {
            const double v = logLik(D) - here;
            if (v > lr[way]) { lr[way] = v; shift[way] = static_cast<double>(D); }
        }
        if (way == 0) {
            double all = 0;
            for (int s = 0; s <= N; ++s) all += places[static_cast<size_t>(s)] * density(s + gap);
            for (size_t i = 0; i < spans.size(); ++i) {
                double below = 0, above = 0;
                const int at = spans[i].first + spans[i].second;
                for (int s = 0; s <= N; ++s) {
                    const double v = places[static_cast<size_t>(s)] * density(s + gap);
                    if (s <= at) below += v;
                    if (s >= at) above += v;
                }
                t.likely[i] = 2.0 * std::min(below, above) >= kFitP * all;
                t.meanLength += static_cast<double>(at + gap) / static_cast<double>(spans.size());
            }
        }
    }
    const int pick = lr[0] <= lr[1] ? 0 : 1;
    t.p = std::erfc(std::sqrt(lr[pick]));   // 2 log(ratio) is chi-square with one degree of freedom
    t.shift = shift[pick];
    return t;
}

std::vector<uint32_t> groupSizes(const std::vector<std::array<int64_t, 4>>& pairs, double reach) {
    struct Item { int64_t unitig, end, dist, from; size_t at; };
    std::vector<Item> v;
    v.reserve(pairs.size());
    for (const auto& x : pairs) v.push_back({x[0], x[1], x[2], x[3], v.size()});
    ::steady::sort(v.begin(), v.end(), [](const Item& a, const Item& b) {
        return std::tie(a.unitig, a.end, a.dist, a.at) < std::tie(b.unitig, b.end, b.dist, b.at);
    });
    std::vector<uint32_t> out(v.size(), 0);
    const int64_t R = static_cast<int64_t>(std::floor(reach));
    for (size_t lo = 0, hi; lo < v.size(); lo = hi) {
        std::vector<int64_t> from;
        for (hi = lo; hi < v.size() && v[hi].unitig == v[lo].unitig && v[hi].end == v[lo].end; ++hi) from.push_back(v[hi].from);
        ::steady::sort(from.begin(), from.end());
        std::vector<int64_t> tree(from.size() + 1, 0);   // counts by origin, of the pairs in the window
        auto add = [&](int64_t f, int64_t by) {
            for (size_t i = static_cast<size_t>(std::lower_bound(from.begin(), from.end(), f) - from.begin()) + 1; i < tree.size(); i += i & (~i + 1)) tree[i] += by;
        };
        auto below = [&](int64_t f) {   // origins <= f
            int64_t n = 0;
            for (size_t i = static_cast<size_t>(std::upper_bound(from.begin(), from.end(), f) - from.begin()); i > 0; i &= i - 1) n += tree[i];
            return n;
        };
        size_t first = lo, last = lo;   // the window [first, last)
        for (size_t i = lo; i < hi; ++i) {
            for (; v[first].dist < v[i].dist; ++first) add(v[first].from, -1);
            for (; last < hi && v[last].dist - v[i].dist <= R; ++last) add(v[last].from, 1);
            out[v[i].at] = static_cast<uint32_t>(below(v[i].from + R) - below(v[i].from - R - 1));
        }
    }
    return out;
}

int tandemKind(uint32_t unit) { return unit <= 3 ? static_cast<int>(unit) - 1 : unit <= 6 ? 3 : 4; }

std::vector<Tandem> tandems(const std::string& s, uint32_t maxUnit, uint32_t need) {
    std::vector<Tandem> out;
    const uint32_t n = static_cast<uint32_t>(s.size());
    for (uint32_t unit = 1; unit <= maxUnit && 2 * unit <= n; ++unit) {
        const size_t before = out.size();
        uint32_t same = 0;
        for (uint32_t x = unit; x <= n; ++x) {
            if (x < n && s[x] == s[x - unit]) { ++same; continue; }
            if (same >= std::max(unit, need)) out.push_back({x - same - unit, x, unit, same});
            same = 0;
        }
        if (before == 0 || out.size() == before) { ::steady::sort(out.begin(), out.end(), [](const Tandem& x, const Tandem& y) { return x.from < y.from; }); continue; }
        // Both parts are sorted by place: a new one that lies in one of a divisor of its unit goes.
        std::vector<Tandem> kept;
        size_t first = 0;
        for (size_t i = before; i < out.size(); ++i) {
            while (first < before && out[first].to + kTandemCap * 4 < out[i].from) ++first;
            bool known = false;
            for (size_t j = first; j < before && out[j].from <= out[i].from && !known; ++j)
                known = unit % out[j].unit == 0 && out[j].to >= out[i].to;
            if (!known) kept.push_back(out[i]);
        }
        out.resize(before);
        out.insert(out.end(), kept.begin(), kept.end());
        ::steady::sort(out.begin(), out.end(), [](const Tandem& x, const Tandem& y) { return x.from != y.from ? x.from < y.from : x.unit < y.unit; });
    }
    return out;
}

uint32_t tandemNeed(size_t length, int gap) {
    const uint32_t n = static_cast<uint32_t>(length);
    for (uint32_t need = 1;; ++need) {
        double expect = 0;   // for every unit, the places where two copies would lie across the gap
        for (uint32_t unit = 1; 2 * unit <= n; ++unit) {
            const uint32_t m = std::max(unit, need);
            expect += static_cast<double>(std::min(n, static_cast<uint32_t>(std::max(0, gap)) + unit + m)) * std::pow(0.25, static_cast<double>(m));
        }
        if (expect < kFitP) return need;
    }
}

std::vector<Tandem> tandemsAcross(const std::string& joined, size_t tip, int gap) {
    std::vector<Tandem> out;
    const int64_t at = static_cast<int64_t>(tip);
    for (const Tandem& t : tandems(joined, static_cast<uint32_t>(joined.size() / 2), tandemNeed(joined.size(), gap)))
        if (static_cast<int64_t>(t.to) > at && static_cast<int64_t>(t.from) < at + gap) out.push_back(t);
    return out;
}

double tandemErrorUpper(const Calibration& cal, const Tandem& t) {
    const size_t kind = static_cast<size_t>(tandemKind(t.unit));
    if (kind >= cal.tandemReads.size()) return 1.0;
    double all = 0, other = 0;
    for (size_t m = std::min(t.same, kTandemCap); m < cal.tandemReads[kind].size(); ++m) { all += cal.tandemReads[kind][m]; other += cal.tandemOther[kind][m]; }
    return all > 0 ? std::min(1.0, poissonUpper(other) / all) : 1.0;
}

double theta(const Calibration& cal, int gap) {
    double cross = 0, anchored = 0;
    for (size_t L = 0; L < cal.lenHist.size(); ++L) {
        const double n = cal.lenHist[L];
        if (!(n > 0)) continue;
        const double len = static_cast<double>(L);
        // Flanks that overlap by an anchor or more: the words inside the overlap are in both windows
        // and anchor neither, so a crossing read must reach one base beyond it on both sides.
        const double shared = std::max(0.0, -static_cast<double>(gap) - (cal.anchor - 1.0));
        anchored += n * std::max(0.0, len - 2.0 * cal.anchor + cal.window + 1.0 - shared);
        cross += n * std::max(0.0, len - 2.0 * cal.anchor + 1.0 - gap - 2.0 * shared);
    }
    if (!(anchored > 0)) return 0;
    return std::min(1.0, cross / anchored);
}

int flipFromBin(const Calibration& cal, double shorter) {
    if (cal.zone <= 0) return 0;
    const double spare = shorter - static_cast<double>(cal.maxReadLen) - 2.0 * static_cast<double>(cal.zone);
    if (!(spare > 0)) return 0;
    const double bin = std::floor(spare / static_cast<double>(cal.zone));
    return bin > 1e9 ? 1000000000 : static_cast<int>(bin);
}

double controlMultiplier(const Calibration& cal, double cross, double win) {
    return (cross + 0.5) / (theta(cal, cal.controlGap) * win + 0.5);
}

double gapOdds(const Calibration& cal, int gap) {
    double n = 0;
    for (double x : cal.breakOverlap) n += x;
    const int lo = std::min(cal.gapMin, 0), hi = std::max(cal.gapMax, 0);
    // One pseudo-read at m = 0 (a blunt break): without chimeras the count of places alone decides.
    auto places = [&](int g) {
        double sum = std::max(0, g + 1);
        for (size_t i = 0; i < cal.breakOverlap.size(); ++i)
            sum += cal.breakOverlap[i] * std::max(0, static_cast<int>(i) - kMaxInsert + g + 1);
        // Shared bases beyond what was seen: by chance, 1/4 each; one read's worth of doubt.
        if (g < 0) sum += std::pow(0.25, -g);
        return sum / (n + 1.0);
    };
    double all = 0;
    for (int g = lo; g <= hi; ++g) all += places(g);
    if (!(all > 0) || gap < lo || gap > hi) return 1.0;
    return places(gap) / all * static_cast<double>(hi - lo + 1);
}

double Calibration::detection() const {
    if (!(eligibleReads > 0) || !(exposedReads > 0)) return 0;
    const double interior = std::min(1.0, exposedReads / eligibleReads);
    // A segment of anchor + i bases (i < stride) holds a sampled anchor with probability (i + 1) /
    // stride: of the junction positions that leave an anchor on both sides, (stride - 1) / 2 on
    // each side are lost.
    const double positions = meanReadLen - 2.0 * anchor + 1.0;
    const double lost = static_cast<double>(kCalStride - 1);
    const double sampled = positions > lost ? 1.0 - lost / positions : 0.0;
    return interior * sampled;
}

bool Calibration::usable() const {
    return controls() >= kMinControls && crossedControls >= kMinControls && exposedReads > 0 && reads > 0 && meanReadLen > 2.0 * anchor &&
           windowMass > 0 && detection() > 0 && theta(*this, controlGap) > 0;
}

double Calibration::leavingP(size_t len, size_t mm, double want) const {
    if (leaving.empty()) return 1.0;
    mm = std::min(mm, kLeaveCap);
    const size_t at = std::min(len, leaving.size() - 1);
    double n = 0, high = 0;
    auto take = [&](size_t L) {
        for (size_t x = 0; x < leaving[L].size(); ++x) { n += leaving[L][x]; if (x >= mm) high += leaving[L][x]; }
    };
    take(at);
    for (size_t d = 1; n < want && (d <= at || at + d < leaving.size()); ++d) {
        if (d <= at) take(at - d);
        if (at + d < leaving.size()) take(at + d);
    }
    return (high + 1.0) / (n + 1.0);
}

double repeatRho(const Calibration& cal, const RepeatSide& side, double len, double ownCov, double partnerCov, double covSd,
                 double* depthZ) {
    if (depthZ) *depthZ = 0;
    // The other copy's abundance over this one's, and its prior.
    static const double xs[7] = {1.0, 0.25, 0.5, 2.0, 4.0, 10.0, 100.0};
    static const double ws[7] = {0.5, 0.5 / 6, 0.5 / 6, 0.5 / 6, 0.5 / 6, 0.5 / 6, 0.5 / 6};
    double other[7], plain = 0;   // chance that the crossing fragment and every supporting read are the other copy's
    for (int i = 0; i < 7; ++i) {
        other[i] = std::pow(xs[i] / (1.0 + xs[i]), 1.0 + std::max(0, side.support));
        plain += ws[i] * other[i];
    }
    const double ends = kPriorEnds + std::max(0.0, cal.endsExamined);
    const double shortShare = (kRepeatShort + std::max(0.0, cal.endsSecondEntry)) / ends, longShare = kRepeatLong / ends;
    const double extent = std::max(static_cast<double>(cal.anchor), side.extent);
    double mass = 0, rho = 0;     // posterior weights, against 1 - shares for an end that is no repeat
    if (extent < kShortRepeat) {
        const double m = shortShare * std::log(kShortRepeat / extent) / std::log(kShortRepeat / cal.anchor);
        mass += m;
        rho += m * plain;
    }
    // The long class, in steps of half an octave.
    const double span = std::log(kLongestRepeat / kShortRepeat);
    for (double from = kShortRepeat; from < kLongestRepeat * 0.999; from *= std::sqrt(2.0)) {
        const double to = std::min(kLongestRepeat, from * std::sqrt(2.0));
        const double lo = std::max(from, extent);
        if (lo >= to) continue;
        const double m = longShare * std::log(to / lo) / span;
        double d = 0, var = 0;
        bool known = false;
        if (to > len) {
            if (ownCov > 0 && partnerCov > 0 && covSd > 0) { d = std::log(ownCov / partnerCov); var = covSd * covSd; known = true; }
        } else {
            for (const DepthStep& s : side.steps) {
                if (std::fabs(s.from - from) > 0.5 || !(s.nearBases > 0) || !(s.farBases > 0)) continue;
                const double shorter = std::min(s.nearBases, s.farBases);
                int pick = -1;
                double block = cal.blockBase, at = cal.blockBase;
                for (int j = 0; j < kDepthLevels; ++j, block *= 4.0)
                    if (cal.depthPairs[j] >= kMinControls && (pick < 0 || block <= shorter)) { pick = j; at = block; }
                if (pick < 0) break;
                const double sigma = std::max(cal.depthSigma[pick], cal.depthSigmaErr[pick]);
                double s2 = sigma * sigma;
                if (shorter < at) s2 *= at / shorter;   // a stretch shorter than the smallest calibrated block
                d = std::log((s.nearReads + 0.5) / s.nearBases) - std::log((s.farReads + 0.5) / s.farBases);
                // The two reads of a pair mostly lie in the same stretch: the count varies as fragments do.
                const double perFragment = cal.fragMedian > 0 ? 2.0 : 1.0;
                var = 2.0 * s2 + perFragment * (1.0 / (s.nearReads + 0.5) + 1.0 / (s.farReads + 0.5));
                known = true;
                if (depthZ) *depthZ = std::max(*depthZ, d / std::sqrt(var));
                break;
            }
        }
        double entry = 1.0;
        for (const EntryPlace& p : side.entries)
            if (p.at >= from && p.at < to && p.rate > 0) entry = std::max(entry, 1.0 / (p.rate * (to - from)));
        const bool accuseOnly = !(cal.fragMedian > 0) || from < 2.0 * cal.fragMedian;
        for (int i = 0; i < 7; ++i) {
            double lr = 1.0;   // depth, then the entry
            if (known && var > 0) {
                const double shift = std::log1p(xs[i]);
                lr = std::exp(std::min(50.0, (shift * std::max(0.0, d) - 0.5 * shift * shift) / var));
                if (accuseOnly && to <= len) lr = std::max(1.0, lr);
            }
            lr *= entry;
            mass += m * ws[i] * lr;
            rho += m * ws[i] * lr * other[i];
        }
    }
    const double none = std::max(0.0, 1.0 - shortShare - longShare);
    return rho / (none + mass);
}

double abundanceP(const Calibration& cal, const Candidate& c, double* sigma, int* level) {
    if (sigma) *sigma = 0;
    if (level) *level = -1;
    if (!(c.covA > 0) || !(c.covB > 0) || !(cal.blockBase > 0)) return -1;
    // The largest calibrated block that is not longer than the shorter flank; the smallest
    // calibrated one when the flank is shorter than all of them.
    const double shorter = std::min(c.lenA, c.lenB);
    int pick = -1;
    double block = cal.blockBase;
    for (int j = 0; j < kDepthLevels; ++j, block *= 4.0) {
        if (cal.depthPairs[j] < kMinControls) continue;
        if (pick < 0 || block <= shorter) pick = j;
    }
    if (pick < 0) return -1;
    // Fragments on each flank: its k-mer depth times the k-mers it holds, over the k-mers a read holds.
    const double perRead = std::max(1.0, cal.meanReadLen - cal.kmer + 1.0);
    const double nA = std::max(1.0, c.covA * std::max(1.0, c.lenA - cal.kmer + 1.0) / perRead);
    const double nB = std::max(1.0, c.covB * std::max(1.0, c.lenB - cal.kmer + 1.0) / perRead);
    const double s = cal.depthSigma[pick];
    const double sd = std::sqrt(2.0 * s * s + 1.0 / nA + 1.0 / nB);
    if (sigma) *sigma = sd;
    if (level) *level = pick;
    const double z = std::fabs(std::log(c.covA / c.covB)) / sd;
    return std::erfc(z / std::sqrt(2.0));
}

namespace {

// The rates and the two chimera terms for `win` window fragments and the shorter flank `shorter`.
void chimeraTerms(const Calibration& cal, double win, double shorter, Decision& d) {
    const double z = static_cast<double>(std::max(0, cal.gapMax) + 1 + 2 * cal.maxMismatches);
    const double fz = std::min(1.0, z / std::max(1.0, cal.meanReadLen - 2.0 * cal.anchor));
    const double exposure = cal.exposedReads * cal.detection();
    d.rateDistant = std::min(1.0, poissonUpper(cal.chimericDistant) / exposure);
    for (double n : cal.sameJump) d.peakSame = std::max(d.peakSame, n);
    d.flipFromBin = flipFromBin(cal, shorter);
    for (size_t b = static_cast<size_t>(d.flipFromBin); b < cal.flipJump.size(); ++b)
        d.peakFlip = std::max(d.peakFlip, cal.flipJump[b]);
    d.rateLocal = std::min(1.0, poissonUpper(d.peakSame + d.peakFlip) / exposure);
    d.lambdaModel = d.rateDistant * fz * z * win * cal.windowMass /
                    (4.0 * std::max(1.0, cal.meanReadLen - 1.0) * cal.reads);
    d.lambdaControl = cal.controlPairMass > 0
                          ? poissonUpper(cal.controlFalse) / cal.controlPairMass * win * cal.windowMass
                          : 0.0;
    d.lambdaDistant = std::max(d.lambdaModel, d.lambdaControl);
    d.lambdaLocal = d.rateLocal * fz * win / 2.0;
    d.lambda0 = d.lambdaDistant + d.lambdaLocal;
}

}  // namespace

double falseNominations(const Calibration& cal, double win, double len) {
    if (!cal.usable()) return 0;
    Decision d;
    chimeraTerms(cal, std::max(0.0, win), len, d);
    return d.lambda0;
}

Decision decide(const Calibration& cal, const Candidate& c) {
    Decision d;
    const bool usable = cal.usable();
    if (usable) {
        chimeraTerms(cal, std::max(0.0, c.winA) + std::max(0.0, c.winB), std::min(c.lenA, c.lenB), d);
        const double w = std::max(0.0, std::min(c.winA, c.winB));
        const double th = theta(cal, c.gap);
        d.expected = th * w;
        double sum = 0;
        for (double m : cal.multipliers) {
            const double mu = d.expected * m;
            sum += mu * std::exp(-mu);
        }
        d.p1 = sum / static_cast<double>(cal.multipliers.size());
        if (cal.guard && c.guarded) {
            // Another fragment has its two reads on both sides, as the bridge puts them: a chimera of two distant
            // places would need a stray pair at the same two ends too. Its chance is that of a stray pair at ANY
            // end, which is more. It says nothing against a LOCAL chimera, one that skips a few hundred bases:
            // there ordinary fragments span the two ends whether they are neighbours or not.
            if (c.pairsFor > 0) d.pairOdds = std::min(1.0, c.sideA.strayUpper + c.sideB.strayUpper);
            // The gap counts only against the join: two ends that share bases without being neighbours are a short
            // repeat, and chimeras form at those too.
            d.gapOdds = gapOdds(cal, c.gap);
            const double guardedRate = (d.lambdaDistant * d.pairOdds + d.lambdaLocal) * std::max(1.0, d.gapOdds);
            // A bridge of TIPS must pass both rules: SINGLE's evidence only raises its rate.
            d.lambda0 = c.counted ? std::max(d.lambda0, guardedRate) : guardedRate;
        }
        d.pChimera = (d.lambda0 + d.p1) > 0 ? d.lambda0 / (d.lambda0 + d.p1) : 1.0;
        if (c.counted && c.fragments > 1) {   // n fragments under both, by the same rates
            const double n = c.fragments;
            double many = 0;
            for (double m : cal.multipliers) {
                const double mu = std::max(1e-12, d.expected * m);
                many += std::exp(n * std::log(mu) - mu - std::lgamma(n + 1.0));
            }
            d.p1 = many / static_cast<double>(cal.multipliers.size());
            const double chance = std::exp(n * std::log(std::max(1e-300, d.lambda0)) - std::lgamma(n + 1.0));
            d.pChimera = chance + d.p1 > 0 ? chance / (chance + d.p1) : 1.0;
        }
        if (c.counted && c.pairOdds < 1.0 && d.pChimera < 1.0) {
            const double odds = d.pChimera / (1.0 - d.pChimera) * std::max(0.0, c.pairOdds);
            d.pChimera = odds / (1.0 + odds);
        }
        if (c.counted && c.shortHold) {   // only pairs of mates over the gap speak against it
            const double odds = poissonUpper(kLoneElementEnds) / kLoneElementOf * std::max(0.0, std::min(1.0, c.pairOdds));
            d.pElement = odds / (1.0 + odds);
        }
        d.abundanceP = abundanceP(cal, c, &d.abundanceSigma, &d.abundanceLevel);
        if (!c.control) {
            d.repeatA = repeatRho(cal, c.sideA, c.lenA, c.covA, c.covB, d.abundanceSigma, &d.depthZA);
            d.repeatB = repeatRho(cal, c.sideB, c.lenB, c.covB, c.covA, d.abundanceSigma, &d.depthZB);
        }
        d.pH0 = 1.0 - (1.0 - d.pChimera) * (1.0 - d.repeatA) * (1.0 - d.repeatB) * (1.0 - d.pElement);
    }
    const double lo = std::min(c.covA, c.covB), hi = std::max(c.covA, c.covB);
    if (!usable || d.abundanceP < 0) { d.reason = "no_calibration"; return d; }
    if (!c.deadA || !c.deadB) { d.reason = "end_not_dead"; return d; }
    if (c.counted ? c.fragments < 1 : c.fragments != 1) { d.reason = "not_one_fragment"; return d; }
    if (c.partnersA != 1 || c.partnersB != 1) { d.reason = "second_partner"; return d; }
    if (c.failedTest) { d.reason = c.failedTest; return d; }
    if (c.junctionMismatches > 0) { d.reason = "junction_mismatch"; return d; }
    if (!(lo > 0) || lo < (kBandLow / kBandHigh) * hi || d.abundanceP < kFitP) { d.reason = "abundance"; return d; }
    if (c.mate == Mate::Contradicts) { d.reason = "mate_contradicts"; return d; }
    if (c.contrary > 0) { d.reason = "contrary_reads"; return d; }
    if (c.sideA.secondEntry > 0 || c.sideB.secondEntry > 0) { d.reason = "second_entry"; return d; }
    if (cal.guard && c.guarded) {
        for (const RepeatSide* side : {&c.sideA, &c.sideB}) {
            if (side->pairsAway > 0 && side->pairsAwayP < kFitP) { d.reason = "pairs_away"; return d; }
            if (side->pairsIn > 0 && side->pairsInP < kFitP) { d.reason = "pairs_enter"; return d; }
        }
        if (c.lengthP < kFitP) { d.reason = "pair_lengths"; return d; }
        if (c.tandem) { d.reason = "tandem_length"; return d; }
    }
    if (!(d.pChimera <= d.bar)) { d.reason = "posterior"; return d; }
    if (!(d.pElement <= d.bar)) { d.reason = "short_element"; return d; }
    if (!(d.pH0 <= d.bar)) { d.reason = "repeat_copy"; return d; }
    d.join = true;
    d.reason = "join";
    return d;
}

std::string formatCalibration(const Calibration& cal, int mode) {
    const double det = cal.detection();
    const double exposure = cal.exposedReads * det;
    double mMean = 0, mLow = 0;
    for (double m : cal.multipliers) {
        mMean += m;
        if (m < 0.25) mLow += 1;
    }
    const double n = static_cast<double>(std::max(1, cal.controls()));
    // The first distance bins and the fullest bin of each local class.
    auto bins = [](const std::vector<double>& v, double& peak, size_t& at) {
        std::string s;
        peak = 0;
        at = 0;
        for (size_t b = 0; b < v.size(); ++b) {
            if (v[b] > peak) { peak = v[b]; at = b; }
            if (b < 8) {
                char t[32];
                std::snprintf(t, sizeof t, "%s%.0f", b ? "," : "", v[b]);
                s += t;
            }
        }
        return s.empty() ? std::string("-") : s;
    };
    double peakSame = 0, peakFlip = 0;
    size_t atSame = 0, atFlip = 0;
    const std::string sameBins = bins(cal.sameJump, peakSame, atSame), flipBins = bins(cal.flipJump, peakFlip, atFlip);
    char buf[1536];
    std::snprintf(buf, sizeof buf,
                  "[dropout-single-cal] mode=%d usable=%d reads=%.0f mean_len=%.1f gap_max=%d eligible=%.0f exposed=%.0f "
                  "chimeric_distant=%.0f chimeric_same=%.0f chimeric_flip=%.0f zone=%d same_bins=%s same_peak=%.0f@%zu "
                  "flip_bins=%s flip_peak=%.0f@%zu indel_reads=%.0f detection=%.3f "
                  "rate_distant_upper=%.3g rate_same_peak_upper=%.3g rate_flip_peak_upper=%.3g dead_ends=%d window_mass=%.0f controls=%d "
                  "control_gap=%d theta_control=%.3f multiplier_mean=%.3f multiplier_below_quarter=%.4f "
                  "control_false=%.0f control_pair_mass=%.4g controls_crossed=%d ends_examined=%.0f ends_second_entry=%.0f ends_one_read=%.0f entry_groups=%.0f entry_stretch=%.0f "
                  "block=%.0f depth_sigma=%.3f,%.3f,%.3f,%.3f,%.3f depth_pairs=%d,%d,%d,%d,%d upper_level=%g loss_ratio=%g",
                  mode, cal.usable() ? 1 : 0, cal.reads, cal.meanReadLen, cal.gapMax, cal.eligibleReads,
                  cal.exposedReads, cal.chimericDistant, cal.chimericSame, cal.chimericFlip, cal.zone,
                  sameBins.c_str(), peakSame, atSame, flipBins.c_str(), peakFlip, atFlip, cal.indelReads, det,
                  exposure > 0 ? std::min(1.0, poissonUpper(cal.chimericDistant) / exposure) : 1.0,
                  exposure > 0 ? std::min(1.0, poissonUpper(peakSame) / exposure) : 1.0,
                  exposure > 0 ? std::min(1.0, poissonUpper(peakFlip) / exposure) : 1.0, cal.deadEnds,
                  cal.windowMass, cal.controls(), cal.controlGap, theta(cal, cal.controlGap), mMean / n, mLow / n,
                  cal.controlFalse, cal.controlPairMass, cal.crossedControls, cal.endsExamined, cal.endsSecondEntry, cal.endsOneRead, cal.entryGroups, cal.entryStretch,
                  cal.blockBase, cal.depthSigma[0], cal.depthSigma[1], cal.depthSigma[2], cal.depthSigma[3],
                  cal.depthSigma[4], cal.depthPairs[0], cal.depthPairs[1], cal.depthPairs[2], cal.depthPairs[3],
                  cal.depthPairs[4], kUpperLevel, kLossRatio);
    return buf;
}

// ---- weak bases -------------------------------------------------------------------------------

namespace {

// Every start of `needle` in `hay`.
void findAll(const std::string& hay, const std::string& needle, std::vector<size_t>& out) {
    out.clear();
    if (needle.empty() || needle.size() > hay.size()) return;
    for (size_t p = hay.find(needle); p != std::string::npos; p = hay.find(needle, p + 1)) out.push_back(p);
}

constexpr size_t kPlaceWord = 14;

// Does the record hold left | gap | right at this place (it may begin before the record), with a few bases changed?
bool holdsChanged(const std::string& s, const std::string& left, const std::string& gap, const std::string& right, int64_t at) {
    const std::string path = left + gap + right;
    const int64_t n = static_cast<int64_t>(path.size()), size = static_cast<int64_t>(s.size());
    const int64_t least = static_cast<int64_t>(gap.size() + std::min(left.size(), right.size()));
    const int64_t lo = std::max<int64_t>(0, -at), hi = std::min(n, size - at);
    const int64_t gapAt = static_cast<int64_t>(left.size()), gapEnd = gapAt + static_cast<int64_t>(gap.size());
    if (hi - lo < least || lo > gapAt || hi < gapEnd) return false;                 // the whole gap and one whole flank
    if (lo > 0 && hi < n) return false;
    int64_t differ = 0;
    const double most = kChanged * static_cast<double>(hi - lo);
    for (int64_t x = lo; x < hi && static_cast<double>(differ) <= most; ++x) differ += path[static_cast<size_t>(x)] != s[static_cast<size_t>(at + x)];
    return static_cast<double>(differ) <= most;
}

// Where a record holds left | gap | right with a few bases changed, or with one flank cut off by the record's end.
// `gapStart` of every such place goes to `out`. Words of the path lead there, so a place needs one intact word.
void findChanged(const std::string& s, const std::string& left, const std::string& gap, const std::string& right, std::vector<int64_t>& out) {
    out.clear();
    const std::string path = left + gap + right;
    std::vector<size_t> hits;
    std::vector<int64_t> tried;
    for (size_t w = 0; w + kPlaceWord <= path.size(); w += kPlaceWord) {
        findAll(s, path.substr(w, kPlaceWord), hits);
        for (size_t p : hits) tried.push_back(static_cast<int64_t>(p) - static_cast<int64_t>(w));
    }
    ::steady::sort(tried.begin(), tried.end());
    tried.erase(std::unique(tried.begin(), tried.end()), tried.end());
    for (const int64_t at : tried)
        if (holdsChanged(s, left, gap, right, at)) out.push_back(at + static_cast<int64_t>(left.size()));
}

struct Place { size_t record, gapStart; bool reverse; };
struct Places { std::vector<Place> at; bool tolerated = false; };

// Where record r holds L, `gap` letters of any kind, and R.
void findFlanks(const std::string& s, size_t r, bool reverse, const std::string& L, size_t gap, const std::string& R, std::vector<size_t>& hits, std::vector<Place>& out) {
    findAll(s, L, hits);
    for (size_t p : hits) {
        const size_t gs = p + L.size(), re = gs + gap;
        if (re + R.size() > s.size() || s.compare(re, R.size(), R) != 0) continue;
        out.push_back({r, gs, reverse});
    }
}

// One junction, all records from end to end: for a junction whose flanks are too short or hold an open letter.
Places searchAll(const std::vector<std::string>& upper, const Junction& j) {
    Places out;
    std::vector<size_t> hits;
    const std::string rl = reverseComplement(j.right), rr = reverseComplement(j.left);
    for (size_t r = 0; r < upper.size(); ++r) {
        const std::string& s = upper[r];
        for (int strand = 0; strand < 2; ++strand) {
            findFlanks(s, r, strand != 0, strand ? rl : j.left, j.gap.size(), strand ? rr : j.right, hits, out.at);
        }
    }
    if (out.at.empty()) {
        std::vector<int64_t> at;
        for (size_t r = 0; r < upper.size(); ++r)
            for (int strand = 0; strand < 2; ++strand) {
                findChanged(upper[r], strand ? rl : j.left, strand ? reverseComplement(j.gap) : j.gap, strand ? rr : j.right, at);
                for (const int64_t p : at) out.at.push_back({r, static_cast<size_t>(p), strand != 0});
            }
        out.tolerated = !out.at.empty();
    }
    return out;
}

int letterCode(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1; }
bool plainLetters(const std::string& s) { return std::all_of(s.begin(), s.end(), [](char c) { return letterCode(c) >= 0; }); }
// The kPlaceWord letters from s[at] on; false where one of them is open.
bool wordAt(const std::string& s, size_t at, uint32_t& code) {
    code = 0;
    for (size_t x = 0; x < kPlaceWord; ++x) {
        const int b = letterCode(s[at + x]);
        if (b < 0) return false;
        code = code << 2 | static_cast<uint32_t>(b);
    }
    return true;
}

// The same places for all junctions, from ONE pass over the records: the words of every path are looked up while the records go by,
// so that the time grows with the records and not with records times junctions (a mixture has thousands of both).
// TESSERACT_LEAN: also for the junctions that searchAll() is for, unless both flanks are shorter than a word. An open letter stands only in the few
// records that have one, and only there it is looked for.
std::vector<Places> searchTogether(const std::vector<std::string>& upper, const std::vector<Junction>& junctions, int threads) {
    std::vector<Places> out(junctions.size());
    struct Word { uint32_t code, path, at; };          // path = 2 * junction + strand
    struct Hit { uint32_t path, record; int64_t start; };   // where the path would begin in the record
    std::vector<Word> words;
    std::vector<char> alone(junctions.size(), 0);      // 1: searchAll()
    constexpr char kByPieces = 2;                      // its words are here too, those without an open letter; 2 * junctions.size() + path: a word of its flanks
    const bool lean = memplan::lean();
    std::vector<std::string> left(2 * junctions.size()), gap(left.size()), right(left.size());
    for (size_t i = 0; i < junctions.size(); ++i) {
        const Junction& j = junctions[i];
        left[2 * i] = j.left; gap[2 * i] = j.gap; right[2 * i] = j.right;
        left[2 * i + 1] = reverseComplement(j.right); gap[2 * i + 1] = reverseComplement(j.gap); right[2 * i + 1] = reverseComplement(j.left);
        const size_t before = words.size();
        for (size_t q = 2 * i; q < 2 * i + 2 && !alone[i]; ++q) {
            const std::string path = left[q] + gap[q] + right[q];
            if (left[q].size() < kPlaceWord) { alone[i] = 1; break; }
            for (size_t w = 0; w + kPlaceWord <= path.size(); w += kPlaceWord) {
                uint32_t code = 0;
                for (size_t x = 0; x < kPlaceWord && !alone[i]; ++x) {
                    const int b = letterCode(path[w + x]);
                    if (b < 0) alone[i] = 1; else code = code << 2 | static_cast<uint32_t>(b);
                }
                words.push_back({code, static_cast<uint32_t>(q), static_cast<uint32_t>(w)});
            }
        }
        if (alone[i]) words.resize(before);
        if (!alone[i] || !lean) continue;
        const bool flanks = plainLetters(j.left) && plainLetters(j.right);
        if (flanks && std::max(j.left.size(), j.right.size()) < kPlaceWord && !(j.left.empty() && j.right.empty())) continue;
        alone[i] = kByPieces;
        for (size_t q = 2 * i; q < 2 * i + 2; ++q) {
            const std::string path = left[q] + gap[q] + right[q];
            uint32_t code = 0;
            if (flanks && !left[q].empty()) {                 // both flanks to the letter: one word of them says where
                const size_t at = left[q].size() >= kPlaceWord ? 0 : left[q].size() + gap[q].size();
                wordAt(path, at, code);
                words.push_back({code, static_cast<uint32_t>(2 * junctions.size() + q), static_cast<uint32_t>(at)});
            }
            for (size_t w = 0; w + kPlaceWord <= path.size(); w += kPlaceWord)
                if (wordAt(path, w, code)) words.push_back({code, static_cast<uint32_t>(q), static_cast<uint32_t>(w)});
        }
    }
    ::steady::sort(words.begin(), words.end(), [](const Word& a, const Word& b) { return a.code != b.code ? a.code < b.code : a.path != b.path ? a.path < b.path : a.at < b.at; });
    std::vector<uint64_t> known((size_t{1} << (2 * kPlaceWord)) / 64, 0);
    for (const Word& w : words) known[w.code >> 6] |= uint64_t{1} << (w.code & 63);

    const size_t nt = static_cast<size_t>(std::max(1, threads));
    std::atomic<size_t> next{0};
    auto share = [&](const std::function<void(size_t)>& work) {
        next = 0;
        WorkerPool pool;
        for (size_t t = 1; t < nt; ++t) pool.emplace_back(work, t);
        work(0);
        for (auto& t : pool) t.join();
    };
    std::vector<std::vector<Hit>> found(nt);
    if (!words.empty())
        share([&](size_t t) {
            for (size_t r; (r = next.fetch_add(1)) < upper.size();) {
                const std::string& s = upper[r];
                uint32_t code = 0;
                size_t valid = 0;
                for (size_t p = 0; p < s.size(); ++p) {
                    const int b = letterCode(s[p]);
                    if (b < 0) { valid = 0; continue; }
                    code = (code << 2 | static_cast<uint32_t>(b)) & ((uint32_t{1} << (2 * kPlaceWord)) - 1);
                    if (++valid < kPlaceWord || !(known[code >> 6] >> (code & 63) & 1)) continue;
                    const int64_t at = static_cast<int64_t>(p + 1 - kPlaceWord);
                    for (auto w = std::lower_bound(words.begin(), words.end(), code, [](const Word& a, uint32_t c) { return a.code < c; }); w != words.end() && w->code == code; ++w)
                        found[t].push_back({w->path, static_cast<uint32_t>(r), at - static_cast<int64_t>(w->at)});
                }
            }
        });
    std::vector<Hit> hits;
    for (std::vector<Hit>& f : found) { hits.insert(hits.end(), f.begin(), f.end()); std::vector<Hit>().swap(f); }
    // In the order in which a search from record to record meets them: junction, record, strand, place.
    ::steady::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
        return a.path / 2 != b.path / 2 ? a.path / 2 < b.path / 2 : a.record != b.record ? a.record < b.record : a.path != b.path ? a.path < b.path : a.start < b.start; });
    std::vector<size_t> begin((lean ? 2 : 1) * junctions.size() + 1, 0);
    for (const Hit& h : hits) ++begin[h.path / 2 + 1];
    for (size_t i = 0; i + 1 < begin.size(); ++i) begin[i + 1] += begin[i];
    std::vector<size_t> open;                                 // records with an open letter
    if (std::find(alone.begin(), alone.end(), kByPieces) != alone.end()) {
        std::vector<char> has(upper.size(), 0);
        share([&](size_t) { for (size_t r; (r = next.fetch_add(1)) < upper.size();) has[r] = !plainLetters(upper[r]); });
        for (size_t r = 0; r < upper.size(); ++r) if (has[r]) open.push_back(r);
    }
    // What searchAll() finds, in its order.
    auto byPieces = [&](size_t i) {
        Places out;
        std::vector<size_t> at;
        if (plainLetters(left[2 * i]) && plainLetters(right[2 * i])) {
            for (size_t h = begin[junctions.size() + i]; h < begin[junctions.size() + i + 1]; ++h) {
                const size_t q = hits[h].path - 2 * junctions.size();
                const std::string& s = upper[hits[h].record];
                if (hits[h].start < 0) continue;
                const size_t start = static_cast<size_t>(hits[h].start), gs = start + left[q].size(), re = gs + gap[q].size();
                if (re + right[q].size() > s.size() || s.compare(start, left[q].size(), left[q]) != 0 || s.compare(re, right[q].size(), right[q]) != 0) continue;
                out.at.push_back({hits[h].record, gs, q % 2 != 0});
            }
        } else {
            for (const size_t r : open) for (size_t q = 2 * i; q < 2 * i + 2; ++q) findFlanks(upper[r], r, q % 2 != 0, left[q], gap[q].size(), right[q], at, out.at);
        }
        if (!out.at.empty()) return out;
        std::vector<std::tuple<size_t, size_t, int64_t>> tried;   // record, path, start
        for (size_t h = begin[i]; h < begin[i + 1]; ++h) tried.push_back({hits[h].record, hits[h].path, hits[h].start});
        for (size_t q = 2 * i; q < 2 * i + 2; ++q) {
            const std::string path = left[q] + gap[q] + right[q];
            uint32_t code = 0;
            for (size_t w = 0; w + kPlaceWord <= path.size(); w += kPlaceWord) {
                if (wordAt(path, w, code)) continue;
                for (const size_t r : open) {
                    findAll(upper[r], path.substr(w, kPlaceWord), at);
                    for (const size_t p : at) tried.push_back({r, q, static_cast<int64_t>(p) - static_cast<int64_t>(w)});
                }
            }
        }
        ::steady::sort(tried.begin(), tried.end());
        tried.erase(std::unique(tried.begin(), tried.end()), tried.end());
        for (const auto& [r, q, start] : tried)
            if (holdsChanged(upper[r], left[q], gap[q], right[q], start)) out.at.push_back({r, static_cast<size_t>(start + static_cast<int64_t>(left[q].size())), q % 2 != 0});
        out.tolerated = !out.at.empty();
        return out;
    };
    share([&](size_t) {
        for (size_t i; (i = next.fetch_add(1)) < junctions.size();) {
            if (alone[i]) { out[i] = alone[i] == kByPieces ? byPieces(i) : searchAll(upper, junctions[i]); continue; }
            for (int changed = 0; changed < 2 && out[i].at.empty(); ++changed) {
                for (size_t h = begin[i]; h < begin[i + 1]; ++h) {
                    if (h > begin[i] && hits[h].path == hits[h - 1].path && hits[h].record == hits[h - 1].record && hits[h].start == hits[h - 1].start) continue;
                    const size_t q = hits[h].path;
                    const std::string& s = upper[hits[h].record];
                    if (!changed) {                                     // both flanks to the letter
                        const int64_t at = hits[h].start;
                        const size_t whole = left[q].size() + gap[q].size() + right[q].size();
                        if (at < 0 || static_cast<size_t>(at) + whole > s.size()) continue;
                        const size_t gs = static_cast<size_t>(at) + left[q].size();
                        if (s.compare(static_cast<size_t>(at), left[q].size(), left[q]) != 0 || s.compare(gs + gap[q].size(), right[q].size(), right[q]) != 0) continue;
                        out[i].at.push_back({hits[h].record, gs, q % 2 != 0});
                    } else if (holdsChanged(s, left[q], gap[q], right[q], hits[h].start)) {
                        out[i].at.push_back({hits[h].record, static_cast<size_t>(hits[h].start + static_cast<int64_t>(left[q].size())), q % 2 != 0});
                    }
                }
                if (changed) out[i].tolerated = !out[i].at.empty();
            }
        }
    });
    return out;
}

}  // namespace

void measureTips(std::vector<Junction>& junctions, size_t from, const SequenceStore& reads, int threads, const char* tag) {
    if (from >= junctions.size()) return;
    p2::FixedCountTable seen;
    for (size_t i = from; i < junctions.size(); ++i)
        for (const std::string* s : {&junctions[i].outLeft, &junctions[i].outRight})
            p2::forEachCanon31(s->data(), s->size(), [&](size_t, uint64_t c) { seen.addKey(c); });
    seen.freeze();
    std::atomic<size_t> next{0};
    WorkerPool pool;
    for (int t = 0; t < std::max(1, threads); ++t)
        pool.emplace_back([&]() {
            std::string s;
            for (size_t lo; (lo = next.fetch_add(8192)) < reads.size();)
                for (size_t r = lo; r < std::min(reads.size(), lo + 8192); ++r) {
                    reads.decode(r, s);
                    p2::forEachCanon31(s.data(), s.size(), [&](size_t, uint64_t c) { seen.hit(c); });
                }
        });
    for (auto& t : pool) t.join();
    size_t tips = 0, bases = 0;
    for (size_t i = from; i < junctions.size(); ++i) {
        Junction& j = junctions[i];
        j.tipLeft = p2::stretchTip(seen, j.outLeft);
        j.tipRight = p2::stretchTip(seen, j.outRight);
        tips += (j.tipLeft > 0) + (j.tipRight > 0);
        bases += j.tipLeft + j.tipRight;
    }
    std::fprintf(stderr, "[%s] bridges=%zu unsupported_tips=%zu bases=%zu\n", tag, junctions.size() - from, tips, bases);
}

namespace {
// Which of several places a letter of one of two genomes speaks of: with the same flanks in both the one that shows it; and the
// one with the word of Junction::tell beside it, which an edit in between may have moved a little. All places where that leaves none.
std::vector<Place> meant(std::vector<Place> places, const Junction& j, const std::vector<std::string>& upper) {
    if (places.size() > 1) {
        const std::string turned = reverseComplement(j.gap);
        const auto other = [&](const Place& p) { return upper[p.record].compare(p.gapStart, j.gap.size(), p.reverse ? turned : j.gap) != 0; };
        if (!std::all_of(places.begin(), places.end(), other)) places.erase(std::remove_if(places.begin(), places.end(), other), places.end());
    }
    if (j.tell.empty() || places.size() < 2) return places;
    const std::string back = reverseComplement(j.tell);
    const size_t room = static_cast<size_t>(std::ceil(kChanged * static_cast<double>(std::abs(j.tellAt))));
    std::vector<Place> out;
    for (const Place& p : places) {
        const std::string& s = upper[p.record];
        const int64_t size = static_cast<int64_t>(j.tell.size());
        const int64_t at = static_cast<int64_t>(p.gapStart) + (p.reverse ? static_cast<int64_t>(j.gap.size()) - j.tellAt - size : j.tellAt);
        const int64_t from = std::max<int64_t>(0, at - static_cast<int64_t>(room)), to = at + static_cast<int64_t>(room) + size;
        if (to <= from || from >= static_cast<int64_t>(s.size())) continue;
        if (s.substr(static_cast<size_t>(from), static_cast<size_t>(to - from)).find(p.reverse ? back : j.tell) != std::string::npos) out.push_back(p);
    }
    return out.empty() ? places : out;
}
}  // namespace

std::vector<certainty::GenomeLetter> genomeLetters(const std::vector<std::string>& contigs, const std::vector<Junction>& junctions, int threads) {
    std::vector<certainty::GenomeLetter> out;
    const std::vector<Places> all = searchTogether(contigs, junctions, threads);
    for (size_t i = 0; i < junctions.size(); ++i) {
        const Junction& j = junctions[i];
        const std::vector<Place> places = meant(all[i].at, j, contigs);
        const auto turned = [](char c) { return reverseComplement(std::string(1, c))[0]; };
        const auto shows = [&](const Place& p) { const char c = contigs[p.record][p.gapStart]; return (p.reverse ? turned(c) : c) == j.gap[0]; };
        const auto own = std::count_if(places.begin(), places.end(), shows);
        for (const Place& p : places) {
            certainty::GenomeLetter l;
            l.record = p.record;
            l.position = p.gapStart;
            l.written = contigs[p.record][p.gapStart];
            l.best = p.reverse ? turned(j.gap[0]) : j.gap[0];
            l.other = p.reverse ? turned(j.other) : j.other;
            l.reads = j.reads;
            l.otherReads = j.otherReads;
            l.wrong = own == 1 ? j.wrong : 1;
            out.push_back(l);
        }
    }
    return out;
}

MarkStats markWeak(const std::vector<std::string>& upper, const std::vector<std::string>& names,
                   const std::vector<Junction>& junctions, std::vector<std::string>& written,
                   std::vector<std::string>& edits, int threads, bool quiet) {
    MarkStats st;
    st.junctions = junctions.size();
    const std::vector<Places> all = searchTogether(upper, junctions, threads);
    for (size_t which = 0; which < junctions.size(); ++which) {
        const Junction& j = junctions[which];
        const std::vector<Place>& places = all[which].at;
        st.insertedBases += j.gap.size();
        st.tolerated += all[which].tolerated;
        if (places.empty()) {
            ++st.notLocated;
            if (!quiet) std::fprintf(stderr, "[dropout-single-mark] warning: the junction of unitigs %u and %u is in no record; its doubtful bases stay unmarked: %s|%s|%s\n",
                         j.a, j.b, j.left.c_str(), j.gap.c_str(), j.right.c_str());
            continue;
        }
        st.ambiguous += places.size() > 1;
        ++st.located;
        for (const Place& pl : places) {
        size_t weak = 0;
        if (pl.record < written.size() && written[pl.record].size() == upper[pl.record].size()) {
            std::string& w = written[pl.record];
            for (size_t i = 0; i < j.gap.size(); ++i) {
                const size_t src = pl.reverse ? j.gap.size() - 1 - i : i;
                if (src >= j.weak.size() || !j.weak[src]) continue;
                char& ch = w[pl.gapStart + i];
                ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
                ++weak;
            }
        }
        st.weakBases += weak;
        const std::string name = pl.record < names.size() ? names[pl.record] : std::to_string(pl.record);
        edits.push_back(name + "\t" + j.stage + "\t" + j.row + "\t" + std::to_string(pl.gapStart) + "\t" +
                        std::to_string(pl.gapStart + j.gap.size()) + "\t" + std::to_string(weak));
        if (j.oneReadLength)
            edits.push_back(name + "\tdropout_single\tone_read_length\t" + std::to_string(pl.gapStart) + "\t" +
                            std::to_string(pl.gapStart + j.gap.size()) + "\t" + std::to_string(j.gap.size()));
        // Flank bases the crossing read contradicts. Forward: left ends at gapStart, right starts
        // behind the gap; on the reverse strand the two flanks change sides and run backwards.
        if (pl.record < written.size() && written[pl.record].size() == upper[pl.record].size()) {
            std::string& w = written[pl.record];
            const size_t gapEnd = pl.gapStart + j.gap.size();
            std::vector<size_t> at;
            for (size_t i = 0; i < j.weakLeft.size() && i < j.left.size(); ++i) {
                if (!j.weakLeft[i]) continue;
                const size_t fromJunction = j.left.size() - 1 - i;   // 0 = the base next to the gap
                at.push_back(pl.reverse ? gapEnd + fromJunction : pl.gapStart - 1 - fromJunction);
            }
            for (size_t i = 0; i < j.weakRight.size() && i < j.right.size(); ++i) {
                if (!j.weakRight[i]) continue;
                at.push_back(pl.reverse ? pl.gapStart - 1 - i : gapEnd + i);
            }
            ::steady::sort(at.begin(), at.end());
            for (size_t p : at) {
                if (p >= w.size()) continue;
                w[p] = static_cast<char>(std::tolower(static_cast<unsigned char>(w[p])));
                ++st.flankBases;
                edits.push_back(name + "\tdropout_single\tread_disagrees\t" + std::to_string(p) + "\t" +
                                std::to_string(p + 1) + "\t1");
            }
            // The unsupported tips. d counts bases away from the junction, on the left and on the right.
            at.clear();
            for (size_t d = 0; d < j.tipLeft; ++d) {
                if (d < j.overlap && j.overlap - 1 - d >= j.tipRight) continue;   // end b vouches for it
                if (pl.reverse) at.push_back(gapEnd + d);
                else if (d < pl.gapStart) at.push_back(pl.gapStart - 1 - d);
            }
            for (size_t d = 0; d + j.overlap < j.tipRight; ++d) {
                if (!pl.reverse) at.push_back(gapEnd + d);
                else if (d < pl.gapStart) at.push_back(pl.gapStart - 1 - d);
            }
            ::steady::sort(at.begin(), at.end());
            while (!at.empty() && at.back() >= w.size()) at.pop_back();
            for (size_t i = 0, k; i < at.size(); i = k) {
                for (k = i; k < at.size() && at[k] == at[i] + (k - i); ++k)
                    w[at[k]] = static_cast<char>(std::tolower(static_cast<unsigned char>(w[at[k]])));
                st.tipBases += k - i;
                edits.push_back(name + "\tdropout_single\tweak_tip\t" + std::to_string(at[i]) + "\t" +
                                std::to_string(at[i] + (k - i)) + "\t" + std::to_string(k - i));
            }
        }
        }
    }
    return st;
}

}  // namespace dsingle
}  // namespace ts
