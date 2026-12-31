// All evidence at one place: see evidence.h.
#include "evidence.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <utility>

#include "second_layer_parallel.h"
#include "steady_sort.h"

namespace ts {
namespace evidence {

namespace {

const double kNever = -std::numeric_limits<double>::infinity();

double logSumExp(const std::vector<double>& v) {
    double m = kNever;
    for (double x : v) m = std::max(m, x);
    if (!std::isfinite(m)) return kNever;
    double s = 0;
    for (double x : v) s += std::exp(x - m);
    return m + std::log(s);
}

// numpy.quantile, linear interpolation, on a sorted vector
double quantile(const std::vector<double>& sorted, double q) {
    if (sorted.empty()) return 0;
    const double pos = q * static_cast<double>(sorted.size() - 1);
    const std::size_t lo = static_cast<std::size_t>(std::floor(pos));
    const std::size_t hi = std::min(sorted.size() - 1, lo + 1);
    return sorted[lo] + (pos - static_cast<double>(lo)) * (sorted[hi] - sorted[lo]);
}

std::pair<int, int> key(int a, int b) { return {std::min(a, b), std::max(a, b)}; }

}  // namespace

int fitBucket(bool cut, int differing, bool severalPlaces, bool inside) { return cut ? (inside ? 6 : 0) : severalPlaces ? 5 : 1 + std::min(std::max(differing, 0), 3); }

int binomialLimit(int n, double e, double level) {
    e = std::min(std::max(e, 1e-12), 1.0 - 1e-12);
    double c = 0;
    for (int m = 0; m <= n; ++m) {
        c += std::exp(std::lgamma(n + 1.0) - std::lgamma(m + 1.0) - std::lgamma(n - m + 1.0) + m * std::log(e) + (n - m) * std::log(1 - e));
        if (c >= level) return m;
    }
    return n;
}

double poissonLeast(double n, double level) {
    if (!(n > 0)) return 0;
    const auto whole = [&](double w) {
        if (w < 1) return 0.0;
        const auto above = [&](double m) {             // P(w or more events), m <= w: from the largest term up, as far as it matters
            double term = std::exp(w * std::log(m) - m - std::lgamma(w + 1.0)), sum = term;
            for (double i = w + 1; term > sum * 1e-17; ++i) sum += term *= m / i;
            return sum;
        };
        double lo = 0, hi = w;
        for (int it = 0; it < 60; ++it) {
            const double m = 0.5 * (lo + hi);
            (above(m) > 1 - level ? hi : lo) = m;
        }
        return lo;
    };
    const double down = std::floor(n), least = whole(down);
    return n > down ? least + (n - down) * (whole(down + 1) - least) : least;
}

int Sample::kindOf(int a, int b) const {
    const auto dead = [&](int e) { return e >= 0 && e < static_cast<int>(deadEnd.size()) && deadEnd[static_cast<std::size_t>(e)] == 1 ? 1 : 0; };
    return dead(a) + dead(b);
}

double Sample::tailAt(long long f) const {
    if (f <= 0 || tail.empty()) return 1.0;
    return tail[static_cast<std::size_t>(std::min<long long>(f, static_cast<long long>(tail.size()) - 1))];
}

Sample learnSample(const Counts& c) {
    Sample s;
    s.price = c.price > 0 ? c.price : kPrice;
    s.seed = c.seed;
    s.minGap = -c.readLength;
    s.ends = static_cast<double>(c.ends);
    // ---- the library
    const int n = static_cast<int>(c.fragments.size());
    double total = 0;
    for (std::uint64_t h : c.fragments) total += static_cast<double>(h);
    double cum = 0;
    s.reach = std::max(0, n - 1);
    for (int f = 0; f < n; ++f) {
        cum += static_cast<double>(c.fragments[static_cast<std::size_t>(f)]);
        if (total > 0 && cum / total >= 1.0 - 1.0 / (2 * kPrice)) { s.reach = f; break; }
    }
    const int half = std::max(1, s.reach / 50);
    std::vector<double> sm(static_cast<std::size_t>(n), 0.0);
    const int room = std::max(1, std::min(n, 3 * s.reach));
    for (int f = 0; f < n; ++f) {
        double a = 0;
        for (int k = std::max(0, f - half); k <= std::min(n - 1, f + half); ++k) a += static_cast<double>(c.fragments[static_cast<std::size_t>(k)]);
        sm[static_cast<std::size_t>(f)] = a / (2 * half + 1) + (f < room ? 0.5 / room : 0.0);   // no length within three reaches is impossible: half a fragment, spread
    }
    double sum = 0;
    for (double v : sm) sum += v;
    s.pdf.assign(sm.size(), 0.0); s.logPdf.assign(sm.size(), 0.0); s.tail.assign(sm.size(), 0.0);
    for (std::size_t f = 0; f < sm.size(); ++f) { s.pdf[f] = sum > 0 ? sm[f] / sum : 0; s.logPdf[f] = std::log(std::max(s.pdf[f], 1e-300)); }
    double t = 0;
    for (std::size_t f = sm.size(); f-- > 0;) { t += s.pdf[f]; s.tail[f] = t; }
    // ---- where reads stand before an end, and x + y of a false pair
    std::vector<double> px(static_cast<std::size_t>(s.reach) + 2, 0.5);
    for (int x : c.outX) if (x >= 0 && x < static_cast<int>(px.size())) px[static_cast<std::size_t>(x)] += 1;
    px[0] = 0;
    double ps = 0;
    for (double v : px) ps += v;
    for (double& v : px) v /= ps;
    s.falseSpan.assign(2 * px.size() - 1, 0.0);
    for (std::size_t i = 0; i < px.size(); ++i) for (std::size_t j = 0; j < px.size(); ++j) s.falseSpan[i + j] += px[i] * px[j];
    for (double& v : s.falseSpan) v = std::max(v, 1e-12);
    // ---- pairs no molecule can make
    s.impossible = s.reach - s.minGap;
    double phi = 0;
    for (std::size_t i = static_cast<std::size_t>(std::min<long long>(static_cast<long long>(s.falseSpan.size()) - 1, s.impossible + 1LL)); i < s.falseSpan.size(); ++i) phi += s.falseSpan[i];
    phi = std::max(phi, 1.0 / std::max<double>(1.0, static_cast<double>(c.links.size())));
    std::map<std::pair<int, int>, std::pair<double, bool>> at;         // pairs of a pair of ends, any of them impossible
    std::array<double, kFits> ff{};
    std::vector<double> xy;
    for (const Counts::Link& l : c.links) {
        auto& e = at[key(l.a, l.b)];
        e.first += 1;
        xy.push_back(l.x); xy.push_back(l.y);
        if (l.x + l.y > s.impossible) {
            e.second = true;
            if (l.fitA >= 0 && l.fitA < kFits) ff[static_cast<std::size_t>(l.fitA)] += 1;
            if (l.fitB >= 0 && l.fitB < kFits) ff[static_cast<std::size_t>(l.fitB)] += 1;
        }
    }
    double more = 0, seen = 0, fe = 0;
    for (const auto& kv : at) if (kv.second.second) { seen += 1; more += kv.second.first - 1; fe += 1.0 / (1.0 - std::pow(1.0 - phi, kv.second.first)); }
    s.pileUp = (more + 1) / (more + seen + 2);
    s.falseEnds = seen > 0 ? fe + 0.5 : 0.5;
    s.impossibleEnds = seen;
    s.straysInside = (c.deepStrays + 1) / std::max(1.0, c.deepReads);
    ::steady::sort(xy.begin(), xy.end());
    s.anchor = xy.empty() ? c.readLength : static_cast<int>(quantile(xy, 0.01));
    s.readsOfEnd = c.readsOfEnd;
    for (double v : c.readsOfEnd) s.readsSum += v;
    // ---- KINDS. The forecast is what the model states where it is asked (lam0 in pairLogOdds): in proportion to the reads that look out of the two
    // ends, an end without one counted as one read, for the false pair itself would be its read. More than foretold count as seen, with one event
    // more on both sides. Fewer do not count: nearly all that is foretold between dead ends stands where each has one read, and there false
    // pairs are indeed rare; where the ends have more reads they are not, and one factor for both would take them for rarer than they are.
    s.deadEnd = c.deadEnd;
    if (s.byKind()) {
        std::array<double, 2> ends{}, reads{};
        double all = 0;
        for (std::size_t e = 0; e < c.deadEnd.size(); ++e) {
            if (c.deadEnd[e] > 1) continue;
            const std::size_t d = static_cast<std::size_t>(c.deadEnd[e]);
            ends[d] += 1;
            const double r = e < c.readsOfEnd.size() ? c.readsOfEnd[e] : 0.0;
            all += r;
            reads[d] += std::max(r, 1.0);
        }
        s.pairsOfKind = {ends[0] * ends[0] / 2, ends[0] * ends[1], ends[1] * ends[1] / 2};
        const double sum = std::max(all, 1.0);
        const std::array<double, kKinds> share{{reads[0] * reads[0] / (sum * sum), 2 * reads[0] * reads[1] / (sum * sum), reads[1] * reads[1] / (sum * sum)}};
        for (const auto& kv : at) if (kv.second.second) s.falseSeen[static_cast<std::size_t>(s.kindOf(kv.first.first, kv.first.second))] += 1;
        for (std::size_t k = 0; k < kKinds; ++k) {
            const double n = s.falseSeen[k], w = s.falseForetold[k] = seen * share[k];
            s.falseOdds[k] = std::max(1.0, (n + 1) / (w + 1));
        }
    }
    // ---- fit of a read on its contig: true pairs (mate inside) against the pairs no molecule can make
    double ti = 0, fi = 0, anyFit = 0;
    for (int k = 0; k < kFits; ++k) { ti += c.fitInside[static_cast<std::size_t>(k)] + 0.5; fi += ff[static_cast<std::size_t>(k)] + 0.5; anyFit += c.fitInside[static_cast<std::size_t>(k)]; }
    for (int k = 0; k < kFits; ++k)
        s.fit[static_cast<std::size_t>(k)] = anyFit > 0 ? std::log((c.fitInside[static_cast<std::size_t>(k)] + 0.5) / ti) - std::log((ff[static_cast<std::size_t>(k)] + 0.5) / fi) : 0.0;
    // ---- letters
    double cs = 0, q = 0;
    for (double v : c.composition) cs += v;
    for (double v : c.composition) q += cs > 0 ? (v / cs) * (v / cs) : 0.0625;
    s.chanceSame = q;
    s.letterError = std::min(0.2, (c.lettersDiffering + 1) / (c.lettersCompared + kPrice));
    s.chance.assign(static_cast<std::size_t>(std::max(1, c.seed)), 1.0);
    for (std::size_t o = 1; o < s.chance.size(); ++o)
        s.chance[o] = c.decoyTried > 0 ? ((o < c.decoyHits.size() ? c.decoyHits[o] : 0.0) + 0.5) / (c.decoyTried + 1) : std::pow(q, static_cast<double>(o));
    // STRETCH. A stretch of r letters shared with a second place shows itself by the reads from there that begin more than
    // `misread` letters before it and reach more than `misread` letters beyond the end: so many starts out of a read's
    // length (`room`). Every start inside the stretch gives a read that holds u <= r letters and looks like one of the
    // contig's own. So the cut reads of stretch r, divided by their room, are the strangers per letter of hold at
    // every u <= r. Rates are pooled over classes of r (the quantiles of what was seen): events by room.
    {
        const int m = c.misread + 1, top = static_cast<int>(std::min(c.hangCut.size(), c.hangClean.size()));
        double reads = 0;
        for (double v : c.lengths) reads += v;
        std::vector<double> room(static_cast<std::size_t>(std::max(top, 1)), 0.0);
        for (int r = 1; r < top && reads > 0; ++r)
            for (std::size_t n = 0; n < c.lengths.size(); ++n)
                room[static_cast<std::size_t>(r)] += c.lengths[n] / reads * std::max(0, static_cast<int>(n) - r - 2 * m + 1);
        for (int r = 1; r < top; ++r) if (room[static_cast<std::size_t>(r)] >= 1) s.strangerShown = r;      // one start at least
        std::vector<double> seen;
        for (int r = 1; r <= s.strangerShown; ++r)
            for (int k = 0; k < static_cast<int>(std::lround(c.hangCut[static_cast<std::size_t>(r)])); ++k) seen.push_back(r);
        s.strangerSeen = static_cast<double>(seen.size());
        s.stranger.assign(static_cast<std::size_t>(std::max(top, 1)), 0.0);
        if (!seen.empty()) {
            // classes: [edge k, edge k + 1), the first from the shortest stretch seen, the last to the longest that can be shown
            const auto classes = [](const std::vector<double>& sorted, int lo, int hi) {
                std::vector<int> e{lo};
                for (double qq : {0.2, 0.4, 0.6, 0.8}) {
                    const int v = static_cast<int>(std::ceil(quantile(sorted, qq)));
                    if (v > e.back() && v <= hi) e.push_back(v);
                }
                e.push_back(hi + 1);
                return e;
            };
            std::vector<double> rate(static_cast<std::size_t>(top), 0.0);                                   // strangers per letter of stretch
            const std::vector<int> er = classes(seen, static_cast<int>(seen.front()), s.strangerShown);
            for (std::size_t k = 0; k + 1 < er.size(); ++k) {
                double events = 0, rooms = 0;
                for (int r = er[k]; r < er[k + 1]; ++r) { events += c.hangCut[static_cast<std::size_t>(r)]; rooms += room[static_cast<std::size_t>(r)]; }
                for (int r = er[k]; r < er[k + 1]; ++r) rate[static_cast<std::size_t>(r)] = rooms > 0 ? events / rooms : 0.0;
            }
            std::vector<double> clean;
            for (int u = 1; u <= s.strangerShown; ++u)
                for (int k = 0; k < static_cast<int>(std::lround(c.hangClean[static_cast<std::size_t>(u)])); ++k) clean.push_back(u);
            std::vector<double> all(static_cast<std::size_t>(top), 0.0), least(static_cast<std::size_t>(top), 0.0);   // clean reads per letter of hold
            if (!clean.empty()) {
                const std::vector<int> eu = classes(clean, static_cast<int>(clean.front()), s.strangerShown);
                for (std::size_t k = 0; k + 1 < eu.size(); ++k) {
                    double n = 0;
                    for (int u = eu[k]; u < eu[k + 1]; ++u) n += c.hangClean[static_cast<std::size_t>(u)];
                    for (int u = eu[k]; u < eu[k + 1]; ++u) { all[static_cast<std::size_t>(u)] = n / (eu[k + 1] - eu[k]); least[static_cast<std::size_t>(u)] = 0.5 / (eu[k + 1] - eu[k]); }
                }
                for (int u = 1; u < eu.front(); ++u) { all[static_cast<std::size_t>(u)] = all[static_cast<std::size_t>(eu.front())]; least[static_cast<std::size_t>(u)] = least[static_cast<std::size_t>(eu.front())]; }
            }
            double strangers = 0;
            for (int u = s.strangerShown; u >= 1; --u) {
                strangers += rate[static_cast<std::size_t>(u)];
                // the contig's own: what is left of the clean reads, half a read of the class at least
                const double own = std::max(all[static_cast<std::size_t>(u)] - strangers, std::max(least[static_cast<std::size_t>(u)], 1e-9));
                s.stranger[static_cast<std::size_t>(u)] = strangers / own;
            }
        }
    }
    // exact overlaps of dead ends: the sample's own count of true and false ones per length. Where two reads of a thin place overlap is
    // chance, so the true ones are about as many at every length. Where the graph sees an overlap itself it has joined the two reads, and
    // dead ends that share so many letters are rare and of another kind (the graph parted them): the made-up ends say nothing about them,
    // and the cells of the model stay. That length is read off the order of the counts alone, so that their spread does not matter: every
    // length from it on has fewer true ones than every shorter length. With n lengths before and m from it on, counts that are all of
    // one kind fall into that order once in (n + m choose m) cases; the length stands when that is rarer than the price, and of several
    // such lengths the rarest order.
    s.exactOdds.assign(std::max(c.exactPairs.size(), c.exactFalse.size()), 0.0);
    {
        const int top = static_cast<int>(s.exactOdds.size()), first = std::max(c.seed, 0);
        std::vector<double> left(static_cast<std::size_t>(top), 0.0);
        for (int L = first; L < top; ++L) {
            const std::size_t i = static_cast<std::size_t>(L);
            left[i] = std::max((i < c.exactPairs.size() ? c.exactPairs[i] : 0.0) - (i < c.exactFalse.size() ? c.exactFalse[i] : 0.0), 0.0);
        }
        double rarest = 0;
        for (int L = first + 1; L < top; ++L) {
            const double low = *std::min_element(left.begin() + first, left.begin() + L), high = *std::max_element(left.begin() + L, left.end());
            if (!(high < low)) continue;
            const double n = L - first, m = top - L, orders = std::exp(std::lgamma(n + m + 1) - std::lgamma(n + 1) - std::lgamma(m + 1));
            if (orders >= 1 + kPrice && orders > rarest) { rarest = orders; s.exactSight = L; }
        }
        for (int L = first; L < top && (!s.exactSight || L < s.exactSight); ++L) {
            const std::size_t i = static_cast<std::size_t>(L);
            const double n = i < c.exactPairs.size() ? c.exactPairs[i] : 0.0, f = i < c.exactFalse.size() ? c.exactFalse[i] : 0.0;
            const double unit = i < c.exactUnit.size() ? c.exactUnit[i] : 0.0;
            if (n > 0 && unit > 0) s.exactOdds[i] = std::max(n - f, 0.0) / (f + unit);
        }
    }
    std::vector<double> ol;
    for (int o : c.overlapLengths) if (o >= c.seed) ol.push_back(o);
    ::steady::sort(ol.begin(), ol.end());
    if (!ol.empty())
        for (double qq : {0.2, 0.4, 0.6, 0.8}) {
            const double e = quantile(ol, qq);
            if (e > c.seed && (s.lengthEdges.empty() || e > s.lengthEdges.back())) s.lengthEdges.push_back(e);
        }
    return s;
}

int letterCell(const Sample& s, int shared, int differ) {
    if (shared < s.seed) return 0;
    int k = 0;
    for (double e : s.lengthEdges) if (e <= shared) ++k;
    const int mb = differ == 0 ? 0 : (differ <= binomialLimit(shared, s.letterError, sure()) ? 1 : 2);
    return 1 + 3 * k + mb;
}

double strangerOdds(const Sample& s, int hold) {
    const int u = std::max(hold, 1);
    return u > s.strangerShown || u >= static_cast<int>(s.stranger.size()) ? 0.0 : s.stranger[static_cast<std::size_t>(u)];
}

double pairLogOdds(const Sample& s, const State& st, const Candidate& c, int g, bool relative, double* strays, double* should) {
    double v = 0, ns = 0, nb = 2.0 * static_cast<double>(c.pairs.size());
    const long long nf = static_cast<long long>(s.logPdf.size()), nh = static_cast<long long>(s.falseSpan.size());
    if (!c.pairs.empty() && nf > 0 && nh > 0) {
        auto reads = [&](int e) { return e >= 0 && e < static_cast<int>(s.readsOfEnd.size()) ? std::max(s.readsOfEnd[static_cast<std::size_t>(e)], 1.0) : 1.0; };
        const double sum = std::max(s.readsSum, 1.0);
        // a false partner that shares letters is a relative: reads go astray to it far more often than by chance
        const double lam0 = 2 * st.falseEnds * s.falseOdds[static_cast<std::size_t>(s.kindOf(c.a, c.b))] * reads(c.a) * reads(c.b) / (sum * sum) + (relative ? st.rho : 0.0);
        // The molecules as they are (their lengths at this distance, the fit of their reads): against false pairs, whose length
        // is anything; and against a second place that shares the end's letters: its molecules are molecules, they are as long
        // and fit as well. All of them lie within the shared stretch, so the best-held one says how long it has to be, on
        // the one contig or on the other.
        double fits = 0, random = 0;
        int holdA = -1, holdB = -1;
        for (const Pair& p : c.pairs) {
            const long long span = static_cast<long long>(p.x) + p.y;
            fits += s.logPdf[static_cast<std::size_t>(std::min(std::max(span + g, 0LL), nf - 1))] - 0.5 * (std::log(s.tailAt(p.x)) + std::log(s.tailAt(p.y))) + p.fit;
            random += std::log(s.falseSpan[static_cast<std::size_t>(std::min(std::max(span, 0LL), nh - 1))]);
            const int overA = p.hangY > 0 ? p.hangY - g : 0, overB = p.hangX > 0 ? p.hangX - g : 0;       // letters of the other read on this contig
            if (p.holdX >= 0) holdA = std::max(holdA, std::max(p.holdX, overA)); else if (overA > 0) holdA = std::max(holdA, overA);
            if (p.holdY >= 0) holdB = std::max(holdB, std::max(p.holdY, overB)); else if (overB > 0) holdB = std::max(holdB, overB);
        }
        // false pairs: one by chance, every further one at the price of the pile-up seen at false places. A second place: once, with all its molecules.
        const double n = static_cast<double>(c.pairs.size());
        std::vector<double> other{std::log(lam0) + random + (n - 1) * std::log(s.pileUp)};
        for (const int hold : {holdA, holdB}) {
            const double odds = hold >= 0 ? strangerOdds(s, hold) : 0.0;
            if (odds > 0) other.push_back(std::log(odds) + fits);
        }
        v += fits - logSumExp(other) + n * std::log(1 - st.eps);
    }
    for (int side = 0; side < 2; ++side) {
        const std::vector<int>& away = side == 0 ? c.awayA : c.awayB;
        const int far = side == 0 ? c.lengthB : c.lengthA;                // the mate should stand in the partner (beta) and does not
        for (int x : away) {
            const long long d = static_cast<long long>(x) + g;
            const double beta = std::min(1.0, std::max(0.0, (s.tailAt(d + s.anchor) - s.tailAt(d + far)) / s.tailAt(x)));
            v += std::log(1 - beta * (1 - st.eps));
            ns += beta; nb += beta;
        }
    }
    if (strays) *strays = ns;
    if (should) *should = nb;
    return v;
}

void weigh(const Sample& s, const State& st, std::vector<Candidate>& cs, bool verdicts, int threads) {
    const int span = s.reach - s.minGap + 1;
    auto logPsi = [&](int g) {
        const int i = std::min(std::max(g - s.minGap, 0), span - 1);
        return std::log(std::max(i < static_cast<int>(st.psi.size()) ? st.psi[static_cast<std::size_t>(i)] : 0.0, 1e-300));
    };
    std::array<double, kKinds> noneOdds;
    noneOdds.fill(2 * st.T[0] / ((1 - st.share) * s.ends * s.ends));
    if (s.byKind()) for (std::size_t k = 0; k < kKinds; ++k) noneOdds[k] = s.pairsOfKind[k] > 0 ? st.near[k] / ((1 - st.share) * s.pairsOfKind[k]) : noneOdds[k];
    std::set<std::pair<int, int>> found;
    for (Candidate& c : cs) { c.cell = c.gapKnown ? letterCell(s, c.shared, c.differ) : 0; if (c.cell > 0) found.insert({c.a, c.b}); }
    const auto one = [&](Candidate& c) {                                  // looks at this candidate alone
        c.logOdds = kNever; c.gapMean = c.gapSd = c.letters = c.strays = c.should = 0;
        if (c.behind) return;
        const bool relative = found.count({c.a, c.b}) > 0;
        const double logNone = std::log(noneOdds[static_cast<std::size_t>(s.kindOf(c.a, c.b))]);
        if (c.gapKnown) {
            if (c.cell > 0) {
                // the share of true ones in its kind: among those without a verdict of their own, if it has none itself
                const bool quiet = verdicts && c.misread >= 0 && !c.little && c.otherA + c.otherB == 0 && st.Tq.size() == st.T.size() && st.Fq.size() == st.F.size();
                const std::vector<double> &T = quiet ? st.Tq : st.T, &F = quiet ? st.Fq : st.F;
                c.letters = std::log(T[static_cast<std::size_t>(c.cell)] / ((1 - st.share) * F[static_cast<std::size_t>(c.cell)]));
                // where the sample itself says that an overlap of so many letters between dead ends is right at the price, its count stands
                const double own = c.exact && c.shared >= 0 && c.shared < static_cast<int>(s.exactOdds.size()) ? s.exactOdds[static_cast<std::size_t>(c.shared)] : 0.0;
                if (own >= s.exactPrice()) c.letters = std::max(c.letters, std::log(own));
            }
            else                                                          // a few letters meet, seen only because a pair pointed here
                c.letters = logPsi(c.gap) + logNone + c.shared * std::log(1 - s.letterError)
                            - std::log(s.chance[static_cast<std::size_t>(std::min(c.shared, static_cast<int>(s.chance.size()) - 1))]);
            if (verdicts) {
                c.letters += std::min(c.misread, 0.0);                    // letters that differ with good molecules behind both: two copies
                if (c.little) c.letters = std::min(c.letters, 0.0);       // letters that lie over themselves do not speak for the partner
            }
            c.logOdds = c.letters + pairLogOdds(s, st, c, c.gap, relative, &c.strays, &c.should);
            c.gapMean = c.gap;
            return;
        }
        if (c.pairs.empty()) return;
        std::vector<double> v; std::vector<double> ns, nb;
        const int g0 = std::max(s.minGap, c.beyond - s.seed + 1);       // distances at which the search would not have seen an overlap
        for (int g = g0; g <= s.reach; ++g) {
            const int ov = std::max(0, c.beyond - g);                   // letters that would meet there: they must hold a misread letter
            double a = 0, b = 0;
            v.push_back(logPsi(g) + logNone + (ov > 0 ? std::log(std::max(1 - std::pow(1 - s.letterError, ov), 1e-12)) : 0.0)
                        + pairLogOdds(s, st, c, g, relative, &a, &b));
            ns.push_back(a); nb.push_back(b);
        }
        if (v.empty()) return;
        c.logOdds = logSumExp(v);
        if (!std::isfinite(c.logOdds)) return;
        std::size_t best = 0; double mu = 0, m2 = 0;
        for (std::size_t k = 0; k < v.size(); ++k) {
            if (v[k] > v[best]) best = k;
            const double pr = std::exp(v[k] - c.logOdds), g = g0 + static_cast<double>(k);
            mu += pr * g; m2 += pr * g * g;
        }
        c.gapMean = mu; c.gapSd = std::sqrt(std::max(0.0, m2 - mu * mu)); c.strays = ns[best]; c.should = nb[best];
    };
    constexpr std::size_t kBlock = 32;
    secondlayer::parallel((cs.size() + kBlock - 1) / kBlock, threads, [&](std::size_t b) {
        for (std::size_t i = b * kBlock; i < std::min(cs.size(), (b + 1) * kBlock); ++i) one(cs[i]);
    });
    std::map<int, std::vector<std::size_t>> arrays;
    for (std::size_t i = 0; i < cs.size(); ++i) if (cs[i].gapKnown && !cs[i].behind && cs[i].array >= 0) arrays[cs[i].array].push_back(i);
    for (auto& kv : arrays) {                                             // the letters of a tandem array fit at several distances alike
        std::vector<std::size_t> ok;
        for (std::size_t i : kv.second) if (std::isfinite(cs[i].logOdds)) ok.push_back(i);
        if (ok.size() < 2) continue;
        double best = kNever;
        for (std::size_t i : ok) best = std::max(best, cs[i].letters);
        for (std::size_t i : ok) cs[i].logOdds += best - cs[i].letters - std::log(static_cast<double>(ok.size()));
    }
}

void posteriors(std::vector<Candidate>& cs, bool verdicts) {
    std::map<int, double> tot;
    std::map<std::pair<int, int>, double> pair;
    std::vector<double> w(cs.size(), 0.0);
    for (std::size_t i = 0; i < cs.size(); ++i) {
        w[i] = std::isfinite(cs[i].logOdds) ? std::exp(std::min(cs[i].logOdds, 700.0)) : 0.0;
        // an echo: the same two ends at another distance fit the letters as well, with the same weight (it is a neighbour all the same)
        const double all = w[i] * (1 + (cs[i].gapKnown ? std::max(cs[i].echo, 0) + (verdicts && cs[i].little ? 1 : 0) : 0));
        tot[cs[i].a] += all; tot[cs[i].b] += all; pair[{cs[i].a, cs[i].b}] += all;
    }
    for (std::size_t i = 0; i < cs.size(); ++i) {
        const double pw = pair[{cs[i].a, cs[i].b}];
        // a third end that shows the shared letters as well is one more partner the letters allow; what the pairs add is this pair's alone
        const double third = verdicts && cs[i].gapKnown && std::isfinite(cs[i].logOdds) ? std::exp(std::min(cs[i].letters, 700.0)) : 0.0;
        const double ra = std::min(std::max(tot[cs[i].a] - pw, 0.0) + std::max(cs[i].otherA, 0) * third, 1e150);
        const double rb = std::min(std::max(tot[cs[i].b] - pw, 0.0) + std::max(cs[i].otherB, 0) * third, 1e150);
        const double den = pw + (1 + ra) * (1 + rb);
        cs[i].p = w[i] / den; cs[i].pPair = pw / den;
    }
}

State fit(const Sample& s, std::vector<Candidate>& cs, int rounds, int threads) {
    State st;
    const int nc = s.cells(), span = s.reach - s.minGap + 1;
    st.T.assign(static_cast<std::size_t>(nc), 1.0); st.F.assign(static_cast<std::size_t>(nc), 1.0);
    st.Tq = st.T; st.Fq = st.F;
    st.T[0] = 0.25 * s.ends;                                             // start: half of the ends have a neighbour whose letters do not meet
    // the neighbours of each kind, against the same number of them spread evenly: more count as far as the price allows, and one less than was counted, as
    // the pair that is asked may be one of them; fewer count as counted, and half a one
    const auto share = [&](const std::array<double, kKinds>* counted) {
        for (std::size_t k = 0; s.byKind() && k < kKinds; ++k) {
            const double even = st.T[0] * s.pairsOfKind[k] / std::max(s.ends * s.ends / 2, 1.0);
            st.near[k] = counted ? std::max(std::min(even, (*counted)[k] + 0.5), poissonLeast((*counted)[k] - 1, sure())) : even;
        }
    };
    share(nullptr);
    st.psi.assign(static_cast<std::size_t>(std::max(1, span)), 1.0 / std::max(1, span));
    st.eps = s.straysInside; st.share = 0.3; st.falseEnds = s.falseEnds; st.rho = 0;
    std::set<std::pair<int, int>> seenPair;
    std::vector<char> first(cs.size(), 0), imp(cs.size(), 0);
    for (std::size_t i = 0; i < cs.size(); ++i) {
        first[i] = seenPair.insert({cs[i].a, cs[i].b}).second;
        for (const Pair& p : cs[i].pairs) if (p.x + p.y > s.impossible) imp[i] = 1;
    }
    const int box = std::max(3, s.reach / 10);
    for (int it = 0; it <= rounds; ++it) {
        weigh(s, st, cs, true, threads); posteriors(cs);
        if (it == rounds) break;
        std::set<std::pair<int, int>> found;
        for (const Candidate& c : cs) if (c.cell > 0) found.insert({c.a, c.b});
        double sp = 0, sStray = 0, sShould = 0, impTrue = 0, fo = 0, foPair = 0;
        std::vector<double> T(static_cast<std::size_t>(nc), 0.0), N(static_cast<std::size_t>(nc), 0.0), hist(static_cast<std::size_t>(span), 0.0);
        std::vector<double> Tq(static_cast<std::size_t>(nc), 0.0), Nq(static_cast<std::size_t>(nc), 0.0);
        std::array<double, kKinds> near{};
        for (std::size_t i = 0; i < cs.size(); ++i) {
            const Candidate& c = cs[i];
            sp += c.p; sStray += c.p * c.strays; sShould += c.p * c.should;
            if (c.behind) continue;
            T[static_cast<std::size_t>(c.cell)] += c.p; N[static_cast<std::size_t>(c.cell)] += 1;
            if (c.misread >= 0 && !c.little && c.otherA + c.otherB == 0) { Tq[static_cast<std::size_t>(c.cell)] += c.p; Nq[static_cast<std::size_t>(c.cell)] += 1; }
            if (c.cell == 0) near[static_cast<std::size_t>(s.kindOf(c.a, c.b))] += c.p;
            if (c.cell == 0 && c.p > 0 && std::isfinite(c.logOdds))
                hist[static_cast<std::size_t>(std::min(std::max(static_cast<int>(std::lround(c.gapMean)) - s.minGap, 0), span - 1))] += c.p;
            if (first[i]) {
                impTrue += c.pPair * imp[i];
                if (found.count({c.a, c.b})) { fo += 1 - c.pPair; foPair += (1 - c.pPair) * (c.pairs.empty() ? 0.0 : 1.0); }
            }
        }
        st.share = std::min(0.95, std::max(0.01, 2 * sp / std::max(1.0, s.ends)));
        double tAll = 0, nAll = 0;
        for (int k = 1; k < nc; ++k) { tAll += T[static_cast<std::size_t>(k)]; nAll += N[static_cast<std::size_t>(k)]; }
        const double r = (tAll + 0.5) / (nAll + 1);                      // every cell leans on all overlaps together with the weight of one candidate
        for (int k = 1; k < nc; ++k) { st.T[static_cast<std::size_t>(k)] = T[static_cast<std::size_t>(k)] + r; st.F[static_cast<std::size_t>(k)] = N[static_cast<std::size_t>(k)] - T[static_cast<std::size_t>(k)] + (1 - r); }
        for (int k = 1; k < nc; ++k) { st.Tq[static_cast<std::size_t>(k)] = Tq[static_cast<std::size_t>(k)] + r; st.Fq[static_cast<std::size_t>(k)] = Nq[static_cast<std::size_t>(k)] - Tq[static_cast<std::size_t>(k)] + (1 - r); }
        st.T[0] = T[0] + 0.5;
        share(&near);
        st.eps = std::max(s.straysInside, (sStray + 1) / (sShould + 2));
        double ds = 0;
        std::vector<double> dens(static_cast<std::size_t>(span), 0.0);
        for (int i = 0; i < span; ++i) {                                 // numpy.convolve(hist, ones(box), 'same')
            double a = 0;
            for (int k = 0; k < box; ++k) { const int j = i + (box - 1) / 2 - k; if (j >= 0 && j < span) a += hist[static_cast<std::size_t>(j)]; }
            dens[static_cast<std::size_t>(i)] = a + 0.5 / span; ds += dens[static_cast<std::size_t>(i)];
        }
        for (int i = 0; i < span; ++i) st.psi[static_cast<std::size_t>(i)] = dens[static_cast<std::size_t>(i)] / ds;
        st.falseEnds = s.falseEnds * std::max(0.5, s.impossibleEnds - impTrue) / std::max(1.0, s.impossibleEnds);
        st.rho = (foPair + 0.5) / (fo + 1);
    }
    return st;
}

bool sameArray(const Sample& s, const std::string& endText, int overlap1, int overlap2) {
    const int d = std::abs(overlap1 - overlap2), big = std::max(overlap1, overlap2);
    if (d == 0 || std::min(overlap1, overlap2) < 1 || big > static_cast<int>(endText.size())) return false;
    const std::string u = endText.substr(endText.size() - static_cast<std::size_t>(big));
    const int tot = big - d;
    int same = 0;
    for (int i = 0; i < tot; ++i) same += std::toupper(static_cast<unsigned char>(u[static_cast<std::size_t>(i)])) == std::toupper(static_cast<unsigned char>(u[static_cast<std::size_t>(i + d)]));
    return tot >= 1 && tot - same <= binomialLimit(tot, s.letterError, sure())
           && s.chance[static_cast<std::size_t>(std::min(tot, static_cast<int>(s.chance.size()) - 1))] < 1.0 / (1.0 + kPrice);
}

bool twins(const Sample& s, const std::string& outA, const std::string& outOther) {
    const std::size_t m = std::min(outA.size(), outOther.size());
    int k = 0, differ = 0;
    for (std::size_t i = 0; i < m; ++i) {
        const char x = static_cast<char>(std::toupper(static_cast<unsigned char>(outA[outA.size() - m + i])));
        const char y = static_cast<char>(std::toupper(static_cast<unsigned char>(outOther[outOther.size() - m + i])));
        const bool lx = x == 'A' || x == 'C' || x == 'G' || x == 'T', ly = y == 'A' || y == 'C' || y == 'G' || y == 'T';
        if (lx && ly) { ++k; differ += x != y; }
    }
    return k >= s.seed && differ <= binomialLimit(k, s.letterError, sure());
}

std::string mergeOverlap(const std::string& endA, const std::string& startB, int overlap) {
    std::string out;
    if (overlap <= 0 || overlap > static_cast<int>(endA.size()) || overlap > static_cast<int>(startB.size())) return out;
    for (int i = 0; i < overlap; ++i) {
        const char x = static_cast<char>(std::toupper(static_cast<unsigned char>(endA[endA.size() - static_cast<std::size_t>(overlap) + static_cast<std::size_t>(i)])));
        const char y = static_cast<char>(std::toupper(static_cast<unsigned char>(startB[static_cast<std::size_t>(i)])));
        out.push_back(x == y && (x == 'A' || x == 'C' || x == 'G' || x == 'T') ? x : 'N');   // a letter only where both texts show the same one
    }
    return out;
}

}  // namespace evidence
}  // namespace ts
