#include "rival_cert.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>

namespace ts {
namespace rival {
namespace {

// Reads are at most 65535 bases (SameFragment::lenF): a read whose midpoint is at or after `x`
// starts no earlier than x - kMaxHalfRead.
constexpr int kMaxHalfRead = 32768;

bool inAny(const std::vector<Interval>& v, int origin, int x) {
    for (const Interval& i : v)
        if (x >= origin + i.lo && x < origin + i.hi) return true;
    return false;
}

std::vector<SameFragment>::const_iterator firstAtOrAfter(const std::vector<SameFragment>& frags, int pos) {
    SameFragment key;
    key.pos = pos;
    key.apparent = INT32_MIN;
    return std::lower_bound(frags.begin(), frags.end(), key);
}

}  // namespace

int chainTrigger(uint32_t ownChain, uint32_t pickChain, uint32_t rivalChain, const std::vector<uint64_t>& chain,
                 size_t jp, size_t jq, uint64_t tP, uint64_t tQ) {
    if (pickChain == UINT32_MAX || pickChain == ownChain || rivalChain != pickChain) return 0;
    if (jp >= chain.size() || jq >= chain.size() || jp == jq) return 0;
    if ((tP >> 1) == (tQ >> 1) || (chain[jp] >> 1) != (tP >> 1) || (chain[jq] >> 1) != (tQ >> 1)) return 0;
    int dir = 0;
    if (chain[jp] == tP && jp == 0) dir = 1;
    else if ((chain[jp] ^ 1) == tP && jp + 1 == chain.size()) dir = -1;
    else return 0;   // the pick is not the chain end facing the nominating end
    if (dir == 1 ? (jq <= jp || chain[jq] != tQ) : (jq >= jp || (chain[jq] ^ 1) != tQ)) return 0;
    return dir;
}

bool isWrap(const SameFragment& f, int period, int minPlausible, int maxPlausible) {
    const long a = f.apparent;
    if (!(a < static_cast<long>(std::max(f.lenF, f.lenR)) - kWrapSlack)) return false;
    const long implied = static_cast<long>(period) + a;
    return implied >= minPlausible && implied <= maxPlausible;
}

int wrapCount(const std::vector<SameFragment>& frags, int period, int minPlausible, int maxPlausible) {
    int n = 0;
    for (const SameFragment& f : frags)
        if (isWrap(f, period, minPlausible, maxPlausible)) ++n;
    return n;
}

int virtualWrapCount(const std::vector<SameFragment>& frags, int y, int lenU, int period, int minPlausible,
                     int maxPlausible) {
    int n = 0;
    for (auto it = firstAtOrAfter(frags, y); it != frags.end() && it->pos < y + lenU; ++it) {
        const SameFragment& f = *it;
        if (static_cast<long>(f.pos) + f.lenF > static_cast<long>(y) + lenU) continue;   // forward read inside the first copy
        const long e2 = static_cast<long>(f.pos) + f.apparent;
        if (e2 - f.lenR < static_cast<long>(y) + period || e2 > static_cast<long>(y) + period + lenU) continue;
        if (f.apparent < minPlausible || f.apparent > maxPlausible) continue;             // a fragment the library produces
        if (static_cast<long>(f.apparent) - period < static_cast<long>(std::max(f.lenF, f.lenR)) - kWrapSlack) ++n;
    }
    return n;
}

int wrapNoiseCount(const std::vector<SameFragment>& frags, int lenU, int period, int minPlausible, int maxPlausible) {
    int n = 0;
    for (const SameFragment& f : frags)
        if (isWrap(f, period, minPlausible, maxPlausible) && std::labs(static_cast<long>(f.apparent)) < lenU) ++n;
    return n;
}

double logPoisson(double n, double mean) {
    if (!(mean > 0)) return n > 0 ? -INFINITY : 0.0;
    return n * std::log(mean) - mean - std::lgamma(n + 1.0);
}

double logNegBin(double n, double r, double m) {
    if (!(m > 0) || !(r > 0)) return n > 0 ? -INFINITY : 0.0;
    return std::lgamma(n + r) - std::lgamma(r) - std::lgamma(n + 1.0) + r * std::log(r / (r + m)) +
           n * std::log(m / (r + m));
}

double logSignalPlusNoise(double n, double r, double m, double nu) {
    if (!(nu > 0)) return logNegBin(n, r, m);
    if (!(m > 0) || !(r > 0)) return logPoisson(n, nu);
    const long total = std::lround(std::max(0.0, n));
    double top = -INFINITY;
    std::vector<double> terms(static_cast<size_t>(total) + 1);
    for (long j = 0; j <= total; ++j) {
        const double t = logNegBin(static_cast<double>(j), r, m) + logPoisson(static_cast<double>(total - j), nu);
        terms[static_cast<size_t>(j)] = t;
        top = std::max(top, t);
    }
    if (!std::isfinite(top)) return -INFINITY;
    double sum = 0;
    for (const double t : terms) sum += std::exp(t - top);
    return top + std::log(sum);
}

void controlMoments(const std::vector<double>& counts, double& mean, double& shape) {
    mean = 0;
    shape = kMaxShape;
    if (counts.empty()) return;
    double m = 0, var = 0;
    for (double x : counts) m += x;
    m /= static_cast<double>(counts.size());
    if (counts.size() >= 2) {
        for (double x : counts) var += (x - m) * (x - m);
        var /= static_cast<double>(counts.size() - 1);
    }
    mean = std::max(m, 0.5 / (static_cast<double>(counts.size()) + 1.0));
    shape = (var > m && m > 0) ? m * m / (var - m) : kMaxShape;
    shape = std::min(kMaxShape, std::max(kMinShape, shape));
}

LoopVerdict decideLoop(const LoopEvidence& e, double alpha, int minControls) {
    LoopVerdict v;
    if (e.controls < minControls) { v.reason = "few_controls"; return v; }
    const double mu = std::min(1.0, std::max(0.0, e.scale)) * std::min(1.0, std::max(0.0, e.exposure)) * e.lambda;
    if (!(mu > 0)) { v.reason = "no_expectation"; return v; }
    const double nu = std::max(e.nu, kNoiseFloor);
    const double shape = std::min(kMaxShape, std::max(kMinShape, e.shape));
    const double w = static_cast<double>(std::max(0, e.wrap));
    // A second copy shows its wrap fragments and the noise: the sum of the two counts.
    const double l0 = logPoisson(w, nu), l1 = logSignalPlusNoise(w, shape, mu, nu);
    v.posterior = 1.0 / (1.0 + std::exp(l1 - l0));
    const bool decisive = v.posterior >= 1.0 - alpha;
    const bool quiet = nu <= kMaxNoiseShare * mu;
    v.refuted = decisive && quiet;
    v.reason = v.refuted ? "refuted" : decisive ? "noise_not_small" : "posterior_not_decisive";
    return v;
}

OwnCopyVerdict decideOwnCopy(const OwnCopyEvidence& e, double alpha, int minControls) {
    OwnCopyVerdict v;
    if (e.controls < minControls) return v;
    double more = 0;                                         // log odds of another copy
    if (e.depthShape > 0 && e.depth > 0) more += e.depthShape * (e.depth / 2 - std::log(2.0));      // gamma densities of the depth, around two and around one
    for (const OwnCopyEvidence::Count* c : {&e.pairs, &e.reads}) {
        const double nu = std::max(c->nu, kNoiseFloor);
        more += logSignalPlusNoise(c->seen, std::min(kMaxShape, std::max(kMinShape, c->shape)), c->lambda * e.rate / 2, nu) - logPoisson(c->seen, nu);
    }
    v.posterior = 1 / (1 + std::exp(more));
    v.none = v.posterior >= 1 - alpha;
    return v;
}

double relativeShape(const std::vector<double>& x) {
    if (x.size() < 2) return 0;
    const double n = static_cast<double>(x.size());
    double mean = 0, sum = 0, square = 0;
    for (const double v : x) mean += v / n;
    if (!(mean > 0)) return 0;
    for (const double v : x) { const double d = (v / mean - 1) * (v / mean - 1); sum += d; square += d * d; }
    const double wide = sum / n + std::sqrt(std::max(0.0, square / n - sum / n * sum / n) / n);
    return wide > 0 ? std::min(kMaxShape, 1 / wide) : kMaxShape;
}

int insideWrapCount(const std::vector<SameFragment>& frags, int lenU, int period, int minPlausible, int maxPlausible) {
    int n = 0;
    for (const SameFragment& f : frags) {
        const long end = static_cast<long>(f.pos) + f.apparent;
        n += f.pos >= 0 && f.pos + f.lenF <= lenU && end - f.lenR >= 0 && end <= lenU && isWrap(f, period, minPlausible, maxPlausible);
    }
    return n;
}

int virtualThreadCount(const std::vector<SameFragment>& frags, int y, int lenU, int shared, int period, int word, int minPlausible, int maxPlausible) {
    const int lo = std::max(0, shared + 1 - word), hi = std::min(lenU, lenU - shared + word - 1);      // where the words that only U has lie
    if (hi - lo <= word) return 0;
    const long last = static_cast<long>(y) + hi - word - 1, first = static_cast<long>(y) + period + lo + word + 1, end = static_cast<long>(y) + period + lenU;
    const auto runs = [&](long from, long to) { return from >= y && from <= last && to >= first && to <= end; };
    int n = 0;
    for (auto it = firstAtOrAfter(frags, y - maxPlausible); it != frags.end() && it->pos <= last; ++it) {
        if (it->apparent < minPlausible || it->apparent > maxPlausible) continue;
        const long f = it->pos, r = f + it->apparent;
        n += runs(f, f + it->lenF) || runs(r - it->lenR, r);
    }
    return n;
}

bool offsetIdentity(long interRival, long interPick, long chainOffset, long* diff) {
    const long d = interRival - (interPick + chainOffset);
    if (diff) *diff = d;
    if (chainOffset <= 0) return false;
    const double tol = std::max(static_cast<double>(kOffsetTolBp), kOffsetTolFraction * static_cast<double>(chainOffset));
    return static_cast<double>(std::labs(d)) <= tol;
}

int virtualPairCount(const std::vector<SameFragment>& frags, int origin, const std::vector<Interval>& left,
                     const std::vector<Interval>& right, int minPlausible, int maxPlausible) {
    if (left.empty() || right.empty()) return 0;
    int lo = left.front().lo, hi = left.front().hi;
    for (const Interval& i : left) { lo = std::min(lo, i.lo); hi = std::max(hi, i.hi); }
    int n = 0;
    const long first = static_cast<long>(origin) + lo - kMaxHalfRead;
    for (auto it = firstAtOrAfter(frags, static_cast<int>(std::max<long>(first, INT32_MIN)));
         it != frags.end() && it->pos < origin + hi; ++it) {
        const SameFragment& f = *it;
        if (f.apparent < minPlausible || f.apparent > maxPlausible) continue;
        const int midF = f.pos + f.lenF / 2;
        if (!inAny(left, origin, midF)) continue;
        const int midR = f.pos + f.apparent - f.lenR / 2;
        if (inAny(right, origin, midR)) ++n;
    }
    return n;
}

double posteriorAdjacent(const PairEvidence& e) {
    const double mu = std::min(1.0, std::max(0.0, e.scale)) * e.lambda;
    if (!(mu > 0)) return 0.5;
    const double nu = std::max(e.nu, kNoiseFloor);
    const double shape = std::min(kMaxShape, std::max(kMinShape, e.shape));
    const double n = std::max(0.0, e.n);
    const double lAdj = logSignalPlusNoise(n, shape, mu, nu), lDet = logPoisson(n, nu);
    return 1.0 / (1.0 + std::exp(lDet - lAdj));
}

bool noiseSmall(const PairEvidence& e) {
    const double mu = std::min(1.0, std::max(0.0, e.scale)) * e.lambda;
    return mu > 0 && std::max(e.nu, kNoiseFloor) <= kMaxNoiseShare * mu;
}

ChainVerdict decideChain(const ChainEvidence& e, double alpha, int minControls) {
    ChainVerdict v;
    if (!e.pickSingleCopy) { v.reason = "pick_not_single_copy"; return v; }
    if (!e.hasArm) { v.reason = "no_alternative_arm"; return v; }
    if (e.pick.controls < minControls || e.armFrom.controls < minControls || e.armRival.controls < minControls) {
        v.reason = "few_controls";
        return v;
    }
    v.pPick = posteriorAdjacent(e.pick);
    v.pArmFrom = 1.0 - posteriorAdjacent(e.armFrom);
    v.pArmRival = 1.0 - posteriorAdjacent(e.armRival);
    v.pJoint = v.pPick * v.pArmFrom * v.pArmRival;
    // Without an expectation there is no evidence either way: posteriorAdjacent() is 0.5 and
    // neither "adjacent" nor "detached" is decisive.
    if (!(v.pPick >= 1.0 - alpha)) { v.reason = "pick_adjacency_not_decisive"; return v; }
    if (!(v.pArmFrom >= 1.0 - alpha)) { v.reason = "arm_not_detached_from_source"; return v; }
    if (!(v.pArmRival >= 1.0 - alpha)) { v.reason = "arm_not_detached_from_rival"; return v; }
    // A decisive-looking posterior under a noise rate that is not small against the
    // expectation rests on the noise model alone.
    if (!noiseSmall(e.pick) || !noiseSmall(e.armFrom) || !noiseSmall(e.armRival)) { v.reason = "noise_not_small"; return v; }
    // The certificate is wrong when any one of the three is: all of them must hold together.
    if (!(v.pJoint >= 1.0 - alpha)) { v.reason = "joint_posterior_not_decisive"; return v; }
    v.subsumed = true;
    v.reason = "subsumed";
    return v;
}

size_t applyCertificates(std::vector<double>& scores, const std::vector<uint64_t>& terminals, size_t pick,
                         const std::vector<uint8_t>& certified, double tieRatio, std::vector<uint8_t>& removed,
                         double& second) {
    const size_t n = scores.size();
    removed.assign(n, 0);
    size_t terminalsRemoved = 0;
    if (pick < n && terminals.size() == n && certified.size() == n) {
        const double best = scores[pick];
        auto nearTied = [&](size_t i) { return scores[i] > 0 && scores[i] * tieRatio >= best; };
        std::vector<uint8_t> seen(n, 0);
        for (size_t i = 0; i < n; ++i) {
            if (seen[i] || i == pick || terminals[i] == terminals[pick]) continue;
            // Every route to this terminal: the near-tied ones must all be certified.
            bool any = false, all = true;
            for (size_t j = i; j < n; ++j) {
                if (j == pick || terminals[j] != terminals[i]) continue;
                seen[j] = 1;
                if (!nearTied(j)) continue;
                any = true;
                if (!certified[j]) all = false;
            }
            if (!any || !all) continue;
            ++terminalsRemoved;
            for (size_t j = i; j < n; ++j)
                if (j != pick && terminals[j] == terminals[i] && nearTied(j)) removed[j] = 1;
        }
        for (size_t i = 0; i < n; ++i)
            if (removed[i]) scores[i] = 0;
    }
    second = -1;
    for (size_t i = 0; i < n; ++i)
        if (i != pick && scores[i] > second) second = scores[i];
    return terminalsRemoved;
}

}  // namespace rival
}  // namespace ts
