// RJ: all repeats of the genome solved together; see repeat_joint.h.
//
// Part 1 is the solver (its prototype, unchanged but for its namespace, the
// text of the learned numbers and the constant below that used to come from the environment). Part 2 makes
// its tables from the graph and the reads; part 3 applies the answers to the resolver's chains.
#include "repeat_joint.h"
#include "worker_pool.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>

#include "steady_random.h"
#include "steady_sort.h"

namespace ts {
namespace rjoint {

// ==== part 1: the solver ===========================================================================
namespace {
// Repeat resolver: counts AND fragment lengths, everything learned from this one input.
// true connection : negative binomial count (mean L * reach^beta), lengths as in the library
// false connection: thin background (own count and length shape) or, with share w, a tight group of
//                   displaced lengths. reach = how many fragments can cross a repeat of this length.
// Nine numbers are learned by MCMC and the answer is averaged over them. Length model: pasted solution.
namespace rl {

constexpr double kNegInf = -1e300;
constexpr double kDecisionThreshold = 100.0 / 101.0;

inline double logSumExp(double a, double b) {
    if (a <= kNegInf) return b;
    if (b <= kNegInf) return a;
    if (a < b) std::swap(a, b);
    const double d = b - a;
    if (d < -700.0) return a;
    return a + std::log1p(std::exp(d));
}

inline double logGammaSafe(double x) {
    return std::lgamma(std::max(x, 1e-12));
}

inline double clampProb(double p) {
    if (!std::isfinite(p)) return 0.0;
    if (p < 0.0) return 0.0;
    if (p > 1.0) return 1.0;
    return p;
}

// Negative Binomial log-PMF parameterized by mean mu > 0 and dispersion r > 0.
// As r -> infinity, approaches Poisson(mu).
// Small r captures heavy-tailed / bursty counts (e.g., chimeric false hotspots).
inline double negBinLogPmf(int k, double mu, double r) {
    if (k < 0) return kNegInf;
    mu = std::max(mu, 1e-9);
    r = std::max(r, 1e-4);
    if (r > 1e6) {
        // Poisson limit for numerical stability
        return k * std::log(mu) - mu - logGammaSafe(k + 1.0);
    }
    const double p = r / (r + mu);
    const double q = mu / (r + mu);
    double val = logGammaSafe(k + r) - logGammaSafe(r) - logGammaSafe(k + 1.0)
                 + r * std::log(std::max(p, 1e-300))
                 + k * std::log(std::max(q, 1e-300));
    return std::isfinite(val) ? val : kNegInf;
}

// Weighted method-of-moments fit for Negative Binomial (mu, r).
inline void fitNegBinMoM(double sumW, double sumWK, double sumWK2,
                         double& muOut, double& rOut,
                         double priorMu, double priorWeight) {
    const double w = sumW + priorWeight;
    const double mean = (sumWK + priorWeight * priorMu) / std::max(w, 1e-12);
    muOut = std::max(mean, 1e-6);

    if (sumW < 2.0) {
        rOut = 2.0;
        return;
    }
    const double rawMean = sumWK / sumW;
    const double var = std::max(0.0, sumWK2 / sumW - rawMean * rawMean);
    if (var <= rawMean + 1e-6) {
        // Underdispersed or Poisson-like
        rOut = 1e4;
    } else {
        const double rEst = (rawMean * rawMean) / (var - rawMean);
        rOut = std::min(std::max(rEst, 0.05), 1e4);
    }
}

// Smoothed histogram density & survival function for fragment lengths.
class LengthModel {
public:
    bool valid() const { return valid_; }

    void fit(const std::vector<int>& rawLengths, int numBins = 256) {
        valid_ = false;
        std::vector<int> vals;
        vals.reserve(rawLengths.size());
        for (int v : rawLengths) {
            if (v > 0) vals.push_back(v);
        }
        if (vals.empty()) return;

        ::steady::sort(vals.begin(), vals.end());
        minLen_ = static_cast<double>(vals.front());
        maxLen_ = static_cast<double>(vals.back());
        if (maxLen_ <= minLen_) {
            maxLen_ = minLen_ + 1.0;
        }
        // Extend upper tail slightly for smooth extrapolation
        const double range = maxLen_ - minLen_;
        lo_ = std::max(0.0, minLen_ - 0.05 * range);
        hi_ = maxLen_ + 0.15 * range;
        numBins_ = std::max(32, numBins);
        binWidth_ = (hi_ - lo_) / numBins_;

        // Empirical histogram
        std::vector<double> hist(numBins_, 0.0);
        for (int v : vals) {
            int b = binIndex(static_cast<double>(v));
            hist[b] += 1.0;
        }

        // Silverman's rule of thumb for Gaussian smoothing bandwidth
        double sum = 0.0, sum2 = 0.0;
        for (int v : vals) {
            double d = static_cast<double>(v);
            sum += d;
            sum2 += d * d;
        }
        const double n = static_cast<double>(vals.size());
        const double mean = sum / n;
        const double sd = std::sqrt(std::max(1.0, sum2 / n - mean * mean));
        const double bw = std::max(binWidth_, 1.06 * sd * std::pow(n, -0.2));
        const double sigmaBins = bw / binWidth_;

        // Convolve with truncated Gaussian kernel
        std::vector<double> smooth(numBins_, 0.0);
        const int radius = std::min(numBins_, std::max(1, static_cast<int>(std::ceil(3.0 * sigmaBins))));
        std::vector<double> kernel(2 * radius + 1, 0.0);
        double kSum = 0.0;
        for (int d = -radius; d <= radius; ++d) {
            double z = d / std::max(sigmaBins, 1e-6);
            kernel[d + radius] = std::exp(-0.5 * z * z);
            kSum += kernel[d + radius];
        }
        for (double& k : kernel) k /= kSum;

        for (int i = 0; i < numBins_; ++i) {
            if (hist[i] == 0.0) continue;
            for (int d = -radius; d <= radius; ++d) {
                int j = i + d;
                if (j >= 0 && j < numBins_) {
                    smooth[j] += hist[i] * kernel[d + radius];
                }
            }
        }

        // Add small uniform contamination floor to guarantee robustness to outliers
        const double total = std::accumulate(smooth.begin(), smooth.end(), 0.0);
        const double eps = 0.01;
        pdf_.resize(numBins_);
        logPdf_.resize(numBins_);
        for (int i = 0; i < numBins_; ++i) {
            double p = (1.0 - eps) * (smooth[i] / std::max(total, 1e-12)) + eps / numBins_;
            pdf_[i] = p / binWidth_;
            logPdf_[i] = std::log(std::max(pdf_[i], 1e-300));
        }

        // Survival table S[i] = P(L >= lo_ + i * binWidth_)
        survival_.assign(numBins_ + 1, 0.0);
        for (int i = numBins_ - 1; i >= 0; --i) {
            survival_[i] = survival_[i + 1] + pdf_[i] * binWidth_;
        }
        tailLogSlope_ = -1.0 / std::max(sd, 1.0);
        valid_ = true;
    }

    // Fit from weighted fragment observations (used in EM M-step for false distribution).
    void fitWeighted(const std::vector<int>& lengths, const std::vector<double>& weights,
                     double lo, double hi, int numBins = 256) {
        valid_ = false;
        if (lengths.empty() || lengths.size() != weights.size() || hi <= lo) return;
        lo_ = lo;
        hi_ = hi;
        numBins_ = std::max(32, numBins);
        binWidth_ = (hi_ - lo_) / numBins_;

        std::vector<double> hist(numBins_, 0.0);
        double totalW = 0.0;
        for (size_t i = 0; i < lengths.size(); ++i) {
            if (weights[i] <= 0.0) continue;
            int b = binIndex(static_cast<double>(lengths[i]));
            hist[b] += weights[i];
            totalW += weights[i];
        }
        if (totalW < 1e-9) return;

        // Moderate smoothing for false length model
        const double sigmaBins = 3.0;
        const int radius = 9;
        std::vector<double> kernel(2 * radius + 1, 0.0);
        double kSum = 0.0;
        for (int d = -radius; d <= radius; ++d) {
            double z = d / sigmaBins;
            kernel[d + radius] = std::exp(-0.5 * z * z);
            kSum += kernel[d + radius];
        }
        for (double& k : kernel) k /= kSum;

        std::vector<double> smooth(numBins_, 0.0);
        for (int i = 0; i < numBins_; ++i) {
            if (hist[i] == 0.0) continue;
            for (int d = -radius; d <= radius; ++d) {
                int j = i + d;
                if (j >= 0 && j < numBins_) smooth[j] += hist[i] * kernel[d + radius];
            }
        }
        const double sTotal = std::accumulate(smooth.begin(), smooth.end(), 0.0);
        const double eps = 0.05;
        pdf_.resize(numBins_);
        logPdf_.resize(numBins_);
        for (int i = 0; i < numBins_; ++i) {
            double p = (1.0 - eps) * (smooth[i] / std::max(sTotal, 1e-12)) + eps / numBins_;
            pdf_[i] = p / binWidth_;
            logPdf_[i] = std::log(std::max(pdf_[i], 1e-300));
        }
        survival_.assign(numBins_ + 1, 0.0);
        for (int i = numBins_ - 1; i >= 0; --i) {
            survival_[i] = survival_[i + 1] + pdf_[i] * binWidth_;
        }
        tailLogSlope_ = -1.0 / std::max(hi_ - lo_, 1.0);
        valid_ = true;
    }

    double lo() const { return lo_; }
    double hi() const { return hi_; }

    double logPdf(double x) const {
        if (!valid_) return 0.0;
        if (x < lo_) {
            return logPdf_[0] + tailLogSlope_ * (lo_ - x);
        }
        if (x >= hi_) {
            return logPdf_[numBins_ - 1] + tailLogSlope_ * (x - hi_);
        }
        return logPdf_[binIndex(x)];
    }

    double survival(double x) const {
        if (!valid_) return 1.0;
        if (x <= lo_) return 1.0;
        if (x >= hi_) return 1e-6;
        int b = binIndex(x);
        double frac = (x - (lo_ + b * binWidth_)) / binWidth_;
        double s = survival_[b] * (1.0 - frac) + survival_[b + 1] * frac;
        return std::max(s, 1e-6);
    }

    // Left-truncated log-PDF: log P(L = x | L >= truncLen)
    double truncatedLogPdf(double x, double truncLen) const {
        if (!valid_) return 0.0;
        const double lp = logPdf(x);
        const double s = survival(truncLen);
        return lp - std::log(std::max(s, 1e-9));
    }

private:
    int binIndex(double x) const {
        int b = static_cast<int>((x - lo_) / binWidth_);
        if (b < 0) return 0;
        if (b >= numBins_) return numBins_ - 1;
        return b;
    }

    bool valid_ = false;
    double lo_ = 0.0, hi_ = 1.0, minLen_ = 0.0, maxLen_ = 1.0;
    double binWidth_ = 1.0;
    double tailLogSlope_ = -0.001;
    int numBins_ = 0;
    std::vector<double> pdf_;
    std::vector<double> logPdf_;
    std::vector<double> survival_;
};


constexpr int P = 8; // log L, log s, log e, log a, logit w, log b, logit q, logit beta
typedef std::array<double, P> Th;
inline double sig(double x) { return 1 / (1 + std::exp(-x)); }
constexpr int G = 5; // the reach power is tabulated at 0, 1/4 .. 1
struct Cell { int n; std::array<double, G> lt, lh; double lb; }; // count; log density of its lengths: true, displaced, background
struct Rep { int K; std::array<double, G> lr; std::vector<Cell> c; std::vector<int> len; std::vector<int> at; };
inline void gam(std::vector<double>& o, int mx, double s) { o.resize(mx + 1); o[0] = 0; for (int k = 1; k <= mx; ++k) o[k] = o[k - 1] + std::log((k - 1 + s) / k); }
struct Tab { std::vector<double> gs, ga; Th t; double L, s, e, a, w, b, q, be; };
inline void table(const Th& t, int mx, Tab& T) { T.L = std::exp(t[0]); T.s = std::exp(t[1]); T.e = std::exp(t[2]); T.a = std::exp(t[3]); T.w = sig(t[4]); T.b = std::exp(t[5]); T.q = sig(t[6]); T.be = sig(t[7]); gam(T.gs, mx, T.s); gam(T.ga, mx, T.a); }
inline double lse(double a, double b) { double m = std::max(a, b); return m + std::log(std::exp(a - m) + std::exp(b - m)); }
// sum over all pairings; optional: probability of each pair, and of "background" for each false cell
inline double pairings(const Rep& R, const Tab& T, std::vector<double>* out, double weight, std::vector<double>* bg = nullptr) {
    int K = R.K, N = 1 << K; double W[12][12], D[12], H[12][12], tot = 0, del = std::min(.95, T.q / K);
    double gx = T.be * (G - 1); int g0 = std::min(G - 2, (int)gx); double g1 = gx - g0; auto at = [&](const std::array<double, G>& v) { return v[g0] * (1 - g1) + v[g0 + 1] * g1; };
    double m1 = T.L * std::exp(at(R.lr)), mh = m1 * T.b;
    double c1 = std::log(m1 / (T.s + m1)), v1 = -T.s * std::log1p(m1 / T.s), ch = std::log(mh / (T.s + mh)), vh = -T.s * std::log1p(mh / T.s), c0 = std::log(T.e / (T.a + T.e)), v0 = -T.a * std::log1p(T.e / T.a), lw = std::log(T.w), lu = std::log1p(-T.w);
    for (int i = 0; i < K; ++i) { double m = 0; for (int j = 0; j < K; ++j) { const Cell& c = R.c[i * K + j]; double g = T.gs[c.n], t = g + c.n * c1 + v1 + at(c.lt), h = lw + g + c.n * ch + vh + at(c.lh), b = lu + T.ga[c.n] + c.n * c0 + v0 + c.lb, f = lse(h, b); tot += f; H[i][j] = std::exp(b - f); W[i][j] = t - f; m = std::max(m, W[i][j]); }
        tot += m; D[i] = del * std::exp(-m); for (int j = 0; j < K; ++j) W[i][j] = (1 - del) * std::exp(W[i][j] - m); }
    static thread_local std::vector<double> F, B; F.assign(N, 0); F[0] = 1;
    for (int m = 0; m < N - 1; ++m) { if (F[m] == 0) continue; int i = __builtin_popcount(m); for (int j = 0; j < K; ++j) if (!(m >> j & 1)) F[m | 1 << j] += F[m] * (W[i][j] + D[i]); }
    double Z = F[N - 1]; if (!(Z > 0)) return -1e100;
    if (out) { std::vector<double> p(K * K, 0.); B.assign(N, 0); B[N - 1] = 1; for (int m = N - 2; m >= 0; --m) { int i = __builtin_popcount(m); double b = 0; for (int j = 0; j < K; ++j) if (!(m >> j & 1)) { double x = B[m | 1 << j]; b += x * (W[i][j] + D[i]); p[i * K + j] += F[m] * W[i][j] * x / Z; } B[m] = b; }
        for (int k = 0; k < K * K; ++k) { (*out)[k] += weight * p[k]; if (bg) (*bg)[k] += weight * std::max(0., 1 - p[k]) * H[k / K][k % K]; } }
    return tot + std::log(Z); }
inline double prior(const Th& t) {
    static const double m[P] = {1.6, 1.4, -1.6, 2.5, -7, -.4, -2, 0}, s[P] = {2.5, 1.3, 2.5, 2.5, 3, .6, 1.3, 2.5}; double l = 0;
    for (int i = 0; i < P; ++i) { double z = (t[i] - m[i]) / s[i]; l -= .5 * z * z; if (std::abs(z) > 6) return -1e100; }
    double d = t[2] - t[0]; if (d > -.3) l -= 30 * (d + .3) * (d + .3); return l; }
inline std::vector<Th> learn(const std::vector<Rep>& D, int mx, int steps, std::vector<Th> start, std::mt19937& g) {
    steady::Normal z;
    std::vector<int> ord(D.size()), use; std::iota(ord.begin(), ord.end(), 0); steady::shuffle(ord, g); double cost = 0;
    for (int i : ord) { double c = D[i].K * std::pow(2., D[i].K) + 4 * D[i].K * D[i].K; if (cost + c > 4e5 && use.size() >= 30) continue; cost += c; use.push_back(i); }
    Tab T; auto f = [&](const Th& t) { double l = prior(t); if (l < -1e99) return l; table(t, mx, T); for (int i : use) l += pairings(D[i], T, nullptr, 0); return std::isfinite(l) ? l : -1e100; };
    Th best = start[0]; double fb = -1e200; for (auto& t : start) { double v = f(t); if (v > fb) { fb = v; best = t; } }
    std::vector<Th> keep; const int CH = 4, n = std::max(10, steps / CH), burn = n * 2 / 5;
    for (int ch = 0; ch < CH; ++ch) { Th t = best; double ft = fb; if (ch) for (int k = 0; k < 20; ++k) { Th s = best; for (double& x : s) x += .3 * z(g); double v = f(s); if (v > -1e99) { t = s; ft = v; break; } }
        double mean[P], C[P][P] = {}, A[P][P] = {}, sc = .5; for (int i = 0; i < P; ++i) { mean[i] = t[i]; C[i][i] = .02; }
        for (int it = 0; it < n; ++it) {
            if (it % 25 == 0) for (int i = 0; i < P; ++i) for (int j = 0; j <= i; ++j) { double s = C[i][j] + (i == j ? 1e-5 : 0); for (int k = 0; k < j; ++k) s -= A[i][k] * A[j][k]; A[i][j] = i == j ? std::sqrt(std::max(s, 1e-9)) : s / A[j][j]; }
            Th p = t; double e[P]; for (double& x : e) x = z(g); for (int i = 0; i < P; ++i) for (int j = 0; j <= i; ++j) p[i] += sc * A[i][j] * e[j];
            double fp = f(p), a = std::min(1., std::exp(std::min(0., fp - ft))); if (steady::uniform(g) < a) { t = p; ft = fp; }
            if (it < burn) { double r = 1 / std::pow(it + 2., .6); sc *= std::exp(r * (a - .27)); double d[P]; for (int i = 0; i < P; ++i) { d[i] = t[i] - mean[i]; mean[i] += r * d[i]; } for (int i = 0; i < P; ++i) for (int j = 0; j < P; ++j) C[i][j] += r * (d[i] * d[j] - C[i][j]); }
            else if ((it - burn) % 10 == 0) keep.push_back(t); } }
    return keep; }
} // namespace rl
inline std::vector<std::vector<Connection>> resolveOurs(const std::vector<Repeat>& repeats, const std::vector<int>& knownLengths, std::string* learned, int steps = 12000) {
    using namespace rl; std::vector<std::vector<Connection>> out(repeats.size()); std::vector<int> known; for (int x : knownLengths) if (x > 0 && x < 1000000) known.push_back(x);
    LengthModel M; if (known.size() >= 20) M.fit(known); bool has = M.valid(); double span = std::max(1., M.hi() - M.lo());
    std::vector<Rep> D; std::vector<size_t> id; int mx = 0; double lo = has ? M.lo() : 0, hi = has ? M.hi() : 1; std::array<double, G> maxReach; maxReach.fill(-1e300);
    ::steady::sort(known.begin(), known.end()); std::vector<double> sm_; { size_t n = known.size(), m = std::min<size_t>(n, 2000); for (size_t i = 0; i < m; ++i) sm_.push_back(known[(size_t)((i + .5) * n / m)]); }
    for (size_t r = 0; r < repeats.size(); ++r) { const Repeat& q = repeats[r]; int K = q.K; if (K > 0) out[r].assign(K, {-1, 0}); if (K < 1 || K > 12) continue;
        Rep R; R.K = K; R.lr.fill(0); R.c.assign(K * K, Cell{}); std::vector<std::vector<int>> len(K * K);
        std::vector<long long> total(K * K, 0), seen(K * K, 0);   // more than 2000 for one pair of ends: 2000 spread over all of them (the input is sorted by length)
        for (auto& f : q.fragments) if (f.entrance >= 0 && f.entrance < K && f.exit >= 0 && f.exit < K) ++total[f.entrance * K + f.exit];
        for (auto& f : q.fragments) if (f.entrance >= 0 && f.entrance < K && f.exit >= 0 && f.exit < K) { int k = f.entrance * K + f.exit; const long long at = seen[k]++; if (total[k] <= 2000 || at * 2000 / total[k] != (at + 1) * 2000 / total[k]) { ++R.c[k].n; if (f.length > 0 && f.length < 1000000) len[k].push_back(f.length); } }
        double tr = std::max(0, q.repeatLength);
        // a fragment of length L can lie across the repeat in (L - tr) places: weight (L - tr)^power
        if (has) for (int g = 0; g < G; ++g) { double pw = g / (G - 1.), e = 0; size_t i = std::upper_bound(sm_.begin(), sm_.end(), tr) - sm_.begin(); for (; i < sm_.size(); ++i) e += pw == 0 ? 1 : std::pow(sm_[i] - tr, pw); e /= sm_.size(); R.lr[g] = std::log(std::max(e, 1e-6 * std::pow(span, pw))); maxReach[g] = std::max(maxReach[g], R.lr[g]); }
        auto dens = [&](double x, int g) { return M.logPdf(x) + g / (G - 1.) * std::log(std::max(x - tr, 5.)) - R.lr[g]; };
        for (int k = 0; k < K * K; ++k) { mx = std::max(mx, R.c[k].n); R.at.push_back((int)R.len.size()); if (has) { for (int x : len[k]) { R.len.push_back(x); lo = std::min(lo, (double)x); hi = std::max(hi, x + 1.); for (int g = 0; g < G; ++g) R.c[k].lt[g] += dens(x, g); }
            if (!len[k].empty()) for (int q1 = 0; q1 < G; ++q1) { const int half = 60; double all = -1e300; for (int g = -half; g <= half; ++g) { double sh = span * g / half, v = 0; for (int x : len[k]) v += x - sh < tr ? -25. : dens(x - sh, q1); all = logSumExp(all, v); } R.c[k].lh[q1] = all - std::log(2. * half + 1); } } }
        R.at.push_back((int)R.len.size()); D.push_back(R); id.push_back(r); }
    if (D.empty()) return out;
    if (has) { hi = std::min(hi, 10 * std::max(1., M.hi())); for (auto& R : D) for (int g = 0; g < G; ++g) R.lr[g] = std::min(0., R.lr[g] - maxReach[g]); }
    auto background = [&](const std::vector<std::vector<double>>* w) { if (!has) return; std::vector<int> l; std::vector<double> v; for (size_t r = 0; r < D.size(); ++r) for (int k = 0; k < D[r].K * D[r].K; ++k) for (int i = D[r].at[k]; i < D[r].at[k + 1]; ++i) { l.push_back(D[r].len[i]); v.push_back(w ? (*w)[r][k] + 1e-6 : 1); }
        LengthModel F; F.fitWeighted(l, v, lo, hi); double flat = -std::log(std::max(1., hi - lo)); double nf = 0; for (double x : v) nf += x; double tr = w ? nf / (nf + 30) : 0; // few false fragments: trust a flat shape
        for (auto& R : D) for (int k = 0; k < R.K * R.K; ++k) { double s = 0; for (int i = R.at[k]; i < R.at[k + 1]; ++i) s += F.valid() && tr > 0 ? std::log(tr * std::exp(F.logPdf(R.len[i])) + (1 - tr) * std::exp(flat)) : flat; R.c[k].lb = s; } };
    std::mt19937 g(12345); double sm = 0, sr = 0, c = 0, cr = 0;
    for (auto& R : D) if (R.lr[G - 1] > -1.5) for (int i = 0; i < R.K; ++i) { int a = 0, t = 0; for (int j = 0; j < R.K; ++j) { a = std::max(a, R.c[i * R.K + j].n); t += R.c[i * R.K + j].n; } sm += a; ++c; sr += t - a; cr += R.K - 1; }
    double L0 = std::max(.3, c > 0 ? sm / c : 1), e0 = std::min(L0 / 2, std::max(.02, cr > 0 ? sr / cr : .1)); std::vector<Th> st;
    for (double a : {-.7, 2.}) for (double s : {.7, 1.8}) for (double w : {-6., -2.}) for (double be : {-2., 2.}) st.push_back({std::log(L0), s, std::log(e0), a, w, -.4, -2, be});
    std::vector<std::vector<double>> pr(D.size()), bg(D.size()); double big = 0; for (auto& R : D) big += R.K * std::pow(2., R.K) + 4 * R.K * R.K;
    std::vector<Th> keep; int rounds = has ? 3 : 1;
    background(nullptr);
    for (int it = 0; it < rounds; ++it) { bool last = it == rounds - 1; keep = learn(D, mx, last ? steps : steps / 4, st, g); size_t skip = std::max<size_t>(last ? 1 : 10, (size_t)(big * keep.size() / 1e9) + 1); double cnt = (double)((keep.size() + skip - 1) / skip); Tab T;
        for (size_t r = 0; r < D.size(); ++r) { pr[r].assign(D[r].K * D[r].K, 0); bg[r] = pr[r]; }
        for (size_t k = 0; k < keep.size(); k += skip) { table(keep[k], mx, T); for (size_t r = 0; r < D.size(); ++r) pairings(D[r], T, &pr[r], 1 / cnt, &bg[r]); }
        if (!last) { background(&bg); st.assign(1, keep.back()); for (size_t k = 0; k < keep.size(); k += std::max<size_t>(1, keep.size() / 12)) st.push_back(keep[k]); } }
    if (learned) { Th m{}; for (auto& t : keep) for (int i = 0; i < P; ++i) m[i] += t[i] / keep.size(); char buf[256]; std::snprintf(buf, sizeof buf, "true=%.2f shape=%.2f false=%.4f falseShape=%.2f displaced=%.4f displacedSize=%.2f missing=%.3f reachPower=%.2f", std::exp(m[0]), std::exp(m[1]), std::exp(m[2]), std::exp(m[3]), sig(m[4]), std::exp(m[5]), sig(m[6]), sig(m[7])); *learned = buf; }
    for (size_t r = 0; r < D.size(); ++r) { int K = D[r].K; for (int i = 0; i < K; ++i) { int b = 0; for (int j = 1; j < K; ++j) if (pr[r][i * K + j] > pr[r][i * K + b]) b = j; double p = std::min(1., pr[r][i * K + b]); if (!(p >= 0)) p = 0; out[id[r]][i] = {p > 100. / 101 ? b : -1, p}; } }
    return out; }

namespace pasted {
#ifndef REPEAT_RESOLVER_HPP
#define REPEAT_RESOLVER_HPP















namespace repeat_resolver_detail {

constexpr double kNegInf = -1e300;
constexpr double kLog2Pi = 1.83787706640934548356;
constexpr double kZeta2Minus1 = 0.64493406684822643647; // pi^2/6 - 1 = sum_{c>=0} 1/(c+2)^2
constexpr double kDecisionThreshold = 100.0 / 101.0;

inline double logSumExp(double a, double b) {
    if (a <= kNegInf) return b;
    if (b <= kNegInf) return a;
    if (a < b) std::swap(a, b);
    const double d = b - a;
    if (d < -700.0) return a;
    return a + std::log1p(std::exp(d));
}

inline double logGammaSafe(double x) {
    return std::lgamma(std::max(x, 1e-12));
}

inline double clampProb(double p) {
    if (!std::isfinite(p)) return 0.0;
    if (p < 0.0) return 0.0;
    if (p > 1.0) return 1.0;
    return p;
}

// Acklam's rational approximation for inverse standard normal CDF Phi^{-1}(p).
// Accurate to ~1.15e-9 across (0, 1).
inline double normInvCdf(double p) {
    p = std::min(std::max(p, 1e-6), 1.0 - 1e-6);
    static constexpr double a1 = -3.969683028665376e+01;
    static constexpr double a2 =  2.209460984245205e+02;
    static constexpr double a3 = -2.759285104469687e+02;
    static constexpr double a4 =  1.383577518672690e+02;
    static constexpr double a5 = -3.066479806614716e+01;
    static constexpr double a6 =  2.506628277459239e+00;

    static constexpr double b1 = -5.447609879822406e+01;
    static constexpr double b2 =  1.615858368580409e+02;
    static constexpr double b3 = -1.556989798598866e+02;
    static constexpr double b4 =  6.680131188771972e+01;
    static constexpr double b5 = -1.328068155288572e+01;

    static constexpr double c1 = -7.784894002430293e-03;
    static constexpr double c2 = -3.223964580411365e-01;
    static constexpr double c3 = -2.400758277161838e+00;
    static constexpr double c4 = -2.549732539343734e+00;
    static constexpr double c5 =  4.374664141464968e+00;
    static constexpr double c6 =  2.938163982698783e+00;

    static constexpr double d1 =  7.784695709041462e-03;
    static constexpr double d2 =  3.224671290700398e-01;
    static constexpr double d3 =  2.445134137142996e+00;
    static constexpr double d4 =  3.754408661907416e+00;

    static constexpr double pLow = 0.02425;
    static constexpr double pHigh = 1.0 - pLow;
    double q, r;
    if (p < pLow) {
        q = std::sqrt(-2.0 * std::log(p));
        return (((((c1 * q + c2) * q + c3) * q + c4) * q + c5) * q + c6) /
               ((((d1 * q + d2) * q + d3) * q + d4) * q + 1.0);
    }
    if (p <= pHigh) {
        q = p - 0.5;
        r = q * q;
        return (((((a1 * r + a2) * r + a3) * r + a4) * r + a5) * r + a6) * q /
               (((((b1 * r + b2) * r + b3) * r + b4) * r + b5) * r + 1.0);
    }
    q = std::sqrt(-2.0 * std::log(1.0 - p));
    return -(((((c1 * q + c2) * q + c3) * q + c4) * q + c5) * q + c6) /
            ((((d1 * q + d2) * q + d3) * q + d4) * q + 1.0);
}

inline double negBinLogPmf(int k, double mu, double r) {
    if (k < 0) return kNegInf;
    mu = std::max(mu, 1e-9);
    r = std::max(r, 1e-3);
    if (r > 1e5) {
        return k * std::log(mu) - mu - logGammaSafe(k + 1.0);
    }
    const double logDenom = std::log(r + mu);
    double val = logGammaSafe(k + r) - logGammaSafe(r) - logGammaSafe(k + 1.0)
                 + r * (std::log(r) - logDenom)
                 + k * (std::log(mu) - logDenom);
    return std::isfinite(val) ? val : kNegInf;
}

// Discrete Pareto / power-law tail on c >= 0: P(c) = (c + 2)^(-2) / (pi^2/6 - 1)
inline double powerLawLogPmf(int c) {
    if (c < 0) return kNegInf;
    return -2.0 * std::log(static_cast<double>(c) + 2.0) - std::log(kZeta2Minus1);
}

// Weighted quantile on sorted (value, weight) pairs.
inline double weightedQuantile(const std::vector<std::pair<double, double>>& sortedVW,
                               double totalW, double q) {
    if (sortedVW.empty() || totalW <= 0.0) return 0.0;
    const double target = std::min(std::max(q, 0.0), 1.0) * totalW;
    double acc = 0.0;
    for (const auto& vw : sortedVW) {
        acc += vw.second;
        if (acc >= target) return vw.first;
    }
    return sortedVW.back().first;
}

// Adaptive nonparametric density with non-uniform quantile+uniform grid,
// robust Silverman smoothing, exact O(log B) survival S_0(x) and linear moment M_1(x).
class AdaptiveDensity {
public:
    bool valid() const { return valid_; }
    bool sharp() const { return iqr_ >= 10.0; }
    double mean() const { return mean_; }
    double iqr() const { return iqr_; }
    double lo() const { return edges_.empty() ? 0.0 : edges_.front(); }
    double hi() const { return edges_.empty() ? 1.0 : edges_.back(); }

    void fitUnweighted(const std::vector<int>& raw) {
        std::vector<std::pair<double, double>> vw;
        vw.reserve(raw.size());
        for (int v : raw) {
            if (v > 0) vw.emplace_back(static_cast<double>(v), 1.0);
        }
        fitWeightedPairs(vw, 0.0, false);
    }

    void fitWeighted(const std::vector<double>& vals, const std::vector<double>& weights,
                     double minSupport = 0.0, bool extraSmooth = false) {
        std::vector<std::pair<double, double>> vw;
        vw.reserve(vals.size());
        for (size_t i = 0; i < vals.size(); ++i) {
            if (weights[i] > 1e-12 && std::isfinite(vals[i])) {
                vw.emplace_back(vals[i], weights[i]);
            }
        }
        fitWeightedPairs(vw, minSupport, extraSmooth);
    }

    double logPdf(double x) const {
        if (!valid_) return 0.0;
        if (x < edges_.front()) {
            return logPdf_.front() - tailDecay_ * (edges_.front() - x);
        }
        if (x >= edges_.back()) {
            return logPdf_.back() - tailDecay_ * (x - edges_.back());
        }
        int b = findBin(x);
        return logPdf_[b];
    }

    // S_0(x) = P(L >= x)
    double survival0(double x) const {
        if (!valid_) return 1.0;
        if (x <= edges_.front()) return 1.0;
        if (x >= edges_.back()) {
            double edgeS = std::max(surv0_.back(), 1e-9);
            return std::max(1e-9, edgeS * std::exp(-tailDecay_ * (x - edges_.back())));
        }
        int b = findBin(x);
        double dx = edges_[b + 1] - x;
        return std::max(1e-9, surv0_[b + 1] + pdf_[b] * dx);
    }

    // M_1(x) = E[L * I(L >= x)]
    double moment1(double x) const {
        if (!valid_) return std::max(1.0, x + 1.0);
        if (x <= edges_.front()) return mom1_.front();
        if (x >= edges_.back()) {
            double s = survival0(x);
            return s * (x + 1.0 / std::max(tailDecay_, 1e-6));
        }
        int b = findBin(x);
        double a = x, c = edges_[b + 1];
        double segM1 = pdf_[b] * 0.5 * (c * c - a * a);
        return mom1_[b + 1] + segM1;
    }

    // Z_alpha(R) = E[(L - R)_+^alpha] for alpha in {0, 1}
    double spanNormalizer(double R, int alpha) const {
        if (!valid_) return 1.0;
        if (alpha == 0) return survival0(R);
        double s0 = survival0(R);
        double m1 = moment1(R);
        return std::max(1e-9, m1 - R * s0);
    }

    // Normalized exposure in (0, 1]: E[(L - R)_+^alpha] / E[L^alpha]
    double spanExposure(double R, int alpha) const {
        if (!valid_) return 1.0;
        if (alpha == 0) return std::max(1e-6, survival0(R));
        double z1 = spanNormalizer(R, 1);
        return std::max(1e-6, z1 / std::max(mean_, 1.0));
    }

    // Exact log p_true(L | R, alpha) normalized on L > R
    double spanningLogPdf(double L, double R, int alpha) const {
        if (!valid_) return 0.0;
        const double z = spanNormalizer(R, alpha);
        if (L <= R) {
            // Smooth rapid decay below R
            const double edgeLp = logPdf(R + 1.0) - std::log(z);
            const double pen = (R - L + 1.0) / std::max(0.05 * iqr_, 5.0);
            return edgeLp - 4.0 - std::min(30.0, pen);
        }
        double lp = logPdf(L) - std::log(z);
        if (alpha == 1) lp += std::log(L - R);
        return lp;
    }

    // Exact CDF F_true(L | R, alpha) in (0, 1) on L > R
    double spanningCdf(double L, double R, int alpha) const {
        if (!valid_) return 0.5;
        if (L <= R) return 1e-6;
        const double z = spanNormalizer(R, alpha);
        if (alpha == 0) {
            double rem = survival0(L);
            return clampProb(1.0 - rem / z);
        }
        // alpha == 1: int_{R}^{L} (u - R) f(u) du = Z_1(R) - (M_1(L) - R * S_0(L))
        double tail = std::max(0.0, moment1(L) - R * survival0(L));
        return clampProb(1.0 - tail / z);
    }

    // Truncated log PDF on L > R (for alpha == 0)
    double truncatedLogPdf(double L, double R) const {
        return spanningLogPdf(L, R, 0);
    }

private:
    int findBin(double x) const {
        auto it = std::upper_bound(edges_.begin(), edges_.end(), x);
        int b = static_cast<int>(it - edges_.begin()) - 1;
        int B = static_cast<int>(pdf_.size());
        if (b < 0) return 0;
        if (b >= B) return B - 1;
        return b;
    }

    void fitWeightedPairs(std::vector<std::pair<double, double>>& vw,
                          double minSupport, bool extraSmooth) {
        valid_ = false;
        edges_.clear(); pdf_.clear(); logPdf_.clear(); surv0_.clear(); mom1_.clear();
        if (vw.empty()) return;

        ::steady::sort(vw.begin(), vw.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        double totalW = 0.0;
        for (const auto& p : vw) totalW += p.second;
        if (totalW < 1e-9) return;

        // Effective sample size (Kish)
        double sumW2 = 0.0;
        for (const auto& p : vw) sumW2 += p.second * p.second;
        const double nEff = (totalW * totalW) / std::max(sumW2, 1e-18);

        const double q001 = weightedQuantile(vw, totalW, 0.001);
        const double q25  = weightedQuantile(vw, totalW, 0.25);
        const double q50  = weightedQuantile(vw, totalW, 0.50);
        const double q75  = weightedQuantile(vw, totalW, 0.75);
        const double q999 = weightedQuantile(vw, totalW, 0.999);
        iqr_ = std::max(0.0, q75 - q25);

        // Winsorized mean & sd inside [q001, q999] so extreme outliers never wreck bandwidth
        double wSum = 0.0, wMean = 0.0, wM2 = 0.0;
        for (const auto& p : vw) {
            double x = std::min(std::max(p.first, q001), q999);
            wSum += p.second;
            wMean += p.second * x;
        }
        wMean /= std::max(wSum, 1e-12);
        for (const auto& p : vw) {
            double x = std::min(std::max(p.first, q001), q999);
            double d = x - wMean;
            wM2 += p.second * d * d;
        }
        const double winsorSd = std::sqrt(std::max(1.0, wM2 / std::max(wSum, 1e-12)));
        const double robustScale = (iqr_ > 1.0) ? std::min(winsorSd, iqr_ / 1.349) : winsorSd;
        double bw = 0.9 * robustScale * std::pow(std::max(nEff, 2.0), -0.2);
        if (extraSmooth) bw *= 1.5;
        bw = std::max(bw, std::max(2.0, 0.01 * std::max(robustScale, 1.0)));

        const double pad = std::max(3.0 * bw, 0.15 * (q999 - q001 + 10.0));
        const double lo = std::max(minSupport, q001 - pad);
        const double hi = std::max(lo + 10.0, q999 + pad);

        // Build hybrid quantile + uniform grid (immune to outlier bin collapse!)
        std::vector<double> knots;
        knots.reserve(280);
        knots.push_back(lo);
        knots.push_back(hi);
        const int nUnif = 128;
        for (int i = 1; i < nUnif; ++i) {
            knots.push_back(lo + (hi - lo) * (static_cast<double>(i) / nUnif));
        }
        const int nQuant = 128;
        for (int i = 1; i < nQuant; ++i) {
            double q = 0.002 + 0.996 * (static_cast<double>(i) / nQuant);
            double v = weightedQuantile(vw, totalW, q);
            if (v > lo && v < hi) knots.push_back(v);
        }
        ::steady::sort(knots.begin(), knots.end());

        // Deduplicate closely spaced knots
        const double minGap = std::max(1.0, 0.05 * bw);
        edges_.push_back(knots.front());
        for (size_t i = 1; i + 1 < knots.size(); ++i) {
            if (knots[i] - edges_.back() >= minGap && hi - knots[i] >= minGap) {
                edges_.push_back(knots[i]);
            }
        }
        edges_.push_back(hi);
        const int B = static_cast<int>(edges_.size()) - 1;
        if (B <= 0) return;

        // Bin weighted observations onto the non-uniform grid
        std::vector<double> binMass(B, 0.0);
        std::vector<double> mid(B, 0.0);
        std::vector<double> width(B, 0.0);
        for (int b = 0; b < B; ++b) {
            mid[b] = 0.5 * (edges_[b] + edges_[b + 1]);
            width[b] = edges_[b + 1] - edges_[b];
        }
        double inRangeW = 0.0;
        for (const auto& p : vw) {
            if (p.first < lo || p.first > hi) continue; // ignore extreme 0.1% outliers in histogram
            auto it = std::upper_bound(edges_.begin(), edges_.end(), p.first);
            int b = static_cast<int>(it - edges_.begin()) - 1;
            b = std::max(0, std::min(B - 1, b));
            binMass[b] += p.second;
            inRangeW += p.second;
        }
        if (inRangeW <= 1e-12) return;

        // Gaussian KDE convolution on non-uniform grid: f(mid[j]) = sum_i (binMass[i]/inRangeW) * K_bw(mid[j] - mid[i])
        std::vector<double> rawPdf(B, 0.0);
        const double invBw = 1.0 / bw;
        const double normConst = invBw / std::sqrt(2.0 * 3.14159265358979323846);
        for (int i = 0; i < B; ++i) {
            if (binMass[i] <= 0.0) continue;
            const double w = (binMass[i] / inRangeW) * normConst;
            const double xi = mid[i];
            for (int j = 0; j < B; ++j) {
                double z = (mid[j] - xi) * invBw;
                if (std::abs(z) > 6.0) continue;
                rawPdf[j] += w * std::exp(-0.5 * z * z);
            }
        }

        // Normalize integral sum_j rawPdf[j] * width[j] = 1, add small sample-adaptive uniform floor
        double integral = 0.0;
        for (int j = 0; j < B; ++j) integral += rawPdf[j] * width[j];
        if (integral <= 1e-18) return;

        const double eps = std::min(0.05, 1.0 / (nEff + 25.0));
        const double unifPdf = 1.0 / (hi - lo);
        pdf_.resize(B);
        logPdf_.resize(B);
        for (int j = 0; j < B; ++j) {
            double f = (1.0 - eps) * (rawPdf[j] / integral) + eps * unifPdf;
            pdf_[j] = std::max(f, 1e-300);
            logPdf_[j] = std::log(pdf_[j]);
        }

        // Exact survival S_0 and first moment M_1 tables at edges_[0..B]
        surv0_.assign(B + 1, 0.0);
        mom1_.assign(B + 1, 0.0);
        for (int j = B - 1; j >= 0; --j) {
            double a = edges_[j], c = edges_[j + 1];
            surv0_[j] = surv0_[j + 1] + pdf_[j] * (c - a);
            mom1_[j]  = mom1_[j + 1] + pdf_[j] * 0.5 * (c * c - a * a);
        }
        // Renormalize to exact 1.0 at edges_[0]
        const double totS = surv0_[0];
        if (totS > 0.0) {
            for (int j = 0; j < B; ++j) {
                pdf_[j] /= totS;
                logPdf_[j] = std::log(std::max(pdf_[j], 1e-300));
            }
            for (int j = 0; j <= B; ++j) {
                surv0_[j] /= totS;
                mom1_[j] /= totS;
            }
        }
        mean_ = std::max(mom1_[0], q50);
        tailDecay_ = 1.0 / std::max(robustScale, 10.0);
        valid_ = true;
    }

    bool valid_ = false;
    double mean_ = 1.0, iqr_ = 0.0, tailDecay_ = 0.001;
    std::vector<double> edges_, pdf_, logPdf_, surv0_, mom1_;
};

// Exact O(K^3) Hungarian algorithm for partial matching dual potentials:
// Finds u[0..K-1], v[0..K-1] >= 0 such that:
//   u[i] + v[j] >= logEdgeW[i][j]   for all i, j
//   u[i]        >= logMiss          for all i
// and equality holds on a maximum-weight partial matching.
inline void computeDualPotentials(int K, const std::vector<std::vector<double>>& logEdgeW,
                                  double logMiss, std::vector<double>& u, std::vector<double>& v) {
    // Reduce to K x K max-weight assignment on gain[i][j] = max(0, logEdgeW[i][j] - logMiss)
    // Wait: if we solve max-weight assignment on A[i][j] = max(0, logEdgeW[i][j] - logMiss),
    // its dual satisfies u'[i] + v'[j] >= max(0, logEdgeW[i][j] - logMiss).
    // Note u'[i] might be < 0 if v'[j] is large! To ensure u'[i] >= 0 and v'[j] >= 0 simultaneously,
    // solve on K x 2K matrix where columns K..2K-1 have 0 weight!
    const int N = 2 * K;
    // Standard Jonker-Volgenant / Kuhn-Munkres potential algorithm for rectangular K x 2K (min cost)
    std::vector<double> potU(K + 1, 0.0), potV(N + 1, 0.0);
    std::vector<int> p(N + 1, 0), way(N + 1, 0);

    for (int i = 1; i <= K; ++i) {
        p[0] = i;
        int j0 = 0;
        std::vector<double> minv(N + 1, 1e300);
        std::vector<char> used(N + 1, 0);
        do {
            used[j0] = 1;
            int i0 = p[j0], j1 = 0;
            double delta = 1e300;
            for (int j = 1; j <= N; ++j) {
                if (used[j]) continue;
                double cost = (j <= K) ? -(logEdgeW[i0 - 1][j - 1] - logMiss) : 0.0;
                double cur = cost - potU[i0] - potV[j];
                if (cur < minv[j]) {
                    minv[j] = cur;
                    way[j] = j0;
                }
                if (minv[j] < delta) {
                    delta = minv[j];
                    j1 = j;
                }
            }
            for (int j = 0; j <= N; ++j) {
                if (used[j]) {
                    potU[p[j]] += delta;
                    potV[j] -= delta;
                } else {
                    minv[j] -= delta;
                }
            }
            j0 = j1;
        } while (p[j0] != 0);
        do {
            int j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0 != 0);
    }

    // For min-cost: potU[i] + potV[j] <= cost[i][j].
    // For j > K, cost = 0, so potU[i] + potV[j] <= 0.
    // Let c0 = max_{j > K} potV[j] (actually all dummy cols have same min? Just shift by max dummy).
    // Wait: for EVERY dummy col j > K, potU[i] + potV[j] <= 0 => -potU[i] >= potV[j].
    // Set shift = min_{j > K} (-potV[j]) so for dummy cols -potU[i] - shift >= 0,
    // and for real cols (-potU[i] - shift) + (-potV[j] + shift) >= logEdgeW[i][j] - logMiss!
    double maxDummyV = -1e300;
    for (int j = K + 1; j <= N; ++j) maxDummyV = std::max(maxDummyV, potV[j]);
    u.resize(K);
    v.resize(K);
    for (int i = 0; i < K; ++i) {
        u[i] = logMiss + std::max(0.0, -potU[i + 1] - maxDummyV);
    }
    for (int j = 0; j < K; ++j) {
        v[j] = std::max(0.0, -potV[j + 1] + maxDummyV);
    }
    // Enforce strict feasibility against tiny floating rounding
    for (int i = 0; i < K; ++i) {
        if (u[i] < logMiss) u[i] = logMiss;
        for (int j = 0; j < K; ++j) {
            if (u[i] + v[j] < logEdgeW[i][j]) {
                u[i] = logEdgeW[i][j] - v[j];
            }
        }
    }
}

// Exact Forward-Backward Bitmask DP for partial matching marginals & logZ (K <= 14).
// Prior: P(M) = (K - |M|)! / K! * (1 - rho)^|M| * rho^(K - |M|).
// Returns logZ = log sum_M (K - |M|)! * rho^(K-|M|) * (1-rho)^|M| * exp(sum_{(i,j) in M} LLR[i][j]) - log(K!).
inline double exactPartialMatchingMarginals(
    int K,
    const std::vector<std::vector<double>>& llr,
    double rho,
    std::vector<std::vector<double>>& gamma) {

    gamma.assign(K, std::vector<double>(K, 0.0));
    if (K <= 0) return 0.0;

    rho = std::min(std::max(rho, 1e-9), 1.0 - 1e-9);
    const double logMiss = std::log(rho);
    const double logMatch = std::log(1.0 - rho);
    const double logKFact = logGammaSafe(K + 1.0);

    std::vector<std::vector<double>> logEdgeW(K, std::vector<double>(K));
    for (int i = 0; i < K; ++i) {
        for (int j = 0; j < K; ++j) {
            logEdgeW[i][j] = logMatch + llr[i][j];
        }
    }

    if (K == 1) {
        double a = logEdgeW[0][0]; // (1-1)! = 1
        double b = logMiss;        // (1-0)! = 1
        double logZ = logSumExp(a, b);
        gamma[0][0] = clampProb(std::exp(std::min(0.0, a - logZ)));
        return logZ;
    }

    if (K <= 14) {
        // Compute dual potentials so every shifted linear weight is in [0, 1] and optimal matching ~ 1.0
        std::vector<double> u, v;
        computeDualPotentials(K, logEdgeW, logMiss, u, v);

        double sumU = 0.0, sumV = 0.0;
        for (int i = 0; i < K; ++i) { sumU += u[i]; sumV += v[i]; }

        std::vector<double> wMiss(K);
        std::vector<std::vector<double>> wEdge(K, std::vector<double>(K));
        for (int i = 0; i < K; ++i) {
            wMiss[i] = std::exp(std::min(0.0, logMiss - u[i]));
            for (int j = 0; j < K; ++j) {
                wEdge[i][j] = std::exp(std::min(0.0, logEdgeW[i][j] - u[i] - v[j]));
            }
        }

        const int fullMask = 1 << K;
        // Precompute terminal factor term[mask] = (K - pop(mask))! / K! * exp(-sum_{j not in mask} v[j])
        std::vector<double> factRatio(K + 1, 1.0);
        for (int m = 0; m <= K; ++m) {
            factRatio[m] = std::exp(logGammaSafe(K - m + 1.0) - logKFact);
        }

        std::vector<double> sumUnmatchedV(fullMask, 0.0);
        sumUnmatchedV[0] = sumV;
        for (int mask = 1; mask < fullMask; ++mask) {
            int lsb = mask & -mask;
            int bit = __builtin_ctz(lsb);
            sumUnmatchedV[mask] = sumUnmatchedV[mask ^ lsb] - v[bit];
        }

        // Forward DP in scaled linear space: fwd[i][mask]
        std::vector<std::vector<double>> fwd(K + 1, std::vector<double>(fullMask, 0.0));
        fwd[0][0] = 1.0;
        for (int i = 0; i < K; ++i) {
            const auto& cur = fwd[i];
            auto& nxt = fwd[i + 1];
            const double wm = wMiss[i];
            const auto& we = wEdge[i];
            for (int mask = 0; mask < fullMask; ++mask) {
                const double val = cur[mask];
                if (val == 0.0) continue;
                nxt[mask] += val * wm;
                int avail = ((fullMask - 1) ^ mask);
                while (avail) {
                    int lsb = avail & -avail;
                    int j = __builtin_ctz(lsb);
                    nxt[mask | lsb] += val * we[j];
                    avail ^= lsb;
                }
            }
        }

        // Backward DP in scaled linear space + simultaneous marginal accumulation
        std::vector<double> bwdNext(fullMask, 0.0);
        for (int mask = 0; mask < fullMask; ++mask) {
            int m = __builtin_popcount(mask);
            bwdNext[mask] = factRatio[m] * std::exp(std::min(0.0, -sumUnmatchedV[mask]));
        }

        double Z = 0.0;
        for (int mask = 0; mask < fullMask; ++mask) {
            Z += fwd[K][mask] * bwdNext[mask];
        }

        if (Z > 1e-250 && std::isfinite(Z)) {
            std::vector<double> bwdCur(fullMask, 0.0);
            for (int i = K - 1; i >= 0; --i) {
                std::fill(bwdCur.begin(), bwdCur.end(), 0.0);
                const auto& fRow = fwd[i];
                const double wm = wMiss[i];
                const auto& we = wEdge[i];
                std::vector<double> edgeAcc(K, 0.0);

                for (int mask = 0; mask < fullMask; ++mask) {
                    const double fVal = fRow[mask];
                    double acc = wm * bwdNext[mask];
                    int avail = ((fullMask - 1) ^ mask);
                    while (avail) {
                        int lsb = avail & -avail;
                        int j = __builtin_ctz(lsb);
                        double contrib = we[j] * bwdNext[mask | lsb];
                        acc += contrib;
                        if (fVal > 0.0) edgeAcc[j] += fVal * contrib;
                        avail ^= lsb;
                    }
                    bwdCur[mask] = acc;
                }
                for (int j = 0; j < K; ++j) {
                    gamma[i][j] = clampProb(edgeAcc[j] / Z);
                }
                bwdNext.swap(bwdCur);
            }
            return std::log(Z) + sumU + sumV;
        }

        // Ultra-safe log-space fallback if Z ever underflowed
        std::vector<std::vector<double>> lfwd(K + 1, std::vector<double>(fullMask, kNegInf));
        lfwd[0][0] = 0.0;
        for (int i = 0; i < K; ++i) {
            for (int mask = 0; mask < fullMask; ++mask) {
                double val = lfwd[i][mask];
                if (val <= kNegInf) continue;
                lfwd[i + 1][mask] = logSumExp(lfwd[i + 1][mask], val + logMiss);
                for (int j = 0; j < K; ++j) {
                    if (mask & (1 << j)) continue;
                    int nm = mask | (1 << j);
                    lfwd[i + 1][nm] = logSumExp(lfwd[i + 1][nm], val + logEdgeW[i][j]);
                }
            }
        }
        std::vector<double> lbwdNext(fullMask, kNegInf);
        for (int mask = 0; mask < fullMask; ++mask) {
            int m = __builtin_popcount(mask);
            lbwdNext[mask] = logGammaSafe(K - m + 1.0) - logKFact;
        }
        double logZ = kNegInf;
        for (int mask = 0; mask < fullMask; ++mask) {
            if (lfwd[K][mask] > kNegInf) logZ = logSumExp(logZ, lfwd[K][mask] + lbwdNext[mask]);
        }
        std::vector<double> lbwdCur(fullMask, kNegInf);
        for (int i = K - 1; i >= 0; --i) {
            std::fill(lbwdCur.begin(), lbwdCur.end(), kNegInf);
            std::vector<double> edgeLog(K, kNegInf);
            for (int mask = 0; mask < fullMask; ++mask) {
                double acc = logMiss + lbwdNext[mask];
                double fVal = lfwd[i][mask];
                for (int j = 0; j < K; ++j) {
                    if (mask & (1 << j)) continue;
                    double c = logEdgeW[i][j] + lbwdNext[mask | (1 << j)];
                    acc = logSumExp(acc, c);
                    if (fVal > kNegInf) edgeLog[j] = logSumExp(edgeLog[j], fVal + c);
                }
                lbwdCur[mask] = acc;
            }
            for (int j = 0; j < K; ++j) {
                gamma[i][j] = clampProb(std::exp(std::min(0.0, edgeLog[j] - logZ)));
            }
            lbwdNext.swap(lbwdCur);
        }
        return logZ;
    }

    // For K > 14 (strange inputs): Damped Bethe Belief Propagation for partial matchings
    // Messages: mRtoC[i][j] = log belief from entrance i to exit j (relative to unmatched)
    //           mCtoR[j][i] = log belief from exit j to entrance i
    // Approximate per-edge prior ratio with effective unmatched factor (1 - rho) / (K * rho)
    // Wait: at steady state around m matching, adding one edge loses factor (K-m) from (K-m)!
    // Using exact local factor with expected unmatched count.
    std::vector<std::vector<double>> mRtoC(K, std::vector<double>(K, 0.0));
    std::vector<std::vector<double>> mCtoR(K, std::vector<double>(K, 0.0));
    const double baseLogBias = std::log((1.0 - rho) / std::max(rho, 1e-9));

    for (int iter = 0; iter < 50; ++iter) {
        // Row-to-col updates
        for (int i = 0; i < K; ++i) {
            std::vector<double> vals(K);
            for (int j = 0; j < K; ++j) vals[j] = baseLogBias + llr[i][j] + mCtoR[j][i];
            for (int j = 0; j < K; ++j) {
                double excl = 0.0; // unmatched option has log-weight 0
                for (int j2 = 0; j2 < K; ++j2) {
                    if (j2 != j) excl = logSumExp(excl, vals[j2]);
                }
                double newMsg = baseLogBias + llr[i][j] - excl;
                mRtoC[i][j] = 0.5 * mRtoC[i][j] + 0.5 * newMsg;
            }
        }
        // Col-to-row updates
        for (int j = 0; j < K; ++j) {
            for (int i = 0; i < K; ++i) {
                double excl = 0.0; // exit j unmatched has log-weight 0
                for (int i2 = 0; i2 < K; ++i2) {
                    if (i2 != i) excl = logSumExp(excl, mRtoC[i2][j]);
                }
                double newMsg = -excl;
                mCtoR[j][i] = 0.5 * mCtoR[j][i] + 0.5 * newMsg;
            }
        }
    }
    double approxLogZ = 0.0;
    for (int i = 0; i < K; ++i) {
        double denom = 0.0; // unmatched
        for (int j = 0; j < K; ++j) {
            denom = logSumExp(denom, baseLogBias + llr[i][j] + mCtoR[j][i]);
        }
        for (int j = 0; j < K; ++j) {
            gamma[i][j] = clampProb(std::exp(std::min(0.0, baseLogBias + llr[i][j] + mCtoR[j][i] - denom)));
        }
        approxLogZ += denom + logMiss;
    }
    return approxLogZ;
}

// Weighted MLE for Negative Binomial with per-observation exposure e_k:
//   c_k ~ NB(mean = lam * e_k, dispersion = r)
// Uses exact MM fixed-point for lam given r + Golden-section search on log(r).
struct ObsCEW {
    int c;
    double e;
    double w;
};

inline double negBinWeightedLogLik(const std::vector<ObsCEW>& obs, double lam, double r,
                                   double priorMean, double priorW, double rPriorLogCenter, double rPriorStrength) {
    double ll = 0.0;
    for (const auto& o : obs) {
        if (o.w <= 0.0) continue;
        ll += o.w * negBinLogPmf(o.c, lam * o.e, r);
    }
    // Weak conjugate-like regularization on lam and log(r)
    if (priorW > 0.0) {
        ll += priorW * (priorMean * std::log(std::max(lam, 1e-9)) - lam);
    }
    double dLogR = std::log(r) - rPriorLogCenter;
    ll -= 0.5 * rPriorStrength * dLogR * dLogR;
    return ll;
}

inline double optimizeLamGivenR(const std::vector<ObsCEW>& obs, double r,
                                double lamInit, double priorMean, double priorW,
                                double minLam, double maxLam) {
    double sumWC = priorW * priorMean;
    double sumWE = priorW;
    for (const auto& o : obs) {
        sumWC += o.w * o.c;
        sumWE += o.w * o.e;
    }
    double lam = std::min(maxLam, std::max(minLam, (sumWE > 0.0) ? (sumWC / sumWE) : lamInit));
    // Exact fixed-point iteration for exposure-weighted NegBin MLE
    for (int it = 0; it < 8; ++it) {
        double denom = priorW;
        for (const auto& o : obs) {
            denom += o.w * o.e * (static_cast<double>(o.c) + r) / (r + lam * o.e);
        }
        double nextLam = sumWC / std::max(denom, 1e-12);
        nextLam = std::min(maxLam, std::max(minLam, nextLam));
        if (std::abs(nextLam - lam) <= 1e-5 * std::max(1.0, lam)) {
            lam = nextLam;
            break;
        }
        lam = nextLam;
    }
    return lam;
}

inline void fitNegBinMLE(const std::vector<ObsCEW>& obs,
                         double& lamOut, double& rOut,
                         double priorMean, double priorW,
                         double minLam = 1e-4, double maxLam = 1e5,
                         double minLogR = -2.3, double maxLogR = 5.0,
                         double rPriorLogCenter = 0.5, double rPriorStrength = 0.1) {
    // Golden-section search on logR in [minLogR, maxLogR]
    static constexpr double kInvPhi = 0.6180339887498949;
    double a = minLogR, b = maxLogR;
    double c1 = b - kInvPhi * (b - a);
    double c2 = a + kInvPhi * (b - a);

    auto evalLogR = [&](double logR, double& lamBest) {
        double r = std::exp(logR);
        lamBest = optimizeLamGivenR(obs, r, lamOut, priorMean, priorW, minLam, maxLam);
        return negBinWeightedLogLik(obs, lamBest, r, priorMean, priorW, rPriorLogCenter, rPriorStrength);
    };

    double lam1 = lamOut, lam2 = lamOut;
    double f1 = evalLogR(c1, lam1);
    double f2 = evalLogR(c2, lam2);

    for (int it = 0; it < 14; ++it) {
        if (f1 < f2) {
            a = c1;
            c1 = c2; f1 = f2; lam1 = lam2;
            c2 = a + kInvPhi * (b - a);
            f2 = evalLogR(c2, lam2);
        } else {
            b = c2;
            c2 = c1; f2 = f1; lam2 = lam1;
            c1 = b - kInvPhi * (b - a);
            f1 = evalLogR(c1, lam1);
        }
    }
    if (f1 >= f2) {
        rOut = std::exp(c1);
        lamOut = lam1;
    } else {
        rOut = std::exp(c2);
        lamOut = lam2;
    }
}

// Fast histogram-compressed NegBin MLE for unit-exposure observations (false components).
inline void fitUnitNegBinMLE(const std::vector<int>& counts, const std::vector<double>& weights,
                             double& muOut, double& rOut,
                             double priorMean, double priorW,
                             double minMu = 1e-4, double maxMu = 1e5,
                             double minLogR = -2.3, double maxLogR = 5.0,
                             double rPriorLogCenter = 0.0, double rPriorStrength = 0.1) {
    // Compress by unique count value
    int maxC = 0;
    for (int c : counts) if (c > maxC) maxC = c;
    std::vector<ObsCEW> comp;
    if (maxC <= 512) {
        std::vector<double> hist(maxC + 1, 0.0);
        for (size_t i = 0; i < counts.size(); ++i) {
            if (counts[i] >= 0 && weights[i] > 0.0) hist[counts[i]] += weights[i];
        }
        for (int c = 0; c <= maxC; ++c) {
            if (hist[c] > 1e-12) comp.push_back({c, 1.0, hist[c]});
        }
    } else {
        std::vector<std::pair<int, double>> pairs;
        pairs.reserve(counts.size());
        for (size_t i = 0; i < counts.size(); ++i) {
            if (counts[i] >= 0 && weights[i] > 0.0) pairs.emplace_back(counts[i], weights[i]);
        }
        ::steady::sort(pairs.begin(), pairs.end());
        for (const auto& p : pairs) {
            if (!comp.empty() && comp.back().c == p.first) comp.back().w += p.second;
            else comp.push_back({p.first, 1.0, p.second});
        }
    }
    fitNegBinMLE(comp, muOut, rOut, priorMean, priorW, minMu, maxMu, minLogR, maxLogR, rPriorLogCenter, rPriorStrength);
}

// Normal-Inverse-Gamma marginal log-likelihood of c normal scores z_1..z_c
// with sumZ = sum(z_m), sumZ2 = sum(z_m^2).
inline double nigMarginalLogLik(int c, double sumZ, double sumZ2,
                                double kappa0, double alpha0, double beta0) {
    if (c <= 0) return 0.0;
    const double cd = static_cast<double>(c);
    const double zbar = sumZ / cd;
    // Small variance floor (0.0004 = 0.02^2) guards against degenerate discrete ties
    const double sxx = std::max(0.0, sumZ2 - cd * zbar * zbar) + cd * 0.0004;
    const double kappaN = kappa0 + cd;
    const double alphaN = alpha0 + 0.5 * cd;
    const double betaN  = beta0 + 0.5 * sxx + (kappa0 * cd * zbar * zbar) / (2.0 * kappaN);
    return -0.5 * cd * kLog2Pi
           + 0.5 * std::log(kappa0 / kappaN)
           + alpha0 * std::log(beta0) - alphaN * std::log(betaN)
           + logGammaSafe(alphaN) - logGammaSafe(alpha0);
}

// H1 edge-level PIT marginal log-likelihood: z_m ~ N(mu_e, 1), mu_e ~ N(0, tau1^2).
inline double h1PitLogLik(int c, double sumZ, double sumZ2, double tau1) {
    if (c <= 0) return 0.0;
    const double cd = static_cast<double>(c);
    const double t2 = tau1 * tau1;
    const double denom = 1.0 + cd * t2;
    return -0.5 * cd * kLog2Pi
           - 0.5 * std::log(denom)
           - 0.5 * (sumZ2 - (t2 * sumZ * sumZ) / denom);
}

struct RepeatData {
    int K = 0;
    double R = 0.0;
    std::vector<std::vector<int>> counts;
    std::vector<std::vector<std::vector<int>>> lengths;
};

struct EdgeLenCache {
    // Per edge (c > 0): precomputed log densities under each length hypothesis
    double logP_trueLen = 0.0;      // true edge (with tiny bg contamination + H1 PIT shift tolerance)
    double logP_falseBg = 0.0;      // background false length (excess + trunc mixture)
    double logP_falseLocScale = 0.0;// edge-level PIT NIG (catches shifted, clumped, wide hotspots!)
};

enum class LengthMode {
    KnownGeomSpan,  // alpha = 1 from knownLengths
    KnownPureTrunc, // alpha = 0 from knownLengths
    SelfLearned,    // learn true excess-length from repeats
    CountOnly       // no length info
};

struct ModelParams {
    LengthMode lenMode = LengthMode::KnownGeomSpan;
    double gammaExp = 1.0; // exposure exponent for true counts: effExp = exp^gammaExp

    // True count: 2-component NegBin mixture
    double pi1a = 0.7;
    double lam1a = 10.0, r1a = 2.0;
    double lam1b = 2.0,  r1b = 1.0;

    // False edge: 4-component mixture (0a: bg, 0b: diff-len hotspot, 0c: true-len hotspot, tail: power-law)
    double pi0a = 0.96;
    double pi0b = 0.015;
    double pi0c = 0.015;
    double piTail = 0.01;
    double mu0a = 0.05, r0a = 5.0;
    double mu0b = 15.0, r0b = 1.0;
    double mu0c = 15.0, r0c = 1.0;

    // Missing true exit rate
    double rho = 0.05;

    // Learned length densities
    AdaptiveDensity falseExcess;
    AdaptiveDensity falseRaw;
    double wFalseExcess = 0.5;
    AdaptiveDensity selfTrueExcess;

    // Diagnostics / effective counts for Bayesian uncertainty quadrature
    double nEntrances = 0.0;
    double nMatched = 0.0;
    double nFalse = 0.0;
    double nHotDiff = 0.0;
    double nHotMimic = 0.0;
    double logLik = kNegInf;
    double penalizedLogLik = kNegInf;
};

inline double evalTrueCountLogP(int c, double effExp, const ModelParams& mp) {
    double lpA = std::log(std::max(mp.pi1a, 1e-9)) + negBinLogPmf(c, mp.lam1a * effExp, mp.r1a);
    double lpB = std::log(std::max(1.0 - mp.pi1a, 1e-9)) + negBinLogPmf(c, mp.lam1b * effExp, mp.r1b);
    return logSumExp(lpA, lpB);
}

inline void evalEdgeLogProbs(int c, double effExp, const EdgeLenCache& lc,
                             const ModelParams& mp,
                             double& logPTrue, double& logPFalse,
                             std::array<double, 4>& logPFalseComp) {
    logPTrue = evalTrueCountLogP(c, effExp, mp) + (c > 0 ? lc.logP_trueLen : 0.0);

    double lp0aLen = (c > 0) ? lc.logP_falseBg : 0.0;
    double lp0bLen = (c > 0) ? logSumExp(std::log(0.5) + lc.logP_falseLocScale,
                                         std::log(0.5) + lc.logP_falseBg) : 0.0;
    double lp0cLen = (c > 0) ? lc.logP_trueLen : 0.0;
    double lpTailLen = (c > 0) ? logSumExp(std::log(0.5) + lc.logP_trueLen,
                                           std::log(0.5) + lc.logP_falseLocScale) : 0.0;

    logPFalseComp[0] = std::log(std::max(mp.pi0a, 1e-12)) + negBinLogPmf(c, mp.mu0a, mp.r0a) + lp0aLen;
    logPFalseComp[1] = std::log(std::max(mp.pi0b, 1e-12)) + negBinLogPmf(c, mp.mu0b, mp.r0b) + lp0bLen;
    logPFalseComp[2] = std::log(std::max(mp.pi0c, 1e-12)) + negBinLogPmf(c, mp.mu0c, mp.r0c) + lp0cLen;
    logPFalseComp[3] = std::log(std::max(mp.piTail, 1e-12)) + powerLawLogPmf(c) + lpTailLen;

    logPFalse = logSumExp(logSumExp(logPFalseComp[0], logPFalseComp[1]),
                          logSumExp(logPFalseComp[2], logPFalseComp[3]));
}

inline void computeEdgeLenCaches(const std::vector<RepeatData>& data,
                                 const AdaptiveDensity& knownDen,
                                 const ModelParams& mp,
                                 std::vector<std::vector<std::vector<EdgeLenCache>>>& cache) {
    const size_t nRep = data.size();
    cache.resize(nRep);
    const bool useKnown = (mp.lenMode == LengthMode::KnownGeomSpan || mp.lenMode == LengthMode::KnownPureTrunc) && knownDen.valid();
    const bool useSelf  = (mp.lenMode == LengthMode::SelfLearned) && mp.selfTrueExcess.valid();
    const int alpha = (mp.lenMode == LengthMode::KnownGeomSpan) ? 1 : 0;
    const bool useLen = (useKnown || useSelf);

    const double meanTrueRate = mp.pi1a * mp.lam1a + (1.0 - mp.pi1a) * mp.lam1b;
    const bool allowClumpNIG = useKnown ? knownDen.sharp() : (useSelf ? mp.selfTrueExcess.sharp() : false);

    for (size_t r = 0; r < nRep; ++r) {
        const RepeatData& rd = data[r];
        cache[r].assign(rd.K, std::vector<EdgeLenCache>(rd.K));
        if (!useLen || rd.K <= 0) continue;

        double rawExp = useKnown ? knownDen.spanExposure(rd.R, alpha) : 1.0;
        double effExp = std::pow(rawExp, mp.gammaExp);
        double epsF = std::min(0.12, std::max(0.005, mp.mu0a / std::max(mp.mu0a + meanTrueRate * effExp, 1e-6)));

        for (int i = 0; i < rd.K; ++i) {
            for (int j = 0; j < rd.K; ++j) {
                const auto& lens = rd.lengths[i][j];
                const int c = static_cast<int>(lens.size());
                if (c == 0) continue;

                double sumTrueRaw = 0.0;
                double sumTrueContam = 0.0;
                double sumFalseExc = 0.0;
                double sumFalseRaw = 0.0;
                double sumZ = 0.0, sumZ2 = 0.0, sumPhiZ = 0.0;

                for (int L : lens) {
                    const double ld = static_cast<double>(L);
                    const double exc = std::max(0.5, ld - rd.R);

                    double lpT = 0.0, u = 0.5;
                    if (useKnown) {
                        lpT = knownDen.spanningLogPdf(ld, rd.R, alpha);
                        u = knownDen.spanningCdf(ld, rd.R, alpha);
                    } else {
                        lpT = mp.selfTrueExcess.logPdf(exc);
                        u = clampProb(1.0 - mp.selfTrueExcess.survival0(exc));
                    }

                    double lpFE = mp.falseExcess.valid() ? mp.falseExcess.logPdf(exc) : lpT;
                    double lpFR = mp.falseRaw.valid() ? mp.falseRaw.truncatedLogPdf(ld, rd.R) : lpFE;
                    double lpFBg = logSumExp(std::log(std::max(mp.wFalseExcess, 1e-6)) + lpFE,
                                             std::log(std::max(1.0 - mp.wFalseExcess, 1e-6)) + lpFR);

                    sumTrueRaw += lpT;
                    sumTrueContam += logSumExp(std::log(1.0 - epsF) + lpT, std::log(epsF) + lpFBg);
                    sumFalseExc += lpFE;
                    sumFalseRaw += lpFR;

                    double z = normInvCdf(u);
                    z = std::min(4.2, std::max(-4.2, z));
                    sumZ += z;
                    sumZ2 += z * z;
                    sumPhiZ += -0.5 * kLog2Pi - 0.5 * z * z;
                }

                EdgeLenCache& ec = cache[r][i][j];
                ec.logP_falseBg = logSumExp(std::log(std::max(mp.wFalseExcess, 1e-6)) + sumFalseExc,
                                            std::log(std::max(1.0 - mp.wFalseExcess, 1e-6)) + sumFalseRaw);

                // H1 with gentle edge-level shift tolerance tau1 = 0.15
                double h1Pit = h1PitLogLik(c, sumZ, sumZ2, 0.15);
                ec.logP_trueLen = sumTrueContam + (h1Pit - sumPhiZ);

                // H0 loc-scale: mixture of shifted/wide NIG and clumped/duplicate NIG
                double qShift = nigMarginalLogLik(c, sumZ, sumZ2, 0.25, 1.5, 1.5);
                double qLoc = qShift;
                if (allowClumpNIG && c >= 3) {
                    double qClump = nigMarginalLogLik(c, sumZ, sumZ2, 0.05, 1.5, 0.02);
                    qLoc = logSumExp(std::log(0.6) + qShift, std::log(0.4) + qClump);
                }
                ec.logP_falseLocScale = sumTrueRaw + (qLoc - sumPhiZ);
            }
        }
    }
}

// Compute exact E-step marginals and exact dataset marginal log-likelihood.
inline double runEStep(const std::vector<RepeatData>& data,
                       const AdaptiveDensity& knownDen,
                       const std::vector<std::vector<std::vector<EdgeLenCache>>>& cache,
                       const ModelParams& mp,
                       std::vector<std::vector<std::vector<double>>>& gamma,
                       std::vector<std::vector<std::vector<std::array<double, 4>>>>* falseResp = nullptr) {
    const size_t nRep = data.size();
    gamma.resize(nRep);
    if (falseResp) falseResp->resize(nRep);

    const bool useKnown = (mp.lenMode == LengthMode::KnownGeomSpan || mp.lenMode == LengthMode::KnownPureTrunc) && knownDen.valid();
    const int alpha = (mp.lenMode == LengthMode::KnownGeomSpan) ? 1 : 0;
    double totalLogLik = 0.0;

    for (size_t r = 0; r < nRep; ++r) {
        const RepeatData& rd = data[r];
        if (rd.K <= 0) {
            gamma[r].clear();
            if (falseResp) (*falseResp)[r].clear();
            continue;
        }
        double rawExp = useKnown ? knownDen.spanExposure(rd.R, alpha) : 1.0;
        double effExp = std::pow(rawExp, mp.gammaExp);

        std::vector<std::vector<double>> llr(rd.K, std::vector<double>(rd.K, 0.0));
        if (falseResp) (*falseResp)[r].assign(rd.K, std::vector<std::array<double, 4>>(rd.K));
        double sumLogPFalse = 0.0;

        for (int i = 0; i < rd.K; ++i) {
            for (int j = 0; j < rd.K; ++j) {
                double lpT, lpF;
                std::array<double, 4> lpFC;
                evalEdgeLogProbs(rd.counts[i][j], effExp, cache[r][i][j], mp, lpT, lpF, lpFC);
                llr[i][j] = lpT - lpF;
                sumLogPFalse += lpF;
                if (falseResp) {
                    for (int t = 0; t < 4; ++t) {
                        (*falseResp)[r][i][j][t] = clampProb(std::exp(std::min(0.0, lpFC[t] - lpF)));
                    }
                }
            }
        }
        double logZ = exactPartialMatchingMarginals(rd.K, llr, mp.rho, gamma[r]);
        totalLogLik += sumLogPFalse + logZ;
    }
    return totalLogLik;
}

// Initialize responsibilities gamma either count-led or length-led.
inline void initializeGamma(const std::vector<RepeatData>& data,
                            const AdaptiveDensity& knownDen,
                            LengthMode lenMode,
                            int initType, // 0: count-led, 1: length-led
                            std::vector<std::vector<std::vector<double>>>& gamma) {
    const size_t nRep = data.size();
    gamma.resize(nRep);
    const bool useKnown = (lenMode == LengthMode::KnownGeomSpan || lenMode == LengthMode::KnownPureTrunc) && knownDen.valid();
    const int alpha = (lenMode == LengthMode::KnownGeomSpan) ? 1 : 0;

    // Estimate rough scale of excess lengths for length-led init
    double roughRange = 2000.0;
    if (knownDen.valid()) roughRange = std::max(500.0, knownDen.hi() - knownDen.lo());

    for (size_t r = 0; r < nRep; ++r) {
        const RepeatData& rd = data[r];
        if (rd.K <= 0) { gamma[r].clear(); continue; }
        std::vector<std::vector<double>> score(rd.K, std::vector<double>(rd.K, 0.0));
        for (int i = 0; i < rd.K; ++i) {
            double rowMax = 0.0;
            for (int j = 0; j < rd.K; ++j) rowMax = std::max(rowMax, static_cast<double>(rd.counts[i][j]));
            for (int j = 0; j < rd.K; ++j) {
                const int c = rd.counts[i][j];
                if (initType == 0 || !useKnown) {
                    // Count-led: log(c + 0.5) relative to background
                    score[i][j] = 1.5 * std::log(c + 0.3) - 0.5;
                } else {
                    // Length-led: prefer edges whose lengths fit knownDen well (including PIT consistency!)
                    if (c == 0) {
                        score[i][j] = -1.0;
                    } else {
                        double lenScore = 0.0;
                        double sumZ = 0.0, sumZ2 = 0.0;
                        const double logUnif = -std::log(roughRange);
                        for (int L : rd.lengths[i][j]) {
                            double lp = knownDen.spanningLogPdf(L, rd.R, alpha);
                            lenScore += std::max(-4.0, std::min(4.0, lp - logUnif));
                            double z = std::min(4.0, std::max(-4.0, normInvCdf(knownDen.spanningCdf(L, rd.R, alpha))));
                            sumZ += z; sumZ2 += z * z;
                        }
                        double qShift = nigMarginalLogLik(c, sumZ, sumZ2, 0.25, 1.5, 1.5);
                        double qClump = (knownDen.sharp() && c >= 3)
                                      ? nigMarginalLogLik(c, sumZ, sumZ2, 0.05, 1.5, 0.02)
                                      : kNegInf;
                        double qH1 = h1PitLogLik(c, sumZ, sumZ2, 0.15);
                        double pitDiff = qH1 - logSumExp(std::log(0.6) + qShift, std::log(0.4) + qClump);
                        score[i][j] = 0.8 * std::log(c + 0.5) + 0.5 * lenScore + 0.6 * std::max(-15.0, std::min(8.0, pitDiff));
                    }
                }
            }
        }
        exactPartialMatchingMarginals(rd.K, score, 0.05, gamma[r]);
    }
}

inline ModelParams fitModelEM(const std::vector<RepeatData>& data,
                              const AdaptiveDensity& knownDen,
                              LengthMode lenMode,
                              double gammaExp,
                              int initType,
                              int maxIters = 18) {
    ModelParams mp;
    mp.lenMode = lenMode;
    mp.gammaExp = gammaExp;

    const size_t nRep = data.size();
    const bool useKnown = (lenMode == LengthMode::KnownGeomSpan || lenMode == LengthMode::KnownPureTrunc) && knownDen.valid();
    const int alpha = (lenMode == LengthMode::KnownGeomSpan) ? 1 : 0;

    // Collect flat fragment vectors once
    std::vector<double> allExcess, allRaw;
    size_t totalEdges = 0;
    for (const auto& rd : data) {
        totalEdges += static_cast<size_t>(rd.K) * rd.K;
        for (int i = 0; i < rd.K; ++i)
            for (int j = 0; j < rd.K; ++j)
                for (int L : rd.lengths[i][j]) {
                    allExcess.push_back(std::max(0.5, static_cast<double>(L) - rd.R));
                    allRaw.push_back(static_cast<double>(L));
                }
    }
    if (totalEdges == 0) {
        mp.logLik = 0.0;
        mp.penalizedLogLik = 0.0;
        return mp;
    }

    // Initialize responsibilities
    std::vector<std::vector<std::vector<double>>> gamma;
    initializeGamma(data, knownDen, lenMode, initType, gamma);

    // Initialize falseResp heuristically for first M-step
    std::vector<std::vector<std::vector<std::array<double, 4>>>> falseResp(nRep);
    for (size_t r = 0; r < nRep; ++r) {
        const RepeatData& rd = data[r];
        falseResp[r].assign(rd.K, std::vector<std::array<double, 4>>(rd.K));
        for (int i = 0; i < rd.K; ++i) {
            for (int j = 0; j < rd.K; ++j) {
                int c = rd.counts[i][j];
                if (c <= 2) falseResp[r][i][j] = {0.96, 0.015, 0.015, 0.01};
                else        falseResp[r][i][j] = {0.10, 0.45, 0.40, 0.05};
            }
        }
    }

    std::vector<std::vector<std::vector<EdgeLenCache>>> cache;
    double prevLL = kNegInf;

    for (int iter = 0; iter < maxIters; ++iter) {
        // ---- M-step ----
        std::vector<ObsCEW> trueObsA, trueObsB;
        std::vector<int> fCounts;
        std::vector<double> w0a, w0b, w0c;
        trueObsA.reserve(totalEdges / 2 + 1);
        trueObsB.reserve(totalEdges / 2 + 1);
        fCounts.reserve(totalEdges);
        w0a.reserve(totalEdges); w0b.reserve(totalEdges); w0c.reserve(totalEdges);

        std::vector<double> fragTrueW, fragFalseW;
        fragTrueW.reserve(allExcess.size());
        fragFalseW.reserve(allExcess.size());

        double sumEnt = 0.0, sumMatch = 0.0;
        double sumFalse = 0.0, sum0a = 0.0, sum0b = 0.0, sum0c = 0.0;
        double sumTrueA = 0.0, sumTrueB = 0.0;

        for (size_t r = 0; r < nRep; ++r) {
            const RepeatData& rd = data[r];
            if (rd.K <= 0) continue;
            sumEnt += rd.K;
            double rawExp = useKnown ? knownDen.spanExposure(rd.R, alpha) : 1.0;
            double effExp = std::pow(rawExp, mp.gammaExp);

            for (int i = 0; i < rd.K; ++i) {
                for (int j = 0; j < rd.K; ++j) {
                    const double g1 = gamma[r][i][j];
                    const double g0 = 1.0 - g1;
                    const int c = rd.counts[i][j];
                    sumMatch += g1;
                    sumFalse += g0;

                    // Soft responsibility split for 2-component true count mixture
                    double lpA = std::log(std::max(mp.pi1a, 1e-6)) + negBinLogPmf(c, mp.lam1a * effExp, mp.r1a);
                    double lpB = std::log(std::max(1.0 - mp.pi1a, 1e-6)) + negBinLogPmf(c, mp.lam1b * effExp, mp.r1b);
                    double lseT = logSumExp(lpA, lpB);
                    double rA = (iter == 0) ? (c > 3 ? 0.8 : 0.2) : clampProb(std::exp(std::min(0.0, lpA - lseT)));
                    double rB = 1.0 - rA;

                    if (g1 * rA > 1e-9) { trueObsA.push_back({c, effExp, g1 * rA}); sumTrueA += g1 * rA; }
                    if (g1 * rB > 1e-9) { trueObsB.push_back({c, effExp, g1 * rB}); sumTrueB += g1 * rB; }

                    const auto& fr = falseResp[r][i][j];
                    fCounts.push_back(c);
                    w0a.push_back(g0 * fr[0]);
                    w0b.push_back(g0 * fr[1]);
                    w0c.push_back(g0 * fr[2]);
                    sum0a += g0 * fr[0];
                    sum0b += g0 * fr[1];
                    sum0c += g0 * fr[2];

                    const size_t nf = rd.lengths[i][j].size();
                    for (size_t k = 0; k < nf; ++k) {
                        fragTrueW.push_back(g1);
                        fragFalseW.push_back(g0 * (fr[0] + 0.5 * fr[1]) + 1e-5);
                    }
                }
            }
        }

        // Fit true count mixture
        mp.pi1a = std::min(0.95, std::max(0.05, (sumTrueA + 1.0) / (sumTrueA + sumTrueB + 2.0)));
        fitNegBinMLE(trueObsA, mp.lam1a, mp.r1a, 15.0, 0.5, 0.05, 1e5, -1.8, 5.0, 0.7, 0.1);
        fitNegBinMLE(trueObsB, mp.lam1b, mp.r1b, 2.0,  0.5, 0.01, 1e5, -1.8, 5.0, 0.0, 0.1);
        if (mp.lam1a < mp.lam1b) {
            std::swap(mp.lam1a, mp.lam1b);
            std::swap(mp.r1a, mp.r1b);
            mp.pi1a = 1.0 - mp.pi1a;
        }

        // Fit false count components
        fitUnitNegBinMLE(fCounts, w0a, mp.mu0a, mp.r0a, 0.05, 1.0, 1e-4, 50.0, -0.5, 5.5, 1.5, 0.15);
        fitUnitNegBinMLE(fCounts, w0b, mp.mu0b, mp.r0b, 15.0, 0.5, std::max(1.5, mp.mu0a * 3.0), 1e5, -2.0, 3.0, 0.0, 0.15);
        fitUnitNegBinMLE(fCounts, w0c, mp.mu0c, mp.r0c, 15.0, 0.5, std::max(1.5, mp.mu0a * 3.0), 1e5, -2.0, 3.0, 0.0, 0.15);

        // Bayesian Dirichlet posterior mean for false mixture weights (scales conservatism with N_false!)
        const double a0a = 6.0, a0b = 0.35, a0c = 0.35, aTail = 0.35;
        const double denomF = sumFalse + a0a + a0b + a0c + aTail;
        mp.pi0a   = (sum0a + a0a) / denomF;
        mp.pi0b   = (sum0b + a0b) / denomF;
        mp.pi0c   = (sum0c + a0c) / denomF;
        mp.piTail = (aTail) / denomF;
        const double piSum = mp.pi0a + mp.pi0b + mp.pi0c + mp.piTail;
        mp.pi0a /= piSum; mp.pi0b /= piSum; mp.pi0c /= piSum; mp.piTail /= piSum;

        // Bayesian Beta posterior mean for missing-exit rate rho
        const double aRho = 0.5, bRho = 4.5;
        mp.rho = std::min(0.85, std::max(1e-5, (sumEnt - sumMatch + aRho) / (sumEnt + aRho + bRho)));

        // Fit false length densities (and self-learned true density if SelfLearned mode)
        if (lenMode != LengthMode::CountOnly && !allExcess.empty()) {
            mp.falseExcess.fitWeighted(allExcess, fragFalseW, 0.0, true);
            mp.falseRaw.fitWeighted(allRaw, fragFalseW, 0.0, true);
            if (lenMode == LengthMode::SelfLearned) {
                mp.selfTrueExcess.fitWeighted(allExcess, fragTrueW, 0.0, false);
            }
            // Optimize mixing weight wFalseExcess between excess-length and truncated-raw false density
            if (mp.falseExcess.valid() && mp.falseRaw.valid()) {
                double llExc = 0.0, llRaw = 0.0;
                size_t idx = 0;
                for (const auto& rd : data) {
                    for (int i = 0; i < rd.K; ++i) {
                        for (int j = 0; j < rd.K; ++j) {
                            for (int L : rd.lengths[i][j]) {
                                double w = fragFalseW[idx++];
                                if (w <= 1e-4) continue;
                                llExc += w * mp.falseExcess.logPdf(std::max(0.5, double(L) - rd.R));
                                llRaw += w * mp.falseRaw.truncatedLogPdf(double(L), rd.R);
                            }
                        }
                    }
                }
                double diff = std::max(-10.0, std::min(10.0, (llExc - llRaw) / std::max(1.0, sumFalse * 0.1)));
                mp.wFalseExcess = std::min(0.95, std::max(0.05, 1.0 / (1.0 + std::exp(-diff))));
            }
        }

        // ---- E-step ----
        computeEdgeLenCaches(data, knownDen, mp, cache);
        double curLL = runEStep(data, knownDen, cache, mp, gamma, &falseResp);

        mp.nEntrances = sumEnt;
        mp.nMatched = sumMatch;
        mp.nFalse = sumFalse;
        mp.nHotDiff = sum0b;
        mp.nHotMimic = sum0c;
        mp.logLik = curLL;

        if (iter >= 3 && std::abs(curLL - prevLL) < 1e-2) {
            break;
        }
        prevLL = curLL;
    }

    // Penalized log-likelihood for model comparison (SelfLearned pays small BIC complexity cost vs Known)
    double penalty = 0.0;
    if (lenMode == LengthMode::SelfLearned && knownDen.valid()) {
        penalty = 35.0; // only override knownLengths when knownLengths genuinely misfits the data!
    } else if (lenMode == LengthMode::CountOnly && knownDen.valid()) {
        penalty = 1e9; // never comparable on different observation spaces
    }
    mp.penalizedLogLik = mp.logLik - penalty;
    return mp;
}

// Compute posterior-predictive averaged marginals integrating over parameter uncertainty
// in (rho, pi0b, pi0c, piTail) using 5 deterministic Beta-quantile quadrature points.
inline void computeBayesianQuadratureMarginals(
    const std::vector<RepeatData>& data,
    const AdaptiveDensity& knownDen,
    const ModelParams& mp,
    std::vector<std::vector<std::vector<double>>>& avgGamma) {

    const size_t nRep = data.size();
    avgGamma.resize(nRep);
    for (size_t r = 0; r < nRep; ++r) {
        avgGamma[r].assign(data[r].K, std::vector<double>(data[r].K, 0.0));
    }

    std::vector<std::vector<std::vector<EdgeLenCache>>> cache;
    computeEdgeLenCaches(data, knownDen, mp, cache);

    // Beta posterior standard errors for rho and hotspot rates
    const double nEntEff = mp.nEntrances + 5.0;
    const double seRho = std::sqrt(mp.rho * (1.0 - mp.rho) / (nEntEff + 1.0));

    const double nFalseEff = mp.nFalse + 7.05;
    const double pHotC = mp.pi0c + mp.piTail;
    const double seHotC = std::sqrt(pHotC * (1.0 - pHotC) / (nFalseEff + 1.0));

    // Deterministic 5-point quadrature (shifts in SE units for rho and hotC)
    struct QuadPt { double w; double zRho; double zHot; };
    const std::array<QuadPt, 5> pts = {{
        {0.40,  0.0,  0.0},
        {0.20,  1.5,  0.0},
        {0.20,  0.0,  1.5},
        {0.10,  2.5,  2.5},
        {0.10, -0.8, -0.8}
    }};

    std::vector<std::vector<std::vector<double>>> gPt;
    for (const auto& pt : pts) {
        ModelParams qmp = mp;
        qmp.rho = std::min(0.85, std::max(1e-5, mp.rho + pt.zRho * seRho));

        double addHot = std::max(-0.5 * mp.pi0c, pt.zHot * seHotC);
        qmp.pi0c = std::max(1e-6, mp.pi0c + 0.7 * addHot);
        qmp.piTail = std::max(1e-6, mp.piTail + 0.3 * addHot);
        qmp.pi0a = std::max(0.05, 1.0 - qmp.pi0b - qmp.pi0c - qmp.piTail);
        double s = qmp.pi0a + qmp.pi0b + qmp.pi0c + qmp.piTail;
        qmp.pi0a /= s; qmp.pi0b /= s; qmp.pi0c /= s; qmp.piTail /= s;

        runEStep(data, knownDen, cache, qmp, gPt, nullptr);
        for (size_t r = 0; r < nRep; ++r) {
            for (int i = 0; i < data[r].K; ++i) {
                for (int j = 0; j < data[r].K; ++j) {
                    avgGamma[r][i][j] += pt.w * gPt[r][i][j];
                }
            }
        }
    }
}

} // namespace repeat_resolver_detail

inline std::vector<std::vector<Connection>> resolveRepeats(
    const std::vector<Repeat>& repeats,
    const std::vector<int>& knownLengths) {
    using namespace repeat_resolver_detail;

    std::vector<std::vector<Connection>> result;
    result.reserve(repeats.size());
    if (repeats.empty()) return result;

    // 1. Fit robust nonparametric density to knownLengths
    AdaptiveDensity knownDen;
    if (knownLengths.size() >= 10) {
        knownDen.fitUnweighted(knownLengths);
    }

    // 2. Preprocess repeats safely
    std::vector<RepeatData> data(repeats.size());
    size_t totalValidFrags = 0;
    bool hasDistinctLens = false;
    int firstLen = -1;

    for (size_t r = 0; r < repeats.size(); ++r) {
        const Repeat& rep = repeats[r];
        RepeatData& rd = data[r];
        rd.K = std::max(0, rep.K);
        rd.R = static_cast<double>(std::max(0, rep.repeatLength));
        rd.counts.assign(rd.K, std::vector<int>(rd.K, 0));
        rd.lengths.assign(rd.K, std::vector<std::vector<int>>(rd.K));
        for (const Fragment& f : rep.fragments) {
            if (f.entrance < 0 || f.entrance >= rd.K || f.exit < 0 || f.exit >= rd.K) continue;
            rd.counts[f.entrance][f.exit] += 1;
            if (f.length > 0) {
                rd.lengths[f.entrance][f.exit].push_back(f.length);
                totalValidFrags++;
                if (firstLen < 0) firstLen = f.length;
                else if (f.length != firstLen) hasDistinctLens = true;
            }
        }
    }

    // 3. Multi-model, multi-start EM with exact marginal log-likelihood selection + BMA
    std::vector<ModelParams> candidates;
    if (knownDen.valid() && hasDistinctLens) {
        // Test KnownGeomSpan (alpha=1) with gamma=1.0 and gamma=0.0, both count-led and length-led
        for (LengthMode lm : {LengthMode::KnownGeomSpan, LengthMode::KnownPureTrunc}) {
            ModelParams bestMode;
            for (int initType : {0, 1}) {
                ModelParams m = fitModelEM(data, knownDen, lm, 1.0, initType, 18);
                if (m.penalizedLogLik > bestMode.penalizedLogLik) bestMode = std::move(m);
            }
            // Also check gammaExp = 0.0 (in case counts don't scale with spanning probability)
            ModelParams m0 = fitModelEM(data, knownDen, lm, 0.0, 0, 14);
            if (m0.penalizedLogLik > bestMode.penalizedLogLik) bestMode = std::move(m0);
            candidates.push_back(std::move(bestMode));
        }
        // Also test SelfLearned (catches shifted/misleading knownLengths!)
        ModelParams mSelf = fitModelEM(data, knownDen, LengthMode::SelfLearned, 0.0, 0, 18);
        candidates.push_back(std::move(mSelf));
    } else if (hasDistinctLens && totalValidFrags >= 10) {
        ModelParams mSelf = fitModelEM(data, knownDen, LengthMode::SelfLearned, 0.0, 0, 20);
        candidates.push_back(std::move(mSelf));
    } else {
        ModelParams mCnt = fitModelEM(data, knownDen, LengthMode::CountOnly, 0.0, 0, 20);
        candidates.push_back(std::move(mCnt));
    }

    // 4. Bayesian Model Averaging across top candidates + posterior parameter quadrature
    double bestScore = kNegInf;
    for (const auto& c : candidates) bestScore = std::max(bestScore, c.penalizedLogLik);

    std::vector<double> bmaWeights(candidates.size(), 0.0);
    double wSum = 0.0;
    for (size_t m = 0; m < candidates.size(); ++m) {
        double d = candidates[m].penalizedLogLik - bestScore;
        if (d > -15.0) {
            bmaWeights[m] = std::exp(d);
            wSum += bmaWeights[m];
        }
    }
    if (wSum <= 0.0) {
        bmaWeights[0] = 1.0;
        wSum = 1.0;
    }
    for (double& w : bmaWeights) w /= wSum;

    std::vector<std::vector<std::vector<double>>> finalGamma(repeats.size());
    for (size_t r = 0; r < repeats.size(); ++r) {
        finalGamma[r].assign(data[r].K, std::vector<double>(data[r].K, 0.0));
    }

    for (size_t m = 0; m < candidates.size(); ++m) {
        if (bmaWeights[m] < 1e-4) continue;
        std::vector<std::vector<std::vector<double>>> gModel;
        computeBayesianQuadratureMarginals(data, knownDen, candidates[m], gModel);
        for (size_t r = 0; r < repeats.size(); ++r) {
            for (int i = 0; i < data[r].K; ++i) {
                for (int j = 0; j < data[r].K; ++j) {
                    finalGamma[r][i][j] += bmaWeights[m] * gModel[r][i][j];
                }
            }
        }
    }

    // 5. Bayes-optimal decision rule for (+1 correct, 0 open, -100 wrong): p > 100/101
    result.resize(repeats.size());
    for (size_t r = 0; r < repeats.size(); ++r) {
        const RepeatData& rd = data[r];
        result[r].assign(rd.K, Connection{-1, 0.0});
        for (int i = 0; i < rd.K; ++i) {
            int bestJ = -1;
            double bestP = 0.0;
            for (int j = 0; j < rd.K; ++j) {
                double p = clampProb(finalGamma[r][i][j]);
                if (p > bestP) {
                    bestP = p;
                    bestJ = j;
                }
            }
            if (bestJ >= 0 && bestP > kDecisionThreshold) {
                result[r][i] = Connection{bestJ, bestP};
            } else {
                result[r][i] = Connection{-1 - std::max(0, bestJ), bestP};
            }
        }
    }

    return result;
}

#endif // REPEAT_RESOLVER_HPP

}

// The second model must name the same exit with at least this probability.
constexpr double kSecondModel = 0.9;

std::vector<std::vector<Connection>> solveBoth(const std::vector<Repeat>& R, const std::vector<int>& known, std::string* learned,
                                               std::vector<std::vector<Connection>>* first = nullptr,
                                               std::vector<std::vector<Connection>>* second = nullptr) {
    auto a = resolveOurs(R, known, learned);
    const auto b = pasted::resolveRepeats(R, known);
    if (first) *first = a;
    if (second) *second = b;
    for (size_t r = 0; r < R.size(); ++r)
        for (size_t i = 0; i < a[r].size(); ++i) {
            int e = b[r][i].exit;
            const double p = b[r][i].probability;
            if (e < 0) e = -1 - e;
            if (R[r].K > kMaxEnds) {
                a[r][i] = b[r][i];
                if (a[r][i].exit < 0) a[r][i].exit = -1;
                continue;
            }
            if (a[r][i].exit >= 0 && (e != a[r][i].exit || p < kSecondModel)) a[r][i].exit = -1;
            // "The only one left" is no evidence: a copy of the repeat may be missing in the graph. One fragment at least.
            const int x = a[r][i].exit;
            if (x >= 0 && std::none_of(R[r].fragments.begin(), R[r].fragments.end(),
                                       [&](const Fragment& f) { return f.entrance == static_cast<int>(i) && f.exit == x; })) a[r][i].exit = -1;
        }
    return a;
}

}  // namespace

std::vector<std::vector<Connection>> resolveRepeats(const std::vector<Repeat>& repeats, const std::vector<int>& knownLengths) {
    return solveBoth(repeats, knownLengths, nullptr);
}

// ==== part 2: the tables ===========================================================================
std::vector<Site> findSites(const UnitigGraph& g, const std::vector<char>& anchor) {
    const size_t n = g.nodes.size();
    const int ov = g.k() - 1;
    std::vector<Site> sites;
    std::vector<signed char> ori(n, 0);            // interior unitigs: +1 as stored, -1 turned round
    std::map<Port, int> side;                      // ports seen: 0 = left (entrance), 1 = right (exit)
    auto links = [&](Port p) -> const std::vector<Link>& { return g.nodes[portUnitig(p)].ends[portEnd(p)]; };
    auto live = [&](uint32_t u) { return !g.nodes[u].deleted; };

    // One flood fill over interior unitigs and anchor ports. An anchor end belongs to one repeat only, so
    // every unitig it leads to is in the same table, and so is an anchor it touches directly.
    auto fill = [&](std::vector<uint32_t> nodes, std::vector<Port> ports) {
        Site s;
        bool turned = false;
        std::vector<uint32_t> interior = nodes;
        std::vector<Port> all = ports;
        auto reachPort = [&](Port p, int sd) {
            auto it = side.find(p);
            if (it == side.end()) { side[p] = sd; ports.push_back(p); all.push_back(p); }
            else if (it->second != sd) turned = true;
        };
        auto reachNode = [&](uint32_t u, signed char o) {
            if (ori[u] == 0) { ori[u] = o; nodes.push_back(u); interior.push_back(u); }
            else if (ori[u] != o) turned = true;
        };
        while (!nodes.empty() || !ports.empty()) {
            if (!nodes.empty()) {
                const uint32_t u = nodes.back();
                nodes.pop_back();
                for (int e = 0; e < 2; ++e) {
                    const int sd = ori[u] == 1 ? e : 1 - e;    // which side of the repeat this end looks to
                    for (const Link& l : g.nodes[u].ends[e]) {
                        if (!live(l.to)) continue;
                        if (anchor[l.to]) reachPort(port(l.to, l.toEnd), sd);
                        else reachNode(l.to, l.toEnd == 1 - sd ? 1 : -1);
                    }
                }
                continue;
            }
            const Port p = ports.back();
            ports.pop_back();
            const int away = 1 - side[p];                      // an entrance looks to the right, an exit to the left
            for (const Link& l : links(p)) {
                if (!live(l.to)) continue;
                if (anchor[l.to]) reachPort(port(l.to, l.toEnd), away);
                else reachNode(l.to, l.toEnd == 1 - away ? 1 : -1);
            }
        }
        for (const Port p : all) (side[p] == 0 ? s.left : s.right).push_back(p);
        ::steady::sort(s.left.begin(), s.left.end());
        ::steady::sort(s.right.begin(), s.right.end());
        ::steady::sort(interior.begin(), interior.end());
        s.interior = std::move(interior);
        const size_t most = std::max(s.left.size(), s.right.size()), least = std::min(s.left.size(), s.right.size());
        if (most < 2 || least < 1) return;                     // nothing to decide
        if (turned) s.skip = "turned";                         // the repeat runs into itself the other way round
        else if (most > static_cast<size_t>(kMaxEnds)) s.skip = "too_many_ends";
        sites.push_back(std::move(s));
    };
    for (uint32_t u = 0; u < n; ++u) {
        if (!live(u) || anchor[u] || ori[u] != 0) continue;
        ori[u] = 1;
        fill({u}, {});
    }
    for (uint32_t u = 0; u < n; ++u) {
        if (!live(u) || !anchor[u]) continue;
        for (int e = 0; e < 2; ++e) {
            const Port p = port(u, e);
            if (g.nodes[u].ends[e].empty() || side.count(p)) continue;
            side[p] = 0;
            fill({}, {p});
        }
    }

    for (Site& s : sites) {
        s.lo = kNoPath;
        s.hi = -kNoPath;
        if (*s.skip) continue;
        s.path.assign(s.left.size(), std::vector<int>(s.right.size(), kNoPath));
        for (size_t i = 0; i < s.left.size(); ++i) {
            // Shortest path: bases between the entrance and every exit; interior unitigs only.
            using Item = std::pair<int, Port>;
            std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap;
            std::map<Port, int> done;
            for (const Link& l : links(s.left[i])) if (live(l.to)) heap.push({-ov, port(l.to, l.toEnd)});
            while (!heap.empty()) {
                const Item it = heap.top();
                heap.pop();
                if (!done.emplace(it.second, it.first).second) continue;
                const uint32_t u = portUnitig(it.second);
                if (anchor[u]) continue;
                const int d = it.first + static_cast<int>(g.nodes[u].seq.size());
                for (const Link& l : g.nodes[u].ends[1 - portEnd(it.second)])
                    if (live(l.to) && !done.count(port(l.to, l.toEnd))) heap.push({d - ov, port(l.to, l.toEnd)});
            }
            for (size_t j = 0; j < s.right.size(); ++j) {
                const auto it = done.find(s.right[j]);
                if (it == done.end()) continue;
                s.path[i][j] = it->second;
                s.lo = std::min(s.lo, it->second);
                s.hi = std::max(s.hi, it->second);
            }
        }
        if (s.lo == kNoPath) s.skip = "no_path";
    }
    return sites;
}

namespace {

// One piece of a read on one unitig. Unitig coordinates run along the stored sequence.
struct Hit {
    uint32_t unitig = 0;
    bool forward = true;
    int q0 = 0, q1 = 0;      // read, half open
    int a = 0, b = 0;        // unitig, half open
    int seed0 = 0, seed1 = 0;   // read bases covered by words that occur once in the graph
    int score = 0;
};

// Where the pieces of one read lie. Words that occur once in the graph give the places; each place is then
// extended base by base without gaps. Two unitigs that claim the same bases of the read are alternatives:
// the better one stays, and neither when they are equal.
void placeRead(const Input& in, size_t read, std::vector<Hit>& hits) {
    hits.clear();
    const SequenceStore& rs = *in.reads;
    const int len = static_cast<int>(rs.length(read)), w = in.word;
    if (len < w) return;
    struct Cluster { uint32_t u; bool fwd; int pos, first, last, words; };
    std::vector<Cluster> cl;
    Kmer f = 0, r = 0;
    int valid = 0;
    struct Word { Kmer canon; int at; bool turned; };
    thread_local std::vector<Word> words;
    words.clear();
    for (int p = 0; p < len; ++p) {
        const int c = rs.baseAt(read, static_cast<uint32_t>(p));
        if (c < 0) { valid = 0; continue; }
        f = pushBack(f, c, w);
        r = pushFrontRc(r, c, w);
        if (++valid >= w) words.push_back({f < r ? f : r, p + 1 - w, !(f < r) && !(f == r)});
    }
    if (in.ahead) for (int stage = 0; stage < 2; ++stage) for (const Word& x : words) in.ahead(x.canon, stage);
    for (const Word& x : words) {
        uint32_t u = 0, up = 0;
        int strand = 0;
        if (!in.lookup(x.canon, u, up, strand)) continue;
        const int rp = x.at;
        const bool fwd = ((x.turned ? 1 : 0) ^ strand) == 0;
        const int pos = fwd ? static_cast<int>(up) - rp : static_cast<int>(up) - (len - rp - w);
        size_t q = cl.size();
        while (q > 0 && !(cl[q - 1].u == u && cl[q - 1].fwd == fwd && cl[q - 1].pos == pos)) --q;
        if (q == 0) cl.push_back({u, fwd, pos, rp, rp, 1});
        else { cl[q - 1].last = rp; ++cl[q - 1].words; }
    }
    for (const Cluster& c : cl) {
        if (c.words < 2) continue;
        const std::string& s = in.graph->nodes[c.u].seq;
        const int n = static_cast<int>(s.size());
        // +1 same, -4 different, 0 unknown; -1000 outside the unitig
        auto at = [&](int rp) {
            const int up = c.fwd ? c.pos + rp : c.pos + (len - 1 - rp);
            if (up < 0 || up >= n) return -1000;
            const int rb = rs.baseAt(read, static_cast<uint32_t>(rp)), ub = baseCode(s[static_cast<size_t>(up)]);
            if (rb < 0 || ub < 0) return 0;
            return (c.fwd ? rb == ub : rb == 3 - ub) ? 1 : -4;
        };
        Hit h;
        h.unitig = c.u;
        h.forward = c.fwd;
        h.seed0 = c.first;
        h.seed1 = c.last + w;
        int mid = 0, bad = 0;
        for (int p = h.seed0; p < h.seed1; ++p) { const int v = at(p); mid += v; bad += v < 0; }
        auto extend = [&](int from, int step) {          // furthest best point, stops 20 below it
            int best = 0, sum = 0, keep = from;
            for (int p = from; p >= 0 && p < len; p += step) {
                const int v = at(p);
                if (v == -1000) break;
                sum += v;
                if (sum > best) { best = sum; keep = p + step; }
                if (sum < best - 20) break;
            }
            return std::make_pair(keep, best);
        };
        const auto L = extend(h.seed0 - 1, -1), R = extend(h.seed1, 1);
        h.q0 = L.first + 1;
        h.q1 = R.first;
        h.score = mid + L.second + R.second;
        for (int p = h.q0; p < h.seed0; ++p) bad += at(p) < 0;
        for (int p = h.seed1; p < h.q1; ++p) bad += at(p) < 0;
        if (bad * 20 > h.q1 - h.q0) continue;            // under 95 % the same
        h.a = c.fwd ? c.pos + h.q0 : c.pos + (len - h.q1);
        h.b = h.a + (h.q1 - h.q0);
        hits.push_back(h);
    }
    // Words of two neighbouring unitigs may share this many read bases when k is small.
    const int ov = in.graph->k() - 1, shared = std::max(0, 2 * (w - 1) - ov);
    std::vector<char> drop(hits.size(), 0);
    for (size_t i = 0; i < hits.size(); ++i)
        for (size_t j = i + 1; j < hits.size(); ++j) {
            if (hits[i].unitig == hits[j].unitig) continue;
            if (std::min(hits[i].seed1, hits[j].seed1) - std::max(hits[i].seed0, hits[j].seed0) <= shared) continue;
            if (hits[i].score <= hits[j].score) drop[i] = 1;
            if (hits[j].score <= hits[i].score) drop[j] = 1;
        }
    size_t kept = 0;
    for (size_t i = 0; i < hits.size(); ++i) {
        const Hit& h = hits[i];
        const int n = static_cast<int>(in.graph->nodes[h.unitig].seq.size());
        if (drop[i] || !in.anchor[h.unitig] || std::min(h.b, n - ov) - std::max(h.a, ov) < kOwnBases) continue;
        hits[kept++] = h;
    }
    hits.resize(kept);
    ::steady::sort(hits.begin(), hits.end(), [](const Hit& x, const Hit& y) {
        return std::make_tuple(x.q0, x.q1, x.unitig, x.forward) < std::make_tuple(y.q0, y.q1, y.unitig, y.forward);
    });
}

// What the reads say about one entrance and one exit.
struct Evidence {
    int site, i, j;
    int gap;       // crossing read: bases between the two ends; pair: kNoPath
    int reach;     // fragment bases inside the two anchors (pair, or a crossing read whose pair says it); 0 = unknown
    uint64_t molecule;   // where the fragment starts and ends: copies of one molecule (PCR, optical) share it
    bool operator<(const Evidence& o) const {
        return std::tie(site, i, j, gap, reach, molecule) < std::tie(o.site, o.i, o.j, o.gap, o.reach, o.molecule);
    }
};
// A read that runs out of an anchor into a repeat: its bases tell which way the repeat goes on.
struct Overhang {
    int site; Port at; size_t read; int from; bool forward;   // first read base beyond the end; read direction
    bool operator<(const Overhang& o) const {
        return std::tie(site, at, read, from, forward) < std::tie(o.site, o.at, o.read, o.from, o.forward);
    }
};
// A read whose mate lies on an anchor and looks out of it: it comes from the repeat (or from beyond) at this place.
struct Mate {
    int site; Port at; size_t read; int before;   // fragment bases inside the anchor
    bool operator<(const Mate& o) const { return std::tie(site, at, read, before) < std::tie(o.site, o.at, o.read, o.before); }
};
struct Tables {
    std::vector<Evidence> evidence;
    std::vector<Overhang> overhangs;
    std::vector<Mate> mates;
    std::vector<int> known;
    size_t readsPlaced = 0, crossings = 0, pairs = 0, copies = 0;
};

// The place a read starts at: on its first unitig, or (not placed) its first bases.
uint64_t startOf(const SequenceStore& rs, size_t read, const std::vector<Hit>& hits) {
    uint64_t z = 1;
    if (!hits.empty()) {
        const Hit& h = hits.front();
        const int five = h.forward ? h.a - h.q0 : h.b + h.q0;
        z = (static_cast<uint64_t>(h.unitig) << 33) | (static_cast<uint64_t>(h.forward) << 32) | static_cast<uint32_t>(five);
    } else {
        const uint32_t n = std::min<uint32_t>(24, static_cast<uint32_t>(rs.length(read)));
        for (uint32_t p = 0; p < n; ++p) z = z * 5 + static_cast<uint64_t>(rs.baseAt(read, p) + 1);
        z = ~z;
    }
    z += 0x9e3779b97f4a7c15ULL;                              // splitmix64
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

Tables collect(const Input& in, const std::vector<Site>& sites) {
    std::unordered_map<Port, std::pair<int, int>> where;     // port -> site, index (exits: -1 - index)
    for (size_t s = 0; s < sites.size(); ++s) {
        if (*sites[s].skip) continue;
        for (size_t i = 0; i < sites[s].left.size(); ++i) where[sites[s].left[i]] = {static_cast<int>(s), static_cast<int>(i)};
        for (size_t j = 0; j < sites[s].right.size(); ++j) where[sites[s].right[j]] = {static_cast<int>(s), -1 - static_cast<int>(j)};
    }
    const auto& nodes = in.graph->nodes;
    const size_t pairs = in.reads->pairCount(), reads = in.reads->size(), pairedReads = in.reads->pairedReads();
    const size_t items = pairs + (reads - pairedReads);
    std::vector<Tables> local(static_cast<size_t>(in.threads));
    auto worker = [&](int tid) {
        Tables& T = local[static_cast<size_t>(tid)];
        std::vector<Hit> hits[2];
        struct Cross { Port from, to; int gap; };
        std::vector<Cross> cross;
        auto len = [&](uint32_t u) { return static_cast<int>(nodes[u].seq.size()); };
        // Read position of the anchor end a piece runs out of / of the anchor end it runs into.
        auto leaves = [&](const Hit& h) { return h.forward ? h.q1 + (len(h.unitig) - h.b) : h.q1 + h.a; };
        auto enters = [&](const Hit& h) { return h.forward ? h.q0 - h.a : h.q0 - (len(h.unitig) - h.b); };
        auto add = [&](Port e, Port f, int gap, int reach, uint64_t molecule) {
            const auto a = where.find(e), b = where.find(f);
            if (a == where.end() || b == where.end() || a->second.first != b->second.first) return;
            int i = a->second.second, j = b->second.second;
            if ((i < 0) == (j < 0)) return;                  // two entrances or two exits
            if (i < 0) std::swap(i, j);
            T.evidence.push_back({a->second.first, i, -1 - j, gap, reach, molecule});
        };
        for (size_t it = static_cast<size_t>(tid); it < items; it += static_cast<size_t>(in.threads)) {
            const bool paired = it < pairs;
            const size_t first = paired ? 2 * it : pairedReads + (it - pairs);
            cross.clear();
            hits[1].clear();
            for (int m = 0; m < (paired ? 2 : 1); ++m) {
                const size_t rd = first + static_cast<size_t>(m);
                placeRead(in, rd, hits[m]);
                T.readsPlaced += !hits[m].empty();
                const int rl = static_cast<int>(in.reads->length(rd));
                for (const Hit& h : hits[m]) {
                    const Port out = port(h.unitig, h.forward ? 1 : 0), into = port(h.unitig, h.forward ? 0 : 1);
                    const int po = leaves(h), pi = enters(h);
                    const auto a = where.find(out), b = where.find(into);
                    if (po < rl && a != where.end()) T.overhangs.push_back({a->second.first, out, rd, po, true});
                    if (pi > 0 && b != where.end()) T.overhangs.push_back({b->second.first, into, rd, pi - 1, false});
                }
                for (size_t i = 0; i + 1 < hits[m].size(); ++i) {
                    const Hit &x = hits[m][i], &y = hits[m][i + 1];
                    if (x.unitig == y.unitig) continue;
                    const Port e = port(x.unitig, x.forward ? 1 : 0), f = port(y.unitig, y.forward ? 0 : 1);
                    bool seen = false;                       // both mates crossing count once
                    for (const Cross& c : cross) seen |= (c.from == e && c.to == f) || (c.from == f && c.to == e);
                    if (!seen) cross.push_back({e, f, enters(y) - leaves(x)});
                }
            }
            for (int m = 0; paired && m < 2; ++m) {
                if (hits[m].empty()) continue;
                const Hit& h = hits[m].front();
                const auto a = where.find(port(h.unitig, h.forward ? 1 : 0));
                const int before = h.forward ? len(h.unitig) - h.a + h.q0 : h.b + h.q0;
                if (a != where.end() && before < kMaxReach) T.mates.push_back({a->second.first, a->first, first + static_cast<size_t>(1 - m), before});
            }
            // Either read may be read 1, so the two starts are added: the same whichever way round.
            const uint64_t molecule = startOf(*in.reads, first, hits[0]) + (paired ? startOf(*in.reads, first + 1, hits[1]) : 0);
            Port fullFrom = 0, fullTo = 0;
            int full = 0;                                    // the fragment as seen from its two 5' ends
            if (!hits[0].empty() && !hits[1].empty()) {
                const Hit &x = hits[0].front(), &y = hits[1].front();
                auto inside = [&](const Hit& h) { return h.forward ? len(h.unitig) - h.a + h.q0 : h.b + h.q0; };
                const Port e = port(x.unitig, x.forward ? 1 : 0), f = port(y.unitig, y.forward ? 1 : 0);
                const int p = inside(x), q = inside(y);
                if (x.unitig == y.unitig) {
                    const int z = p + q - len(x.unitig);
                    if (x.forward != y.forward && z > 0 && z < kMaxReach && nodes[x.unitig].seq.size() > kLongAnchor) T.known.push_back(z);
                } else {
                    bool crossed = false;
                    for (const Cross& c : cross) crossed |= (c.from == e && c.to == f) || (c.from == f && c.to == e);
                    if (crossed) { fullFrom = e; fullTo = f; full = p + q; }
                    else if (p < kMaxReach && q < kMaxReach) { add(e, f, kNoPath, p + q, molecule); ++T.pairs; }
                }
            }
            for (const Cross& c : cross) {
                const bool same = full && ((c.from == fullFrom && c.to == fullTo) || (c.from == fullTo && c.to == fullFrom));
                add(c.from, c.to, c.gap, same ? full : 0, molecule);
                ++T.crossings;
            }
        }
    };
    WorkerPool pool;
    for (int t = 0; t < in.threads; ++t) pool.emplace_back(worker, t);
    for (auto& t : pool) t.join();
    Tables all;
    for (Tables& T : local) {
        all.evidence.insert(all.evidence.end(), T.evidence.begin(), T.evidence.end());
        all.overhangs.insert(all.overhangs.end(), T.overhangs.begin(), T.overhangs.end());
        all.mates.insert(all.mates.end(), T.mates.begin(), T.mates.end());
        all.known.insert(all.known.end(), T.known.begin(), T.known.end());
        all.readsPlaced += T.readsPlaced;
        all.crossings += T.crossings;
        all.pairs += T.pairs;
        T = Tables();
    }
    // Copies of one molecule are one observation, as for the scaffold odds.
    const auto one = [](const Evidence& e) { return std::tie(e.site, e.i, e.j, e.molecule); };
    ::steady::sort(all.evidence.begin(), all.evidence.end(), [&](const Evidence& x, const Evidence& y) {
        return one(x) != one(y) ? one(x) < one(y) : x < y;
    });
    all.copies = all.evidence.size();
    all.evidence.erase(std::unique(all.evidence.begin(), all.evidence.end(), [&](const Evidence& x, const Evidence& y) { return one(x) == one(y); }),
                       all.evidence.end());
    all.copies -= all.evidence.size();
    // Sorted: nothing below depends on the number of threads.
    ::steady::sort(all.evidence.begin(), all.evidence.end());
    ::steady::sort(all.overhangs.begin(), all.overhangs.end());
    ::steady::sort(all.mates.begin(), all.mates.end());
    ::steady::sort(all.known.begin(), all.known.end());
    return all;
}

// ==== part 3: from answers to chains ===============================================================
using Route = std::vector<uint64_t>;    // oriented interior unitigs, (unitig << 1) | orientation

uint64_t flipped(uint64_t o) { return o ^ 1; }
uint32_t unitigOf(uint64_t o) { return static_cast<uint32_t>(o >> 1); }
// The oriented unitig that is left through a port / entered through a port.
uint64_t leaving(Port p) { return (static_cast<uint64_t>(portUnitig(p)) << 1) | (portEnd(p) == 1 ? 0u : 1u); }
uint64_t entering(Port p) { return (static_cast<uint64_t>(portUnitig(p)) << 1) | (portEnd(p) == 0 ? 0u : 1u); }
Port leavesBy(uint64_t o) { return port(unitigOf(o), (o & 1) == 0 ? 1 : 0); }

std::string portName(Port p) { return std::to_string(portUnitig(p)) + (portEnd(p) ? "R" : "L"); }

struct Routes {
    std::vector<Route> list;
    bool truncated = false;
    bool loop = false;      // a unitig on a route can be reached again: the number of copies is open
};

Routes routesBetween(const Input& in, Port e, Port f, int maxLen) {
    constexpr size_t kMaxRoutes = 64, kMaxNodes = 40, kMaxWork = 50000;
    const UnitigGraph& g = *in.graph;
    const int ov = g.k() - 1;
    Routes out;
    struct Frame { Route nodes; int len; };
    std::vector<Frame> work;
    auto push = [&](const Frame& f0, const Link& l) {
        if (g.nodes[l.to].deleted) return;
        const uint64_t o = entering(port(l.to, l.toEnd));
        if (in.anchor[l.to]) {
            if (port(l.to, l.toEnd) == f) out.list.push_back(f0.nodes);
            return;
        }
        if (std::find(f0.nodes.begin(), f0.nodes.end(), o) != f0.nodes.end()) return;
        Frame n = f0;
        n.nodes.push_back(o);
        n.len += static_cast<int>(g.nodes[l.to].seq.size()) - ov;
        if (n.len - ov > maxLen) return;       // no fragment is that long: not the way these fragments went
        if (n.nodes.size() > kMaxNodes) { out.truncated = true; return; }
        work.push_back(std::move(n));
    };
    for (const Link& l : g.nodes[portUnitig(e)].ends[portEnd(e)]) push({{}, 0}, l);
    size_t steps = 0;
    while (!work.empty()) {
        if (++steps > kMaxWork || out.list.size() > kMaxRoutes) { out.truncated = true; break; }
        const Frame fr = std::move(work.back());
        work.pop_back();
        const Port p = leavesBy(fr.nodes.back());
        for (const Link& l : g.nodes[portUnitig(p)].ends[portEnd(p)]) push(fr, l);
    }
    ::steady::sort(out.list.begin(), out.list.end());
    out.list.erase(std::unique(out.list.begin(), out.list.end()), out.list.end());
    std::set<uint64_t> on;
    for (const Route& r : out.list) on.insert(r.begin(), r.end());
    for (const uint64_t x : on) {
        std::set<uint64_t> seen;
        std::vector<std::pair<uint64_t, int>> st{{x, 0}};
        while (!st.empty() && !out.loop) {
            const auto [o, d] = st.back();
            st.pop_back();
            const Port p = leavesBy(o);
            for (const Link& l : g.nodes[portUnitig(p)].ends[portEnd(p)]) {
                if (g.nodes[l.to].deleted || in.anchor[l.to]) continue;
                const uint64_t n = entering(port(l.to, l.toEnd));
                const int nd = d + static_cast<int>(g.nodes[l.to].seq.size()) - ov;
                if (n == x) { out.loop = true; break; }
                if (nd <= maxLen && seen.insert(n).second) st.push_back({n, nd});
            }
        }
        if (out.loop) break;
    }
    return out;
}

int routeLength(const UnitigGraph& g, const Route& r) {     // bases between the two anchor ends
    const int ov = g.k() - 1;
    int d = -ov;
    for (const uint64_t o : r) d += static_cast<int>(g.nodes[unitigOf(o)].seq.size()) - ov;
    return d;
}

// Which route the reads of this place follow. Two kinds of reads are known to lie here, whatever other copies of
// the repeat there are: reads that run out of the entrance or of the exit into the repeat, and the mates of reads
// that lie on the entrance or the exit and look into the repeat. Each read says how many of its bases differ from
// each route; a read that fits none of them says nothing. A read counts once, though it may be known here from both
// ends, and the two reads of a fragment (and copies of it, which begin with the same bases) are one vote.
struct RouteVotes {
    std::vector<std::vector<int>> differ;     // per fragment, per route
    // Fragments that fit route a better than route b.
    int better(size_t a, size_t b) const {
        int n = 0;
        for (const auto& d : differ) n += d[a] < d[b];
        return n;
    }
};

RouteVotes routeVotes(const Input& in, const Tables& T, int site, Port e, Port f, const std::vector<Route>& routes, int longest) {
    constexpr int kNoFit = 10, kStep = 16, kSeed = 24;
    const UnitigGraph& g = *in.graph;
    const size_t ov = static_cast<size_t>(g.k() - 1);
    RouteVotes out;
    const size_t pairedReads = in.reads->pairedReads();
    auto begins = [&](size_t read) {              // the first bases of a read
        std::string b(std::min<size_t>(24, in.reads->length(read)), 'N');
        for (size_t p = 0; p < b.size(); ++p) { const int c = in.reads->baseAt(read, static_cast<uint32_t>(p)); if (c >= 0) b[p] = "ACGT"[c]; }
        return b;
    };
    std::map<std::pair<std::string, std::string>, std::map<size_t, std::vector<int>>> votes;   // fragment -> mate (0, 1) -> per route
    for (int back = 0; back < 2; ++back) {
        const Port at = back ? f : e, to = back ? e : f;
        const uint64_t first = leaving(at), last = entering(to);
        std::string head = g.oriented(unitigOf(first), static_cast<int>(first & 1));
        const std::string tail = g.oriented(unitigOf(last), static_cast<int>(last & 1)).substr(ov, static_cast<size_t>(longest));
        if (head.size() > 2 * static_cast<size_t>(kMaxReach)) head.erase(0, head.size() - 2 * static_cast<size_t>(kMaxReach));
        std::vector<std::string> seq;             // the whole way, seen from `at`
        for (const Route& r : routes) {
            std::string s = head;
            for (size_t i = 0; i < r.size(); ++i) {
                const uint64_t o = back ? flipped(r[r.size() - 1 - i]) : r[i];
                s += g.oriented(unitigOf(o), static_cast<int>(o & 1)).substr(ov);
            }
            seq.push_back(s + tail);
        }
        const int end = static_cast<int>(head.size());
        auto differ = [&](const std::string& s, int from, const std::vector<int>& read) {   // -1: not inside
            const int n = static_cast<int>(read.size());
            if (from < 0 || from + n > static_cast<int>(s.size())) return -1;
            int m = 0;
            for (int x = 0; x < n && m < kNoFit; ++x)
                m += read[static_cast<size_t>(x)] >= 0 && read[static_cast<size_t>(x)] != baseCode(s[static_cast<size_t>(from + x)]);
            return m;
        };
        auto bases = [&](size_t read, bool forward) {
            const int n = static_cast<int>(in.reads->length(read));
            std::vector<int> b(static_cast<size_t>(n));
            for (int x = 0; x < n; ++x) {
                const int c = in.reads->baseAt(read, static_cast<uint32_t>(forward ? x : n - 1 - x));
                b[static_cast<size_t>(x)] = c < 0 ? -1 : forward ? c : 3 - c;
            }
            return b;
        };
        auto vote = [&](std::vector<int>& d, size_t n, size_t read) {
            int best = kNoFit;
            for (int& x : d) { if (x < 0) x = kNoFit; best = std::min(best, x); }
            if (best >= kNoFit || static_cast<size_t>(best) * 20 > n) return;
            std::string mine = begins(read), other = read < pairedReads ? begins(read ^ 1) : std::string();
            const size_t mate = other < mine;     // copies of a fragment may have reads 1 and 2 swapped
            if (mate) std::swap(mine, other);
            votes[{mine, other}].emplace(mate, d);
        };
        const Overhang key{site, at, 0, std::numeric_limits<int>::min(), false};
        std::set<size_t> used;
        for (auto it = std::lower_bound(T.overhangs.begin(), T.overhangs.end(), key);
             it != T.overhangs.end() && it->site == site && it->at == at; ++it) {
            const std::vector<int> b = bases(it->read, it->forward);
            const int n = static_cast<int>(b.size()), from = end - (it->forward ? it->from : n - 1 - it->from);
            std::vector<int> d;
            for (const std::string& s : seq) d.push_back(differ(s, from, b));
            used.insert(it->read);
            vote(d, b.size(), it->read);
        }
        const Mate mkey{site, at, 0, std::numeric_limits<int>::min()};
        for (auto it = std::lower_bound(T.mates.begin(), T.mates.end(), mkey);
             it != T.mates.end() && it->site == site && it->at == at; ++it) {
            if (used.count(it->read)) continue;
            const std::vector<int> b = bases(it->read, false);
            const int n = static_cast<int>(b.size());
            if (n < 2 * kSeed) continue;
            std::string text(b.size(), 'N');
            for (size_t x = 0; x < b.size(); ++x) if (b[x] >= 0) text[x] = "ACGT"[b[x]];
            // The mate starts inside the fragment: at most `longest` bases after the first read's own start.
            const int lo = std::max(0, end - it->before), hi = end - it->before + longest;
            std::vector<int> d;
            for (const std::string& s : seq) {
                int best = -1;
                for (int x = 0; x + kSeed <= n; x += kStep) {
                    const std::string word = text.substr(static_cast<size_t>(x), kSeed);
                    if (word.find('N') != std::string::npos) continue;
                    for (size_t p = s.find(word, static_cast<size_t>(lo)); p != std::string::npos && static_cast<int>(p) < hi; p = s.find(word, p + 1)) {
                        const int m = differ(s, static_cast<int>(p) - x, b);
                        if (m >= 0 && (best < 0 || m < best)) best = m;
                    }
                }
                d.push_back(best);
            }
            vote(d, b.size(), it->read);
        }
    }
    for (const auto& v : votes) {
        std::vector<int> d(routes.size(), 0);
        for (const auto& m : v.second) for (size_t r = 0; r < d.size(); ++r) d[r] += m.second[r];
        out.differ.push_back(d);
    }
    return out;
}

}  // namespace

std::vector<Port> run(const Input& in, std::vector<std::vector<uint64_t>>& chains) {
    const UnitigGraph& g = *in.graph;
    const int k = g.k();
    const std::vector<Site> sites = findSites(g, in.anchor);
    const Tables T = collect(in, sites);
    size_t anchors = 0, turned = 0, tooMany = 0, noPath = 0;
    for (const char a : in.anchor) anchors += a != 0;
    std::vector<int> known;
    for (size_t i = 0; i < T.known.size(); i += std::max<size_t>(1, T.known.size() / 20000)) known.push_back(T.known[i]);

    std::vector<Repeat> tables;
    std::vector<int> siteOf;
    std::vector<int> tableOf(sites.size(), -1);
    for (size_t s = 0; s < sites.size(); ++s) {
        const Site& S = sites[s];
        turned += S.skip[0] == 't' && S.skip[1] == 'u';
        tooMany += S.skip[0] == 't' && S.skip[1] == 'o';
        noPath += S.skip[0] == 'n';
        if (*S.skip) continue;
        tableOf[s] = static_cast<int>(tables.size());
        siteOf.push_back(static_cast<int>(s));
        tables.push_back({static_cast<int>(std::max(S.left.size(), S.right.size())), seenLength(S.lo, k), {}});
    }
    struct Cell { int pairs = 0, reads = 0, offLength = 0; std::map<int, int> gaps; };
    std::map<std::tuple<int, int, int>, Cell> cells;
    for (const Evidence& ev : T.evidence) {
        const Site& S = sites[static_cast<size_t>(ev.site)];
        const int path = S.path[static_cast<size_t>(ev.i)][static_cast<size_t>(ev.j)];
        if (path == kNoPath) continue;
        Cell& c = cells[{ev.site, ev.i, ev.j}];
        Repeat& R = tables[static_cast<size_t>(tableOf[static_cast<size_t>(ev.site)])];
        if (ev.gap == kNoPath) {
            if (ev.reach + path <= 0) continue;
            ++c.pairs;
            R.fragments.push_back({ev.i, ev.j, ev.reach + path});
        } else {
            ++c.gaps[ev.gap];
            if (std::abs(ev.gap - path) > kCrossSlack) { ++c.offLength; continue; }
            ++c.reads;
            R.fragments.push_back({ev.i, ev.j, ev.reach && ev.reach + path > 0 ? ev.reach + path : 0});
        }
    }
    std::string learned;
    std::vector<std::vector<Connection>> first, second;
    const std::vector<std::vector<Connection>> answer = solveBoth(tables, known, &learned, &first, &second);
    auto quantile = [&](double p) { return known.empty() ? 0 : known[static_cast<size_t>(p * static_cast<double>(known.size() - 1))]; };
    std::fprintf(stderr, "[repeat-joint] mode=%d anchors=%zu repeats=%zu tables=%zu turned=%zu tooManyEnds=%zu noPath=%zu "
                 "readsPlaced=%zu crossings=%zu pairs=%zu known=%zu fragment=%d/%d/%d copies=%zu\n",
                 in.mode, anchors, sites.size(), tables.size(), turned, tooMany, noPath, T.readsPlaced, T.crossings, T.pairs,
                 T.known.size(), quantile(.05), quantile(.5), quantile(.95), T.copies);
    std::fprintf(stderr, "[repeat-joint-model] %s\n", learned.c_str());

    // The chains as the resolver left them.
    std::vector<uint32_t> owner, place;
    auto index = [&]() {
        owner.assign(g.nodes.size(), UINT32_MAX);
        place.assign(g.nodes.size(), 0);
        for (uint32_t c = 0; c < chains.size(); ++c)
            for (uint32_t i = 0; i < chains[c].size(); ++i) { owner[unitigOf(chains[c][i])] = c; place[unitigOf(chains[c][i])] = i; }
    };
    index();
    // What a chain does beyond one end of an anchor: the next anchor (its port), or the end of the chain,
    // and the interior unitigs on the way there (oriented, walking away from the anchor).
    struct Beyond { bool inChain = false, open = false; Port next = 0; Route way; };
    auto beyond = [&](Port p) {
        Beyond b;
        const uint32_t c = owner[portUnitig(p)];
        if (c == UINT32_MAX) return b;
        b.inChain = true;
        const auto& ch = chains[c];
        const size_t at = place[portUnitig(p)];
        const bool fwd = ch[at] == leaving(p);
        for (size_t i = at;;) {
            if (fwd ? i + 1 >= ch.size() : i == 0) { b.open = true; return b; }
            i = fwd ? i + 1 : i - 1;
            const uint64_t o = fwd ? ch[i] : flipped(ch[i]);
            if (in.anchor[unitigOf(o)]) { b.next = port(unitigOf(o), (o & 1) == 0 ? 0 : 1); return b; }
            b.way.push_back(o);
        }
    };
    auto routeName = [&](const Route& r) {
        std::string s;
        for (const uint64_t o : r) s += (s.empty() ? "" : ",") + std::to_string(unitigOf(o)) + ((o & 1) ? "-" : "+");
        return s.empty() ? std::string("-") : s;
    };

    struct Safe { Port e, f; Route route; Beyond be, bf; std::string action; bool voted; };
    std::vector<Safe> safe;
    size_t agreed = 0, joined = 0, corrected = 0, contradicted = 0, undecidedRoute = 0, other = 0, openEnds = 0;
    int longest = quantile(.9995);                       // no fragment, and no single read, reaches further
    for (size_t r = 0; r < in.reads->size(); ++r) longest = std::max(longest, static_cast<int>(in.reads->length(r)));
    std::vector<std::string> rows;
    std::vector<int> rowOfSafe;
    const std::set<Port> fixed(in.fixed.begin(), in.fixed.end());
    size_t settled = 0;
    for (size_t t = 0; t < tables.size(); ++t) {
        const Site& S = sites[static_cast<size_t>(siteOf[t])];
        for (size_t i = 0; i < S.left.size(); ++i) {
            const Port e = S.left[i];
            int x = answer[t][i].exit;
            if (x >= static_cast<int>(S.right.size())) x = -1;                         // an exit the graph does not show
            if (x >= 0 && S.path[i][static_cast<size_t>(x)] == kNoPath) x = -1;
            std::string counts;
            for (size_t j = 0; j < S.right.size(); ++j) {
                const auto it = cells.find({siteOf[t], static_cast<int>(i), static_cast<int>(j)});
                const Cell c = it == cells.end() ? Cell() : it->second;
                counts += (j ? "," : "") + std::to_string(c.pairs) + "+" + std::to_string(c.reads);
                if (c.offLength) counts += "(" + std::to_string(c.offLength) + ")";
            }
            const Beyond be = beyond(e);
            std::string old = !be.inChain ? "absent" : be.open ? (be.way.empty() ? "open" : "open_after:" + routeName(be.way))
                                                               : portName(be.next);
            std::string exits;
            for (size_t j = 0; j < S.right.size(); ++j) exits += (j ? "," : "") + portName(S.right[j]);
            char head[256];
            const int e2 = second[t][i].exit;
            std::snprintf(head, sizeof head, "site=%d K=%d gap=%d..%d from=%s p=%.5f first=%d second=%d:%.5f", siteOf[t], tables[t].K, S.lo,
                          S.hi, portName(e).c_str(), answer[t][i].probability, first[t][i].exit, e2 < 0 ? -1 - e2 : e2,
                          second[t][i].probability);
            std::string row = std::string(head) + " exits=" + exits + " counts=" + counts + " resolver=" + old;
            if (x < 0) {
                ++openEnds;
                rows.push_back(row + " to=- action=open");
                continue;
            }
            Safe s;
            s.e = e;
            s.voted = false;
            s.f = S.right[static_cast<size_t>(x)];
            s.be = be;
            s.bf = beyond(s.f);
            row += " to=" + portName(s.f);
            const bool same = be.inChain && !be.open && be.next == s.f;
            const Routes R = routesBetween(in, e, s.f, longest);
            std::string votes;
            const char* by = "none";
            int pick = -1;
            const auto cell = cells.find({siteOf[t], static_cast<int>(i), x});
            const std::map<int, int> gaps = cell == cells.end() ? std::map<int, int>() : cell->second.gaps;
            if (R.list.size() == 1) { pick = 0; by = "only"; }
            else if (R.list.size() > 1) {
                // The route that beats every other one: at least kRouteVotes reads, and one read in ten may say otherwise.
                const RouteVotes V = routeVotes(in, T, siteOf[t], e, s.f, R.list, longest);
                int margin = std::numeric_limits<int>::min();
                size_t b0 = 0;
                for (size_t r = 0; r < R.list.size(); ++r) {
                    int m = std::numeric_limits<int>::max();
                    for (size_t q = 0; q < R.list.size(); ++q) if (q != r) m = std::min(m, V.better(r, q) - V.better(q, r));
                    if (m > margin) { margin = m; b0 = r; }
                }
                bool sure = true;
                votes = " reads=" + std::to_string(V.differ.size()) + " votes=";
                for (size_t r = 0, shown = 0; r < R.list.size(); ++r) {
                    if (r == b0) continue;
                    const int yes = V.better(b0, r), no = V.better(r, b0);
                    sure &= yes >= kRouteVotes && no * 10 <= yes;
                    if (shown++ < 8) votes += (shown > 1 ? "," : "") + std::to_string(yes) + "/" + std::to_string(no) + ":" + std::to_string(routeLength(g, R.list[r]));
                }
                if (sure) { pick = static_cast<int>(b0); by = "reads"; s.voted = true; }
            }
            if (pick >= 0 && R.loop) {
                // A unitig on the way can come again. Only reads that cross the whole repeat know how often.
                const int len = routeLength(g, R.list[static_cast<size_t>(pick)]);
                int same2 = 0, off = 0;
                for (const auto& gp : gaps) (std::abs(gp.first - len) <= 1 ? same2 : off) += gp.second;
                if (same2 >= 2 && off == 0) by = "crossed_loop"; else { pick = -1; by = "loop"; }
            }
            if (pick >= 0) {
                // Single reads measure the way. When they see more bases than it has, the graph lacks some of them.
                const int len = routeLength(g, R.list[static_cast<size_t>(pick)]);
                int fits = 0, more = 0;
                for (const auto& gp : gaps) { if (std::abs(gp.first - len) <= kCrossSlack) fits += gp.second; else if (gp.first > len) more += gp.second; }
                if (more >= 2 && more >= fits) { pick = -1; by = "reads_longer"; }
            }
            if (R.truncated) { pick = -1; by = "too_many"; }
            row += " routes=" + std::to_string(R.list.size()) + (R.loop ? "L" : "") + " by=" + by;
            row += votes;
            if (!gaps.empty()) {
                row += " gaps=";
                bool firstGap = true;
                for (const auto& gp : gaps) { row += (firstGap ? "" : ",") + std::to_string(gp.first) + "x" + std::to_string(gp.second); firstGap = false; }
            }
            if (pick >= 0) { s.route = R.list[static_cast<size_t>(pick)]; row += " route=" + routeName(s.route) + " len=" + std::to_string(routeLength(g, s.route)); }
            const std::string exitOld = !s.bf.inChain ? "absent" : s.bf.open ? (s.bf.way.empty() ? "open" : "open_after:" + routeName(s.bf.way))
                                                                             : portName(s.bf.next);
            row += " resolverExit=" + exitOld;
            if (fixed.count(e) || fixed.count(s.f)) {
                s.action = same && (pick < 0 || s.route == be.way) ? "settled_same" : "settled";
                ++settled;
            } else if (same) {
                s.action = "same";
                ++agreed;
                if (pick >= 0 && s.route != be.way) { s.action = "same_other_way"; row += " resolverRoute=" + routeName(be.way); }
            } else if (!be.inChain || !s.bf.inChain) { s.action = "not_in_a_chain"; ++other; }
            else {
                // The resolver's own way out of the two ends, where it stopped inside the repeat, must lie on the route.
                auto onRoute = [&](const Route& way, bool back) {
                    if (pick < 0 || way.size() > s.route.size()) return false;
                    for (size_t q = 0; q < way.size(); ++q)
                        if (way[q] != (back ? flipped(s.route[s.route.size() - 1 - q]) : s.route[q])) return false;
                    return true;
                };
                const bool okE = be.open && (be.way.empty() || pick < 0 || onRoute(be.way, false));
                const bool okF = s.bf.open && (s.bf.way.empty() || pick < 0 || onRoute(s.bf.way, true));
                if (!okE || !okF) { s.action = "contradiction"; ++contradicted; }
                else if (pick < 0) { s.action = "route_open"; ++undecidedRoute; }
                else if (be.way.size() + s.bf.way.size() > s.route.size()) { s.action = "route_open"; ++undecidedRoute; }
                else s.action = "join";
            }
            rowOfSafe.push_back(static_cast<int>(rows.size()));
            rows.push_back(row);
            safe.push_back(std::move(s));
        }
    }

    // Mode 2 goes through the same steps, so that it writes the same decisions, and gives the chains back unchanged.
    std::vector<Port> blocked;
    const std::vector<std::vector<uint64_t>> before = in.mode == 1 ? std::vector<std::vector<uint64_t>>() : chains;
    // Contradictions first, all of them judged on the chains the resolver left: neither side wins.
    size_t cuts = 0;
    auto cut = [&](Port p) {
        const uint32_t c = owner[portUnitig(p)];
        const Beyond b = beyond(p);
        if (!b.inChain || (b.open && b.way.empty())) return;
        const std::vector<uint64_t> ch = chains[c];
        const size_t at = place[portUnitig(p)], skip = b.way.size();
        std::vector<uint64_t> keep, rest;
        if (ch[at] == leaving(p)) {
            keep.assign(ch.begin(), ch.begin() + static_cast<std::ptrdiff_t>(at) + 1);
            rest.assign(ch.begin() + static_cast<std::ptrdiff_t>(std::min(ch.size(), at + 1 + skip)), ch.end());
        } else {
            keep.assign(ch.begin() + static_cast<std::ptrdiff_t>(at), ch.end());
            if (at > skip) rest.assign(ch.begin(), ch.begin() + static_cast<std::ptrdiff_t>(at - skip));
        }
        chains[c] = std::move(keep);
        if (!rest.empty()) chains.push_back(std::move(rest));
        ++cuts;
        index();
    };
    for (const Safe& s : safe) {
        if (s.action != "contradiction") continue;
        cut(s.e);
        cut(s.f);
        blocked.push_back(s.e);
        blocked.push_back(s.f);
    }
    // The unitigs a way needs may lie in chains already. A short unitig that is a chain of its own is taken in
    // (`inner`). One that lies between two anchors of a chain is there twice in the genome and is written twice,
    // like any other repeat. Anywhere else (it ends a chain) the join waits: false.
    auto available = [&](const Route& way, std::set<uint32_t>& inner) {
        auto onWay = [&](uint64_t o) {
            return std::find(way.begin(), way.end(), o) != way.end() || std::find(way.begin(), way.end(), flipped(o)) != way.end();
        };
        auto isAnchor = [&](uint64_t o) { return in.anchor[unitigOf(o)] != 0; };
        for (const uint64_t o : way) {
            const uint32_t c = owner[unitigOf(o)];
            if (c == UINT32_MAX || !in.seed[unitigOf(o)]) continue;
            const auto& ch = chains[c];
            if (std::all_of(ch.begin(), ch.end(), onWay)) { inner.insert(c); continue; }
            const auto at = ch.begin() + static_cast<std::ptrdiff_t>(place[unitigOf(o)]);
            if (!std::any_of(ch.begin(), at, isAnchor) || !std::any_of(at, ch.end(), isAnchor)) return false;
        }
        return true;
    };
    auto turned2 = [](const std::vector<uint64_t>& v) {
        std::vector<uint64_t> o;
        for (size_t q = v.size(); q-- > 0;) o.push_back(flipped(v[q]));
        return o;
    };
    // One safe pair: join its two ends, or put the way its reads follow into a join the resolver made.
    // Returns false when it has to wait for another one.
    auto make = [&](Safe& s) {
        const uint32_t ca = owner[portUnitig(s.e)], cb = owner[portUnitig(s.f)];
        const Beyond be = beyond(s.e), bf = beyond(s.f);
        std::set<uint32_t> inner;
        if (s.action == "same_other_way") {
            if (be.open || be.next != s.f || !available(s.route, inner)) return false;
            ++corrected;
            std::vector<uint64_t> a = chains[ca];
            if (a[place[portUnitig(s.e)]] != leaving(s.e)) a = turned2(a);
            const auto at = std::find(a.begin(), a.end(), leaving(s.e)) + 1;
            const auto next = a.erase(at, at + static_cast<std::ptrdiff_t>(be.way.size()));
            a.insert(next, s.route.begin(), s.route.end());
            chains[ca] = std::move(a);
        } else {
            if (ca == cb) { s.action = "same_chain"; return true; }
            if (!be.open || !bf.open || be.way.size() + bf.way.size() > s.route.size()) { s.action = "ends_taken"; return true; }
            const Route middle(s.route.begin() + static_cast<std::ptrdiff_t>(be.way.size()), s.route.end() - static_cast<std::ptrdiff_t>(bf.way.size()));
            if (!available(middle, inner)) return false;
            ++joined;
            std::vector<uint64_t> a = chains[ca], b = chains[cb];
            if (a[place[portUnitig(s.e)]] != leaving(s.e)) a = turned2(a);
            if (b[place[portUnitig(s.f)]] != entering(s.f)) b = turned2(b);
            a.insert(a.end(), middle.begin(), middle.end());
            a.insert(a.end(), b.begin(), b.end());
            chains[ca] = std::move(a);
            chains[cb].clear();
        }
        for (const uint32_t c : inner) chains[c].clear();
        index();
        return true;
    };
    std::vector<Safe*> waiting;
    for (Safe& s : safe) if (s.action == "join" || (s.action == "same_other_way" && s.voted)) waiting.push_back(&s);
    for (bool moved = true; moved && !waiting.empty();) {
        std::vector<Safe*> still;
        for (Safe* s : waiting) if (!make(*s)) still.push_back(s);
        moved = still.size() < waiting.size();
        waiting.swap(still);
    }
    for (Safe* s : waiting) s->action += "_waits";
    for (const Safe& s : safe) other += s.action == "same_chain" || s.action == "ends_taken" || s.action == "join_waits";
    for (size_t q = 0; q < safe.size(); ++q) rows[static_cast<size_t>(rowOfSafe[q])] += " action=" + safe[q].action;
    for (const std::string& r : rows) std::fprintf(stderr, "[repeat-joint-pair] %s\n", r.c_str());
    std::fprintf(stderr, "[repeat-joint-result] mode=%d safe=%zu same=%zu otherWay=%zu joined=%zu contradicted=%zu cuts=%zu routeOpen=%zu other=%zu open=%zu\n",
                 in.mode, safe.size(), agreed, corrected, joined, contradicted, cuts, undecidedRoute, other, openEnds);
    if (!fixed.empty()) std::fprintf(stderr, "[repeat-joint-settled] ports=%zu pairs=%zu\n", fixed.size(), settled);
    if (in.mode != 1) { chains = before; blocked.clear(); }
    return blocked;
}

}  // namespace rjoint
}  // namespace ts
