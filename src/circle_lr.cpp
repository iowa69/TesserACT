// Circle against linear end: see circle_lr.h.
#include "circle_lr.h"
#include "second_layer_parallel.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace ts {
namespace circlelr {
namespace {

constexpr double kNegInf = -std::numeric_limits<double>::infinity();
const double kLog4 = std::log(4.0);

double logAdd(double a, double b) {
    if (a < b) std::swap(a, b);
    return b == kNegInf ? a : a + std::log1p(std::exp(b - a));
}

int codeOf(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
    }
    return 4;
}

// log sum_g exp(v[g]) w[g]
double logIntegral(const std::vector<double>& v, const std::vector<double>& w) {
    double top = kNegInf;
    for (size_t g = 0; g < v.size(); ++g)
        if (w[g] > 0) top = std::max(top, v[g]);
    if (top == kNegInf) return kNegInf;
    double s = 0;
    for (size_t g = 0; g < v.size(); ++g)
        if (w[g] > 0) s += std::exp(v[g] - top) * w[g];
    return top + std::log(s);
}

double logNegBin(double x, double mean, double cv2) {
    mean = std::max(mean, 1e-9);
    if (cv2 < 1e-6) return x * std::log(mean) - mean - std::lgamma(x + 1);
    const double r = 1.0 / cv2;
    return std::lgamma(x + r) - std::lgamma(r) - std::lgamma(x + 1) + r * std::log(r / (r + mean)) +
           x * std::log(mean / (r + mean));
}

// P(Beta(a, b) > 1/2)
double betaAboveHalf(double a, double b) {
    const int n = 4000;
    double top = kNegInf;
    std::vector<double> v(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double p = (i + 0.5) / n;
        v[static_cast<size_t>(i)] = (a - 1) * std::log(p) + (b - 1) * std::log1p(-p);
        top = std::max(top, v[static_cast<size_t>(i)]);
    }
    double lo = 0, hi = 0;
    for (int i = 0; i < n; ++i) (i < n / 2 ? lo : hi) += std::exp(v[static_cast<size_t>(i)] - top);
    return hi / (lo + hi);
}

}  // namespace

void SlipCounts::add(const SlipCounts& o) {
    for (size_t l = 0; l < same.size(); ++l) {
        same[l] += o.same[l];
        less[l] += o.less[l];
        more[l] += o.more[l];
    }
    longer += o.longer;
}

void fitSlips(const SlipCounts& c, ErrorModel& m) {
    double ins = kPriorIndel, del = kPriorIndel, all = 0;
    for (size_t l = 1; l <= static_cast<size_t>(kMaxRun); ++l) {
        const double n = c.same[l] + c.less[l] + c.more[l];
        all += c.less[l] + c.more[l];
        ins = std::min(0.4, std::max(ins, (c.more[l] + kPriorWeight * ins) / (n + kPriorWeight)));
        del = std::min(0.4, std::max(del, (c.less[l] + kPriorWeight * del) / (n + kPriorWeight)));
        m.ins[l] = ins;
        m.del[l] = del;
    }
    m.ins[0] = m.ins[1];
    m.del[0] = m.del[1];
    m.extend = std::min(0.5, (c.longer + 0.1 * kPriorWeight) / (all + kPriorWeight));
}

Ref makeRef(const std::string& bases, const ErrorModel& m) {
    Ref r;
    const size_t n = bases.size();
    r.code.resize(n);
    r.ins.resize(n);
    r.del.resize(n);
    r.inRun.resize(n);
    for (size_t i = 0; i < n; ++i) r.code[i] = static_cast<char>(codeOf(bases[i]));
    for (size_t i = 0; i < n;) {
        size_t j = i + 1;
        while (j < n && r.code[j] == r.code[i]) ++j;
        const size_t len = j - i, l = std::min<size_t>(len, kMaxRun);
        for (size_t x = i; x < j; ++x) {
            r.ins[x] = m.ins[l] / static_cast<double>(len);
            r.del[x] = m.del[l] / static_cast<double>(len);
            r.inRun[x] = len >= 4;
        }
        i = j;
    }
    return r;
}

Ref reversed(const Ref& r) {
    Ref o = r;
    std::reverse(o.code.begin(), o.code.end());
    std::reverse(o.ins.begin(), o.ins.end());
    std::reverse(o.del.begin(), o.del.end());
    std::reverse(o.inRun.begin(), o.inRun.end());
    return o;
}

ReadProb readProb(const std::vector<uint8_t>& read, const Ref& r, long x0, int band, long bLo, long bHi,
                  const ErrorModel& m) {
    // ready[j]: i bases read, next reference base j, no indel open; ins[j], del[j]: with one open.
    // The band follows the diagonal: at row i the boundaries x0 + i +- (band + kSlipBand).
    const long n = static_cast<long>(read.size()), M = static_cast<long>(r.code.size());
    const long half = static_cast<long>(band) + kSlipBand;
    const size_t W = static_cast<size_t>(2 * half + 1);
    ReadProb out;
    out.through = out.exit = kNegInf;
    std::vector<double> ready(W, 0.0), ins(W, 0.0), del(W, 0.0), ready2(W), ins2(W);
    const double start = 1.0 / static_cast<double>(2 * band + 1);
    for (long d = -band; d <= band; ++d)
        if (x0 + d >= 0 && x0 + d < M) ready[static_cast<size_t>(d + half)] = start;
    const double hit = 1 - m.mismatch, miss = m.mismatch / 3, ext = m.extend;
    auto emit = [&](long j, int q) {
        const int c = r.code[static_cast<size_t>(j)];
        return c > 3 ? 0.25 : (c == q ? hit : miss);
    };
    auto emitIns = [&](long j, int q) {
        if (!r.inRun[static_cast<size_t>(j)]) return 0.25;
        return r.code[static_cast<size_t>(j)] == q ? 0.97 : 0.01;
    };
    const long wLo = std::max(bLo, 0L), wHi = std::min(bHi, M);
    // cut[b]: log probability of having arrived at boundary b with bases left, the rest unrelated.
    std::vector<double> cut(wHi >= wLo ? static_cast<size_t>(wHi - wLo + 1) : 0, kNegInf);
    double scale = 0;
    for (long i = 0;; ++i) {
        const long base = x0 + i - half;      // boundary of band slot 0
        if (i < n) {
            // deletions inside row i
            std::fill(del.begin(), del.end(), 0.0);
            for (size_t w = 0; w + 1 < W; ++w) {
                const long j = base + static_cast<long>(w);
                if (j < 0 || j >= M) continue;
                del[w + 1] = ready[w] * r.del[static_cast<size_t>(j)] + del[w] * ext;
            }
            const double rest = scale - static_cast<double>(n - i) * kLog4;
            for (size_t w = 0; w < W; ++w) {
                const long b = base + static_cast<long>(w);
                if (b < wLo || b > wHi || b <= x0) continue;
                const double a = ready[w] + del[w];
                if (!(a > 0)) continue;
                cut[static_cast<size_t>(b - wLo)] = logAdd(cut[static_cast<size_t>(b - wLo)], std::log(a) + rest);
            }
        }
        if (i == n) {
            double all = 0;
            for (size_t w = 0; w < W; ++w) all += ready[w] + ins[w];
            out.through = all > 0 ? scale + std::log(all) : kNegInf;
            // A read that ends at or before b never reached it. (An insertion open at b came after arriving.)
            double acc = 0, mix = kNegInf;
            size_t w = 0;
            const double each = -std::log(static_cast<double>(std::max(1L, bHi - bLo + 1)));
            for (long b = bLo; b <= bHi; ++b) {
                if (b <= x0) { mix = logAdd(mix, out.through + each); continue; }
                while (w < W && base + static_cast<long>(w) < b) { acc += ready[w] + ins[w]; ++w; }
                double upTo = acc;
                if (w < W && base + static_cast<long>(w) == b) upTo += ready[w];
                double p = upTo > 0 ? scale + std::log(upTo) : kNegInf;
                if (b >= wLo && b <= wHi) p = logAdd(p, cut[static_cast<size_t>(b - wLo)]);
                mix = logAdd(mix, p + each);
            }
            out.exit = mix;
            break;
        }
        // one more base of the read
        const int q = read[static_cast<size_t>(i)];
        std::fill(ready2.begin(), ready2.end(), 0.0);
        std::fill(ins2.begin(), ins2.end(), 0.0);
        double sum = 0;
        for (size_t w = 0; w < W; ++w) {
            const long j = base + static_cast<long>(w);
            if (j < 0 || j >= M) continue;
            const double pi = r.ins[static_cast<size_t>(j)], pd = r.del[static_cast<size_t>(j)];
            // boundary j + 1 in row i + 1 is slot w; boundary j is slot w - 1
            ready2[w] = (ready[w] * (1 - pi - pd) + (ins[w] + del[w]) * (1 - ext)) * emit(j, q);
            if (w > 0) ins2[w - 1] = (ready[w] * pi + ins[w] * ext) * emitIns(j, q);
        }
        for (size_t w = 0; w < W; ++w) sum += ready2[w] + ins2[w];
        if (!(sum > 0)) {    // nothing of the read fits inside the band
            out.through = out.exit = 0;
            return out;
        }
        for (size_t w = 0; w < W; ++w) { ready2[w] /= sum; ins2[w] /= sum; }
        scale += std::log(sum);
        ready.swap(ready2);
        ins.swap(ins2);
    }
    return out;
}

ExitWindow exitWindow(long e) {
    ExitWindow w;
    w.rightLo = e - kEdge;
    w.rightHi = std::max(e, 0L) + kEdge;
    w.leftLo = std::min(e, 0L) - kEdge;
    w.leftHi = kEdge;
    return w;
}

ReadEvidence readEvidence(const std::vector<uint8_t>& read, const Ref& r, const Ref& rrev, long x0, int band,
                          const ExitWindow& w, const ErrorModel& m) {
    const long M = static_cast<long>(r.code.size()), n = static_cast<long>(read.size());
    const ReadProb right = readProb(read, r, x0, band, w.rightLo, w.rightHi, m);
    const std::vector<uint8_t> back(read.rbegin(), read.rend());
    const ReadProb left = readProb(back, rrev, M - (x0 + n), band, M - w.leftHi, M - w.leftLo, m);
    ReadEvidence e;
    e.through = right.through;
    e.right = right.exit - right.through;
    e.left = left.exit - left.through;
    if (!std::isfinite(e.right) || !std::isfinite(e.left)) e.right = e.left = 0;
    return e;
}

double ReadEvidence::crossLr() const { return logAdd(right, left) - std::log(2.0); }

// ---- background -----------------------------------------------------------------------------------
namespace {
struct Grid {
    std::array<double, kGrid> q{}, w{};
    Grid() {
        const size_t h = kGrid / 2;
        const double lo = std::log(1e-6), step = (std::log(0.5) - lo) / static_cast<double>(h);
        for (size_t i = 0; i < h; ++i) {
            const double a = i ? std::exp(lo + step * static_cast<double>(i)) : 0.0;
            const double b = std::exp(lo + step * static_cast<double>(i + 1));
            q[i] = 0.5 * (a + b);
            w[i] = b - a;
            q[kGrid - 1 - i] = 1 - q[i];
            w[kGrid - 1 - i] = w[i];
        }
    }
};
const Grid& grid() { static const Grid g; return g; }
}  // namespace

const std::array<double, kGrid>& qGrid() { return grid().q; }
const std::array<double, kGrid>& qWidth() { return grid().w; }

std::vector<double> exitLikelihood(const std::vector<double>& lr) {
    std::vector<double> v(kGrid, 0.0);
    for (size_t g = 0; g < kGrid; ++g) {
        const double q = grid().q[g], l0 = std::log1p(-q), l1 = std::log(q);
        for (double x : lr) v[g] += logAdd(l0, l1 + x);
    }
    return v;
}

std::vector<double> exitLikelihood(double through, double exits) {
    std::vector<double> v(kGrid);
    for (size_t g = 0; g < kGrid; ++g)
        v[g] = through * std::log1p(-grid().q[g]) + exits * std::log(grid().q[g]);
    return v;
}

Background fitBackground(const std::vector<std::vector<double>>& sites, int threads) {
    Background bg;
    bg.sites = sites.size();
    if (sites.empty()) return bg;
    struct Shape { double logPost; std::vector<double> mass; };
    std::vector<Shape> shapes;
    std::vector<std::pair<double, double>> asked;      // mean and concentration of each
    for (double mean = 1e-5; mean < 0.35; mean *= 1.8) for (double conc = 2; conc < 3000; conc *= 2.5) asked.push_back({mean, conc});
    shapes.resize(asked.size());
    // exp of each site's likelihood relative to its maximum
    std::vector<std::vector<double>> rel(sites.size());
    secondlayer::parallel(sites.size(), threads, [&](size_t s) {
        const double top = *std::max_element(sites[s].begin(), sites[s].end());
        rel[s].resize(kGrid);
        for (size_t g = 0; g < kGrid; ++g) rel[s][g] = std::exp(sites[s][g] - top);
    });
    secondlayer::parallel(shapes.size(), threads, [&](size_t i) {
        const auto [mean, conc] = asked[i];
        const double a = mean * conc, b = (1 - mean) * conc;
        Shape& sh = shapes[i];
        sh.mass.resize(kGrid);
        double total = 0;
        for (size_t g = 0; g < kGrid; ++g) {
            // The first cell reaches 0, where the density may diverge: integrate q^(a-1) exactly there.
            const double q = grid().q[g];
            sh.mass[g] = g == 0 ? std::pow(grid().w[0], a) / a
                                : std::exp((a - 1) * std::log(q) + (b - 1) * std::log1p(-q)) * grid().w[g];
            total += sh.mass[g];
        }
        for (double& x : sh.mass) x /= total;
        sh.logPost = 0;
        for (const auto& l : rel) {
            double p = 0;
            for (size_t g = 0; g < kGrid; ++g) p += l[g] * sh.mass[g];
            sh.logPost += std::log(std::max(p, 1e-300));
        }
    });
    double best = kNegInf;
    for (const Shape& sh : shapes) best = std::max(best, sh.logPost);
    bg.density.assign(kGrid, 0.0);
    double z = 0;
    for (const Shape& sh : shapes) {
        const double w = std::exp(sh.logPost - best);
        z += w;
        for (size_t g = 0; g < kGrid; ++g) bg.density[g] += w * sh.mass[g];
    }
    for (size_t g = 0; g < kGrid; ++g) {
        bg.density[g] /= z;
        bg.mean += bg.density[g] * grid().q[g];
        bg.density[g] /= grid().w[g];
    }
    return bg;
}

// ---- decision ----------------------------------------------------------------------------------------
double exitShareFloor(double copies) { return 1.0 / (2 * std::max(2.0, copies)); }

std::vector<double> atMostBackground(const Background& bg) {
    // Integral over q' >= q of density(q') / q'; inside a cell the value of its midpoint.
    std::vector<double> out(kGrid, 0.0);
    double above = 0, mass = 0;
    for (size_t g = kGrid; g-- > 0;) {
        const double cell = bg.density[g] * grid().w[g] / grid().q[g];
        out[g] = above + 0.5 * cell;
        above += cell;
        mass += out[g] * grid().w[g];
    }
    for (size_t g = 0; g < kGrid; ++g) out[g] = 0.5 * bg.density[g] + 0.5 * out[g] / mass;
    return out;
}

bool Verdict::against() const {
    const double bar = -std::log(kLoss);
    return decided && (exit <= bar || throughLr <= bar || pair <= bar);
}

double exitLlr(const std::vector<double>& l, const Background& bg, double q0) {
    const std::vector<double> density = atMostBackground(bg);
    std::vector<double> circle(kGrid), linear(kGrid, 0.0);
    double z = 0;
    for (size_t g = 0; g < kGrid; ++g) {
        circle[g] = density[g] * grid().w[g];
        if (grid().q[g] >= q0) z += linear[g] = grid().w[g] / grid().q[g];
    }
    for (double& x : linear) x /= z;
    return logIntegral(l, circle) - logIntegral(l, linear);
}

double throughLlr(double through, double expected, double cv2) {
    if (!(expected > 0)) return 0;
    const int steps = 300;
    std::vector<double> v(steps), w(steps, 1.0 / steps);
    for (int i = 0; i < steps; ++i)
        v[static_cast<size_t>(i)] = logNegBin(through, expected * kMaxLinearShare * (i + 0.5) / steps, cv2);
    return logNegBin(through, expected, cv2) - logIntegral(v, w);
}

Verdict decide(const Evidence& e, const Background& reads, const Background& pairs, const Background& pairsLost) {
    Verdict v;
    if (!reads.ready() || !(e.expected > 0)) return v;
    v.decided = true;
    v.q0 = exitShareFloor(e.copies);
    v.exit = exitLlr(exitLikelihood(e.fragmentLr), reads, v.q0);
    v.throughLr = throughLlr(e.through, e.expected, e.cv2);
    if (pairs.ready() && e.pairsThrough + e.pairsOut > 0)
        v.pair = exitLlr(exitLikelihood(e.pairsThrough, e.pairsOut), pairs, v.q0);
    if (pairsLost.ready() && e.pairsThrough + e.pairsOut + e.pairsLost > 0)
        v.pairLost = exitLlr(exitLikelihood(e.pairsThrough, e.pairsOut + e.pairsLost), pairsLost, v.q0);
    const double bar = std::log(kLoss);
    v.readsOk = v.exit >= 0 && v.exit + std::min(v.pair, v.pairLost) >= bar && v.throughLr >= bar;
    v.pairsOk = v.pair >= 0;
    return v;
}

// ---- allele choice -------------------------------------------------------------------------------------
AlleleChoice chooseAllele(const std::vector<std::vector<double>>& logp, double eps) {
    AlleleChoice c;
    if (logp.empty()) return c;
    const size_t A = logp[0].size();
    if (A == 1) { c.margin = std::numeric_limits<double>::infinity(); c.majority = 1; c.decided = true; return c; }
    std::vector<double> total(A, 0.0);
    std::vector<std::vector<double>> rel(logp.size(), std::vector<double>(A));
    for (size_t f = 0; f < logp.size(); ++f) {
        const double top = *std::max_element(logp[f].begin(), logp[f].end());
        double mean = 0;
        for (size_t a = 0; a < A; ++a) mean += rel[f][a] = std::exp(logp[f][a] - top);
        mean /= static_cast<double>(A);
        for (size_t a = 0; a < A; ++a) total[a] += std::log((1 - eps) * rel[f][a] + eps * mean);
    }
    c.best = static_cast<size_t>(std::max_element(total.begin(), total.end()) - total.begin());
    c.margin = std::numeric_limits<double>::infinity();
    for (size_t a = 0; a < A; ++a)
        if (a != c.best) c.margin = std::min(c.margin, total[c.best] - total[a]);
    // Shares of the molecules, by EM; fragments that cannot tell the routes apart carry no weight in the count.
    std::vector<double> share(A, 1.0 / static_cast<double>(A)), next(A);
    std::vector<size_t> told;
    for (size_t f = 0; f < rel.size(); ++f)
        if (*std::min_element(rel[f].begin(), rel[f].end()) < 0.5) told.push_back(f);
    for (int it = 0; it < 200 && !told.empty(); ++it) {
        std::fill(next.begin(), next.end(), 0.0);
        for (size_t f : told) {
            double z = 0;
            for (size_t a = 0; a < A; ++a) z += share[a] * rel[f][a];
            for (size_t a = 0; a < A; ++a) next[a] += share[a] * rel[f][a] / z;
        }
        for (size_t a = 0; a < A; ++a) share[a] = next[a] / static_cast<double>(told.size());
    }
    const double n = static_cast<double>(told.size());
    c.majority = betaAboveHalf(1 + share[c.best] * n, 1 + (1 - share[c.best]) * n);
    c.decided = c.margin >= std::log(kLoss) && c.majority >= 1 - 1 / kLoss;
    return c;
}

}  // namespace circlelr
}  // namespace ts
