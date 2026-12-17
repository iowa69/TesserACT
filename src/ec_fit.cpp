#include "ec_fit.h"

#include <algorithm>
#include <cmath>

namespace ts {
namespace ecfit {

namespace {

double normalCdf(double x) { return 0.5 * std::erfc(-x / std::sqrt(2.0)); }

}  // namespace

size_t valleyOf(const std::vector<uint64_t>& hist) {
    const size_t n = hist.size();
    if (n < 6) return 0;
    std::vector<double> sm(n, 0.0);
    sm[1] = (static_cast<double>(hist[1]) + static_cast<double>(hist[2])) / 2.0;
    for (size_t c = 2; c + 1 < n; ++c) {
        sm[c] = (static_cast<double>(hist[c - 1]) + static_cast<double>(hist[c]) +
                 static_cast<double>(hist[c + 1])) / 3.0;
    }
    // The first bin from which the smoothed histogram turns up and stays up for three bins.
    for (size_t c = 2; c + 3 < n; ++c) {
        if (sm[c] <= sm[c - 1] && sm[c] < sm[c + 1] && sm[c + 3] > sm[c] && sm[c + 2] >= sm[c]) return c;
    }
    return 0;
}

double clampBound(size_t valley, double mean, size_t preliminary) {
    const double v = static_cast<double>(valley);
    if (!(v < mean)) return v;
    const double half = std::floor(std::floor(mean - v) / 2.0);   // integer division
    const double cap = v + half;
    const double pre = static_cast<double>(std::max(valley, preliminary));
    return std::min(cap, pre);
}

Fit fit(const std::vector<uint64_t>& hist, double peak) {
    Fit out;
    if (hist.size() < 10 || !(peak >= 5)) { out.why = "histogram too poor"; return out; }
    const size_t cmax = std::min(hist.size() - 1, static_cast<size_t>(1.6 * peak) + 2);
    if (cmax < 8) { out.why = "histogram too short"; return out; }
    const size_t valley = valleyOf(std::vector<uint64_t>(hist.begin(), hist.begin() + static_cast<long>(cmax) + 1));
    if (valley < 2 || static_cast<double>(valley) >= peak) { out.why = "no valley below the peak"; return out; }
    out.valley = valley;

    std::vector<double> w(cmax + 1, 0.0);
    double total = 0;
    for (size_t c = 1; c <= cmax; ++c) {
        w[c] = static_cast<double>(hist[c]);
        total += w[c];
    }
    if (!(total > 0)) { out.why = "empty histogram"; return out; }

    double mu = peak, sd = std::max(2.0, 0.3 * peak), p = 0.5, piG = 0.3;
    std::vector<double> f(cmax + 1, 0.0), g(cmax + 1, 0.0), rE(cmax + 1, 1.0);
    bool converged = false;
    for (int it = 0; it < 500; ++it) {
        // component densities over [1, cmax], each normalised on that domain
        double zf = 0, zg = 0;
        for (size_t c = 1; c <= cmax; ++c) {
            const double cc = static_cast<double>(c);
            f[c] = normalCdf((cc + 0.5 - mu) / sd) - normalCdf((cc - 0.5 - mu) / sd);
            g[c] = p * std::pow(1.0 - p, cc - 1.0);
            zf += f[c];
            zg += g[c];
        }
        if (!(zf > 0) || !(zg > 0)) { out.why = "degenerate component"; return out; }
        double sg = 0, se = 0, sgc = 0, sec = 0, sgv = 0;
        for (size_t c = 1; c <= cmax; ++c) {
            const double a = piG * f[c] / zf, b = (1.0 - piG) * g[c] / zg;
            const double den = a + b;
            const double rg = den > 0 ? a / den : 0.0;
            rE[c] = 1.0 - rg;
            const double cc = static_cast<double>(c);
            sg += w[c] * rg;
            se += w[c] * rE[c];
            sgc += w[c] * rg * cc;
            sec += w[c] * rE[c] * cc;
        }
        if (!(sg > 0) || !(se > 0)) { out.why = "one component empty"; return out; }
        const double muNew = sgc / sg;
        for (size_t c = 1; c <= cmax; ++c) {
            const double a = piG * f[c] / zf, b = (1.0 - piG) * g[c] / zg;
            const double den = a + b;
            const double rg = den > 0 ? a / den : 0.0;
            const double d = static_cast<double>(c) - muNew;
            sgv += w[c] * rg * d * d;
        }
        const double sdNew = std::max(1.0, std::sqrt(sgv / sg + 1.0 / 12.0));
        const double pNew = std::min(0.999, std::max(1e-4, se / sec));
        const double piNew = sg / total;
        const double delta = std::fabs(muNew - mu) + std::fabs(sdNew - sd);
        mu = muNew; sd = sdNew; p = pNew; piG = piNew;
        if (delta < 1e-5) { converged = true; break; }
    }
    if (!converged) { out.why = "EM did not converge"; return out; }
    if (!(mu > static_cast<double>(valley)) || !(sd > 0)) { out.why = "mean at or below the valley"; return out; }

    // error posterior with the final parameters
    double zf = 0, zg = 0;
    for (size_t c = 1; c <= cmax; ++c) {
        const double cc = static_cast<double>(c);
        f[c] = normalCdf((cc + 0.5 - mu) / sd) - normalCdf((cc - 0.5 - mu) / sd);
        g[c] = p * std::pow(1.0 - p, cc - 1.0);
        zf += f[c];
        zg += g[c];
    }
    size_t pre = 0;
    for (size_t c = valley; c <= cmax; ++c) {
        const double a = piG * f[c] / zf, b = (1.0 - piG) * g[c] / zg;
        const double post = (a + b) > 0 ? b / (a + b) : 1.0;
        if (post < 0.05) { pre = c; break; }
    }
    if (pre == 0) pre = static_cast<size_t>(std::floor(mu));
    out.ok = true;
    out.mean = mu;
    out.sd = sd;
    out.errorShare = 1.0 - piG;
    out.preliminary = pre;
    out.bound = clampBound(valley, mu, pre);
    return out;
}

bool plausible(const Fit& f, double reference) {
    if (!f.ok || !(reference > 0)) return false;
    return f.mean >= kGuardLo * reference && f.mean <= kGuardHi * reference;
}

double chooseBound(const Fit& f, double reference, double prevRatio, double fallback, const char** used) {
    if (plausible(f, reference)) {
        if (used) *used = "fit";
        return f.bound;
    }
    if (prevRatio > 0 && reference > 0) {
        if (used) *used = "previous_ratio";
        return prevRatio * reference;
    }
    if (used) *used = "clamp_1.7";
    return fallback;
}

}  // namespace ecfit
}  // namespace ts
