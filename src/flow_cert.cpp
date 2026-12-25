#include "flow_cert.h"

#include <algorithm>
#include <cmath>

namespace ts {
namespace flowcert {

double incompleteBeta(double a, double b, double x) {
    if (!(x > 0)) return 0;
    if (!(x < 1)) return 1;
    if (x > (a + 1) / (a + b + 2)) return 1.0 - incompleteBeta(b, a, 1.0 - x);
    // Lentz's continued fraction.
    const double front = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + a * std::log(x) + b * std::log1p(-x)) / a;
    constexpr double tiny = 1e-300;
    double c = 1, d = 1 - (a + b) * x / (a + 1);
    d = 1 / (std::fabs(d) < tiny ? tiny : d);
    double f = d;
    for (int m = 1; m <= 500; ++m) {
        const double even = m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m));
        d = 1 + even * d; d = 1 / (std::fabs(d) < tiny ? tiny : d);
        c = 1 + even / c; if (std::fabs(c) < tiny) c = tiny;
        f *= d * c;
        const double odd = -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1));
        d = 1 + odd * d; d = 1 / (std::fabs(d) < tiny ? tiny : d);
        c = 1 + odd / c; if (std::fabs(c) < tiny) c = tiny;
        f *= d * c;
        if (std::fabs(d * c - 1) < 1e-13) break;
    }
    return front * f;
}

double betaQuantile(double a, double b, double p) {
    double lo = 0, hi = 1;
    for (int i = 0; i < 100; ++i) {
        const double mid = 0.5 * (lo + hi);
        (incompleteBeta(a, b, mid) < p ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

Calibration calibrate(const std::vector<Control>& controls, int minControls) {
    Calibration cal;
    double n = 0, e = 0;
    for (const Control& c : controls) {
        if (!(c.expected >= 1)) continue;
        ++cal.controls;
        n += c.n;
        e += c.expected;
    }
    if (cal.controls < std::max(2, minControls) || !(n > 0)) return cal;
    cal.rho = n / e;
    double excess = 0, square = 0;
    int lost = 0;
    for (const Control& c : controls) {
        if (!(c.expected >= 1)) continue;
        const double mu = cal.rho * c.expected;
        lost += c.n < mu / 2 ? 1 : 0;
        excess += (c.n - mu) * (c.n - mu) - mu;
        square += mu * mu;
    }
    cal.shape = excess > 0 ? std::min(kMaxShape, std::max(kMinShape, square / excess)) : kMaxShape;
    cal.dropout = lost < cal.controls ? betaQuantile(lost + 1, cal.controls - lost, 1 - kAlpha) : 1;
    cal.ready = true;
    return cal;
}

double depthShape(const std::vector<std::pair<double, double>>& neighbours, int minControls) {
    double n = 0, sum = 0, square = 0;
    for (const auto& p : neighbours) {
        if (!(p.first > 0) || !(p.second > 0)) continue;
        const double d = (p.first - p.second) / (p.first + p.second);
        ++n;
        sum += d * d;
        square += d * d * d * d;
    }
    if (n < std::max(2, minControls)) return 0;
    const double mean = sum / n;
    const double high = mean + std::sqrt(std::max(0.0, square / n - mean * mean) / n);
    return high > 0 ? std::min(kMaxShape, std::max(kMinShape, (1 / high - 1) / 2)) : kMaxShape;
}

namespace {
struct Flow { double mean = 0, relVar = 0; };

// Lower bound of pick / (pick + rest): each flow is taken as a gamma variable with its mean and variance, so
// rest / pick is a scaled F variable.
double shareBound(const Flow& pick, const std::vector<Flow>& rivals, double alpha) {
    if (!(pick.mean > 0)) return 0;
    double mean = 0, var = 0;
    for (const Flow& f : rivals) { mean += f.mean; var += f.mean * f.mean * f.relVar; }
    if (!(mean > 0)) return 1;
    if (!std::isfinite(mean)) return 0;
    const double aRest = mean * mean / var, aPick = 1 / pick.relVar;
    const double x = betaQuantile(aRest, aPick, 1 - alpha);
    if (!(x < 1)) return 0;
    const double odds = mean / pick.mean * (x / aRest) / ((1 - x) / aPick);
    return 1 / (1 + odds);
}
}  // namespace

double shareLowerBound(const Arm& pick, const std::vector<Arm>& rivals, const Calibration& cal, double alpha) {
    if (!cal.ready || !(pick.n > 0) || !(pick.exposure > 0)) return 0;
    const double local = 1 / cal.shape;
    std::vector<Flow> flows;
    for (const Arm& r : rivals) {
        Flow f;
        f.mean = r.exposure > 0 ? (r.n + 0.5) / (cal.rho * r.exposure) : INFINITY;
        f.relVar = 1 / (r.n + 0.5) + local;
        if (r.cap >= 0 && r.cap < f.mean) f = {r.cap, local};
        flows.push_back(f);
    }
    return shareBound({pick.n / (cal.rho * pick.exposure), 1 / pick.n + local}, flows, alpha);
}

double depthShareLowerBound(double pick, const std::vector<double>& rivals, const Calibration& cal, double alpha) {
    if (!cal.ready) return 0;
    std::vector<Flow> flows;
    for (const double r : rivals) flows.push_back({r, 1 / cal.shape});
    return shareBound({pick, 1 / cal.shape}, flows, alpha);
}

ArmDepth armDepth(double depth, const Calibration& cal) {
    return {depth, depth * depth / (cal.depthShape > 0 ? cal.depthShape : cal.shape), false};
}

ArmDepth armDepthLeft(double depth, const std::vector<Arm>& elsewhere, const Calibration& cal) {
    const ArmDepth whole = armDepth(depth, cal);
    double gone = 0, var = whole.var;
    for (const Arm& a : elsewhere) {
        if (!(a.n > 0) || !(a.exposure > 0)) continue;     // nothing on the word of the graph alone
        const double flow = a.n / (cal.rho * a.exposure);
        const bool capped = a.cap >= 0 && a.cap < flow;
        gone += capped ? a.cap : flow;
        var += capped ? armDepth(a.cap, cal).var : flow * flow * (1 / a.n + 1 / cal.shape);
    }
    return gone > 0 ? ArmDepth{std::max(0.0, depth - gone), var, true} : whole;
}

double armDepthShareLowerBound(const ArmDepth& pick, const std::vector<ArmDepth>& rivals, const Calibration& cal, double alpha) {
    if (!cal.ready || !(pick.mean > 0)) return 0;
    if (rivals.empty()) return 1;
    bool difference = pick.difference;
    double rest = 0, restVar = 0;
    std::vector<Flow> flows;
    for (const ArmDepth& r : rivals) {
        difference = difference || r.difference;
        rest += r.mean;
        restVar += r.var;
        const double mean = r.difference ? std::max(r.mean, std::sqrt(r.var)) : r.mean;
        if (mean > 0) flows.push_back({mean, r.var / (mean * mean)});
    }
    if (difference) alpha = std::min(0.5, alpha / cal.dropout);
    const double gamma = shareBound({pick.mean, pick.var / (pick.mean * pick.mean)}, flows, alpha);
    if (!difference) return gamma;
    double z = 0, top = 40;
    for (int i = 0; i < 60; ++i) {
        const double mid = (z + top) / 2;
        (0.5 * std::erfc(mid / std::sqrt(2.0)) > alpha ? z : top) = mid;
    }
    double lo = 0, hi = 1;
    for (int i = 0; i < 60; ++i) {
        const double s = (lo + hi) / 2;
        ((1 - s) * pick.mean - s * rest > z * std::sqrt((1 - s) * (1 - s) * pick.var + s * s * restVar) ? lo : hi) = s;
    }
    return std::max(gamma, lo);
}

double allCopiesTail(const Arm& pick, double depth, const Calibration& cal) {
    const double all = cal.rho * pick.exposure * depth;
    if (!cal.ready || !(all > 0)) return 0;
    return incompleteBeta(cal.shape, pick.n + 1, cal.shape / (cal.shape + all));
}

double wholeAtJunction(double phiA, double shareA, double phiB, double shareB) {
    if (!(shareA > 0) || !(shareB > 0)) return 0;
    return std::max(0.0, 1 - (1 - phiA) / shareA - (1 - phiB) / shareB);
}

double wholeAtFarEnd(double farA, double phiA, double shareA, double atJunction) {
    return phiA > 0 ? std::min(1.0, farA * atJunction * shareA / phiA) : 0;
}

}  // namespace flowcert
}  // namespace ts
