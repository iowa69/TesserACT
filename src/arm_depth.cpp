#include "arm_depth.h"

#include "shares.h"
#include "steady_sort.h"

#include <algorithm>
#include <cmath>

namespace ts {
namespace armdepth {

namespace {

// log of a gamma-Poisson count n with mean m and squared relative spread s
double logCount(double n, double m, double s) {
    if (!(s > 0)) return n * std::log(m) - m - std::lgamma(n + 1);
    const double r = 1.0 / s;
    return std::lgamma(n + r) - std::lgamma(r) - std::lgamma(n + 1) + r * std::log(r / (r + m)) + n * std::log(m / (r + m));
}
// What is known of the depth if its last break was at one given place: a gamma distribution, `held` templates over `unit`.
struct Since { double held, unit, chance; };

Depth weighed(double held, double unit, const Along& m) {
    held = std::max(held, 0.5);                       // no template: thinner than one
    const double w = 1.0 / (1.0 + held * m.spread);
    return {held * w, unit * w};
}
Depth together(const std::vector<Since>& all) {
    double sum = 0, mean = 0, square = 0;
    for (const Since& s : all) {
        const double d = s.held / s.unit;
        sum += s.chance; mean += s.chance * d; square += s.chance * (d * d + d / s.unit);
    }
    if (!(sum > 0)) return {};
    mean /= sum; square /= sum;
    const double variance = square - mean * mean;
    return variance > 0 ? Depth{mean * mean / variance, mean / variance} : Depth{};
}

}  // namespace

Depth atEnd(const std::vector<Look>& looks, const Along& m, double* evidence) {
    std::vector<Since> known, next;
    double at = 0, said = 0;
    for (const Look& l : looks) {
        if (!(l.unit > 0)) continue;
        const Depth here = weighed(l.held, l.unit, m);
        if (known.empty()) { known.push_back({here.held, here.unit, 1}); at = l.at; continue; }
        const double way = std::fabs(l.at - at), broken = -std::expm1(-m.breaks * way);
        at = l.at;
        next.clear();
        double top = -1e300;
        std::vector<double> lp;
        for (const Since& s : known) {
            const double fade = 1.0 / (1.0 + s.held * m.drift * way), held = s.held * fade, unit = s.unit * fade, depth = held / unit;
            lp.push_back(std::log(s.chance * (1 - broken)) + logCount(l.held, depth * l.unit, 1 / held + m.spread));
            const double w = 1.0 / (1.0 + depth * l.unit * m.spread);
            next.push_back({held + w * l.held, unit + w * l.unit, 0});
        }
        if (broken > 0) {                             // a new depth, any one the sample has
            lp.push_back(std::log(broken) - std::log(std::max(l.held, 1.0) * std::max(m.range, 1.0)));
            next.push_back({here.held, here.unit, 0});
        }
        for (double x : lp) top = std::max(top, x);
        double sum = 0;
        for (size_t i = 0; i < next.size(); ++i) sum += next[i].chance = std::exp(lp[i] - top);
        said += top + std::log(sum);
        known.clear();
        for (Since& s : next) { s.chance /= sum; if (s.chance > 1e-6) known.push_back(s); }
    }
    if (evidence) *evidence = said;
    return together(known);
}

Depth either(const Depth& a, const Depth& b) {
    if (!(a.unit > 0)) return b;
    if (!(b.unit > 0)) return a;
    return together({{a.held, a.unit, 0.5}, {b.held, b.unit, 0.5}});
}

Along learn(const std::vector<std::vector<Look>>& arms, int threads) {
    Along m;
    std::vector<double> depth;
    std::vector<size_t> use;
    for (size_t a = 0; a < arms.size(); ++a) {
        size_t n = 0;
        for (const Look& l : arms[a]) if (l.unit > 0) { ++n; depth.push_back(std::max(l.held, 0.5) / l.unit); }
        if (n > 1) { use.push_back(a); m.looks += n - 1; }
    }
    if (m.looks == 0) return m;
    m.spread = 0.003; m.drift = 1e-8; m.breaks = 1e-6;            // where the search starts
    ::steady::sort(depth.begin(), depth.end());
    m.range = std::log(depth.back() / depth.front());
    auto weigh = [&](Along& x) {
        std::vector<double> e(use.size(), 0.0);
        shares::parallel(use.size(), threads, [&](size_t i) { atEnd(arms[use[i]], x, &e[i]); });
        x.evidence = 0;
        for (double v : e) x.evidence += v;
    };
    weigh(m);
    // Uphill in one value at a time, with ever smaller steps, until none of them helps. The bounds only keep the formulas valid.
    struct Knob { double Along::*value; double least, most; };
    const Knob knobs[] = {{&Along::spread, 1e-6, 1}, {&Along::drift, 1e-14, 1e-3}, {&Along::breaks, 1e-12, 1e-2}};
    for (const double step : {8.0, 2.0, 1.3}) for (bool moved = true; moved;) {
        moved = false;
        for (const Knob& k : knobs) for (const double way : {step, 1 / step}) for (;;) {
            Along x = m;
            x.*k.value = std::clamp(m.*k.value * way, k.least, k.most);
            if (x.*k.value == m.*k.value) break;
            weigh(x);
            if (!(x.evidence > m.evidence + 1e-6)) break;
            m = x;
            moved = true;
        }
    }
    return m;
}

}  // namespace armdepth
}  // namespace ts
