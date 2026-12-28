// How deep a genome is at the end of an arm, from looks all along it (src/arm_depth.h), on drawn arms where the depth is known.
#include <cmath>
#include <cstdio>
#include <random>
#include <string>

#include "arm_depth.h"
#include "steady_draws.h"

using namespace ts;
using armdepth::Along;
using armdepth::Depth;
using armdepth::Look;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
std::mt19937 rng(7);
double count(double m) { return draws::poisson_distribution<int>(m)(rng); }

constexpr double kUnit = 2.6, kApart = 400;
// `n` looks at a genome of depth `d` that walks (variance `drift` a letter), each look with its own spread
std::vector<Look> arm(int n, double d, double spread, double drift) {
    std::vector<Look> a;
    for (int i = 0; i < n; ++i) {
        if (drift > 0) d *= draws::gamma_distribution<double>(1 / (drift * kApart), drift * kApart)(rng);
        const double here = spread > 0 ? d * draws::gamma_distribution<double>(1 / spread, spread)(rng) : d;
        a.push_back({i * kApart, count(here * kUnit), kUnit});
    }
    return a;
}
double depth(const Depth& d) { return d.unit > 0 ? d.held / d.unit : 0; }

void whatIsLearned() {
    std::vector<std::vector<Look>> even, uneven;
    for (int i = 0; i < 150; ++i) { even.push_back(arm(30, 10 + i % 40, 0, 0)); uneven.push_back(arm(30, 10 + i % 40, 0.02, 1e-6)); }
    const Along a = armdepth::learn(even, 4), b = armdepth::learn(uneven, 4), c = armdepth::learn(uneven, 1);
    std::printf("  even: spread %.1e drift %.1e breaks %.1e | uneven (2e-2, 1e-6): spread %.1e drift %.1e breaks %.1e\n", a.spread, a.drift, a.breaks, b.spread, b.drift, b.breaks);
    expect(a.looks == 150 * 29, "every look that follows another is used");
    expect(a.spread < 2e-3 && a.drift < 1e-7, "an even library: no spread, no drift");
    expect(b.spread > 0.01 && b.spread < 0.04, "the spread of a look is found");
    expect(b.drift > 3e-7 && b.drift < 3e-6, "the drift is found");
    expect(b.spread == c.spread && b.drift == c.drift && b.breaks == c.breaks, "one thread or four: the same values");
    expect(armdepth::learn({}, 4).looks == 0 && armdepth::learn({{Look{0, 5, kUnit}}}, 4).spread == 0, "nothing to learn from: nothing is added");
}

void whatIsSaid() {
    Along m;
    m.spread = 0.004; m.drift = 4e-8; m.breaks = 1e-5; m.range = 4;
    // the end of a long arm is known better than from one look, and the stated width is true
    int inside = 0, n = 0;
    double lookOff = 0, armOff = 0;
    for (int i = 0; i < 400; ++i) {
        const std::vector<Look> a = arm(25, 20, m.spread, 0);
        const Depth d = armdepth::atEnd(a, m), one = armdepth::atEnd({a.back()}, m);
        inside += std::fabs(depth(d) - 20) < 2 * std::sqrt(depth(d) / d.unit);
        ++n;
        armOff += std::pow(depth(d) - 20, 2); lookOff += std::pow(depth(one) - 20, 2);
    }
    std::printf("  off by (root mean square): one look %.2f, the arm %.2f of 20; within two widths %d of %d\n", std::sqrt(lookOff / n), std::sqrt(armOff / n), inside, n);
    expect(armOff < 0.2 * lookOff, "an arm says more than its last look");
    expect(inside > 0.92 * n, "the width that is stated is the width there is");
    // another genome joins in further out: the end keeps its own depth
    std::vector<Look> joined = arm(20, 60, m.spread, 0), last = arm(6, 20, m.spread, 0);
    for (Look& l : last) { l.at += 20 * kApart; joined.push_back(l); }
    const double there = depth(armdepth::atEnd(joined, m));
    std::printf("  60 deep, then 20 deep over the last 6 looks: %.1f\n", there);
    expect(there > 15 && there < 25, "a break of the depth is seen");
    // what is far fades: the same looks, the last one a long way on
    std::vector<Look> a = arm(20, 20, 0, 0), far = a;
    far.back().at += 1e6;
    expect(armdepth::atEnd(far, m).held < 0.8 * armdepth::atEnd(a, m).held, "what lies far off says less");
    // a look without words of its own says nothing, wherever it stands
    std::vector<Look> dead = a;
    dead.insert(dead.begin() + 5, Look{4.5 * kApart, 0, 0});
    expect(armdepth::atEnd(dead, m).held == armdepth::atEnd(a, m).held, "a look without words of its own is passed over");
    expect(armdepth::atEnd({}, m).unit == 0 && armdepth::atEnd({{0, 0, 0}}, m).unit == 0, "no look: nothing is said");
    // the two ends of one arm
    const Depth d = armdepth::atEnd(a, m), same = armdepth::either(d, d), apart = armdepth::either(d, Depth{3 * d.held, d.unit});
    expect(std::fabs(same.held - d.held) < 1e-6 * d.held, "both ends say the same: no template counts twice");
    expect(apart.held < 0.1 * d.held, "the ends differ: hardly anything is said");
    expect(armdepth::either(d, Depth{}).held == d.held, "one end silent: the other speaks");
}

}  // namespace

int main() {
    whatIsLearned();
    whatIsSaid();
    std::printf("test_arm_depth: %d checks, %d failed\n", checks, failed);
    return failed != 0;
}
