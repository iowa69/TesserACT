// One copy or several: the exact counting limit, the measured spread, and error rates from 0.3x to 200x.
#include <cmath>
#include <cstdio>
#include <random>
#include <string>

#include "steady_draws.h"
#include "copy_test.h"
#include "test_env.h"

using namespace ts::copytest;
namespace {
int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL: %s\n", what.c_str()); }
}
std::mt19937 rng(3);
uint32_t poisson(double m) { return m > 0 ? static_cast<uint32_t>(draws::poisson_distribution<int>(m)(rng)) : 0; }
double rate(double shape) { return shape > 0 ? draws::gamma_distribution<double>(shape, 1 / shape)(rng) : 1; }
// Fragments that start on `bases`; the local rate is redrawn every kilobase (shape 0: constant).
std::vector<uint32_t> track(double bases, double depth, double shape) {
    std::vector<uint32_t> t;
    double r = 1;
    for (int at = 0; at + kTile <= bases; at += kTile) {
        if (at % 1000 == 0) r = rate(shape);
        t.push_back(poisson(r * depth * kTile / 300));
    }
    return t;
}
double total(const std::vector<uint32_t>& t) { double s = 0; for (uint32_t c : t) s += c; return s; }
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    Spread none, flat;
    flat.variance = {0};
    expect(mayBeSeveralCopies(300, 1000, 300, 1000, none) && !mayBeSeveralCopies(300, 1000, 300, 1000, flat), "no measured spread, no decision");
    expect(mayBeSeveralCopies(0, 1000, 0, 1000, flat) && mayBeSeveralCopies(5, 0, 5, 10, flat), "no reads, no decision");
    for (const auto& v : {std::pair<double, double>{30, 30}, {300, 300}, {3000, 3000}, {20, 40}, {6000, 3000}, {330, 250}, {60, 60}}) {
        const double n = v.first + v.second, p = std::sqrt(2.0) / (1 + std::sqrt(2.0));
        double cdf = 0;
        for (double i = 0; i <= v.first; ++i)
            cdf += std::exp(std::lgamma(n + 1) - std::lgamma(i + 1) - std::lgamma(n - i + 1) + i * std::log(p) + (n - i) * std::log(1 - p));
        expect(mayBeSeveralCopies(v.first, 1000, v.second, 1000, flat) == (cdf > 1.0 / 101), "without spread: the exact binomial limit at " + std::to_string(v.first));
    }
    Spread wide;
    wide.variance = {0.4, 0.1};
    expect(wide.at(100, 9000) == 0.4 * 2.5 && wide.at(300, 9000) == 0.4 && wide.at(9000, 600) == 0.1 && wide.at(1e6, 1e6) == 0.1,
           "the shorter stretch sets the spread");
    wide.variance = {0.1, 0.4, 0.2};
    expect(wide.at(300, 1000) == 0.4 && wide.at(300, 300) == 0.1 && wide.at(1000, 5000) == 0.2, "a drift between the two lengths counts");
    expect(!measure({{5, 5, 5, 5}}).usable() && !measure({}).usable(), "a few tiles measure nothing");
    {
        std::vector<std::vector<uint32_t>> t;
        for (int i = 0; i < 40; ++i) t.push_back(track(100000, 60, 8));
        const Spread s = measure(t);
        // blocks of 1000 bases that match the redrawn rate: E[(A-B)^2] / E[AB] = 2 / 8
        expect(s.variance.size() > 4 && s.variance[2] > 0.22 && s.variance[2] < 0.36, "the spread is recovered with the counting part removed");
        for (int i = 0; i < 40; ++i) t[static_cast<size_t>(i)] = track(100000, 60, 0);
        expect(measure(t).variance[2] < 0.01, "an even library has almost none");
    }

    std::printf("shape  chain   depth   two copies passed   one copy recognised   (of 1000)\n");
    for (const double shape : {0.0, 20.0, 8.0})
        for (const double depth : {0.3, 1.0, 10.0, 50.0, 100.0, 200.0}) {
            // the library: a 2 Mb replicon at 60x next to one at the level tested
            std::vector<std::vector<uint32_t>> t;
            for (int i = 0; i < 20; ++i) t.push_back(track(100000, 60, shape));
            t.push_back(track(100000, depth, shape));
            const Spread s = measure(t);
            for (const double bases : {2000.0, 5000.0, 20000.0}) {
                int passed = 0, known = 0;
                for (int i = 0; i < 1000; ++i) {
                    const double n = total(track(20000, depth, shape));
                    passed += !mayBeSeveralCopies(total(track(bases, 2 * depth, shape)), bases, n, 20000, s);
                    known += !mayBeSeveralCopies(total(track(bases, depth, shape)), bases, n, 20000, s);
                }
                std::printf("%5.0f %6.0f %7.1f %19d %21d\n", shape, bases, depth, passed, known);
                expect(passed <= 10, "at most one two-copy chain in a hundred passes");
                if (shape == 0 && depth >= 10 && bases >= 5000) expect(known >= 900, "in an even library one copy is recognised from 10x");
                if (depth < 1) expect(known <= 150, "at 0.3x one copy is rarely recognised");
            }
        }
    {
        // a repeat of two copies that forms one sequence with the single-copy stretch behind it
        for (const double shape : {0.0, 20.0, 8.0}) for (const double depth : {0.3, 1.0, 10.0, 30.0, 100.0}) {
            std::vector<std::vector<uint32_t>> t;
            for (int i = 0; i < 20; ++i) t.push_back(track(100000, 60, shape));
            const Spread s = measure(t);
            for (const double bases : {1500.0, 3000.0}) {
                int found = 0, wrongly = 0;
                for (int i = 0; i < 500; ++i) {
                    std::vector<uint32_t> two = track(bases, 2 * depth, shape), tail = track(30000, depth, shape);
                    two.insert(two.end(), tail.begin(), tail.end());
                    found += beginsWithRepeat(two, 2, s);
                    wrongly += beginsWithRepeat(track(30000, depth, shape), 2, s);
                }
                std::printf("shape %2.0f, %4.0f bp repeat at the end, %5.1fx: seen %d, false alarm %d (of 500)\n", shape, bases, depth, found, wrongly);
                expect(wrongly <= 100, "a plain end is seldom taken for a repeat");
                if (shape == 0 && depth >= 30 && bases >= 3000) expect(found >= 450, "in an even library a repeat of 3 kb is seen");
            }
        }
        expect(!beginsWithRepeat({}, 2, flat) && !beginsWithRepeat({9, 9, 9}, 2, flat) && !beginsWithRepeat({9, 9, 9, 1, 1, 1, 1}, 0, none), "nothing to compare, no alarm");
        std::vector<double> pdf(601, 0.0);
        pdf[200] = pdf[600] = 0.5;
        expect(roomForFragments(150, pdf) == 0 && roomForFragments(400, pdf) == 100 && roomForFragments(1000, pdf) == 600, "room for whole fragments");
    }
    std::printf("copy test: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
