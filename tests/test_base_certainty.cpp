// TESSERACT_BASE_CERTAINTY: src/base_certainty.{h,cpp}.
//  1. judge() against an enumeration written another way; order, mates and duplicates.
//  2. decide(): N, list, leave; one good read is enough, thin or faint evidence is only listed, two real bases stay.
//  3. learnShare() and learnStrands() against drawn truth; without data they give the prior.
//  4. locate() and applyMask(): cut, trimmed, turned and rotated texts; three uncertain bases do not cut a contig;
//     a repeat copy in another piece, lower case, the ends of a sequence.
//  5. run() on simulated genomes at 0.3x to 100x: planted wrong bases, a strand that fails with weak calls,
//     repeats, gaps; threads, audit mode, unreadable input; the pairs held in memory.
//  6. HeldPairs: what is held and what is not. WordPlaces against a plain search.
#include <unistd.h>
#include <zlib.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "steady_draws.h"
#include "base_certainty.h"
#include "memory_plan.h"
#include "emit_post.h"
#include "p2_ends.h"
#include "test_env.h"
#include "word_places.h"

using namespace ts;
using namespace ts::certainty;

static int checks = 0, failures = 0;
static void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("FAIL %s\n", what.c_str()); }
}

static Observation call(uint32_t f, int b, int q, int s) {
    Observation o;
    o.fragment = f; o.base = static_cast<uint8_t>(b); o.quality = static_cast<uint8_t>(q); o.strand = static_cast<uint8_t>(s);
    return o;
}

// P(calls | true base t), summed state by state, molecule by molecule.
static double enumerate(const std::vector<Observation>& calls, const Calibration& c, int t) {
    const double level[3] = {0.25, 0.5, 0.8}, own[4] = {0.05, 0.2, 0.5, 0.8};
    std::set<uint32_t> names;
    bool weak[2] = {false, false};
    for (const auto& o : calls) { names.insert(o.fragment); if (c.weak(o.quality)) weak[o.strand] = true; }
    auto molecule = [&](uint32_t f, int m, int kind, int d, int x, double l) {   // calls of f given its base m
        double p = 1;
        for (const auto& o : calls) if (o.fragment == f) {
            const double e = std::min(0.75, c.error[o.quality]), normal = o.base == m ? 1 - e : e / 3;
            const bool hit = kind > 0 && o.strand == d && (kind == 2 || c.weak(o.quality));
            p *= hit ? l * (o.base == x ? 1 : 0) + (1 - l) * normal : normal;
        }
        return p;
    };
    auto fragment = [&](uint32_t f, int truth, int kind, int d, int x, double l) {
        double p = 0;
        for (int m = 0; m < 4; ++m) p += (m == truth ? 1 - c.molecule : c.molecule / 3) * molecule(f, m, kind, d, x, l);
        return p;
    };
    auto all = [&](int kind, int d, int x, double l) { double p = 1; for (uint32_t f : names) p *= fragment(f, t, kind, d, x, l); return p; };
    double sum = 0, rest = 1 - c.second;
    for (int d = 0; d < 2; ++d) {
        const double w = weak[d] ? c.weakSite : 0;
        rest -= w + c.strandSite;
        for (int x = 0; x < 4; ++x) for (int l = 0; l < 3; ++l) if (x != t)
            sum += w / 3 * c.level[static_cast<size_t>(l)] * all(1, d, x, level[l]) + c.strandSite / 9 * all(2, d, x, level[l]);
    }
    for (int y = 0; y < 4; ++y) for (int l = 0; l < 4; ++l) if (y != t) {
        double p = 1;
        for (uint32_t f : names) p *= own[l] * fragment(f, t, 0, 0, 0, 0) + (1 - own[l]) * fragment(f, y, 0, 0, 0, 0);
        sum += c.second / 12 * p;
    }
    return sum + rest * all(0, 0, 0, 0);
}

static void testJudge() {
    std::mt19937 g(1);
    for (int round = 0; round < 300; ++round) {
        Calibration c;
        c.molecule = 1e-3; c.strandSite = 1e-3; c.weakSite = 0.05; c.second = 1e-3;
        c.level = {{0.2, 0.5, 0.3}};
        std::vector<Observation> calls;
        const int n = 1 + static_cast<int>(g() % 7);
        const int q[4] = {12, 20, 30, 37};
        for (int i = 0; i < n; ++i) {
            const bool fourth = g() & 1;
            const auto third = q[g() % 4];
            const int second = g() % 3 ? 2 : static_cast<int>(g() % 4);
            calls.push_back(call(g() % 5, second, third, fourth));
        }
        const Evidence e = judge(calls, c);
        double sum = 0, truth = 0, p[4];
        for (int t = 0; t < 4; ++t) { p[t] = enumerate(calls, c, t); truth += p[t]; sum += e.of(static_cast<size_t>(t)); }
        bool same = true;
        for (int t = 0; t < 4; ++t) same &= std::abs(e.of(static_cast<size_t>(t)) / sum - p[t] / truth) < 1e-9;
        expect(same, "judge = enumeration, round " + std::to_string(round));
        draws::shuffle(calls.begin(), calls.end(), g);
        const Evidence f = judge(calls, c);
        expect(std::abs(oddsAgainst(e, 2) / oddsAgainst(f, 2) - 1) < 1e-9, "order of the calls");
    }
    Calibration c;
    c.molecule = 1e-3;
    const double mates = oddsAgainst(judge({call(1, 0, 37, 0), call(1, 0, 37, 1)}, c), 2);
    const double two = oddsAgainst(judge({call(1, 0, 37, 0), call(2, 0, 37, 1)}, c), 2);
    std::printf("  odds of two calls against the text: mates %.3g, two molecules %.3g\n", mates, two);
    expect(mates < 4000 && two > 10 * mates, "two mates are one molecule");
    expect(judge({call(1, 0, 37, 0), call(1, 0, 37, 1)}, c).fragments == 1, "one molecule counted");
    expect(judge({}, c).fragments == 0 && oddsAgainst(judge({}, c), 1) == 1.0, "no calls, no evidence");
    std::vector<Observation> many;
    for (uint32_t i = 0; i < 3000; ++i) many.push_back(call(i, i % 2 ? 1 : 3, 37, i / 2 % 2));
    expect(std::isfinite(oddsAgainst(judge(many, c), 1)) && bothReal(judge(many, c)), "3000 calls stay finite");
}

// judge() as it was before the calls were worked out once for each quality, letter and strand: Judge gives the same to the last bit.
static Evidence callByCall(std::vector<Observation> calls, const Calibration& c) {
    // States: true base t x hidden state h. h = 0: none; 1..18: strand d (2) x shown base (3 others) x
    // strength (3), weak calls only; 19..36: the same for all calls; 37..48: second base (3 others) x share
    // of the own copy (4).
    // 49..51: no event, and the foreign reads show another base (3 others) than this copy has.
    constexpr double kMostError = 0.75, kLevel[3] = {0.25, 0.5, 0.8}, kOwn[4] = {0.05, 0.2, 0.5, 0.8};
    constexpr size_t kHidden = 1 + 18 + 18 + 12 + 3, kTwo = 37, kStrange = 49;
    Evidence out;
    ::steady::sort(calls.begin(), calls.end(), [](const Observation& a, const Observation& b) { return a.fragment < b.fragment; });
    std::array<double, 4 * kHidden> w;
    bool hasWeak[2] = {false, false}, strangers = false;
    for (const Observation& o : calls) { if (c.weak(o.quality)) hasWeak[o.strand & 1] = true; strangers |= o.foreign > 0; }
    const double apart = strangers ? c.divergence : 0;
    const double weakSite[2] = {hasWeak[0] ? c.weakSite : 0, hasWeak[1] ? c.weakSite : 0};
    const double none = std::max(0.0, 1.0 - weakSite[0] - weakSite[1] - 2 * c.strandSite - c.second);
    for (size_t t = 0; t < 4; ++t) {
        w[t * kHidden] = none * (1.0 - apart);
        for (size_t h = 0; h < 3; ++h) w[t * kHidden + kStrange + h] = none * apart / 3.0;
        for (size_t h = 0; h < 18; ++h) {
            w[t * kHidden + 1 + h] = weakSite[h / 9] / 3.0 * c.level[h % 3];
            w[t * kHidden + 19 + h] = c.strandSite / 9.0;
        }
        for (size_t h = 0; h < 12; ++h) w[t * kHidden + kTwo + h] = c.second / 12.0;
    }
    // Where all reads are foreign, the text is theirs as well: then the letter they show is its letter, not that of another copy.
    std::array<double, 4> allForeign;         // by the letter they show; the share of the states 49..51 in which no read is an own one
    allForeign.fill(none * apart / 3.0);
    auto finish = [&](const double* seen) {   // a molecule of base t may carry a copying error
        std::array<double, 4> v;
        const double all = seen[0] + seen[1] + seen[2] + seen[3];
        for (size_t t = 0; t < 4; ++t) v[t] = (1.0 - c.molecule) * seen[t] + c.molecule / 3.0 * (all - seen[t]);
        return v;
    };
    for (size_t i = 0; i < calls.size();) {
        size_t j = i;
        // like[m]: the calls given the molecule's base m; odd[k][d][x][l][m]: the same when the weak (k = 0) or
        // all (k = 1) calls of strand d show x.
        double like[4] = {1, 1, 1, 1};
        double odd[2][2][4][3][4];
        double strange = 0;                   // the molecule is foreign
        for (auto& k : odd) for (auto& a : k) for (auto& b : a) for (auto& l : b) for (double& m : l) m = 1;
        for (; j < calls.size() && calls[j].fragment == calls[i].fragment; ++j) {
            const Observation& o = calls[j];
            const double e = std::min(kMostError, c.error[std::min<size_t>(o.quality, kMaxQuality)]);
            const bool weak = c.weak(o.quality);
            strange = std::max(strange, foreignOf(o.foreign));
            for (size_t m = 0; m < 4; ++m) {
                const double p = m == o.base ? 1.0 - e : e / 3.0;
                like[m] *= p;
                for (size_t k = 0; k < 2; ++k) for (size_t d = 0; d < 2; ++d) for (size_t x = 0; x < 4; ++x) for (size_t l = 0; l < 3; ++l)
                    odd[k][d][x][l][m] *= d == o.strand && (weak || k == 1) ? kLevel[l] * (x == o.base) + (1.0 - kLevel[l]) * p : p;
            }
        }
        i = j;
        ++out.fragments;
        const auto plain = finish(like);
        std::array<double, 4> strand[2][2][4][3];
        for (size_t k = 0; k < 2; ++k) for (size_t d = 0; d < 2; ++d) for (size_t x = 0; x < 4; ++x) for (size_t l = 0; l < 3; ++l)
            strand[k][d][x][l] = finish(odd[k][d][x][l]);
        double top = 0;
        for (size_t t = 0; t < 4; ++t) {
            double* s = &w[t * kHidden];
            s[0] *= plain[t];
            for (size_t k = 0; k < 3; ++k) {
                const size_t other = (t + 1 + k) & 3;
                for (size_t l = 0; l < 3; ++l) {
                    for (size_t d = 0; d < 2; ++d) {
                        s[1 + 9 * d + 3 * k + l] *= strand[0][d][other][l][t];
                        s[19 + 9 * d + 3 * k + l] *= strand[1][d][other][l][t];
                    }
                }
                for (size_t l = 0; l < 4; ++l) s[kTwo + 4 * k + l] *= kOwn[l] * plain[t] + (1.0 - kOwn[l]) * plain[other];
                s[kStrange + k] *= (1.0 - strange) * plain[t] + strange * plain[other];
            }
            for (size_t h = 0; h < kHidden; ++h) top = std::max(top, s[h]);
            allForeign[t] *= strange * plain[t];
        }
        if (top <= 0) return Evidence();
        for (double& x : w) x /= top;
        for (double& x : allForeign) x /= top;
    }
    for (size_t t = 0; t < 4; ++t) {
        for (size_t k = 0; k < 3; ++k) { double& x = w[t * kHidden + kStrange + k]; x = std::max(0.0, x - allForeign[(t + 1 + k) & 3]); }
        out.one[t] = 3 * allForeign[t];
        out.two[t] = 0;
        for (size_t h = 0; h < kHidden; ++h) (h >= kTwo && h < kStrange ? out.two : out.one)[t] += w[t * kHidden + h];
    }
    out.real = {{0, 0, 0, 0}};
    for (size_t t = 0; t < 4; ++t) {
        out.real[t] += out.of(t);
        for (size_t k = 0; k < 3; ++k) {
            double& other = out.real[(t + 1 + k) & 3];
            other += w[t * kHidden + kStrange + k];
            for (size_t l = 0; l < 4; ++l) other += w[t * kHidden + kTwo + 4 * k + l];
        }
    }
    return out;
}

static void testSame() {
    std::mt19937 g(11);
    const auto same = [](const Evidence& a, const Evidence& b) { return a.one == b.one && a.two == b.two && a.real == b.real && a.fragments == b.fragments; };
    size_t differ = 0;
    for (int round = 0; round < 40; ++round) {
        Calibration c;
        for (double& e : c.error) e = std::min(1.0, e * (0.5 + draws::below(g, 1000) / 700.0));
        c.molecule = 1e-6 * (1 + draws::below(g, 100)); c.strandSite = 1e-6 * (1 + draws::below(g, 500)); c.second = 1e-5 * (1 + draws::below(g, 500));
        c.weakSite = 1e-3 * (1 + draws::below(g, 50)); c.level = {{0.2, 0.3, 0.5}}; c.divergence = round % 3 ? 0.001 * (1 + draws::below(g, 100)) : 0;
        const certainty::Judge judged(c);
        for (int column = 0; column < 400; ++column) {
            std::vector<Observation> calls;
            const int n = static_cast<int>(draws::below(g, column % 10 ? 9 : 120)), molecules = 1 + static_cast<int>(draws::below(g, static_cast<unsigned>(n + 1)));
            for (int i = 0; i < n; ++i) {
                calls.push_back(call(draws::below(g, static_cast<unsigned>(molecules)), draws::below(g, 5) ? 1 : static_cast<int>(draws::below(g, 4)), static_cast<int>(draws::below(g, round % 2 ? 42 : 94)), static_cast<int>(draws::below(g, 2))));
                calls.back().foreign = c.divergence > 0 ? draws::below(g, 128) : 0;
            }
            const Evidence one = callByCall(calls, c);
            differ += !same(one, judged(calls.data(), calls.data() + calls.size()));
        }
        const certainty::Judge other(Calibration{});       // columns of a few calls that come again and again, two judges in turn
        for (int column = 0; column < 4000; ++column) {
            constexpr int kQuality[4] = {11, 37, 70, 93}, kForeign[5] = {0, 2, 3, 126, 127};
            std::vector<Observation> calls;
            for (int i = 0, n = static_cast<int>(draws::below(g, 6)); i < n; ++i) {
                calls.push_back(call(draws::below(g, 10), draws::below(g, 2), kQuality[draws::below(g, 4)], draws::below(g, 2)));
                calls.back().foreign = c.divergence > 0 ? kForeign[draws::below(g, 5)] : 0;
            }
            std::vector<Observation> again = calls;
            differ += !same(callByCall(calls, c), judged(calls.data(), calls.data() + calls.size())) + !same(callByCall(again, Calibration{}), other(again.data(), again.data() + again.size()));
        }
    }
    expect(differ == 0, "every column is judged as call by call: " + std::to_string(differ) + " differ");
    // What a letter is worth, against the logarithm asked for every letter.
    std::vector<uint8_t> worth;
    for (int round = 0; round < 400; ++round) {
        Calibration c;
        c.window = 1 << round % 6;
        Read r;
        const int n = 1 + static_cast<int>(draws::below(g, 300)), most = round % 2 ? 42 : 94;
        for (int i = 0; i < n; ++i) { r.seq += 'A'; r.qual += static_cast<char>(33 + draws::below(g, static_cast<unsigned>(most))); }
        worths(r, c, worth);
        double sum = 0;
        int beside = 0;
        const auto claimed = [&](int i) { return std::pow(10.0, -(r.qual[static_cast<size_t>(i)] - 33) / 10.0); };
        for (int i = 0; i < std::min(n, c.window); ++i) { sum += claimed(i); ++beside; }
        for (int i = 0; i < n; ++i) {
            if (i + c.window < n) { sum += claimed(i + c.window); ++beside; }
            if (i - c.window - 1 >= 0) { sum -= claimed(i - c.window - 1); --beside; }
            const double mean = beside > 1 ? std::max(1e-9, sum - claimed(i)) / (beside - 1) : claimed(i);
            differ += worth[static_cast<size_t>(i)] != std::max(0, std::min(kMaxQuality, r.qual[static_cast<size_t>(i)] - 33 + static_cast<int>(std::lround(-10.0 * std::log10(mean)))));
        }
    }
    expect(differ == 0, "every letter is worth what its neighbours say: " + std::to_string(differ) + " differ");
}

static void testDecide() {
    const Calibration c;
    auto action = [&](const std::vector<Observation>& calls, int written, double share) { return decide(judge(calls, c), written, share).action; };
    expect(action({call(1, 1, 37, 0)}, 1, 0.08) == Action::Keep, "one good read supports a base");
    expect(action({call(1, 1, 14, 0)}, 1, 0.08) == Action::Keep, "one weak read that agrees: as today");
    const std::vector<Observation> against = {call(1, 0, 37, 0), call(2, 0, 37, 1), call(3, 0, 37, 0), call(4, 0, 37, 1)};
    const Decision d = decide(judge(against, c), 1, 0.05);
    expect(d.action == Action::Mask && d.best == 0 && d.wrong > 0.99, "four good reads of both strands against the text: N, the table names the other base");
    expect(action({call(1, 0, 14, 0), call(2, 0, 14, 0), call(3, 0, 14, 0)}, 1, 0.05) == Action::Mask, "three weak reads of one strand against: N");
    expect(action({call(1, 0, 37, 0), call(2, 1, 37, 1)}, 1, 0.05) == Action::Doubt, "one good read each way: listed, not N");
    expect(action({call(1, 0, 37, 0)}, 1, 0.5) == Action::Doubt && action({call(1, 0, 37, 0), call(1, 0, 37, 1), call(2, 0, 37, 1)}, 1, 0.5) == Action::Doubt, "two molecules are too few for an N");
    // Two mates that disagree are one molecule, and the answer is the same on the other strand.
    for (int flip = 0; flip < 2; ++flip) {
        auto at = [&](int base) { return flip ? 3 - base : base; };
        const Decision tie = decide(judge({call(1, at(0), 37, 0), call(1, at(0), 37, 1), call(2, at(0), 37, 0), call(2, at(2), 37, 1)}, c), at(2), 0.5);
        expect(tie.action == Action::Doubt, "a molecule and a tie: no N");
        const Decision three = decide(judge({call(1, at(0), 37, 0), call(2, at(0), 37, 1), call(3, at(0), 37, 0), call(3, at(2), 37, 1)}, c), at(2), 0.5);
        expect(three.action == Action::Mask && three.best == at(0), "two molecules and a tie: N on either strand");
    }
    const Evidence faint = judge({call(1, 0, 37, 0), call(2, 1, 37, 1), call(3, 0, 14, 0)}, c);
    double low = 0.9;
    expect(decide(faint, 1, low).action == Action::Mask, "two against one, most such columns wrong: N");
    while (decide(faint, 1, low).wrong >= kMaskFrom) low /= 1.1;
    expect(decide(faint, 1, low).action == Action::Doubt && decide(faint, 1, low * 1.2).action == Action::Mask, "the probability where N begins");
    // The failure measured: weak calls of one strand outvote good ones of the other.
    std::vector<Observation> pack = {call(1, 0, 38, 1), call(2, 0, 38, 1), call(3, 0, 38, 1)};
    for (uint32_t i = 4; i < 9; ++i) pack.push_back(call(i, 1, 14, 0));
    expect(action(pack, 1, 0.05) == Action::Mask && action(pack, 1, 0.5) == Action::Mask, "a pack of weak calls does not hold the text: N");
    Calibration alone = c;
    alone.weakSite = 0;
    expect(oddsAgainst(judge(pack, c), 1) > 10 * oddsAgainst(judge(pack, alone), 1), "... because they fail together");
    expect(action(pack, 0, 0.05) == Action::Keep, "the good calls hold their base");
    std::vector<Observation> copies;
    for (uint32_t i = 0; i < 40; ++i) copies.push_back(call(i, i % 2 ? 1 : 0, 37, i / 2 % 2));
    expect(action(copies, 1, 0.5) == Action::Mixed && action(copies, 0, 0.5) == Action::Mixed, "two real bases: not ours to decide");
    copies.clear();
    for (uint32_t i = 0; i < 60; ++i) copies.push_back(call(i, i % 20 ? 0 : 1, 37, i / 2 % 2));
    expect(action(copies, 1, 0.5) == Action::Mixed, "a copy with one molecule in twenty is real too");
    for (int w = 0; w < 4; ++w) expect(decide(Evidence(), w, 0.005).action == Action::Keep, "nothing known, small share: keep");
    expect(decide(judge(against, c), -1, 0.05).action == Action::Keep, "a gap is not judged");
}

static void testLearning() {
    std::mt19937 g(2);
    draws::normal_distribution<double> noise(0, 1);
    for (const double share : {0.02, 0.1, 0.4}) {
        // log odds of two normal groups 2m apart, unit m: log ratio = 2 m z
        std::vector<double> odds;
        double wrong = 0, expected = 0, sure = 0, sureWrong = 0;
        std::vector<char> truth;
        for (int i = 0; i < 6000; ++i) {
            const bool w = draws::uniform_real_distribution<double>(0, 1)(g) < share;
            truth.push_back(w);
            wrong += w;
            odds.push_back(std::exp(2 * 1.5 * (noise(g) + (w ? 1.5 : -1.5))));
        }
        const double s = learnShare(odds);
        for (size_t i = 0; i < odds.size(); ++i) {
            const double p = s * odds[i] / (1 - s + s * odds[i]);
            expected += p;
            if (p > 0.9) { sure += p; sureWrong += truth[i]; }
        }
        expect(std::abs(s / share - 1) < 0.25, "share of wrong bases learned, " + std::to_string(share));
        expect(std::abs(expected - wrong) < 0.15 * wrong + 10 && std::abs(sure - sureWrong) < 0.15 * sure + 8, "probabilities are honest");
    }
    expect(std::abs(learnShare({}) - 1.0 / 101) < 1e-12, "no contested column: break-even share");
    expect(learnShare(std::vector<double>(500, 0.02)) < 0.001, "nothing speaks against the text: small share");

    for (const double rate : {0.0, 0.03}) {
        std::vector<KnownStrand> known;
        std::vector<Observation> calls;
        calls.reserve(5 * 40000);
        draws::uniform_real_distribution<double> u(0, 1);
        Calibration c;
        for (int i = 0; i < 40000; ++i) {
            KnownStrand k;
            k.truth = static_cast<uint8_t>(g() % 4);
            k.good = 8;
            const bool event = u(g) < rate;
            for (int j = 0; j < 5; ++j) {
                const int q = g() % 2 ? 15 : 37;
                int b = u(g) < c.error[static_cast<size_t>(q)] ? static_cast<int>((k.truth + 1 + g() % 3) % 4) : k.truth;
                if (event && q == 15 && u(g) < 0.8) b = (k.truth + 1) % 4;
                calls.push_back(call(static_cast<uint32_t>(j), b, q, 0));
            }
            k.to = calls.data() + calls.size();
            k.from = k.to - 5;
            known.push_back(k);
        }
        learnStrands(known, c);
        expect(rate > 0 ? std::abs(c.weakSite / rate - 1) < 0.3 : c.weakSite < 2e-3, "strand failures learned, rate " + std::to_string(rate) + " got " + std::to_string(c.weakSite));
        expect(c.strandSite < 5e-5, "good calls did not fail");
        if (rate > 0) expect(c.level[2] > 0.5, "strength learned");
    }
    Calibration c;
    learnStrands({}, c);
    expect(c.weakSite == Calibration().weakSite && c.strandSite == Calibration().strandSite, "no known strand: priors");
    expect(shrink(0, 0, 0.2, 5) == 0.2 && std::abs(shrink(10, 95, 0.2, 5) - 0.11) < 1e-12, "shrink");
    // One column where every call of a strand shows another base is one event, however deep it is.
    for (const int q : {12, 37}) {
        double rate[2] = {0, 0};
        for (int deep = 0; deep < 2; ++deep) {
            std::vector<KnownStrand> known(2001);
            std::vector<Observation> calls;
            calls.reserve(2000 + 20 * known.size());
            for (size_t i = 0; i < known.size(); ++i) {
                known[i].good = 30;
                known[i].from = calls.data() + calls.size();
                for (uint32_t f = 0; f < (i ? 20u : deep ? 2000u : 40u); ++f) calls.push_back(call(f, i ? 0 : 2, i ? 37 : q, 0));
                known[i].to = calls.data() + calls.size();
            }
            Calibration d;
            learnStrands(known, d);
            rate[deep] = d.weakSite + d.strandSite;
            expect(std::isfinite(rate[deep]) && std::isfinite(d.level[0] + d.level[1] + d.level[2]), "a deep column leaves the rates finite, Q" + std::to_string(q));
        }
        expect(std::abs(rate[1] / rate[0] - 1) < 0.02, "2000 calls teach what 40 teach, Q" + std::to_string(q) + ": " + std::to_string(rate[0]) + " " + std::to_string(rate[1]));
    }
}

static std::string randomSequence(std::mt19937& g, size_t n) { std::string s; while (s.size() < n) s += "ACGT"[g() % 4]; return s; }
static std::string turn(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c;
    return r;
}
static char other(char c) { return c == 'A' ? 'G' : c == 'C' ? 'T' : c == 'G' ? 'C' : 'A'; }

static void testMask() {
    std::mt19937 g(3);
    const std::string left = randomSequence(g, 700), right = randomSequence(g, 500);
    const std::vector<std::string> records = {left + std::string(40, 'N') + right};
    std::vector<Site> sites;
    for (size_t p : {size_t(5), size_t(300), size_t(301), size_t(800)}) {
        Site s; s.position = p; s.action = Action::Mask; s.written = records[0][p]; s.best = 'A'; s.wrong = 0.3;
        sites.push_back(s);
    }
    Site doubt; doubt.position = 1000; doubt.action = Action::Doubt; doubt.written = records[0][1000]; doubt.best = 'A'; sites.push_back(doubt);
    Site unseen; unseen.position = 1010; unseen.action = Action::Unseen; unseen.written = records[0][1010]; sites.push_back(unseen);
    Site mixed; mixed.position = 1100; mixed.action = Action::Mixed; mixed.written = records[0][1100]; sites.push_back(mixed);
    std::vector<EmitPiece> pieces = splitAtGaps(records, {""}, {1.0});
    expect(pieces.size() == 2, "the gap still cuts, the uncertain bases do not");
    std::vector<std::string> rows;
    std::string a = pieces[0].seq, b = pieces[1].seq;
    expect(applyMask(a, "a", records, sites, 0, pieces[0].objBegin, &rows) == 3 && applyMask(b, "b", records, sites, 0, pieces[1].objBegin, &rows) == 1, "N in their own pieces");
    std::string want = left;
    for (size_t p : {5, 300, 301}) want[p] = 'N';
    expect(a == want && a.size() == left.size(), "three N, same length, nothing else touched");
    expect(b[800 - 740] == 'N' && std::count(b.begin(), b.end(), 'N') == 1, "coordinate behind the gap");
    expect(rows.size() == 6 && rows[4].find("\tdoubtful\t") != std::string::npos && rows[4].substr(0, 6) == "b\t260\t" && rows[5].substr(0, 13) == "b\t270\tunseen\t", "table rows: " + (rows.size() > 4 ? rows[4] : ""));
    const auto column = [&](const std::string& row, const std::string& name) {
        std::istringstream h(tableHeader()), r(row);
        std::string key, value;
        while (std::getline(h, key, '\t') && std::getline(r, value, '\t')) if (key == name) return value;
        return std::string();
    };
    expect(column(rows[1], "position") == "300" && column(rows[1], "written") == left.substr(300, 1) && column(rows[1], "most_probable") == "A", "the header says which base was written and which is the most probable: " + rows[1]);
    {   // sure() asks for the chance, not for the mark: what a step reads that rests on the text
        const auto site = [&](size_t p, Action action, double wrong, uint32_t reads) {
            Site s;
            s.position = p; s.action = action; s.written = s.best = records[0][p]; s.wrong = wrong;
            s.fragments = s.forWritten = s.forBest = reads;
            s.single = true;
            return s;
        };
        Site counted = site(20, Action::Mask, 0.001, 1);
        counted.single = false;
        const Site good = site(20, Action::Mask, 0.001, 1), edge = site(30, Action::Doubt, 0.01, 1), poor = site(40, Action::Mask, 0.02, 1), none = site(50, Action::Unseen, 0, 0);
        Site other = site(60, Action::Mask, 0.001, 1), held = site(70, Action::Mask, 0.001, 1), genome = site(80, Action::Mask, 0.001, 9), two = site(90, Action::Mask, 0.001, 9);
        other.best = other.written == 'A' ? 'C' : 'A';
        held.placeholder = true;
        genome.otherGenome = 'C';
        two.bothReal = true;
        expect(sure(good) && sure(edge) && !inDoubt(good) && !inDoubt(edge), "a marked letter that a read shows and that is wrong once in 100 at most is sure");
        expect(inDoubt(poor) && inDoubt(none) && inDoubt(other) && inDoubt(held) && inDoubt(genome) && inDoubt(two) && inDoubt(counted),
               "in doubt: wrong more often, seen by no read, another letter, unknown, of two copies or genomes, or marked for another reason");
        expect(!inDoubt(site(100, Action::Keep, 0, 9)) && !inDoubt(site(100, Action::Mixed, 0.5, 9)), "a letter without a mark is in no doubt");
        const std::vector<Site> marks{good, edge, poor, none, other, held};
        std::string text = left, file = left;
        size_t small = 0;
        expect(applyMask(text, "s", records, marks, 0, 0, nullptr, kForSteps) == 3, "for a step: N where a letter is in doubt");
        std::string stands = left;
        for (const size_t p : {40, 60, 70}) stands[p] = 'N';
        expect(text == stands, "for a step: a sure letter stands in capitals");
        // the solver of ends weighs the letters of one molecule itself
        const std::vector<std::pair<const char*, std::string>> asked{{"0", stands}, {"2", [&] { std::string t = stands; t[40] = left[40]; return t; }()}};
        for (const auto& [letters, want] : asked) {
            setenv("TESSERACT_SMALL_LETTERS", letters, 1);
            std::string ends = left;
            applyMask(ends, "s", records, marks, 0, 0, nullptr, kForEnds);
            expect(ends == want, std::string("for the ends: every letter that one molecule shows and none contradicts, where such letters are small; TESSERACT_SMALL_LETTERS=") + letters);
        }
        unsetenv("TESSERACT_SMALL_LETTERS");
        expect(borne(good) && borne(edge) && borne(poor) && !borne(none) && !borne(other) && !borne(held) && !borne(genome) && !borne(two), "one molecule shows it and none contradicts");
        applyMask(file, "s", records, marks, 0, 0, nullptr, 2, &small);
        expect(file[20] >= 'a' && small >= 4, "the file shows it small all the same");
    }
    std::string cut = left.substr(100);
    expect(applyMask(cut, "c", records, sites, 0, 100, nullptr) == 2 && cut[200] == 'N' && cut[201] == 'N', "trimmed at the front");
    std::string turned = turn(left);
    expect(applyMask(turned, "d", records, sites, 0, 0, nullptr) == 3 && turned[699 - 300] == 'N' && turned[699 - 301] == 'N', "turned");
    std::string rotated = left.substr(350) + left.substr(0, 350);
    expect(applyMask(rotated, "e", records, sites, 0, 0, nullptr) == 3 && rotated[650] == 'N' && rotated[355] == 'N', "rotated");
    std::string twice = left + left;
    expect(locate(twice, records[0], 300, 5000) == std::string::npos, "two places: none");
    std::string foreign = randomSequence(g, 700);
    expect(applyMask(foreign, "f", records, sites, 0, 0, nullptr) == 0 && foreign.find('N') == std::string::npos, "a text without the base stays");
    // A repeat in both pieces, the site in the second one: the first keeps its base, whichever way the pieces are cut.
    const std::string copy = randomSequence(g, 200), a3 = randomSequence(g, 500), a1 = randomSequence(g, 500) + copy + a3, b3 = randomSequence(g, 300), b1 = randomSequence(g, 400) + copy + b3;
    const std::vector<std::string> two = {a1 + std::string(50, 'N') + b1};
    Site s; s.position = a1.size() + 50 + 500; s.action = Action::Mask; s.written = two[0][s.position]; s.best = 'A'; s.wrong = 0.3;
    std::string pa = a1, pb = b1, turnedA = turn(a1), turnedB = turn(b1);
    rows.clear();
    expect(applyMask(pa, "a", two, {s}, 0, 0, &rows) == 0 && pa == a1 && applyMask(pb, "b", two, {s}, 0, a1.size() + 50, &rows) == 1 && pb[500] == 'N' && rows.size() == 1, "the copy in the other piece is not this base");
    expect(applyMask(turnedA, "a", two, {s}, 0, 0, nullptr) == 0 && applyMask(turnedB, "b", two, {s}, 0, a1.size() + 50, nullptr) == 0, "turned pieces: a word the record holds twice finds nothing");
    // Weak bases are written in lower case before the N.
    std::string lower = left;
    for (size_t p = 280; p < 295; ++p) lower[p] = static_cast<char>(lower[p] - 'A' + 'a');
    lower[300] = static_cast<char>(lower[300] - 'A' + 'a');
    rows.clear();
    want = lower;
    for (size_t p : {5, 300, 301}) want[p] = 'N';
    expect(applyMask(lower, "l", records, sites, 0, 0, &rows) == 3 && lower == want && rows.size() == 3, "lower case near an uncertain base changes nothing");
    // A piece never begins or ends with N; the table keeps the base.
    std::string end = left.substr(300, 200), tail = left.substr(100, 202);
    rows.clear();
    expect(applyMask(end, "x", records, sites, 0, 300, &rows) == 1 && end[0] == left[300] && end[1] == 'N' && rows.size() == 2 && rows[0].find("doubtful") != std::string::npos, "no N at the first base");
    expect(applyMask(tail, "y", records, sites, 0, 100, nullptr) == 1 && tail[200] == 'N' && tail[201] == left[301], "no N at the last base");
    std::string whole = records[0];
    expect(applyMask(whole, "s", records, sites, 0, 0, nullptr) == 4 && whole.size() == records[0].size(), "scaffold: same coordinates");
    // Lone letters (--meta): one read shows the letter and none contradicts it.
    {
        const std::vector<std::string> one = {randomSequence(g, 900)};
        auto site = [&](size_t at, uint32_t fragments, uint32_t forWritten, bool same) {
            Site x; x.position = at; x.action = Action::Mask; x.written = one[0][at]; x.best = same ? x.written : x.written == 'A' ? 'C' : 'A';
            x.wrong = 0.03; x.fragments = fragments; x.forWritten = forWritten; x.forBest = 1; return x; };
        const std::vector<Site> mixed = {site(0, 1, 1, true), site(100, 1, 1, true), site(200, 1, 0, false), site(300, 2, 1, true), site(400, 0, 0, false), site(401, 1, 1, true)};
        std::string off = one[0], on = one[0], back = turn(one[0]);
        std::vector<std::string> r1, r2;
        expect(applyMask(off, "o", one, mixed, 0, 0, &r1) == 5 && off[100] == 'N' && off[401] == 'N' && off[0] == one[0][0] && r1.size() == 6, "switch off: N as before");
        for (const std::string& r : r1) expect(r.find("lone") == std::string::npos, "switch off: no new word in the table");
        size_t lowered = 0;
        expect(applyMask(on, "m", one, mixed, 0, 0, &r2, 1, &lowered) == 3 && lowered == 3 && r2.size() == 6, "three N and three small letters");
        std::string want1 = one[0];
        for (size_t p : {200, 300, 400}) want1[p] = 'N';                    // another letter, two reads that differ, no read
        for (size_t p : {0, 100, 401}) want1[p] = static_cast<char>(want1[p] - 'A' + 'a');
        expect(on == want1 && r2[1].find("\tlone\t") != std::string::npos && r2[2].find("\tmasked\t") != std::string::npos, "each where it belongs");
        expect(applyMask(back, "t", one, mixed, 0, 0, nullptr, 1) == 3 && back[899 - 200] == 'N' && back[899 - 100] == turn(one[0])[899 - 100] - 'A' + 'a', "turned: the letter of its own strand");
        std::string all = one[0]; r2.clear(); lowered = 0;
        expect(applyMask(all, "a", one, mixed, 0, 0, &r2, 2, &lowered) == 0 && lowered == 6 && all.find('N') == std::string::npos, "asked for: no N at all");
        for (char& c : all) if (c >= 'a') c = static_cast<char>(c - 'a' + 'A');
        expect(all == one[0] && r2[2].find("\tguess\t") != std::string::npos && r2[1].find("\tlone\t") != std::string::npos, "the same letters, and the table says which are guesses");
        std::vector<Site> held = mixed; held[4].placeholder = true;
        std::string never = one[0];
        std::vector<std::string> heldRows;
        expect(applyMask(never, "p", one, held, 0, 0, &heldRows, 2) == 1 && never[400] == 'N', "a letter that only holds the place is never shown");
        expect(heldRows.size() == 6 && column(heldRows[4], "position") == "400" && column(heldRows[4], "written") == "N" && column(heldRows[3], "written") == one[0].substr(300, 1), "nor named in the table as the letter that was written: " + (heldRows.size() > 4 ? heldRows[4] : ""));
        // A letter of the second layer that one molecule shows (Site::oneMolecule): never N, small where single reads are written small, and the same row everywhere.
        std::vector<Site> plain = {site(0, 1, 1, true), site(500, 1, 1, true), site(501, 1, 1, true)};
        for (Site& x : plain) { x.action = Action::Doubt; x.best = 'N'; }
        std::vector<Site> marked = plain;
        for (Site& x : marked) x.oneMolecule = true;
        std::vector<std::string> plainRows, markedRows, smallRows;
        std::string without = one[0], with = one[0];
        expect(applyMask(without, "w", one, plain, 0, 0, &plainRows) == 0 && applyMask(with, "w", one, marked, 0, 0, &markedRows) == 0 && without == one[0] && with == one[0] && plainRows == markedRows && markedRows.size() == 3,
               "one molecule of the second layer, letters not small: a letter as any other, and the row as before");
        std::string wantSmall = one[0];
        for (size_t p : {0, 500, 501}) wantSmall[p] = static_cast<char>(wantSmall[p] - 'A' + 'a');
        for (const int small : {1, 2})
            for (const bool rows : {true, false}) {
                std::string low = one[0];
                size_t count = 0;
                smallRows.clear();
                expect(applyMask(low, "w", one, marked, 0, 0, rows ? &smallRows : nullptr, small, &count) == 0 && low == wantSmall && count == 3 && smallRows == (rows ? markedRows : std::vector<std::string>()),
                       "one molecule of the second layer, small letters: small, never N, the same row");
                std::string still = one[0];
                applyMask(still, "w", one, plain, 0, 0, nullptr, small);
                expect(still == (small == 2 ? wantSmall : one[0]), "a doubtful letter that the mark does not name: small only where every uncertain letter is");
            }
        std::string blank = one[0]; blank[100] = 'N';
        applyMask(blank, "b", one, mixed, 0, 0, nullptr, 1);
        expect(blank[100] == 'N', "an N that stands there already stays");
    }
    std::string kept = left;
    expect(applyMask(kept, "k", {}, {}, 0, 0, &rows) == 0 && kept == left, "nothing judged (mode 0 and 2): the text stays");
}

// The letters of a tip that the end's own reads do not vouch for are small in the text before it is judged (p2_ends.h). A letter that the reads correct
// there, as the first or last one of the contig, in the middle or at the inner edge, stays small, and the run is as long as ends.tsv and p2_edits.tsv say.
static void testSmallTips() {
    std::mt19937 g(29);
    const std::string genome = randomSequence(g, 900);
    const size_t from = 50, length = 800, left = 40, right = 45;             // the contig is a cut of the record, with a tip at both ends
    const auto lower = [](char c) { return c == 'N' ? c : static_cast<char>(c - 'A' + 'a'); };
    // 0 as assembled, 1 the contig was turned with its record and its sites, 2 the text alone is turned: there a letter is found by 31 letters on both sides
    for (const int way : {0, 1, 2}) {
        std::vector<std::string> records = {genome};
        std::vector<Site> sites;
        std::string text = genome.substr(from, length), want = text;
        size_t named = 0, open = 0;
        const auto add = [&](size_t at, char kind) {                         // c corrected, a agreed, n open
            if (way == 2 && (at < 31 || at + 31 >= length)) return;
            Site s; s.position = from + at; s.action = kind == 'a' ? Action::Keep : Action::Mask; s.written = genome[from + at]; s.best = kind == 'a' ? s.written : other(s.written);
            s.closed = kind == 'a'; s.replaced = s.contradicted = kind == 'c'; s.fragments = s.agree = s.forBest = 3; s.wrong = kind == 'a' ? 0.004 : 0.996;
            s.chance = {0.001f, 0.001f, 0.001f, 0.001f}; s.chance[static_cast<size_t>(baseCode(s.best))] = 0.996f;
            sites.push_back(s);
            want[at] = kind == 'n' ? 'N' : s.best;
            (kind == 'n' ? open : named) += 1; };
        for (const auto& [at, kind] : std::map<size_t, char>{{0, 'c'}, {10, 'c'}, {12, 'a'}, {15, 'n'}, {33, 'a'}, {35, 'c'}, {37, 'n'}, {39, 'c'}, {40, 'c'}, {400, 'c'}, {401, 'a'}, {402, 'n'},
                                                             {754, 'c'}, {755, 'c'}, {760, 'c'}, {762, 'n'}, {764, 'a'}, {785, 'c'}, {799, 'c'}}) add(at, kind);
        size_t a = left, b = length - right, begin = from;
        if (way) { text = turn(text); want = turn(want); a = right; b = length - left; }
        if (way == 1) {
            records[0] = turn(genome);
            begin = genome.size() - from - length;
            for (Site& s : sites) { certainty::turn(s); s.position = genome.size() - 1 - s.position; }
            std::reverse(sites.begin(), sites.end());
        }
        for (size_t p = 0; p < length; ++p) if (p < a || p >= b) { text[p] = lower(text[p]); want[p] = lower(want[p]); }
        const std::vector<std::string> edits{"t\ttips_lowercase\tlowercase_left\t0\t" + std::to_string(a) + "\t" + std::to_string(a), "t\ttips_lowercase\tlowercase_right\t" + std::to_string(b) + "\t800\t" + std::to_string(length - b),
                                             "t\tdropout_single\tone_read_bridge\t398\t410\t12", "other\ttips_lowercase\tlowercase_left\t0\t800\t800"};
        for (size_t p = 398; p < 410; ++p) text[p] = lower(text[p]);         // small letters of a bridge: a letter that is corrected there is no doubt any more
        std::vector<std::string> rows;
        expect(applyMask(text, "t", records, sites, 0, way == 2 ? 0 : begin, &rows) == open, "tips: N where the reads leave it open, way " + std::to_string(way));
        std::vector<std::string> texts{text};
        p2::keepTipsSmall(texts, {"t"}, edits);
        text = texts[0];
        for (size_t p = 398; p < 410; ++p) if (std::none_of(sites.begin(), sites.end(), [&](const Site& s) { return s.replaced && s.position == (way == 2 ? from + length - 1 - p : begin + p); })) want[p] = lower(want[p]);
        size_t capitals = 0, listed = 0;
        for (size_t p = 0; p < length; ++p) capitals += (p < a || p >= b) && text[p] >= 'A' && text[p] <= 'Z' && text[p] != 'N';
        for (const std::string& row : rows) listed += row.find("\tcorrected\t") != std::string::npos || row.find("\tagreed\t") != std::string::npos;
        expect(capitals == 0, "tips: a letter that is corrected inside one stays small, " + std::to_string(capitals) + " do not, way " + std::to_string(way));
        expect(text == want, "tips: the right letters, and capitals outside, way " + std::to_string(way));
        expect(listed == named, "tips: every such letter has its row, way " + std::to_string(way));
    }
}

// ---- simulated libraries ------------------------------------------------------------------------
struct Molecule { std::string seq; double depth; };
struct Weak { size_t molecule, position; int strand; char shown; };   // where one strand fails

static void simulate(std::mt19937& g, const std::vector<Molecule>& molecules, const std::vector<Weak>& weak, const std::string& f1, const std::string& f2) {
    gzFile a = gzopen(f1.c_str(), "wb1"), b = gzopen(f2.c_str(), "wb1");
    draws::uniform_real_distribution<double> u(0, 1);
    draws::normal_distribution<double> size(400, 50);
    int id = 0;
    for (size_t m = 0; m < molecules.size(); ++m) {
        const std::string& s = molecules[m].seq;
        const size_t pairs = static_cast<size_t>(molecules[m].depth * static_cast<double>(s.size()) / 300 + u(g));
        for (size_t i = 0; i < pairs; ++i) {
            const size_t len = static_cast<size_t>(std::max(160.0, size(g)));
            if (len >= s.size()) continue;
            const size_t at = g() % (s.size() - len);
            const bool flip = g() & 1;
            for (int mate = 0; mate < 2; ++mate) {
                const bool reverse = (mate == 1) != flip;
                const size_t from = reverse ? at + len - 150 : at;
                std::string seq = s.substr(from, 150), qual(150, 'F');   // Q37
                for (size_t j = 0; j < 150; ++j) {
                    if (u(g) < 0.06) qual[j] = '/';                      // Q14
                    for (const Weak& w : weak) if (w.molecule == m && w.position == from + j && w.strand == reverse && u(g) < 0.9) { qual[j] = '/'; seq[j] = w.shown; }
                    if (u(g) < (qual[j] == 'F' ? 2e-4 : 0.04)) seq[j] = other(seq[j]);
                }
                if (reverse) { seq = turn(seq); std::reverse(qual.begin(), qual.end()); }
                gzprintf(mate ? b : a, "@r%d/%d\n%s\n+\n%s\n", id, mate + 1, seq.c_str(), qual.c_str());
            }
            ++id;
        }
    }
    gzclose(a);
    gzclose(b);
}

// A copy that the text does not hold: its reads must not put N on the copy that is there, however many they are.
// Differences every 25 bases, and isolated ones where every read contradicts only once.
static void testForeign(const std::string& f1, const std::string& f2) {
    std::mt19937 g(5);
    struct Case { double own, deep; size_t apart, most; };
    const std::vector<Case> cases = {{10, 10, 25, 5}, {10, 40, 25, 5}, {10, 100, 25, 5}, {1.5, 41, 25, 1}, {10, 100, 300, 1}, {5, 100, 300, 1}, {3, 30, 300, 1}, {2, 60, 300, 1}};
    for (const Case& k : cases) {
        const std::string genome = randomSequence(g, 90000);
        const std::string last = randomSequence(g, 1000);
        std::string foreign = randomSequence(g, 1000) + genome.substr(20000, 15000) + last;
        std::set<size_t> differ;
        for (size_t p = 1010; p < 16000; p += k.apart) { foreign[p] = other(foreign[p]); differ.insert(p + 19000); }
        simulate(g, {{genome, k.own}, {foreign, k.deep}}, {}, f1, f2);
        const std::vector<std::string> records = {genome};
        std::vector<Site> sites;
        const Stats st = run(records, {{f1, f2, false}}, 3, 1, sites);
        size_t hit = 0;
        for (const Site& s : sites) hit += s.action == Action::Mask && differ.count(s.position) > 0;
        std::printf("  foreign copy at %gx over %gx, %zu apart: N %zu, %zu of them on %zu differences, mixed %zu (%zu by depth)\n", k.deep, k.own, k.apart, st.masked, hit, differ.size(), st.mixed, st.foreign);
        expect(hit <= k.most, "a copy missing from the text puts no N on the one that is there, " + std::to_string(hit));
        // Heard at a letter that one molecule holds (TESSERACT_LONE_JUDGED), its reads may put an N there, but never their own letter.
        setenv("TESSERACT_LONE_JUDGED", "1", 1);
        run(records, {{f1, f2, false}}, 3, 1, sites);
        unsetenv("TESSERACT_LONE_JUDGED");
        size_t taken = 0;
        for (const Site& s : sites) taken += s.replaced && differ.count(s.position) > 0;
        expect(taken == 0, "nor its own letter, " + std::to_string(taken));
    }
}

// A letter that nobody knew, where one strand fails: its bad calls agree on a wrong letter, and a wrong letter of the text beside it comes from the same
// calls. The good reads of the other strand contradict that one. They are heard all the same: they may hinder the letter, and bad calls alone never make one.
static void testFailingStrand(const std::string& f1, const std::string& f2) {
    std::mt19937 g(23);
    const std::string genome = randomSequence(g, 60000);
    std::vector<Weak> weak;
    std::vector<std::string> records{genome};
    std::vector<Site> held;
    std::set<size_t> fails;
    for (size_t at = 1000; at < 59000; at += 500) {
        Site s;
        s.position = at;
        if (at % 1000 == 0) {
            const char wrong = other(genome[at]), beside = other(genome[at - 12]);
            weak.push_back({0, at, 0, wrong});
            weak.push_back({0, at - 12, 0, beside});
            records[0][at - 12] = beside;
            fails.insert(at);
        }
        s.written = records[0][at] = 'A';
        s.placeholder = true;
        held.push_back(s);
    }
    simulate(g, {{genome, 8}}, weak, f1, f2);
    std::vector<Site> sites, one;
    run(records, {{f1, f2, false}}, 3, 1, sites, nullptr, nullptr, nullptr, &held, true);
    run(records, {{f1, f2, false}}, 1, 1, one, nullptr, nullptr, nullptr, &held, true);
    size_t right[2] = {0, 0}, wrong = 0, alone = 0;
    std::set<size_t> asked;
    for (const Site& s : held) asked.insert(s.position);
    for (const Site& s : sites) if (asked.count(s.position) && agreed(s)) {
        if (s.best == genome[s.position]) ++right[fails.count(s.position)]; else ++wrong;
        alone += !s.firm;
    }
    std::printf("  open letters, one strand fails: %zu of %zu right, wrong %zu; elsewhere %zu of %zu right\n", right[1], fails.size(), wrong, right[0], held.size() - fails.size());
    expect(wrong == 0 && alone == 0, "bad calls of one strand make no letter, " + std::to_string(wrong) + " wrong");
    expect(right[0] * 10 >= 9 * (held.size() - fails.size()), "where no strand fails the letters are written: " + std::to_string(right[0]));
    bool same = one.size() == sites.size();
    for (size_t i = 0; same && i < one.size(); ++i) same = one[i].position == sites[i].position && one[i].best == sites[i].best && one[i].agree == sites[i].agree && one[i].wrong == sites[i].wrong;
    expect(same, "failing strand: the same with 1 and 3 threads");
}

// Copies of one molecule: single reads that begin and end alike are one, so their common error is no evidence.
static void testDuplicates(const std::string& f1, const std::string& f2) {
    std::mt19937 g(6);
    const std::string genome = randomSequence(g, 40000);
    simulate(g, {{genome, 20}}, {}, f1, f2);
    gzFile a = gzopen(f1.c_str(), "ab1");
    std::string island = randomSequence(g, 160), wrong = island;   // a stretch that only the copies cover
    wrong[80] = other(wrong[80]);
    const std::string read = wrong.substr(5, 150), quality(150, 'F');
    for (int i = 0; i < 4; ++i) gzprintf(a, "@d%d\n%s\n+\n%s\n", i, read.c_str(), quality.c_str());
    gzclose(a);
    const std::vector<std::string> records = {genome, island};
    std::vector<certainty::Library> single(1);
    single[0].r1 = f1;
    std::vector<Site> sites;
    run(records, single, 2, 1, sites);
    bool seen = false;
    for (const Site& s : sites) if (s.record == 1 && s.position == 80) { seen = true; expect(s.fragments == 1 && s.action == Action::Doubt, "four copies of a single read are one molecule"); }
    expect(seen, "the copies' base is listed");
    size_t unseen = 0;
    for (const Site& s : sites) unseen += s.record == 1 && s.action == Action::Unseen;
    expect(unseen == 10, "bases without a read are listed, " + std::to_string(unseen));
}

// Reads are packed in two bits and an N among them comes out as an A. Where every read that lies across a place holds N, the letter in
// the record is that A: the file shows N there, whatever is done with uncertain letters. Behind the last letter of a read nothing is said.
static void testNoLetter(const std::string& f1, const std::string& f2) {
    std::mt19937 g(16);
    const std::string genome = randomSequence(g, 40000);
    simulate(g, {{genome, 20}}, {}, f1, f2);
    gzFile a = gzopen(f1.c_str(), "ab1");
    std::string island = randomSequence(g, 160);
    island[80] = 'A';
    std::string read = island.substr(5, 150), one = read;
    read[75] = read[35] = read[149] = 'N';      // places 80, 40 and 154
    one[75] = 'N';                              // this one knows place 40 and the last letter
    gzprintf(a, "@n0\n%s\n+\n%s\n", read.c_str(), std::string(150, 'F').c_str());
    gzprintf(a, "@n1\n%s\n+\n%s\n", turn(one.substr(1, 148)).c_str(), std::string(148, 'F').c_str());
    gzclose(a);
    const std::vector<std::string> records = {genome, island};
    std::vector<certainty::Library> single(1);
    single[0].r1 = f1;
    for (const int threads : {1, 3}) {
        std::vector<Site> sites;
        run(records, single, threads, 1, sites);
        std::string held, unseen;
        for (const Site& s : sites) if (s.record == 1) {
            if (s.placeholder) held += std::to_string(s.position) + " ";
            else if (s.action == Action::Unseen) unseen += std::to_string(s.position) + " ";
        }
        expect(held == "80 ", "where every read holds N no letter is known: " + held);
        expect(unseen == "0 1 2 3 4 154 155 156 157 158 159 ", "a letter behind the last one of a read is unseen as before: " + unseen);
        for (const int small : {0, 1, 2}) {
            std::string text = island;
            std::vector<std::string> rows;
            const size_t n = applyMask(text, "island", records, sites, 1, 0, &rows, small);
            std::string shown = island;
            shown[80] = 'N';
            for (char& c : text) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            size_t told = 0;
            for (const std::string& r : rows) told += r.rfind("island\t80\tmasked\tN\tN\t", 0) == 0;
            expect(n == 1 && text == shown && told == 1, "it stands as N in the file and in the table, small letters " + std::to_string(small));
        }
    }
}

// What holds the place of an unknown letter counts for no read and against none: reads that show several such places are heard at every one.
static void testUnknown(const std::string& f1, const std::string& f2) {
    std::mt19937 g(17);
    const std::string genome = randomSequence(g, 40000);
    simulate(g, {{genome, 20}}, {}, f1, f2);
    std::vector<std::string> records{genome};
    std::vector<Site> held;
    std::string want;
    for (const size_t at : {20000u, 20001u, 20002u, 20003u, 20004u, 20005u, 20020u, 20060u, 20061u}) {
        Site s;
        s.position = at;
        s.written = records[0][at] = 'A';
        s.placeholder = true;
        held.push_back(s);
        want += genome[at];
    }
    std::vector<Site> plain, one, sites;
    run(records, {{f1, f2, false}}, 1, 1, plain, nullptr, nullptr, nullptr, &held);
    run(records, {{f1, f2, false}}, 1, 1, one, nullptr, nullptr, nullptr, &held, true);
    run(records, {{f1, f2, false}}, 3, 1, sites, nullptr, nullptr, nullptr, &held, true);
    std::string shown;
    size_t most = 0, heard = 1000, before = 1000, beside = 0;
    for (const Site& s : sites) {
        const bool own = std::any_of(held.begin(), held.end(), [&](const Site& y) { return y.position == s.position; });
        if (own) { shown += s.best; heard = std::min<size_t>(heard, s.fragments); most += agreed(s); }
        else if (s.position > 19700 && s.position < 20300) ++beside;
    }
    for (const Site& s : plain) if (s.position >= 20000 && s.position < 20062) before = std::min<size_t>(before, s.fragments);
    expect(shown == want && most == held.size(), "each unknown letter is what the reads show: " + shown + " for " + want + ", sure " + std::to_string(most));
    expect(heard >= 8 && before < heard, "every read over them is heard at each: at least " + std::to_string(heard) + ", and " + std::to_string(before) + " when the guesses contradict");
    expect(beside == 0, "no letter beside them is in doubt: " + std::to_string(beside));
    bool same = one.size() == sites.size();
    for (size_t i = 0; same && i < one.size(); ++i) same = one[i].position == sites[i].position && one[i].best == sites[i].best && one[i].fragments == sites[i].fragments && one[i].wrong == sites[i].wrong;
    expect(same, "the same with 1 and 3 threads");
}

static bool sameSites(const std::vector<Site>& a, const std::vector<Site>& b) {
    bool same = a.size() == b.size();
    for (size_t i = 0; same && i < a.size(); ++i)
        same = a[i].record == b[i].record && a[i].position == b[i].position && a[i].written == b[i].written && a[i].best == b[i].best && a[i].wrong == b[i].wrong &&
               a[i].action == b[i].action && a[i].fragments == b[i].fragments && a[i].forWritten == b[i].forWritten && a[i].forBest == b[i].forBest;
    return same;
}
static // One judgement held all calls at once, the other went through the reads in turns. The judge of one genome (TESSERACT_LEAN = 0) does not tell its turns; its log does.
bool inTurns(const Stats& once, const Stats& parts) { return memplan::lean() ? once.turns == 1 && parts.turns > 1 : once.turns == 0 && parts.turns == 0; }
bool sameStats(const Stats& a, const Stats& b) {
    return a.idle == b.idle && a.judged == b.judged && a.learned == b.learned && a.masked == b.masked && a.mixed == b.mixed && a.foreign == b.foreign && a.doubtful == b.doubtful &&
           a.unseen == b.unseen && a.contestedColumns == b.contestedColumns && a.contestedWrong == b.contestedWrong && a.expectedWrong == b.expectedWrong && a.placed == b.placed;
}

// TESSERACT_LONE_JUDGED. Holes in the coverage, each held by one molecule whose read has two wrong letters, which the text took over. A read that shows
// the genome there contradicts the text twice, so that it is not heard against it; with the switch it is, if it belongs there.
static void testLoneJudged(const std::string& f1, const std::string& f2) {
    std::mt19937 g(19);
    const std::string genome = randomSequence(g, 80000);
    std::vector<Molecule> parts;
    const std::vector<size_t> holes{10000, 20000, 30000, 40000, 50000, 60000, 70000};
    for (size_t i = 0; i <= holes.size(); ++i) { const size_t from = i ? holes[i - 1] + 100 : 0; parts.push_back({genome.substr(from, (i < holes.size() ? holes[i] : genome.size()) - from), 25}); }
    simulate(g, parts, {}, f1, f2);
    std::vector<std::string> records{genome};
    for (const size_t h : holes) for (const size_t p : {h + 40, h + 60}) records[0][p] = other(genome[p]);
    gzFile a = gzopen(f1.c_str(), "ab1"), b = gzopen(f2.c_str(), "ab1");
    int id = 0;
    const auto pair = [&](const std::string& of, size_t at, size_t far, char quality, char weak = 0) {    // forward read at `at`, its mate begins `far` letters on
        std::string qual(150, quality);
        const size_t hole = at / 10000 * 10000 + (at % 10000 > 5000 ? 10000 : 0);
        if (weak) for (const size_t p : {hole + 40, hole + 60}) qual[p - at] = weak;
        gzprintf(a, "@l%d/1\n%s\n+\n%s\n", id, of.substr(at, 150).c_str(), qual.c_str());
        gzprintf(b, "@l%d/2\n%s\n+\n%s\n", id++, turn(genome.substr(at + far, 150)).c_str(), std::string(150, 'F').c_str());
    };
    for (const size_t h : holes) pair(records[0], h - 20, 250, 'F', h == 20000 ? '+' : 0);        // the molecule that the text was taken from; its letters are poor at 20000
    pair(genome, 9985, 260, 'F'); pair(genome, 9970, 240, 'F');              // 10000: two molecules contradict it
    pair(genome, 19985, 260, 'F');                                           // 20000: one good molecule against a poor one
    pair(genome, 29985, 260, 'F');                                           // 30000: one against one
    std::string strange = genome;                                            // 40000: two reads of another place, their mates far off, different where the coverage is deep
    for (size_t p = 39950; p < 39995; p += 9) strange[p] = other(strange[p]);
    pair(strange, 39950, 6000, 'F'); pair(strange, 39948, 7000, 'F');
    pair(genome, 49985, 10, 'F');                                            // 50000: both reads of one pair
    gzclose(a);
    gzclose(b);                                                              // 60000 and 70000: nobody contradicts
    std::string shown[2];
    std::vector<Site> sites, again;
    std::vector<std::string> rows;
    Stats st;
    for (const bool on : {false, true}) {
        if (on) setenv("TESSERACT_LONE_JUDGED", "1", 1);
        st = run(records, {{f1, f2, false}}, 1, 1, sites);
        run(records, {{f1, f2, false}}, 3, 1, again);
        expect(sameSites(sites, again), "contradicted letters of one molecule: the same with 1 and 3 threads");
        std::string text = records[0];
        rows.clear();
        applyMask(text, "l", records, sites, 0, 0, &rows, 0);
        for (const size_t h : holes) { shown[on] += text[h + 40]; shown[on] += text[h + 60]; }
        std::string steps = records[0], upper = text;
        applyMask(steps, "l", records, sites, 0, 0, nullptr, kForSteps);
        for (char& c : upper) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        expect(steps == upper, "a step that rests on the text reads the same letters, in capitals");
        size_t outside = 0;
        for (size_t p = 0; p < text.size(); ++p) outside += text[p] != records[0][p] && text[p] != genome[p] && text[p] != 'N' && std::toupper(static_cast<unsigned char>(text[p])) != genome[p];
        expect(outside == 0, "no letter is written that the genome does not have");
    }
    unsetenv("TESSERACT_LONE_JUDGED");
    const auto wrong = [&](size_t h) { return std::string{records[0][h + 40], records[0][h + 60]}; };
    const auto right = [&](size_t h) { return std::string{genome[h + 40], genome[h + 60]}; };
    std::string low = right(20000), before, after;
    for (char& c : low) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    for (const size_t h : holes) before += wrong(h);
    after = right(10000) + low + "NN" + wrong(40000) + "NN" + wrong(60000) + wrong(70000);
    expect(shown[0] == before, "without the switch the letters of the one molecule stand: " + shown[0] + " for " + before);
    expect(shown[1] == after, "with it: two molecules in capitals, a better one small, N between equal ones, nothing from reads that do not belong there, one pair is one molecule: " + shown[1] + " for " + after);
    const std::string at = "l\t10040\tcorrected\t" + std::string(1, genome[10040]) + "\t" + genome[10040];
    expect(std::any_of(rows.begin(), rows.end(), [&](const std::string& r) { return r.rfind(at, 0) == 0; }), "the table names a corrected letter");
    expect(st.loneColumns >= 8 && st.loneWrong > 0, "the sample teaches how often such letters are wrong: " + std::to_string(st.loneColumns) + ", " + std::to_string(st.loneWrong));
}

// TESSERACT_SECOND_LOOK: the small letters are asked again on the text that shows them.
static void testSecondLook(const std::string& f1, const std::string& f2) {
    std::mt19937 g(31);
    const std::string genome = randomSequence(g, 80000);
    const std::vector<size_t> holes{10000, 20000, 30000, 40000};
    std::string strain = genome.substr(59000, 2000);
    strain[1000] = other(strain[1000]);                                      // 60000: two close genomes, the other one deeper
    std::vector<Molecule> parts;
    for (size_t i = 0; i <= holes.size(); ++i) { const size_t from = i ? holes[i - 1] + 100 : 0; parts.push_back({genome.substr(from, (i < holes.size() ? holes[i] : genome.size()) - from), 25}); }
    parts.push_back({strain, 60});
    simulate(g, parts, {}, f1, f2);
    const auto at = [](size_t h) { return std::vector<size_t>{h + 35, h + 50, h + 65}; };
    std::vector<std::string> records{genome};
    for (const size_t h : {10000, 40000}) for (const size_t p : at(h)) records[0][p] = other(genome[p]);
    for (const size_t p : at(30000)) records[0][p] = 'A';
    std::string misread = genome;                                            // the poor molecule of 10000, of 20000 and of 40000
    for (const size_t h : {10000, 20000, 40000}) for (const size_t p : at(h)) misread[p] = other(genome[p]);
    gzFile a = gzopen(f1.c_str(), "ab1"), b = gzopen(f2.c_str(), "ab1");
    int id = 0;
    const auto pair = [&](const std::string& of, size_t from, size_t far, bool poor) {      // a poor read is so from its 50th letter on
        const std::string qual = poor ? std::string(50, 'F') + std::string(100, '+') : std::string(150, 'F');
        gzprintf(a, "@l%d/1\n%s\n+\n%s\n", id, of.substr(from, 150).c_str(), qual.c_str());
        gzprintf(b, "@l%d/2\n%s\n+\n%s\n", id++, turn(genome.substr(from + far, 150)).c_str(), std::string(150, 'F').c_str());
    };
    for (const size_t h : {10000, 20000, 40000}) { pair(misread, h - 20, 250, true); pair(genome, h - 25, 260, false); }
    pair(genome, 29985, 260, false);
    gzclose(a);
    gzclose(b);
    std::vector<Site> first;
    const auto add = [&](size_t p, char shown, bool nobody) {
        Site s; s.position = p; s.written = records[0][p]; s.best = nobody ? 'N' : shown; s.placeholder = nobody; s.action = Action::Mask;
        if (!nobody) { s.fragments = s.agree = s.forBest = 1; s.chance = {0.1f, 0.1f, 0.1f, 0.1f}; s.chance[static_cast<size_t>(baseCode(shown))] = 0.7f; }
        first.push_back(s); };
    for (const size_t p : at(10000)) add(p, records[0][p], false);           // the letters of the poor molecule, three beside each other
    for (const size_t p : at(20000)) add(p, other(genome[p]), false);        // the records are right, and the first look took the others
    for (const size_t p : at(30000)) add(p, 'N', true);                      // nobody knew them; one molecule shows them
    add(60000, genome[60000], false);                                        // 40000: capitals, not in the list
    const std::string before = records[0];
    std::vector<Site> sites = first, again = first;
    const SecondLook n = lookAgain(sites, records, {{f1, f2, false}}, 1);
    lookAgain(again, records, {{f1, f2, false}}, 3);
    expect(sameSites(sites, again), "second look: the same with 1 and 3 threads");
    expect(records[0] == before, "second look: the records stay");
    expect(n.small == 7 && n.open == 3 && n.changed == 6 && n.filled == 3, "second look: 7 small and 3 open letters asked, 6 changed, 3 read: " + std::to_string(n.small) + " " +
           std::to_string(n.open) + " " + std::to_string(n.changed) + " " + std::to_string(n.filled));
    std::string text = records[0], want = records[0];
    std::vector<std::string> rows;
    applyMask(text, "l", records, sites, 0, 0, &rows, 2);
    for (const size_t h : {10000, 20000, 30000}) for (const size_t p : at(h)) want[p] = static_cast<char>(std::tolower(static_cast<unsigned char>(genome[p])));
    want[60000] = static_cast<char>(std::tolower(static_cast<unsigned char>(genome[60000])));
    expect(text == want, "second look: the letters of the good molecule, small; capitals and the letter of one of two genomes stay");
    size_t named = 0;
    for (const size_t h : {10000, 20000, 30000}) for (const size_t p : at(h)) {
        const std::string row = "l\t" + std::to_string(p) + "\tsecond_look\t" + genome[p] + "\t" + genome[p] + "\t";
        named += static_cast<size_t>(std::count_if(rows.begin(), rows.end(), [&](const std::string& r) { return r.rfind(row, 0) == 0; }));
    }
    expect(named == 9 && rows.size() == 10, "second look: the table names every letter it changed, " + std::to_string(named) + " of 9 in " + std::to_string(rows.size()) + " rows");
    std::vector<Site> two{first.back()};                                     // the other of the two real letters stays as well
    two[0].best = strain[1000];
    std::swap(two[0].chance[static_cast<size_t>(baseCode(strain[1000]))], two[0].chance[static_cast<size_t>(baseCode(genome[60000]))]);
    const SecondLook t = lookAgain(two, records, {{f1, f2, false}}, 1);
    expect(t.small == 1 && t.changed == 0 && !two[0].again && two[0].best == strain[1000], "second look: reads do not choose between two genomes");
    std::vector<Site> none;
    const std::vector<certainty::Library> library(1, {f1, f2, false});
    const SecondLook idle = lookAgain(none, records, library, 1);
    expect(idle.small == 0 && none.empty(), "second look: nothing asked, nothing read");

    // Letters that a step writes small: 5000 is sure, 10035 is misread and has no site of its own, 60000 has one already. And a tip, from 79900 on.
    const std::vector<WeakLetter> weak{{0, 60000, 'b'}, {0, 10035, 'b'}, {0, 5000, 'b'}, {0, 5000, 'b'}};
    const std::vector<Stretch> ends{{0, 79900, 90000}, {0, 79800, 79950}, {0, 4000, 4010}, {7, 0, 10}};
    std::vector<Site> given{first.back()}, other3 = given;
    const SecondLook w = lookAgain(given, records, {{f1, f2, false}}, 1, weak, ends), w3 = lookAgain(other3, records, {{f1, f2, false}}, 3, weak, ends);
    expect(sameSites(given, other3) && w.seen.size() == w3.seen.size() && std::equal(w.seen.begin(), w.seen.end(), w3.seen.begin(), [](const Witness& x, const Witness& y) {
               return x.wrong == y.wrong && x.fragments == y.fragments && x.forWritten == y.forWritten && x.forBest == y.forBest && x.best == y.best; }), "weak letters: the same with 1 and 3 threads");
    expect(given.size() == 3 && w.weak == 2 && w.small == 3 && w.changed == 1 && w.weakChanged == 1, "weak letters: two get a site, three are asked, one changes: " + std::to_string(given.size()) + " " +
           std::to_string(w.weak) + " " + std::to_string(w.small) + " " + std::to_string(w.changed));
    if (given.size() != 3) return;
    expect(!given[0].again && given[0].fragments > 4 && given[0].wrong < 1e-4 && given[1].again && given[1].best == genome[10035] && !given[2].weak, "weak letters: the sure one stays with its reads, the misread one goes");
    text = records[0];
    rows.clear();
    applyMask(text, "l", records, given, 0, 0, &rows, 2);
    expect(text[5000] == std::tolower(static_cast<unsigned char>(genome[5000])) && text[10035] == std::tolower(static_cast<unsigned char>(genome[10035])) && rows.size() == 3 &&
           rows[0].rfind(std::string("l\t5000\tbridge\t") + genome[5000] + "\t" + genome[5000] + "\t", 0) == 0 && rows[1].rfind("l\t10035\tsecond_look\t", 0) == 0, "weak letters: both are small, and their rows say why");
    const std::string turnedLetter = turn(std::string(1, genome[5000]));
    std::string turned = turn(records[0].substr(4900, 300)), whole = records[0].substr(4900, 300);      // a contig of the other strand, and the modes without the letters
    std::vector<std::string> back;
    applyMask(turned, "t", records, given, 0, 4900, &back, 2);
    expect(turned[199] == std::tolower(static_cast<unsigned char>(turnedLetter[0])) && back.size() == 1 && back[0].rfind("t\t199\tbridge\t" + turnedLetter + "\t" + turnedLetter + "\t", 0) == 0,
           "weak letters: turned with the contig");
    applyMask(whole, "t", records, given, 0, 4900, &back, 0);
    expect(whole == records[0].substr(4900, 300) && back.size() == 1, "weak letters: nothing without small letters");
    expect(w.stretches.size() == 2 && w.stretches[1].from == 79800 && w.stretches[1].to == 80000 && w.at(0, 4005) && !w.at(0, 4010) && !w.at(0, 3999) && !w.at(1, 5), "weak ends: stretches that overlap are one, and end with the record");
    text = records[0];                                                       // small as the last step has them, the letters those of the records
    for (size_t p = 79990; p < 80000; ++p) text[p] = static_cast<char>(std::tolower(static_cast<unsigned char>(text[p])));
    text[4005] = static_cast<char>(std::tolower(static_cast<unsigned char>(text[4005])));
    text[7000] = static_cast<char>(std::tolower(static_cast<unsigned char>(text[7000])));      // nobody asked for it
    std::string part = text.substr(4000);
    std::vector<std::string> list{"other\t5\tlone\tA\tA\t0.1\t1\t1\t1"};
    applyMask(part, "l", records, given, 0, 4000, &list, 2, nullptr, 50);
    expect(weakEndRows(part, "l", records, w, 0, 4000, list, 1, 50) == 12 && list.size() == 16, "weak ends: a row for each letter that has none");
    size_t in = 1, good = 0;
    for (size_t p = 0; p < part.size() && in < list.size(); ++p) if (part[p] >= 'a' && part[p] <= 'z') good += list[in++].rfind("l\t" + std::to_string(p + 50) + "\t", 0) == 0;
    expect(good == 15 && list[1].rfind(std::string("l\t55\tweak_end\t") + genome[4005] + "\t" + genome[4005] + "\t", 0) == 0 && list[1].find("NA") == std::string::npos && list[3].find("\tweak_end\t") != std::string::npos &&
           list[3].find("\tNA\tNA\t0\t0\t0") != std::string::npos, "weak ends: in the order of the contig, with the reads where they were asked");

    // For the steps behind it.
    const std::vector<Uncertain> small = uncertainLetters(given);
    const std::vector<std::string> shown = shownText(given, records);
    expect(small.size() == 3 && small[0].position == 5000 && small[0].wrong < 1e-4 && small[1].letter == genome[10035] && small[1].site == 1 && shown[0][10035] == genome[10035] && shown[0][5000] == genome[5000],
           "uncertain letters: every small one, as it will be shown");
    // TESSERACT_GENE_VETO behind it: a letter of a bridge that would break a gene is N like any other, with its row, and in a turned contig as well.
    given[0].gene = 'n';
    given[0].readOdds = 2;
    given[0].geneOdds = 50;
    text = records[0];
    rows.clear();
    expect(applyMask(text, "l", records, given, 0, 0, &rows, 2) == 1 && text[5000] == 'N' && rows.size() == 3 && rows[0].rfind(std::string("l\t5000\tbreaks_gene\t") + genome[5000] + "\tN\t0.9615\t", 0) == 0 &&
           rows[0].find(std::string("\treads ") + genome[5000] + " 2:1, gene against it 50:1") != std::string::npos, "weak letters: one that breaks a gene is taken back: " + rows[0]);
    turned = turn(records[0].substr(4900, 300));
    back.clear();
    applyMask(turned, "t", records, given, 0, 4900, &back, 2);
    expect(turned[199] == 'N' && back.size() == 1 && back[0].rfind("t\t199\tbreaks_gene\t" + turnedLetter + "\tN\t", 0) == 0, "weak letters: ... in a turned contig");
    expect(uncertainLetters(given).size() == 2 && shownText(given, records)[0][5000] == 'N', "uncertain letters: one that was taken back is none");
    given[0].gene = 0;

    leaveOpen(given[0]);
    leaveOpen(given[1]);
    text = records[0];
    rows.clear();
    expect(applyMask(text, "l", records, given, 0, 0, &rows, 2) == 2 && text[5000] == 'N' && text[10035] == 'N' && rows.size() == 3 && rows[0].rfind("l\t5000\tmasked\t", 0) == 0 && rows[1].rfind("l\t10035\tmasked\t", 0) == 0 &&
           uncertainLetters(given).size() == 1 && shownText(given, records)[0][5000] == 'N', "uncertain letters: left open, N in the text and masked in the table: " + rows[0]);
}

// TESSERACT_THIN_LETTERS: reads that turn into noise at their end (one in ten; from there on 40 % of the bases are wrong, and one in four claims
// Q14). The text is written from the reads as they come, one molecule deep in many places. By its own quality a noisy base looks like a good
// one; by the calls beside it does not.
static void testThin(const std::string& f1, const std::string& f2) {
    std::mt19937 g(8);
    draws::uniform_real_distribution<double> u(0, 1);
    const std::string genome = randomSequence(g, 480000);   // learning takes a million calls; from a tenth of that only half of the noise is found
    std::string text(genome.size(), 'N');
    gzFile a = gzopen(f1.c_str(), "wb1");
    for (int i = 0; i < 8000; ++i) {
        const size_t from = g() % (genome.size() - 150);
        std::string seq = genome.substr(from, 150), qual(150, 'F');
        const size_t noise = i % 10 == 0 ? 60 + g() % 60 : 150;
        for (size_t j = 0; j < 150; ++j) {
            const bool bad = j >= noise;
            if (u(g) < (bad ? 0.25 : 0.01)) qual[j] = '/';
            if (u(g) < (bad ? 0.4 : 2e-4)) seq[j] = other(seq[j]);
            if (text[from + j] == 'N') text[from + j] = seq[j];
        }
        gzprintf(a, "@t%d\n%s\n+\n%s\n", i, seq.c_str(), qual.c_str());
    }
    gzclose(a);
    for (size_t p = 0; p < text.size(); ++p) if (text[p] == 'N') text[p] = genome[p];
    std::vector<certainty::Library> single(1);
    single[0].r1 = f1;
    size_t left[2] = {0, 0}, onRight[2] = {0, 0};
    for (int thin = 0; thin < 2; ++thin) {
        if (thin) setenv("TESSERACT_THIN_LETTERS", "1", 1);
        std::vector<Site> sites;
        const std::vector<std::string> records = {text};
        run(records, single, 2, 1, sites);
        std::set<size_t> gone;
        for (const Site& s : sites) if (s.action == Action::Mask) gone.insert(s.position);
        for (size_t p = 0; p < text.size(); ++p) { left[thin] += text[p] != genome[p] && !gone.count(p); onRight[thin] += text[p] == genome[p] && gone.count(p); }
    }
    // However few calls are held at a time, for any number of threads and with a Placer of the caller: the same answer.
    const std::vector<std::string> records = {text};
    const certainty::Placer placer(records, 2);
    std::vector<Site> once, turns;
    std::vector<std::vector<float>> wrongOnce, wrongTurns;
    const Stats so = run(records, single, 3, 2, once, &wrongOnce);
    for (const int threads : {1, 3}) for (const size_t room : {size_t{1} << 16, size_t{3} << 17}) {
        certainty::holdCalls(room);
        const Stats sn = run(records, single, threads, 2, turns, &wrongTurns, threads == 1 ? &placer : nullptr);
        expect(sameSites(once, turns) && sameStats(so, sn) && wrongOnce == wrongTurns && !once.empty() && wrongOnce.size() == 1, "thin letters: calls held in parts = held at once");
        expect(inTurns(so, sn), "thin letters: " + std::to_string(sn.turns) + " turns in " + std::to_string(room) + " bytes");
    }
    certainty::holdCalls(0);
    unsetenv("TESSERACT_THIN_LETTERS");
    std::printf("  2.5x, noisy read ends: wrong letters left %zu, with thin letters %zu; N on right bases %zu, %zu\n", left[0], left[1], onRight[0], onRight[1]);
    expect(left[0] > 100 && left[1] * 5 < left[0], "thin letters: most of the noise is written N");
    expect(onRight[1] < 100 * (left[0] - left[1]), "and costs less than the letters it removes");
}

static void testRun() {
    const char* t = std::getenv("TMPDIR");
    std::string dir = std::string(t && *t ? t : "/tmp") + "/base_certainty_XXXXXX";
    if (!mkdtemp(&dir[0])) { expect(false, "temporary directory"); return; }
    const std::string f1 = dir + "/1.fq.gz", f2 = dir + "/2.fq.gz";
    std::mt19937 g(4);
    size_t left = 0, masked = 0, maskedRight = 0;
    for (const double depth : {0.3, 1.0, 3.0, 10.0, 30.0, 100.0}) {
        std::string genome = randomSequence(g, depth > 50 ? 40000 : 120000), small = randomSequence(g, 6000);
        std::string repeat = randomSequence(g, 1200), second = repeat;
        for (size_t p = 50; p < second.size(); p += 200) second[p] = other(second[p]);
        genome.replace(10000, repeat.size(), repeat);
        genome.replace(25000, second.size(), second);
        std::vector<Weak> weak;
        for (size_t p = 30500; p < 34000; p += 500) weak.push_back({0, p, static_cast<int>(p / 500 % 2), other(other(genome[p]))});
        simulate(g, {{genome, depth}, {small, std::min(100.0, depth * 3)}}, weak, f1, f2);
        std::vector<std::string> truth = {genome.substr(0, 20000), genome.substr(20000), small}, records = truth;
        records[1].replace(3000, 60, std::string(60, 'N'));                // a gap, 60 bases in the genome
        std::set<std::pair<size_t, size_t>> planted;
        for (size_t p = 1500; p < 19000; p += 1750) planted.insert({0, p});
        planted.insert({2, 3000});
        for (const Weak& w : weak) planted.insert({1, w.position - 20000});  // the failing strand wrote the text
        for (const auto& p : planted) records[p.first][p.second] = other(records[p.first][p.second]);
        for (const Weak& w : weak) records[1][w.position - 20000] = w.shown;
        std::vector<Site> sites, again;
        const Stats st = run(records, {{f1, f2, false}}, 3, 1, sites);
        size_t n = 0, falseN = 0, named = 0;
        for (const Site& x : sites) {
            if (x.action != Action::Mask) continue;
            const bool p = planted.count({x.record, x.position}) > 0;
            n += p;
            falseN += !p;
            named += p && x.best == truth[x.record][x.position];
        }
        expect(n + falseN == st.masked, "counts agree");
        if (depth < 3) expect(falseN <= 1, "1x and less: hardly an N on a right base, " + std::to_string(falseN));
        // all but one inside a repeat
        if (depth >= 30) expect(n + 1 >= planted.size() && named + weak.size() + 1 >= n, "deep: every planted base found, " + std::to_string(n) + " of " + std::to_string(planted.size()));
        if (depth >= 30) expect(falseN <= 2, "deep: hardly an N on a right base, " + std::to_string(falseN));
        std::printf("  %5.1fx planted %zu N %zu (right base named %zu) | N on right bases %zu | listed: doubtful %zu unseen %zu | weak_site %.3g contested %zu share %.3g idle %s\n",
                    depth, planted.size(), n, named, falseN, st.doubtful, st.unseen, st.calibration.weakSite, st.contestedColumns, st.contestedWrong, st.idle.c_str());
        masked += n; left += planted.size() - n; maskedRight += falseN;
        if (depth == 10.0) {
            const std::vector<certainty::Library> files(1, {f1, f2, false}), missing(1, {f1, dir + "/none", false});
            run(records, files, 1, 1, again);
            bool same = again.size() == sites.size();
            for (size_t i = 0; same && i < sites.size(); ++i) same = sites[i].position == again[i].position && sites[i].wrong == again[i].wrong && sites[i].action == again[i].action;
            expect(same, "one thread = three threads");
            std::vector<certainty::Library> kept = files;
            hold(kept, size_t{1} << 30);
            expect(kept[0].held && kept[0].held->pairs() == st.pairs, "the pairs fit into memory");
            const Stats hs = run(records, kept, 3, 1, again);
            same = again.size() == sites.size() && hs.placed == st.placed && hs.learned == st.learned && hs.insertHigh == st.insertHigh;
            for (size_t i = 0; same && i < sites.size(); ++i) same = sites[i].position == again[i].position && sites[i].wrong == again[i].wrong && sites[i].action == again[i].action;
            expect(same, "pairs from memory = pairs from the files");
            for (const int threads : {1, 3}) {
                certainty::holdCalls(size_t{1} << 14);
                const Stats ts = run(records, files, threads, 1, again);
                certainty::holdCalls(0);
                expect(sameSites(sites, again) && sameStats(st, ts) && inTurns(st, ts), "calls held in " + std::to_string(ts.turns) + " parts = held at once");
            }
            const Stats au = run(records, files, 3, 2, again);
            expect(again.size() == sites.size() && au.masked == st.masked, "audit judges the same");
            expect(run(records, files, 3, 0, again).judged == 0 && again.empty(), "mode 0 does nothing");
            expect(run(records, missing, 3, 1, again).idle == "reads-not-readable" && again.empty(), "unreadable input: nothing judged");
        }
        // The finished text itself: nothing to mark.
        const Stats cs = run(truth, {{f1, f2, false}}, 3, 1, again);
        if (depth >= 10) expect(cs.masked <= 2, "right text: hardly an N, " + std::to_string(cs.masked));
    }
    std::printf("  all depths: N %zu, left %zu; N on right bases %zu\n", masked, left, maskedRight);
    testDuplicates(f1, f2);
    testNoLetter(f1, f2);
    testFailingStrand(f1, f2);
    testUnknown(f1, f2);
    testLoneJudged(f1, f2);
    testSecondLook(f1, f2);
    testForeign(f1, f2);
    testThin(f1, f2);
    std::remove(f1.c_str());
    std::remove(f2.c_str());
    std::remove(dir.c_str());
}

// Only plain files are held; what is held is what the files say.
void testHold() {
    testenv::Scratch where("ts_hold");
    const std::string dir = mkdtemp(where), f1 = dir + "/1.fq", f2 = dir + "/2.fq";
    const auto put = [](const std::string& path, const std::string& text) { std::FILE* f = std::fopen(path.c_str(), "wb"); std::fwrite(text.data(), 1, text.size(), f); std::fclose(f); };
    const auto held = [&](const std::string& a, const std::string& b, size_t most = 1u << 30) { put(f1, a); put(f2, b); return HeldPairs::read(f1, f2, most); };
    std::string a, b;
    std::vector<std::string> want;
    for (size_t i = 0; i < 5000; ++i) {
        const std::string n = std::to_string(i), x(i % 151, "ACGTN"[i % 5]), y(150 - i % 151, "TGCAN"[i % 5]), p(x.size(), '@'), q(y.size(), 'F');
        a += "@r" + n + "\n" + x + "\n+\n" + p + "\n";
        b += "@r" + n + " 2\n" + y + "\n+r\n" + q + "\n";
        want.push_back(x + "\n" + p);
        want.push_back(y + "\n" + q);
    }
    const auto all = held(a, b);
    expect(all && all->pairs() == 5000, "plain files are held");
    std::vector<std::string> got;
    for (size_t i = 0; all && i < 3; ++i) all->each(i, i < 2 ? HeldPairs::kBlock : 5000 - 2 * HeldPairs::kBlock, [&](size_t mate, const char* text, size_t n) { if (mate == got.size() % 2) got.emplace_back(text, 2 * n + 1); });
    expect(got == want, "every pair in its place, letters and qualities");
    // Any letters, any number of different qualities, any lengths; and what it takes.
    std::mt19937 g(9);
    for (const size_t values : {1, 2, 3, 4, 5, 8, 9, 40, 64, 94}) {
        const bool same = values == 4;
        std::string text[2];
        want.clear();
        got.clear();
        for (size_t i = 0; i < 3000; ++i) for (size_t m = 0; m < 2; ++m) {
            std::string x(same ? 150 : g() % 200, 'A'), q(x.size(), '!');
            for (char& c : x) { const size_t r = g(); c = r % 97 ? "ACGT"[r / 97 % 4] : "Nacgtn.RYK*"[r / 97 % 11]; }
            for (char& c : q) c = static_cast<char>('!' + g() % values);
            text[m] += "@" + std::to_string(i) + "\n" + x + "\n+\n" + q + "\n";
            for (char& c : x) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));      // lower case marks nothing that a step asks for
            want.push_back(x + "\n" + q);
        }
        const auto packed = held(text[0], text[1]);
        for (size_t i = 0; packed && i < 2; ++i) packed->each(i, i ? 3000 - HeldPairs::kBlock : HeldPairs::kBlock, [&](size_t, const char* t, size_t n) { got.emplace_back(t, 2 * n + 1); });
        expect(got == want, "packed and written out again: the same, " + std::to_string(values) + " qualities");
        if (same) expect(packed && packed->bytes() < 6000 * 95, "four qualities: hardly more than four bits for a base");
    }
    const std::string one = "@r\nAC\n+\nFF\n";
    expect(held(one, "@r\nAC\n+\nFF") != nullptr, "the last line end may be missing");
    expect(!held(one, one + one), "one file holds more reads");
    expect(!held(one, "@r\r\nAC\r\n+\r\nFF\r\n"), "line ends of two letters");
    expect(!held(one, "\n" + one) && !held(one, one + "\n"), "blank lines");
    expect(!held(one, ">r\nAC\n>s\nGG\n"), "fasta");
    expect(!held(one, "@r\nAC\n+\nF\n") && !held(one, "@r\nAC\n+\n"), "a cut record");
    expect(!held(a, b, 1000), "more than is allowed");
    std::remove(f1.c_str());
    expect(!HeldPairs::read(f1, f2, 1u << 30), "no such file");
    std::remove(f2.c_str());
    std::remove(dir.c_str());
}

// Whatever a worker throws reaches the caller; nobody waits for a worker that is gone. Forty batches, more than the queue holds.
void testThrown() {
    testenv::Scratch where("ts_thrown");
    const std::string dir = mkdtemp(where), f = dir + "/r.fq";
    std::FILE* o = std::fopen(f.c_str(), "w");
    for (int i = 0; i < 80000; ++i) std::fputs("@r\nACGTACGTACGTACGTACGTACGTA\n+\nIIIIIIIIIIIIIIIIIIIIIIIII\n", o);
    std::fclose(o);
    alarm(120);                                              // a test that waits for ever fails
    for (const bool kept : {false, true}) for (const int threads : {1, 3}) {
        std::vector<certainty::Library> lib{{f, f, false}};
        if (kept) hold(lib);
        std::string got;
        try { eachPair(lib, threads, 0, [](size_t pair, const Read&, const Read&, int) { if (pair == 5000) throw std::length_error("five thousand"); }); }
        catch (const std::length_error& e) { got = e.what(); }
        expect(got == "five thousand", "what a worker throws reaches the caller");
        got.clear();
        try { eachPair(lib, threads, 0, [](size_t, const Read&, const Read&, int) { throw std::bad_alloc(); }); }
        catch (const std::bad_alloc&) { got = "memory"; }
        expect(got == "memory", "and so does a lack of memory");
    }
    alarm(0);
    std::remove(f.c_str());
    std::remove(dir.c_str());
}

// WordPlaces against a plain search, for any number of threads.
void testWordPlaces() {
    std::mt19937_64 g(7);
    std::vector<std::string> records(40);
    for (std::string& r : records) for (size_t n = g() % 400; n--;) r += "ACGTACGTN"[g() % (n % 90 < 60 ? 2 : 9)];
    records.push_back(std::string(70000, 'A') + "C" + records[0]);
    std::map<uint64_t, std::vector<uint64_t>> want;
    for (const int k : {3, 11, 16, 21, 31}) {
    want.clear();
    for (size_t r = 0; r < records.size(); ++r) for (size_t p = 0; p + k <= records[r].size(); ++p) {
        uint64_t f = 0, b = 0;
        bool ok = true;
        for (size_t i = p; i < p + k; ++i) { const int c = baseCode(records[r][i]); if (c < 0) ok = false; else WordPlaces::push(f, b, c, k); }
        if (ok) want[std::min(f, b)].push_back(static_cast<uint64_t>(r) << 33 | static_cast<uint64_t>(p) << 1 | (f > b));
    }
    for (const int threads : {1, 3, 8}) {
        const WordPlaces words(records, k, threads);
        size_t all = 0, wrong = 0;
        uint64_t once = 0;
        for (const auto& [word, places] : want) {
            const auto [from, to] = words.find(word);
            wrong += static_cast<size_t>(to - from) != places.size();
            size_t i = 0;
            for (WordPlaces::At x = from; x != to && i < places.size(); ++x, ++i) wrong += *x != places[i];
            wrong += words.only(word) != (places.size() == 1 ? places[0] : WordPlaces::kNone);
            all += places.size();
            once += places.size() == 1 ? places[0] : 0;
        }
        words.eachOnly([&](uint64_t place) { once -= place; });
        wrong += once != 0;
        for (const uint64_t x : {uint64_t{5}, uint64_t{77}, uint64_t{1} << (2 * k - 1)}) wrong += !want.count(x) && words.only(x) != WordPlaces::kNone;
        const auto none = words.find(~uint64_t{0});
        expect(wrong == 0 && all == words.size() && none.first == none.second, "every word at its places, in order");
    }
    }
    const WordPlaces empty(std::vector<std::string>{"", "ACGT"}, 11, 3);
    expect(empty.size() == 0 && empty.only(0) == WordPlaces::kNone, "records without a word");
}

int main() {
    testenv::clearTesseractEnv();
    for (const char* lean : {"0", "1"}) {                     // the judge of one genome, and the one for --meta
        setenv("TESSERACT_LEAN", lean, 1);
        const int before = failures;
        testWordPlaces();
        testHold();
        testThrown();
        expect(mode() == 0, "off by default");
        setenv("TESSERACT_BASE_CERTAINTY", "1", 1);
        expect(mode() == 1, "1 = act");
        unsetenv("TESSERACT_BASE_CERTAINTY");
        testJudge();
        testSame();
        testDecide();
        testLearning();
        testMask();
        testSmallTips();
        testRun();
        if (failures > before) std::printf("with TESSERACT_LEAN=%s\n", lean);
    }
    std::printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
