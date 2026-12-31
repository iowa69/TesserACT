#include "strain_phase.h"
#include "shares.h"

#include "steady_sort.h"
#include "program.h"

#include <algorithm>
#include <cmath>

namespace ts {
namespace strainphase {

namespace {

// How finely the unknown depths are summed over; finer changes the time, not the answer.
constexpr double kStep = 0.09;      // in natural logarithm
constexpr int kMaxGrid = 48;

double lgammaSafe(double x) { return std::lgamma(x); }

// log of a gamma-Poisson count n with mean m and squared relative spread s
double logCount(double n, double m, double s) {
    const double r = 1.0 / s;
    return lgammaSafe(n + r) - lgammaSafe(r) - lgammaSafe(n + 1) + r * std::log(r / (r + m)) + n * std::log(m / (r + m));
}
double logBeta(double a, double b) { return lgammaSafe(a) + lgammaSafe(b) - lgammaSafe(a + b); }
// log chance of the templates when `wrong` of them are noise. One rate for the whole library: a rate that may differ from
// place to place would explain a real third path away.
double logTies(double wrong, double right, const Model& m) { return wrong * std::log(m.noise) + right * std::log1p(-m.noise); }
// The templates of a place under the three readings: arm 0 goes on in arm 0, in arm 1, or more than the two genomes pass.
// More than two paths show a share of templates that can be anything, unless the path too many is one that leaves none:
// then the templates look like those of two genomes, and are no proof against it.
struct Said { double same, swapped, mixed; };   // logarithms
Said saidAt(const Site& s, const Model& m) {
    Said w{logTies(s.swapped, s.same, m), logTies(s.same, s.swapped, m), logBeta(1 + s.same, 1 + s.swapped)};
    if (s.unseen[0] > 0 || s.unseen[1] > 0) {
        const double top = std::max({w.same, w.swapped, w.mixed});
        w.mixed = top + std::log(0.5 * (s.unseen[0] * std::exp(w.same - top) + s.unseen[1] * std::exp(w.swapped - top) +
                                        (2 - s.unseen[0] - s.unseen[1]) * std::exp(w.mixed - top)));
    }
    if (m.even > 0 && (s.expected[0] > 0 || s.expected[1] > 0)) {
        // How many there are. A piece that is not two genomes passing through may show any number up to what two would leave.
        const double n = s.same + s.swapped, most = std::max(s.expected[0], s.expected[1]);
        constexpr int kParts = 16;
        double any = 0;
        for (int i = 0; i < kParts; ++i) any += std::exp(logCount(n, most * (i + 0.5) / kParts, 1 / m.even)) / kParts;
        any = std::log(any);
        if (s.expected[0] > 0) w.same += logCount(n, s.expected[0], 1 / m.even) - any;
        if (s.expected[1] > 0) w.swapped += logCount(n, s.expected[1], 1 / m.even) - any;
    }
    w.mixed += s.against;
    return w;
}

// How unequal the arms of a place are: natural logarithm of the deeper over the thinner, on the side where that is more. The copies of a
// repeat often fall apart into one and many. Two genomes may be as unequal: how much it says is learned.
double unevenAt(const Chain& c, size_t i) {
    double most = 0;
    for (size_t j = i; j < i + 2; ++j) {
        const Side& s = c.sides[j];
        if (!(s.reads[0] > 0) || !(s.reads[1] > 0)) continue;
        const auto deep = [&](int a) { return std::log((s.depth[a] * s.reads[a] + 1) / s.reads[a]); };      // one read more: an arm may have none
        most = std::max(most, std::fabs(deep(0) - deep(1)));
    }
    return most;
}
double logOdds(double p) { return std::log(p) - std::log1p(-p); }
double chanceOf(double odds) { return 1 / (1 + std::exp(-std::clamp(odds, -30.0, 30.0))); }      // so that neither reading is ever quite impossible
double mixedAt(const Chain& c, size_t i, const Model& m) {
    const double share = m.mixed[std::clamp(c.sites[i].forked, 0, kKinds - 1)];
    return kMeta && m.unequal ? chanceOf(logOdds(share) + m.uneven * unevenAt(c, i)) : share;
}

struct Grid {
    std::vector<double> depth;      // values of the grid
    int n = 0;
};
Grid gridOf(const Chain& c) {
    std::vector<double> d;
    for (const Side& s : c.sides) for (double x : s.depth) if (x > 0) d.push_back(x);
    Grid g;
    if (d.empty()) return g;
    ::steady::sort(d.begin(), d.end());
    const size_t cut = d.size() / 50;                                   // a few odd arms do not stretch the grid
    const double lo = std::log(d[cut]) - 0.35, hi = std::log(d[d.size() - 1 - cut]) + 0.35;
    g.n = std::clamp(static_cast<int>(std::ceil((hi - lo) / kStep)) + 1, 2, kMaxGrid);
    for (int i = 0; i < g.n; ++i) g.depth.push_back(std::exp(lo + (hi - lo) * i / (g.n - 1)));
    return g;
}

// One chain. The state is (orientation, depth of the deeper genome, depth of the other), orientation 0 = arm 0 is the deeper.
class Solver {
public:
    Solver(const Chain& chain, const Model& model) : c(chain), m(model), K(chain.sites.size()) {
        if (K == 0 || c.sides.size() != K + 1) return;
        g = gridOf(c);
        G = static_cast<size_t>(g.n);
        S = 2 * G * G;
        ok = G > 0;
    }
    bool usable() const { return ok; }

    // From the first side to the last. Returns the log chance of the chain.
    double forward() {
        prior = 1.0 / static_cast<double>(G * (G + 1));      // over orientation and depths, deeper >= other
        logAll = 0;
        L.resize(K + 1);
        fwd.resize(K + 1);
        for (size_t j = 0; j <= K; ++j) sideOf(c.sides[j], L[j]);
        tSame.resize(K); tSwap.resize(K); tMix.resize(K);
        for (size_t i = 0; i < K; ++i) {                      // what the templates say at each place
            const auto [la, lb, lm] = saidAt(c.sites[i], m);
            const double mixed = mixedAt(c, i, m);
            const double top = std::max({la, lb, lm});
            logAll += top;
            tSame[i] = 0.5 * (1 - mixed) * std::exp(la - top);
            tSwap[i] = 0.5 * (1 - mixed) * std::exp(lb - top);
            tMix[i] = mixed * std::exp(lm - top);
        }
        fwd[0].assign(S, 0.0);
        each([&](size_t x, size_t) { fwd[0][x] = prior * L[0][x]; });
        logAll += norm(fwd[0]);
        std::vector<double> f;
        for (size_t i = 0; i < K; ++i) {
            f = fwd[i];
            drift(f);
            std::vector<double>& to = fwd[i + 1];
            to.assign(S, 0.0);
            each([&](size_t x, size_t y) { to[x] = L[i + 1][x] * (tSame[i] * f[x] + tSwap[i] * f[y] + tMix[i] * prior); });
            logAll += norm(to);
        }
        return logAll;
    }

    // back[j]: chance of everything after side j, for each state of side j, up to a factor
    std::vector<Verdict> backward() {
        std::vector<Verdict> out(K);
        back.resize(K + 1);
        back[K].assign(S, 0.0);
        each([&](size_t x, size_t) { back[K][x] = 1; });
        std::vector<double> f, b;
        for (size_t i = K; i-- > 0;) {
            b = back[i + 1];
            for (size_t x = 0; x < S; ++x) b[x] *= L[i + 1][x];
            norm(b);
            f = fwd[i];
            drift(f);
            double same = 0, swap = 0, all = 0;
            each([&](size_t x, size_t y) { same += f[x] * b[x]; swap += f[x] * b[y]; all += b[x]; });
            same *= tSame[i];
            swap *= tSwap[i];
            const double mix = tMix[i] * prior * all, sum = same + swap + mix;
            if (sum > 0) out[i] = {same / sum, swap / sum, mix / sum};
            back[i].assign(S, 0.0);
            each([&](size_t x, size_t y) { back[i][x] = tSame[i] * b[x] + tSwap[i] * b[y]; });
            drift(back[i]);
            each([&](size_t x, size_t) { back[i][x] += mix_(i, all); });
        }
        return out;
    }

    // Side `from` with the sides after it, one after the other, for as long as `on(to, same, swapped)` says so: the chance that
    // nothing but the two genomes passes in between and arm 0 goes on in arm 0, or in arm 1.
    template <typename F> void onward(size_t from, F on) {
        std::vector<double> part[2];                         // by the orientation of side `from`
        double total = 0;
        for (int o = 0; o < 2; ++o) {
            part[o].assign(S, 0.0);
            for (size_t a = 0; a < G; ++a) for (size_t b = 0; b <= a; ++b) {
                part[o][at(o, a, b)] = fwd[from][at(o, a, b)];
                total += fwd[from][at(o, a, b)] * back[from][at(o, a, b)];
            }
        }
        if (!(total > 0)) return;
        std::vector<double> t(S);
        for (size_t j = from + 1; j <= K; ++j) {
            double sum = 0;                                   // of the whole chain up to here, mixed places included
            {
                std::vector<double> f = fwd[j - 1];
                drift(f);
                each([&](size_t x, size_t y) { sum += L[j][x] * (tSame[j - 1] * f[x] + tSwap[j - 1] * f[y] + tMix[j - 1] * prior); });
            }
            if (!(sum > 0)) return;
            double agree[2] = {0, 0}, whole = 0;              // orientation kept, orientation turned
            each([&](size_t x, size_t) { whole += fwd[j][x] * back[j][x]; });
            for (int o = 0; o < 2; ++o) {
                drift(part[o]);
                t.assign(S, 0.0);
                each([&](size_t x, size_t y) { t[x] = L[j][x] * (tSame[j - 1] * part[o][x] + tSwap[j - 1] * part[o][y]) / sum; });
                part[o] = t;
                for (int e = 0; e < 2; ++e) for (size_t a = 0; a < G; ++a) for (size_t b = 0; b <= a; ++b)
                    agree[e == o ? 0 : 1] += part[o][at(e, a, b)] * back[j][at(e, a, b)];
            }
            if (!(whole > 0) || !on(j, agree[0] / whole, agree[1] / whole)) return;
        }
    }

private:
    const Chain& c;
    const Model& m;
    size_t K, G = 0, S = 0;
    Grid g;
    bool ok = false;
    double prior = 0, logAll = 0;
    std::vector<double> tSame, tSwap, tMix, tmp;
    std::vector<std::vector<double>> L, fwd, back;

    size_t at(int o, size_t a, size_t b) const { return (static_cast<size_t>(o) * G + a) * G + b; }
    double mix_(size_t i, double all) const { return tMix[i] * prior * all; }
    // every state, and the same depths with the arms exchanged
    template <typename F> void each(F f) const {
        for (size_t a = 0; a < G; ++a) for (size_t b = 0; b <= a; ++b) { f(at(0, a, b), at(1, a, b)); f(at(1, a, b), at(0, a, b)); }
    }
    static double norm(std::vector<double>& f) {
        double s = 0;
        for (double x : f) s += x;
        if (s > 0) for (double& x : f) x /= s;
        return s > 0 ? std::log(s) : 0.0;
    }
    // chance of the two arms' reads for every state
    void sideOf(const Side& s, std::vector<double>& out) {
        out.assign(S, 0.0);
        const double range = std::log(g.depth.back() / g.depth.front());
        std::vector<double> one[2];
        double odd = 0;
        for (int q = 0; q < 2; ++q) {
            const double n = s.depth[q] * s.reads[q];
            one[q].assign(G, 0.0);
            if (!(s.reads[q] > 0)) continue;                 // no word of its own: the arm says nothing
            for (size_t i = 0; i < G; ++i) one[q][i] = logCount(n, g.depth[i] * s.reads[q], m.spread);
            odd += -std::log(std::max(n, 1.0) * range);      // any depth of the grid, in logarithm
        }
        double top = odd;
        for (size_t a = 0; a < G; ++a) for (size_t b = 0; b <= a; ++b)
            top = std::max(top, std::max(one[0][a] + one[1][b], one[1][a] + one[0][b]));
        logAll += top;
        const double floor = m.odd * std::exp(odd - top);
        for (size_t a = 0; a < G; ++a) for (size_t b = 0; b <= a; ++b) {
            out[at(0, a, b)] = (1 - m.odd) * std::exp(one[0][a] + one[1][b] - top) + floor;
            out[at(1, a, b)] = (1 - m.odd) * std::exp(one[1][a] + one[0][b] - top) + floor;
        }
    }
    // a depth may move one step between two places
    void drift(std::vector<double>& f) {
        tmp.assign(S, 0.0);
        const double d = m.drift;
        for (int o = 0; o < 2; ++o) {
            for (size_t a = 0; a < G; ++a) for (size_t b = 0; b <= a; ++b)
                tmp[at(o, a, b)] = f[at(o, a, b)] * (1 - 2 * d) + d * (a + 1 < G ? f[at(o, a + 1, b)] : f[at(o, a, b)]) +
                                   d * (a > b ? f[at(o, a - 1, b)] : f[at(o, a, b)]);
            for (size_t a = 0; a < G; ++a) for (size_t b = 0; b <= a; ++b)
                f[at(o, a, b)] = tmp[at(o, a, b)] * (1 - 2 * d) + d * (b < a ? tmp[at(o, a, b + 1)] : tmp[at(o, a, b)]) +
                                 d * (b > 0 ? tmp[at(o, a, b - 1)] : tmp[at(o, a, b)]);
        }
    }
};

// `evidence`: only the log chance of the chain is wanted.
std::vector<Verdict> solveOne(const Chain& c, const Model& m, double* evidence = nullptr) {
    Solver s(c, m);
    if (!s.usable()) return std::vector<Verdict>(c.sites.size());
    const double e = s.forward();
    if (evidence) { *evidence = e; return {}; }
    return s.backward();
}

std::vector<Bridge> bridgesOf(const Chain& c, const Model& m, const std::vector<double>& open, double bar) {
    std::vector<Bridge> out;
    Solver s(c, m);
    const size_t K = c.sites.size();
    if (!s.usable() || open.size() != K + 1) return out;
    s.forward();
    s.backward();
    // fewest ends, then fewest open letters, from the first side on
    struct Best { size_t ends = 0; double letters = 0; Bridge last; bool bridged = false; };
    std::vector<Best> best(K + 1);
    for (size_t j = 1; j <= K; ++j) best[j].ends = j;
    std::vector<char> turned;
    std::vector<double> doubt;                                // of each side after side a
    for (size_t a = 0; a < K; ++a) {
        const Best from = best[a];
        if (from.ends + 1 < best[a + 1].ends) best[a + 1] = {from.ends + 1, from.letters, {}, false};
        double letters = from.letters;
        turned.assign(1, 0);                                  // orientation of each side against side a
        doubt.clear();
        s.onward(a, [&](size_t j, double same, double swapped) {
            turned.push_back(swapped > same);
            const double sure = std::max(same, swapped);
            Best& to = best[j];
            if (sure >= bar && (from.ends < to.ends || (from.ends == to.ends && letters < to.letters))) {
                to = {from.ends, letters, {a, j, {}, doubt, sure}, true};
                for (size_t q = 1; q < turned.size(); ++q) to.last.swapped.push_back(turned[q] != turned[q - 1]);
            }
            letters += open[j];
            doubt.push_back(std::max(0.0, 1.0 - sure));
            return open[j] >= 0 && same + swapped >= bar;
        });
    }
    for (size_t j = K; j > 0;) {
        if (best[j].bridged) { out.push_back(best[j].last); j = best[j].last.from; } else --j;
    }
    std::reverse(out.begin(), out.end());
    return out;
}

}  // namespace

double notInside(double seen, double due, double noise, double even) {
    if (!(due > 0) || !(noise > 0) || !(even > 0)) return 0;
    return std::max(0.0, logCount(seen, noise * due, 1 / even) - logCount(seen, due, 1 / even));
}

double readsBehind(double n, double r) {
    n = std::max(1.0, n);
    r = std::max(1.0, r);
    const double m = std::floor(std::min(n, r)) - 1;                     // words that share a read with a given one
    const double both = n * m - (1 + n / r) * m * (m + 1) / 2 + m * (m + 1) * (2 * m + 1) / (6 * r);
    return n * n / (n + 2 * both);
}

template <typename F> static void eachChain(const std::vector<Chain>& chains, int threads, F f) {
    std::vector<size_t> order(chains.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return chains[a].sites.size() > chains[b].sites.size(); });
    shares::parallel(order.size(), threads, [&](size_t q) { f(order[q]); });
}

std::vector<std::vector<Verdict>> solve(const std::vector<Chain>& chains, const Model& m, int threads) {
    std::vector<std::vector<Verdict>> out(chains.size());
    eachChain(chains, threads, [&](size_t c) { out[c] = solveOne(chains[c], m); });
    return out;
}

std::vector<std::vector<Bridge>> bridges(const std::vector<Chain>& chains, const Model& m, const std::vector<std::vector<double>>& open,
                                         double bar, int threads) {
    std::vector<std::vector<Bridge>> out(chains.size());
    eachChain(chains, threads, [&](size_t c) { out[c] = bridgesOf(chains[c], m, open[c], bar); });
    return out;
}

// Share of mixed pieces of every kind, from the templates alone. Where none reach across, all three readings are
// equally likely and the place says nothing. Nothing seen of a kind: one half, which decides nothing.
// Without TESSERACT_STRAIN_UNEQUAL: one share for all pieces of a kind, however unequal their arms.
static void learnShares(const std::vector<Chain>& chains, Model& m) {
    for (int it = 0; it < 50; ++it) {
        double mixed[kKinds] = {0, 0, 0}, seen[kKinds] = {0, 0, 0};
        for (const Chain& c : chains) for (const Site& s : c.sites) {
            if (!(s.same + s.swapped > 0)) continue;
            const int k = std::clamp(s.forked, 0, kKinds - 1);
            const auto [la, lb, lm] = saidAt(s, m);
            const double top = std::max({la, lb, lm});
            const double two = 0.5 * (1 - m.mixed[k]) * (std::exp(la - top) + std::exp(lb - top)), more = m.mixed[k] * std::exp(lm - top);
            // a single template cannot tell the readings apart; count each place by how much it can
            const double n = s.same + s.swapped, weight = (n - 1) / (n + 1) * (1 - 0.5 * (s.unseen[0] + s.unseen[1]));
            mixed[k] += weight * more / (two + more);
            seen[k] += weight;
        }
        double moved = 0;
        for (int k = 0; k < kKinds; ++k) {
            const double now = (mixed[k] + 1) / (seen[k] + 2);
            moved = std::max(moved, std::fabs(now - m.mixed[k]));
            m.mixed[k] = now;
        }
        if (moved < 1e-5) break;
    }
}

// Share of mixed pieces of every kind, and how it grows with unequal arms, from the templates alone. Where none reach across, all three
// readings are equally likely and the place says nothing. Nothing seen of a kind: one half, which decides nothing.
static void learnMixed(const std::vector<Chain>& chains, Model& m) {
    struct Seen { int kind; double uneven, weight, two, more; };             // how likely its templates are with two genomes, and with more
    std::vector<Seen> all;
    for (const Chain& c : chains) for (size_t i = 0; i < c.sites.size(); ++i) {
        const Site& s = c.sites[i];
        const double n = s.same + s.swapped;
        if (!(n > 0)) continue;
        const auto [la, lb, lm] = saidAt(s, m);
        const double top = std::max({la, lb, lm});
        // a single template cannot tell the readings apart; count each place by how much it can
        all.push_back({std::clamp(s.forked, 0, kKinds - 1), unevenAt(c, i), (n - 1) / (n + 1) * (1 - 0.5 * (s.unseen[0] + s.unseen[1])),
                       0.5 * (std::exp(la - top) + std::exp(lb - top)), std::exp(lm - top)});
    }
    // Newton's steps uphill in the log odds of each kind and in what unequal arms add to them.
    double at[kKinds], more = m.uneven;
    for (int k = 0; k < kKinds; ++k) at[k] = logOdds(m.mixed[k]);
    for (int it = 0; it < 200; ++it) {
        double up[kKinds], bend[kKinds], cross[kKinds], upMore = 0, bendMore = 0, moved = 0;
        for (int k = 0; k < kKinds; ++k) {                                   // one of either sort beforehand
            const double p = chanceOf(at[k]);
            up[k] = 1 - 2 * p;
            bend[k] = 2 * p * (1 - p);
            cross[k] = 0;
        }
        for (const Seen& s : all) {
            const double p = chanceOf(at[s.kind] + more * s.uneven), g = s.weight * (p * s.more / (p * s.more + (1 - p) * s.two) - p), h = s.weight * p * (1 - p);
            up[s.kind] += g;
            upMore += g * s.uneven;
            bend[s.kind] += h;
            cross[s.kind] += h * s.uneven;
            bendMore += h * s.uneven * s.uneven;
        }
        const double whole = bendMore;
        for (int k = 0; k < kKinds; ++k) { upMore -= cross[k] / bend[k] * up[k]; bendMore -= cross[k] / bend[k] * cross[k]; }
        // unequal arms never make it less likely; nothing learned where all places are equally unequal
        const double add = bendMore > 1e-9 * whole ? std::max(std::clamp(upMore / bendMore, -1.0, 1.0), -more) : 0;
        for (int k = 0; k < kKinds; ++k) {
            const double by = std::clamp((up[k] - cross[k] * add) / bend[k], -1.0, 1.0);
            at[k] = std::clamp(at[k] + by, -14.0, 14.0);                     // one in a million: only keeps the formulas valid
            moved = std::max(moved, std::fabs(by));
        }
        more += add;
        if (std::max(moved, std::fabs(add)) < 1e-4) break;
    }
    for (int k = 0; k < kKinds; ++k) m.mixed[k] = chanceOf(at[k]);
    m.uneven = more;
}

Model learn(const std::vector<Chain>& all, int threads, double even, bool unequal) {
    std::vector<Chain> chains = all;
    for (Chain& c : chains) for (Site& s : c.sites) s.against = 0;
    Model m;
    m.even = even;
    m.unequal = kMeta && unequal;
    for (const Chain& c : chains) m.sites += c.sites.size();
    if (m.sites == 0) return m;
    auto weigh = [&](Model& x) {
        if (m.unequal) learnMixed(chains, x); else learnShares(chains, x);
        std::vector<double> e(chains.size(), 0.0);
        eachChain(chains, threads, [&](size_t c) { solveOne(chains[c], x, &e[c]); });
        x.evidence = 0;
        for (double v : e) x.evidence += v;
    };
    weigh(m);
    // Uphill in one value at a time, with ever smaller steps. The bounds only keep the formulas valid.
    struct Knob { double Model::*value; double least, most; };
    const Knob knobs[] = {{&Model::spread, 1e-4, 1}, {&Model::noise, 1e-4, 0.3}, {&Model::odd, 1e-4, 0.5}, {&Model::drift, 1e-4, 0.3}};
    for (const double step : {4.0, 2.0, 1.4}) for (const Knob& k : knobs) for (const double way : {step, 1 / step}) {
        bool any = false;
        for (;;) {
            Model x = m;
            x.*k.value = std::clamp(m.*k.value * way, k.least, k.most);
            if (x.*k.value == m.*k.value) break;
            weigh(x);
            if (!(x.evidence > m.evidence + 1e-6)) break;
            m = x;
            any = true;
        }
        if (any) break;
    }
    return m;
}

}  // namespace strainphase
}  // namespace ts
