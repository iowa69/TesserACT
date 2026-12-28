// Shared pieces: see shared_flow.h.
#include "shared_flow.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <set>

#include "kmer.h"
#include "steady_sort.h"
#include "util.h"
#include "word_tables.h"

namespace ts {
namespace sharedflow {

namespace {

const double kNever = -std::numeric_limits<double>::infinity();
constexpr int kTurns = 500;            // of the fit; what is then still open is known and counts against the proof
constexpr size_t kFlows = 4096;        // ways through one piece; beyond, the piece is left alone
constexpr int kLoops = 3;              // arms of one piece that come back to it; beyond, the piece is left alone

// ---------------------------------------------------------------------------------------------------------------------
// The table of a piece as flows that cannot be negative, and the counts they explain.

// One way through the piece or beside it. An arm that comes back ties what goes into it to what comes out of it, so the
// flows that are free are whole ways: in by an arm (or from where the graph has nothing), round by arms that come back,
// out by an arm (or to where the graph has nothing); and ways that go round for ever.
struct Way {
    std::vector<std::pair<int, int>> cells;   // (entry, exit) of every pass; the number of entries / exits stands for a hidden arm
    std::vector<int> loops;                   // the arms that come back (as entries), once for every time they are passed
    int asideIn = -1;                         // the entry arm in which this flow is seen and which it leaves past the piece
    int asideOut = -1;                        // the exit arm in which it is seen without having come from the piece
};

struct Lines {
    std::vector<double> seen, places;                          // the counts
    std::vector<std::vector<std::pair<int, double>>> feeds;    // per way: the counts it feeds, and how much
    std::vector<Way> ways;
    std::vector<char> held;                                    // the way goes where the graph has nothing, and a stray count holds it
    int counts = 0;                                            // the first lines: the piece and its arms
};

struct Layout {
    int R = 0, K = 0;
    int body = -1, far = -1, strayIn = -1, strayOut = -1, asideIn = -1, asideOut = -1;
    std::vector<int> entryLine, exitLine, loopOf;              // loopOf[i]: the exit that is entry i again, or -1
    bool hiddenIn = false, hiddenOut = false;
    double errIn = 0, errOut = 0, errAside = 0;
};

void feed(const Piece& p, const Layout& L, Lines& m, const Way& w) {
    std::vector<std::pair<int, double>> f;
    auto add = [&](int line, double weight) { if (line >= 0 && weight > 0) f.push_back({line, weight}); };
    const double passes = static_cast<double>(w.cells.size());
    add(L.body, passes);
    add(L.far, passes);
    double hiddenIn = 0, hiddenOut = 0, realIn = 0, realOut = 0;
    std::vector<double> in(static_cast<size_t>(L.R), 0), out(static_cast<size_t>(L.K), 0);
    for (const auto& c : w.cells) {
        if (c.first < L.R) { ++realIn; if (L.loopOf[static_cast<size_t>(c.first)] < 0) ++in[static_cast<size_t>(c.first)]; } else ++hiddenIn;
        if (c.second < L.K) { ++realOut; if (p.back[static_cast<size_t>(c.second)] < 0) ++out[static_cast<size_t>(c.second)]; } else ++hiddenOut;
    }
    for (int i : w.loops) ++in[static_cast<size_t>(i)];
    const bool beside = w.loops.empty();
    if (beside && w.asideIn >= 0) ++in[static_cast<size_t>(w.asideIn)];
    if (beside && w.asideOut >= 0) ++out[static_cast<size_t>(w.asideOut)];
    for (int i = 0; i < L.R; ++i) add(L.entryLine[static_cast<size_t>(i)], in[static_cast<size_t>(i)]);
    for (int j = 0; j < L.K; ++j) add(L.exitLine[static_cast<size_t>(j)], out[static_cast<size_t>(j)]);
    add(L.strayIn, hiddenIn + L.errIn * passes);
    add(L.strayOut, hiddenOut + L.errOut * passes);
    const bool turnsIn = w.asideIn >= 0, turnsOut = w.asideOut >= 0;
    const bool seenIn = turnsIn && !p.entryOpen[static_cast<size_t>(w.asideIn)], seenOut = turnsOut && !p.exitOpen[static_cast<size_t>(w.asideOut)];
    add(L.asideIn, (seenIn ? 1.0 : 0.0) + L.errAside * (realIn + (turnsIn ? 1.0 : 0.0)));
    add(L.asideOut, (seenOut ? 1.0 : 0.0) + L.errAside * (realOut + (turnsOut ? 1.0 : 0.0)));
    m.held.push_back((hiddenIn > 0 && L.strayIn >= 0) || (hiddenOut > 0 && L.strayOut >= 0) || (seenIn && L.asideIn >= 0) || (seenOut && L.asideOut >= 0));
    m.feeds.push_back(std::move(f));
    m.ways.push_back(w);
}

Layout layLines(const Piece& p, double error, Lines& m) {
    Layout L;
    L.R = static_cast<int>(p.entry.size());
    L.K = static_cast<int>(p.exit.size());
    auto line = [&](double seen, double places) { m.seen.push_back(seen); m.places.push_back(places); return static_cast<int>(m.seen.size()) - 1; };
    L.body = line(p.body.seen, p.body.places);
    if (p.bodyFar.places > 0) L.far = line(p.bodyFar.seen, p.bodyFar.places);
    L.entryLine.assign(static_cast<size_t>(L.R), -1);
    L.exitLine.assign(static_cast<size_t>(L.K), -1);
    L.loopOf.assign(static_cast<size_t>(L.R), -1);
    for (int j = 0; j < L.K; ++j) if (p.back[static_cast<size_t>(j)] >= 0) L.loopOf[static_cast<size_t>(p.back[static_cast<size_t>(j)])] = j;
    for (int i = 0; i < L.R; ++i) if (p.entry[static_cast<size_t>(i)].places > 0) L.entryLine[static_cast<size_t>(i)] = line(p.entry[static_cast<size_t>(i)].seen, p.entry[static_cast<size_t>(i)].places);
    for (int j = 0; j < L.K; ++j)
        if (p.back[static_cast<size_t>(j)] < 0 && p.exit[static_cast<size_t>(j)].places > 0) L.exitLine[static_cast<size_t>(j)] = line(p.exit[static_cast<size_t>(j)].seen, p.exit[static_cast<size_t>(j)].places);
    m.counts = static_cast<int>(m.seen.size());
    auto counted = [](const Stray& s) { return !s.blind && s.places > 0; };
    auto stray = [&](const Stray& s) { return counted(s) && s.letters > 0 ? line(s.seen, s.places) : -1; };
    L.strayIn = stray(p.strayIn);
    L.strayOut = stray(p.strayOut);
    L.asideIn = stray(p.asideIn);
    L.asideOut = stray(p.asideOut);
    L.hiddenIn = !counted(p.strayIn) || p.strayIn.letters > 0;
    L.hiddenOut = !counted(p.strayOut) || p.strayOut.letters > 0;
    L.errIn = error * p.strayIn.letters / 3.0;
    L.errOut = error * p.strayOut.letters / 3.0;
    L.errAside = error;
    return L;
}

// Every way through the piece. `row` > 0: only what one molecule does that holds the piece `row` times in a row.
Lines lay(const Piece& p, double error, int row = 0) {
    Lines m;
    const Layout L = layLines(p, error, m);
    std::vector<int> starts, ends, loops;
    for (int i = 0; i < L.R; ++i) (L.loopOf[static_cast<size_t>(i)] < 0 ? starts : loops).push_back(i);
    if (L.hiddenIn) starts.push_back(L.R);
    for (int j = 0; j < L.K; ++j) if (p.back[static_cast<size_t>(j)] < 0) ends.push_back(j);
    if (L.hiddenOut) ends.push_back(L.K);
    if (row > 0) {
        const int c = loops.front(), back = L.loopOf[static_cast<size_t>(c)];
        for (int s : starts) for (int t : ends) {
            Way w;
            w.cells = {{s, back}, {c, t}};
            w.loops.assign(static_cast<size_t>(row - 1), c);
            for (int lap = 2; lap < row; ++lap) w.cells.push_back({c, back});
            feed(p, L, m, w);
        }
        Way through;                                  // seen in the arm that comes back, and no part of the piece
        through.loops = {c};
        through.asideIn = c;
        through.asideOut = back;
        feed(p, L, m, through);
    } else {
        for (int s : starts) for (int t : ends) { Way w; w.cells = {{s, t}}; feed(p, L, m, w); }
        std::vector<int> seq;
        std::vector<char> used(static_cast<size_t>(L.R), 0);
        const std::vector<int> none{-1};
        auto walk = [&](auto&& self) -> void {
            if (m.ways.size() > kFlows) return;
            if (!seq.empty()) {
                std::vector<std::pair<int, int>> inner;
                for (size_t a = 0; a + 1 < seq.size(); ++a) inner.push_back({seq[a], L.loopOf[static_cast<size_t>(seq[a + 1])]});
                const int first = L.loopOf[static_cast<size_t>(seq.front())], last = seq.back();
                for (size_t s = 0; s <= starts.size(); ++s) for (size_t t = 0; t <= ends.size(); ++t) {
                    Way w;
                    w.loops = seq;
                    w.cells = inner;
                    if (s < starts.size()) w.cells.push_back({starts[s], first}); else w.asideOut = first;
                    if (t < ends.size()) w.cells.push_back({last, ends[t]}); else w.asideIn = last;
                    feed(p, L, m, w);
                }
                if (seq.front() == *std::min_element(seq.begin(), seq.end())) {      // round for ever; every ring once
                    Way w;
                    w.loops = seq;
                    w.cells = inner;
                    w.cells.push_back({last, first});
                    feed(p, L, m, w);
                }
            }
            for (int c : loops) if (!used[static_cast<size_t>(c)]) {
                used[static_cast<size_t>(c)] = 1;
                seq.push_back(c);
                self(self);
                seq.pop_back();
                used[static_cast<size_t>(c)] = 0;
            }
        };
        walk(walk);
    }
    for (int i = 0; i < L.R; ++i) if (L.loopOf[static_cast<size_t>(i)] < 0) { Way w; w.asideIn = i; feed(p, L, m, w); }
    for (int j = 0; j < L.K; ++j) if (p.back[static_cast<size_t>(j)] < 0) { Way w; w.asideOut = j; feed(p, L, m, w); }
    return m;
}

// The flows that explain the counts best. Counts are Poisson, their means sums of flows that cannot be negative: the
// likelihood has one top. Newton's steps lead there; a step that does not gain is held back more and tried again.
// `slack` is a ceiling for what a better table could still gain (the likelihood is concave, so its slopes bound it),
// and a fit that was stopped early cannot make a proof.
struct Fit {
    bool can = true;            // false: a count is positive and no flow is left to feed it
    double logl = 0, slack = 0;
    std::vector<double> flow;
};

Fit best(const Lines& m, const std::vector<char>& off, double fine) {
    const size_t F = m.ways.size(), O = m.seen.size();
    Fit r;
    r.flow.assign(F, 0);
    std::vector<double> reach(F, 0), mean(O, 0), slope(F, 0);
    std::vector<char> fed(O, 0);
    std::vector<size_t> on;
    double total = 0;
    for (size_t o = 0; o < O; ++o) total += m.seen[o];
    for (size_t f = 0; f < F; ++f) {
        if (off[f]) continue;
        for (const auto& t : m.feeds[f]) reach[f] += m.places[static_cast<size_t>(t.first)] * t.second;
        if (!(reach[f] > 0)) continue;
        on.push_back(f);
        for (const auto& t : m.feeds[f]) fed[static_cast<size_t>(t.first)] = 1;
    }
    for (size_t o = 0; o < O; ++o) if (m.seen[o] > 0 && !fed[o]) { r.can = false; r.logl = kNever; return r; }
    if (on.empty() || !(total > 0)) return r;
    for (size_t f : on) r.flow[f] = total / (reach[f] * static_cast<double>(on.size()));
    auto means = [&](const std::vector<double>& flow, std::vector<double>& out) {
        std::fill(out.begin(), out.end(), 0.0);
        for (size_t f : on) if (flow[f] > 0) for (const auto& t : m.feeds[f]) out[static_cast<size_t>(t.first)] += t.second * flow[f];
    };
    auto likelihood = [&](const std::vector<double>& mu) {
        double l = 0;
        for (size_t o = 0; o < O; ++o) {
            const double expect = m.places[o] * mu[o];
            if (m.seen[o] > 0) { if (!(expect > 0)) return kNever; l += m.seen[o] * std::log(expect); }
            l -= expect;
        }
        return l;
    };
    // every flow by the same factor, so that as many templates are expected as were seen: never worse
    auto level = [&](std::vector<double>& flow, std::vector<double>& mu) {
        double expect = 0;
        for (size_t o = 0; o < O; ++o) expect += m.places[o] * mu[o];
        if (!(expect > 0)) return;
        for (size_t f : on) flow[f] *= total / expect;
        for (size_t o = 0; o < O; ++o) mu[o] *= total / expect;
    };
    const size_t n = on.size();
    std::vector<double> h(n * n), low(n * n), step(n), trial(F, 0), trialMean(O, 0), curve(O, 0);
    means(r.flow, mean);
    level(r.flow, mean);
    r.logl = likelihood(mean);
    double damp = 1e-6;                           // Newton's step, held back as far as it has to be: at the far end a small step uphill
    for (int turn = 0;; ++turn) {
        // the slope of the likelihood along every flow; at the top none is positive, and none is negative where the flow is not zero
        double worst = 0;
        for (size_t f : on) {
            double g = 0;
            for (const auto& t : m.feeds[f]) {
                const size_t o = static_cast<size_t>(t.first);
                g += t.second * ((m.seen[o] > 0 ? m.seen[o] / std::max(mean[o], 1e-300) : 0.0) - m.places[o]);
            }
            slope[f] = g;
            worst = std::max(worst, g / reach[f]);
        }
        r.slack = worst * total;
        if (r.slack <= fine || turn >= kTurns) break;
        std::vector<size_t> open;                 // the flows that are not held at zero
        for (size_t f : on) if (r.flow[f] > 1e-12 * total / reach[f] || slope[f] > 0) open.push_back(f);
        const size_t q = open.size();
        if (q == 0) break;
        for (size_t o = 0; o < O; ++o) curve[o] = m.seen[o] > 0 ? m.seen[o] / std::max(mean[o] * mean[o], 1e-300) : 0.0;
        for (size_t a = 0; a < q; ++a) for (size_t b = a; b < q; ++b) {
            double x = 0;
            for (const auto& s : m.feeds[open[a]]) for (const auto& t : m.feeds[open[b]]) if (s.first == t.first) x += s.second * t.second * curve[static_cast<size_t>(s.first)];
            h[a * q + b] = h[b * q + a] = x;
        }
        bool moved = false;
        for (int attempt = 0; attempt < 60 && !moved; ++attempt, damp *= 10) {
            for (size_t a = 0; a < q; ++a) for (size_t b = 0; b <= a; ++b) {
                // Cholesky of the curvature, its diagonal raised by `damp` (and by the places, where no count curves it)
                double x = h[a * q + b];
                if (a == b) x += damp * (h[a * q + a] + reach[open[a]] * reach[open[a]] / total) + 1e-300;
                for (size_t c = 0; c < b; ++c) x -= low[a * q + c] * low[b * q + c];
                low[a * q + b] = a == b ? std::sqrt(std::max(x, 1e-300)) : x / low[b * q + b];
            }
            for (size_t a = 0; a < q; ++a) { double x = slope[open[a]]; for (size_t c = 0; c < a; ++c) x -= low[a * q + c] * step[c]; step[a] = x / low[a * q + a]; }
            for (size_t a = q; a-- > 0;) { double x = step[a]; for (size_t c = a + 1; c < q; ++c) x -= low[c * q + a] * step[c]; step[a] = x / low[a * q + a]; }
            trial = r.flow;
            for (size_t a = 0; a < q; ++a) trial[open[a]] = std::max(0.0, r.flow[open[a]] + step[a]);
            means(trial, trialMean);
            level(trial, trialMean);
            const double l = likelihood(trialMean);
            if (l > r.logl) { r.flow = trial; mean = trialMean; r.logl = l; moved = true; }
        }
        if (moved) { damp = std::max(1e-9, damp / 100); continue; }
        break;                                    // nothing moves any more: what the slopes still promise stays in `slack`
    }
    return r;
}

// The same counts with no law between them: the piece (each of its ends) and every arm has a flow of its own, and what
// strays is hidden or error. What a table explains worse than this is its misfit.
double freeFit(const Piece& p, double error) {
    Lines m;
    const Layout L = layLines(p, error, m);
    auto way = [&](std::vector<std::pair<int, double>> f) {
        std::vector<std::pair<int, double>> kept;
        for (const auto& t : f) if (t.first >= 0 && t.second > 0) kept.push_back(t);
        m.feeds.push_back(kept);
        m.ways.push_back(Way());
        m.held.push_back(0);
    };
    way({{L.body, 1.0}, {L.strayIn, L.errIn}, {L.strayOut, L.errOut}});
    way({{L.far, 1.0}});
    for (int i = 0; i < L.R; ++i) way({{L.entryLine[static_cast<size_t>(i)], 1.0}, {L.asideIn, L.errAside}, {L.loopOf[static_cast<size_t>(i)] >= 0 ? L.asideOut : -1, L.errAside}});
    for (int j = 0; j < L.K; ++j) way({{L.exitLine[static_cast<size_t>(j)], 1.0}, {L.asideOut, L.errAside}});
    for (int line : {L.strayIn, L.strayOut, L.asideIn, L.asideOut}) way({{line, 1.0}});
    return best(m, std::vector<char>(m.ways.size(), 0), 1e-6).logl;
}

// The sums the counts of the piece and its arms have to obey: their number less the rank of the ways that are free.
int lawsOf(const Lines& m) {
    const size_t rows = static_cast<size_t>(m.counts);
    std::vector<std::vector<double>> a;
    for (size_t f = 0; f < m.ways.size(); ++f) {
        if (m.held[f]) continue;
        std::vector<double> col(rows, 0);
        bool any = false;
        for (const auto& t : m.feeds[f]) if (t.first < m.counts && m.places[static_cast<size_t>(t.first)] > 0) { col[static_cast<size_t>(t.first)] = t.second; any = true; }
        if (any) a.push_back(col);
    }
    size_t rank = 0, lines = 0;
    for (size_t o = 0; o < rows; ++o) lines += m.places[o] > 0;
    for (size_t o = 0; o < rows && rank < a.size(); ++o) {
        size_t pick = rank;
        for (size_t c = rank; c < a.size(); ++c) if (std::fabs(a[c][o]) > std::fabs(a[pick][o])) pick = c;
        if (std::fabs(a[pick][o]) < 1e-9) continue;
        std::swap(a[rank], a[pick]);
        for (size_t c = rank + 1; c < a.size(); ++c) {
            const double by = a[c][o] / a[rank][o];
            if (by != 0) for (size_t q = 0; q < rows; ++q) a[c][q] -= by * a[rank][q];
        }
        ++rank;
    }
    return static_cast<int>(lines - std::min(lines, rank));
}

// Share of a chi-square with `df` degrees of freedom above x.
double tail(int df, double x) {
    if (!(x > 0)) return 1;
    const double z = x / 2;
    double q, term;
    int twice;                                  // twice the shape reached
    if (df % 2) { q = std::erfc(std::sqrt(z)); term = std::sqrt(z) * std::exp(-z) / std::sqrt(3.14159265358979323846) * 2; twice = 1; }
    else { q = std::exp(-z); term = z * std::exp(-z); twice = 2; }
    for (; twice < df; twice += 2) {            // Q(a + 1, z) = Q(a, z) + z^a e^-z / Gamma(a + 1)
        q += term;
        term *= z / (twice / 2.0 + 1);
    }
    return std::min(1.0, q);
}

// Chance of `seen` or more where `mean` are expected.
double atLeast(double seen, double mean) {
    if (!(seen > 0)) return 1;
    if (!(mean > 0)) return 0;
    double term = std::exp(-mean), below = 0;
    for (int i = 0; i < seen; ++i) { below += term; term *= mean / (i + 1); }
    return std::max(0.0, 1 - below);
}

// Chance of `seen` or fewer where `mean` are expected.
double atMost(double seen, double mean) {
    if (!(mean > 0)) return 1;
    double term = std::exp(seen * std::log(mean) - mean - std::lgamma(seen + 1)), sum = 0;
    for (double i = seen; i >= 0 && term > 1e-18 * sum; --i) { sum += term; term *= i / mean; }
    return std::min(1.0, sum);
}

// The largest mean that still shows `seen` or fewer once in a hundred and one times: what a count leaves room for.
double meanAtMost(double seen) {
    const double want = 1 / (1 + kOdds);
    double lo = seen, hi = seen + 1;
    while (atMost(seen, hi) > want) hi = 2 * hi + 1;
    for (int i = 0; i < 100; ++i) {
        const double mid = 0.5 * (lo + hi);
        (atMost(seen, mid) > want ? lo : hi) = mid;
    }
    return hi;
}

// A piece whose lists are all as long as its arms.
Piece whole(Piece p) {
    const size_t R = p.entry.size(), K = p.exit.size();
    p.back.resize(K, -1);
    p.entryOpen.resize(R, 0);
    p.exitOpen.resize(K, 0);
    p.entryTies.resize(R, 0);
    p.exitTies.resize(K, 0);
    p.entryWords.resize(R, 0);
    p.exitWords.resize(K, 0);
    return p;
}

}  // namespace

double misfit(const Piece& given, double error, int* laws) {
    const Piece p = whole(given);
    if (!(p.body.places > 0)) return 0;
    const Lines m = lay(p, error);
    if (laws) *laws = lawsOf(m);
    const Fit f = best(m, std::vector<char>(m.ways.size(), 0), 1e-4);
    if (!f.can) return std::numeric_limits<double>::infinity();
    return std::max(0.0, 2 * (freeFit(p, error) - f.logl));
}

Noise learn(std::vector<double> forkMisfits, double error, double word) {
    Noise n;
    n.forks = forkMisfits.size();
    n.error = error;
    n.word = word;
    if (n.forks < kEnough) return n;
    steady::sort(forkMisfits.begin(), forkMisfits.end());
    const size_t N = forkMisfits.size();
    const double median = N % 2 ? forkMisfits[N / 2] : 0.5 * (forkMisfits[N / 2 - 1] + forkMisfits[N / 2]);
    n.wide = std::max(1.0, median / 0.4549364231);              // the median of a chi-square with one degree of freedom
    const double plain = 2 * std::log(kOdds);
    // The share of a Gaussian that lies beyond 100 to 1. The forks obey their law, so the same share of them shows how far
    // this sample's counts stray when nothing is there to be found; what proves has to lie beyond that too.
    const double share = std::erfc(std::sqrt(std::log(kOdds)));
    const size_t beyond = static_cast<size_t>(std::floor(share * static_cast<double>(N)));
    n.stretch = std::max(n.wide, forkMisfits[N - 1 - std::min(beyond, N - 1)] / plain);
    n.bar = plain * n.stretch;
    return n;
}

double sampleBar(std::vector<double> proofs, size_t asked, const Noise& n) {
    const double never = std::numeric_limits<double>::infinity();
    if (!(n.bar > 0)) return never;
    steady::sort(proofs.begin(), proofs.end(), [](double a, double b) { return a > b; });
    while (!proofs.empty() && proofs.back() < n.bar) proofs.pop_back();
    if (proofs.empty()) return n.bar;
    // Strays expected at or beyond a proof, were every cell asked empty: a cell that is not needed shows nothing half the
    // time, and else what one law shows at a fork.
    std::vector<double> sum, size;                // blocks of proofs, pooled until the strays per proof no longer fall
    double before = 0;
    for (double x : proofs) {
        const double upto = static_cast<double>(asked) * 0.5 * tail(1, x / n.stretch);
        sum.push_back(std::max(0.0, upto - before));
        size.push_back(1);
        before = upto;
        while (sum.size() > 1 && sum[sum.size() - 2] * size.back() > sum.back() * size[size.size() - 2]) {
            sum[sum.size() - 2] += sum.back();
            size[size.size() - 2] += size.back();
            sum.pop_back();
            size.pop_back();
        }
    }
    size_t held = 0;
    for (size_t b = 0; b < sum.size() && sum[b] <= size[b] / (1 + kOdds); ++b) held += static_cast<size_t>(size[b]);
    return held == 0 ? never : held == proofs.size() ? n.bar : std::max(n.bar, proofs[held - 1]);
}

Verdict solve(const Piece& given, const Noise& n) {
    const Piece p = whole(given);
    Verdict v;
    const int R = static_cast<int>(p.entry.size()), K = static_cast<int>(p.exit.size());
    v.table.assign(static_cast<size_t>(R * K), 0);
    v.entryMore.assign(static_cast<size_t>(R), 0);
    v.exitMore.assign(static_cast<size_t>(K), 0);
    if (n.forks < kEnough || !(n.bar > 0) || !(p.body.places > 0)) return v;
    int loops = 0;
    for (int b : p.back) loops += b >= 0;
    if (loops > kLoops) return v;
    const Lines m = lay(p, n.error);
    if (m.ways.size() > kFlows) return v;
    v.decided = true;
    const size_t F = m.ways.size();
    const double fine = n.bar / 2000;                          // a thousandth of the log likelihood ratio asked for
    const Fit all = best(m, std::vector<char>(F, 0), fine);
    v.laws = lawsOf(m);
    const double share = std::erfc(std::sqrt(std::log(kOdds)));
    v.misfit = all.can ? std::max(0.0, 2 * (freeFit(p, n.error) - all.logl)) : std::numeric_limits<double>::infinity();
    v.fits = all.can && (v.laws == 0 || tail(v.laws, v.misfit / n.stretch) >= share);
    double flowAll = 0;
    for (size_t f = 0; f < F; ++f) for (const auto& c : m.ways[f].cells) {
        flowAll += all.flow[f];
        if (c.first < R && c.second < K) v.table[static_cast<size_t>(c.first * K + c.second)] += all.flow[f]; else v.hidden += all.flow[f];
    }
    if (!v.fits) { v.reading = "no table fits"; return v; }

    // twice the log likelihood ratio against the best table in which the ways `drop` names do not exist
    auto against = [&](auto&& drop) {
        std::vector<char> off(F, 0);
        for (size_t f = 0; f < F; ++f) off[f] = drop(m.ways[f]) ? 1 : 0;
        const Fit w = best(m, off, fine);
        return w.can ? 2 * (all.logl - w.logl - w.slack) : std::numeric_limits<double>::infinity();
    };
    auto uses = [](const Way& w, int i, int j) { for (const auto& c : w.cells) if (c.first == i && c.second == j) return true; return false; };
    std::vector<char> proven(static_cast<size_t>(R * K), 0);
    for (int i = 0; i < R; ++i) for (int j = 0; j < K; ++j) {
        const double flow = v.table[static_cast<size_t>(i * K + j)];
        if (!(flow > 1e-6 * flowAll)) continue;
        const double proof = against([&](const Way& w) { return uses(w, i, j); });
        if (proof >= n.bar) { v.proven.push_back({i, j, flow / flowAll, proof}); proven[static_cast<size_t>(i * K + j)] = 1; }
    }

    // One molecule that holds the piece several times in a row: in by one arm, round by the arm that comes back, out by one arm.
    if (loops == 1) {
        int c = 0;
        for (int j = 0; j < K; ++j) if (p.back[static_cast<size_t>(j)] >= 0) c = p.back[static_cast<size_t>(j)];
        double round = 0;
        for (size_t f = 0; f < F; ++f) round += all.flow[f] * static_cast<double>(std::count(m.ways[f].loops.begin(), m.ways[f].loops.end(), c));
        const double past = flowAll - round;                  // passes that do not come from the arm
        if (past > 1e-6 * flowAll) {
            const int near = static_cast<int>(std::min(1e6, std::floor(flowAll / past)));
            double top = kNever;
            v.rowProof = std::numeric_limits<double>::infinity();
            for (int row = std::max(2, near - 1); row <= near + 2; ++row) {
                const Lines t = lay(p, n.error, row);
                const Fit w = best(t, std::vector<char>(t.ways.size(), 0), fine);
                if (!w.can) continue;
                const double against = 2 * (all.logl - w.logl - w.slack);
                v.rowProof = std::min(v.rowProof, against);
                if (against < n.bar && w.logl > top) { top = w.logl; v.row = row; }
            }
        }
    }

    // Does an arm bring more than its proven passes? Without a proven pass: do its templates go on into the piece at all?
    const double strayed = n.word * std::max(n.error, n.errorMost) * flowAll;   // templates that tie an arm to the piece by an error, at most
    for (int i = 0; i < R; ++i) {
        bool passed = false;
        for (const Pass& x : v.proven) passed = passed || x.entry == i;
        if (!passed) { v.entryMore[static_cast<size_t>(i)] = atLeast(p.entryTies[static_cast<size_t>(i)], strayed) <= 1 / (1 + kOdds); continue; }
        v.entryMore[static_cast<size_t>(i)] = against([&](const Way& w) {
            for (const auto& x : w.cells) if (x.first == i && (x.second >= K || !proven[static_cast<size_t>(i * K + x.second)])) return true;
            return false;
        }) >= n.bar;
    }
    for (int j = 0; j < K; ++j) {
        bool passed = false;
        for (const Pass& x : v.proven) passed = passed || x.exit == j;
        if (!passed) { v.exitMore[static_cast<size_t>(j)] = atLeast(p.exitTies[static_cast<size_t>(j)], strayed) <= 1 / (1 + kOdds); continue; }
        v.exitMore[static_cast<size_t>(j)] = against([&](const Way& w) {
            for (const auto& x : w.cells) if (x.second == j && (x.first >= R || !proven[static_cast<size_t>(x.first * K + j)])) return true;
            return false;
        }) >= n.bar;
    }

    if (v.row > 0) v.reading = "may be one molecule, " + std::to_string(v.row) + " in a row";
    else if (v.proven.empty()) v.reading = "open";
    else {
        bool lap = false, straight = false;
        for (const Pass& x : v.proven) (p.back[static_cast<size_t>(x.exit)] == x.entry ? lap : straight) = true;
        v.reading = lap && straight ? "ring and passes" : lap ? "ring" : loops ? "passes beside an arm that comes back" : "passes";
    }
    return v;
}

// ---------------------------------------------------------------------------------------------------------------------
// The counts: one pass over the reads.

namespace {

constexpr size_t kHeld = size_t{1} << 25;       // words held at most (memory: 32 bytes each)
constexpr uint32_t kGhost = 0x80000000u;        // a word the graph has not: the low bits name its family

inline uint32_t binOf(uint32_t off) {            // every offset its own bin below 256, then sixteen bins to every doubling
    if (off < 256) return off;
    int lg = 31;
    while (!(off >> lg)) --lg;
    return 256 + static_cast<uint32_t>(lg - 8) * 16 + ((off >> (lg - 4)) & 15);
}
inline uint32_t edgeOf(uint32_t bin) {           // the smallest offset of a bin
    if (bin < 256) return bin;
    const uint32_t lg = 8 + (bin - 256) / 16, sub = (bin - 256) % 16;
    return (16 + sub) << (lg - 4);
}

struct Roll {                                    // the words of a text, one after the other
    explicit Roll(int k) : k_(k) {}
    bool push(char c) {
        const int code = baseCode(c);
        if (code < 0) { valid_ = 0; fwd_ = 0; rc_ = 0; return false; }
        fwd_ = pushBack(fwd_, code, k_);
        rc_ = pushFrontRc(rc_, code, k_);
        return ++valid_ >= k_;
    }
    uint64_t key() const { const uint64_t h = kmerHash(fwd_ < rc_ ? fwd_ : rc_); return h ? h : 1; }
    int k_, valid_ = 0;
    Kmer fwd_ = 0, rc_ = 0;
};
uint64_t keyOf(const std::string& word) {
    Roll r(static_cast<int>(word.size()));
    bool whole = false;
    for (char c : word) whole = r.push(c);
    return whole ? r.key() : 0;
}

struct Family {                                  // words the graph has not, at one junction
    uint32_t node = 0;
    uint8_t end = 0, kind = 0;                   // kind 0: past the arms (a hidden arm); 1: past the unitig itself (aside)
    int letters = 0;
    bool control = false;
};

class Counts {
public:
    Counts(const UnitigGraph& g, const SequenceStore& reads, int threads) : g_(g), k_(g.k()) {
        const size_t n = g.nodes.size();
        words_.assign(n, 0);
        for (size_t u = 0; u < n; ++u) if (!g.nodes[u].deleted && g.nodes[u].seq.size() >= static_cast<size_t>(k_)) words_[u] = static_cast<uint32_t>(g.nodes[u].seq.size() - static_cast<size_t>(k_) + 1);
        // every end where the graph forks, and the ends of the arms that meet there
        want_.assign(2 * n, 0);
        for (size_t u = 0; u < n; ++u) for (int e = 0; e < 2; ++e) {
            if (g.nodes[u].deleted || g.nodes[u].ends[e].size() < 2) continue;
            want_[2 * u + static_cast<size_t>(e)] = 1;
            for (const Link& l : g.nodes[u].ends[e]) want_[2 * static_cast<size_t>(l.to) + l.toEnd] = 1;
        }
        // the longest window memory allows, and that enough unitigs fill
        uint32_t longest = 1;
        for (size_t u = 0; u < n; ++u) longest = std::max(longest, words_[u]);
        auto heldAt = [&](uint32_t m) {
            size_t sum = 0;
            for (size_t u = 0; u < n; ++u) {
                const size_t l = want_[2 * u] ? std::min(words_[u], m) : 0, r = want_[2 * u + 1] ? std::min(words_[u], m) : 0;
                sum += std::min<size_t>(words_[u], l + r);
            }
            return sum;
        };
        auto filledAt = [&](uint32_t m) {
            size_t ends = 0;
            for (size_t u = 0; u < n; ++u) if (words_[u] >= m) ends += want_[2 * u] + want_[2 * u + 1];
            return ends;
        };
        uint32_t m = 1;
        while (m < longest) m *= 2;
        while (m > 1 && (heldAt(m) > kHeld || filledAt(m) < kEnough)) m /= 2;
        if (filledAt(m) < kEnough || m < 2) return;
        window = static_cast<int>(m);

        // ---- the table of words
        left_.assign(n, 0);
        right_.assign(n, 0);
        size_t held = 0;
        for (size_t u = 0; u < n; ++u) {
            left_[u] = want_[2 * u] ? std::min(words_[u], m) : 0;
            right_[u] = want_[2 * u + 1] ? std::min(words_[u], m) : 0;
            held += std::min<size_t>(words_[u], static_cast<size_t>(left_[u]) + right_[u]);
        }
        families(m);
        size_t ghosts = 0;
        for (const Family& f : family_) ghosts += static_cast<size_t>(f.letters);
        size_t cap = 1024;
        while (cap < 2 * (held + ghosts)) cap *= 2;
        mask_ = cap - 1;
        keys_.assign(cap, 0);
        vals_.assign(cap, 0);
        cleanL_.reset(new std::atomic<uint32_t>[n]);
        cleanR_.reset(new std::atomic<uint32_t>[n]);
        for (size_t u = 0; u < n; ++u) { cleanL_[u].store(left_[u]); cleanR_[u].store(right_[u]); }
        blind_.reset(new std::atomic<uint8_t>[family_.size() + 1]);
        for (size_t f = 0; f <= family_.size(); ++f) blind_[f].store(0);
        for (size_t u = 0; u < n; ++u) {
            if (!left_[u] && !right_[u]) continue;
            const std::string& s = g.nodes[u].seq;
            Roll r(k_);
            for (size_t p = 0; p < s.size(); ++p) {
                if (!r.push(s[p])) continue;
                const uint32_t at = static_cast<uint32_t>(p + 1 - static_cast<size_t>(k_));
                if (at >= left_[u] && at + right_[u] < words_[u]) continue;
                const size_t slot = put(r.key(), (static_cast<uint64_t>(u) << 32) | at);
                if (slot != kNoSlot) { spoil(vals_[slot]); spoil((static_cast<uint64_t>(u) << 32) | at); }
            }
        }
        words = held;
        for (size_t f = 0; f < family_.size(); ++f) for (const std::string& w : ghostWords(f)) {
            const uint64_t key = keyOf(w);
            if (!key) { blind_[f].store(1); continue; }
            const size_t slot = put(key, (static_cast<uint64_t>(kGhost | static_cast<uint32_t>(f)) << 32));
            if (slot == kNoSlot) continue;
            blind_[f].store(1);                                 // the word stands in the graph, or strays from another junction too
            if (static_cast<uint32_t>(vals_[slot] >> 32) & kGhost) spoil(vals_[slot]);
        }
        // a word that stands in the graph twice says nothing about either place
        eachUnitig(g, threads, [&](uint32_t u) {
            const std::string& s = g.nodes[u].seq;
            Roll r(k_);
            for (size_t p = 0; p < s.size(); ++p) {
                if (!r.push(s[p])) continue;
                const uint64_t mine = (static_cast<uint64_t>(u) << 32) | static_cast<uint32_t>(p + 1 - static_cast<size_t>(k_));
                const size_t slot = find(r.key());
                if (slot == kNoSlot || vals_[slot] == mine) continue;
                spoil(vals_[slot]);
                spoil(mine);
            }
        });

        // ---- the reads
        histAt_.assign(2 * n + 1, 0);
        size_t bins = 0;
        for (size_t u = 0; u < n; ++u) {
            histAt_[2 * u] = bins;
            bins += left_[u] ? binOf(left_[u] - 1) + 1 : 0;
            histAt_[2 * u + 1] = bins;
            bins += right_[u] ? binOf(right_[u] - 1) + 1 : 0;
        }
        histAt_[2 * n] = bins;
        hist_.reset(new std::atomic<uint32_t>[bins + 1]);
        for (size_t b = 0; b <= bins; ++b) hist_[b].store(0);
        tieAt_.assign(2 * n + 1, 0);
        size_t ties = 0;
        for (size_t u = 0; u < n; ++u) for (int e = 0; e < 2; ++e) { tieAt_[2 * u + static_cast<size_t>(e)] = ties; ties += g.nodes[u].deleted ? 0 : g.nodes[u].ends[e].size(); }
        tieAt_[2 * n] = ties;
        ties_.reset(new std::atomic<uint32_t>[ties + 1]);
        for (size_t t = 0; t <= ties; ++t) ties_[t].store(0);
        strays_.reset(new std::atomic<uint32_t>[family_.size() + 1]);
        for (size_t f = 0; f <= family_.size(); ++f) strays_[f].store(0);
        const size_t pairs = reads.pairCount(), singles = reads.size() - reads.pairedReads(), templates = pairs + singles;
        const size_t block = 4096, blocks = (templates + block - 1) / block;
        shareOut(blocks, threads, [&](size_t b) {
            struct Hit { uint32_t node, lo, hi; };
            std::vector<Hit> hits;
            std::vector<uint32_t> ghostsSeen, tiesSeen;
            for (size_t t = b * block; t < std::min(templates, (b + 1) * block); ++t) {
                hits.clear();
                ghostsSeen.clear();
                tiesSeen.clear();
                const size_t first = t < pairs ? 2 * t : reads.pairedReads() + (t - pairs), mates = t < pairs ? 2 : 1;
                for (size_t r = first; r < first + mates; ++r) {
                    uint32_t lastPos = 0, lastNode = 0, lastAt = 0;
                    bool lastOk = false;
                    forEachKmer(reads, r, k_, [&](const Kmer& word, uint32_t pos) {
                        uint64_t key = kmerHash(word);
                        if (!key) key = 1;
                        const size_t slot = find(key);
                        if (slot == kNoSlot) { lastOk = false; return; }
                        const uint32_t node = static_cast<uint32_t>(vals_[slot] >> 32), at = static_cast<uint32_t>(vals_[slot]);
                        if (node & kGhost) {
                            lastOk = false;
                            const uint32_t f = node & ~kGhost;
                            if (std::find(ghostsSeen.begin(), ghostsSeen.end(), f) == ghostsSeen.end()) ghostsSeen.push_back(f);
                            return;
                        }
                        if (lastOk && pos == lastPos + 1 && node != lastNode) tied(lastNode, lastAt, node, at, tiesSeen);
                        lastOk = true; lastPos = pos; lastNode = node; lastAt = at;
                        for (Hit& h : hits) if (h.node == node) { h.lo = std::min(h.lo, at); h.hi = std::max(h.hi, at); return; }
                        hits.push_back({node, at, at});
                    });
                }
                for (const Hit& h : hits) {
                    if (h.lo < left_[h.node]) hist_[histAt_[2 * static_cast<size_t>(h.node)] + binOf(h.lo)].fetch_add(1, std::memory_order_relaxed);
                    const uint32_t back = words_[h.node] - 1 - h.hi;
                    if (back < right_[h.node]) hist_[histAt_[2 * static_cast<size_t>(h.node) + 1] + binOf(back)].fetch_add(1, std::memory_order_relaxed);
                }
                for (uint32_t f : ghostsSeen) strays_[f].fetch_add(1, std::memory_order_relaxed);
                for (uint32_t x : tiesSeen) ties_[x].fetch_add(1, std::memory_order_relaxed);
            }
        });

        // The window was chosen by the lengths of the unitigs. Some of its words may stand elsewhere in the graph, too, and an end with such a word
        // does not fill it: where that leaves too few ends, the next shorter window is taken, and the ends count no further than that.
        auto filling = [&] { size_t ends = 0; for (size_t u = 0; u < n; ++u) for (int e = 0; e < 2; ++e) ends += fills(static_cast<uint32_t>(u), e); return ends; };
        while (m > 2 && filling() < kEnough) { m /= 2; window = static_cast<int>(m); }
        for (size_t u = 0; u < n; ++u) { left_[u] = std::min(left_[u], m); right_[u] = std::min(right_[u], m); }

        // ---- the places of a window, from the unitigs that fill the longest one
        const uint32_t top = binOf(m - 1) + 1;
        std::vector<double> pooled(top, 0);
        size_t filled = 0;
        for (size_t u = 0; u < n; ++u) for (int e = 0; e < 2; ++e) {
            if (!fills(static_cast<uint32_t>(u), e)) continue;
            ++filled;
            for (uint32_t b = 0; b < top; ++b) pooled[b] += hist_[histAt_[2 * u + static_cast<size_t>(e)] + b].load();
        }
        double sum = 0;
        for (double x : pooled) sum += x;
        if (filled < kEnough || !(sum > 0)) return;
        placesAt_.assign(top + 1, 0);                           // placesAt_[b]: places of the words before bin b
        for (uint32_t b = 0; b < top; ++b) placesAt_[b + 1] = placesAt_[b] + pooled[b] * static_cast<double>(m) / sum;
        if (!(places(1) > 0)) return;

        // ---- how often a template shows a letter the graph has not, where the graph has no reason to fork
        std::vector<std::pair<double, double>> controls;        // seen, expected per unit of error
        for (size_t f = 0; f < family_.size(); ++f) {
            const Family& x = family_[f];
            if (!x.control || blind_[f].load()) continue;
            const Count c = at(x.node, x.end, words_[x.node]);
            if (!(c.places > 0)) continue;
            controls.push_back({static_cast<double>(strays_[f].load()), places(1) * c.seen / c.places});
        }
        // A place that shows too many is a real variant and is left out. "Too many" is judged with the largest share the
        // other places leave room for: judged with the share itself, a low first guess would throw out every place that
        // shows one, and end at a share of nothing.
        std::vector<char> out(controls.size(), 0);
        for (int turn = 0; turn < 50; ++turn) {
            double seen = 0, expected = 0;
            for (size_t c = 0; c < controls.size(); ++c) if (!out[c]) { seen += controls[c].first; expected += controls[c].second; }
            error = expected > 0 ? seen / expected : 0;
            errorMost = expected > 0 ? meanAtMost(seen) / expected : 0;
            bool changed = false;
            for (size_t c = 0; c < controls.size(); ++c) {
                const bool far = atLeast(controls[c].first, errorMost * controls[c].second) <= 1 / (1 + kOdds);
                if (far != static_cast<bool>(out[c])) { out[c] = far; changed = true; }
            }
            if (!changed) break;
        }
        controlsUsed = controls.size();
        ok = true;
    }

    bool ok = false;
    int window = 0;
    size_t words = 0, controlsUsed = 0;
    double error = 0, errorMost = 0;            // the share of templates with a wrong letter at a place, and the most it can be

    uint32_t wordsOf(uint32_t u) const { return words_[u]; }
    double places(uint32_t m) const {                           // of a window of m words
        if (m == 0) return 0;
        const uint32_t b = binOf(m - 1), lo = edgeOf(b), hi = edgeOf(b + 1);
        if (b + 1 >= placesAt_.size()) return placesAt_.back();
        return placesAt_[b] + (placesAt_[b + 1] - placesAt_[b]) * static_cast<double>(m - lo) / static_cast<double>(hi - lo);
    }
    // The window at an end of a unitig: it grows from the end, doubling, until the next stretch shows another flow than
    // the stretch before it, at 100 to 1. So a unitig is taken for one as far as the reads do not prove that it is two
    // (a link the graph lost, another owner further on). `reached`: the words taken.
    Count at(uint32_t u, int end, uint32_t limit, uint32_t* reached = nullptr) const {
        const uint32_t usable = std::min(limit, std::min(end == 0 ? left_[u] : right_[u], (end == 0 ? cleanL_[u] : cleanR_[u]).load()));
        if (reached) *reached = 0;
        if (usable == 0) return {};
        const std::atomic<uint32_t>* h = &hist_[histAt_[2 * static_cast<size_t>(u) + static_cast<size_t>(end)]];
        Count c;
        uint32_t took = 0, bin = 0;
        double seen = 0;
        for (uint32_t m = 1;; m = std::min(usable, 2 * m)) {
            const uint32_t upto = m == usable ? binOf(usable - 1) + 1 : binOf(m);       // bins of the offsets below m
            for (; bin < upto; ++bin) seen += h[bin].load();
            const double pl = places(m);
            if (took && pl > c.places) {
                const double moreSeen = seen - c.seen, morePlaces = pl - c.places, rate = seen / pl;
                double d = 0;
                if (c.seen > 0) d += c.seen * std::log(c.seen / (c.places * rate));
                if (moreSeen > 0) d += moreSeen * std::log(moreSeen / (morePlaces * rate));
                if (d >= std::log(kOdds)) break;
            }
            c = {seen, pl};
            took = m;
            if (m == usable) break;
        }
        if (reached) *reached = took;
        return c;
    }
    Stray stray(uint32_t u, int end, int kind) const {
        Stray s;
        const auto f = familyOf_.find((static_cast<uint64_t>(u) << 2) | (static_cast<uint64_t>(end) << 1) | static_cast<uint64_t>(kind));
        if (f == familyOf_.end()) return s;
        s.letters = family_[f->second].letters;
        s.blind = blind_[f->second].load() != 0;
        s.seen = strays_[f->second].load();
        s.places = places(1);
        return s;
    }
    double ties(uint32_t u, int end, size_t link) const { return ties_[tieAt_[2 * static_cast<size_t>(u) + static_cast<size_t>(end)] + link].load(); }

private:
    static constexpr size_t kNoSlot = ~size_t{0};
    // Puts a word; a word that is there already stays, and its place is returned.
    size_t put(uint64_t key, uint64_t val) {
        for (size_t s = key & mask_;; s = (s + 1) & mask_) {
            if (keys_[s] == 0) { keys_[s] = key; vals_[s] = val; return kNoSlot; }
            if (keys_[s] == key) return s;
        }
    }
    size_t find(uint64_t key) const {
        for (size_t s = key & mask_;; s = (s + 1) & mask_) {
            if (keys_[s] == key) return s;
            if (keys_[s] == 0) return kNoSlot;
        }
    }
    void spoil(uint64_t val) {                                  // the word is not the unitig's own: its windows end before it
        const uint32_t node = static_cast<uint32_t>(val >> 32), at = static_cast<uint32_t>(val);
        if (node & kGhost) { blind_[node & ~kGhost].store(1); return; }
        auto lower = [](std::atomic<uint32_t>& a, uint32_t to) { for (uint32_t was = a.load(); to < was && !a.compare_exchange_weak(was, to);) {} };
        lower(cleanL_[node], at);
        lower(cleanR_[node], words_[node] - 1 - at);
    }
    bool fills(uint32_t u, int e) const {                       // an end whose longest window is all its own, at a junction
        const uint32_t m = static_cast<uint32_t>(window);
        return want_[2 * static_cast<size_t>(u) + static_cast<size_t>(e)] && words_[u] >= m && (e == 0 ? cleanL_[u] : cleanR_[u]).load() >= m;
    }
    // Two words that follow each other in a read and stand in two unitigs: the read goes over the link between them.
    void tied(uint32_t a, uint32_t atA, uint32_t b, uint32_t atB, std::vector<uint32_t>& seen) const {
        for (int ea = 0; ea < 2; ++ea) {
            if (atA != (ea == 0 ? 0 : words_[a] - 1)) continue;
            const auto& links = g_.nodes[a].ends[ea];
            for (size_t q = 0; q < links.size(); ++q) {
                if (links[q].to != b || atB != (links[q].toEnd == 0 ? 0 : words_[b] - 1)) continue;
                const auto note = [&](size_t x) { const uint32_t id = static_cast<uint32_t>(x); if (std::find(seen.begin(), seen.end(), id) == seen.end()) seen.push_back(id); };
                note(tieAt_[2 * static_cast<size_t>(a) + static_cast<size_t>(ea)] + q);
                const auto& backLinks = g_.nodes[b].ends[links[q].toEnd];
                for (size_t r = 0; r < backLinks.size(); ++r)
                    if (backLinks[r].to == a && backLinks[r].toEnd == ea) note(tieAt_[2 * static_cast<size_t>(b) + links[q].toEnd] + r);
            }
        }
    }
    // The unitig read so that `end` is on the right.
    std::string toward(uint32_t u, int end) const { return end == 1 ? g_.nodes[u].seq : reverseComplement(g_.nodes[u].seq); }
    void families(uint32_t m) {
        const size_t n = g_.nodes.size();
        for (size_t u = 0; u < n; ++u) for (int e = 0; e < 2; ++e) {
            if (g_.nodes[u].deleted || words_[u] == 0) continue;
            if (g_.nodes[u].ends[e].size() >= 2) for (int kind = 0; kind < 2; ++kind) {
                Family f;
                f.node = static_cast<uint32_t>(u); f.end = static_cast<uint8_t>(e); f.kind = static_cast<uint8_t>(kind);
                familyOf_[(static_cast<uint64_t>(u) << 2) | (static_cast<uint64_t>(e) << 1) | static_cast<uint64_t>(kind)] = family_.size();
                family_.push_back(f);
                family_.back().letters = static_cast<int>(ghostWords(family_.size() - 1).size());
            }
            // a place inside a long unitig, half a window from its end: no fork there, so what strays there is error
            if (want_[2 * u + static_cast<size_t>(e)] && words_[u] >= m && m >= 4) for (int kind = 0; kind < 2; ++kind) {
                Family f;
                f.node = static_cast<uint32_t>(u); f.end = static_cast<uint8_t>(e); f.kind = static_cast<uint8_t>(kind); f.control = true;
                family_.push_back(f);
                family_.back().letters = static_cast<int>(ghostWords(family_.size() - 1).size());
            }
        }
    }
    std::vector<std::string> ghostWords(size_t f) const {
        const Family& x = family_[f];
        const std::string s = toward(x.node, x.end);
        const size_t k = static_cast<size_t>(k_);
        std::vector<std::string> out;
        if (x.control) {
            const size_t back = static_cast<size_t>(window) / 2;       // words from the end
            if (s.size() < back + k + 1) return out;
            const size_t at = s.size() - back - k;                      // the word there; the letters it shares with the next begin one later
            const std::string shared = s.substr(at + 1, k - 1);
            for (char c : std::string("ACGT")) {
                if (x.kind == 0 && c != s[at + k]) out.push_back(shared + c);
                if (x.kind == 1 && c != s[at]) out.push_back(c + shared);
            }
            return out;
        }
        if (s.size() < k) return out;
        const std::string shared = s.substr(s.size() - (k - 1));
        if (x.kind == 1) {                                               // into the arms, and not from this unitig
            for (char c : std::string("ACGT")) if (c != s[s.size() - k]) out.push_back(c + shared);
            return out;
        }
        std::string taken;
        for (const Link& l : g_.nodes[x.node].ends[x.end]) {
            const std::string& t = g_.nodes[l.to].seq;
            if (t.size() < k) continue;
            taken += l.toEnd == 0 ? t[k - 1] : "TGCA"[baseCode(t[t.size() - k]) & 3];
        }
        for (char c : std::string("ACGT")) if (taken.find(c) == std::string::npos) out.push_back(shared + c);
        return out;
    }

    const UnitigGraph& g_;
    int k_;
    std::vector<uint32_t> words_, left_, right_;
    std::vector<uint8_t> want_;
    std::vector<uint64_t> keys_, vals_;
    size_t mask_ = 0;
    std::unique_ptr<std::atomic<uint32_t>[]> cleanL_, cleanR_, hist_, ties_, strays_;
    std::unique_ptr<std::atomic<uint8_t>[]> blind_;
    std::vector<size_t> histAt_, tieAt_;
    std::vector<double> placesAt_;
    std::vector<Family> family_;
    std::map<uint64_t, size_t> familyOf_;
};

// A shared piece: two arms or more on both sides, no link to itself, no unitig twice on one side or by one end on both.
bool shared(const UnitigGraph& g, uint32_t u) {
    const Unitig& U = g.nodes[u];
    if (U.deleted || U.ends[0].size() < 2 || U.ends[1].size() < 2) return false;
    std::set<uint32_t> once;
    for (int e = 0; e < 2; ++e) {
        once.clear();
        for (const Link& l : U.ends[e]) if (l.to == u || !once.insert(l.to).second) return false;
    }
    for (const Link& a : U.ends[0]) for (const Link& b : U.ends[1]) if (a.to == b.to && a.toEnd == b.toEnd) return false;
    return true;
}

Piece pieceOf(const UnitigGraph& g, const Counts& c, uint32_t u) {
    Piece p;
    const Unitig& U = g.nodes[u];
    uint32_t reached = 0;
    p.body = c.at(u, 0, c.wordsOf(u), &reached);
    if (reached < c.wordsOf(u)) p.bodyFar = c.at(u, 1, c.wordsOf(u) - reached);
    for (int e = 0; e < 2; ++e) for (size_t q = 0; q < U.ends[e].size(); ++q) {
        const Link& l = U.ends[e][q];
        (e == 0 ? p.entry : p.exit).push_back(c.at(l.to, l.toEnd, c.wordsOf(l.to)));
        (e == 0 ? p.entryOpen : p.exitOpen).push_back(g.nodes[l.to].ends[l.toEnd].size() != 1);
        (e == 0 ? p.entryTies : p.exitTies).push_back(c.ties(u, e, q));
        (e == 0 ? p.entryWords : p.exitWords).push_back(c.wordsOf(l.to));
    }
    p.back.assign(U.ends[1].size(), -1);
    for (size_t j = 0; j < U.ends[1].size(); ++j) for (size_t i = 0; i < U.ends[0].size(); ++i) if (U.ends[0][i].to == U.ends[1][j].to) p.back[j] = static_cast<int>(i);
    p.strayIn = c.stray(u, 0, 0);
    p.asideIn = c.stray(u, 0, 1);
    p.strayOut = c.stray(u, 1, 0);
    p.asideOut = c.stray(u, 1, 1);
    return p;
}

// A fork: a unitig and the arms it ends in, each of which has no other way in. The flow of the unitig is the sum of the arms.
bool forkOf(const UnitigGraph& g, const Counts& c, uint32_t u, int e, Piece& p) {
    const Unitig& U = g.nodes[u];
    if (U.deleted || U.ends[e].size() < 2) return false;
    std::set<uint32_t> once{u};
    for (const Link& l : U.ends[e]) if (!once.insert(l.to).second || g.nodes[l.to].ends[l.toEnd].size() != 1) return false;
    for (const Link& l : U.ends[1 - e]) if (once.count(l.to)) return false;
    p = Piece();
    p.body = c.at(u, e, c.wordsOf(u));
    if (!(p.body.places > 0)) return false;
    for (const Link& l : U.ends[e]) {
        p.exit.push_back(c.at(l.to, l.toEnd, c.wordsOf(l.to)));
        if (!(p.exit.back().places > 0)) return false;
        p.exitOpen.push_back(0);
        p.exitTies.push_back(0);
        p.exitWords.push_back(c.wordsOf(l.to));
    }
    p.back.assign(p.exit.size(), -1);
    p.strayOut = c.stray(u, e, 0);
    p.asideOut = c.stray(u, e, 1);
    return true;
}

std::string shown(const Count& c) { char b[64]; std::snprintf(b, sizeof b, "%.0f/%.1f", c.seen, c.places); return b; }
std::string shown(const Stray& s) { char b[64]; std::snprintf(b, sizeof b, "%.0f/%.1f/%d%s", s.seen, s.places, s.letters, s.blind ? "b" : ""); return b; }

// One piece in the log: what was counted, the best table, the proven passes.
std::string lineOf(const UnitigGraph& g, uint32_t u, const Piece& p, const Verdict& v) {
    std::string line = "[shared-flow] piece u=" + std::to_string(u) + " len=" + std::to_string(g.nodes[u].seq.size()) + " body=" + shown(p.body) + "+" + shown(p.bodyFar);
    auto arms = [&](const char* name, int e, const std::vector<Count>& counts, const std::vector<double>& ties, const std::vector<char>& open) {
        line += name;
        for (size_t i = 0; i < counts.size(); ++i) {
            const Link& l = g.nodes[u].ends[e][i];
            line += (i ? "," : "") + std::to_string(l.to) + ":" + std::to_string(l.toEnd) + ":" + shown(counts[i]) + ":" + std::to_string(static_cast<long>(ties[i])) + (open[i] ? "o" : "");
        }
    };
    arms(" in=", 0, p.entry, p.entryTies, p.entryOpen);
    arms(" out=", 1, p.exit, p.exitTies, p.exitOpen);
    line += " stray=" + shown(p.strayIn) + "," + shown(p.strayOut) + "," + shown(p.asideIn) + "," + shown(p.asideOut);
    char b[200];
    std::snprintf(b, sizeof b, " decided=%d fits=%d misfit=%.2f laws=%d row=%d row_proof=%.1f hidden=%.4f table=", v.decided, v.fits, v.misfit, v.laws, v.row, std::min(v.rowProof, 9999.0), v.hidden);
    line += b;
    for (size_t x = 0; x < v.table.size(); ++x) { std::snprintf(b, sizeof b, "%s%.4f", x ? "," : "", v.table[x]); line += b; }
    line += " proven=";
    for (size_t x = 0; x < v.proven.size(); ++x) { std::snprintf(b, sizeof b, "%s%d>%d:%.1f", x ? "," : "", v.proven[x].entry, v.proven[x].exit, v.proven[x].proof); line += b; }
    line += " more=";
    for (char m : v.entryMore) line += m ? '1' : '0';
    line += "/";
    for (char m : v.exitMore) line += m ? '1' : '0';
    return line + " reading=\"" + v.reading + "\"\n";
}

}  // namespace

Result run(const UnitigGraph& g, const SequenceStore& reads, int threads, FILE* log) {
    Result out;
    Stats& st = out.stats;
    util::Timer timer;
    const Counts c(g, reads, threads);
    st.window = c.window;
    st.words = c.words;
    if (!c.ok) { st.seconds = timer.elapsed(); return out; }
    const uint32_t n = static_cast<uint32_t>(g.nodes.size());
    std::vector<double> misfits;
    for (uint32_t u = 0; u < n; ++u) for (int e = 0; e < 2; ++e) {
        Piece f;
        if (forkOf(g, c, u, e, f)) misfits.push_back(misfit(f, c.error));
    }
    Noise noise = learn(misfits, c.error, c.places(1));
    noise.errorMost = c.errorMost;
    std::vector<uint32_t> ids;
    for (uint32_t u = 0; u < n; ++u) if (shared(g, u)) ids.push_back(u);
    std::vector<Piece> pieces(ids.size());
    std::vector<Verdict> verdicts(ids.size());
    shareOut(ids.size(), threads, [&](size_t q) {
        pieces[q] = pieceOf(g, c, ids[q]);
        verdicts[q] = solve(pieces[q], noise);
    });
    // the bar of the sample: so many cells were asked that some pass 100 to 1 by chance
    std::vector<double> proofs;
    for (const Verdict& v : verdicts) {
        if (!v.decided || !v.fits) continue;
        st.asked += v.table.size();
        for (const Pass& x : v.proven) proofs.push_back(x.proof);
    }
    const double one = noise.bar;
    noise.bar = std::max(one, sampleBar(proofs, st.asked, noise));
    for (double x : proofs) st.weak += x < noise.bar;
    if (noise.bar > one) shareOut(ids.size(), threads, [&](size_t q) { if (!verdicts[q].proven.empty()) verdicts[q] = solve(pieces[q], noise); });
    st.noise = noise;
    if (log)
        std::fprintf(log, "[shared-flow] learned forks=%zu wide=%.3f stretch=%.3f bar_of_one=%.2f bar=%.2f asked=%zu proofs=%zu turned_down=%zu error=%.5f error_most=%.5f "
                     "word=%.2f window=%d words=%zu controls=%zu\n", noise.forks, noise.wide, noise.stretch, one, noise.bar, st.asked, proofs.size(), st.weak, noise.error,
                     noise.errorMost, noise.word, c.window, c.words, c.controlsUsed);

    std::map<std::pair<uint32_t, int>, int> at;                  // proven passes and proven more, by the arm's end
    for (size_t q = 0; q < ids.size(); ++q) {
        const Verdict& v = verdicts[q];
        const Unitig& U = g.nodes[ids[q]];
        ++st.pieces;
        st.counted += v.decided;
        st.unfit += v.decided && !v.fits;
        st.inRow += v.row > 0;
        // One molecule that holds the piece several times in a row fits the counts as well: the lap it would prove is then
        // no ring. (No other pass can be proven while such a molecule fits.)
        if (v.proven.empty() || v.row > 0) continue;
        ++st.withProof;
        for (const Pass& x : v.proven) {
            const Link &a = U.ends[0][static_cast<size_t>(x.entry)], &b = U.ends[1][static_cast<size_t>(x.exit)];
            Witness w;
            w.from = a.to; w.fromEnd = a.toEnd; w.piece = ids[q]; w.to = b.to; w.toEnd = b.toEnd;
            w.logOdds = x.proof / 2;
            w.flow = x.flow;
            w.ring = a.to == b.to;
            out.passes.push_back(w);
            ++at[{a.to, a.toEnd}];
            ++at[{b.to, b.toEnd}];
        }
        for (size_t i = 0; i < v.entryMore.size(); ++i) if (v.entryMore[i]) ++at[{U.ends[0][i].to, U.ends[0][i].toEnd}];
        for (size_t j = 0; j < v.exitMore.size(); ++j) if (v.exitMore[j]) ++at[{U.ends[1][j].to, U.ends[1][j].toEnd}];
    }
    for (Witness& w : out.passes) {
        w.alone = at[{w.from, w.fromEnd}] == 1 && at[{w.to, w.toEnd}] == 1;
        st.alone += w.alone;
        st.rings += w.ring;
    }
    st.passes = out.passes.size();
    if (log) for (size_t q = 0; q < ids.size(); ++q) std::fputs(lineOf(g, ids[q], pieces[q], verdicts[q]).c_str(), log);
    st.seconds = timer.elapsed();
    return out;
}

std::string shown(const Stats& s) {
    char b[512];
    std::snprintf(b, sizeof b, "[shared-flow] pieces=%zu counted=%zu unfit=%zu asked=%zu turned_down=%zu with_proof=%zu passes=%zu alone=%zu rings=%zu in_a_row=%zu forks=%zu wide=%.3f "
                  "bar=%.2f error=%.5f window=%d words=%zu seconds=%.1f", s.pieces, s.counted, s.unfit, s.asked, s.weak, s.withProof, s.passes, s.alone, s.rings, s.inRow, s.noise.forks, s.noise.wide,
                  s.noise.bar, s.noise.error, s.window, s.words, s.seconds);
    return b;
}

}  // namespace sharedflow
}  // namespace ts
