#include "core_wiring.h"
#include "steady_sort.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <thread>
#include <unordered_map>

namespace ts {
namespace corewire {

namespace {

constexpr int kWord = 31;          // the anchoring word of the resolver
constexpr int kEdge = kWord - 1;   // core bases a word may borrow next to the arm
constexpr int kMinHits = 2;        // words of a label a template must hold (as LinkageCounter)
constexpr uint64_t kMask = (uint64_t{1} << (2 * kWord)) - 1;

inline int code(char c) {
    switch (c) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return -1; }
}
struct Roller {
    uint64_t f = 0, r = 0;
    int have = 0;
    bool push(int c) {
        if (c < 0) { f = r = 0; have = 0; return false; }
        f = ((f << 2) | static_cast<uint64_t>(c)) & kMask;
        r = (r >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kWord - 1)));
        if (have < kWord) ++have;
        return have == kWord;
    }
    uint64_t key() const { return std::min(f, r); }
};
template <typename F> void words(const std::string& s, F f) {
    Roller r;
    for (size_t i = 0; i < s.size(); ++i)
        if (r.push(code(s[i]))) f(r.key(), static_cast<int>(i) + 1 - kWord);
}

// Fixed-size open-addressing map from a word to a 32-bit value.
class WordMap {
public:
    explicit WordMap(size_t n) {
        size_t cap = 1024;
        while (cap < 2 * n) cap <<= 1;
        keys_.assign(cap, kEmpty);
        vals_.assign(cap, 0);
        mask_ = cap - 1;
    }
    uint32_t* find(uint64_t k) {
        for (size_t i = slot(k);; i = (i + 1) & mask_) {
            if (keys_[i] == k) return &vals_[i];
            if (keys_[i] == kEmpty) return nullptr;
        }
    }
    const uint32_t* find(uint64_t k) const { return const_cast<WordMap*>(this)->find(k); }
    uint32_t& at(uint64_t k, bool* fresh) {
        size_t i = slot(k);
        while (keys_[i] != kEmpty && keys_[i] != k) i = (i + 1) & mask_;
        *fresh = keys_[i] == kEmpty;
        keys_[i] = k;
        return vals_[i];
    }
private:
    static constexpr uint64_t kEmpty = ~uint64_t{0};
    size_t slot(uint64_t k) const { k *= 0x9E3779B97F4A7C15ull; return (k ^ (k >> 29)) & mask_; }
    std::vector<uint64_t> keys_;
    std::vector<uint32_t> vals_;
    size_t mask_ = 0;
};

template <typename F> void parallel(size_t n, int threads, F f) {
    const size_t nt = static_cast<size_t>(std::max(1, threads));
    std::vector<std::thread> pool;
    for (size_t t = 0; t < nt; ++t) pool.emplace_back([&, t] { f(t, n * t / nt, n * (t + 1) / nt); });
    for (auto& th : pool) th.join();
}

struct Templates {
    explicit Templates(const SequenceStore& r)
        : reads(r), paired(r.paired() ? r.pairedReads() : 0), total(paired / 2 + (r.size() - paired)) {}
    int parts(size_t t, size_t out[2]) const {
        if (t < paired / 2) { out[0] = 2 * t; out[1] = 2 * t + 1; return 2; }
        out[0] = paired + (t - paired / 2);
        return 1;
    }
    const SequenceStore& reads;
    size_t paired, total;
};

// ---- fragment model: joint histogram of (first read, second read, insert), 8-base bins ---------
struct Fragments {
    struct Bin { int r1, r2, len; double p; };
    std::vector<Bin> bins;
    double perDepth = 0;   // template starts per base for one unit of k-mer depth
    int reach = 0;         // the longest insert worth a window (0.999 quantile)
    int maxInsert = 0;     // the longest fragment that is not explained by false pairs

    // Expected templates holding >= hits words of A and of B, one copy at unit k-mer depth. A and B
    // are word-start positions on the copy's own axis.
    double expect(const std::vector<int>& A, const std::vector<int>& B, int hitsB = kMinHits) const {
        if (A.empty() || B.empty() || bins.empty()) return 0;
        const int lo = std::min(A.front(), B.front()), hi = std::max(A.back(), B.back()) + 1;
        const size_t n = static_cast<size_t>(hi - lo) + 1;
        std::vector<int> pa(n, 0), pb(n, 0);
        for (int x : A) ++pa[static_cast<size_t>(x - lo) + 1];
        for (int x : B) ++pb[static_cast<size_t>(x - lo) + 1];
        for (size_t i = 1; i < n; ++i) { pa[i] += pa[i - 1]; pb[i] += pb[i - 1]; }
        auto in = [&](const std::vector<int>& p, int from, int len) {   // words starting in [from, from + len - kEdge)
            const int a = std::clamp(from - lo, 0, hi - lo), b = std::clamp(from + len - kEdge - lo, 0, hi - lo);
            return b > a ? p[static_cast<size_t>(b)] - p[static_cast<size_t>(a)] : 0;
        };
        constexpr int kStep = 4;
        double sum = 0;
        for (const Bin& f : bins) {
            int good = 0;
            for (int s = lo - f.len; s < hi; s += kStep) {
                const int e = s + f.len - f.r2;
                if (in(pa, s, f.r1) + (f.r2 ? in(pa, e, f.r2) : 0) < kMinHits) continue;
                if (in(pb, s, f.r1) + (f.r2 ? in(pb, e, f.r2) : 0) < hitsB) continue;
                ++good;
            }
            sum += f.p * good * kStep;
        }
        return sum * perDepth;
    }
};

constexpr size_t kLong = 3000;   // unitigs that calibrate: several inserts long

Fragments fitFragments(const UnitigGraph& g, const Templates& T, int threads) {
    Fragments F;
    size_t n = 0;
    for (const Unitig& u : g.nodes) if (!u.deleted && u.seq.size() >= kLong) n += u.seq.size();
    if (!n) return F;
    WordMap idx(n);
    std::vector<std::pair<uint32_t, int32_t>> where;   // unitig, +-(position + 1), sign = strand of the word
    where.reserve(n);
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        if (g.nodes[u].deleted || g.nodes[u].seq.size() < kLong) continue;
        Roller r;
        const std::string& s = g.nodes[u].seq;
        for (size_t i = 0; i < s.size(); ++i) {
            if (!r.push(code(s[i]))) continue;
            bool fresh = false;
            uint32_t& v = idx.at(r.key(), &fresh);
            if (!fresh) { v = UINT32_MAX; continue; }
            v = static_cast<uint32_t>(where.size());
            const int32_t pos = static_cast<int32_t>(i) + 2 - kWord;
            where.push_back({u, r.f <= r.r ? pos : -pos});
        }
    }
    // Whole pairs only, so that the sum does not depend on how the threads share the templates.
    struct Local { std::map<std::array<int, 3>, uint64_t> h, single; std::vector<uint64_t> parallel; uint64_t kmers = 0; };
    std::vector<Local> loc(static_cast<size_t>(std::max(1, threads)));
    const int k = g.k();
    parallel(T.total, threads, [&](size_t tid, size_t lo, size_t hi) {
        Local& L = loc[tid];
        for (size_t t = lo; t < hi; ++t) {
            size_t rd[2];
            const int np = T.parts(t, rd);
            int left[2] = {0, 0}, dir[2] = {0, 0}, len[2] = {0, 0};
            uint32_t un[2] = {UINT32_MAX, UINT32_MAX};
            for (int q = 0; q < np; ++q) {
                len[q] = static_cast<int>(T.reads.length(rd[q]));
                L.kmers += static_cast<uint64_t>(std::max(0, len[q] - k + 1));
                Roller r;
                for (int p = 0; p < len[q]; ++p) {
                    if (!r.push(T.reads.baseAt(rd[q], static_cast<uint32_t>(p)))) continue;
                    const uint32_t* v = idx.find(r.key());
                    if (!v || *v == UINT32_MAX) continue;
                    const auto w = where[*v];
                    const bool same = (r.f <= r.r) == (w.second > 0);
                    const int up = std::abs(w.second) - 1, rp = p + 1 - kWord;
                    un[q] = w.first;
                    dir[q] = same ? 1 : -1;
                    left[q] = same ? up - rp : up - (len[q] - rp - kWord);
                    break;
                }
            }
            if (np == 1) { if (len[0] >= kWord) ++L.single[{(len[0] + 4) / 8, 0, (len[0] + 4) / 8}]; continue; }
            if (un[0] == UINT32_MAX || un[0] != un[1]) continue;
            if (dir[0] == dir[1]) {
                const size_t bin = (static_cast<size_t>(std::abs(left[0] - left[1]) + std::max(len[0], len[1])) + 4) / 8;
                if (L.parallel.size() <= bin) L.parallel.resize(bin + 1, 0);
                ++L.parallel[bin];
                continue;
            }
            const int f = dir[0] == 1 ? 0 : 1, b = 1 - f;
            const int insert = left[b] + len[b] - left[f];
            if (insert < std::max(len[0], len[1])) continue;
            ++L.h[{(len[f] + 4) / 8, (len[b] + 4) / 8, (insert + 4) / 8}];
        }
    });
    std::map<std::array<int, 3>, uint64_t> pairs, singles;
    std::vector<uint64_t> facing, parallelPairs;
    uint64_t kmers = 0;
    for (const Local& L : loc) {
        kmers += L.kmers;
        for (const auto& x : L.h) pairs[x.first] += x.second;
        for (const auto& x : L.single) singles[x.first] += x.second;
        if (parallelPairs.size() < L.parallel.size()) parallelPairs.resize(L.parallel.size(), 0);
        for (size_t x = 0; x < L.parallel.size(); ++x) parallelPairs[x] += L.parallel[x];
    }
    for (const auto& x : pairs) {
        const size_t bin = static_cast<size_t>(x.first[2]);
        if (facing.size() <= bin) facing.resize(bin + 1, 0);
        facing[bin] += x.second;
    }
    const size_t longest = longestFragmentBin(facing, parallelPairs);
    F.maxInsert = static_cast<int>(8 * longest);
    // A fragment of length x is seen whole on a unitig of length s at s - x places, not at s.
    std::vector<double> weight(longest + 1, 0.0);
    for (size_t x = 0; x <= longest; ++x) {
        double places = 0;
        for (const Unitig& u : g.nodes)
            if (!u.deleted && u.seq.size() >= kLong && u.seq.size() > 8 * x) places += static_cast<double>(u.seq.size() - 8 * x);
        weight[x] = places > 0 ? static_cast<double>(n) / places : 0.0;
    }
    std::map<std::array<int, 3>, double> h;
    double w = 0;
    for (const auto& x : singles) { h[x.first] += static_cast<double>(x.second); w += static_cast<double>(x.second); }
    for (const auto& x : pairs) {
        if (static_cast<size_t>(x.first[2]) > longest) continue;
        const double v = static_cast<double>(x.second) * weight[static_cast<size_t>(x.first[2])];
        h[x.first] += v;
        w += v;
    }
    if (!(w > 0) || kmers == 0) return F;
    // Too many read-length combinations (trimmed libraries): pool them at the mean lengths of each insert bin.
    if (h.size() > 4000) {
        std::map<int, std::array<double, 3>> m;
        for (const auto& x : h) { auto& a = m[x.first[2]]; a[0] += x.second; a[1] += x.second * x.first[0]; a[2] += x.second * x.first[1]; }
        for (const auto& x : m)
            F.bins.push_back({static_cast<int>(8 * x.second[1] / x.second[0]), static_cast<int>(8 * x.second[2] / x.second[0]), 8 * x.first, x.second[0] / w});
    } else {
        for (const auto& x : h) F.bins.push_back({8 * x.first[0], 8 * x.first[1], 8 * x.first[2], x.second / w});
    }
    F.perDepth = static_cast<double>(T.total) / static_cast<double>(kmers);
    std::map<int, double> byLen;
    for (const auto& b : F.bins) byLen[b.len] += b.p;
    double acc = 0;
    for (const auto& b : byLen) { acc += b.second; F.reach = b.first; if (acc >= 0.999) break; }
    return F;
}

std::string flip(const std::string& s) { return reverseComplement(s); }

struct Label {
    std::vector<std::pair<uint64_t, int>> words;   // word, start on the copy's axis
    std::vector<uint32_t> local;                   // unitigs the word may legitimately sit in
    std::vector<int> at;                           // positions that survived
    std::vector<char> dead;
};
struct Core {
    uint32_t u = 0;
    int first = 0;                 // label of entry 0; then the other entries, the exits, stray-exit, stray-entry
    int R = 0, K = 0;
    std::vector<double> counts, strayIn, strayOut;
};
struct Pseudo { int a = 0, b = 0; double depth = 0; uint32_t u = 0; int pos = 0; };

// Sequence beyond the overlap, walking away from the core for as long as the path is the only one.
std::string arm(const UnitigGraph& g, uint32_t core, const Link& l, size_t reach, std::vector<uint32_t>& nodes) {
    const size_t ov = static_cast<size_t>(g.k() - 1);
    uint32_t cur = l.to;
    int o = UnitigGraph::enterOrient(l);
    nodes.push_back(cur);
    std::string s = g.oriented(cur, o).substr(ov);
    while (s.size() < reach) {
        const auto& ex = g.exits(cur, o);
        if (ex.size() != 1) break;
        const Link nx = ex[0];
        if (g.nodes[nx.to].ends[nx.toEnd].size() != 1 || nx.to == core ||
            std::find(nodes.begin(), nodes.end(), nx.to) != nodes.end()) break;
        cur = nx.to;
        o = UnitigGraph::enterOrient(nx);
        nodes.push_back(cur);
        s += g.oriented(cur, o).substr(ov);
    }
    if (s.size() > reach) s.resize(reach);
    return s;
}

}  // namespace

// Two-sided tail of a gamma-Poisson count with gamma shape r and mean m.
static double countTail(double count, double r, double m) {
    if (!(m > 0)) return count > 0 ? 0 : 1;
    const long n = std::lround(count);
    const double lq = std::log(m / (r + m));
    double lp = r * std::log(r / (r + m)), below = 0, upTo = 0;
    for (long x = 0; x <= n; ++x) {
        below = upTo;
        upTo += std::exp(lp);
        lp += std::log((static_cast<double>(x) + r) / (static_cast<double>(x) + 1.0)) + lq;
    }
    return std::min(1.0, 2.0 * std::min(upTo, std::max(0.0, 1.0 - below)));
}

// P(X >= n) for a Poisson mean.
static double poissonTail(double n, double mean) {
    double term = std::exp(-mean), below = 0;
    for (double i = 0; i < n; ++i) { below += term; term *= mean / (i + 1); }
    return std::max(0.0, 1.0 - below);
}
// Upper one-sided 95 % limit of a Poisson mean after n events (3.0 for none).
static double poissonUpper(double n) {
    double lo = n, hi = n + 10 + 5 * std::sqrt(n + 1);
    const auto cdf = [&](double m) {
        double sum = 0;
        for (double i = 0; i <= n; ++i) sum += std::exp((i > 0 ? i * std::log(m) : 0.0) - m - std::lgamma(i + 1));
        return sum;
    };
    for (int it = 0; it < 60; ++it) { const double m = (lo + hi) / 2; (cdf(m) > 0.05 ? lo : hi) = m; }
    return hi;
}

size_t longestFragmentBin(const std::vector<uint64_t>& facing, const std::vector<uint64_t>& parallel) {
    double far = 0, wrong = 0;   // pairs beyond bin x
    for (size_t x = std::max(facing.size(), parallel.size()); x-- > 0;) {
        if (x < facing.size()) far += static_cast<double>(facing[x]);
        if (x < parallel.size()) wrong += static_cast<double>(parallel[x]);
        // normal limit where the exact one would sum thousands of terms
        const double limit = wrong > 1000 ? wrong + 1.645 * std::sqrt(wrong) + 1.355 : poissonUpper(wrong);
        if (far > 0.5 * limit) return x;
    }
    return 0;
}

Contrary contradictions(const Evidence& e, const std::vector<std::pair<int, int>>& pairs) {
    Contrary c;
    for (int i = 0; i < e.entries; ++i) for (int j = 0; j < e.exits; ++j) {
        bool own = false, touches = false;
        for (const auto& p : pairs) {
            own = own || (p.first == i && p.second == j);
            touches = touches || p.first == i || p.second == j;
        }
        if (touches) (own ? c.carried : c.contrary) += e.counts[static_cast<size_t>(i * e.exits + j)];
    }
    return c;
}

double strayRate(const Contrary& others, const Calibration& c) {
    const double cap = c.eta.value();
    return others.carried > 0 ? std::min(cap, poissonUpper(others.contrary) / others.carried) : cap;
}

bool hidesThinPath(const Evidence& e, const std::vector<std::pair<int, int>>& pairs, double rate) {
    std::vector<double> row(static_cast<size_t>(e.entries), 0.0), col(static_cast<size_t>(e.exits), 0.0);
    for (const auto& p : pairs)
        row[static_cast<size_t>(p.first)] = col[static_cast<size_t>(p.second)] = e.counts[static_cast<size_t>(p.first * e.exits + p.second)];
    for (int i = 0; i < e.entries; ++i) for (int j = 0; j < e.exits; ++j) {
        if (std::find(pairs.begin(), pairs.end(), std::make_pair(i, j)) != pairs.end()) continue;
        // a chimera of either pair can fall here
        const double carried = row[static_cast<size_t>(i)] + col[static_cast<size_t>(j)];
        if (carried > 0 && poissonTail(e.counts[static_cast<size_t>(i * e.exits + j)], rate * carried) < 0.05) return true;
    }
    return false;
}

Calibration calibrate(const std::vector<Control>& controls) {
    Calibration c;
    double n = 0, e = 0, stray = 0;
    for (const Control& x : controls) if (x.expected > 0) { n += x.observed; e += x.expected; stray += x.stray; ++c.windows; }
    if (!(n > 0)) { c.windows = 0; return c; }
    c.rate.estimate = n / e;
    c.rate.n = c.windows;
    double excess = 0, square = 0;
    for (const Control& x : controls) if (x.expected > 0) {
        const double m = c.rate.estimate * x.expected;
        excess += (x.observed - m) * (x.observed - m) - m;
        square += m * m;
    }
    c.rho.estimate = excess > 0 ? std::clamp(square / excess, c.rho.min_val, c.rho.max_val) : c.rho.max_val;
    c.rho.n = c.windows;
    c.eta.estimate = std::min(0.5, (stray + 1.645 * std::sqrt(stray + 1.0) + 1.355) / n);
    c.eta.n = n;
    return c;
}

Decision decide(const Evidence& e, const Calibration& c) {
    Decision d;
    const int R = e.entries, K = e.exits;
    const size_t cells = static_cast<size_t>(R) * static_cast<size_t>(K);
    if (R < 2 || K < 2 || e.counts.size() != cells || e.expected.size() != cells) { d.reason = "not_a_core"; return d; }
    wiring::Settings st;
    if (c.windows < st.min_control_windows) { d.reason = "no_calibration"; return d; }
    // A sink row and column stand for a copy whose flank the graph has lost. They enter only
    // when a read left the core into a base no arm has, and a read could have.
    double strays = 0;
    for (double x : e.strayEntry) strays += x;
    for (double x : e.strayExit) strays += x;
    const bool sinks = strays > 0;
    const int r2 = R + (sinks ? 1 : 0), k2 = K + (sinks ? 1 : 0);
    wiring::Region g;
    g.entry_depths.assign(static_cast<size_t>(r2), 0.0);
    g.exit_depths.assign(static_cast<size_t>(k2), 0.0);
    if (sinks) {
        g.entry_is_sink.assign(static_cast<size_t>(r2), 0); g.entry_is_sink.back() = 1;
        g.exit_is_sink.assign(static_cast<size_t>(k2), 0); g.exit_is_sink.back() = 1;
    }
    wiring::Channel ch;
    ch.rows = r2; ch.cols = k2;
    const size_t n2 = static_cast<size_t>(r2) * static_cast<size_t>(k2);
    ch.counts.assign(n2, 0.0); ch.opportunity.assign(n2, 1.0); ch.observed.assign(n2, 0);
    auto cell = [&](int i, int j, double n, double x) {
        if (!(x > 0)) return;
        ch.counts[ch.idx(i, j)] = n; ch.opportunity[ch.idx(i, j)] = x; ch.observed[ch.idx(i, j)] = 1;
    };
    // The solver's noise is a fraction of one mean copy, so the opportunities are scaled to mean 1.
    double scale = 0; int seen = 0;
    for (double x : e.expected) if (x > 0) { scale += x; ++seen; }
    if (!seen) { d.reason = "out_of_reach"; return d; }
    scale /= seen;
    for (int i = 0; i < R; ++i) for (int j = 0; j < K; ++j) {
        const size_t q = static_cast<size_t>(i * K + j);
        cell(i, j, e.counts[q], e.expected[q] / scale);
    }
    if (sinks) {
        for (int i = 0; i < R; ++i) cell(i, K, e.strayEntry[static_cast<size_t>(i)], e.expectedStrayEntry[static_cast<size_t>(i)] / scale);
        for (int j = 0; j < K; ++j) cell(R, j, e.strayExit[static_cast<size_t>(j)], e.expectedStrayExit[static_cast<size_t>(j)] / scale);
    }
    ch.mean.estimate = c.rate.value() * scale;
    ch.mean.n = std::max(1, c.windows);
    ch.rho = c.rho;
    ch.eta = c.eta;
    ch.control_windows = c.windows;
    g.channels.push_back(std::move(ch));

    // Copy numbers up to the solver's own limit; a core too large for that is asked with fewer
    // spare copies, never with less than one spare copy per arm.
    const int floorC = std::max(r2, k2) + std::max(R, K);
    wiring::Result res;
    for (;; --st.c_max) {
        g.target_entry = 0; g.target_exit = 0;
        res = wiring::solveCore(g, st);
        if (res.status != wiring::Status::RefusedSize || st.c_max <= floorC) break;
    }
    if (res.status == wiring::Status::RefusedSize || res.status == wiring::Status::BadInput ||
        res.status == wiring::Status::NotCalibrated || res.edge_exclusive_prob.size() != n2) { d.reason = res.reason; return d; }
    const double bar = st.lambda / (1.0 + st.lambda);
    std::vector<std::pair<int, int>> pick;
    std::vector<char> usedR(static_cast<size_t>(R), 0), usedK(static_cast<size_t>(K), 0);
    for (int i = 0; i < R; ++i) for (int j = 0; j < K; ++j) {
        const size_t q = static_cast<size_t>(i * k2 + j);
        // each pair must be seen by templates of its own, never by elimination alone
        if (res.edge_exclusive_prob[q] < bar || e.counts[static_cast<size_t>(i * K + j)] < st.min_attach_total) continue;
        pick.push_back({i, j});
        usedR[static_cast<size_t>(i)] = usedK[static_cast<size_t>(j)] = 1;
    }
    if (pick.empty()) { d.reason = "undecided"; return d; }
    // What stays on the shared core must not become a join by elimination.
    const int leftR = R - static_cast<int>(pick.size()), leftK = K - static_cast<int>(pick.size());
    if ((leftR == 0) != (leftK == 0)) { d.reason = "unpaired_arm"; return d; }
    // A last pair that is seen but not exclusive, or reads that leave for an arm the graph has lost,
    // mean another copy still runs through what is left.
    if ((leftR == 1 && leftK == 1) || (sinks && (leftR == 1 || leftK == 1))) { d.reason = "rest_unproven"; return d; }
    if (leftR == 1 || leftK == 1) {
        for (int i = 0; i < R; ++i) for (int j = 0; j < K; ++j)
            if (!usedR[static_cast<size_t>(i)] && !usedK[static_cast<size_t>(j)] &&
                (res.edge_present_prob[static_cast<size_t>(i * k2 + j)] < bar ||
                 e.counts[static_cast<size_t>(i * K + j)] < st.min_attach_total)) { d.reason = "rest_unproven"; return d; }
    }
    d.joint = wiring::jointEvent(g, pick, st);
    if (d.joint < bar) { d.reason = "joint_undecided"; return d; }
    // The solver tests its most probable copy numbers. At several hundred templates per copy those can be
    // two identical copies of every pair instead of one (the empty cells are emptier than the
    // noise prior says), which fits the total badly although the pairing is not in doubt. So the total may also
    // fit the plain reading of the picked pairs: one copy each, at the depth of its own arms.
    if (res.fit.fisher_p < st.fit_p_threshold) {
        double seenAll = 0, wantAll = 0;
        for (double x : e.counts) seenAll += x;
        for (const auto& p : pick) wantAll += c.rate.value() * e.expected[static_cast<size_t>(p.first * K + p.second)];
        if (leftR > 0 || leftK > 0 || countTail(seenAll, c.rho.value(), wantAll) < st.fit_p_threshold) {
            d.reason = "fit_check_failed";
            return d;
        }
    }
    d.pairs = std::move(pick);
    d.reason = "commit";
    return d;
}

void splitCore(UnitigGraph& g, uint32_t u, const std::vector<std::pair<int, int>>& pairs) {
    const std::vector<Link> in = g.nodes[u].ends[0], out = g.nodes[u].ends[1];
    const double cov = g.nodes[u].coverage;
    // the core's depth goes to the copies in proportion to the arms' depths
    double all = 0, taken = 0;
    for (const Link& l : in) all += g.nodes[l.to].coverage;
    for (const Link& l : out) all += g.nodes[l.to].coverage;
    auto repoint = [&](const Link& l, int end, uint32_t to) {
        for (Link& b : g.nodes[l.to].ends[l.toEnd])
            if (b.to == u && b.toEnd == end) { b.to = to; return; }
    };
    std::vector<char> goneIn(in.size(), 0), goneOut(out.size(), 0);
    for (const auto& p : pairs) {
        const Link a = in[static_cast<size_t>(p.first)], b = out[static_cast<size_t>(p.second)];
        const uint32_t id = static_cast<uint32_t>(g.nodes.size());
        Unitig copy;
        copy.seq = g.nodes[u].seq;
        const double share = all > 0 ? (g.nodes[a.to].coverage + g.nodes[b.to].coverage) / all : 1.0 / static_cast<double>(in.size());
        copy.coverage = cov * share;
        taken += share;
        copy.ends[0] = {a};
        copy.ends[1] = {b};
        g.nodes.push_back(std::move(copy));
        repoint(a, 0, id);
        repoint(b, 1, id);
        goneIn[static_cast<size_t>(p.first)] = goneOut[static_cast<size_t>(p.second)] = 1;
    }
    Unitig& U = g.nodes[u];
    U.ends[0].clear();
    U.ends[1].clear();
    for (size_t i = 0; i < in.size(); ++i) if (!goneIn[i]) U.ends[0].push_back(in[i]);
    for (size_t i = 0; i < out.size(); ++i) if (!goneOut[i]) U.ends[1].push_back(out[i]);
    U.coverage = cov * std::max(0.0, 1.0 - taken);
    if (U.ends[0].empty() && U.ends[1].empty()) U.deleted = true;
}

Stats run(UnitigGraph& g, const SequenceStore& reads, int threads, bool act, bool trace) {
    Stats st;
    const Templates T(reads);
    if (T.total == 0 || g.k() < kWord) return st;
    const Fragments F = fitFragments(g, T, threads);
    if (F.bins.empty()) return st;
    const size_t reach = static_cast<size_t>(F.reach);
    st.maxInsert = F.maxInsert;
    Contrary known;                      // over the cores of the first round and those split later

    for (;;) {
        ++st.rounds;
        std::vector<Core> cores;
        std::vector<Label> labels;
        size_t loops = 0;
        for (uint32_t u = 0; u < g.nodes.size(); ++u) {
            const Unitig& U = g.nodes[u];
            if (U.deleted || U.ends[0].size() < 2 || U.ends[1].size() < 2) continue;
            // An arm on both sides, or twice on one, is a tandem or a hairpin: not this rule's business.
            std::set<uint32_t> once{u};
            bool loop = false;
            for (int e = 0; e < 2; ++e) for (const Link& l : U.ends[e]) if (!once.insert(l.to).second) loop = true;
            if (loop) { ++loops; continue; }
            Core c;
            c.u = u;
            c.R = static_cast<int>(U.ends[0].size());
            c.K = static_cast<int>(U.ends[1].size());
            c.first = static_cast<int>(labels.size());
            const int Lc = static_cast<int>(U.seq.size());
            std::set<uint64_t> own;
            words(U.seq, [&](uint64_t w, int) { own.insert(w); });
            std::map<uint64_t, int> holder;   // word -> label, -1 when two arms hold it
            for (int e = 0; e < 2; ++e) {
                const std::string core = e == 1 ? U.seq : flip(U.seq);
                const std::string edge = core.substr(core.size() - kEdge);
                for (const Link& l : U.ends[e]) {
                    const int id = static_cast<int>(labels.size());
                    labels.emplace_back();
                    Label& L = labels.back();
                    std::vector<uint32_t> nodes;
                    const std::string s = edge + arm(g, u, l, reach, nodes);
                    std::set<uint32_t> loc(nodes.begin(), nodes.end());
                    for (uint32_t v : nodes) for (int q = 0; q < 2; ++q) for (const Link& m : g.nodes[v].ends[q]) loc.insert(m.to);
                    L.local.assign(loc.begin(), loc.end());
                    words(s, [&](uint64_t w, int p) {
                        if (own.count(w)) return;
                        L.words.push_back({w, e == 1 ? Lc - kEdge + p : -(p + 1)});
                        auto it = holder.emplace(w, id).first;
                        if (it->second != id) it->second = -1;
                    });
                }
            }
            for (int q = c.first; q < static_cast<int>(labels.size()); ++q) {
                auto& w = labels[static_cast<size_t>(q)].words;
                w.erase(std::remove_if(w.begin(), w.end(), [&](const auto& x) { return holder[x.first] < 0; }), w.end());
            }
            // The words of a copy the graph has no arm for: the core's last 30 bases and another base.
            for (int e = 1; e >= 0; --e) {
                const std::string core = e == 1 ? U.seq : flip(U.seq);
                labels.emplace_back();
                for (const char b : {'A', 'C', 'G', 'T'}) {
                    bool known = false;
                    for (const Link& l : U.ends[e])
                        known = known || g.oriented(l.to, UnitigGraph::enterOrient(l))[static_cast<size_t>(g.k() - 1)] == b;
                    if (!known) words(core.substr(core.size() - kEdge) + b, [&](uint64_t w, int) {
                        if (!own.count(w)) labels.back().words.push_back({w, e == 1 ? Lc - kEdge : -1});
                    });
                }
            }
            cores.push_back(std::move(c));
        }
        if (st.rounds == 1) { st.cores = cores.size(); st.loops = loops; }
        if (cores.empty()) break;

        // Pseudo-cores: two windows with a real cell's shape (word counts and distance) inside a
        // long unitig, at regular places, as many as the long unitigs hold up to 20 per core cell.
        std::vector<Pseudo> pseudo;
        const size_t realLabels = labels.size();
        {
            struct Shape { int na, nb, gap; };
            std::vector<Shape> shapes;
            for (const Core& c : cores) for (int i = 0; i < c.R; ++i) for (int j = 0; j < c.K; ++j) {
                const auto& A = labels[static_cast<size_t>(c.first + i)].words;
                const auto& B = labels[static_cast<size_t>(c.first + c.R + j)].words;
                const int Lc = static_cast<int>(g.nodes[c.u].seq.size());
                if (A.size() < kMinHits || B.size() < kMinHits || Lc > F.reach) continue;
                shapes.push_back({static_cast<int>(A.size()), static_cast<int>(B.size()), Lc});
            }
            size_t bases = 0;
            for (const Unitig& u : g.nodes) if (!u.deleted && u.seq.size() >= kLong) bases += u.seq.size();
            const size_t want = std::max<size_t>(400, 4 * shapes.size());
            const size_t stride = std::max<size_t>(2 * reach + kLong / 2, bases / want);
            size_t next = 0;
            for (uint32_t u = 0; !shapes.empty() && u < g.nodes.size(); ++u) {
                const Unitig& U = g.nodes[u];
                if (U.deleted || U.seq.size() < kLong) continue;
                for (size_t at = reach; at + reach < U.seq.size(); at += stride) {
                    const Shape& s = shapes[next % shapes.size()];
                    const int a1 = static_cast<int>(at), b0 = a1 + s.gap - kEdge + 1;
                    if (a1 - s.na < 0 || b0 + s.nb + kWord > static_cast<int>(U.seq.size())) continue;
                    ++next;
                    Pseudo p;
                    p.u = u; p.pos = a1; p.depth = U.coverage;
                    for (int side = 0; side < 2; ++side) {
                        const int from = side ? b0 : a1 - s.na, cnt = side ? s.nb : s.na;
                        (side ? p.b : p.a) = static_cast<int>(labels.size());
                        labels.emplace_back();
                        labels.back().local = {u};
                        words(U.seq.substr(static_cast<size_t>(from), static_cast<size_t>(cnt + kWord - 1)),
                              [&](uint64_t w, int q) { labels.back().words.push_back({w, from + q}); });
                    }
                    pseudo.push_back(p);
                }
            }
        }

        // word -> the labels that hold it
        size_t total = 0;
        for (const Label& L : labels) total += L.words.size();
        WordMap table(total + 1);
        std::vector<std::vector<std::pair<uint32_t, uint32_t>>> held;   // (label, index in its words)
        for (uint32_t q = 0; q < labels.size(); ++q) {
            labels[q].dead.assign(labels[q].words.size(), 0);
            for (uint32_t w = 0; w < labels[q].words.size(); ++w) {
                bool fresh = false;
                uint32_t& v = table.at(labels[q].words[w].first, &fresh);
                if (fresh) { v = static_cast<uint32_t>(held.size()); held.emplace_back(); }
                held[v].push_back({q, w});
            }
        }
        // A word that also occurs away from its label's own place in the graph proves nothing.
        for (uint32_t u = 0; u < g.nodes.size(); ++u) {
            if (g.nodes[u].deleted) continue;
            words(g.nodes[u].seq, [&](uint64_t w, int) {
                const uint32_t* v = table.find(w);
                if (!v) return;
                for (const auto& h : held[*v]) {
                    Label& L = labels[h.first];
                    if (!std::binary_search(L.local.begin(), L.local.end(), u)) L.dead[h.second] = 1;
                }
            });
        }
        for (auto& h : held)
            h.erase(std::remove_if(h.begin(), h.end(), [&](const auto& x) { return labels[x.first].dead[x.second] != 0; }), h.end());
        for (Label& L : labels) {
            for (size_t w = 0; w < L.words.size(); ++w) if (!L.dead[w]) L.at.push_back(L.words[w].second);
            ::steady::sort(L.at.begin(), L.at.end());
        }

        // One pass over the templates.
        std::vector<int> groupOf(labels.size(), -1);   // core, or cores.size() + pseudo-core
        for (size_t c = 0; c < cores.size(); ++c) {
            Core& C = cores[c];
            for (int q = 0; q < C.R + C.K + 2; ++q) groupOf[static_cast<size_t>(C.first + q)] = static_cast<int>(c);
            C.counts.assign(static_cast<size_t>(C.R * C.K), 0);
            C.strayIn.assign(static_cast<size_t>(C.R), 0);
            C.strayOut.assign(static_cast<size_t>(C.K), 0);
        }
        for (size_t p = 0; p < pseudo.size(); ++p)
            groupOf[static_cast<size_t>(pseudo[p].a)] = groupOf[static_cast<size_t>(pseudo[p].b)] = static_cast<int>(cores.size() + p);
        std::vector<Control> controls(pseudo.size());
        struct Local { std::unordered_map<uint64_t, uint32_t> pair; std::vector<uint32_t> stray; };
        std::vector<Local> loc(static_cast<size_t>(std::max(1, threads)));
        parallel(T.total, threads, [&](size_t tid, size_t lo, size_t hi) {
            Local& L = loc[tid];
            L.stray.assign(pseudo.size(), 0);
            std::vector<std::pair<uint32_t, int>> hits;
            for (size_t t = lo; t < hi; ++t) {
                hits.clear();
                size_t rd[2];
                const int np = T.parts(t, rd);
                for (int q = 0; q < np; ++q) {
                    Roller r;
                    const uint32_t len = reads.length(rd[q]);
                    for (uint32_t p = 0; p < len; ++p) {
                        if (!r.push(reads.baseAt(rd[q], p))) continue;
                        const uint32_t* v = table.find(r.key());
                        if (!v) continue;
                        for (const auto& h : held[*v]) {
                            auto it = std::find_if(hits.begin(), hits.end(), [&](const auto& x) { return x.first == h.first; });
                            if (it == hits.end()) hits.push_back({h.first, 1}); else ++it->second;
                        }
                    }
                }
                if (hits.size() < 2) continue;
                ::steady::sort(hits.begin(), hits.end());
                for (size_t a = 0; a < hits.size(); ++a) for (size_t b = a + 1; b < hits.size(); ++b) {
                    const uint32_t x = hits[a].first, y = hits[b].first;
                    if (groupOf[x] == groupOf[y]) {
                        const int ga = groupOf[x];
                        int needX = kMinHits, needY = kMinHits;
                        if (ga < static_cast<int>(cores.size())) {
                            const int stray = cores[static_cast<size_t>(ga)].first + cores[static_cast<size_t>(ga)].R + cores[static_cast<size_t>(ga)].K;
                            if (static_cast<int>(x) >= stray) needX = 1;
                            if (static_cast<int>(y) >= stray) needY = 1;
                        }
                        if (hits[a].second >= needX && hits[b].second >= needY) ++L.pair[(static_cast<uint64_t>(x) << 32) | y];
                    } else if (x >= realLabels && hits[a].second >= kMinHits && hits[b].second >= kMinHits) {
                        const Pseudo& p = pseudo[static_cast<size_t>(groupOf[x]) - cores.size()];
                        const Pseudo& q = pseudo[static_cast<size_t>(groupOf[y]) - cores.size()];
                        if (p.u != q.u || std::abs(p.pos - q.pos) > 2 * F.reach) ++L.stray[static_cast<size_t>(groupOf[x]) - cores.size()];
                    }
                }
            }
        });
        std::unordered_map<uint64_t, uint32_t> pair;
        for (const Local& L : loc) {
            for (const auto& x : L.pair) pair[x.first] += x.second;
            for (size_t p = 0; p < pseudo.size(); ++p) controls[p].stray += L.stray[p];
        }
        auto both = [&](int a, int b) {
            const auto it = pair.find((static_cast<uint64_t>(std::min(a, b)) << 32) | static_cast<uint64_t>(std::max(a, b)));
            return it == pair.end() ? 0.0 : static_cast<double>(it->second);
        };
        parallel(pseudo.size(), threads, [&](size_t, size_t lo, size_t hi) {
            for (size_t p = lo; p < hi; ++p) {
                controls[p].observed = both(pseudo[p].a, pseudo[p].b);
                controls[p].expected = pseudo[p].depth * F.expect(labels[static_cast<size_t>(pseudo[p].a)].at, labels[static_cast<size_t>(pseudo[p].b)].at);
            }
        });
        // windows that expect less than one template say nothing about the spread of the rate
        controls.erase(std::remove_if(controls.begin(), controls.end(), [](const Control& c) { return c.expected < 1.0; }), controls.end());
        const Calibration cal = calibrate(controls);
        if (st.rounds == 1) {
            st.windows = cal.windows; st.rate = cal.rate.value(); st.rho = cal.rho.value(); st.eta = cal.eta.value();
        }

        std::vector<Decision> dec(cores.size());
        std::vector<Evidence> ev(cores.size());
        parallel(cores.size(), threads, [&](size_t, size_t lo, size_t hi) {
            for (size_t q = lo; q < hi; ++q) {
                const Core& C = cores[q];
                const Unitig& U = g.nodes[C.u];
                Evidence& E = ev[q];
                E.entries = C.R; E.exits = C.K;
                const int outStray = C.first + C.R + C.K, inStray = outStray + 1;
                auto at = [&](int l) -> const std::vector<int>& { return labels[static_cast<size_t>(l)].at; };
                auto depth = [&](int e, int i) { return g.nodes[U.ends[e][static_cast<size_t>(i)].to].coverage; };
                const std::vector<int> pastExit{static_cast<int>(U.seq.size()) - kEdge}, beforeEntry{-1};
                for (int i = 0; i < C.R; ++i) for (int j = 0; j < C.K; ++j) {
                    E.counts.push_back(both(C.first + i, C.first + C.R + j));
                    E.expected.push_back(std::min(depth(0, i), depth(1, j)) * F.expect(at(C.first + i), at(C.first + C.R + j)));
                }
                for (int i = 0; i < C.R; ++i) {
                    E.strayEntry.push_back(both(C.first + i, outStray));
                    E.expectedStrayEntry.push_back(depth(0, i) * F.expect(at(C.first + i), pastExit, 1));
                }
                for (int j = 0; j < C.K; ++j) {
                    E.strayExit.push_back(both(C.first + C.R + j, inStray));
                    E.expectedStrayExit.push_back(depth(1, j) * F.expect(at(C.first + C.R + j), beforeEntry, 1));
                }
                dec[q] = decide(E, cal);
            }
        });

        // A pair of deep copies does not hide a thin third one: the templates against it must fit the strays
        // of the library's other cores.
        std::vector<Contrary> against(cores.size());
        for (size_t q = 0; q < cores.size(); ++q) {
            if (dec[q].pairs.empty()) continue;
            against[q] = contradictions(ev[q], dec[q].pairs);
            if (st.rounds == 1) { known.carried += against[q].carried; known.contrary += against[q].contrary; }
        }
        size_t thin = 0;
        std::vector<double> rates(cores.size(), 0.0);
        for (size_t q = 0; q < cores.size(); ++q) {
            if (dec[q].pairs.empty()) continue;
            Contrary others = known;
            if (st.rounds == 1) { others.carried -= against[q].carried; others.contrary -= against[q].contrary; }
            rates[q] = strayRate(others, cal);
            if (!hidesThinPath(ev[q], dec[q].pairs, rates[q])) continue;
            const Core& C = cores[q];
            std::string s;
            for (double x : ev[q].counts) s += (s.empty() ? "" : ",") + std::to_string(static_cast<long long>(x));
            std::fprintf(stderr, "[core-wiring-thin] round=%d unitig=%u len=%zu entries=%d exits=%d seen=%s stray_rate=%.4f left_whole=1\n",
                         st.rounds, C.u, g.nodes[C.u].seq.size(), C.R, C.K, s.c_str(), rates[q]);
            dec[q].pairs.clear();
            dec[q].reason = "thin_path";
            ++thin;
        }
        st.thin = std::max(st.thin, thin);

        // Apply, one core at a time; a core next to one already split waits for the next round.
        std::set<uint32_t> touched;
        size_t split = 0;
        for (size_t q = 0; q < cores.size(); ++q) {
            const Core& C = cores[q];
            const Decision& D = dec[q];
            bool wait = touched.count(C.u) != 0;
            for (int e = 0; e < 2; ++e) for (const Link& l : g.nodes[C.u].ends[e]) wait = wait || touched.count(l.to) != 0;
            if (trace || !act) {
                std::string s;
                char buf[96];
                for (size_t x = 0; x < ev[q].counts.size(); ++x) {
                    std::snprintf(buf, sizeof buf, "%s%.0f/%.1f", x ? "," : "", ev[q].counts[x], ev[q].expected[x] * cal.rate.value());
                    s += buf;
                }
                double sIn = 0, sOut = 0;
                for (double x : ev[q].strayEntry) sIn += x;
                for (double x : ev[q].strayExit) sOut += x;
                std::fprintf(stderr, "[core-wiring-core] round=%d unitig=%u len=%zu depth=%.1f entries=%d exits=%d seen/expected=%s stray=%.0f,%.0f joint=%.6f %s%s\n",
                             st.rounds, C.u, g.nodes[C.u].seq.size(), g.nodes[C.u].coverage, C.R, C.K, s.c_str(), sIn, sOut, D.joint, D.reason, D.pairs.empty() || !wait ? "" : " waits");
            }
            if (st.rounds == 1) ++st.evaluated;
            if (D.pairs.empty() || wait) continue;
            if (trace || !act) {
                const Unitig& U = g.nodes[C.u];
                const size_t ov = static_cast<size_t>(g.k() - 1);
                for (const auto& p : D.pairs) {
                    const Link a = U.ends[0][static_cast<size_t>(p.first)], b = U.ends[1][static_cast<size_t>(p.second)];
                    const std::string x = flip(g.oriented(a.to, UnitigGraph::enterOrient(a)).substr(ov, 1));
                    const std::string y = g.oriented(b.to, UnitigGraph::enterOrient(b)).substr(ov, 1);
                    std::string swapIn, swapOut;
                    for (const Link& l : U.ends[0]) if (!(l == a)) swapIn += flip(g.oriented(l.to, UnitigGraph::enterOrient(l)).substr(ov, 1));
                    for (const Link& l : U.ends[1]) if (!(l == b)) swapOut += g.oriented(l.to, UnitigGraph::enterOrient(l)).substr(ov, 1);
                    std::fprintf(stderr, "[core-wiring-pair] round=%d unitig=%u entry=%s exit=%s rivalEntries=%s rivalExits=%s core=%s\n",
                                 st.rounds, C.u, x.c_str(), y.c_str(), swapIn.c_str(), swapOut.c_str(), U.seq.c_str());
                }
            }
            ++split;
            st.copies += D.pairs.size();
            st.carried += against[q].carried;
            st.contrary += against[q].contrary;
            if (st.rounds > 1) { known.carried += against[q].carried; known.contrary += against[q].contrary; }
            {   // a core is sequence that its copies share: say which arms now hold a copy each
                std::string s;
                char buf[96];
                for (const auto& p : D.pairs) {
                    const Link a = g.nodes[C.u].ends[0][static_cast<size_t>(p.first)], b = g.nodes[C.u].ends[1][static_cast<size_t>(p.second)];
                    std::snprintf(buf, sizeof buf, "%s%u(%.1fx)-%u(%.1fx)", s.empty() ? "" : ",", a.to, g.nodes[a.to].coverage, b.to, g.nodes[b.to].coverage);
                    s += buf;
                }
                std::fprintf(stderr, "[core-wiring-shared] round=%d unitig=%u len=%zu depth=%.1f copies=%s contrary=%.0f left=%zu,%zu\n", st.rounds, C.u,
                             g.nodes[C.u].seq.size(), g.nodes[C.u].coverage, s.c_str(), against[q].contrary,
                             static_cast<size_t>(C.R) - D.pairs.size(), static_cast<size_t>(C.K) - D.pairs.size());
            }
            if (!act) continue;
            touched.insert(C.u);
            for (int e = 0; e < 2; ++e) for (const Link& l : g.nodes[C.u].ends[e]) touched.insert(l.to);
            splitCore(g, C.u, D.pairs);
        }
        st.split += split;
        if (!act || split == 0) break;
        g.removeDeleted();
        st.merged += g.compact();
    }
    return st;
}

}  // namespace corewire
}  // namespace ts
