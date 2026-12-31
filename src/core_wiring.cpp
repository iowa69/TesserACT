#include "core_wiring.h"
#include "arm_depth.h"
#include "copy_owner.h"
#include "dropout_single.h"
#include "envflags.h"
#include "fragment_hits.h"
#include "rule_count.h"
#include "lost_arms.h"
#include "strain_letters.h"
#include "steady_sort.h"
#include "strain_phase.h"
#include "word_tables.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

#include "worker_pool.h"
#include "program.h"

namespace ts {
namespace corewire {

namespace {

constexpr int kWord = 31;          // the anchoring word of the resolver
constexpr int kEdge = kWord - 1;   // core bases a word may borrow next to the arm
constexpr int kMinHits = 2;        // words of a label a template must hold (as LinkageCounter)
using Pairs2 = std::vector<std::pair<int, int>>;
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

template <typename F> void parallel(size_t n, int threads, F f) {
    const size_t nt = static_cast<size_t>(std::max(1, threads));
    WorkerPool pool;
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
    int longest = 0;       // of all lengths in them
    double perDepth = 0;   // template starts per base for one unit of k-mer depth
    int reach = 0;         // the longest insert worth a window (0.999 quantile)
    int maxInsert = 0;     // the longest fragment that is not explained by false pairs
    std::vector<std::pair<int, double>> byLength;   // the share of each length
    double readWords = 1;  // words of the graph in one read

    // Expected templates holding >= hits words of A and of B, one copy at unit k-mer depth. A and B
    // are word-start positions on the copy's own axis. With hitsB = 0: those of A alone.
    double expect(const std::vector<int>& A, const std::vector<int>& B, int hitsB = kMinHits) const {
        if (A.empty() || B.empty() || bins.empty()) return 0;
        return FragmentHits<int16_t>::fits(A, B, longest) ? sum(FragmentHits<int16_t>(A, B, kEdge, longest), hitsB)
                                                          : sum(FragmentHits<int32_t>(A, B, kEdge, longest), hitsB);
    }

private:
    template <class Hits> double sum(const Hits& hits, int hitsB) const {
        double all = 0;
        for (const Bin& f : bins) all += f.p * hits.places(f.r1, f.r2, f.len, kMinHits, hitsB) * Hits::kStep;
        return all * perDepth;
    }
};

constexpr size_t kLong = 3000;   // unitigs that calibrate: several inserts long

Fragments fitFragments(const UnitigGraph& g, const Templates& T, int threads, bool mixture) {
    Fragments F;
    size_t n = 0;
    for (const Unitig& u : g.nodes) if (!u.deleted && u.seq.size() >= kLong) n += u.seq.size();
    if (!n) return F;
    const UniqueWords idx(g, kWord, threads, kLong);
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
                    const uint64_t at = idx.find(r.key());
                    if (at == UniqueWords::kNone) continue;
                    const bool same = (r.f <= r.r) == ((at & 1) == 0);
                    const int up = static_cast<int>((at >> 1) & 0xffffffffu), rp = p + 1 - kWord;
                    un[q] = static_cast<uint32_t>(at >> 33);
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
    size_t longest = longestFragmentBin(facing, parallelPairs);
    if (mixture) longest = std::min(longest, lastFragmentBin(facing));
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
    for (const auto& b : F.bins) F.longest = std::max({F.longest, b.r1, b.r2, b.len});
    F.perDepth = static_cast<double>(T.total) / static_cast<double>(kmers);
    F.readWords = static_cast<double>(kmers) / static_cast<double>(T.reads.size());
    std::map<int, double> byLen;
    for (const auto& b : F.bins) byLen[b.len] += b.p;
    double acc = 0;
    F.byLength.assign(byLen.begin(), byLen.end());
    for (const auto& b : byLen) { acc += b.second; F.reach = b.first; if (acc >= 0.999) break; }
    return F;
}

std::string flip(const std::string& s) { return reverseComplement(s); }

struct Label {
    std::vector<std::pair<uint64_t, int>> words;   // word, start on the copy's axis
    std::vector<uint32_t> local;                   // unitigs the word may legitimately sit in
    std::vector<int> at;                           // positions that survived
};
struct Core {
    uint32_t u = 0;
    int first = 0;                 // label of entry 0; then the other entries, the exits, stray-exit, stray-entry
    int R = 0, K = 0;
    std::vector<double> counts, strayIn, strayOut;
    std::vector<double> held, unit;   // per arm, entries first: templates that hold it, and what a genome of unit depth would give
    std::vector<double> silent;    // of each cell: the chance that a copy going through it leaves no template
    std::vector<double> tied;      // of each cell: templates that a copy of unit depth going through it would leave
    int inside = 0;                // the label of what lies inside the piece, seen from its entries; the next one from its exits. 0: not asked
    std::vector<std::pair<double, double>> goesIn;   // of each arm: templates that hold it and the inside, and how many are due
    double against = 0;            // strainphase::Site
};
struct Pseudo { int a = 0, b = 0; double depth = 0; uint32_t u = 0; int pos = 0; };
// The arms, look after look: the words next to a core, then kWord words in a row time and again, up to the core at the other end. Only
// neighbours can share a template, and it counts for the first of the two.
struct Far {
    std::unordered_map<uint32_t, std::vector<armdepth::Look>> looks;   // by unitig, from its first letter to its last
    armdepth::Along along;
    // The depth of a unitig over that of its templates: the contigs of the shorter words weigh in it. For an arm without a word of its own
    // it is all there is.
    double lift = 0, liftSpread = 0;                                   // middle of the difference, and its variance
    bool lifted = false;
};
// The middle of the values, and how far they scatter about it (variance, from the middle distance: a few odd ones do not count).
std::pair<double, double> middle(std::vector<double> x) {
    if (x.empty()) return {0, 0};
    auto half = [](std::vector<double>& v) { ::steady::sort(v.begin(), v.end()); return 0.5 * (v[(v.size() - 1) / 2] + v[v.size() / 2]); };
    const double m = half(x);
    for (double& v : x) v = std::fabs(v - m);
    const double off = 1.4826 * half(x);
    return {m, off * off};
}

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

// How far inside a piece its words have to begin, `ways` letters or more from the end where the arms are, so that a template which holds one of them
// and an arm shows that the arm goes on in there. What two genomes share at the end of a piece both hold, also where the graph has only one of
// their versions behind it, and nobody knows how long that is: so as far in as fragments still reach often enough to be missed by the bar twice
// over. `arm`, `core`: the words of the arm and of the piece, from the piece's end on; `depth`: of the thinner arm.
int insideFrom(const Fragments& F, const std::vector<int>& arm, const std::vector<int>& core, double depth, int ways) {
    const double enough = 2 * std::log(1 + wiring::Settings{}.lambda);
    const auto due = [&](int from) { return depth * F.expect(arm, std::vector<int>(std::lower_bound(core.begin(), core.end(), from), core.end())); };
    int lo = ways, hi = core.empty() ? ways : core.back() + 1;
    if (due(lo) < enough) return lo;
    while (hi - lo > 8) { const int mid = lo + (hi - lo) / 2; (due(mid) >= enough ? lo : hi) = mid; }
    return lo;
}

// The cores with two entries and two exits, put in line: a chain goes on where both arms of a core lead to the same end of
// the next one. `turn[e]` says that arm 0 of the side is link 1 of the core's end; the chain enters by end `in`.
struct Link2 { size_t core; int in; bool turnIn, turnOut; };
struct Line { std::vector<Link2> sites; strainphase::Chain chain; };
// `lostArms`: the depth of an arm is counted from the templates; without it, it is that of its unitig.
std::vector<Line> linesOf(const UnitigGraph& g, const std::vector<Core>& cores, const std::vector<char>& asked, const Fragments& F, bool lostArms, const Far& far) {
    constexpr size_t kLongest = 400;     // places asked together
    std::unordered_map<uint32_t, size_t> coreOf;
    for (size_t q = 0; q < cores.size(); ++q) if (asked[q]) coreOf[cores[q].u] = q;
    // the core both arms of this end lead to, and the end they enter it by
    auto next = [&](uint32_t u, int e, uint32_t& v, int& ve) {
        const auto& L = g.nodes[u].ends[e];
        uint32_t to[2]; int te[2];
        for (size_t q = 0; q < 2; ++q) {
            const auto& far = g.nodes[L[q].to].ends[1 - L[q].toEnd];
            if (far.size() != 1) return false;
            to[q] = far[0].to; te[q] = far[0].toEnd;
        }
        if (to[0] != to[1] || te[0] != te[1] || to[0] == u || !coreOf.count(to[0])) return false;
        v = to[0]; ve = te[0];
        return true;
    };
    // How deep the two arms of an end are, from the templates that hold a word no other arm has: whole reads, each counted once, and nothing
    // but reads (the depth of a unitig has the weight of the carried contigs in it, which draws two genomes together).
    // Where the next core sees the same arms, its count stands beside: on a long arm both see other words.
    auto sideOf = [&](uint32_t u, int e, uint32_t first) {
        strainphase::Side s;
        const auto& L = g.nodes[u].ends[e];
        uint32_t v = 0; int ve = 0;
        const bool more = next(u, e, v, ve);
        for (size_t q = 0; q < 2; ++q) {
            const size_t i = L[0].to == first ? q : 1 - q;
            const uint32_t to = L[i].to;
            const auto ofUnitig = [&] { return strainphase::readsBehind(static_cast<double>(g.nodes[to].seq.size()) - g.k() + 1, F.readWords); };
            if (!lostArms) {
                s.depth[q] = g.nodes[to].coverage;
                s.reads[q] = ofUnitig();
                continue;
            }
            const auto it = far.looks.find(to);
            armdepth::Depth d;
            if (it != far.looks.end()) {                     // walked towards the core, and from there to the next one
                std::vector<armdepth::Look> walk = it->second;
                for (int way = 0; way < (more ? 2 : 1); ++way) {
                    if (way == 1 || !L[i].toEnd) std::reverse(walk.begin(), walk.end());
                    const armdepth::Depth one = armdepth::atEnd(walk, far.along);
                    d = way ? armdepth::either(d, one) : one;
                }
            }
            if (!(d.unit > 0) && far.lifted) {
                const double deep = std::max(g.nodes[to].coverage - far.lift, 1 / ofUnitig());
                d.unit = deep / (deep / ofUnitig() + far.liftSpread);
                d.held = deep * d.unit;
            }
            s.depth[q] = d.unit > 0 ? d.held / d.unit : 0;
            s.reads[q] = d.unit;
        }
        return s;
    };
    std::vector<Line> out;
    std::vector<char> used(cores.size(), 0);
    for (size_t start = 0; start < cores.size(); ++start) {
        if (used[start] || !asked[start]) continue;
        // back to the first core of the line (or once around a ring)
        uint32_t u = cores[start].u, v = 0; int in = 0, ve = 0;
        while (next(u, in, v, ve) && !used[coreOf[v]] && v != cores[start].u) { u = v; in = 1 - ve; }
        Line line;
        uint32_t first = g.nodes[u].ends[in][0].to;             // the arm that is number 0 of the current side
        line.chain.sides.push_back(sideOf(u, in, first));
        for (;;) {
            const size_t q = coreOf[u];
            used[q] = 1;
            Link2 l{q, in, g.nodes[u].ends[in][0].to != first, false};
            first = g.nodes[u].ends[1 - in][0].to;
            line.sites.push_back(l);
            line.chain.sides.push_back(sideOf(u, 1 - in, first));
            // counts are entries (end 0) x exits (end 1): the same two sums from either direction
            const std::vector<double>& c = cores[q].counts;
            strainphase::Site s{c[0] + c[3], c[1] + c[2]};
            s.against = cores[q].against;
            const std::vector<double>& h = cores[q].silent;
            s.unseen[0] = 0.5 * (h[1] + h[2]);                   // straight: a path too many goes crossed
            s.unseen[1] = 0.5 * (h[0] + h[3]);
            const std::vector<double>& t = cores[q].tied;
            if (t.size() == 4) {                                 // an entry and an exit of one genome are as deep as both together say
                const strainphase::Side &a = line.chain.sides[line.chain.sides.size() - 2], &b = line.chain.sides.back();
                auto deep = [&](size_t i, size_t j) {            // cell of links i (end 0) and j (end 1)
                    const size_t x = in ? j : i, y = in ? i : j;  // of the end the chain comes in by, and of the other
                    const size_t p = l.turnIn ? 1 - x : x, r = g.nodes[u].ends[1 - in][y].to == first ? 0 : 1;
                    const double unit = a.reads[p] + b.reads[r];
                    return unit > 0 ? (a.depth[p] * a.reads[p] + b.depth[r] * b.reads[r]) / unit : 0.0;
                };
                s.expected[0] = deep(0, 0) * t[0] + deep(1, 1) * t[3];
                s.expected[1] = deep(0, 1) * t[1] + deep(1, 0) * t[2];
            }
            if (l.turnIn) { std::swap(s.same, s.swapped); std::swap(s.unseen[0], s.unseen[1]); std::swap(s.expected[0], s.expected[1]); }
            for (int e = 0; e < 2; ++e) for (const Link& a : g.nodes[u].ends[e]) s.forked += g.nodes[a.to].ends[1 - a.toEnd].size() > 1;
            line.chain.sites.push_back(s);
            if (line.sites.size() >= kLongest || !next(u, 1 - in, v, ve) || used[coreOf[v]]) break;
            u = v; in = ve;
        }
        out.push_back(std::move(line));
    }
    return out;
}

// Two genomes that share k - 1 letters and no word of k leave no unitig there: their pieces meet in nothing but the overlap, every one with
// every one. To this step it is a shared piece like any other, and many reads pass it. Returns how many are put in.
size_t putBare(UnitigGraph& g) {
    const size_t ov = static_cast<size_t>(g.k() - 1), n = g.nodes.size();
    const auto same = [](std::vector<Link> a, std::vector<Link> b) {
        const auto before = [](const Link& x, const Link& y) { return x.to != y.to ? x.to < y.to : x.toEnd < y.toEnd; };
        ::steady::sort(a.begin(), a.end(), before);
        ::steady::sort(b.begin(), b.end(), before);
        return a == b;
    };
    size_t put = 0;
    for (uint32_t u = 0; u < n; ++u) for (int e = 0; e < 2; ++e) {
        if (g.nodes[u].deleted || g.nodes[u].ends[e].size() < 2) continue;
        const std::vector<Link> out = g.nodes[u].ends[e], in = g.nodes[out[0].to].ends[out[0].toEnd];
        if (in.size() < 2) continue;
        bool all = true;
        for (const Link& l : out) all = all && l.to < n && same(g.nodes[l.to].ends[l.toEnd], in);
        for (const Link& l : in) all = all && l.to < n && same(g.nodes[l.to].ends[l.toEnd], out);
        for (const Link& l : in) for (const Link& m : out) all = all && !(l == m);
        if (!all) continue;
        Unitig x;
        const std::string s = e ? g.nodes[u].seq : flip(g.nodes[u].seq);
        x.seq = s.substr(s.size() - ov);
        for (const Link& l : in) x.coverage += g.nodes[l.to].coverage;
        x.ends[0] = in;
        x.ends[1] = out;
        const uint32_t id = static_cast<uint32_t>(g.nodes.size());
        g.nodes.push_back(std::move(x));
        for (const Link& l : in) g.nodes[l.to].ends[l.toEnd] = {Link{id, 0}};
        for (const Link& l : out) g.nodes[l.to].ends[l.toEnd] = {Link{id, 1}};
        ++put;
    }
    return put;
}
// Those that nothing was decided about go out again. Returns how many.
size_t takeBare(UnitigGraph& g) {
    size_t left = 0;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        if (g.nodes[u].deleted || g.nodes[u].seq.size() >= static_cast<size_t>(g.k())) continue;
        const std::vector<Link> in = g.nodes[u].ends[0], out = g.nodes[u].ends[1];
        g.deleteNode(u);
        for (const Link& a : in) for (const Link& b : out) {
            g.nodes[a.to].ends[a.toEnd].push_back(b);
            g.nodes[b.to].ends[b.toEnd].push_back(a);
        }
        ++left;
    }
    return left;
}

// The chain as stretches of letters that two genomes share, with the single letters between them (lost_arms.h, Stretch). False when its arms
// differ in more than that somewhere: no misread letter makes such an arm. `sides`: the side of the chain each pair of arms stands at.
bool singleLetters(const UnitigGraph& g, const std::vector<Core>& cores, const Line& line, lostarms::Stretch& out, std::vector<size_t>& sides) {
    const size_t ov = static_cast<size_t>(g.k() - 1);
    const auto lengthOf = [&](uint32_t u) { return static_cast<double>(g.nodes[u].seq.size() - ov); };
    for (size_t j = 0; j <= line.sites.size(); ++j) {
        const Link2& l = line.sites[j < line.sites.size() ? j : j - 1];
        const uint32_t u = cores[l.core].u;
        const std::vector<Link>& L = g.nodes[u].ends[j < line.sites.size() ? l.in : 1 - l.in];
        std::string s[2];
        for (size_t q = 0; q < 2; ++q) s[q] = g.oriented(L[q].to, UnitigGraph::enterOrient(L[q]));
        size_t at = 0, n = 0;                                 // of an arm that ends early, as far as it goes
        for (size_t p = ov; p < std::min(s[0].size(), s[1].size()) && n < 2; ++p) if (s[0][p] != s[1][p]) { if (!n) at = p; ++n; }
        if (n != 1) return false;
        lostarms::Arms a;
        a.left = s[0].substr(at > lostarms::kAround ? at - lostarms::kAround : 0, std::min(at, lostarms::kAround));
        size_t same = at + 1;
        while (same < std::min({s[0].size(), s[1].size(), at + 1 + lostarms::kAround}) && s[0][same] == s[1][same]) ++same;
        a.right = s[0].substr(at + 1, same - at - 1);
        for (size_t q = 0; q < 2; ++q) a.letter[q] = s[q][at];
        out.arms.push_back(std::move(a));
        sides.push_back(j);
        if (j < line.sites.size()) out.letters += lengthOf(u);
        if (j > 0 && j < line.sites.size()) continue;
        const auto &x = g.nodes[L[0].to].ends[1 - L[0].toEnd], &y = g.nodes[L[1].to].ends[1 - L[1].toEnd];      // the piece beyond the ends of the chain
        if (x.size() == 1 && y.size() == 1 && x[0] == y[0] && x[0].to != u) out.letters += lengthOf(x[0].to);
    }
    return true;
}

}  // namespace

bool comesBack(const UnitigGraph& g, uint32_t core, size_t reach) {
    const size_t ov = static_cast<size_t>(g.k() - 1);
    std::set<std::pair<size_t, uint64_t>> open;           // letters beyond the core, then node and direction: the shortest first
    std::set<uint64_t> done;
    for (const Link& l : g.nodes[core].ends[1]) open.insert({0, (static_cast<uint64_t>(l.to) << 1) | static_cast<uint64_t>(UnitigGraph::enterOrient(l))});
    while (!open.empty()) {
        const auto [far, at] = *open.begin();
        open.erase(open.begin());
        const uint32_t u = static_cast<uint32_t>(at >> 1);
        if (u == core) return true;
        if (!done.insert(at).second) continue;
        const size_t next = far + g.nodes[u].seq.size() - ov;
        if (next > reach) continue;
        for (const Link& l : g.exits(u, static_cast<int>(at & 1))) open.insert({next, (static_cast<uint64_t>(l.to) << 1) | static_cast<uint64_t>(UnitigGraph::enterOrient(l))});
    }
    return false;
}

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

size_t rowReach(const std::vector<std::pair<int, double>>& lengths, double starts, double seen, double rho) {
    if (!(seen > 0) || !(starts > 0) || lengths.empty()) return 0;
    const double bar = 1.0 / (1.0 + wiring::Settings{}.lambda);
    auto explains = [&](int apart) {
        double m = 0;
        for (const auto& l : lengths) if (l.first > apart) m += l.second * (l.first - apart);
        m *= starts;
        if (!(m > 0)) return false;
        const double lq = std::log(m / (rho + m));
        double lp = rho * std::log(rho / (rho + m)), below = 0;
        for (long x = 0; x < std::lround(seen); ++x) {
            below += std::exp(lp);
            lp += std::log((static_cast<double>(x) + rho) / (static_cast<double>(x) + 1.0)) + lq;
        }
        return 1.0 - below >= bar;
    };
    if (!explains(0)) return 0;
    int lo = 0, hi = lengths.back().first;               // it explains them at lo, never at hi
    while (hi - lo > 1) { const int mid = lo + (hi - lo) / 2; (explains(mid) ? lo : hi) = mid; }
    return static_cast<size_t>(lo);
}

// P(X >= n) for a Poisson mean. exp(-mean) is 0 from 745 on, and the sum then calls every count likely; `deep`: by logarithms, right for any mean.
static double poissonTail(double n, double mean, bool deep) {
    double term = std::exp(-mean), below = 0;
    if (deep && mean > 0) {
        for (double i = 0; i < n; ++i) below += std::exp(i * std::log(mean) - mean - std::lgamma(i + 1));
        return std::max(0.0, 1.0 - below);
    }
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

size_t lastFragmentBin(const std::vector<uint64_t>& facing) {
    double all = 0, sum = 0;
    size_t top = 0, low = 0, high = 0;                          // the commonest length, and the tenth and the last tenth of all
    for (size_t x = 0; x < facing.size(); ++x) { all += static_cast<double>(facing[x]); if (facing[x] > facing[top]) top = x; }
    for (size_t x = 0; x < facing.size(); ++x) {
        if (sum < 0.1 * all) low = x;
        if (sum < 0.9 * all) high = x;
        sum += static_cast<double>(facing[x]);
    }
    const size_t wide = std::max<size_t>(1, high - low);
    double beyond = 0;
    for (size_t x = top; x < facing.size(); ++x) beyond += static_cast<double>(facing[x]);
    for (size_t x = top; x + wide < facing.size(); ++x) {
        double here = 0;
        for (size_t y = x; y < x + wide; ++y) here += static_cast<double>(facing[y]);
        const double left = beyond;                              // from x on
        beyond -= static_cast<double>(facing[x]);
        if (here * static_cast<double>(facing.size() - x - wide) <= (left - here) * static_cast<double>(wide)) return x;
    }
    return facing.empty() ? 0 : facing.size() - 1;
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
    const bool deep = env::on("TESSERACT_DEEP_THIN_PATH", false);
    std::vector<double> row(static_cast<size_t>(e.entries), 0.0), col(static_cast<size_t>(e.exits), 0.0);
    for (const auto& p : pairs)
        row[static_cast<size_t>(p.first)] = col[static_cast<size_t>(p.second)] = e.counts[static_cast<size_t>(p.first * e.exits + p.second)];
    for (int i = 0; i < e.entries; ++i) for (int j = 0; j < e.exits; ++j) {
        if (std::find(pairs.begin(), pairs.end(), std::make_pair(i, j)) != pairs.end()) continue;
        // a chimera of either pair can fall here
        const double carried = row[static_cast<size_t>(i)] + col[static_cast<size_t>(j)], seen = e.counts[static_cast<size_t>(i * e.exits + j)];
        if (carried <= 0 || !(poissonTail(seen, rate * carried, deep) < 0.05)) continue;
        if (deep && !(poissonTail(seen, rate * carried, false) < 0.05))
            fired::add(fired::DeepThinPath, 1, "seen=" + std::to_string(std::lround(seen)) + " carried=" + std::to_string(std::lround(carried)) + " strays_expected=" + std::to_string(rate * carried));
        return true;
    }
    return false;
}

namespace {
// ln of how likely n templates are where m are expected and the local rate has gamma shape `rho`
double spreadLog(double n, double m, double rho) {
    return std::lgamma(n + rho) - std::lgamma(rho) - std::lgamma(n + 1) + rho * std::log(rho / (rho + m)) + n * std::log(m / (rho + m));
}
}  // namespace

// Two kinds of windows, fitted together by expectation and maximisation: those of the library's one spread, and
// those that say nothing about it, as the piece there is not what its depth says; they have the widest spread the
// solver knows. How many there are is learned, and every window counts as far as it is of the first kind.
void withoutOddWindows(const std::vector<Control>& controls, Calibration& c) {
    std::vector<Control> x;
    for (const Control& w : controls) if (w.expected > 0) x.push_back(w);
    if (x.size() < 2) return;
    const double wide = c.rho.min_val;
    std::vector<double> own(x.size(), 1.0);
    double odd = 1.0 / static_cast<double>(x.size() + 1), rate = c.rate.estimate, rho = c.rho.max_val;
    for (int round = 0; round < 100; ++round) {
        double n = 0, e = 0;
        for (size_t i = 0; i < x.size(); ++i) { n += own[i] * x[i].observed; e += own[i] * x[i].expected; }
        if (!(n > 0) || !(e > 0)) return;
        rate = n / e;
        auto fit = [&](double lnRho) {
            double sum = 0;
            for (size_t i = 0; i < x.size(); ++i) if (own[i] > 1e-6) sum += own[i] * spreadLog(x[i].observed, rate * x[i].expected, std::exp(lnRho));
            return sum;
        };
        double lo = std::log(c.rho.min_val), hi = std::log(c.rho.max_val);
        const double golden = 0.5 * (std::sqrt(5.0) - 1.0);
        double a = hi - golden * (hi - lo), b = lo + golden * (hi - lo), fa = fit(a), fb = fit(b);
        while (hi - lo > 1e-3) {
            if (fa > fb) { hi = b; b = a; fb = fa; a = hi - golden * (hi - lo); fa = fit(a); }
            else { lo = a; a = b; fa = fb; b = lo + golden * (hi - lo); fb = fit(b); }
        }
        const double before = rho;
        rho = std::exp(0.5 * (lo + hi));
        double others = 0, moved = 0;
        for (size_t i = 0; i < x.size(); ++i) {
            const double m = rate * x[i].expected, gap = spreadLog(x[i].observed, m, wide) - spreadLog(x[i].observed, m, rho);
            const double p = 1.0 / (1.0 + odd / (1.0 - odd) * std::exp(std::min(gap, 700.0)));
            moved = std::max(moved, std::fabs(p - own[i]));
            own[i] = p; others += 1.0 - p;
        }
        odd = std::clamp(others / static_cast<double>(x.size()), 1e-9, 0.5);
        if (round > 0 && moved < 1e-3 && std::fabs(rho - before) < 1e-2 * rho) break;
    }
    c.rate.estimate = rate;
    c.rho.estimate = rho;
    c.odd = odd;
}

Calibration calibrate(const std::vector<Control>& controls, bool oddWindows) {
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
    if (oddWindows) withoutOddWindows(controls, c);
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

Stats run(UnitigGraph& g, const SequenceStore& reads, int threads, bool act, bool trace, bool phase,
          std::vector<dsingle::Junction>* blanks, double letterError, bool lostArms) {
    Stats st;
    lostArms = lostArms && phase;
    const Templates T(reads);
    if (T.total == 0 || g.k() < kWord) return st;
    const Fragments F = fitFragments(g, T, threads, lostArms);
    if (F.bins.empty()) return st;
    const size_t reach = static_cast<size_t>(F.reach);
    st.maxInsert = F.maxInsert;
    // Letters that only the thinner of two genomes has, back into the graph: a piece that holds the deeper one's is not shared.
    lostarms::Stats lost;
    const double proven = wiring::Settings{}.lambda / (1.0 + wiring::Settings{}.lambda);
    if constexpr (kMeta) if (lostArms && act) lost = lostarms::putBack(g, reads, threads, letterError, proven, trace);
    // 1: after the last round every copy is asked whether its genome has the text, 2: and ends where it has not
    const long long owner = kMeta && lostArms && act ? env::integer("TESSERACT_COPY_OWNER", 0) : 0;
    std::vector<copyowner::Shared> written;                  // the pieces that got copies
    // 1: stretches of k - 1 letters are shared pieces, too
    const long long longer = kMeta && phase && act ? env::integer("TESSERACT_STRAIN_CHAIN", 0) : 0;
    if (longer & 1) st.bare = putBare(g);
    Contrary known;                      // over the cores of the first round and those split later
    strainphase::Model model;            // learned while every place is still there: later only the hard ones are left
    Far far;
    const bool through = phase && env::on("TESSERACT_STRAIN_THROUGH", false);
    std::unordered_set<std::string> unproven;                // thin arms of chains that may be one genome with misread letters
    const auto oneWay = [](const std::string& s) { std::string t = flip(s); return std::min(s, t); };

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
            cores.push_back(std::move(c));
        }
        std::vector<std::vector<Label>> labelsOf(cores.size());
        shareOut(cores.size(), threads, [&](size_t at) {
            const uint32_t u = cores[at].u;
            const Unitig& U = g.nodes[u];
            std::vector<Label>& mine = labelsOf[at];
            const int Lc = static_cast<int>(U.seq.size());
            std::set<uint64_t> own;
            words(U.seq, [&](uint64_t w, int) { own.insert(w); });
            std::map<uint64_t, int> holder;   // word -> label, -1 when two arms hold it
            for (int e = 0; e < 2; ++e) {
                const std::string core = e == 1 ? U.seq : flip(U.seq);
                const std::string edge = core.substr(core.size() - kEdge);
                for (const Link& l : U.ends[e]) {
                    const int id = static_cast<int>(mine.size());
                    mine.emplace_back();
                    Label& L = mine.back();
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
            for (Label& L : mine) {
                auto& w = L.words;
                w.erase(std::remove_if(w.begin(), w.end(), [&](const auto& x) { return holder[x.first] < 0; }), w.end());
            }
            // The words of a copy the graph has no arm for: the core's last 30 bases and another base.
            for (int e = 1; e >= 0; --e) {
                const std::string core = e == 1 ? U.seq : flip(U.seq);
                mine.emplace_back();
                for (const char b : {'A', 'C', 'G', 'T'}) {
                    bool known = false;
                    for (const Link& l : U.ends[e])
                        known = known || g.oriented(l.to, UnitigGraph::enterOrient(l))[static_cast<size_t>(g.k() - 1)] == b;
                    if (!known) words(core.substr(core.size() - kEdge) + b, [&](uint64_t w, int) {
                        if (!own.count(w)) mine.back().words.push_back({w, e == 1 ? Lc - kEdge : -1});
                    });
                }
            }
            if (!through || cores[at].R != 2 || cores[at].K != 2) return;
            cores[at].inside = static_cast<int>(mine.size());
            for (int e = 0; e < 2; ++e) {                     // positions from the end of the core where the arms are, the arms' own below 0
                const size_t i = 2 * static_cast<size_t>(e), thin = i + (g.nodes[U.ends[e][1].to].coverage < g.nodes[U.ends[e][0].to].coverage);
                const auto fromEnd = [&](int p) { return e ? Lc - kWord - p : p; };
                std::vector<int> arm, core;
                for (const auto& w : mine[thin].words) arm.push_back(fromEnd(w.second));
                for (int d = 0; d + kWord <= Lc && d < static_cast<int>(reach); ++d) core.push_back(d);
                ::steady::sort(arm.begin(), arm.end());
                const int from = insideFrom(F, arm, core, g.nodes[U.ends[e][thin - i].to].coverage, g.k() - kWord);
                mine.emplace_back();
                mine.back().local = {u};
                words(U.seq, [&](uint64_t w, int p) { if (const int d = fromEnd(p); d >= from && d < static_cast<int>(reach)) mine.back().words.push_back({w, p}); });
            }
        });
        for (size_t q = 0; q < cores.size(); ++q) {
            cores[q].first = static_cast<int>(labels.size());
            if (cores[q].inside) cores[q].inside += cores[q].first;
            for (Label& L : labelsOf[q]) labels.push_back(std::move(L));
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
            std::vector<std::pair<int, int>> window;   // of each new label: first word, words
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
                        (side ? p.b : p.a) = static_cast<int>(realLabels + window.size());
                        window.push_back(side ? std::make_pair(b0, s.nb) : std::make_pair(a1 - s.na, s.na));
                    }
                    pseudo.push_back(p);
                }
            }
            labels.resize(realLabels + window.size());
            shareOut(window.size(), threads, [&](size_t q) {
                const auto [from, count] = window[q];
                const uint32_t u = pseudo[q / 2].u;
                Label& L = labels[realLabels + q];
                L.local = {u};
                words(g.nodes[u].seq.substr(static_cast<size_t>(from), static_cast<size_t>(count + kWord - 1)),
                      [&, from = from](uint64_t w, int at) { L.words.push_back({w, from + at}); });
            });
        }

        // The arms from one end to the other: how deep the genome is further out says what the ends are, too.
        struct Near { uint32_t core = 0; int end = 0; uint8_t toEnd = 0; };
        const uint32_t none = UINT32_MAX;
        std::map<uint32_t, std::array<uint32_t, 2>> nearOf;            // arm -> the labels at its first and at its last letter
        std::vector<Near> nearAt(lostArms ? realLabels : 0);
        std::vector<std::pair<uint32_t, std::vector<uint32_t>>> rows;  // arm, its labels from the first letter to the last
        std::vector<uint32_t> after(labels.size(), none);              // the next label on the same arm
        const size_t farFirst = labels.size();
        std::vector<std::pair<uint32_t, int>> looksAt;                 // unitig, first word
        if (lostArms) {
            for (size_t q = 0; q < cores.size(); ++q) for (int e = 0; e < 2; ++e) {
                const auto& L = g.nodes[cores[q].u].ends[e];
                for (size_t i = 0; i < L.size(); ++i) {
                    const uint32_t id = static_cast<uint32_t>(cores[q].first + (e ? cores[q].R : 0)) + static_cast<uint32_t>(i);
                    nearAt[id] = {static_cast<uint32_t>(q), e, static_cast<uint8_t>(L[i].toEnd)};
                    auto& ends = nearOf.emplace(L[i].to, std::array<uint32_t, 2>{none, none}).first->second;
                    if (ends[L[i].toEnd] == none) ends[L[i].toEnd] = id;
                }
            }
            const int far = static_cast<int>(reach), label = g.k() - 1 + far;    // no template sees places further apart; letters under a label at a core
            for (const auto& [v, ends] : nearOf) {
                const int size = static_cast<int>(g.nodes[v].seq.size());
                rows.push_back({v, {}});
                std::vector<uint32_t>& row = rows.back().second;
                if (ends[0] != none) row.push_back(ends[0]);
                int before = -2 * far, last = ends[0] != none ? std::min(size, label) - kWord : -far;   // last words of the two labels before
                const int stop = ends[1] != none ? std::max(0, size - label) : size + far;              // first word of the label at the other core
                for (;;) {
                    const int x = std::max({0, before + far, last + 1}), end = x + kWord - 1;
                    if (end + kWord > size || end >= stop || stop < last + far) break;
                    row.push_back(static_cast<uint32_t>(farFirst + looksAt.size()));
                    looksAt.push_back({v, x});
                    before = last;
                    last = end;
                }
                if (ends[1] != none) row.push_back(ends[1]);
            }
            labels.resize(farFirst + looksAt.size());
            after.resize(labels.size(), none);
            for (const auto& r : rows) for (size_t j = 1; j < r.second.size(); ++j) after[r.second[j - 1]] = r.second[j];
            shareOut(looksAt.size(), threads, [&](size_t q) {
                const auto [v, x] = looksAt[q];
                Label& L = labels[farFirst + q];
                L.local = {v};
                words(g.nodes[v].seq.substr(static_cast<size_t>(x), 2 * kWord - 1), [&, x = x](uint64_t w, int p) { L.words.push_back({w, x + p}); });
            });
        }

        // word -> the labels that hold it, and which of their words it is
        using Holders = ValuesOf<uint64_t, std::pair<uint32_t, uint32_t>>;
        std::vector<size_t> firstWord(labels.size() + 1, 0);
        for (size_t q = 0; q < labels.size(); ++q) firstWord[q + 1] = firstWord[q] + labels[q].words.size();
        const size_t total = firstWord.back();
        std::vector<std::atomic<uint8_t>> dead(total);
        for (auto& x : dead) x.store(0, std::memory_order_relaxed);
        auto living = [&](auto&& give) {
            for (size_t q = 0; q < labels.size(); ++q)
                for (size_t w = 0; w < labels[q].words.size(); ++w)
                    if (!dead[firstWord[q] + w]) give(labels[q].words[w].first, {static_cast<uint32_t>(q), static_cast<uint32_t>(w)});
        };
        Holders held(total, threads, living);
        // A word that also occurs away from its label's own place in the graph proves nothing.
        eachUnitig(g, threads, [&](uint32_t u) {
            words(g.nodes[u].seq, [&](uint64_t w, int) {
                held.each(w, [&](const std::pair<uint32_t, uint32_t>& h) {
                    const Label& L = labels[h.first];
                    if (!std::binary_search(L.local.begin(), L.local.end(), u)) dead[firstWord[h.first] + h.second].store(1, std::memory_order_relaxed);
                });
            });
        });
        held = Holders();
        held = Holders(total, threads, living);
        shareOut(labels.size(), threads, [&](size_t q) {
            Label& L = labels[q];
            for (size_t w = 0; w < L.words.size(); ++w) if (!dead[firstWord[q] + w]) L.at.push_back(L.words[w].second);
            ::steady::sort(L.at.begin(), L.at.end());
        });

        // One pass over the templates.
        std::vector<int> groupOf(labels.size(), -1);   // core, or cores.size() + pseudo-core
        for (size_t c = 0; c < cores.size(); ++c) {
            Core& C = cores[c];
            for (int q = 0; q < C.R + C.K + (C.inside ? 4 : 2); ++q) groupOf[static_cast<size_t>(C.first + q)] = static_cast<int>(c);
            C.counts.assign(static_cast<size_t>(C.R * C.K), 0);
            C.strayIn.assign(static_cast<size_t>(C.R), 0);
            C.strayOut.assign(static_cast<size_t>(C.K), 0);
        }
        for (size_t p = 0; p < pseudo.size(); ++p)
            groupOf[static_cast<size_t>(pseudo[p].a)] = groupOf[static_cast<size_t>(pseudo[p].b)] = static_cast<int>(cores.size() + p);
        std::vector<Control> controls(pseudo.size());
        struct Local { std::unordered_map<uint64_t, uint32_t> pair; std::vector<uint32_t> stray, held, shared; };   // shared: with the label after it
        std::vector<Local> loc(static_cast<size_t>(std::max(1, threads)));
        parallel(T.total, threads, [&](size_t tid, size_t lo, size_t hi) {
            Local& L = loc[tid];
            L.stray.assign(pseudo.size(), 0);
            if (lostArms) { L.held.assign(labels.size(), 0); L.shared.assign(labels.size(), 0); }
            std::vector<std::pair<uint32_t, int>> hits;
            std::vector<uint64_t> keys;
            for (size_t t = lo; t < hi; ++t) {
                hits.clear();
                keys.clear();
                size_t rd[2];
                const int np = T.parts(t, rd);
                for (int q = 0; q < np; ++q) {
                    Roller r;
                    const uint32_t len = reads.length(rd[q]);
                    for (uint32_t p = 0; p < len; ++p) {
                        if (r.push(reads.baseAt(rd[q], p))) keys.push_back(r.key());
                    }
                }
                held.eachOf(keys, [&](const std::pair<uint32_t, uint32_t>& h) {
                    auto it = std::find_if(hits.begin(), hits.end(), [&](const auto& x) { return x.first == h.first; });
                    if (it == hits.end()) hits.push_back({h.first, 1}); else ++it->second;
                });
                if (lostArms) {
                    for (const auto& h : hits) if (h.second >= kMinHits) {
                        ++L.held[h.first];
                        if (after[h.first] != none) for (const auto& n : hits) L.shared[h.first] += n.first == after[h.first] && n.second >= kMinHits;
                    }
                    hits.erase(std::remove_if(hits.begin(), hits.end(), [&](const auto& h) { return h.first >= farFirst; }), hits.end());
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
                            if (static_cast<int>(x) >= stray && static_cast<int>(x) < stray + 2) needX = 1;
                            if (static_cast<int>(y) >= stray && static_cast<int>(y) < stray + 2) needY = 1;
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
        if (lostArms) shareOut(cores.size(), threads, [&](size_t q) {
            Core& C = cores[q];
            for (int i = 0; i < C.R + C.K; ++i) {
                const size_t l = static_cast<size_t>(C.first + i);
                double n = 0;
                for (const Local& L : loc) n += L.held.empty() ? 0 : L.held[l];
                C.held.push_back(n);
                C.unit.push_back(F.expect(labels[l].at, labels[l].at, 0));
            }
        });
        far.looks.clear();
        if (lostArms) {
            auto sum = [&](const std::vector<uint32_t> Local::*of, uint32_t l) { double n = 0; for (const Local& L : loc) n += (L.*of).empty() ? 0 : (L.*of)[l]; return n; };
            std::vector<std::vector<armdepth::Look>> arms(rows.size());
            shareOut(rows.size(), threads, [&](size_t r) {
                const auto& [v, row] = rows[r];
                const int size = static_cast<int>(g.nodes[v].seq.size());
                std::vector<int> at, old;                              // places of the words on the arm
                for (size_t j = 0; j < row.size(); ++j) {
                    old.swap(at);
                    at = labels[row[j]].at;
                    if (row[j] < farFirst) {
                        const Near& N = nearAt[row[j]];
                        const int Lc = static_cast<int>(g.nodes[cores[N.core].u].seq.size());
                        for (int& x : at) {
                            const int o = g.k() - 1 - kEdge + (N.end ? x - Lc + kEdge : -x - 1);     // away from the core
                            x = N.toEnd ? size - kWord - o : o;
                        }
                        ::steady::sort(at.begin(), at.end());
                    }
                    if (at.empty()) continue;
                    armdepth::Look l{0.5 * (at.front() + at.back()), sum(&Local::held, row[j]), F.expect(at, at, 0)};
                    if (j > 0 && !old.empty()) {
                        l.held -= sum(&Local::shared, row[j - 1]);
                        l.unit -= F.expect(old, at);
                        if (at.front() <= old.back() && !arms[r].empty()) {                              // the labels of two cores over one short arm
                            arms[r].back().held += l.held;
                            arms[r].back().unit += std::max(0.0, l.unit);
                            continue;
                        }
                    }
                    if (l.unit > 0) arms[r].push_back(l);
                }
            });
            if (st.rounds == 1) {
                far.along = armdepth::learn(arms, threads);
                std::fprintf(stderr, "[arm-depth] arms=%zu looks=%zu learned: spread=%.2e drift=%.2e breaks=%.2e\n", arms.size(), far.along.looks, far.along.spread, far.along.drift, far.along.breaks);
            }
            for (size_t r = 0; r < rows.size(); ++r) {
                if (trace && st.rounds == 1) for (const armdepth::Look& l : arms[r])
                    std::fprintf(stderr, "[arm-look] unitig=%u len=%zu depth=%.2f at=%.0f held=%.0f unit=%.4f\n", rows[r].first, g.nodes[rows[r].first].seq.size(), g.nodes[rows[r].first].coverage, l.at, l.held, l.unit);
                far.looks.emplace(rows[r].first, std::move(arms[r]));
            }
        }
        if (lostArms && st.rounds == 1) {
            std::vector<double> over;
            for (const Core& C : cores) for (int i = 0; i < C.R + C.K; ++i) {
                const size_t a = static_cast<size_t>(i);
                const uint32_t to = i < C.R ? g.nodes[C.u].ends[0][a].to : g.nodes[C.u].ends[1][a - static_cast<size_t>(C.R)].to;
                if (C.unit[a] > 0) over.push_back(g.nodes[to].coverage - C.held[a] / C.unit[a]);
            }
            far.lifted = !over.empty();
            std::tie(far.lift, far.liftSpread) = middle(std::move(over));
            std::fprintf(stderr, "[arm-depth] unitigs over templates: %.2f, variance %.2f reach=%zu\n", far.lift, far.liftSpread, reach);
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
        // The same rate for depths that are counted in templates.
        double tieRate = 0;
        if (lostArms) {
            std::vector<double> want(pseudo.size(), 0);
            shareOut(pseudo.size(), threads, [&](size_t p) {
                const size_t a = static_cast<size_t>(pseudo[p].a), b = static_cast<size_t>(pseudo[p].b);
                const double unit = F.expect(labels[a].at, labels[a].at, 0) + F.expect(labels[b].at, labels[b].at, 0);
                double n = 0;
                for (const Local& L : loc) n += L.held.empty() ? 0 : L.held[a] + L.held[b];
                if (unit > 0) want[p] = n / unit * F.expect(labels[a].at, labels[b].at);
            });
            double seen = 0, all = 0;
            for (size_t p = 0; p < pseudo.size(); ++p) if (want[p] > 0) { seen += controls[p].observed; all += want[p]; }
            if (all > 0) tieRate = seen / all;
        }
        // windows that expect less than one template say nothing about the spread of the rate
        controls.erase(std::remove_if(controls.begin(), controls.end(), [](const Control& c) { return c.expected < 1.0; }), controls.end());
        const Calibration cal = calibrate(controls, env::on("TESSERACT_WIRING_ODD_WINDOWS", false));
        if (trace) std::fprintf(stderr, "[core-wiring-cal] round=%d windows=%d odd=%.4f rate=%.4f rho=%.2f eta=%.4f\n", st.rounds, cal.windows, cal.odd, cal.rate.value(), cal.rho.value(), cal.eta.value());
        if (st.rounds == 1) {
            st.windows = cal.windows; st.rate = cal.rate.value(); st.rho = cal.rho.value(); st.eta = cal.eta.value();
        }

        std::vector<Decision> dec(cores.size());
        std::vector<Evidence> ev(cores.size());
        parallel(cores.size(), threads, [&](size_t, size_t lo, size_t hi) {
            for (size_t q = lo; q < hi; ++q) {
                Core& C = cores[q];
                const Unitig& U = g.nodes[C.u];
                Evidence& E = ev[q];
                E.entries = C.R; E.exits = C.K;
                const int outStray = C.first + C.R + C.K, inStray = outStray + 1;
                auto at = [&](int l) -> const std::vector<int>& { return labels[static_cast<size_t>(l)].at; };
                auto depth = [&](int e, int i) { return g.nodes[U.ends[e][static_cast<size_t>(i)].to].coverage; };
                const std::vector<int> pastExit{static_cast<int>(U.seq.size()) - kEdge}, beforeEntry{-1};
                for (int i = 0; i < C.R; ++i) for (int j = 0; j < C.K; ++j) {
                    E.counts.push_back(both(C.first + i, C.first + C.R + j));
                    const double unit = F.expect(at(C.first + i), at(C.first + C.R + j));
                    E.expected.push_back(std::min(depth(0, i), depth(1, j)) * unit);
                    if (tieRate > 0) C.tied.push_back(tieRate * unit);
                }
                for (int i = 0; i < C.R; ++i) {
                    E.strayEntry.push_back(both(C.first + i, outStray));
                    E.expectedStrayEntry.push_back(depth(0, i) * F.expect(at(C.first + i), pastExit, 1));
                }
                for (int j = 0; j < C.K; ++j) {
                    E.strayExit.push_back(both(C.first + C.R + j, inStray));
                    E.expectedStrayExit.push_back(depth(1, j) * F.expect(at(C.first + C.R + j), beforeEntry, 1));
                }
                if (C.inside) for (int e = 0; e < 2; ++e) for (int i = 0; i < 2; ++i) {
                    const int arm = C.first + 2 * e + i;
                    const double due = cal.rate.value() * depth(e, i) * F.expect(at(arm), at(C.inside + e));
                    C.goesIn.push_back({both(arm, C.inside + e), due});
                    C.against += strainphase::notInside(C.goesIn.back().first, due, cal.eta.value(), cal.rho.value());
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

        // What one core's templates leave open, its whole chain may settle: every place with the depths of both genomes.
        std::vector<char> byChain(cores.size(), 0);
        std::vector<Line> lines;
        std::vector<strainphase::Chain> chains;
        std::vector<char> oneGenome;                         // chains that nothing may be said about
        std::set<uint32_t> misread;                          // arms that are no genome's
        const double sureEnough = wiring::Settings{}.lambda / (1.0 + wiring::Settings{}.lambda);
        // From where on two genomes are led through a place. That a chain is one misread genome stays at `sureEnough`: arms are taken away there.
        const double bar = static_cast<double>(env::integer("TESSERACT_STRAIN_BAR", static_cast<long long>(wiring::Settings{}.lambda)));
        const double pairedFrom = bar / (1.0 + bar);
        auto pairsOf = [](const Link2& l, bool swapped) { return swapped != l.turnIn ? Pairs2{{0, 1}, {1, 0}} : Pairs2{{0, 0}, {1, 1}}; };
        // the places `from` .. `to` of a chain as one line of the log, `len` letters from the first shared piece to the last
        auto tell = [&](const char* round, size_t c, size_t from, size_t to, size_t len, const strainphase::Verdict& v, const std::string& note) {
            const Link2 &l = lines[c].sites[from], &e = lines[c].sites[to];
            const Unitig &U = g.nodes[cores[l.core].u], &V = g.nodes[cores[e.core].u];
            const auto &a = chains[c].sides[from], &b = chains[c].sides[to + 1];
            const Link x[2] = {U.ends[l.in][l.turnIn ? 1 : 0], U.ends[l.in][l.turnIn ? 0 : 1]}, y[2] = {V.ends[1 - e.in][0], V.ends[1 - e.in][1]};
            auto word = [&](const Link& w) { return g.oriented(w.to, UnitigGraph::enterOrient(w)).substr(0, static_cast<size_t>(g.k())); };
            auto far = [&](const Link& w) { return g.nodes[w.to].ends[1 - w.toEnd].size(); };
            std::string in;
            for (const auto& x : cores[l.core].goesIn) in += (in.empty() ? "" : ",") + std::to_string(std::lround(x.first)) + "/" + std::to_string(std::lround(x.second));
            std::fprintf(stderr, "[strain-phase] round=%s chain=%zu/%zu place=%zu unitig=%u len=%zu depth=%.1f arms=%.1f/%.1f:%.1f/%.1f reads=%.1f/%.1f:%.1f/%.1f "
                                 "far=%zu/%zu:%zu/%zu ids=%u/%u:%u/%u unseen=%.2f/%.2f ties=%.0f:%.0f inside=%s against=%.1f same=%.4f swapped=%.4f mixed=%.4f was=%s a0=%s a1=%s b0=%s b1=%s\n",
                         round, c, lines[c].sites.size(), from, cores[l.core].u, len, U.coverage, a.depth[0], a.depth[1], b.depth[0], b.depth[1],
                         a.reads[0], a.reads[1], b.reads[0], b.reads[1], far(x[0]), far(x[1]), far(y[0]), far(y[1]),
                         x[0].to, x[1].to, y[0].to, y[1].to, chains[c].sites[from].unseen[0], chains[c].sites[from].unseen[1],
                         chains[c].sites[from].same, chains[c].sites[from].swapped, in.c_str(), chains[c].sites[from].against, v.same, v.swapped, v.mixed, note.c_str(),
                         flip(word(x[0])).c_str(), flip(word(x[1])).c_str(), word(y[0]).c_str(), word(y[1]).c_str());
        };
        if (phase) {
            for (size_t q = 0; q < cores.size(); ++q) {
                cores[q].counts = ev[q].counts;
                cores[q].silent.clear();
                for (double x : ev[q].expected) cores[q].silent.push_back(std::pow(1 + cal.rate.value() * x / cal.rho.value(), -cal.rho.value()));
            }
            std::vector<char> asked(cores.size(), 0);
            shareOut(cores.size(), threads, [&](size_t q) {
                if (cores[q].R != 2 || cores[q].K != 2) return;
                const auto& n = ev[q].counts;
                const Unitig& U = g.nodes[cores[q].u];
                double depth = 0;
                for (int e = 0; e < 2; ++e) for (const Link& l : U.ends[e]) depth = std::max(depth, g.nodes[l.to].coverage);
                // the templates that would decide: could fragments over two copies in a row have left them?
                const double seen = n[0] + n[3] >= n[1] + n[2] ? std::max(n[0], n[3]) : std::max(n[1], n[2]);
                const size_t apart = rowReach(F.byLength, cal.rate.value() * depth * F.perDepth, seen, cal.rho.value());
                const size_t both = 2 * U.seq.size() - static_cast<size_t>(g.k() - 1);   // the two copies themselves
                asked[q] = apart < both || !comesBack(g, cores[q].u, apart - both);
            });
            lines = linesOf(g, cores, asked, F, lostArms, far);
            size_t inRow = 0;
            for (size_t q = 0; q < cores.size(); ++q) inRow += cores[q].R == 2 && cores[q].K == 2 && !asked[q];
            if (st.rounds == 1) st.inRow = inRow;
            for (const Line& l : lines) chains.push_back(l.chain);
            oneGenome.assign(lines.size(), 0);
            const auto armOf = [&](const Line& l, size_t j, size_t q) {
                const Link2& s = l.sites[j < l.sites.size() ? j : j - 1];
                return g.nodes[cores[s.core].u].ends[j < l.sites.size() ? s.in : 1 - s.in][q].to;
            };
            const bool ask = kMeta && lostArms && act && st.rounds == 1;
            if constexpr (kMeta) if (ask) {
                std::vector<lostarms::Stretch> stretches;
                std::vector<std::pair<size_t, std::vector<size_t>>> where;       // line, and the sides of its arms
                for (size_t c = 0; c < lines.size(); ++c) {
                    lostarms::Stretch x;
                    std::vector<size_t> sides;
                    if (!singleLetters(g, cores, lines[c], x, sides)) continue;
                    stretches.push_back(std::move(x));
                    where.push_back({c, std::move(sides)});
                }
                lostarms::listen(stretches, reads, threads);
                lostarms::Rates learned = lost.rates;               // learned further here; the letters are judged by their own
                lostarms::weigh(stretches, learned);
                size_t open = 0;
                for (size_t x = 0; x < stretches.size(); ++x) {
                    const lostarms::Stretch& S = stretches[x];
                    const bool gone = S.second <= 1 - sureEnough;
                    oneGenome[where[x].first] = S.second < sureEnough;
                    if (oneGenome[where[x].first]) ++(gone ? st.oneGenome : open);
                    for (size_t i = 0; i < S.arms.size(); ++i) {
                        const auto& n = S.arms[i].said;
                        const size_t q = n[0][0] + n[0][1] < n[1][0] + n[1][1] ? 0 : 1;
                        const uint32_t thin = armOf(lines[where[x].first], where[x].second[i], q), deep = armOf(lines[where[x].first], where[x].second[i], 1 - q);
                        if (trace) std::fprintf(stderr, "[one-genome] chain=%zu places=%zu letters=%.0f second=%.5f arm=%u len=%zu depth=%.1f letter=%s[%c/%c]%s templates=%u+%u:%u+%u\n", where[x].first, S.arms.size(), S.letters, S.second, thin,
                                                g.nodes[thin].seq.size(), g.nodes[thin].coverage, S.arms[i].left.c_str(), S.arms[i].letter[q], S.arms[i].letter[1 - q], S.arms[i].right.c_str(), n[q][0], n[q][1], n[1 - q][0], n[1 - q][1]);
                        if (S.second >= sureEnough) continue;
                        // a misread arm goes nowhere that the other one does not go
                        bool alike = g.nodes[thin].seq.size() <= g.nodes[deep].seq.size();
                        for (int e = 0; e < 2; ++e) for (const Link& l : g.nodes[thin].ends[e]) {
                            bool there = false;
                            for (int d = 0; d < 2; ++d) for (const Link& m : g.nodes[deep].ends[d]) there = there || m == l;
                            alike = alike && there;
                        }
                        if (gone && alike) misread.insert(thin); else unproven.insert(oneWay(g.nodes[thin].seq));
                    }
                }
                std::fprintf(stderr, "[one-genome] chains of single letters=%zu misread=%zu unproven=%zu learned: strand=%.2e between=%.2e held=%.3f\n", stretches.size(), st.oneGenome, open,
                             learned.strand, learned.between, learned.held);
            }
            if (!ask && !unproven.empty()) {
                for (size_t c = 0; c < lines.size(); ++c) for (size_t j = 0; j <= lines[c].sites.size(); ++j) for (size_t q = 0; q < 2; ++q)
                    if (unproven.count(oneWay(g.nodes[armOf(lines[c], j, q)].seq))) oneGenome[c] = 1;
            }
            if (st.rounds == 1) model = strainphase::learn(chains, threads, cal.rho.value(), kMeta && env::on("TESSERACT_STRAIN_UNEQUAL", false));
            const strainphase::Model& m = model;
            const auto said = strainphase::solve(chains, m, threads);
            if (st.rounds == 1) st.chains = chains.size();
            std::fprintf(stderr, "[strain-phase] round=%d chains=%zu places=%zu learned: spread=%.4f noise=%.4f odd=%.4f drift=%.4f mixed=%.3f/%.3f/%.3f uneven=%.2f tie_rate=%.3f\n",
                         st.rounds, chains.size(), m.sites, m.spread, m.noise, m.odd, m.drift, m.mixed[0], m.mixed[1], m.mixed[2], m.uneven, tieRate);
            for (size_t c = 0; c < lines.size(); ++c) for (size_t i = 0; i < lines[c].sites.size(); ++i) {
                const Link2& l = lines[c].sites[i];
                const size_t q = l.core;
                const strainphase::Verdict& v = said[c][i];
                const bool sure = std::max(v.same, v.swapped) >= pairedFrom;
                const Pairs2 pairs = pairsOf(l, v.swapped > v.same);
                const bool thinPath = sure && dec[q].pairs.empty() && hidesThinPath(ev[q], pairs, rates[q] > 0 ? rates[q] : cal.eta.value());
                if (trace) tell(std::to_string(st.rounds).c_str(), c, i, i, g.nodes[cores[q].u].seq.size(), v, std::string(dec[q].reason) + (thinPath ? " thin" : ""));
                if (!sure || thinPath || oneGenome[c] || !dec[q].pairs.empty()) continue;
                dec[q].pairs = pairs;
                dec[q].joint = std::max(v.same, v.swapped);
                dec[q].reason = "chain";
                against[q] = contradictions(ev[q], pairs);
                byChain[q] = 1;
            }
        }

        // Apply, one core at a time; a core next to one already split waits for the next round.
        std::set<uint32_t> touched;
        size_t split = 0;
        for (size_t q = 0; q < cores.size(); ++q) {
            const Core& C = cores[q];
            const Decision& D = dec[q];
            bool wait = touched.count(C.u) != 0;
            for (int e = 0; e < 2; ++e) for (const Link& l : g.nodes[C.u].ends[e]) wait = wait || touched.count(l.to) != 0;
            if (byChain[q]) wait = false;              // judged together with its neighbours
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
            st.phased += byChain[q] != 0;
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
            if (owner) written.push_back({g.nodes[C.u].seq, st.rounds, byChain[q] ? "chain" : "templates", D.joint});
            splitCore(g, C.u, D.pairs);
        }
        st.split += split;
        size_t gone = 0;
        for (const uint32_t u : misread) {
            if (touched.count(u)) unproven.insert(oneWay(g.nodes[u].seq)); else { g.deleteNode(u); ++gone; }
        }
        st.misread += gone;
        if (act && split + gone == 0 && phase && blanks) {
            // Nothing more is sure place by place. Across an unsure place the pairing may still be sure.
            const size_t ov = static_cast<size_t>(g.k() - 1);
            // the two arms after place i, as they are read along the chain
            auto armsAfter = [&](const Link2& l, std::string out[2]) {
                const auto& e = g.nodes[cores[l.core].u].ends[1 - l.in];
                for (size_t q = 0; q < 2; ++q) out[q] = g.oriented(e[q].to, UnitigGraph::enterOrient(e[q]));
            };
            std::vector<std::vector<double>> open(lines.size());
            for (size_t c = 0; c < lines.size(); ++c) {
                open[c].assign(lines[c].sites.size() + 1, -1.0);
                for (size_t j = 1; j < lines[c].sites.size(); ++j) {
                    std::string arm[2];
                    armsAfter(lines[c].sites[j - 1], arm);
                    if (arm[0].size() != arm[1].size()) continue;       // letters can stay open, a length cannot
                    double n = 0;
                    for (size_t p = 0; p < arm[0].size(); ++p) n += arm[0][p] != arm[1][p];
                    // the rule of the engine, one lost against a hundred gained
                    const double gained = static_cast<double>(arm[0].size() - ov + g.nodes[cores[lines[c].sites[j - 1].core].u].seq.size() - ov);
                    if (n * wiring::Settings{}.lambda <= gained) open[c][j] = n;
                }
            }
            const auto found = strainphase::bridges(chains, model, open, pairedFrom, threads);
            struct Cut { uint32_t u; Pairs2 pairs; double sure; };
            std::vector<Cut> cuts;
            for (size_t c = 0; c < found.size(); ++c) for (const strainphase::Bridge& b : oneGenome[c] ? std::vector<strainphase::Bridge>() : found[c]) {
                ++st.bridges;
                size_t len = 0;
                for (size_t i = b.from; i < b.to; ++i) {
                    const Link2& l = lines[c].sites[i];
                    cuts.push_back({cores[l.core].u, pairsOf(l, b.swapped[i - b.from] != 0), b.sure});
                    len += g.nodes[cores[l.core].u].seq.size() - (i > b.from ? ov : 0);
                    if (i + 1 == b.to) break;
                    std::string arm[2];
                    armsAfter(l, arm);
                    len += arm[0].size() - ov;
                    for (size_t p = 0; p < arm[0].size(); ++p) {
                        if (arm[0][p] == arm[1][p]) continue;
                        ++st.blanks;
                        for (size_t q = 0; q < 2; ++q) {
                            const std::string& s = arm[q];
                            dsingle::Junction j;
                            const size_t from = p > dsingle::kMarkFlank ? p - dsingle::kMarkFlank : 0;
                            j.left = s.substr(from, p - from);
                            j.gap = s.substr(p, 1);
                            j.right = s.substr(p + 1, dsingle::kMarkFlank);
                            j.weak = {1};
                            j.blank = true;
                            j.other = arm[1 - q][p];
                            j.wrong = b.wrong[i - b.from];
                            const strainphase::Side& side = chains[c].sides[i + 1];         // its arm 0 is link 0 of this end, as in `arm`
                            const std::vector<double>& held = cores[l.core].held;                   // counted at this very place
                            const auto behind = [&](size_t a) {
                                const double n = held.empty() ? side.depth[a] * side.reads[a] : held[(l.in ? 0u : 2u) + a];
                                return static_cast<uint32_t>(std::lround(std::max(0.0, n)));
                            };
                            j.reads = behind(q);
                            j.otherReads = behind(1 - q);
                            j.stage = "strain_phase";
                            j.row = "either_letter";
                            blanks->push_back(std::move(j));
                        }
                    }
                }
                if (trace) {
                    bool turned = false;
                    for (char x : b.swapped) turned = turned != (x != 0);
                    tell("bridge", c, b.from, b.to - 1, len, turned ? strainphase::Verdict{0, b.sure, 1 - b.sure} : strainphase::Verdict{b.sure, 0, 1 - b.sure}, "bridge");
                }
            }
            if (owner) for (const Cut& x : cuts) written.push_back({g.nodes[x.u].seq, st.rounds, "bridge", x.sure});
            for (const Cut& x : cuts) splitCore(g, x.u, x.pairs);
            st.bridged = cuts.size();
            st.split += cuts.size();
            st.copies += 2 * cuts.size();
            if (!cuts.empty()) { g.removeDeleted(); st.merged += g.compact(); }
        }
        if (!act || split + gone == 0) break;
        g.removeDeleted();
        st.merged += g.compact();
    }
    if (longer & 1) {
        st.bareLeft = takeBare(g);
        g.removeDeleted();
        std::fprintf(stderr, "[strain-chain] stretches of k - 1 letters=%zu undecided=%zu\n", st.bare, st.bareLeft);
    }
    if constexpr (kMeta) if (lostarms::takeAway(g, lost.arms) > 0) { g.removeDeleted(); st.merged += g.compact(); }   // nothing was decided there
    copyowner::Copies given;
    std::vector<strainletters::Change> changes;
    if constexpr (kMeta) if (owner) given = copyowner::locate(g, written, threads);
    if constexpr (kMeta) if (blanks && !lost.doubts.empty()) {                    // letters that only one of two copies may have
        const strainletters::Stats sl = strainletters::settle(g, reads, threads, lost.doubts, lost.rates, model.spread + far.along.spread, proven, *blanks, trace, owner ? &changes : nullptr);
        std::fprintf(stderr, "[strain-letters] doubts=%zu copies=%zu settled=%zu changed=%zu open=%zu learned: through=%.4f\n", sl.doubts, sl.copies, sl.settled, sl.changed, sl.open, sl.through);
    }
    if constexpr (kMeta) if (owner) {
        copyowner::moved(given, changes);
        double mean = 0;
        for (const auto& [len, share] : F.byLength) mean += len * share;
        const copyowner::Stats co = copyowner::ask(g, reads, threads, written, given, lost.rates, reach, mean, model.spread + far.along.spread, proven, owner > 1, blanks, nullptr, trace);
        if (co.ended) { g.removeDeleted(); st.merged += g.compact(); }
        std::fprintf(stderr, "[copy-owner-summary] mode=%lld pieces=%zu copies=%zu own=%zu differs=%zu unknown=%zu rarer_genome=%zu letters: own=%zu differs=%zu unknown=%zu learned: misread=%.2e leaves=%.2e hidden=%.4f two=%.4f/%.4f rate=%.2e; "
                     "ended=%zu letters_gone=%zu small=%zu\n", owner, written.size(), co.copies, co.answers[0], co.answers[1], co.answers[2], co.shared, co.letters[0], co.letters[1], co.letters[2],
                     co.learned.misread, co.learned.leaves, co.learned.hidden, co.learned.two[0], co.learned.two[1], co.middle, co.ended, co.removed, co.small);
    }
    return st;
}

}  // namespace corewire
}  // namespace ts
