// See end_bridge.h.
//
// The proposer: every way that the graph allows behind a contig end, and where the graph has none, the reads at the two tips.
// The prover: molecules with one mate surely in this contig. The other mate must lie on the true continuation, at a distance that the
// library's own law of lengths allows. Each end is asked with its own molecules, the two answers must agree, and the answer must not be
// contradicted when only one half of the molecules is heard.
#include "end_bridge.h"
#include "envflags.h"
#include "memory_plan.h"
#include "rule_count.h"
#include "shares.h"
#include "steady_sort.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <list>
#include <map>
#include <set>
#include <unordered_map>

namespace ts {
namespace endbridge {

using namespace endstate;

namespace {

// ---- what the library says ----------------------------------------------------------------------------------------------------------
struct Law {
    vector<double> f;  // density of the fragment length, 1 = its usual height
    int reach = 0;  // longest fragment that is asked for
    std::array<double, 64> ok{}, bad{};  // log probability of a fitting and of another base, by quality
    double misfit = 0.02;  // share of molecules that do not lie where they should
    double poor = 0.05, poorRate = 0.03;  // share of reads with many errors, and their errors per base
    double poorBad = 0, poorOk = 0, poorPrior = 0;
    void classes() {
        poorBad = std::log(poorRate / 3);
        poorOk = std::log(1 - poorRate);
        poorPrior = std::log(poor / (1 - poor));
    }
    double at(int l) const { return l < 0 || l >= int(f.size()) ? 0.0 : f[l]; }
    void learn(const State& s) {
        const auto& h = s.lib.insert;
        reach = s.lib.reach;
        const int n = int(std::min<size_t>(h.size(), size_t(reach) * 2 + 50));
        double all = 0;
        for (int i = 0; i < n; ++i) all += h[i];
        f.assign(size_t(n), 0);
        // smooth: the width follows the number of fragments
        const double sd = std::max(3.0, 0.9 * s.lib.insertMedian * 0.5 / std::pow(std::max(1.0, all), 0.2));
        const int w = int(3 * sd);
        vector<double> k(size_t(2 * w + 1));
        double ks = 0;
        for (int i = -w; i <= w; ++i) ks += k[i + w] = std::exp(-0.5 * i * i / (sd * sd));
        for (int i = 0; i < n; ++i) {
            if (h[i] > 0) {
                for (int j = std::max(0, i - w); j <= std::min(n - 1, i + w); ++j) {
                    f[j] += h[i] * k[j - i + w] / ks / std::max(1.0, all);
                }
            }
        }
        for (double& x : f) x = 0.999 * x + 0.001 / n;
        double a = 0, b = 0;
        for (double x : f) { a += x * x; b += x; }
        const double usual = a / b;
        for (double& x : f) x /= usual;
        double seen = 0, wrong = 0;
        for (int q = 0; q < 64; ++q) { seen += double(s.lib.seenQ[q]); wrong += double(s.lib.wrongQ[q]); }
        const double mean = (wrong + 1) / (seen + 100);
        for (int q = 0; q < 64; ++q) {
            double e = (double(s.lib.wrongQ[q]) + 100 * mean) / (double(s.lib.seenQ[q]) + 100);
            e = std::min(0.6, std::max(2e-4, e));
            ok[q] = std::log(1 - e);
            bad[q] = std::log(e / 3);
        }
    }
};

// ---- a molecule that belongs to one contig end ----------------------------------------------------------------------------------------
// what a read costs at one place, against the same read without errors: a good read (errors by quality) or a poor one (many everywhere)
struct Cost {
    double good = 0, bad = 0;
    void base(const Law& l, int q, bool same) { good += same ? 0 : l.bad[q] - l.ok[q]; bad += (same ? l.poorOk : l.poorBad) - l.ok[q]; }
    void blank() { good -= 1.386; bad -= 1.386; }
    double value(const Law& l) const {
        const double b = bad + l.poorPrior;
        return good > b ? good + std::log1p(std::exp(b - good)) : b + std::log1p(std::exp(good - b));
    }
};
struct Mol {
    uint32_t id = 0;
    int x = 0;  // place of the first base of the anchored mate; the contig's last base is -1
    vector<uint8_t> r[2], q[2];  // r[0] the anchored mate, r[1] the other mate turned to the same strand; bases 0..3, 4 = N
    double sure = 0;  // nats by which its place on this contig beats every other known place
    double clean[2] = {0, 0};  // log probability of a read without any wrong base
    double inside = 0;  // the other mate lies plainly inside this contig
    bool fits = true;  // false: so many other bases that it may come from a copy that no contig holds
};

struct Seeds { std::unordered_map<uint32_t, vector<std::pair<int, int>>> at; };
struct Pass { int end = -1; int at = 0; };  // the way enters this contig end; at: place of the contig's first base
struct Way {
    vector<int> segs;
    string text;  // text begins behind the contig's (trimmed) end
    vector<Pass> pass;
    double prior = 0;
    bool dead = false;
    vector<double> fit;  // by molecule: sum over places of length law times error odds
    double ll = 0;
    double post = 0;
};
struct Claim {  // "behind end a comes contig end b, `at` bases away, with this text between"
    int a = -1, b = -1, at = 0;
    double p = 0;
    int ways = 0;
    Decision d;
    int unsure = 0;
    vector<std::pair<string, double>> text;
    bool two = false;  // the texts between (as in d) with their share; two: more than one version is really there
    int all = 0, gone = 0, link = 0, cross = 0;
    // most: nats against "less than MAJOR of the molecules go this way"    // molecules asked; that fit nowhere on this way; that end in
    // b; that cross the end
    double proof = 0, gain = 0, share = 0, ll = 0, need = 0, with = 0, gainB = 0, needB = 0, most = 0, mostB = 0;
};
struct View {  // everything one end knows
    vector<Claim> claim;
    Seeds seed;
    vector<double> base;
    std::set<uint32_t> odd;  // those of them that do not fit well
    std::map<uint32_t, int> here;  // molecules that surely stand at this end: number and place
    int end = -1, trim = 0;
    string flank;
    vector<Mol> mol;
    vector<Way> way;
    bool cut = false, knot = false;  // knot: so many contig ends stand on the ways that nobody can be named
    vector<double> best;
    int lost = 0;
    int used = 0;
    double miss = 0;  // miss: share of molecules here that fit nowhere, drawn towards the library's
};

// What is kept of an end while all are looked at (measured below 2,400 bytes); the words of all contigs, eight bytes a letter, are looked up in so many turns
// that they stay below half of it.
constexpr double kOfAnEnd = 2500, kOfALetter = 8;
double lettersOf(const State& s) { double n = 0; for (const auto& c : s.contigs) n += double(c.seq.size()); return n; }
uint64_t turnsOf(const State& s) { return uint64_t(std::min(8.0, std::max(1.0, std::ceil(kOfALetter * lettersOf(s) / (kOfAnEnd / 2 * std::max(1, s.ends())))))); }

struct Solver {
    int half = -1;
    uint64_t salt = 0;  // 0, 1: only this half of the molecules is heard; -1: all
    bool heard(uint32_t id) const { return half < 0 || int(mix(id * 0x9e3779b97f4a7c15ULL + salt) >> 20 & 1) == half; }
    const State& s;
    Law law;
    int threads;
    const bool lean = memplan::lean();
    int F, L;  // flank and longest text
    vector<vector<int>> startsAt;  // by oriented segment: contig ends that one enters there
    vector<int> own;  // by end: bases inwards from the tip until the text stands nowhere else in the contigs
    // words of 31 bases that stand once in all contigs. --meta: a part of the words at a time, eight bytes for each letter of all contigs otherwise
    void owned() {
        constexpr int W = 31;
        const uint64_t turns = lean ? turnsOf(s) : 1;
        const uint64_t mask = (1ULL << 2 * W) - 1;
        const int far = s.lib.reach + 400;
        auto words = [&](const string& q, auto f) {  // f(number of the word, word), until it says true
            uint64_t a = 0, b = 0;
            int good = 0;
            for (int i = 0; i < int(q.size()); ++i) {
                const int c = code(q[i]);
                if (c > 3) { good = 0; continue; }
                a = (a << 2 | uint64_t(c)) & mask;
                b = b >> 2 | uint64_t(3 - c) << 2 * (W - 1);
                if (++good >= W && f(i - W + 1, mix(std::min(a, b)) | 1)) return;
            }
        };
        vector<size_t> lengths;
        for (auto& c : s.contigs) lengths.push_back(c.seq.size());
        own.assign(size_t(s.ends()), 1 << 20);
        for (uint64_t turn = 0; turn < turns; ++turn) {
            const auto now = [&](uint64_t x) { return (x >> 56) % turns == turn; };
            vector<uint64_t> all;
            const vector<size_t> part = shares::inParts(lengths, threads, all, [&](size_t c, auto emit) {
                words(s.contigs[c].seq, [&](int, uint64_t x) { if (now(x)) emit(x); return false; });
            }, [](uint64_t x) { return x >> 56; }, std::less<>());
            shares::parallel(own.size(), threads, [&](size_t e) {
                words(s.enter(int(e), far), [&](int i, uint64_t x) {
                    if (i + W - 1 >= own[e]) return true;  // another turn has found an earlier one
                    if (!now(x)) return false;
                    const uint64_t *w = all.data(), *end = w + part[(x >> 56) + 1], *at = std::lower_bound(w + part[x >> 56], end, x);
                    if (at == end || *at != x || (at + 1 != end && at[1] == x)) return false;
                    own[e] = i + W - 1;  // the last base of the first own word
                    return true;
                });
            });
        }
    }
    explicit Solver(const State& st, int th) : s(st), threads(th) {
        owned();
        names();
        law.learn(s);
        law.classes();
        F = s.lib.reach + s.lib.readMax;
        L = s.lib.reach + 50;
        startsAt.resize(2 * s.segments.size());
        for (int e = 0; e < s.ends(); ++e) {
            if (!s.contigs[e >> 1].closed) {
                const auto x = s.exit(e);
                if (x.seg >= 0) startsAt[x.seg ^ 1].push_back(e);
            }
        }
    }
    void hitCost(const vector<uint8_t>& r, const vector<uint8_t>& q, const Hit& h, int from, int to, Cost& v) const {
        const string& t = s.isContig(h) ? s.contigs[h.target].seq : s.segments[size_t(h.target) - s.contigs.size()].seq;
        const int n = int(t.size()), m = int(r.size());
        for (int i = from; i < to; ++i) {
            const int j = h.rev ? m - 1 - i : i;
            const uint8_t b = r[j];
            if (b > 3) continue;
            const int p = h.pos + i;
            const int c = p < 0 || p >= n ? 4 : code(t[p]);
            if (c > 3) v.blank();
            else v.base(law, q[j], c == (h.rev ? 3 - b : b));
        }
    }
    void raw(uint32_t id, int mate, vector<uint8_t>& r, vector<uint8_t>& q) const {
        const uint8_t* p = s.reads.raw(id, mate);
        const int n = s.reads.length(id, mate);
        r.resize(size_t(n));
        q.resize(size_t(n));
        for (int i = 0; i < n; ++i) { r[i] = p[i] ? p[i] & 3 : 4; q[i] = p[i] ? p[i] >> 2 : 1; }
    }
    static void turn(vector<uint8_t>& r, vector<uint8_t>& q) {
        std::reverse(r.begin(), r.end());
        std::reverse(q.begin(), q.end());
        for (auto& x : r) x = x > 3 ? 4 : uint8_t(3 - x);
    }

    // from the library itself: reads with many errors, and molecules that do not lie where they must
    void learn() {
        double n0 = 0, k0 = 0;
        struct Read { int length, other; double n; };  // of reads that fit from end to end; n: for how many it stands
        vector<Read> reads;
        // Every pair that errs is kept, of the plain ones only those near an end: without their number the share of poor reads comes out too high.
        const bool allReads = env::on("TESSERACT_BRIDGE_ALL_READS", false);
        for (const Fragment& f : s.fragments) {
            if (f.copy) continue;
            for (int m = 0; m < 2; ++m) {
                if (s.onContigs(f, m) != 1) continue;
                const Hit& h = *s.hit(f, m);
                const int len = s.reads.length(f.id, m);
                if (len < 50 || h.from > 3 || h.to < len - 3 || s.length(2 * h.target) < 3 * s.lib.reach) continue;
                if (reads.size() < 200000) reads.push_back({len, h.diffs, allReads ? s.lib.standsFor(f) : 1});
            }
        }
        double total = 0;
        for (auto& x : reads) { total += x.n; if (x.other * 100 <= x.length) { n0 += x.n * x.length; k0 += x.n * x.other; } }
        fired::add(fired::BridgeAllReads, allReads && s.lib.plain > 0);
        double e0 = std::max(1e-4, (k0 + 1) / (n0 + 1000)), e1 = 0.03, w = 0.05;
        for (int turn = 0; turn < 30 && reads.size() > 100; ++turn) {
            double sw = 0, sn = 0, sk = 0, n = 0, k = 0;
            for (auto& x : reads) {
                const double a = std::log(1 - w) + x.other * std::log(e0) + (x.length - x.other) * std::log(1 - e0),
                    b = std::log(w) + x.other * std::log(e1) + (x.length - x.other) * std::log(1 - e1);
                const double p = 1 / (1 + std::exp(std::min(700.0, a - b)));
                sw += x.n * p;
                sn += x.n * (p * x.length);
                sk += x.n * (p * x.other);
                n += x.n * ((1 - p) * x.length);
                k += x.n * ((1 - p) * x.other);
            }
            w = std::min(0.5, std::max(1e-3, sw / total));
            e1 = std::min(0.15, std::max(0.01, sk / std::max(1.0, sn)));
            e0 = std::max(1e-4, k / std::max(1.0, n));
        }
        law.poor = w;
        law.poorRate = e1;
        law.classes();
        goodRate = e0;
        // an anchored mate so far from the end that its partner must lie inside the contig
        int far = 0;
        {
            double a = 0, all = 0;
            for (double x : law.f) all += x;
            for (size_t i = 0; i < law.f.size(); ++i) {
                a += law.f[i];
                if (a >= 0.97 * all) { far = int(i); break; }
            }
        }
        double due = 3, gone = 3 * 0.02;
        vector<std::pair<int, int>> count(size_t(s.ends()));
        shares::parallel(count.size(), threads, [&](size_t i) {
            const int e = int(i);
            if (s.contigs[e >> 1].closed || s.length(e) < 3 * s.lib.reach) return;
            const View v = start(e, 400);
            for (const Mol& m : v.mol) if (m.x < -far) { ++count[i].first; count[i].second += !m.inside; }
        });
        for (const auto& x : count) {  // one by one, as they were counted
            for (int i = 0; i < x.first; ++i) ++due;
            for (int i = 0; i < x.second; ++i) ++gone;
        }
        law.misfit = std::min(0.2, std::max(0.002, gone / due));
        dueMisfit = due;
    }
    double goodRate = 0, dueMisfit = 0;

    // the molecules with one mate in the unique part of this contig, pointing out of the end.
    void anchor(View& v) const {
        const int e = v.end, c = e >> 1, n = s.length(e);
        std::set<std::pair<int, uint64_t>> twice;
        vector<uint8_t> r, q, r2, q2;
        for (uint32_t fi : s.atEnd[e]) {
            const Fragment& f = s.fragments[fi];
            if (f.copy || !heard(f.id)) continue;
            for (int m = 0; m < 2; ++m) {
                const Hit* h = s.hit(f, m);
                const int nc = s.onContigs(f, m);
                int own = -1;
                for (int k = 0; k < nc; ++k) if (h[k].target == c && bool(h[k].rev) == !(e & 1)) { own = k; break; }
                if (own < 0) continue;
                const Hit& o = h[own];
                const int len = s.reads.length(f.id, m);
                raw(f.id, m, r, q);
                // the place in leaving coordinates of the read's first base
                const int first = (e & 1) ? o.pos - n : -(o.pos + len);  // for the left end the contig is turned
                if (first < -F || first >= 0) continue;
                const int from = o.from, to = o.to;
                Cost my;
                hitCost(r, q, o, from, to, my);
                const double mine = my.value(law);
                double rival = -1e9;
                for (int k = 0; k < f.n[m]; ++k) {
                    if (k == own) continue;
                    const Hit& x = h[k];
                    if (!s.isContig(x)) {
                        const size_t g = size_t(x.target) - s.contigs.size();
                        if (s.segments[g].inContigs > 0) continue;
                    }
                    // the same bases of the read, in the direction in which the read was sequenced
                    int lo = from, hi = to;
                    if (x.rev != o.rev) { lo = len - to; hi = len - from; }
                    Cost t;
                    for (int i = lo; i < hi; ++i) if (i < x.from || i >= x.to) t.blank();
                    const int a = std::max(lo, int(x.from)), b = std::min(hi, int(x.to));
                    if (b > a) hitCost(r, q, x, a, b, t);
                    rival = std::max(rival, t.value(law));
                }
                Mol M;
                M.id = f.id;
                M.x = first;
                M.sure = rival < -1e8 ? 99 : mine - rival;
                if (M.sure < 7) continue;
                M.fits = mine > ALIEN;
                raw(f.id, 1 - m, r2, q2);
                turn(r2, q2);
                M.r[0] = r;
                M.q[0] = q;
                M.r[1] = r2;
                M.q[1] = q2;
                for (int z = 0; z < 2; ++z) {
                    for (size_t i = 0; i < M.r[z].size(); ++i) if (M.r[z][i] < 4) M.clean[z] += law.ok[M.q[z][i]];
                }
                uint64_t w = 1469598103934665603ULL;
                for (size_t i = r2.size() > 28 ? r2.size() - 28 : 0; i < r2.size(); ++i) {
                    w = (w ^ r2[i]) * 1099511628211ULL;
                }
                if (!twice.insert({first, w}).second) continue;
                v.mol.push_back(std::move(M));
                break;
            }
        }
    }

    // ---- the search for ways, led by the molecules ----
    static constexpr int K = 14;
    void seeds(const View& v, Seeds& S) const {
        for (int m = 0; m < int(v.mol.size()); ++m) {
            const auto& r = v.mol[m].r[1];
            uint32_t k = 0;
            int good = 0;
            for (int i = 0; i < int(r.size()); ++i) {
                if (r[i] > 3) { good = 0; continue; }
                k = (k << 2 | r[i]) & ((1u << 2 * K) - 1);
                if (++good >= K) S.at[k].push_back({m, i - K + 1});
            }
        }
    }
    // odds of read z of the molecule at place x of the text t (whose first base has place t0), against a read without errors; bases
    // outside [lo, hi) are not looked at
    static constexpr double NO = -1e9, WORST = -110;
    double lay(const Mol& m, int z, int x, const string& t, int t0, int lo, int hi) const {
        Cost v;
        const int n = int(m.r[z].size());
        const int a = std::max(0, std::max(lo, t0) - x), b = std::min(n, std::min(hi, t0 + int(t.size())) - x);
        for (int i = a; i < b; ++i) {
            const int c = code(t[x + i - t0]), r = m.r[z][i];
            if (r > 3) continue;
            if (c > 3) v.blank();
            else v.base(law, m.q[z][i], c == r);
            if (v.bad < WORST && v.good < WORST) return NO;
        }
        return v.value(law);
    }
    // all places of other mates whose end lies in (from, to] of the text; `last`: the text goes no further, reads may hang over
    void place(View& v, const Seeds& S, const string& t, int t0, int from, int to, bool last, vector<double>& fit,
        vector<int>* far = nullptr) const {
        const int longest = s.lib.readMax;
        const int lo = std::max(t0, from - longest + 1), hi = t0 + int(t.size());
        std::set<std::pair<int, int>> done;
        uint32_t k = 0;
        int good = 0;
        for (int p = lo; p < hi; ++p) {
            const int c = code(t[p - t0]);
            if (c > 3) { good = 0; continue; }
            k = (k << 2 | uint32_t(c)) & ((1u << 2 * K) - 1);
            if (++good < K) continue;
            auto it = S.at.find(k);
            if (it == S.at.end()) continue;
            for (auto& a : it->second) {
                const Mol& m = v.mol[a.first];
                const int x = p - K + 1 - a.second, end = x + int(m.r[1].size());
                if (last ? end <= from : (end <= from || end > to)) continue;
                const int ins = end - m.x;
                if (ins < 20 || ins > law.reach + 60) continue;
                if (!done.insert({a.first, x}).second) continue;
                const double l2 = lay(m, 1, x, t, t0, m.x, end);
                if (l2 < WORST) continue;
                const double l1 = lay(m, 0, m.x, t, t0, m.x, end);
                if (l1 < WORST) continue;
                fit[a.first] += law.at(ins) * std::exp(l1 + l2);
                if (l1 + l2 > v.best[a.first]) v.best[a.first] = l1 + l2;
                if (far && l1 + l2 >= v.best[a.first] - 3) (*far)[a.first] = std::max((*far)[a.first], end);
            }
        }
    }
    double score(const View& v, const vector<double>& fit) const {
        double ll = 0;
        const double e = v.miss > 0 ? v.miss : law.misfit;
        for (size_t m = 0; m < v.mol.size(); ++m) {
            if (v.mol[m].inside) continue;
            const double top = v.best[m] < 2 * WORST ? 0 : std::exp(-v.best[m]);
            ll += std::log(e + (1 - e) * std::min(1e6, double(fit[m]) * top));
        }
        return ll;
    }
    // how far does the text of the way follow contig b, entered at place `at`? 0: it leaves it
    int follows(const View& v, const Way& w, int b, int at, int& bad) const {
        const string& c = s.contigs[b >> 1].seq;
        const int n = int(c.size()), end = -v.trim + int(w.text.size());
        bad = 0;
        int run = 0;
        const int m = std::min(n, end - at);
        for (int i = std::max(0, -v.trim - at); i < m; ++i) {
            char x = (b & 1) ? comp(c[n - 1 - i]) : c[i];
            const char y = w.text[at + i + v.trim];
            if (x == 'N' || y == 'N' || x == y) { run = std::max(0, run - 1); continue; }
            ++bad;
            run += 12;
            if (run > 60) return 0;
        }
        return bad * 20 > m + 60 ? 0 : std::max(1, m);
    }
    // The best mixture of some ways: every molecule comes from one of them. Returns the log likelihood; share: how many molecules each
    // way takes
    double mixture(const vector<vector<double>>& P, const vector<int>& in, vector<double>& share, const vector<int>& mol) const {
        const size_t n = in.size();
        share.assign(n, 1.0 / double(std::max<size_t>(1, n)));
        if (!n) return -1e18;
        double ll = -1e18;
        vector<double> next(n);
        for (int turn = 0; turn < 200; ++turn) {
            std::fill(next.begin(), next.end(), 0.0);
            double l = 0;
            for (int m : mol) {
                double a = 0;
                for (size_t i = 0; i < n; ++i) a += share[i] * P[in[i]][m];
                l += std::log(a);
                for (size_t i = 0; i < n; ++i) next[i] += share[i] * P[in[i]][m] / a;
            }
            for (size_t i = 0; i < n; ++i) share[i] = next[i] / std::max<double>(1.0, double(mol.size()));
            const bool still = l - ll < 1e-4;
            ll = l;
            if (still && turn > 3) break;
        }
        return ll;
    }
    // How sure is it that the ways `in` hold more than the share MAJOR of the molecules? (likelihood of the best mixture against the best
    // one where they hold just that)
    static constexpr double MAJOR = 0.7;
    double major(const vector<vector<double>>& P, const vector<int>& in, const vector<int>& rest, const vector<int>& mol) const {
        if (rest.empty() || in.empty()) return double(mol.size()) * -std::log(MAJOR);
        vector<int> all = in;
        all.insert(all.end(), rest.begin(), rest.end());
        vector<double> z;
        const double top = mixture(P, all, z, mol);
        double held = 0;
        for (size_t i = 0; i < in.size(); ++i) held += z[i];
        if (held <= MAJOR) return 0;
        const size_t n = all.size(), k = in.size();
        vector<double> w(n), next(n);
        for (size_t i = 0; i < n; ++i) w[i] = i < k ? MAJOR / double(k) : (1 - MAJOR) / double(n - k);
        double ll = -1e18;
        for (int turn = 0; turn < 200; ++turn) {
            std::fill(next.begin(), next.end(), 0.0);
            double l = 0;
            for (int m : mol) {
                double a = 0;
                for (size_t i = 0; i < n; ++i) a += w[i] * P[all[i]][m];
                l += std::log(a);
                for (size_t i = 0; i < n; ++i) next[i] += w[i] * P[all[i]][m] / a;
            }
            double a = 0, b = 0;
            for (size_t i = 0; i < n; ++i) (i < k ? a : b) += next[i];
            for (size_t i = 0; i < n; ++i) {
                w[i] = i < k ? next[i] / std::max(1e-300, a) * MAJOR : next[i] / std::max(1e-300, b) * (1 - MAJOR);
            }
            const bool still = l - ll < 1e-4;
            ll = l;
            if (still && turn > 3) break;
        }
        return std::max(0.0, top - ll);
    }
    void claims(View& v) const {
        const double miss = v.miss;
        // what each way says about each molecule; ways that say the same are one
        vector<int> mol;
        for (size_t m = 0; m < v.mol.size(); ++m) {
            if (!v.mol[m].inside && v.best[m] >= 2 * WORST) mol.push_back(int(m));
        }
        vector<vector<double>> P(v.way.size());
        for (size_t w = 0; w < v.way.size(); ++w) {
            P[w].assign(v.mol.size(), 1);
            for (int m : mol) P[w][m] = miss + (1 - miss) * std::min(20.0, v.way[w].fit[m] * std::exp(-v.best[m]));
        }
        // a few ways that together explain the molecules: always the one that adds most
        auto basis = [&](const vector<int>& from, vector<int> have) {
            vector<double> top(v.mol.size(), miss);
            for (int k : have) for (int m : mol) top[m] = std::max(top[m], P[k][m]);
            while (have.size() < 40) {
                double most = 0.7;
                int who = -1;
                for (int k : from) {
                    double add = 0;
                    for (int m : mol) if (P[k][m] > top[m]) add += std::log(P[k][m] / top[m]);
                    if (add > most + 1e-6) { most = add; who = k; }
                }
                if (who < 0) break;
                have.push_back(who);
                for (int m : mol) top[m] = std::max(top[m], P[who][m]);
            }
            return have;
        };
        vector<int> whole;
        for (size_t k = 0; k < v.way.size(); ++k) whole.push_back(int(k));
        const vector<int> every = whole.empty() ? whole : basis(whole, {0});
        vector<double> share;
        double all = mixture(P, every, share, mol);
        std::map<std::pair<int, int>, vector<std::pair<const Way*, int>>> g;
        const std::set<int> used(every.begin(), every.end());
        for (const Way& w : v.way) {
            if (w.post < 1e-30 && !used.count(int(&w - v.way.data()))) continue;
            std::set<std::pair<int, int>> had;
            vector<std::array<int, 3>> ok;
            for (const Pass& p : w.pass) {
                int bad = 0;
                if (had.insert({p.end, p.at}).second && follows(v, w, p.end, p.at, bad)) {
                    ok.push_back({p.end, p.at, bad});
                }
            }
            // contigs that begin at the same place: the one that fits best
            for (auto& x : ok) {
                bool best = true;
                for (auto& y : ok) {
                    if (y[1] == x[1] && y[2] < x[2] && s.length(y[0]) >= std::min(s.length(x[0]), L)) best = false;
                }
                if (best) g[{x[0], x[1]}].push_back({&w, x[1]});
            }
        }
        // by partner: what the molecules lose when all go to b, at any distance; and when none goes there
        struct Side {
            std::set<int> in;
            double gain = 0, need = 0, top = 0, most = 0;
            vector<int> rest;
        };
        std::map<int, Side> side;
        for (auto& x : g) for (auto& w : x.second) side[x.first.first].in.insert(int(w.first - v.way.data()));
        for (auto& x : side) {
            Side& S = x.second;
            const vector<int> in(S.in.begin(), S.in.end());
            for (int k : whole) if (!S.in.count(k)) S.rest.push_back(k);
            vector<double> z;
            const auto bi = basis(in, {in[0]});
            const double one = mixture(P, bi, z, mol);
            vector<int> both = every;
            for (int k : bi) if (std::find(both.begin(), both.end(), k) == both.end()) both.push_back(k);
            S.most = major(P, bi, S.rest.empty() ? S.rest : basis(S.rest, {S.rest[0]}), mol);
            S.top = both.size() > every.size() ? std::max(all, mixture(P, both, z, mol)) : all;
            S.gain = std::max(0.0, S.top - one);
            S.need = S.top - (S.rest.empty() ? double(mol.size()) * std::log(miss) : mixture(P, basis(S.rest, {S.rest[0]}), z, mol));
        }
        for (auto& x : g) {
            Claim c;
            c.a = v.end;
            c.b = x.first.first;
            c.at = x.first.second;
            c.ways = int(x.second.size());
            for (auto& w : x.second) c.p += w.first->post;
            // the texts between the two
            const int target = s.exit(c.b).seg ^ 1;
            vector<int> textOf(x.second.size(), -1);
            bool ok = false;
            for (size_t k = 0; k < x.second.size() && k < 200; ++k) {
                const Way& w = *x.second[k].first;
                vector<int> mid;
                Decision d;
                bool got = false;
                for (size_t j = 1; j < w.segs.size() && !got; ++j) {
                    if (w.segs[j] == target && byWalk(s, c.a, c.b, mid, d) && between(d) == c.at) got = true;
                    else mid.push_back(w.segs[j]);
                }
                if (!got) continue;
                if (!ok) { c.d = d; ok = true; }
                if (d.trimA != c.d.trimA || d.trimB != c.d.trimB) continue;
                size_t i = 0;
                while (i < c.text.size() && c.text[i].first != d.text) ++i;
                if (i == c.text.size()) c.text.push_back({d.text, 0.0});
                textOf[k] = int(i);
                c.text[i].second += w.post / std::max(1e-300, c.p);
            }
            if (!ok) continue;
            {  // all molecules through these ways only; all molecules through the others only
                vector<int> in;
                for (auto& w : x.second) in.push_back(int(w.first - v.way.data()));
                std::set<int> is(in.begin(), in.end());
                vector<int> rest;
                for (int k : whole) if (!is.count(k)) rest.push_back(k);
                vector<double> z;
                const auto bi = basis(in, {in[0]});
                c.ll = mixture(P, bi, z, mol);
                vector<int> both;
                for (int k : every) both.push_back(k);
                for (int k : bi) if (std::find(both.begin(), both.end(), k) == both.end()) both.push_back(k);
                const double top = both.size() > every.size() ? std::max(all, mixture(P, both, z, mol)) : all;
                c.gain = std::max(0.0, top - c.ll);
                // two versions between the same two ends?
                if (c.text.size() > 1) {
                    vector<double> share2(c.text.size(), 0);
                    double one = -1e18;
                    for (int k : in) one = std::max(one, v.way[k].ll);
                    if (c.ll - one > 4) {
                        for (size_t i = 0; i < bi.size(); ++i) {
                            for (size_t k = 0; k < in.size(); ++k) {
                                if (in[k] == bi[i] && textOf[k] >= 0) share2[textOf[k]] += z[i];
                            }
                        }
                        int many = 0;
                        for (double q : share2) many += q > 0.02;
                        if (many > 1) {
                            c.two = true;
                            for (size_t i = 0; i < c.text.size(); ++i) {
                                c.text[i].second = share2[i] > 0.02 ? std::max(share2[i], 0.02) : 0;
                            }
                        }
                    }
                }
                {
                    const Side& S = side[c.b];
                    c.gainB = S.gain;
                    c.needB = S.need;
                    c.mostB = S.most;
                    c.most = major(P, bi, rest.empty() ? rest : basis(rest, {rest[0]}), mol);
                    vector<int> w = S.rest;
                    w.insert(w.end(), in.begin(), in.end());
                    ::steady::sort(w.begin(), w.end());
                    c.with = mixture(P, basis(w, {in[0]}), z, mol) - top;
                }
                c.need = top - (rest.empty() ? double(mol.size()) * std::log(miss) : mixture(P, basis(rest, {rest[0]}), z, mol));
            }
            // the molecules under the best of these ways
            const Way& w = *x.second[0].first;
            vector<int> far(v.mol.size(), -1000000);
            vector<double> fit(v.mol.size(), 0);
            const int t0 = -v.trim - int(v.flank.size()), end = -v.trim + int(w.text.size());
            place(v, v.seed, v.flank + w.text, t0, t0 - 1, end + 100000, true, fit, &far);
            for (size_t m = 0; m < v.mol.size(); ++m) {
                ++c.all;
                const double f = v.best[m] < 2 * WORST ? 0 : fit[m] * std::exp(-v.best[m]);
                if (f < 1e-3) { ++c.gone; continue; }
                if (far[m] > 0) ++c.cross;
                if (far[m] > std::max(0, c.at + own[c.b]) + 12) {
                    ++c.link;
                    c.proof += std::log((miss + (1 - miss) * f) / miss);
                }
            }
            v.claim.push_back(c);
        }
        std::stable_sort(v.claim.begin(), v.claim.end(), [](const Claim& a, const Claim& b) { return a.p > b.p; });
    }
    vector<uint64_t> tag;
    void names() {
        tag.assign(size_t(s.ends()), 0);
        for (int e = 0; e < s.ends(); ++e) {
            uint64_t h = 1469598103934665603ULL;
            for (char c : s.leave(e, s.length(e))) h = (h ^ uint8_t(c)) * 1099511628211ULL;
            tag[e] = h;
        }
    }
    std::pair<uint64_t, uint64_t> named(int a, int b) const { return std::minmax(tag[a], tag[b]); }
    View start(int e, int most) const {
        View v;
        v.end = e;
        const auto x = s.exit(e);
        v.trim = x.seg >= 0 && x.beyond < 0 ? -x.beyond : 0;
        v.flank = s.leave(e, F + v.trim);
        v.flank.resize(v.flank.size() - size_t(std::min<int>(v.trim, int(v.flank.size()))));
        anchor(v);
        if (int(v.mol.size()) > most) {
            ::steady::sort(v.mol.begin(), v.mol.end(), [](const Mol& a, const Mol& b) { return mix(a.id) < mix(b.id); });
            v.mol.resize(size_t(most));
        }
        v.best.assign(v.mol.size(), NO);
        seeds(v, v.seed);
        const int t0 = -v.trim - int(v.flank.size());
        v.base.assign(v.mol.size(), 0);
        place(v, v.seed, v.flank, t0, t0 - 1, -v.trim, false, v.base);
        for (size_t m = 0; m < v.mol.size(); ++m) {
            if (v.best[m] > 2 * WORST && v.base[m] * std::exp(-v.best[m]) > 1e-3) v.mol[m].inside = 1;
        }
        return v;
    }
    View look(int e) const {
        View v = start(e, 1500);
        const auto x = s.exit(e);
        const int t0 = -v.trim - int(v.flank.size());
        const Seeds& S = v.seed;
        const auto& base = v.base;
        if (x.seg < 0) return v;
        struct Node { Way w; int end; };  // end: place behind the text's last base
        std::multimap<int, Node> open;
        Node r;
        r.w.segs = {x.seg};
        const string first = s.oriented(x.seg);
        const int nf = int(first.size());
        r.w.text = x.beyond > 0 ? first.substr(size_t(nf - x.beyond)) : string();
        r.end = -v.trim + int(r.w.text.size());
        r.w.fit = base;
        r.w.prior = 0;
        if (x.beyond > 0) place(v, S, v.flank + r.w.text, t0, -v.trim, r.end, false, r.w.fit);
        open.insert({r.end, std::move(r)});
        size_t steps = 0;
        while (!open.empty()) {
            Node n = std::move(open.begin()->second);
            open.erase(open.begin());
            const int o = n.w.segs.back();
            const auto& next = s.out[o];
            if (n.end >= L || next.empty() || ++steps > 6000) {
                if (steps > 6000) v.cut = true;
                n.w.dead = n.end < L;
                place(v, S, v.flank + n.w.text, t0, n.end, n.end + 100000, true, n.w.fit);
                v.way.push_back(std::move(n.w));
                continue;
            }
            double all = 0;
            for (int y : next) all += std::max(0.05, s.segments[y >> 1].depth);
            for (int y : next) {
                Node c;
                c.w = n.w;
                c.w.segs.push_back(y);
                c.w.prior += std::log(std::max(0.05, s.segments[y >> 1].depth) / all);
                const int before = n.end;
                c.w.text += s.oriented(y).substr(size_t(s.overlap));
                c.end = -v.trim + int(c.w.text.size());
                bool done = false;
                int into = -1, at0 = 0;
                for (int b : startsAt[y]) {
                    const auto xb = s.exit(b);
                    const int at = c.end - int(s.segments[y >> 1].seq.size()) + xb.beyond;
                    c.w.pass.push_back({b, at});
                    if (at + s.length(b) > c.end && s.length(b) >= L
                        && (into < 0 || std::make_pair(at, tag[b]) < std::make_pair(at0, tag[into]))) {
                        into = b;
                        at0 = at;
                    }
                }
                // the graph ends here, the contig goes on: its own text
                if (into >= 0 && c.end < L && s.out[y].empty()) {
                    const string t = s.enter(into, std::max(0, L + 40 - at0));
                    const int from = at0 + v.trim;
                    if (from >= 0) { c.w.text.resize(std::min(c.w.text.size(), size_t(from))); c.w.text += t; }
                    else c.w.text = t.substr(std::min(t.size(), size_t(-from)));
                    c.end = -v.trim + int(c.w.text.size());
                    done = true;
                }
                if (c.end > L + 40) { c.w.text.resize(size_t(L + 40 + v.trim)); c.end = L + 40; }
                place(v, S, v.flank + c.w.text, t0, before, c.end, false, c.w.fit);
                if (done && c.end < L) { c.w.dead = true; }
                open.insert({c.end, std::move(c)});
            }
            if (open.size() > 400) {  // the worst go
                vector<std::pair<double, std::multimap<int, Node>::iterator>> z;
                for (auto it = open.begin(); it != open.end(); ++it) {
                    z.push_back({score(v, it->second.w.fit) + it->second.w.prior, it});
                }
                ::steady::sort(z.begin(), z.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
                for (size_t i = 200; i < z.size(); ++i) open.erase(z[i].second);
            }
        }
        for (size_t m = 0; m < v.mol.size(); ++m) {
            if (v.mol[m].inside) continue;
            ++v.used;
            if (v.best[m] < 2 * WORST) ++v.lost;
        }
        v.miss = std::max(law.misfit, (50 * law.misfit + v.lost) / (50 + v.used));
        double top = -1e18;
        for (auto& w : v.way) { w.ll = score(v, w.fit); top = std::max(top, w.ll + w.prior); }
        double sum = 0;
        for (auto& w : v.way) sum += std::exp(w.ll + w.prior - top);
        for (auto& w : v.way) w.post = std::exp(w.ll + w.prior - top) / sum;
        std::stable_sort(v.way.begin(), v.way.end(), [](const Way& a, const Way& b) { return a.post > b.post; });
        // a pile of contigs on one piece (copies of each other): the claims would grow with its square, and none could be proven
        {
            std::set<int> on;
            for (const Way& w : v.way) {
                for (const Pass& p : w.pass) { on.insert(p.end); if (on.size() > 128) break; }
                if (on.size() > 128) break;
            }
            if (on.size() > 128) { v.knot = v.cut = true; return v; }
        }
        claims(v);
        return v;
    }

    // ---- the decision: two ends that name each other --------------------------------------------------------------------------------
    struct Rules {
        double two = 9, none = 7, part = 9, least = 0.99, firm = 0.999, chain = 0.002, main = 0.9;
        bool repeats = true;
    } rules;
    // odds that this end has more than one neighbour: from depth (before the molecules are asked) and from the molecules: a mixture
    // explains them so much better, or it is not excluded that a good part of them goes another way
    double mixed(const Claim& c, bool partner = false) const {
        const double o = often(c.a >> 1, c.b), odds = std::min(1e3, o / std::max(1e-9, 1 - o)), gain = partner ? c.gainB : c.gain,
            most = partner ? c.mostB : c.most;
        return std::min(std::exp(std::min(50.0, gain - rules.two)) * std::max(1.0, odds), std::max(0.05, odds) * std::exp(-most));
    }
    // probability that all molecules of this end go to this partner (at any distance), from its own molecules alone
    double pure(const Claim& c, double q) const {
        const double none = std::exp(-std::min(50.0, c.proof - rules.none + 4.6));
        return std::min(1.0, q) / (1 + mixed(c, true) + none);
    }
    // both ends together about the distance: a is asked with all its molecules on this way; b with its other partners allowed
    struct Pair { const Claim *c, *d; double q, gain; };
    vector<Pair> pairs(int e, int b, double& qa) const {
        vector<Pair> z;
        qa = 0;
        for (const Claim& c : views[e].claim) {
            if (c.b == b) { qa += c.p; if (const Claim* d = back(c)) z.push_back({&c, d, 0, 0}); }
        }
        double most = -1e18, sum = 0;
        for (auto& x : z) most = std::max(most, std::log(std::max(1e-300, x.c->p)) + x.d->with);
        for (auto& x : z) sum += x.q = std::exp(std::log(std::max(1e-300, x.c->p)) + x.d->with - most);
        for (auto& x : z) x.q /= sum;
        for (auto& x : z) x.gain = std::max(0.0, x.c->gain - x.c->gainB) - x.d->with;
        std::stable_sort(z.begin(), z.end(), [](const Pair& x, const Pair& y) { return x.q > y.q; });
        return z;
    }
    vector<View> views;
    void lookAll() {
        views.assign(size_t(s.ends()), View());
        shares::parallel(views.size(), threads, [&](size_t e) {
            if (s.contigs[e >> 1].closed) return;
            View& v = views[e];
            v = look(int(e));
            for (const Mol& m : v.mol) {
                if (!m.inside && !v.knot) { v.here[m.id] = m.x; if (!m.fits) v.odd.insert(m.id); }
            }
            v.mol.clear();
            v.mol.shrink_to_fit();
            v.way.clear();
            v.way.shrink_to_fit();
            v.seed.at.clear();
            v.base.clear();
            if (lean) {  // what clear() empties keeps its room: the table of the words has some kilobytes an end, and there are a million ends
                Seeds().at.swap(v.seed.at);
                vector<double>().swap(v.base);
                vector<double>().swap(v.best);
                string().swap(v.flank);
                v.claim.shrink_to_fit();
            }
        });
    }
    const Claim* back(const Claim& c) const {
        for (const Claim& d : views[c.b].claim) if (d.b == c.a && d.at == c.at) return &d;
        return nullptr;
    }

    // ---- thin places: the graph has no way, but molecules stand on both sides
    // ---------------------------------------------------------- The reads at the two tips are laid on columns (no insertions). For every
    // distance d the overlap of the two sets of columns is weighed against chance, together with the lengths of the molecules that stand
    // on both ends.
    using Column = std::array<double, 4>;  // log probability of the reads when the base is A C G T
    struct Strip {
        int first = 0;
        vector<Column> col, vote;
        vector<int> n;  // place of the first column
        bool has(int x) const { return x >= first && x < first + int(col.size()) && n[x - first] > 0; }
        void add(int x, const Column& c, const Column& y, int k = 1) {
            if (col.empty()) first = x;
            while (x < first) {
                const int more = std::max(64, first - x);
                col.insert(col.begin(), size_t(more), Column{});
                vote.insert(vote.begin(), size_t(more), Column{});
                n.insert(n.begin(), size_t(more), 0);
                first -= more;
            }
            while (x >= first + int(col.size())) {
                col.push_back(Column{});
                vote.push_back(Column{});
                n.push_back(0);
            }
            for (size_t b = 0; b < 4; ++b) { col[x - first][b] += c[b]; vote[x - first][b] += y[b]; }
            n[x - first] += k;
        }
        const Column& at(int x) const { return col[x - first]; }
    };
    static double sum4(const Column& c) {
        const double m = *std::max_element(c.begin(), c.end());
        double z = 0;
        for (double x : c) z += std::exp(x - m);
        return m + std::log(z / 4);
    }
    struct Laid {
        uint32_t id;
        int x;
        vector<uint8_t> r, q;
        double poor;
    };  // poor: chance that this is a read with many errors
    void ink(Strip& to, const Laid& l) const {
        for (int i = 0; i < int(l.r.size()); ++i) {
            if (l.r[i] < 4) {
                const double e = (1 - l.poor) * std::exp(law.bad[l.q[i]]) * 3 + l.poor
                    * std::max(law.poorRate, std::exp(law.bad[l.q[i]]) * 3);
                Column c;
                c.fill(std::log(e / 3));
                c[l.r[i]] = std::log(1 - e);
                Column y{};
                if (e < 0.01) y[l.r[i]] = 1;
                to.add(l.x + i, c, y);
            }
        }
    }
    // reads that lie over the last bases of end e, in leaving coordinates (the contig's last base is -1)
    static constexpr int BACK = 260;
    // nats that equal text can give: more is no more proof, a unit that stands twice looks the same
    static constexpr double ALIEN = -12, SAME = 25, UNLIKE = 10, TWICE = 0.25;
    vector<Laid> tipReads(int e) const {
        vector<Laid> z;
        const int c = e >> 1, n = s.length(e);
        vector<uint8_t> r, q;
        const string flank = s.leave(e, BACK + s.lib.readMax);
        const int t0 = -int(flank.size());
        std::set<std::pair<uint32_t, int>> had;
        auto weigh = [&](Laid& l) {
            double good = 0, bad = law.poorPrior;
            for (int i = 0; i < int(l.r.size()); ++i) {
                const int x = l.x + i;
                if (x < t0 || x >= -10 || l.r[i] > 3) continue;
                const bool same = code(flank[x - t0]) == l.r[i];
                good += same ? law.ok[l.q[i]] : law.bad[l.q[i]];
                bad += same ? law.poorOk : law.poorBad;
            }
            l.poor = 1 / (1 + std::exp(std::min(700.0, good - bad)));
        };
        for (uint32_t fi : s.atEnd[e]) {
            const Fragment& f = s.fragments[fi];
            if (f.copy || !heard(f.id)) continue;
            for (int m = 0; m < 2; ++m) {
                const Hit* h = s.hit(f, m);
                const int nc = s.onContigs(f, m), len = s.reads.length(f.id, m);
                if (len < 1) continue;
                for (int k = 0; k < nc; ++k) {
                    if (h[k].target != c) continue;
                    const int right = h[k].pos + len;
                    const int x = (e & 1) ? h[k].pos - n : -right;
                    if (x + len <= -BACK || x >= 0) continue;
                    if (!(h[k].to - h[k].from >= std::min(len, 24))) continue;
                    raw(f.id, m, r, q);
                    Cost my;
                    hitCost(r, q, h[k], h[k].from, h[k].to, my);
                    double rival = -1e9;
                    for (int j = 0; j < nc; ++j) {
                        if (j == k) continue;
                        int lo = h[k].from, hi = h[k].to;
                        if (h[j].rev != h[k].rev) { lo = len - h[k].to; hi = len - h[k].from; }
                        Cost t;
                        for (int i = lo; i < hi; ++i) if (i < h[j].from || i >= h[j].to) t.blank();
                        const int a = std::max(lo, int(h[j].from)), b = std::min(hi, int(h[j].to));
                        if (b > a) hitCost(r, q, h[j], a, b, t);
                        rival = std::max(rival, t.value(law));
                    }
                    if (my.value(law) < rival - 2 || !had.insert({f.id * 2 + uint32_t(m), x}).second) continue;
                    if (bool(h[k].rev) == bool(e & 1)) turn(r, q);
                    Laid l;
                    l.id = f.id;
                    l.x = x;
                    l.r = r;
                    l.q = q;
                    weigh(l);
                    z.push_back(std::move(l));
                }
            }
        }
        return z;
    }
    // mates of the molecules anchored at this end that lie over the open rim of the strip
    void mates(int e, const Strip& S, vector<Laid>& z, std::set<uint64_t>& had) const {
        string t;
        int from = 0;
        for (int x = -40; S.has(x); ++x) {
            if (t.empty()) from = x;
            const Column& c = S.at(x);
            int b = int(std::max_element(c.begin(), c.end()) - c.begin());
            double other = -1e9;
            for (int k = 0; k < 4; ++k) if (k != b) other = std::max(other, c[k]);
            t += c[b] - other > 2 ? "ACGT"[b] : 'N';
        }
        if (int(t.size()) < K) return;
        std::unordered_map<uint32_t, vector<int>> w;
        uint32_t k = 0;
        int good = 0;
        for (int i = 0; i < int(t.size()); ++i) {
            const int c = code(t[i]);
            if (c > 3) { good = 0; continue; }
            k = (k << 2 | uint32_t(c)) & ((1u << 2 * K) - 1);
            if (++good >= K) w[k].push_back(from + i - K + 1);
        }
        vector<uint8_t> r, q;
        for (auto& m : views[e].here) {
            for (int side = 0; side < 2; ++side) {
                if (had.count(uint64_t(m.first) * 2 + uint64_t(side))) continue;
                raw(m.first, side, r, q);
                turn(r, q);
                const int len = int(r.size());
                double best = -1e9;
                int at = 0;
                std::set<int> tried;
                k = 0;
                good = 0;
                for (int i = 0; i < len; ++i) {
                    if (r[i] > 3) { good = 0; continue; }
                    k = (k << 2 | r[i]) & ((1u << 2 * K) - 1);
                    if (++good < K) continue;
                    auto it = w.find(k);
                    if (it == w.end()) continue;
                    for (int p : it->second) {
                        const int x = p - (i - K + 1);
                        if (!tried.insert(x).second || x + len <= 0) continue;
                        const int ins = x + len - m.second;
                        if (ins < len || ins > law.reach) continue;
                        double ll = 0;
                        for (int j = 0; j < len; ++j) {
                            const int y = x + j;
                            if (r[j] > 3 || y < from || y >= from + int(t.size())) continue;
                            const int c = code(t[y - from]);
                            if (c < 4) ll += c == r[j] ? 1.386 + law.ok[q[j]] : 1.386 + std::max(-6.0, law.bad[q[j]]);
                        }
                        if (ll > best) { best = ll; at = x; }
                    }
                }
                if (best < 1.386 * 16) continue;
                had.insert(uint64_t(m.first) * 2 + uint64_t(side));
                Laid l;
                l.id = m.first;
                l.x = at;
                l.r = r;
                l.q = q;
                l.poor = law.poor;
                z.push_back(std::move(l));
            }
        }
    }
    Strip strip(int e, vector<Laid>& z) const {
        z = tipReads(e);
        std::set<uint64_t> had;
        vector<uint8_t> r, q;
        for (const Laid& l : z) { had.insert(uint64_t(l.id) * 2); had.insert(uint64_t(l.id) * 2 + 1); }
        // a mate of a read over the tip may itself lie over the tip: only reads already laid are taken out
        Strip S;
        for (const Laid& l : z) ink(S, l);
        for (int turn = 0; turn < 4; ++turn) {
            const size_t n = z.size();
            mates(e, S, z, had);
            if (z.size() == n) break;
            for (size_t i = n; i < z.size(); ++i) ink(S, z[i]);
        }
        return S;
    }
    struct Bridge {
        bool ok = false;
        int d = 0, best = 0;
        double p = 0, length = 0, spread = 0, odds = 0;
        Decision how;
        int pairs = 0, across = 0, open = 0, share[2] = {0, 0};
        string why;
    };
    // molecules that surely stand on both ends: number, and by distance the log likelihood of their lengths
    int both(int a, int b, vector<double>& byLength, int lo, int hi, vector<uint32_t>* ids = nullptr) const {
        // a molecule of length l can stand on both ends in l - d - need places: so the lengths that are seen depend on d
        const auto &A = views[a].here, &B = views[b].here;
        int n = 0;
        byLength.assign(size_t(hi - lo + 1), 0);
        const int M = std::min(int(law.f.size()), law.reach + 1), need = std::min(own[a], 400) + std::min(own[b], 400);
        vector<double> room(byLength.size(), 0);
        for (int d = lo; d <= hi; ++d) {
            double z = 0;
            for (int l = std::max(0, d + need); l < M; ++l) z += law.f[l] * (l - d - need);
            room[d - lo] = std::max(z, 1.0);
        }
        for (auto& x : A) {
            auto it = B.find(x.first);
            if (it == B.end()) continue;
            ++n;
            if (ids) ids->push_back(x.first);
            const int base = -x.second - it->second;
            for (int d = lo; d <= hi; ++d) {
                byLength[d - lo] += std::log(law.misfit * 2 / (double(M) * M) + (1 - law.misfit)
                    * (base + d < M ? law.at(base + d) : 0) / room[d - lo]);
            }
        }
        return n;
    }
    // does the graph hold a way between the two?
    bool known(int a, int b) const {
        for (const Claim& c : views[a].claim) if (c.b == b) return true;
        for (const Claim& c : views[b].claim) if (c.b == a) return true;
        return false;
    }
    Bridge bridge(int a, int b) const {
        Bridge R;
        const int lo = -std::min(200, std::min(s.length(a), s.length(b)) - 1), hi = law.reach - 60;
        vector<double> len;
        vector<uint32_t> ids;
        R.pairs = both(a, b, len, lo, hi, &ids);
        vector<Laid> ra, rb;
        // B is read the other way: turned into entering coordinates, its first base is 0
        const Strip A = strip(a, ra), B0 = strip(b, rb);
        Strip B;
        for (int i = int(B0.col.size()) - 1; i >= 0; --i) {
            if (B0.n[i]) {
                const Column &c = B0.col[i], &y = B0.vote[i];
                B.add(-1 - (B0.first + i), Column{c[3], c[2], c[1], c[0]}, Column{y[3], y[2], y[1], y[0]}, B0.n[i]);
            }
        }
        vector<double> ll(len.size(), 0), odd(len.size(), 0);
        double top = -1e18;
        const int aEnd = A.first + int(A.col.size()), bEnd = B.first + int(B.col.size());
        vector<double> ofA(A.col.size()), ofB(B.col.size());  // sum4 of every column
        for (size_t i = 0; i < ofA.size(); ++i) if (A.n[i] > 0) ofA[i] = sum4(A.col[i]);
        for (size_t i = 0; i < ofB.size(); ++i) if (B.n[i] > 0) ofB[i] = sum4(B.col[i]);
        for (int d = lo; d <= hi; ++d) {
            double o = 0;
            for (int x = std::max(A.first, B.first + d); x < std::min(aEnd, bEnd + d); ++x) {
                if (A.has(x) && B.has(x - d)) {
                    const Column &u = A.at(x), &v = B.at(x - d);
                    Column w;
                    for (size_t k = 0; k < 4; ++k) w[k] = u[k] + v[k];
                    o += std::max(-6.0, sum4(w) - ofA[x - A.first] - ofB[x - d - B.first]);
                }
            }
            odd[d - lo] = o;
            o = std::max(-UNLIKE, std::min(o, SAME));
            ll[d - lo] = o + len[d - lo];
            top = std::max(top, ll[d - lo]);
        }
        double sum = 0, m = 0, v = 0;
        int best = lo;
        for (int d = lo; d <= hi; ++d) {
            const double w = std::exp(ll[d - lo] - top);
            sum += w;
            m += w * d;
            v += w * d * d;
            if (ll[d - lo] == top) best = d;
        }
        m /= sum;
        R.length = m;
        R.spread = std::sqrt(std::max(0.0, v / sum - m * m));
        R.d = best;
        R.p = 1 / sum;
        R.odds = odd[best - lo];
        R.best = lo + int(std::max_element(odd.begin(), odd.end()) - odd.begin());
        // molecules with a read across the seam
        {
            std::set<uint32_t> y;
            for (const Laid& l : ra) {
                if (l.x < std::min(0, best) - 16 && l.x + int(l.r.size()) > std::max(0, best) + 16) y.insert(l.id);
            }
            for (const Laid& l : rb) {
                const int x = best - l.x - int(l.r.size());
                if (x < std::min(0, best) - 16 && x + int(l.r.size()) > std::max(0, best) + 16) y.insert(l.id);
            }
            R.across = int(y.size());
        }
        // the text: all columns together; a tip is rewritten from the last place where the reads and the contig differ
        const string fa = s.leave(a, 150), fb = s.enter(b, 150);
        auto say = [&](int x, double& err) {
            Column c{}, y{};
            bool any = false;
            if (A.has(x)) {
                for (size_t k = 0; k < 4; ++k) { c[k] += A.at(x)[k]; y[k] += A.vote[x - A.first][k]; }
                any = true;
            }
            if (B.has(x - best)) {
                for (size_t k = 0; k < 4; ++k) { c[k] += B.at(x - best)[k]; y[k] += B.vote[x - best - B.first][k]; }
                any = true;
            }
            if (!any) { err = 1; return 'N'; }
            const size_t k = size_t(std::max_element(c.begin(), c.end()) - c.begin());
            double z = 0;
            for (double y : c) z += std::exp(y - c[k]);
            err = 1 - 1 / z;
            // good reads that say something else
            for (size_t o = 0; o < 4; ++o) if (o != k && y[o] * 10 > y[k]) err = std::max(err, 0.5);
            return "ACGT"[k];
        };
        int cutA = 0, cutB = 0;
        double e = 0;
        const int from = std::min(0, best), to = std::max(0, best);
        for (int x = -int(fa.size()); x < 0; ++x) {
            const char c = say(x, e);
            if (e < 1e-3 && c != fa[fa.size() + size_t(x)] && !cutA) cutA = -x;
        }
        for (int x = int(fb.size()) - 1; x >= 0; --x) {
            const char c = say(x + best, e);
            if (e < 1e-3 && c != fb[x] && !cutB) cutB = x + 1;
        }
        for (int x = std::max(-int(fa.size()), best); x < std::min(0, best + int(fb.size())); ++x) {
            if (fa[fa.size() + size_t(x)] != fb[x - best]) {
                cutA = std::max(cutA, -x);
                cutB = std::max(cutB, x - best + 1);
            }
        }
        if (cutA > 120 || cutB > 120) { R.why = "tips do not fit"; return R; }
        // [begin, end) in the coordinates of a is written anew
        int begin = std::min(from, -cutA), end = std::max(to, best + cutB);
        if (cutA == 0 && best >= 0) begin = 0;
        if (cutB == 0 && best >= 0) end = best;
        if (best < 0) {
            begin = -std::max(cutA, 0);
            end = std::max(begin, best + cutB);
            if (cutB == 0) end = std::max(begin, best);
            if (end < begin) end = begin;
        }
        auto differ = [&](int x) {
            return x < 0 && x >= best && x >= -int(fa.size()) && x - best < int(fb.size()) && fa[fa.size() + size_t(x)] != fb[x - best];
        };
        int off = 0;
        for (int x = std::max(-int(fa.size()), best); x < std::min(0, best + int(fb.size())); ++x) off += differ(x);
        auto old = [&](int x, char c) {
            const char u = x < 0 && x >= -int(fa.size()) ? fa[fa.size() + size_t(x)] : c, w = x >= best && x - best < int(fb.size())
                ? fb[x - best] : c;
            return u == c && w == c;
        };  // a contig that says something else has its reasons
        // the same text at both tips: one place, or a piece that stands twice with the seam between? Reads across it show one; else the
        // lengths must exclude the other
        if (best < 0) {
            double most = 0;
            int k = 0;
            for (int d = 0; d <= std::min(hi, 300); ++d, ++k) {
                most += std::exp(std::min(50.0, len[d - lo] - len[best - lo]));
            }
            R.p *= 1 / (1 + TWICE * most / std::max(1, k) * std::exp(-5.0 * R.across));
        }
        if (off > 3) { R.why = "the two tips differ"; return R; }
        string text, guess;
        double miss = 0;
        int run = 0, longest = 0;
        for (int x = begin; x < end; ++x) {
            const char c = say(x, e);
            guess += c != 'N' ? c : x < 0 ? fa[fa.size() + size_t(x)] : x >= best && x - best < int(fb.size()) ? fb[x - best] : 'N';
            if (e < 1e-3 && old(x, c)) {
                text += c;
                miss += e;
                run = 0;
            } else {
                text += 'N';
                ++R.open;
                longest = std::max(longest, ++run);
            }
        }
        R.how.kind = Decision::Join;
        R.how.a = a;
        R.how.b = b;
        R.how.trimA = -begin;
        R.how.trimB = end - best;
        R.how.text = text;
        R.how.guess = guess;
        if (R.how.trimB < 0 || R.how.trimA < 0) { R.why = "trims"; return R; }
        R.p *= std::exp(-miss);
        R.ok = longest < 10;
        if (!R.ok) R.why = "no reads in the middle";
        return R;
    }

    // depth near an end, and how far such numbers wander in this library
    double wander = 0.15;
    // the middle one of the windows [from, to), counted from end e inwards
    double depthOf(int e, int from, int to) const {
        const vector<float>& d = s.contigs[e >> 1].depth[e & 1];
        vector<float> z;
        for (int i = std::max(0, from); i < std::min(to, int(d.size())); ++i) z.push_back(d[i]);
        if (z.empty()) return 0;
        std::nth_element(z.begin(), z.begin() + long(z.size() / 2), z.end());
        return z[z.size() / 2];
    }
    double depthOf(int c) const { return (depthOf(2 * c, 0, 1 << 30) + depthOf(2 * c + 1, 0, 1 << 30)) / 2; }
    double depthAt(int e) const { return depthOf(e, 0, 10000 / kWindow); }
    void depths() {
        vector<double> z;
        for (int c = 0; c < int(s.contigs.size()); ++c) {
            const int n = int(s.contigs[c].seq.size());
            if (n < 30000) continue;
            if (depthOf(c) <= 0) continue;
            const int w = int(s.contigs[c].depth[0].size());
            for (int i = 50; i + 5 < w - 50; i += 25) {
                for (int e = 2 * c; e < 2 * c + 2; ++e) {
                    const double around = depthOf(e, i - 50, i + 50), here = depthOf(e, i, i + 5);
                    if (around > 0 && here > 0) z.push_back(std::fabs(std::log(here / around)));
                }
            }
        }
        {
            vector<std::pair<double, double>> w;
            double sum = 0, up = 0;
            for (int c = 0; c < int(s.contigs.size()); ++c) {
                const double n = double(s.contigs[c].seq.size());
                w.push_back({depthOf(c), n});
                sum += n;
            }
            ::steady::sort(w.begin(), w.end());
            for (auto& x : w) {
                up += x.second;
                if (up * 2 >= sum) { usual = x.first; break; }
            }
        }
        if (z.size() > 20) {
            std::nth_element(z.begin(), z.begin() + long(z.size() * 68 / 100), z.end());
            wander = std::min(0.4, std::max(0.08, z[z.size() * 68 / 100]));
        }
    }
    // chance that contig c stands more than once in the sample: against the depth at which most of the bases lie
    double usual = 0;
    double crowded(int c) const { return often(depthOf(c), usual); }
    // chance that contig c stands more than once where contig a stands once
    double often(int c, int a) const { return often(depthOf(c), depthAt(a)); }
    double often(double r, double q) const {
        if (r <= 0 || q <= 0) return 0.9;
        const double x = std::log(r / q);
        auto bell = [&](double m) { const double d = (x - m) / (1.3 * wander); return std::exp(-0.5 * d * d) + 1e-4; };
        const double one = bell(x < 0 ? x : 0), more = 0.3 * bell(x > std::log(2.0) ? x : std::log(2.0));
        return more / (one + more);
    }

    struct Joint {
        int a, b, at;
        const Claim *c, *d;
        double p;
        int kind;
        Decision how;
        double shared[2];
        bool main[2];
        bool loose = false;
        double here = 1;
    };  // shared: chance that the contig behind a (b) has other neighbours at this end
    // one text from both sides: where they do not agree, or where two versions are there, N
    bool agree(const Claim& c, const Claim& d, Decision& out) const {
        out = c.d;
        if (out.text.empty() || c.text.empty()) return true;
        std::map<string, double> w;
        for (auto& x : c.text) w[x.first] = std::max(1e-6, x.second);
        if (d.d.trimA == c.d.trimB && d.d.trimB == c.d.trimA && !d.text.empty()) {
            std::map<string, double> z;
            for (auto& x : d.text) z[rc(x.first)] = std::max(1e-6, x.second);
            for (auto& x : w) x.second *= z.count(x.first) ? z[x.first] : 1e-6;
            for (auto& x : z) if (!w.count(x.first)) w[x.first] = 1e-6 * x.second;
            if (c.two || d.two) {
                for (auto& x : c.text) if (x.second > 0.02) w[x.first] = std::max(w[x.first], 1.0);
                for (auto& x : d.text) if (x.second > 0.02) w[rc(x.first)] = std::max(w[rc(x.first)], 1.0);
            }
            // each side sure of another text: both are there
            auto top = [](const vector<std::pair<string, double>>& v) {
                size_t b = 0;
                for (size_t i = 1; i < v.size(); ++i) if (v[i].second > v[b].second) b = i;
                return b;
            };
            const string ta = c.text[top(c.text)].first, tb = rc(d.text[top(d.text)].first);
            if (ta != tb) {
                double m = 0;
                for (auto& x : w) m = std::max(m, x.second);
                w[ta] = std::max(w[ta], m);
                w[tb] = std::max(w[tb], m);
            }
        }
        double sum = 0, most = -1;
        for (auto& x : w) {
            sum += x.second;
            if (x.second > most) { most = x.second; out.text = x.first; }
        }
        const string first = out.text;
        out.guess = first;
        vector<double> other(first.size(), 0);
        for (auto& x : w) {
            if (x.first.size() != first.size()) return false;
            for (size_t i = 0; i < first.size(); ++i) if (x.first[i] != first[i]) other[i] += x.second / sum;
        }
        int run = 0;
        for (size_t i = 0; i < first.size(); ++i) {
            if (other[i] > 1e-3) out.text[i] = 'N';
            run = out.text[i] == 'N' ? run + 1 : 0;
            if (run >= 10) return false;
        }
        return true;
    }
    static bool circle(const vector<int>& partner, int a, int b) {
        int g = a;
        while (true) {
            g ^= 1;
            if (g == b) return true;
            if (partner[g] < 0) return false;
            g = partner[g];
        }
    }
    // do molecules of one of the two ends reach the other at just this distance, and nothing else?
    bool through(int a, int b, int at) const {
        for (int k = 0; k < 2; ++k) {
            for (const Claim& c : views[k ? b : a].claim) {
                if (c.b == (k ? a : b) && c.at == at && pure(c, c.p) >= rules.least && mixed(c) < 0.01) return true;
            }
        }
        return false;
    }
    // A chain may enter a repeat by an end that has several neighbours and leave it (or the repeats that follow) by another such end only
    // when molecules go all the way, or when both are the main way. a: an end inside the chain.
    bool oneCopy(const vector<int>& partner, const vector<const Joint*>& by, int a) const {
        int g = a;
        while (partner[g] >= 0) g = partner[g] ^ 1;  // the outermost end on this side: we leave from its other end
        vector<int> in, out;
        for (int e = g; ; ) {
            in.push_back(e);
            out.push_back(e ^ 1);
            if (partner[e ^ 1] < 0) break;
            e = partner[e ^ 1];
        }
        auto side = [&](int e) {
            const Joint* j = by[e];
            const int k = j->a == e ? 0 : 1;
            return std::pair<double, bool>(j->shared[k], j->main[k]);
        };
        const size_t n = in.size();
        for (size_t i = 1; i < n; ++i) {
            const auto l = side(in[i]);
            if (l.first < rules.chain) continue;
            int at = by[in[i]]->at;
            for (size_t k = i; k + 1 < n; ++k) {
                at += s.length(in[k]) + by[out[k]]->at;
                const auto r = side(out[k]);
                const int p = out[i - 1], q = in[k + 1];
                if (l.first * r.first > rules.chain && !(l.second && r.second) && !through(p, q, at)) return false;
                // a contig that stands once: behind it a new story begins
                if (often(q >> 1, p) < 0.05 && s.length(q) > s.lib.reach) break;
            }
        }
        return true;
    }
    // chance that contig c stands several times: against its neighbour and against the whole sample, the smaller of the two
    double repeated(int c, int a) const { return std::min(often(c, a), crowded(c)); }
    // Molecules that stand on both sides of short contigs in the chain must have a length that fits the chain.
    bool echo(const vector<int>& partner, const vector<const Joint*>& by, int a) const {
        int g = a;
        while (partner[g] >= 0) g = partner[g] ^ 1;
        vector<int> in, out;
        for (int e = g; ; ) {
            in.push_back(e);
            out.push_back(e ^ 1);
            if (partner[e ^ 1] < 0) break;
            e = partner[e ^ 1];
        }
        const int lo = -200, hi = law.reach - 60;
        vector<double> len;
        for (size_t i = 0; i + 2 < in.size(); ++i) {
            int at = by[out[i]]->at;
            bool loose = by[out[i]]->loose;
            for (size_t k = i + 1; k + 1 < in.size(); ++k) {
                at += s.length(in[k]) + by[out[k]]->at;
                loose |= by[out[k]]->loose;
                if (at > hi || loose) break;
                if (at < lo) continue;
                if (crowded(out[i] >> 1) > 0.05 || crowded(in[k + 1] >> 1) > 0.05 || both(out[i], in[k + 1], len, lo, hi) < 2) {
                    continue;
                }
                if (*std::max_element(len.begin(), len.end()) - len[at - lo] > rules.two) return false;
            }
        }
        return true;
    }
    // The molecules of end a have mates inside contig b, entered at distance `at`. Do they say something else than b's text, which may be
    // that of another copy? The number of such places.
    int versions(int a, int b, int at, int trim) const {
        const auto& H = views[a].here;
        const int n = s.length(b), reached = std::min(n, law.reach);
        const string in = s.enter(b, reached);
        vector<std::array<int, 4>> vote(size_t(reached), std::array<int, 4>{});
        vector<uint8_t> r, q;
        for (uint32_t fi : s.atEnd[a]) {
            const Fragment& f = s.fragments[fi];
            if (f.copy || !heard(f.id)) continue;
            auto it = H.find(f.id);
            if (it == H.end()) continue;
            for (int m = 0; m < 2; ++m) {
                const Hit* h = s.hit(f, m);
                const int nc = s.onContigs(f, m), len = s.reads.length(f.id, m);
                for (int k = 0; k < nc; ++k) {
                    if (h[k].target != (b >> 1) || bool(h[k].rev) == bool(b & 1)) continue;
                    const int x = (b & 1) ? n - h[k].pos - len : h[k].pos, ins = at + x + len - it->second;
                    if (ins < len || ins > law.reach) continue;
                    raw(f.id, m, r, q);
                    turn(r, q);
                    const int from = (b & 1) == bool(h[k].rev) ? h[k].from : len - h[k].to, to = from + h[k].to - h[k].from;
                    for (int i = std::max(from, -x); i < std::min(to, reached - x); ++i) {
                        if (r[i] < 4 && std::exp(law.bad[q[i]]) * 3 < 0.01) ++vote[x + i][r[i]];
                    }
                    break;
                }
            }
        }
        int other = 0;
        for (int i = trim; i < reached; ++i) {
            const int c = code(in[i]);
            if (c > 3) continue;
            for (int o = 0; o < 4; ++o) other += o != c && vote[i][o] >= 2 && vote[i][o] > vote[i][c];
        }
        return other;
    }
    // Another contig that begins inside this one, on the same ways: two contigs hold the same text for a while, and the ways do not tell
    // which of them it is. The probability of the best such rival.
    double nested(const Claim& c) const {
        double most = 0;
        for (const Claim& o : views[c.a].claim) {
            if (o.b != c.b && o.p >= 0.01) {
                const int room = s.overlap + 50;
                if (o.at >= c.at ? o.at < c.at + s.length(c.b) - room : c.at < o.at + s.length(o.b) - room) {
                    most = std::max(most, o.p);
                }
            }
        }
        return most;
    }
    struct Said { int b = -1, at = 0, kind = -1; bool link = false; };  // what an end was given; kind 1 at the side of the repeat: 3
    vector<Said> said;
    Answer decide() {
        said.assign(size_t(s.ends()), Said());
        depths();
        Answer r;
        vector<int> partner(size_t(s.ends()), -1);
        vector<const Joint*> by(size_t(s.ends()), nullptr);
        vector<vector<Joint>> found(static_cast<size_t>(s.ends()));  // of every end by itself, and then in their order
        shares::parallel(found.size(), threads, [&](size_t end) {
            const int e = int(end);
            std::set<int> to;
            for (const Claim& c : views[e].claim) if (c.b != e) to.insert(c.b);
            for (int b : to) {
                double qa, qb;
                const auto y = pairs(e, b, qa);
                if (y.empty()) continue;
                const Claim &c = *y[0].c, *d = y[0].d;
                const auto reverse = pairs(b, e, qb);
                const double pa = pure(c, qa), pb = pure(*d, qb);
                if (pa < rules.least) continue;
                Joint j;
                j.a = e;
                j.b = b;
                j.at = c.at;
                j.c = &c;
                j.d = d;
                const double here = y[0].q / (1 + std::min(std::exp(std::min(50.0, y[0].gain - rules.two)), 0.05 * std::exp(-c.most)));
                if (pb >= rules.least && mixed(*d) < 0.01 && mixed(c) < 0.01) {
                    if (tag[e] > tag[b] || (tag[e] == tag[b] && e > b)) continue;
                    if (reverse.empty() || reverse[0].c != d) continue;
                    j.p = std::min(pa, pb);
                    j.kind = 0;
                } else if (rules.repeats && d->needB >= rules.part && (d->link >= 2 || (qb >= rules.least && mixed(*d) < 0.01))) {
                    j.p = pa * (1 - std::exp(-d->needB));
                    j.kind = 1;
                } else continue;
                j.loose = here < rules.firm || !agree(c, *d, j.how)
                    || (repeated(b >> 1, e) >= 0.05 && versions(e, b, c.at, j.how.trimB) >= 2);
                if (j.loose && j.p < rules.firm) continue;
                j.here = here;  // the partner is sure, the distance or the text is not: a link
                if (!j.loose) j.p *= here;
                if (nested(c) >= 0.5 || (!j.kind && nested(*d) >= 0.5)) continue;
                {  // for the chain: does any part of the molecules go elsewhere? is this at least the main way?
                    auto part = [&](const Claim& k) {
                        const double o = often(k.a >> 1, k.b), odds = std::min(1e3, o / std::max(1e-9, 1 - o)),
                            u = std::max(0.01, odds) * std::exp(std::min(50.0, k.gain - 0.45 * k.most));
                        return u / (1 + u);
                    };
                    j.shared[0] = part(c);
                    j.shared[1] = part(*d);
                    j.main[0] = mixed(c) < 0.01;
                    j.main[1] = mixed(*d) < 0.01;
                    if (j.kind && !j.main[1]) j.shared[1] = 1;
                }
                found[end].push_back(j);
            }
        });
        vector<Joint> z;
        for (vector<Joint>& x : found) for (Joint& j : x) z.push_back(std::move(j));
        vector<vector<Joint>>().swap(found);
        std::stable_sort(z.begin(), z.end(), [&](const Joint& x, const Joint& y) {
            if (x.loose != y.loose) return y.loose;
            if (x.kind != y.kind) return x.kind < y.kind;
            if (!x.kind) return x.at < y.at;
            if (s.length(x.a) != s.length(y.a)) return s.length(x.a) > s.length(y.a);
            if (x.at != y.at) return x.at < y.at;
            return named(x.a, x.b) < named(y.a, y.b);
        });
        for (auto& x : z) {
            const int a = x.a, b = x.b;
            if (partner[a] >= 0 || partner[b] >= 0) continue;
            if (circle(partner, a, b)) continue;
            partner[a] = b;
            partner[b] = a;
            by[a] = by[b] = &x;
            if (!oneCopy(partner, by, a) || !echo(partner, by, a)) {
                partner[a] = partner[b] = -1;
                by[a] = by[b] = nullptr;
                continue;
            }
            said[a] = {b, x.at, x.kind, x.loose};
            said[b] = {a, x.at, x.kind ? 3 : 0, x.loose};
            Decision d = x.how;
            d.p = x.p;
            char w[500];
            snprintf(w, sizeof w,
                "%s; molecules %d and %d, lost %d of %d and %d of %d; gain %.1f %.1f need %.1f %.1f most %.1f %.1f shared %.4f %.4f "
                "partner %.5f place %.5f", x.kind ? "onto a repeat" : "both ends name each other", x.c->link, x.d->link, x.c->gone,
                x.c->all, x.d->gone, x.d->all, x.c->gain, x.d->gain, x.c->need, x.d->need, x.c->most, x.d->most, x.shared[0], x.shared[1],
                x.p / (x.loose ? 1 : x.here), x.here);
            if (x.loose) { r.link(a, b, x.at, 50, x.p, w); continue; }
            d.why = w;
            r.d.push_back(d);
        }
        // what is left: pairs of ends that hold the same molecules
        std::list<Joint> more;
        std::unordered_map<uint32_t, vector<int>> who;
        for (int e = 0; e < s.ends(); ++e) for (auto& x : views[e].here) who[x.first].push_back(e);
        std::map<std::pair<int, int>, int> shared, fit;
        vector<int> seen(size_t(s.ends()), 0);
        for (auto& x : who) {
            for (size_t i = 0; i < x.second.size(); ++i) {
                for (size_t j = i + 1; j < x.second.size(); ++j) {
                    const auto w = std::minmax(x.second[i], x.second[j]);
                    ++shared[w];
                    fit[w] += !views[w.first].odd.count(x.first) && !views[w.second].odd.count(x.first);
                    ++seen[x.second[i]];
                    ++seen[x.second[j]];
                }
            }
        }
        struct Two { int a, b, n; double part; };
        vector<Two> two;
        for (auto& x : shared) {
            const int a = x.first.first, b = x.first.second, n = x.second;
            if ((a >> 1) == (b >> 1) || fit[x.first] < 2) continue;
            const double q = double(n) / std::max(seen[a], seen[b]);
            if (q >= rules.main) {
                if (tag[a] <= tag[b]) two.push_back({a, b, n, q});
                else two.push_back({b, a, n, q});
            }
        }
        std::stable_sort(two.begin(), two.end(), [&](const Two& x, const Two& y) {
            if (x.n != y.n) return x.n > y.n;
            return named(x.a, x.b) < named(y.a, y.b);
        });
        // A bridge is a matter of its two ends alone: they are worked out together, but for the ends that have their partner already. An
        // end has one such pair at most (rules.main), so hardly any is worked out in vain. The pairs are decided one after the other.
        const auto taken = [&](const Two& t) { return partner[t.a] >= 0 || partner[t.b] >= 0 || circle(partner, t.a, t.b); };
        vector<Bridge> bridges(two.size());
        shares::parallel(two.size(), threads, [&](size_t i) { if (!taken(two[i])) bridges[i] = bridge(two[i].a, two[i].b); });
        for (size_t i = 0; i < two.size(); ++i) {
            const Two& x = two[i];
            if (taken(x)) continue;
            const int a = x.a, b = x.b;
            const bool way = known(a, b);
            const Bridge& y = bridges[i];
            Joint j;
            j.a = a;
            j.b = b;
            j.c = j.d = nullptr;
            j.at = y.d;
            for (int k = 0; k < 2; ++k) {
                const double o = repeated((k ? b : a) >> 1, k ? a : b);
                j.shared[k] = x.part > 0.95 && o < 0.05 ? 0 : 1;
                j.main[k] = o < 0.5;
            }
            j.kind = 2;
            const bool sure = !way && y.ok && y.p >= rules.least && y.best == y.d;
            double length = y.length, spread = y.spread;
            if (way) {
                double qa, best = -1;
                for (auto& z2 : pairs(a, b, qa)) {
                    if (z2.q > best) {
                        best = z2.q;
                        j.at = z2.c->at;
                        length = j.at;
                        spread = 50 * (1 - best);
                    }
                }
            }
            j.loose = !sure;
            more.push_back(j);
            partner[a] = b;
            partner[b] = a;
            by[a] = by[b] = &more.back();
            if (!oneCopy(partner, by, a) || !echo(partner, by, a)) {
                partner[a] = partner[b] = -1;
                by[a] = by[b] = nullptr;
                more.pop_back();
                continue;
            }
            said[a] = {b, j.at, 2, !sure};
            said[b] = {a, j.at, 2, !sure};
            char w[200];
            snprintf(w, sizeof w, "%s; %d molecules stand on both (share %.2f), %d reads across, same text %.0f", sure ? "bridge" : way
                ? "link, the graph holds several ways" : "link", x.n, x.part, y.across, y.odds);
            if (sure) {
                Decision d = y.how;
                d.p = std::min(y.p, 0.999);
                d.why = w;
                r.d.push_back(d);
            } else r.link(a, b, length, spread, 0.99, w);
        }
        for (int e = 0; e < s.ends(); ++e) if (partner[e] < 0 && !s.contigs[e >> 1].closed) r.open(e);
        return r;
    }
};
// Everything is decided once with all molecules, and several times with one half of them. An answer that a half of the witnesses
// contradicts is taken back. unknown: trouble that the model does not know of (a copy that the contigs do not hold, a contig that is
// wrong itself). Measured on contigs of the open genomes cut open at known places, each set before anything was changed for it: 7 wrong
// of 2653 joins. No answer is surer than that.
struct Rounds { int splits = 3; double unknown = 0.003; };
}  // namespace

std::pair<double, double> poorReads(const State& s) {
    Solver S(s, 1);
    S.learn();
    return {S.law.poor, S.law.poorRate};
}

double needs(const State& s) { return 3e7 + std::max(kOfAnEnd * s.ends(), kOfALetter * lettersOf(s) / double(turnsOf(s))); }

Answer solve(const State& s, int threads) {
    threads = std::max(1, std::min(threads, 256));
    // without the lengths of at least a hundred plain pairs nothing can be said
    double plain = 0;
    for (double x : s.lib.insert) plain += x;
    if (plain < 100 || s.lib.reach < 1 || s.lib.seenQ.size() < 64 || s.lib.wrongQ.size() < 64 || s.fragments.empty()) {
        Answer none;
        for (int e = 0; e < s.ends(); ++e) if (!s.contigs[e >> 1].closed) none.open(e, "the library is not known");
        return none;
    }
    Solver S(s, threads);
    S.learn();
    S.lookAll();
    Answer A = S.decide();
    const auto full = S.said;
    vector<int> same(full.size(), 0), other(full.size(), 0), length(full.size(), 0);
    for (int k = 0; k < Rounds().splits; ++k) {
        for (int h = 0; h < 2; ++h) {
            S.half = h;
            S.salt = uint64_t(k + 1) * 1000003ULL;
            S.lookAll();
            S.decide();
            for (size_t e = 0; e < full.size(); ++e) {
                const auto &x = full[e], &y = S.said[e];
                if (x.b < 0 || y.b < 0 || x.kind == 3 || y.kind == 3) continue;
                if (x.b != y.b) ++other[e];
                else if (x.at != y.at && !x.link && !y.link) ++length[e];
                else ++same[e];
            }
        }
    }
    Answer R;
    for (Decision d : A.d) {
        if (d.kind == Decision::Open) { R.d.push_back(d); continue; }
        const size_t a = size_t(d.a), b = size_t(d.b);
        const int no = other[a] + other[b], len = length[a] + length[b], yes = same[a] + same[b];
        char w[80];
        snprintf(w, sizeof w, "; halves: same %d, other partner %d, other length %d", yes, no, len);
        d.why += w;
        d.p = std::min(d.p, d.kind == Decision::Link ? 0.99 : 1.0) * (1 - Rounds().unknown);
        // two ends that name each other, but in none of the halves: chance could have done it
        const bool alone = full[a].kind == 0 && !yes && !len;
        if (no || alone) { R.open(d.a, d.why); R.open(d.b, d.why); }
        else if (len && d.kind == Decision::Join) R.link(d.a, d.b, between(d), 50, std::min(d.p, 0.99), d.why);
        else R.d.push_back(d);
    }
    return R;
}

}  // namespace endbridge
}  // namespace ts
