// solution.h - which walk does the genome take through a knot?      C++17, standard library only
//
//   route::Library lib;  lib.learn(uniqueContigs, pairs);           // once per library: everything that is learned
//   route::calibrate(lib, uniqueContigs, pairs, k);                 // once per library, some seconds: phantom knots cut from the library itself
//   route::Answer a = route::solve(lib, place);                     // once per knot; lib is only read, many threads may solve at once
//   if (a.p >= 0.99) use a.walk;                                    // everything below is "I do not know"
//
// Oriented piece ids: 2*i = piece i as written, 2*i+1 = its reverse complement.
// place.pieces must hold everything that can be reached from A through repeated pieces, up to and including the long single-copy pieces
// ("anchors") round the knot; place.pairs all pairs with a read on one of these pieces (more do no harm).
//
// The idea: all walks through the knot are solved together (a State: one walk from A, the others join the other exits). Such a state says
// how many fragments of which kind must be seen where; a Poisson process with a wandering rate (log-Gaussian, integrated out) says how well
// that fits every pair at once - its two ends, its length, its misreadings, and also all the pairs that should be there and are not.
//
// TesserACT: this is the design notes (md5 a380380f92f4695e99d494592ea3ebd5) as it passed the
// blind test. Added here: Work, and the lines with spend(); they count, they change no number. share(): the self-test and the
// placing of the reads run on all threads, with the same numbers in the same order. And flatLevel: off, it changes nothing;
// route_solver.cpp switches it on to weigh a finished answer once more. Everything else is as it was.
#pragma once
#include "worker_pool.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <exception>
#include <functional>
#include <map>
#include <mutex>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "steady_random.h"
#include "steady_sort.h"

namespace route {

// A limit for a single solve that does not depend on the machine, its load or the number of threads: the work is counted where nearly all
// of the time goes (fitted on 604 solves: 0.17 ns x cells^3, 2.7 ns x entries and 12 ns x pairs per Newton step, 0.4 ms per state; 13 us per
// pair when it is placed), in about the seconds it takes (0.8 to 1.4 of them for solves of more than a second). Over the limit spend() throws, and the place stays open. Per thread; without a limit nothing happens.
struct OutOfWork {};
struct Work { double used = 0, limit = 1e300; std::vector<double>* each = nullptr; };   // each: every amount by itself, to be added up again in another order
inline Work& work() { static thread_local Work w; return w; }
inline void spend(double seconds) { Work& w = work(); if (w.each) w.each->push_back(seconds); if ((w.used += seconds) > w.limit) throw OutOfWork(); }
// fn(i) for i in [0, n), the lowest free i first, on `threads` threads. What fn writes must depend on i alone.
template <class Fn> void share(size_t n, int threads, Fn fn) {
    std::atomic<size_t> next{0}; std::exception_ptr failed; std::mutex m;
    auto run = [&] { try { for (size_t i; (i = next.fetch_add(1)) < n;) fn(i); } catch (...) { std::lock_guard<std::mutex> l(m); if (!failed) failed = std::current_exception(); next = n; } };
    ts::WorkerPool pool; for (int t = 1; t < threads && size_t(t) < n; t++) if (!pool.start(run)) break;
    run(); pool.join(); if (failed) std::rethrow_exception(failed); }

struct Pair { std::string a, b; };                 // both reads 5'->3' as they come from the machine (facing each other)
struct Piece { std::string seq; bool anchor = false; };   // anchor: long, occurs once, the place ends there (A, E and other exits)
struct Link { int from, to, ov; };                 // oriented ids; the last ov bases of from are the first ov bases of to
struct Place {
    std::vector<Piece> pieces; std::vector<Link> links; int A = 0, E = 0;     // A, E: oriented ids, walk leaves A, enters E
    std::vector<Pair> pairs;                       // every pair with a read that touches a piece
};
struct Doubt { int piece, offset; char letter; int reads, carry; double p; int fwd = 0, fwdCarry = 0; };   // carry of the reads there say letter; p: chance that a copy really has it
struct Answer {
    std::vector<int> walk, second;                 // oriented ids, A ... E
    double p = 0, p2 = 0;                          // calibrated probability of the walk and of the runner-up
    double apart = 0;                              // probability that A and E do not belong together
    double other = 0;                              // probability that no walk we looked at is right (hole in the graph, misfit, search cut short)
    double raw = 0, margin = 0;                    // probability among the walks we looked at before any correction; log odds of the best walk
    int walks = 0, used = 0; bool capped = false;  // walks scored, pairs used, search stopped by the cap
    double misfit = 0, expect = 0;                 // pairs that the best walk cannot explain, and how many of them glued fragments should give
    double hole = 0;                               // risk that a part of the right walk was never read and is missing in the graph
    double letters = 0; std::vector<Doubt> doubt;  // risk that a letter of the walk is wrong because the graph lost a copy that differs; where (offset in the piece as written; cut pieces: in the part kept)
    int loose = 0;                                 // exits or dead ends that stay without partner and lead to the walk
};

// ---------------------------------------------------------------------------------------------------------------- basics
namespace detail {
typedef std::vector<uint8_t> Codes;
inline uint8_t code(char c) { switch (c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1; case 'G': case 'g': return 2; case 'T': case 't': return 3; } return 4; }
inline Codes enc(const std::string& s) { Codes r(s.size()); for (size_t i = 0; i < s.size(); i++) r[i] = code(s[i]); return r; }
inline Codes rc(const Codes& s) { Codes r(s.size()); for (size_t i = 0; i < s.size(); i++) { uint8_t c = s[s.size() - 1 - i]; r[i] = c > 3 ? 4 : 3 - c; } return r; }
inline bool seedAt(const Codes& s, size_t p, int w, uint64_t& k) { if (p + w > s.size()) return false; k = 0; for (int i = 0; i < w; i++) { if (s[p + i] > 3) return false; k = k << 2 | s[p + i]; } return true; }
// Molecules shorter than their reads: where adapters or bad starts were cut off, a read can run past the start of its mate. What hangs over
// belongs to no fragment between two starts; both reads are cut back to the stretch they share. Returns its length, or 0 when nothing hangs over.
inline int overhang(const Codes& a, const Codes& b) {
    const int W = 16; int la = int(a.size()), lb = int(b.size()); if (la < W + 4 || lb < W + 4) return 0; const int off[4] = { 0, 9, 18, 30 }; uint64_t want[4]; bool ok[4]; for (int i = 0; i < 4; i++) ok[i] = off[i] + W <= la && seedAt(a, off[i], W, want[i]);
    int best = 0, bm = 1 << 20; uint64_t k = 0, mask = (1ull << 2 * W) - 1; int run = 0; auto R = [&](int i) -> uint8_t { uint8_t c = b[lb - 1 - i]; return c > 3 ? 4 : uint8_t(3 - c); };
    for (int i = 0; i < lb; i++) { uint8_t c = R(i); if (c > 3) { run = 0; continue; } k = (k << 2 | c) & mask; if (++run < W) continue; for (int q = 0; q < 4; q++) if (ok[q] && want[q] == k) { int s = i + 1 - W - off[q], x0 = std::max(0, -s), n = std::min(la, lb - s); if (n - x0 < W + 4) continue; int m = 0, lim = std::max(2, (n - x0) / 12); for (int x = x0; x < n && m <= lim; x++) m += a[x] != R(x + s); if (m > lim || m >= bm) continue; bm = m; best = s > 0 || la > lb - s ? lb - s : 0; } }
    return best > 0 && (best < la || best < lb) ? best : 0; }
inline void tidy(Codes& a, Codes& b) { int L = overhang(a, b); if (L) { if (int(a.size()) > L) a.resize(L); if (int(b.size()) > L) b.resize(L); } }
inline double logSum(const std::vector<double>& v) { double m = -1e300; for (double x : v) m = std::max(m, x); if (m < -1e299) return m; double s = 0; for (double x : v) s += std::exp(x - m); return m + std::log(s); }
struct Index {                                      // seed -> places
    int w = 19; std::vector<std::pair<uint64_t, uint32_t>> v; std::vector<uint32_t> head; int bits = 16;
    void add(const Codes& s, uint32_t base) { uint64_t k = 0, mask = w == 32 ? ~0ull : (1ull << 2 * w) - 1; int run = 0;
        for (size_t i = 0; i < s.size(); i++) { if (s[i] > 3) { run = 0; continue; } k = (k << 2 | s[i]) & mask; if (++run >= w) v.push_back({ k, uint32_t(base + i + 1 - w) }); } }
    static uint64_t mix(uint64_t x) { x ^= x >> 31; x *= 0x9E3779B97F4A7C15ull; x ^= x >> 29; return x; }
    void done() { bits = 8; while ((1u << bits) < v.size() && bits < 24) bits++; auto h = [&](uint64_t k) { return uint32_t(mix(k) >> (64 - bits)); };
        ::steady::sort(v.begin(), v.end(), [&](const std::pair<uint64_t, uint32_t>& x, const std::pair<uint64_t, uint32_t>& y) { uint32_t a = h(x.first), b = h(y.first); return a != b ? a < b : x < y; });
        head.assign((1u << bits) + 1, 0); for (auto& e : v) head[h(e.first) + 1]++; for (size_t i = 1; i < head.size(); i++) head[i] += head[i - 1]; }
    template <class F> void find(uint64_t k, F fn) const { uint32_t h = uint32_t(mix(k) >> (64 - bits)); for (uint32_t i = head[h]; i < head[h + 1]; i++) if (v[i].first == k) if (!fn(v[i].second)) return; }
};
// Cholesky, lower triangle in place; false if not positive definite
inline bool chol(std::vector<double>& a, int n) {
    for (int j = 0; j < n; j++) { double* aj = &a[size_t(j) * n]; double d = aj[j]; for (int k = 0; k < j; k++) d -= aj[k] * aj[k]; if (!(d > 1e-12)) return false; d = std::sqrt(d); aj[j] = d; double id = 1 / d;
        for (int i = j + 1; i < n; i++) { double* ai = &a[size_t(i) * n]; double s = ai[j]; for (int k = 0; k < j; k++) s -= ai[k] * aj[k]; ai[j] = s * id; } }
    return true; }
inline void cholSolve(const std::vector<double>& a, int n, std::vector<double>& x) {
    for (int i = 0; i < n; i++) { double s = x[i]; const double* ai = &a[size_t(i) * n]; for (int k = 0; k < i; k++) s -= ai[k] * x[k]; x[i] = s / ai[i]; }
    for (int i = n - 1; i >= 0; i--) { double s = x[i]; for (int k = i + 1; k < n; k++) s -= a[size_t(k) * n + i] * x[k]; x[i] = s / a[size_t(i) * n + i]; } }
}  // namespace detail

// --------------------------------------------------------------------------------------------- what the library is like
struct Library {
    bool ok = false; std::string why;
    std::vector<double> f, cdf;                    // fragment length law f[L], L <= Lmax
    std::array<int, 5> Lq;                         // five typical lengths (10, 30, 50, 70, 90 %)
    int Lmax = 0, readLen = 0; double meanL = 0, sdL = 0;
    double h = 1e-8;                               // chance, per base and strand, that a mate is glued there
    std::array<double, 5> odd;                     // share of pairs inside a stretch of 1, 2, 4, 8, 16 kb that no single unbroken piece of genome explains
    double trapDen = 1e-6, trapA = 1, trapB = 8;   // letters the machine likes to misread: how many per base, and the Beta law of their misreading rate
    double lost = 0.01;                            // chance that a mate cannot be placed at all (told, not used)
    std::array<double, 16> err[2];                 // error rate along the read (16 bins), first and second read
    double rho = 0;                                // distinct fragments per base
    std::array<double, 41> gc;                     // depth factor by GC of the fragment
    double s1 = 0, l1 = 100, s2 = 0, l2 = 2000;    // depth unevenness left over: variances and ranges
    double dup = 0, twin = 0.001; long used = 0;     // share of pairs with ends seen before; chance that a molecule is read once more
    double shiftSd = 0;                            // how much the mean fragment length wanders from place to place
    double temp = 1, lapse = 0; int phantoms = 0, phantomRight = 0;   // honesty, learned on phantom knots
    double cov(double d) const { return s1 * std::exp(-d / l1) + s2 * std::exp(-d / l2); }
    double bias(double g) const { double x = std::max(0.0, std::min(39.999, g * 40)); int i = int(x); return gc[i] + (gc[i + 1] - gc[i]) * (x - i); }
    double oddAt(double T) const { double x = std::max(0.0, std::min(3.999, std::log2(std::max(1.0, T) / 1000))); int i = int(x); return odd[i] + (odd[i + 1] - odd[i]) * (x - i); }
    double errAt(int mate, int pos, int len) const { return err[mate][std::min(15, pos * 16 / std::max(1, len))]; }

    struct Hit { int c = -1, pos = 0, mm = 0; bool rev = false; };
    struct Mapped { Hit a, b; int la = 0, lb = 0; uint32_t id = 0; };
    std::vector<Mapped> mapped;                    // kept for the phantoms
    std::vector<double> runs; double runReads = 0; // lengths of the error-free stretches of all reads: how many clean words of k a read gives
    double cleanWords(int k) const { double s = 0; for (int l = k; l < int(runs.size()); l++) s += runs[l] * (l - k + 1); return runReads > 0 ? s / runReads : 0; }
    std::vector<int> usedContigs;

    bool learn(const std::vector<std::string>& contigs, const std::vector<Pair>& pairs, int threads = 1, size_t maxPairs = 600000, size_t maxBases = 3000000) {
        using namespace detail;
        std::vector<size_t> ord(contigs.size()); std::iota(ord.begin(), ord.end(), 0); ::steady::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return contigs[a].size() > contigs[b].size(); });
        std::vector<Codes> C; std::vector<uint32_t> base; size_t tot = 0; usedContigs.clear(); mapped.clear(); runs.clear(); runReads = 0;
        for (size_t i : ord) { if (contigs[i].size() < 300 || tot > maxBases) break; base.push_back(uint32_t(tot)); C.push_back(enc(contigs[i])); usedContigs.push_back(int(i)); tot += contigs[i].size() + 1; }
        if (C.empty() || pairs.empty()) { why = "no contigs or no pairs"; return false; }
        { std::vector<int> l; for (size_t i = 0; i < pairs.size(); i += 1 + pairs.size() / 5000) l.push_back(int(pairs[i].a.size())); std::nth_element(l.begin(), l.begin() + l.size() / 2, l.end()); readLen = l[l.size() / 2]; }
        Index ix; ix.w = std::min(21, std::max(12, readLen / 2 - 2)); for (size_t i = 0; i < C.size(); i++) ix.add(C[i], base[i]); ix.done();
        auto contigOf = [&](uint32_t p) { return int(std::upper_bound(base.begin(), base.end(), p) - base.begin()) - 1; };
        auto mapOne = [&](const Codes& r, bool rev, Hit& best) { int n = int(r.size()); if (n < ix.w) return; int step = std::max(1, (n - ix.w) / 5); int lim = std::max(2, n / 8);
            for (int o = 0; o + ix.w <= n; o += step) { uint64_t k; if (!seedAt(r, o, ix.w, k)) continue; bool good = false;
                ix.find(k, [&](uint32_t p) { int c = contigOf(p); long q = long(p) - base[c] - o; if (q < 0 || q + n > long(C[c].size())) return true; int m = 0; const uint8_t* g = &C[c][q]; for (int i = 0; i < n && m <= lim; i++) m += g[i] != r[i];
                    if (m <= lim && (best.c < 0 || m < best.mm)) { best.c = c; best.pos = int(q); best.mm = m; best.rev = rev; if (m <= 2) good = true; } return !good; });
                if (good) return; } };
        // subsample by the first bases of both reads, so that twins stay together
        double frac = pairs.size() > maxPairs ? double(maxPairs) / pairs.size() : 1.0;
        auto keep = [&](const Pair& p) { if (frac >= 1) return true; uint64_t x = 1469598103934665603ull; for (int i = 0; i < 12; i++) { x = (x ^ (i < int(p.a.size()) ? p.a[i] : 0)) * 1099511628211ull; x = (x ^ (i < int(p.b.size()) ? p.b[i] : 0)) * 1099511628211ull; } return (Index::mix(x) >> 11) * (1.0 / 9007199254740992.0) < frac; };
        std::unordered_set<uint64_t> seen; double nTot = 0, nDup = 0, sameStrand = 0, availSum = 0, far = 0, both = 0, room = 0, gone = 0;
        const int LC = 5000; std::vector<double> H(LC + 1, 0); std::vector<std::array<uint16_t, 5>> pile(tot); for (auto& x : pile) x.fill(0);
        struct Mid { int c; float m; int L; }; std::vector<Mid> mids; std::vector<std::array<double, 16>> mmc(2), bc(2); for (auto& x : mmc) x.fill(0); for (auto& x : bc) x.fill(0);
        std::vector<std::pair<size_t, Hit>> oneSide;
        // The reads are placed by all threads, some thousand pairs at a time, and counted in their order.
        struct Laid { Codes a, b; Hit ha, hb; }; std::vector<Laid> laid(std::min<size_t>(pairs.size(), 32768)); const size_t some = 256;
        auto lay = [&](size_t i, Laid& x) { const Pair& p = pairs[i]; x.ha = x.hb = Hit(); if (!keep(p)) return; x.a = enc(p.a); x.b = enc(p.b); tidy(x.a, x.b); mapOne(x.a, false, x.ha); if (x.ha.c < 0 || x.ha.mm > 2) mapOne(rc(x.a), true, x.ha);
            if (x.ha.c < 0) return;                                                // enough: read a decides which molecules count
            mapOne(x.b, false, x.hb); if (x.hb.c < 0 || x.hb.mm > 2) mapOne(rc(x.b), true, x.hb); };
        for (size_t i = 0; i < pairs.size(); i++) {
            if (i % laid.size() == 0) { const size_t left = std::min(laid.size(), pairs.size() - i); share((left + some - 1) / some, threads, [&](size_t q) { for (size_t j = q * some; j < std::min(left, (q + 1) * some); j++) lay(i + j, laid[j]); }); }
            const Laid& x = laid[i % laid.size()]; const Codes &a = x.a, &b = x.b; const Hit &ha = x.ha, &hb = x.hb;
            if (ha.c < 0) continue;
            int la = int(a.size()), lb = int(b.size()), cl = int(C[ha.c].size()); int ahead = ha.rev ? ha.pos + la : cl - ha.pos;
            if (hb.c < 0) { if (ahead > 3000) { room++; gone++; } continue; }
            uint64_t key = (uint64_t(ha.c) << 40) ^ (uint64_t(ha.pos + (ha.rev ? la : 0)) << 1 | ha.rev); key = Index::mix(key) ^ ((uint64_t(hb.c) << 40) ^ (uint64_t(hb.pos + (hb.rev ? lb : 0)) << 1 | hb.rev)); nTot++;
            if (!seen.insert(key).second) { nDup++; continue; }
            if (ahead > 3000) room++;
            both++; availSum += std::min(2500, ha.pos) + std::min(2500, cl - ha.pos);
            Mapped M; M.a = ha; M.b = hb; M.la = la; M.lb = lb; M.id = uint32_t(i); mapped.push_back(M);
            if (ha.c != hb.c) { far++; continue; }
            if (ha.rev == hb.rev) { if (std::abs(ha.pos - hb.pos) < 2500) sameStrand++; continue; }
            int L = ha.rev ? ha.pos + la - hb.pos : hb.pos + lb - ha.pos; if (L < std::max(la, lb) || L > LC) continue;
            H[L]++; int left = ha.rev ? hb.pos : ha.pos; mids.push_back({ ha.c, left + 0.5f * L, L });
            for (int q = 0; q < 2; q++) { const Hit& hh = q ? hb : ha; const Codes& r = q ? b : a; int n = int(r.size()), run = 0; runReads++; auto endRun = [&] { if (run) { if (int(runs.size()) <= run) runs.resize(run + 1, 0); runs[run]++; } run = 0; }; for (int t = 0; t < n; t++) { uint8_t g = hh.rev ? 3 - C[hh.c][hh.pos + n - 1 - t] : C[hh.c][hh.pos + t]; int bin = std::min(15, t * 16 / n); bc[q][bin]++; mmc[q][bin] += r[t] != g; if (r[t] != g) endRun(); else run++; auto& pl = pile[base[hh.c] + (hh.rev ? hh.pos + n - 1 - t : hh.pos + t)]; if (pl[4] < 60000) { pl[4]++; if (r[t] != g && r[t] < 4) pl[hh.rev ? 3 - r[t] : r[t]]++; } } endRun(); }
        }
        dup = nTot > 0 ? nDup / nTot : 0; used = long(both); if (mids.size() < 100) { why = "too few pairs on unique contigs"; return false; }
        h = std::max((sameStrand + 0.5) / std::max(1.0, availSum), (far + 0.5) / (2.0 * both * tot)); lost = (gone + 0.5) / (room + 1);
        for (int q = 0; q < 2; q++) for (int t = 0; t < 16; t++) err[q][t] = (mmc[q][t] + 1) / (bc[q][t] + 1000);
        { double e = 0, n0 = 0, k = 0, m1 = 0, m2 = 0; for (int q = 0; q < 2; q++) for (double x : err[q]) e += x / 32; e = std::max(1e-5, e / 3);
          for (auto& x : pile) if (x[4] >= 10) { n0++; int c = std::max(std::max(x[0], x[1]), std::max(x[2], x[3])); double nn = x[4], r = c / nn; if (c < 3 || r <= e) continue; double g = c * std::log(r / e) + (nn - c) * std::log(std::max(1e-9, 1 - r) / (1 - e)); if (g > 12) { k++; m1 += r; m2 += r * r; } }
          trapDen = (k + 0.5) / (n0 + 1e5); m1 = (m1 + 5 * 0.11) / (k + 5); m2 = (m2 + 5 * 0.022) / (k + 5); double v = std::max(1e-4, m2 - m1 * m1), z = std::max(3.0, std::min(40.0, m1 * (1 - m1) / v - 1)); trapA = m1 * z; trapB = (1 - m1) * z; }
        // ---- fragment length law, freed from contig ends and from the floor of glued pairs
        double n = double(mids.size()); std::vector<double> net(LC + 1, 0); double G = 0; for (auto& c : C) G += c.size();
        for (int L = 1; L <= LC; L++) { double av = 0; for (auto& c : C) av += std::max(0.0, double(c.size()) - L); net[L] = av > 0 ? H[L] * G / av : 0; }
        double fl = h * n; std::vector<double> tail(LC + 2, 0); for (int L = LC; L >= 1; L--) tail[L] = tail[L + 1] + H[L];
        Lmax = LC; for (int L = 1; L <= LC; L++) { double ex = fl * (LC - L); if (tail[L] <= ex + 3 * std::sqrt(ex) + 0.0005 * n) { Lmax = L; break; } }
        double m = 0, s = 0, w = 0; for (int L = 1; L <= Lmax; L++) { w += net[L]; m += net[L] * L; } m /= w; for (int L = 1; L <= Lmax; L++) s += net[L] * (L - m) * (L - m); s = std::sqrt(s / w); meanL = m; sdL = std::max(1.0, s);
        double iq; { double c = 0; int q1 = 0, q3 = 0; for (int L = 1; L <= Lmax; L++) { c += net[L]; if (!q1 && c > 0.25 * w) q1 = L; if (!q3 && c > 0.75 * w) { q3 = L; } } iq = std::max(1.0, (q3 - q1) / 1.35); }
        double bw = std::max(0.7, 0.9 * std::min(iq, sdL) * std::pow(n, -0.2)); Lmax = std::min(LC, int(Lmax + 4 * bw + 2)); f.assign(Lmax + 1, 0);
        auto kde = [&](double bw_, double wt) { int R = int(4 * bw_) + 1; std::vector<double> ker(R + 1); double z = 0; for (int i = -R; i <= R; i++) z += std::exp(-0.5 * i * i / (bw_ * bw_)); for (int i = 0; i <= R; i++) ker[i] = std::exp(-0.5 * i * i / (bw_ * bw_)) / z;
            for (int L = 1; L <= Lmax; L++) if (net[L] > 0) for (int d = -R; d <= R; d++) { int x = L + d; if (x < 1) x = 1 - x; if (x >= 1 && x <= Lmax) f[x] += wt * net[L] / w * ker[std::abs(d)]; } };
        kde(bw, 0.97); kde(4 * bw, 0.025); kde(12 * bw, 0.005);
        double sf = 0; for (double x : f) sf += x; for (double& x : f) x /= sf; cdf.assign(Lmax + 1, 0); for (int L = 1; L <= Lmax; L++) cdf[L] = cdf[L - 1] + f[L];
        // ---- pairs nobody can explain, although both reads lie close together
        { std::array<double, 5> bad, all; bad.fill(0.5); all.fill(1); for (auto& q : mapped) if (q.a.c == q.b.c) { int lo = std::min(q.a.pos, q.b.pos), hi = std::max(q.a.pos + q.la, q.b.pos + q.lb), L = q.a.rev ? q.a.pos + q.la - q.b.pos : q.b.pos + q.lb - q.a.pos; bool ok2 = q.a.rev != q.b.rev && L >= std::max(q.la, q.lb) && L <= Lmax; double o = ok2 ? h / (h + f[L]) : 1; for (int t = 0; t < 5; t++) { double T = 1000 << t, w = std::max(0.0, T - (hi - lo)) / T; bad[t] += w * o; all[t] += w; } }
          for (int t = 0; t < 5; t++) odd[t] = bad[t] / all[t]; }
        // ---- depth: level, GC, what is left
        for (int q = 0; q < 5; q++) { int L = 1; while (L < Lmax && cdf[L] < 0.1 + 0.2 * q) L++; Lq[q] = L; }
        const int B = 50; std::vector<std::vector<int>> gps(C.size()); for (size_t c = 0; c < C.size(); c++) { auto& ps = gps[c]; ps.assign(C[c].size() + 1, 0); for (size_t i = 0; i < C[c].size(); i++) ps[i + 1] = ps[i] + (C[c][i] == 1 || C[c][i] == 2); }
        auto gcOf = [&](size_t c, int lo, int hi) { lo = std::max(0, lo); hi = std::min(int(C[c].size()), hi); return double(gps[c][hi] - gps[c][lo]) / std::max(1, hi - lo); };
        std::vector<std::vector<float>> cnt(C.size()), ex(C.size()); for (size_t c = 0; c < C.size(); c++) { int nb = int(C[c].size()) / B; cnt[c].assign(nb, 0); ex[c].assign(nb, 0); for (int b = 0; b < nb; b++) { int x = b * B + B / 2, d = 2 * std::min(x, int(C[c].size()) - x); ex[c][b] = float(B * cdf[std::min(d, Lmax)]); } }
        double sn = 0, se = 0; std::array<double, 41> gn, ge; gn.fill(0); ge.fill(0); for (auto& q : mids) if (q.L <= Lmax) { int b = int(q.m) / B; if (b < int(cnt[q.c].size())) { cnt[q.c][b]++; sn++; gn[int(gcOf(q.c, int(q.m - 0.5f * q.L), int(q.m + 0.5f * q.L)) * 40 + 0.5)]++; } }
        for (size_t c = 0; c < C.size(); c++) for (size_t b = 0; b < cnt[c].size(); b++) { se += ex[c][b]; int x = int(b) * B + B / 2; for (int L : Lq) ge[int(gcOf(c, x - L / 2, x + L / 2) * 40 + 0.5)] += 0.2 * ex[c][b]; } double r0 = sn / se; for (auto& x : ge) x *= r0;
        for (int g = 0; g <= 40; g++) { double a = 0, b = 0; for (int k = 0; k <= 40; k++) { double wt = std::exp(-0.5 * (k - g) * (k - g) / 0.6) + 1e-3 * std::exp(-std::abs(k - g) * 0.7); a += wt * gn[k]; b += wt * ge[k]; } gc[g] = std::max(0.02, (a + 0.02) / (b + 0.02)); }
        sn = se = 0; for (size_t c = 0; c < C.size(); c++) for (size_t b = 0; b < cnt[c].size(); b++) { sn += cnt[c][b]; int x = int(b) * B + B / 2; double g = 0; for (int L : Lq) g += 0.2 * bias(gcOf(c, x - L / 2, x + L / 2)); ex[c][b] *= float(g); se += ex[c][b]; } r0 = sn / se; rho = r0 / frac;
        // distinct end pairs are fewer than molecules; the rest of the repeats are true twins
        { double d = rho, x = rho; for (int it = 0; it < 50; it++) { double y = 0; for (int L = 1; L <= Lmax; L++) y += 2 * (1 - std::exp(-x * f[L] / 2)); if (y <= 0) break; x *= d / y; if (x > 5 * d) break; } double nat = std::min(5.0, x / d); twin = std::min(0.95, std::max(0.0005, 1 - (1 - dup) * nat)); rho = x; }
        const int NL = 60; std::vector<double> cv(NL, 0), cw(NL, 0); // unevenness is judged inside stretches of 4 kb, each at its own level (the level of a place is free anyway)
        for (size_t c = 0; c < C.size(); c++) { int nAll = int(cnt[c].size()), parts = std::max(1, nAll / 80); for (int pt = 0; pt < parts; pt++) { int b0 = int(long(nAll) * pt / parts), nb = int(long(nAll) * (pt + 1) / parts); double pn = 0.5, pe = 0.5 / r0; for (int b = b0; b < nb; b++) { pn += cnt[c][b]; pe += ex[c][b]; } double lev = pn / pe; if (pn < 20) continue; for (int b = b0; b < nb; b++) { double e0 = lev * ex[c][b]; if (ex[c][b] < 0.02 * B) continue; for (int d = 0; d < NL && b + d < nb; d++) { double e1 = lev * ex[c][b + d]; if (e1 <= 0) continue; if (d == 0) { cv[0] += (cnt[c][b] - e0) * (cnt[c][b] - e0) - cnt[c][b]; cw[0] += e0 * e0; } else { cv[d] += (cnt[c][b] - e0) * (cnt[c][b + d] - e1); cw[d] += e0 * e1; } } } } }
        std::vector<double> y(NL, 0); for (int d = 0; d < NL; d++) y[d] = cw[d] > 0 ? std::log1p(std::max(-0.5, std::min(20.0, cv[d] / cw[d]))) : 0;
        double bestE = 1e300; for (double a : { 30., 60., 100., 160., 250., 400. }) for (double b : { 800., 2000., 6000. }) { double aa = 0, ab = 0, bb = 0, ay = 0, by = 0; for (int d = 0; d < NL; d++) { double u = std::exp(-d * B / a), v = std::exp(-d * B / b), wt = d == 0 ? 0.7 : 1; aa += wt * u * u; ab += wt * u * v; bb += wt * v * v; ay += wt * u * y[d]; by += wt * v * y[d]; }
            double det = aa * bb - ab * ab, p1 = (ay * bb - by * ab) / det, p2 = (by * aa - ay * ab) / det; if (p1 < 0) { p1 = 0; p2 = std::max(0.0, by / bb); } if (p2 < 0) { p2 = 0; p1 = std::max(0.0, ay / aa); }
            double e = 0; for (int d = 0; d < NL; d++) { double r = y[d] - p1 * std::exp(-d * B / a) - p2 * std::exp(-d * B / b); e += r * r * (d == 0 ? 0.7 : 1); } if (e < bestE) { bestE = e; s1 = p1; l1 = a; s2 = p2; l2 = b; } }
        s1 += 0.0004;                                                                  // never pretend perfect evenness
        // ---- does the mean length wander along the genome? (variance of window means beyond chance)
        { std::map<std::pair<int, int>, std::array<double, 3>> win; for (auto& q : mids) if (q.L <= Lmax && q.m > Lmax && q.m < C[q.c].size() - Lmax) { auto& x = win[{ q.c, int(q.m) / 400 }]; x[0]++; x[1] += q.L; x[2] += double(q.L) * q.L; }
          double mm = 0, nn = 0, wv = 0, wd = 0; for (auto& e : win) if (e.second[0] >= 3) { nn += e.second[0]; mm += e.second[1]; wv += e.second[2] - e.second[1] * e.second[1] / e.second[0]; wd += e.second[0] - 1; }
          if (wd > 50) { mm /= nn; double v = wv / wd, q = 0, k = 0, n2 = 0; for (auto& e : win) if (e.second[0] >= 3) { double mean = e.second[1] / e.second[0]; q += e.second[0] * (mean - mm) * (mean - mm); k++; n2 += e.second[0] * e.second[0]; } double t2 = (q - (k - 1) * v) / (nn - n2 / nn); shiftSd = std::sqrt(std::max(0.0, t2)); } }
        ok = true; return true;
    }
};

// ------------------------------------------------------------------------------------------------------- one place
struct Options { int maxWalks = 2500; bool depth = true, lengths = true;   // switch off one kind of evidence (only to see what it is worth)
    bool shift = true; int minSeen = 1; double pMisfit = 0.005, pDead = 0.05, pOpen = 0.02, pOpenClosed = 0.002, leak = 1e-3, pCut = 0.05; int cell = 80; bool useCal = true; double pLoose = 0.05, pLetter = 1e-4; std::function<int(const std::string&)> elsewhere; };   // elsewhere: fewest wrong letters when this read is laid on any one piece of the whole graph (either strand); without it more letters are doubted

class Solver {
public:
    typedef detail::Codes Codes;
    const Library& lib; Options opt;
    struct Edge { int to, ov; };
    struct PL { int pid; int off; float e; };                                        // path id, offset of the read start in the path's first node, error weight
    struct PD { std::vector<PL> L[2], R[2]; int ll[2], rl[2]; float bg = 0, bestE = 0; float rest = 0; int restPiece = -1, restOff = 0, t1 = -1, t2 = -1; bool inside = false; int n = 1; float eps = 0; std::vector<int> mine; };   // eps: price of the one misread letter that leads to another way; mine: pieces the pair lies on without it
    int N = 0; std::vector<Codes> seq; std::vector<std::vector<Edge>> suc, pre; std::vector<char> anchor; std::vector<char> ext;     // ext: by piece
    int cell = 100; std::vector<int> cellBase, cellN; int nCells = 0; std::vector<std::vector<int>> paths; std::map<std::vector<int>, int> pathId; std::vector<PD> pd;
    std::vector<char> reachDone; int A = 0, E = 0; std::vector<int> others;   // other anchors, oriented knot side to the right or left
    std::vector<double> fcur, fcdf, warm, lastEta, pieceG;
    typedef std::vector<std::vector<int>> State;                                       // the whole knot solved at once: walk 0 leaves A, the others join the other exits; empty: nobody knows
    struct Scored { State st; double ll = 0, prior = 0; bool done = false, known = false; std::vector<State> todo; double total() const { return ll + prior; } bool hits(int E) const { return !st.empty() && st[0].back() == E; } };
    std::vector<Scored> all; long iters = 0, nscore = 0; bool capped = false; bool hasExt = false, hasLoose = false; int pairsUsed = 0, nPairs = 0;
    Solver(const Library& l, const Options& o) : lib(l), opt(o) {}

    std::vector<std::pair<int, int>> cuts; std::vector<int> orig;                      // long pieces cut in two; piece here -> piece of the caller
    // a long piece with links at both ends is two separate exits: cut it in the middle
    void build(const Place& P0) {
        Place P; P.pieces = P0.pieces; P.links = P0.links; P.A = P0.A; P.E = P0.E; cuts.clear(); orig.resize(P.pieces.size()); std::iota(orig.begin(), orig.end(), 0);
        P.pieces[P.A / 2].anchor = P.pieces[P.E / 2].anchor = true;
        for (size_t i = 0; i < P0.pieces.size(); i++) if (P.pieces[i].anchor) { bool r = false, l = false; for (auto& e : P.links) { r |= e.from == int(2 * i) || e.to == int(2 * i + 1); l |= e.from == int(2 * i + 1) || e.to == int(2 * i); } if (!r || !l) continue;
            int j = int(P.pieces.size()); std::string s = P.pieces[i].seq; size_t h = s.size() / 2; P.pieces[i].seq = s.substr(0, h); P.pieces.push_back({ s.substr(h), true }); orig.push_back(int(i)); cuts.push_back({ int(i), j });        // i keeps the left end, j gets the right end
            for (auto& e : P.links) { if (e.from == int(2 * i)) e.from = 2 * j; if (e.to == int(2 * i + 1)) e.to = 2 * j + 1; } if (P.A == int(2 * i)) P.A = 2 * j; if (P.E == int(2 * i + 1)) P.E = 2 * j + 1; }
        P.pairs = P0.pairs; build2(P); }
    std::vector<int> back(std::vector<int> w) const { for (int& x : w) x = orig[x / 2] * 2 + (x & 1); return w; }
    void build2(const Place& P) {
        using namespace detail; N = int(P.pieces.size()) * 2; seq.resize(N); suc.assign(N, {}); pre.assign(N, {}); anchor.assign(N, 0); A = P.A; E = P.E;
        for (int i = 0; i < N / 2; i++) { seq[2 * i] = enc(P.pieces[i].seq); anchor[2 * i] = anchor[2 * i + 1] = P.pieces[i].anchor; } anchor[A] = anchor[A ^ 1] = anchor[E] = anchor[E ^ 1] = 1;
        std::set<std::pair<int, int>> have; auto addL = [&](int f, int t, int ov) { if (!have.insert({ f, t }).second) return; suc[f].push_back({ t, ov }); pre[t].push_back({ f, ov }); };
        for (auto& l : P.links) { addL(l.from, l.to, l.ov); addL(l.to ^ 1, l.from ^ 1, l.ov); }
        // long anchors: only the part a fragment can see from the knot (plus flank to learn the local depth)
        for (int i = 0; i < N / 2; i++) if (anchor[2 * i]) { bool r = !suc[2 * i].empty(), l = !pre[2 * i].empty(); int keep = (i == A / 2 || i == E / 2) ? lib.Lmax + lib.readLen + 600 : lib.Lmax + lib.readLen; auto& s = seq[2 * i];
            if (int(s.size()) > keep) { cuts.erase(std::remove_if(cuts.begin(), cuts.end(), [&](const std::pair<int, int>& c) { return c.first == i || c.second == i; }), cuts.end()); if (r && !l) s.erase(s.begin(), s.end() - keep); else if (l && !r) s.resize(keep); } }
        for (int i = 0; i < N / 2; i++) seq[2 * i + 1] = rc(seq[2 * i]);
        // pieces that something else than A and E can reach may have copies outside the walk
        ext.assign(N / 2, 0); std::vector<int> st; for (int n = 0; n < N; n++) { bool src = (anchor[n] && n / 2 != A / 2 && n / 2 != E / 2) || (!anchor[n] && (suc[n].empty() || pre[n].empty())); if (src) { hasExt = true; if (!anchor[n]) ext[n / 2] = 1; st.push_back(n); } }
        while (!st.empty()) { int n = st.back(); st.pop_back(); for (int d = 0; d < 2; d++) for (auto& e : d ? pre[n] : suc[n]) if (!anchor[e.to] && !ext[e.to / 2]) { ext[e.to / 2] = 1; st.push_back(e.to); st.push_back(e.to ^ 1); } }
        { size_t t = 0; for (int i = 0; i < N / 2; i++) t += seq[2 * i].size(); cell = std::max(opt.cell, std::min(200, int(t / 70))); }
        cellBase.assign(N / 2, 0); cellN.assign(N / 2, 0); nCells = 0; for (int i = 0; i < N / 2; i++) { cellBase[i] = nCells; cellN[i] = std::max(1, int(seq[2 * i].size() + cell / 2) / cell); nCells += cellN[i]; }
        pieceG.assign(N / 2, 1); for (int i = 0; i < N / 2; i++) { int g = 0; for (auto c : seq[2 * i]) g += c == 1 || c == 2; pieceG[i] = lib.bias(double(g) / seq[2 * i].size()); }
        others.clear(); for (int i = 0; i < N / 2; i++) if (anchor[2 * i] && i != A / 2 && i != E / 2) others.push_back(i);
        way.assign(N, {}); D.assign(N, {}); haveD.assign(N, 0); reachDone.assign(N, 0);
        // fragments that run over a cut say nothing about the knot: find them with the cut healed, and leave them out
        for (auto& c : cuts) { suc[2 * c.first].push_back({ 2 * c.second, 0 }); pre[2 * c.second].push_back({ 2 * c.first, 0 }); suc[2 * c.second + 1].push_back({ 2 * c.first + 1, 0 }); pre[2 * c.first + 1].push_back({ 2 * c.second + 1, 0 }); }
        mapPairs(P);
    }
    struct Raw { std::vector<int> path; int off; int mm; double le; };
    // all placements of a read on the graph with few mismatches
    void place(const Codes& r, int mate, bool rev, const detail::Index& ix, const std::vector<uint32_t>& base, std::vector<Raw>& out) const {
        using namespace detail; out.clear(); int n = int(r.size()); if (n < ix.w) return; double mu = 0; for (int t = 0; t < n; t++) mu += lib.errAt(mate, t, n); int lim = int(std::ceil(mu + 4 * std::sqrt(mu + 0.25) + 2)); lim = std::min(lim, std::max(2, n / 6));
        std::set<std::pair<int, long>> tried; int best = 1 << 20; const int ns = 7;
        auto cost = [&](int t) { int q = rev ? n - 1 - t : t; double e = lib.errAt(mate, q, n); return std::log(e / 3 / (1 - e)); };
        for (int si = 0, last = -1; si < ns; si++) { int o = int(long(n - ix.w) * si / (ns - 1)); if (o == last) continue; last = o; uint64_t k; if (!seedAt(r, o, ix.w, k)) continue;
            ix.find(k, [&](uint32_t p) { int nd = int(std::upper_bound(base.begin(), base.end(), p) - base.begin()) - 1; int no = int(p - base[nd]);
                if (!tried.insert({ nd, long(no) - o }).second) return true;
                // to the left until the read begins, then to the right until it ends
                struct S { std::vector<int> path; int off; int mm; double le; }; std::vector<S> lefts;
                std::function<void(int, int, int, int, double, std::vector<int>&)> goL = [&](int node, int npos, int t, int mm, double le, std::vector<int>& pth) {   // next to compare: read t, node npos
                    while (t >= 0 && npos >= 0) { if (seq[node][npos] != r[t]) { if (++mm > lim) return; le += cost(t); } t--; npos--; }
                    if (t < 0) { if (lefts.size() < 64) lefts.push_back({ std::vector<int>(pth.rbegin(), pth.rend()), npos + 1, mm, le }); return; }
                    for (auto& e : pre[node]) { int np = int(seq[e.to].size()) - e.ov - 1; pth.push_back(e.to); goL(e.to, np, t, mm, le, pth); pth.pop_back(); } };
                std::vector<int> pth{ nd }; goL(nd, no - 1, o - 1, 0, 0, pth);
                for (auto& l : lefts) { std::function<void(int, int, int, int, double, std::vector<int>&)> goR = [&](int node, int npos, int t, int mm, double le, std::vector<int>& q) {
                        int len = int(seq[node].size()); while (t < n && npos < len) { if (seq[node][npos] != r[t]) { if (++mm > lim) return; le += cost(t); } t++; npos++; }
                        if (t >= n) { if (out.size() < 256) out.push_back({ q, l.off, mm, le }); best = std::min(best, mm); return; }
                        for (auto& e : suc[node]) { q.push_back(e.to); goR(e.to, e.ov, t, mm, le, q); q.pop_back(); } };
                    std::vector<int> q = l.path; goR(nd, no, o, l.mm, l.le, q); }
                return true; }); }
        // shortest form of every placement, no doubles
        for (auto& x : out) { size_t s = 0; while (s + 1 < x.path.size()) { int ov = 0; for (auto& e : suc[x.path[s]]) if (e.to == x.path[s + 1]) ov = e.ov; int st = int(seq[x.path[s]].size()) - ov; if (x.off < st) break; x.off -= st; s++; } if (s) x.path.erase(x.path.begin(), x.path.begin() + s);
            while (x.path.size() > 1) { long e = x.off; int ov = 0; for (size_t j = 0; j + 1 < x.path.size(); j++) { for (auto& d : suc[x.path[j]]) if (d.to == x.path[j + 1]) ov = d.ov; e -= long(seq[x.path[j]].size()) - ov; } if (e + n <= ov) x.path.pop_back(); else break; } }
        ::steady::sort(out.begin(), out.end(), [](const Raw& x, const Raw& y) { return x.mm != y.mm ? x.mm < y.mm : x.path != y.path ? x.path < y.path : x.off < y.off; });
        out.erase(std::unique(out.begin(), out.end(), [](const Raw& x, const Raw& y) { return x.off == y.off && x.path == y.path; }), out.end());
        while (!out.empty() && out.back().mm > best + 3) out.pop_back(); if (out.size() > 48) out.resize(48);
    }
    std::vector<Raw> mirror(const std::vector<Raw>& v, int n) const { std::vector<Raw> r = v; for (auto& x : r) { long t = 0; for (size_t i = 0; i < x.path.size(); i++) t += long(seq[x.path[i]].size()) - (i ? ovl(x.path[i - 1], x.path[i]) : 0); x.off = int(t - x.off - n); std::reverse(x.path.begin(), x.path.end()); for (int& q : x.path) q ^= 1; } return r; }
    int intern(const std::vector<int>& p) { auto it = pathId.find(p); if (it != pathId.end()) return it->second; int id = int(paths.size()); paths.push_back(p); pathId[p] = id; return id; }
    // The rest of the genome is thought of as a walker who takes every way out of a piece with the same chance.
    // way[u]: for every later node v and distance (+OFF) from the end of u to the start of v, the chance to go there (first: seen forwards, second: seen backwards)
    static constexpr int OFF = 1024;
    struct Way { int to; std::vector<std::pair<float, float>> p; };
    const std::vector<Way>& wayFrom(int u) {
        if (!reachDone[u]) { reachDone[u] = 1; int M = lib.Lmax + OFF; std::vector<int> id(N, -1); auto& W = way[u]; std::vector<std::vector<int>> at(M + 1);
            auto go = [&](int from, int to, int y, float a, float b) { if (y > M || y < 0) return; if (id[to] < 0) { id[to] = int(W.size()); W.push_back({ to, std::vector<std::pair<float, float>>(M + 1, { 0.f, 0.f }) }); } auto& c = W[id[to]].p[y]; if (c.first == 0) at[y].push_back(to); c.first += a / float(suc[from].size()); c.second += b / float(pre[to].size()); };
            for (auto& e : suc[u]) go(u, e.to, OFF - e.ov, 1, 1);
            for (int y = 0; y <= M; y++) for (size_t i = 0; i < at[y].size(); i++) { int n = at[y][i]; auto c = W[id[n]].p[y]; for (auto& e : suc[n]) go(n, e.to, std::max(y + 1, y + int(seq[n].size()) - e.ov), c.first, c.second); } }
        return way[u]; }
    std::vector<char> weak, onWeak; std::vector<double> onBest; std::vector<int> trapOf, trapPar;      // pairs per piece; for the last state: pairs put down to a letter that is often misread
    void mapPairs(const Place& P) {
        using namespace detail; Index ix; ix.w = std::min(21, std::max(12, lib.readLen / 2 - 2)); std::vector<uint32_t> base; uint32_t tot = 0; for (int n = 0; n < N; n++) { base.push_back(tot); ix.add(seq[n], tot); tot += uint32_t(seq[n].size()) + 1; } ix.done();
        std::map<std::vector<int>, int> seen; pd.clear(); std::vector<Raw> fa, ra, fb, rb;
        reads.clear(); for (auto& p : P.pairs) { if (p.b.empty()) continue; spend(13e-6); Codes a = enc(p.a), b = enc(p.b); tidy(a, b); reads.push_back({ a, b }); int la = int(a.size()), lb = int(b.size());
            place(a, 0, false, ix, base, fa); if (fa.empty()) continue; place(b, 1, false, ix, base, fb); if (fb.empty()) continue; ra = mirror(fa, la); rb = mirror(fb, lb);
            // the same molecule read twice counts once
            { std::vector<int> key; auto put = [&](const std::vector<Raw>& x, const std::vector<Raw>& y, int n) { const Raw* q = nullptr; bool rv = false; if (!x.empty()) q = &x[0]; if (!y.empty() && (!q || y[0].mm < q->mm)) { q = &y[0]; rv = true; } key.push_back(rv); key.push_back(q->path.front()); key.push_back(rv ? q->off + n : q->off); }; put(fa, ra, la); put(fb, rb, lb); auto it = seen.find(key); if (it != seen.end()) { pd[it->second].n++; continue; } seen[key] = int(pd.size()); }
            PD d; d.ll[0] = la; d.rl[0] = lb; d.ll[1] = lb; d.rl[1] = la; double top = -1e300, tb = -1e300; for (auto* v : { &fa, &ra }) for (auto& x : *v) top = std::max(top, x.le); for (auto* v : { &fb, &rb }) for (auto& x : *v) tb = std::max(tb, x.le);
            auto conv = [&](const std::vector<Raw>& v, std::vector<PL>& o, double t) { for (auto& x : v) if (x.le - t > -30) o.push_back({ intern(x.path), x.off, float(std::exp(x.le - t)) }); };
            conv(fa, d.L[0], top); conv(rb, d.R[0], tb); conv(fb, d.L[1], tb); conv(ra, d.R[1], top); d.bg = 1;
            for (auto* v : { &fa, &fb }) { int m0 = 1 << 20; double t0 = v == &fa ? top : tb; for (auto& x : *v) m0 = std::min(m0, x.mm); for (auto& x : *v) if (x.mm > m0 && x.le - t0 > -30) d.eps = std::max(d.eps, float(std::exp((x.le - t0) / (x.mm - m0)))); }
            if (d.eps > 0) { for (int o = 0; o < 2; o++) for (auto* l : { &d.L[o], &d.R[o] }) for (auto& x : *l) if (x.e > 0.99f) for (int q : paths[x.pid]) d.mine.push_back(q / 2); ::steady::sort(d.mine.begin(), d.mine.end()); d.mine.erase(std::unique(d.mine.begin(), d.mine.end()), d.mine.end()); }
            
            pd.push_back(std::move(d)); }
        if (!cuts.empty()) { auto isCut = [&](int u, int v) { for (auto& c : cuts) if ((u == 2 * c.first && v == 2 * c.second) || (u == 2 * c.second + 1 && v == 2 * c.first + 1)) return true; return false; };
            restOf(); std::vector<float> healed; for (auto& d : pd) healed.push_back(d.rest); for (int n = 0; n < N; n++) { auto drop = [&](std::vector<Edge>& v, bool out) { v.erase(std::remove_if(v.begin(), v.end(), [&](const Edge& e) { return out ? isCut(n, e.to) : isCut(e.to, n); }), v.end()); }; drop(suc[n], true); drop(pre[n], false); }
            way.assign(N, {}); reachDone.assign(N, 0); auto over = [&](const std::vector<PL>& v) { for (auto& x : v) { auto& p = paths[x.pid]; for (size_t i = 0; i + 1 < p.size(); i++) if (isCut(p[i], p[i + 1])) return true; } return false; };
            restOf(); size_t k = 0; for (size_t i = 0; i < pd.size(); i++) { auto& d = pd[i]; if (over(d.L[0]) || over(d.R[0]) || over(d.L[1]) || over(d.R[1]) || healed[i] > 20 * d.rest) continue; if (k != i) pd[k] = std::move(pd[i]); k++; } pd.resize(k); }
        else restOf();
        restFlow();
        pairsUsed = int(pd.size()); nPairs = 0; for (auto& d : pd) nPairs += d.n;
        onBest.assign(N / 2, 0); for (auto& d : pd) { std::set<int> b; for (int o = 0; o < 2; o++) for (auto* l : { &d.L[o], &d.R[o] }) for (auto& x : *l) if (x.e > 0.99f) for (int q : paths[x.pid]) b.insert(q / 2); for (int q : b) onBest[q]++; }
        // dead ends that a handful of reads made: broken or folded molecules, not a way of the genome (a copy would show some 2 rho (own length + read length) reads)
        weak.assign(N / 2, 0); for (int n = 0; n < N; n++) if (!anchor[n] && suc[n].empty() != pre[n].empty()) { int ov = 0; for (auto& e : suc[n].empty() ? pre[n] : suc[n]) ov = std::max(ov, e.ov); double full = 2 * lib.rho * (int(seq[n].size()) - ov + lib.readLen); if (onBest[n / 2] <= std::max(3.0, 0.15 * full)) weak[n / 2] = 1; }
        onWeak.assign(pd.size(), 0); for (size_t i = 0; i < pd.size(); i++) { auto& d = pd[i]; for (int o = 0; o < 2; o++) for (auto* l : { &d.L[o], &d.R[o] }) for (auto& x : *l) if (x.e > 0.99f) for (int q : paths[x.pid]) if (weak[q / 2]) onWeak[i] = 1; }
    }
    // what the rest of the genome could do for each pair
    void restOf() {
        for (auto& d : pd) { d.rest = 0; d.restPiece = d.t1 = d.t2 = -1; d.inside = false; double sum = 0, best = 0; for (auto& x : d.L[0]) for (auto& y : d.R[0]) { auto& P0 = paths[x.pid]; auto& Q0 = paths[y.pid]; int p0 = P0.front(), q0 = Q0.front(), mn = std::max(d.ll[0], d.rl[0]);
                std::vector<int> ps(P0.size(), 0); for (size_t i = 0; i + 1 < P0.size(); i++) ps[i + 1] = ps[i] + int(seq[P0[i]].size()) - ovl(P0[i], P0[i + 1]); double lf = 1, lb = 1, rf = 1, rb_ = 1; for (size_t i = 0; i + 1 < P0.size(); i++) { lf /= suc[P0[i]].size(); lb /= pre[P0[i + 1]].size(); } for (size_t i = 0; i + 1 < Q0.size(); i++) { rf /= suc[Q0[i]].size(); rb_ /= pre[Q0[i + 1]].size(); }
                auto add = [&](int L, double fw, double bw) { if (L < mn || L > lib.Lmax || lib.f[L] <= 0) return; int m0 = x.off + L / 2, m1 = y.off + d.rl[0] - L / 2; bool in0 = m0 < int(seq[p0].size()), in1 = m1 >= 0; int node, at; double wt;
                    if (in0) { node = p0; at = m0; wt = fw; } else if (in1) { node = q0; at = std::min(m1, int(seq[q0].size()) - 1); wt = bw; } else if (anchor[p0]) { node = p0; at = int(seq[p0].size()) - 1; wt = fw; } else if (anchor[q0]) { node = q0; at = 0; wt = bw; } else { node = p0; at = int(seq[p0].size()) / 2; wt = std::min(fw, bw); }   // the middle lies on a piece in between: lean on the end whose number of copies is known
                    double b = lib.f[L] * wt * x.e * y.e; sum += b; if (b <= best) return; best = b; d.t1 = d.t2 = -1; for (int k = 0; k < 2; k++) for (int n : k ? Q0 : P0) if (anchor[n]) { int q = n / 2; if (d.t1 < 0 || d.t1 == q) d.t1 = q; else d.t2 = q; }
                    d.restPiece = node < 0 ? -1 : node / 2; d.restOff = node >= 0 && (node & 1) ? int(seq[node].size()) - 1 - at : at; d.inside = P0.size() == 1 && Q0.size() == 1 && p0 == q0 && anchor[p0]; };
                for (size_t i = 0; i < P0.size(); i++) if (P0[i] == q0) { bool same = true; double f2 = lf, b2 = lb; for (size_t t = 0; t < Q0.size(); t++) { if (i + t < P0.size()) same &= P0[i + t] == Q0[t]; else { f2 /= suc[Q0[t - 1]].size(); b2 /= pre[Q0[t]].size(); } } if (same) add(ps[i] + y.off + d.rl[0] - x.off, f2, b2); }
                int e = P0.back(), c = ps.back() + int(seq[e].size()) + y.off + d.rl[0] - x.off - OFF; if (ps.back() + int(seq[e].size()) - x.off <= lib.Lmax + 300) for (auto& w : wayFrom(e)) if (w.to == q0) for (int g = std::max(0, mn - c); g < int(w.p.size()) && g + c <= lib.Lmax; g++) if (w.p[g].first > 0) add(g + c, lf * w.p[g].first * rf, lb * w.p[g].second * rb_); }
            d.rest = float(sum); } }
    // the other half of the same bookkeeping: how many pairs the rest of the genome should give to each piece, by the anchors they touch
    struct Flow { int piece, off, t1, t2; double w; }; std::vector<Flow> flow;
    void restFlow() {
        flow.clear(); std::map<std::array<int, 4>, double> sum; const int Q = 16; std::vector<int> Ls; for (int q = 0; q < Q; q++) { int L = 1; while (L < lib.Lmax && lib.cdf[L] < (q + 0.5) / Q) L++; Ls.push_back(L); } int r = lib.readLen;
        std::vector<int> body(N); for (int n = 0; n < N; n++) { int ov = suc[n].empty() ? 0 : 1 << 20; for (auto& e : suc[n]) ov = std::min(ov, e.ov); body[n] = std::max(1, int(seq[n].size()) - ov); }
        struct NZ { int to, at; float fw, bw; }; std::vector<NZ> nz;
        for (int p0 = 0; p0 < N; p0++) { int len = int(seq[p0].size()), T = body[p0], s0 = anchor[p0] ? std::max(0, len - lib.Lmax) : 0, step = std::max(4, (T - s0) / 40); nz.clear(); for (auto& w : wayFrom(p0)) for (size_t g = 0; g < w.p.size(); g++) if (w.p[g].first > 0) nz.push_back({ w.to, len + int(g) - OFF, w.p[g].first, w.p[g].second });
            for (int s = s0; s < T; s += step) for (int L : Ls) { double w0 = 0.5 * lib.rho * std::min(step, T - s) / Q; int ms = std::max(s, s + L - r); if (ms < T) { if (!anchor[p0]) sum[{ p0 / 2, len / 2, -1, -1 }] += w0; continue; }
                for (auto& z : nz) { int o = ms - z.at; if (o < 0 || o >= body[z.to]) continue; int q0 = z.to, node; double wt; if (s + L / 2 < len) { if (anchor[p0]) continue; node = p0; wt = z.fw; } else if (o + r - L / 2 >= 0) { if (anchor[q0]) continue; node = q0; wt = z.bw; } else if (anchor[p0]) { node = p0; wt = z.fw; } else if (anchor[q0]) { node = q0; wt = z.bw; } else { node = p0; wt = std::min(z.fw, z.bw); }
                    int t1 = anchor[p0] ? p0 / 2 : -1, t2 = anchor[q0] ? q0 / 2 : -1; if (t1 < 0) std::swap(t1, t2); if (t1 == t2) t2 = -1; int off = node == p0 ? len - 1 : 0; if (node & 1) off = int(seq[node].size()) - 1 - off; sum[{ node / 2, anchor[node] ? off : 0, t1, t2 }] += w0 * wt; } } }
        for (auto& e : sum) flow.push_back({ e.first[0], e.first[1], e.first[2], e.first[3], e.second }); }
    std::vector<std::vector<Way>> way;
    int ovl(int u, int v) const { for (auto& e : suc[u]) if (e.to == v) return e.ov; return 0; }
    int cellOf(int node, int off) const { int p = node / 2, len = int(seq[node].size()); if (node & 1) off = len - 1 - off; return cellBase[p] + std::min(cellN[p] - 1, std::max(0, off) / cell); }
    static uint64_t hashWalk(const std::vector<int>& w) { uint64_t h = 1469598103934665603ull; for (int x : w) h = (h ^ uint64_t(x + 1)) * 1099511628211ull; return detail::Index::mix(h); }
    void setShift(double s) { int M = lib.Lmax; fcur.assign(M + 1, 0); fcdf.assign(M + 1, 0); for (int L = 1; L <= M; L++) { double x = L - s; int i = int(std::floor(x)); double u = x - i; double a = i >= 1 && i <= M ? lib.f[i] : 0, b = i + 1 >= 1 && i + 1 <= M ? lib.f[i + 1] : 0; fcur[L] = opt.lengths ? a + (b - a) * u : 1.0 / M; fcdf[L] = fcdf[L - 1] + fcur[L]; } }

    // the same two ends n times: m molecules (Poisson, mean s) and n - m twins; em = expected m
    double twins(int n, double s, double& em) const { if (n > 60) n = 60; double q = lib.twin, lt = std::log(s) + std::log(1 - q) - std::log(q), t = lt, mx = t; double v[64]; v[1] = t; for (int m = 2; m <= n; m++) { t += lt - std::log(double(m)) + std::log(double(n - m + 1) / (m - 1)); v[m] = t; mx = std::max(mx, t); } double z = 0, a = 0; for (int m = 1; m <= n; m++) { double x = std::exp(v[m] - mx); z += x; a += m * x; } em = a / z; return mx + std::log(z); }
    // log likelihood of everything seen and not seen, if the genome takes walk w (w empty: A and E lead elsewhere)
    double score(const State& stt, double giveUp = -1e300) {
        using namespace detail; const int STEP = 8; double rho = lib.rho; int Lm = lib.Lmax;
        struct Seg { int t0, t1; bool cl, cr; }; std::vector<Seg> segs; std::vector<int> nodes, pos, segOf; int cur = 0; std::vector<Codes> ss;
        auto addSeg = [&](const std::vector<int>& v, bool cl, bool cr) { Codes s; int t0 = cur; for (size_t i = 0; i < v.size(); i++) { int ov = 0; if (i) for (auto& e : suc[v[i - 1]]) if (e.to == v[i]) ov = e.ov; nodes.push_back(v[i]); pos.push_back(t0 + int(s.size()) - ov); segOf.push_back(int(segs.size())); s.insert(s.end(), seq[v[i]].begin() + ov, seq[v[i]].end()); }
            segs.push_back({ t0, t0 + int(s.size()), cl, cr }); cur = t0 + int(s.size()) + 4 * Lm + 10000; ss.push_back(std::move(s)); };
        bool open = stt.empty(), loose = open || hasLoose; std::vector<char> tied(N / 2, 0); for (auto& w : stt) if (w.size() == 1 && anchor[w[0]]) loose = true; else { addSeg(w, true, true); tied[w[0] / 2] = tied[w.back() / 2] = 1; }
        auto alone = [&](int p) { addSeg({ 2 * p }, suc[2 * p].empty() == false ? pre[2 * p].empty() : false, suc[2 * p].empty()); };
        if (!tied[A / 2]) alone(A / 2); if (!tied[E / 2]) alone(E / 2); for (int p : others) if (!tied[p]) alone(p);
        // cells along every walk (the rate runs in straight lines from one cell centre to the next), what each should give, GC
        struct Cell { int seg, x, piece, off, id; }; std::vector<Cell> pc; std::vector<double> X, cg; std::vector<std::vector<int>> cAt(segs.size()); std::vector<std::vector<float>> tAt(segs.size()); std::vector<int> aloneCell(N / 2, -1); size_t ni = 0; std::vector<std::vector<int>> gps(segs.size());
        for (size_t s = 0; s < segs.size(); s++) { auto& S = ss[s]; int T = int(S.size()); auto& ps = gps[s]; ps.assign(T + 1, 0); for (int i = 0; i < T; i++) ps[i + 1] = ps[i] + (S[i] == 1 || S[i] == 2); int nb = (T + STEP - 1) / STEP; cAt[s].resize(nb); tAt[s].resize(nb); while (ni < nodes.size() && segOf[ni] < int(s)) ni++; size_t j = ni; int nc = std::max(1, (T + cell / 2) / cell), c0 = int(pc.size());
            for (int c = 0; c < nc; c++) { int m = std::min(T - 1, int((c + 0.5) * T / nc)), g = segs[s].t0 + m; size_t q = ni; while (q + 1 < nodes.size() && segOf[q + 1] == int(s) && pos[q + 1] <= g) q++; int off = g - pos[q]; if (nodes[q] & 1) off = int(seq[nodes[q]].size()) - 1 - off; pc.push_back({ int(s), m, nodes[q] / 2, off, cellOf(nodes[q] & ~1, off) }); X.push_back(0); cg.push_back(1); }
            if (ni < nodes.size() && segOf[ni] == int(s) && (ni + 1 == nodes.size() || segOf[ni + 1] != int(s))) aloneCell[nodes[ni] / 2] = c0; (void)j;
            for (int b = 0; b < nb; b++) { int m = std::min(T - 1, b * STEP + STEP / 2); double u = std::max(0.0, std::min(nc - 1.0, double(m) * nc / T - 0.5)); int ci = std::min(int(u), std::max(0, nc - 2)), c = c0 + ci; float tt = nc > 1 ? float(u - ci) : 0.f; double gb = 0; for (int L : lib.Lq) { int lo = std::max(0, m - L / 2), hi = std::min(T, m + L / 2 + 1); gb += 0.2 * lib.bias(double(ps[hi] - ps[lo]) / (hi - lo)); } int d = Lm; if (segs[s].cl) d = std::min(d, 2 * m); if (segs[s].cr) d = std::min(d, 2 * (T - m)); double wd = std::min(STEP, T - b * STEP); cAt[s][b] = c; tAt[s][b] = tt; double x = rho * wd * gb * fcdf[std::max(0, d)]; X[c] += x * (1 - tt); if (tt > 0) X[c + 1] += x * tt; cg[tt > 0.5f ? c + 1 : c] = gb; } }
        int nP = int(pc.size());
        // where every known path lies in this genome
        static thread_local std::vector<std::vector<int>> at; at.assign(paths.size(), {}); std::vector<std::vector<int>> occ(N); for (size_t i = 0; i < nodes.size(); i++) occ[nodes[i]].push_back(int(i));
        for (size_t q = 0; q < paths.size(); q++) { auto& p = paths[q]; for (int i : occ[p[0]]) { bool okp = true; for (size_t t = 1; t < p.size(); t++) if (i + t >= nodes.size() || nodes[i + t] != p[t] || segOf[i + t] != segOf[i]) { okp = false; break; } if (okp) at[q].push_back(pos[i]); } }
        // a read inside an overlap has two names for one position; a tail read of a node without that successor is fine too
        int nX = N / 2, tot = nP + nX; struct En { int c; double w; }; static thread_local std::vector<std::pair<int, int>> rng; static thread_local std::vector<En> ent; static thread_local std::vector<double> bgv; rng.clear(); ent.clear(); bgv.clear(); double trapLL = 0; std::vector<int> mult(N / 2, 0); for (int q : nodes) mult[q / 2]++; std::vector<double> tm(N / 2, 0), tg(N / 2, 0); trapOf.assign(pd.size(), -1); trapPar.assign(N / 2, -1);
        double chim = 0.5 * rho * lib.h; auto foreign = [&](int t1, int t2) { return open ? !((t1 == A / 2 && t2 == E / 2) || (t1 == E / 2 && t2 == A / 2)) : !(t1 >= 0 && tied[t1]) && !(t2 >= 0 && tied[t2]); };
        for (size_t di = 0; di < pd.size(); di++) { auto& d = pd[di]; int e0 = int(ent.size()); float onWalk = 0;
            for (int o = 0; o < 2; o++) if (!d.L[o].empty() && !d.R[o].empty()) { static thread_local std::vector<std::pair<int, float>> xs, ys; xs.clear(); ys.clear(); for (auto& x : d.L[o]) for (int b : at[x.pid]) xs.push_back({ b + x.off, x.e }); if (xs.empty()) continue; for (auto& y : d.R[o]) for (int b : at[y.pid]) ys.push_back({ b + y.off, y.e }); if (ys.empty()) continue;
                if (xs.size() > 1) { ::steady::sort(xs.begin(), xs.end()); xs.erase(std::unique(xs.begin(), xs.end(), [](auto& a, auto& b) { return a.first == b.first; }), xs.end()); } if (ys.size() > 1) { ::steady::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end(), [](auto& a, auto& b) { return a.first == b.first; }), ys.end()); }
                int mn = std::max(d.ll[o], d.rl[o]); for (auto& x : xs) for (auto& y : ys) { int L = y.first + d.rl[o] - x.first; if (L < mn || L > Lm) continue; int s = 0; while (s + 1 < int(segs.size()) && x.first >= segs[s + 1].t0) s++; int b = (x.first + L / 2 - segs[s].t0) / STEP; if (b >= int(cAt[s].size())) b = int(cAt[s].size()) - 1; int u0 = x.first - segs[s].t0; double wt = 0.5 * rho * fcur[L] * x.second * y.second * lib.bias(double(gps[s][u0 + L] - gps[s][u0]) / L); if (wt <= 0) continue; onWalk = std::max(onWalk, x.second * y.second); int c = cAt[s][b]; double tt = tAt[s][b]; auto add = [&](int q, double z) { if (z <= 0) return; for (size_t k = e0; k < ent.size(); k++) if (ent[k].c == q) { ent[k].w += z; return; } ent.push_back({ q, z }); }; add(c, wt * (1 - tt)); add(c + 1, wt * tt); } }
            if (onWalk > 0 && onWalk < 0.99f && d.eps > 0) { int alt = -1; for (int q : d.mine) if (!mult[q] && (alt < 0 || onBest[q] > onBest[alt])) alt = q;
                if (alt >= 0) { if (trapPar[alt] < 0) for (int o = 0; o < 2; o++) for (auto* l : { &d.L[o], &d.R[o] }) for (auto& x : *l) if (x.e < 0.99f && !at[x.pid].empty()) for (int q : paths[x.pid]) if (!std::binary_search(d.mine.begin(), d.mine.end(), q / 2)) trapPar[alt] = q / 2;
                    if (trapPar[alt] >= 0) { trapOf[di] = alt; tm[alt]++; tg[alt] -= std::log(d.eps); } } }
            double bg = chim; if (onWeak[di]) bg += 0.5 * rho * d.rest * std::max(0.005, lib.lost); if (d.rest > 0 && !d.inside) { bool okr = foreign(d.t1, d.t2);
                if (okr) { double r = 0.5 * rho * d.rest; if (d.restPiece >= 0 && anchor[2 * d.restPiece]) { int c = aloneCell[d.restPiece]; if (c >= 0) { int T = int(seq[2 * d.restPiece].size()), nc = std::max(1, (T + cell / 2) / cell); c += std::min(nc - 1, int(double(d.restOff) * nc / T)); ent.push_back({ c, r * cg[c] }); } } else if (d.restPiece >= 0 && loose) ent.push_back({ nP + d.restPiece, r * pieceG[d.restPiece] }); else if (d.restPiece >= 0) bg += r * pieceG[d.restPiece] * opt.leak; else bg += r; } }
            rng.push_back({ e0, int(ent.size()) }); bgv.push_back(bg); }
        // one letter that is often misread explains all the pairs that name the same side branch better than so many separate mistakes
        { std::vector<double> rate(N / 2, 0); for (int q = 0; q < N / 2; q++) if (tm[q] > 0) { double m = tm[q], rest = onBest[trapPar[q]], al = lib.trapA, be = lib.trapB, rr = (m + al) / (m + rest + al + be); auto lb = [](double x, double y) { return std::lgamma(x) + std::lgamma(y) - std::lgamma(x + y); }; if (m > rest) continue; double c = std::log(lib.trapDen / 3) + lb(al + m, be + rest) - lb(al, be) - m * std::log(rr); if (c + m * std::log(rr) + tg[q] > 0) { rate[q] = rr; trapLL += c; } }
          for (size_t i = 0; i < pd.size(); i++) if (trapOf[i] >= 0) { double rr = rate[trapOf[i]]; if (rr <= pd[i].eps) { if (rr <= 0) trapOf[i] = -1; continue; } for (int k = rng[i].first; k < rng[i].second; k++) if (ent[k].c < nP) ent[k].w *= rr / pd[i].eps; } }
        X.resize(tot, 0);
        if (loose) for (auto& f : flow) if (foreign(f.t1, f.t2)) { if (!anchor[2 * f.piece]) X[nP + f.piece] += f.w * pieceG[f.piece]; else if (aloneCell[f.piece] >= 0) { int T = int(seq[2 * f.piece].size()), nc = std::max(1, (T + cell / 2) / cell), c = aloneCell[f.piece] + std::min(nc - 1, int(double(f.off) * nc / T)); X[c] += f.w * cg[c]; } }
        // latent log depth of each cell: Gaussian field with the learned unevenness, integrated out (Laplace)
        std::vector<int> act, idx(tot, -1); for (int c = 0; c < tot; c++) if (X[c] > 0) { idx[c] = int(act.size()); act.push_back(c); } int n = int(act.size()); std::vector<double> K(size_t(n) * n, 0);
        // half of the unevenness belongs to the sequence (all copies share it), half to the position (every copy has its own)
        for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) { int a = act[i], b = act[j]; double k = 0; if (a < nP && b < nP) { auto& u = pc[a]; auto& v = pc[b]; if (u.seg == v.seg) k += (freeLevel ? std::exp(-std::abs(u.x - v.x) / 400.0) : 1.0) + 0.5 * covHere(std::abs(u.x - v.x)); if (u.piece == v.piece) k += 0.5 * covHere(std::abs(u.off - v.off)); if (a == b) k += opt.depth ? 1e-3 : 4.0; if (flatLevel) k = a == b ? 1 + 1e-6 : 1; } else if (a == b) k = open ? 2.0 : 4.0; K[size_t(i) * n + j] = K[size_t(j) * n + i] = k; }
        auto sid = [&](int c) { return c < nP ? pc[c].id : nCells + (c - nP); };
        std::vector<double> eta(n, 0), a(n, 0), r(n), B, hs(n); double sumX = 0; for (int i = 0; i < n; i++) sumX += X[act[i]]; double e0 = std::log(std::max(0.3, double(nPairs)) / sumX); e0 = std::max(-6.0, std::min(6.0, e0)); warm.resize(nCells + nX, 1e9); for (int i = 0; i < n; i++) { double w = warm[sid(act[i])]; eta[i] = w < 1e8 ? w : e0; } double llBest = -1e300;
        double val = 0; spend(4e-4); for (int it = 0; it < 40; it++) { spend(1.7e-10 * n * n * n + 2.7e-9 * double(ent.size()) + 1.2e-8 * double(pd.size()));
            std::fill(r.begin(), r.end(), 0.0); double ll = 0; static thread_local std::vector<double> ex; ex.resize(n); for (int i = 0; i < n; i++) ex[i] = std::exp(eta[i]);
            for (size_t i = 0; i < rng.size(); i++) { double s = bgv[i]; for (int k = rng[i].first; k < rng[i].second; k++) { int c = idx[ent[k].c]; if (c >= 0) s += ent[k].w * ex[c]; } double em = 1; if (pd[i].n == 1) ll += std::log(s); else ll += twins(pd[i].n, s, em); for (int k = rng[i].first; k < rng[i].second; k++) { int c = idx[ent[k].c]; if (c >= 0) r[c] += em * ent[k].w * ex[c] / s; } }
            double q = 0; for (int i = 0; i < n; i++) { ll -= X[act[i]] * ex[i]; q += a[i] * eta[i]; } double now = ll - 0.5 * q; 
            // Newton step (complete-data curvature)
            for (;;) { B.assign(size_t(n) * n, 0); for (int i = 0; i < n; i++) hs[i] = std::sqrt(X[act[i]] * ex[i]); for (int i = 0; i < n; i++) { for (int j = 0; j < i; j++) B[size_t(i) * n + j] = hs[i] * K[size_t(i) * n + j] * hs[j]; B[size_t(i) * n + i] = 1 + hs[i] * hs[i] * K[size_t(i) * n + i]; } if (chol(B, n)) break; return -1e300; }
            double ld = 0; for (int i = 0; i < n; i++) ld += std::log(B[size_t(i) * n + i]);
            if (it > 0) { val = now - ld + trapLL; if (it > 1 && val + 8 * std::max(0.0, now - llBest) < giveUp - 25) break; if (it > 2 && std::fabs(now - llBest) < 2e-3) break;  } llBest = now; iters++;
            std::vector<double> bb(n), t(n); for (int i = 0; i < n; i++) bb[i] = hs[i] * hs[i] * eta[i] + r[i] - hs[i] * hs[i]; for (int i = 0; i < n; i++) { double s = 0; for (int j = 0; j < n; j++) s += K[size_t(i) * n + j] * bb[j]; t[i] = hs[i] * s; } cholSolve(B, n, t); std::vector<double> an(n), en(n); for (int i = 0; i < n; i++) an[i] = bb[i] - hs[i] * t[i]; double mx = 0; for (int i = 0; i < n; i++) { double s = 0; for (int j = 0; j < n; j++) s += K[size_t(i) * n + j] * an[j]; en[i] = s; mx = std::max(mx, std::fabs(s - eta[i])); }
            double sc = mx > 2 && it > 0 ? 2 / mx : 1; for (int i = 0; i < n; i++) { eta[i] += sc * (en[i] - eta[i]); a[i] += sc * (an[i] - a[i]); } }
        lastU = 0; if (junk) junk->clear(); for (size_t i = 0; i < rng.size(); i++) { double q = bgv[i]; for (int k = rng[i].first; k < rng[i].second; k++) { int c = idx[ent[k].c]; if (c >= 0) q += ent[k].w * std::exp(eta[c]); } lastU += bgv[i] / q; if (junk) junk->push_back(bgv[i] / q); }
        lastCg.assign(nCells + nX, 1.0); for (int c = 0; c < nP; c++) lastCg[pc[c].id] = cg[c]; if (dbg) { dbg->clear(); for (size_t i = 0; i < rng.size(); i++) { double q = bgv[i]; for (int k = rng[i].first; k < rng[i].second; k++) { int c = idx[ent[k].c]; if (c >= 0) q += ent[k].w * std::exp(eta[c]); } dbg->push_back(std::log(q)); } double q = 0, x = 0; for (int i = 0; i < n; i++) { q += a[i] * eta[i]; x += X[act[i]] * std::exp(eta[i]); } dbg->push_back(-x); dbg->push_back(-0.5 * q); dbg->push_back(val); dbg->push_back(n); }
        lastEta.assign(nCells + nX, 1e9); for (int i = 0; i < n; i++) lastEta[sid(act[i])] = eta[i]; nscore++;
        return val;
    }

    // ----------------------------------------------------------------------------------------------- the search
    void neighbours(const std::vector<int>& w, std::set<std::vector<int>>& out, size_t cap) const {
        int n = int(w.size()); auto put = [&](std::vector<int> v) { if (out.size() < cap && v != w) out.insert(std::move(v)); };
        for (int len = 1; len < n; len++) for (int i = 0; i + len < n; i++) { int j = i + len; if (w[i] == w[j]) { std::vector<int> v(w.begin(), w.begin() + i); v.insert(v.end(), w.begin() + j, w.end()); put(v); v.assign(w.begin(), w.begin() + j); v.insert(v.end(), w.begin() + i, w.end()); put(v); }
                if (w[i] == (w[j] ^ 1)) { std::vector<int> v = w; std::reverse(v.begin() + i, v.begin() + j + 1); for (int k = i; k <= j; k++) v[k] ^= 1; put(v); } }
        // exchange two stretches with the same ends, or copy one over the other
        std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> seg; for (int i = 0; i < n; i++) for (int j = i + 1; j < n && j <= i + 8; j++) seg[{ w[i], w[j] }].push_back({ i, j });
        for (auto& s : seg) for (size_t x = 0; x < s.second.size(); x++) for (size_t y = x + 1; y < s.second.size(); y++) { auto [i, j] = s.second[x]; auto [k, l] = s.second[y]; if (out.size() >= cap * 2 / 3) break; std::vector<int> p(w.begin() + i, w.begin() + j + 1), q(w.begin() + k, w.begin() + l + 1); if (p == q) continue;
                auto make = [&](const std::vector<int>& a, const std::vector<int>& b) { std::vector<int> v(w.begin(), w.begin() + i); v.insert(v.end(), a.begin(), a.end()); if (j <= k) { v.insert(v.end(), w.begin() + j + 1, w.begin() + std::max(j + 1, k)); if (k > j) v.insert(v.end(), b.begin(), b.end()); else v.insert(v.end(), b.begin() + 1, b.end()); v.insert(v.end(), w.begin() + l + 1, w.end()); put(std::move(v)); } };
                make(q, p); make(q, q); make(p, p); }
        // detours: any short other way between two nodes of the walk
        for (int i = 0; i + 1 < n; i++) { std::vector<std::vector<int>> st{ { w[i] } }; size_t head = 0; while (head < st.size() && st.size() < 60) { auto p = st[head++]; if (p.size() > 1) for (int j = 0; j < n && j <= i + 6; j++) if (w[j] == p.back()) { std::vector<int> v(w.begin(), w.begin() + i); v.insert(v.end(), p.begin(), p.end()); v.insert(v.end(), w.begin() + j + 1, w.end()); put(std::move(v)); } if (p.size() < 6) for (auto& e : suc[p.back()]) if (!anchor[e.to] || e.to == w.back()) { auto q = p; q.push_back(e.to); st.push_back(q); } } }
    }
    std::vector<double>*dbg = nullptr, *junk = nullptr, lastCg; double lastU = 0;
    double topSoFar = -1e300; int capLeft = 0; bool freeLevel = false; bool flatLevel = false;   // flatLevel (TesserACT): one depth for the whole place, so that only the pairs tell two solutions apart
    // Two solutions made of the same pieces, differing only in who is joined to whom: the pairs have to tell them apart. Without this, a small difference
    // of depth between the ends decides at repeats that no fragment spans (the depth inside one genome wanders more than the law learned from it says).
    static std::vector<int> contents(const State& s) { std::vector<int> v; for (auto& w : s) for (int n : w) v.push_back(n / 2); ::steady::sort(v.begin(), v.end()); return v; }
    int levelled = 0; void byPairs(double T0) { levelled = 0; int top = -1; for (size_t i = 0; i < all.size(); i++) if (!all[i].st.empty() && (top < 0 || all[i].total() > all[top].total())) top = int(i); if (top < 0) return; auto c = contents(all[top].st); double t = all[top].total(); std::vector<size_t> o;
        for (size_t i = 0; i < all.size(); i++) if (int(i) != top && !all[i].st.empty() && all[i].total() > t - T0 && all[i].st[0] != all[top].st[0] && contents(all[i].st) == c) o.push_back(i); if (o.empty()) return; ::steady::sort(o.begin(), o.end(), [&](size_t x, size_t y) { return all[x].total() > all[y].total(); }); if (o.size() > 40) o.resize(40);
        freeLevel = true; double f = score(all[top].st) + all[top].prior; for (size_t i : o) { double d = f - (score(all[i].st) + all[i].prior), keep = std::max(0.0, d) + 1; if (t - all[i].total() > keep) { all[i].ll += t - keep - all[i].total(); levelled++; } } freeLevel = false; }
    // how uneven this very place may be: as the library, somewhat more, or with a hole or peak of its own (factor on the learned variance, own variance, prior)
    struct Wild { double mul, add, p; }; const Wild wild[3] = { { 1, 0, 0.90 }, { 3, 0.1, 0.07 }, { 6, 1.0, 0.03 } }; int mood = 0;
    double covHere(double d) const { return wild[mood].mul * lib.cov(d) + (wild[mood].add > 0 ? wild[mood].add * std::exp(-d / 300) : 0); } std::vector<int> ports; std::vector<char> port, deadEnd;      // port[n]: a walk may start with n (its way out into the knot)
    static std::vector<int> flip(const std::vector<int>& w) { std::vector<int> v(w.rbegin(), w.rend()); for (int& x : v) x ^= 1; return v; }
    double walkPrior(const std::vector<int>& w) const { double p = 0; for (size_t i = 0; i + 1 < w.size(); i++) p -= 0.5 * (std::log(double(std::max<size_t>(1, suc[w[i]].size()))) + std::log(double(std::max<size_t>(1, pre[w[i + 1]].size())))); if (deadEnd[w[0]]) p += std::log(opt.pDead); if (deadEnd[w.back() ^ 1]) p += std::log(opt.pDead); return p; }
    static void normal(State& s) { for (size_t i = 1; i < s.size(); i++) { auto f = flip(s[i]); if (f < s[i]) s[i] = f; } if (s.size() > 2) ::steady::sort(s.begin() + 1, s.end()); }
    uint64_t hashState(const State& s) const { uint64_t h = 99; for (auto& w : s) h = detail::Index::mix(h * 31 + hashWalk(w)); return h; }
    std::unordered_set<uint64_t> seenS;
    int minAlone = 0; double pLone = 0;            // exits without a partner beyond what cannot be avoided cost as much as an open place
    int alone(const State& s) const { int c = 0; for (auto& w : s) c += w.size() == 1 && (port[w[0]] || port[w[0] ^ 1]); return c; }
    int minBlind = 0; int blind(const State& s) const { int c = 0; for (auto& w : s) if (w.size() > 1) c += !port[w[0]] + !port[w.back() ^ 1]; return c; }   // walk ends in the middle of nowhere
    bool tryState(State s) { normal(s); if (!seenS.insert(hashState(s)).second) return false; if (int(all.size()) >= capLeft) { capped = true; return false; } setShift(0); Scored x; for (auto& w : s) x.prior += walkPrior(w); x.prior += pLone * std::max(0, alone(s) - minAlone) + std::log(opt.pDead) * std::max(0, blind(s) - minBlind); x.st = std::move(s); x.ll = score(x.st, topSoFar - x.prior); if (x.total() > topSoFar) { topSoFar = x.total(); warm = lastEta; } all.push_back(std::move(x)); return true; }
    // what we do not know about the place itself is integrated out for everything still in the race:
    // how uneven it is, and by how much the mean fragment length wanders here
    void refine() { int v0 = mood; double t0 = topSoFar; std::vector<size_t> o; for (size_t i = 0; i < all.size(); i++) if (all[i].total() > t0 - 14) o.push_back(i); ::steady::sort(o.begin(), o.end(), [&](size_t x, size_t y) { return all[x].total() > all[y].total(); }); size_t cap = 300; double low = 1e300;
        for (size_t k = 0; k < o.size(); k++) { auto& s = all[o[k]]; if (k >= cap) { s.ll = std::min(s.ll, low); continue; } std::vector<double> v; double gain = 0; setShift(0); for (int k = 0; k < 3; k++) { mood = k; v.push_back((k == v0 ? s.ll : score(s.st)) + std::log(wild[k].p)); } mood = v0;
            if (opt.shift && lib.shiftSd >= 0.3) { std::vector<double> g; for (int q = -2; q <= 2; q++) { double z = q * 0.9; setShift(z * lib.shiftSd); g.push_back((q ? score(s.st) - s.ll : 0) - 0.5 * z * z); } gain = detail::logSum(g) - 1.02; } s.ll = detail::logSum(v) + gain; low = std::min(low, s.ll); } setShift(0); }
    // go and see a piece nobody has visited yet, by the shortest ways there and back
    std::vector<std::vector<int>> D; std::vector<char> haveD;
    const std::vector<int>& distTo(int goal) { if (!haveD[goal]) { haveD[goal] = 1; auto& d = D[goal]; d.assign(N, 1 << 20); std::vector<int> q{ goal }; d[goal] = 0; for (size_t h = 0; h < q.size(); h++) for (auto& e : pre[q[h]]) if (d[e.to] > d[q[h]] + 1) { d[e.to] = d[q[h]] + 1; if (!anchor[e.to]) q.push_back(e.to); } } return D[goal]; }
    void visit(const std::vector<int>& w, const std::vector<int>& p, std::set<std::vector<int>>& out, size_t top = 8) {
        int x = p.front(), y = p.back(), n = int(w.size()); auto& dx = distTo(x); const int INF = 1 << 20; std::vector<int> dy(n, INF); for (int j = 0; j < n; j++) if (!anchor[w[j]] || j + 1 == n || w[j] == y) dy[j] = w[j] == y ? 0 : distTo(w[j])[y];
        std::vector<std::array<int, 3>> best; for (int i = 0; i < n; i++) if (dx[w[i]] < INF) { int f = -1, b = -1; for (int j = 0; j < n; j++) if (dy[j] < INF) { if (dy[j] == 0 && dx[w[i]] == 0) { best.push_back({ 0, i, j }); continue; } int& q = j >= i ? f : b; if (q < 0 || dy[j] < dy[q]) q = j; } if (f >= 0) best.push_back({ dx[w[i]] + dy[f], i, f }); if (b >= 0) best.push_back({ dx[w[i]] + dy[b], i, b }); }
        ::steady::sort(best.begin(), best.end()); auto go = [&](std::vector<int>& v, int goal) { auto& d = distTo(goal); while (v.back() != goal) { int b = -1; for (auto& e : suc[v.back()]) if ((!anchor[e.to] || e.to == goal) && (b < 0 || d[e.to] < d[b])) b = e.to; if (b < 0 || d[b] >= INF || v.size() > 200) return false; v.push_back(b); } return true; };
        for (size_t k = 0, made = 0; k < best.size() && made < top; k++) { std::vector<int> v(w.begin(), w.begin() + best[k][1] + 1); if (!go(v, x)) continue; v.insert(v.end(), p.begin() + 1, p.end()); if (!go(v, w[best[k][2]])) continue; v.insert(v.end(), w.begin() + best[k][2] + 1, w.end()); if (v != w && out.insert(std::move(v)).second) made++; } }
    static bool contains(const std::vector<int>& w, const std::vector<int>& p) { return std::search(w.begin(), w.end(), p.begin(), p.end()) != w.end(); }
    // what reads say and the present solution cannot: paths of unexplained reads that no walk contains
    std::vector<std::vector<int>> missing(const State& s, size_t top) {
        std::map<int, double> t; setShift(0); std::vector<double> u; junk = &u; score(s); junk = nullptr; if (u.size() != pd.size()) return {}; std::vector<signed char> in(paths.size(), -1); auto has = [&](int q) { if (in[q] < 0) { in[q] = 0; auto f = flip(paths[q]); for (auto& w : s) if (contains(w, paths[q]) || contains(w, f)) { in[q] = 1; break; } } return in[q] == 1; };
        for (size_t i = 0; i < pd.size(); i++) if (u[i] > 0.5) { auto& d = pd[i]; for (auto* v : { &d.L[0], &d.R[0], &d.L[1], &d.R[1] }) { bool any = false; for (auto& x : *v) any |= x.e > 0.5 && has(x.pid); if (!any) for (auto& x : *v) if (x.e > 0.5) t[x.pid] += u[i] / v->size(); } }
        std::vector<std::pair<double, int>> o; for (auto& e : t) o.push_back({ e.second, e.first }); ::steady::sort(o.rbegin(), o.rend()); std::vector<std::vector<int>> r; for (size_t i = 0; i < o.size() && i < top; i++) if (o[i].first > 0.4) r.push_back(paths[o[i].second]); return r; }
    // two walks through the same piece: they may have taken each other's way on; or exchanged / copied a stretch
    void crossings(const State& s, std::vector<State>& out, size_t cap) const {
        for (size_t i = 0; i < s.size(); i++) for (size_t j0 = i + 1; j0 < s.size(); j0++) for (int f = 0; f < 2; f++) { const auto& u = s[i]; auto v = f ? flip(s[j0]) : s[j0]; std::vector<std::pair<int, int>> c; for (int a = 0; a < int(u.size()); a++) for (int b = 0; b < int(v.size()); b++) if (u[a] == v[b]) c.push_back({ a, b });
            auto put = [&](std::vector<int> x, std::vector<int> y) { if (out.size() < cap) { State t = s; t[i] = std::move(x); t[j0] = std::move(y); out.push_back(std::move(t)); } };
            for (auto& p : c) { std::vector<int> x(u.begin(), u.begin() + p.first), y(v.begin(), v.begin() + p.second); x.insert(x.end(), v.begin() + p.second, v.end()); y.insert(y.end(), u.begin() + p.first, u.end()); if (x != u) put(x, y); }
            for (auto& p : c) for (auto& q : c) if (q.first > p.first && q.second > p.second && q.first - p.first <= 8 && q.second - p.second <= 8) { std::vector<int> a(u.begin() + p.first, u.begin() + q.first), b(v.begin() + p.second, v.begin() + q.second); if (a == b) continue; auto x = u, y = v; x.erase(x.begin() + p.first, x.begin() + q.first); x.insert(x.begin() + p.first, b.begin(), b.end()); y.erase(y.begin() + p.second, y.begin() + q.second); y.insert(y.begin() + p.second, a.begin(), a.end()); put(x, y); put(x, v); put(u, y); } } }
    std::vector<int> shortest(int from, int goal) { auto& d = distTo(goal); std::vector<int> p; if (d[from] >= (1 << 20)) return p; p.push_back(from); while (p.back() != goal && p.size() < 60) { int b = -1; for (auto& e : suc[p.back()]) if ((e.to == goal || !anchor[e.to]) && d[e.to] < (1 << 20) && (b < 0 || d[e.to] < d[b])) b = e.to; if (b < 0) return {}; p.push_back(b); } if (p.back() != goal) p.clear(); return p; }
    // A walk led by the reads: at every fork ask each group of fragments that began the same way on the walk so far where they go on.
    // A way out that a group never takes, although it takes others, is probably wrong here. Good for copies that differ by few letters.
    struct Clue { int i; char o, side; int e, t; }; std::vector<std::vector<Clue>> byNode; std::vector<std::vector<int>> endsAt; std::vector<double> seenOn;
    void prepareGuide() {
        byNode.assign(N, {}); endsAt.assign(N, {}); seenOn.assign(N, 0); for (size_t p = 0; p < paths.size(); p++) endsAt[paths[p].back()].push_back(int(p));
        for (size_t i = 0; i < pd.size(); i++) for (int o = 0; o < 2; o++) for (int sd = 0; sd < 2; sd++) { auto& v = sd ? pd[i].R[o] : pd[i].L[o]; for (size_t e = 0; e < v.size(); e++) if (v[e].e > 0.99f) { auto& p = paths[v[e].pid]; for (size_t t = 0; t < p.size(); t++) { byNode[p[t]].push_back({ int(i), char(o), char(sd), int(e), int(t) }); if (e == 0) seenOn[p[t]]++; } } } }
    std::vector<int> guided(int from, std::mt19937& rg, double heat) {
        std::vector<int> w, st; std::vector<std::vector<int>> at(paths.size()); std::vector<int> used(N, 0); auto fits = [&](const std::vector<int>& p, size_t n) { if (n > w.size()) return false; for (size_t i = 0; i < n; i++) if (w[w.size() - n + i] != p[i]) return false; return true; };
        auto add = [&](int n) { st.push_back(w.empty() ? 0 : st.back() + int(seq[w.back()].size()) - ovl(w.back(), n)); w.push_back(n); used[n]++; for (int p : endsAt[n]) if (fits(paths[p], paths[p].size())) at[p].push_back(st[w.size() - paths[p].size()]); }; add(from);
        while (w.size() < 120) { int u = w.back(); auto& S = suc[u]; if (S.empty()) return {}; int pick = 0; if (S.size() > 1) { std::map<uint64_t, std::vector<double>> g; 
                for (size_t c = 0; c < S.size(); c++) { int n = S[c].to, pc = st.back() + int(seq[u].size()) - S[c].ov; for (auto& y : byNode[n]) { auto& d = pd[y.i]; auto& e = (y.side ? d.R[int(y.o)] : d.L[int(y.o)])[y.e]; auto& p = paths[e.pid]; if (!fits(p, y.t)) continue;
                        if (y.t > 0) { uint64_t h = 7; for (int q = 0; q < y.t; q++) h = detail::Index::mix(h * 31 + p[q]); auto& v = g[h]; v.resize(S.size(), 0); v[c]++; }
                        if (y.side) { int rs = (y.t ? st[w.size() - y.t] : pc) + e.off + d.rl[int(y.o)]; for (auto& x : d.L[int(y.o)]) if (x.e > 0.99f) { bool ok = false; for (int a : at[x.pid]) { int L = rs - a - x.off; ok |= L >= std::max(d.ll[int(y.o)], d.rl[int(y.o)]) && L <= lib.Lmax && lib.f[L] > 0.02 / lib.Lmax; } if (ok) { auto& v = g[detail::Index::mix(uint64_t(x.pid) + 1) | 1]; v.resize(S.size(), 0); v[c]++; } } } } }
                std::vector<double> z(S.size(), 0); for (auto& e : g) { double sum = 0; for (double x : e.second) sum += x; for (size_t c = 0; c < S.size(); c++) if (e.second[c] < 0.03 * sum) z[c] -= 0.5 * std::min(sum, 20.0); }
                double best = -1e300; for (size_t c = 0; c < S.size(); c++) { double v = z[c] / heat + 0.5 * std::log((seenOn[S[c].to] + 1) / (used[S[c].to] + 1.0)) - std::log(-std::log((rg() % 1000000 + 0.5) / 1000001.0)); if (v > best) { best = v; pick = int(c); } } }
            int n = S[pick].to; add(n); if (anchor[n] || (suc[n].empty() && deadEnd[n ^ 1])) return w; }
        return {}; }
    // the same side branch taken everywhere instead of its sister: in one walk, or in all of them
    void swaps(const State& s, std::vector<State>& out) const {
        std::set<std::pair<int, int>> todo; for (auto& w : s) for (size_t i = 1; i + 1 < w.size(); i++) for (auto& e : suc[w[i - 1]]) if (e.to != w[i] && !anchor[e.to]) for (auto& g : suc[e.to]) if (g.to == w[i + 1]) todo.insert(w[i] & 1 ? std::make_pair(w[i] ^ 1, e.to ^ 1) : std::make_pair(w[i], e.to));
        auto turn = [&](std::vector<int>& w, int x, int y) { int c = 0; for (size_t i = 1; i + 1 < w.size(); i++) { int z = w[i] == x ? y : w[i] == (x ^ 1) ? y ^ 1 : -1; if (z >= 0 && linked(w[i - 1], z) && linked(z, w[i + 1])) { w[i] = z; c++; } } return c; };
        for (auto& p : todo) { if (out.size() > 600) break; State all1 = s; int total = 0, walks = 0, least = 0; for (size_t i = 0; i < s.size(); i++) { State t = s; int c = turn(t[i], p.first, p.second); if (!c) continue; turn(all1[i], p.first, p.second); total += c; walks++; least = std::max(least, c); if (c > 1) out.push_back(std::move(t)); } if (walks > 1 && total > least) out.push_back(std::move(all1)); } }
    // two sister branches and several copies: deal the copies out anew, as many to each sister as the reads say
    void deal(const State& s, std::vector<State>& out, size_t cap) const {
        std::set<std::pair<int, int>> todo; for (auto& w : s) for (size_t i = 1; i + 1 < w.size(); i++) for (auto& e : suc[w[i - 1]]) if (e.to != w[i] && !anchor[e.to] && linked(e.to, w[i + 1])) { int x = w[i], y = e.to; if (x & 1) { x ^= 1; y ^= 1; } if (x > y) { std::swap(x, y); if (x & 1) { x ^= 1; y ^= 1; } } todo.insert({ x, y }); }
        for (auto& p : todo) { int x = p.first, y = p.second; std::vector<std::array<int, 3>> at; int now = 0; for (size_t q = 0; q < s.size(); q++) for (size_t i = 1; i + 1 < s[q].size(); i++) { int z = s[q][i], o = z == x ? y : z == (x ^ 1) ? y ^ 1 : z == y ? x : z == (y ^ 1) ? x ^ 1 : -1; if (o < 0 || !linked(s[q][i - 1], o) || !linked(o, s[q][i + 1])) continue; bool isY = z / 2 == y / 2; if (isY && (z == y) != ((o == x))) continue; now += isY; at.push_back({ int(q), int(i), isY }); }
            int m = int(at.size()); if (m < 2 || m > 10) continue; double share = (onBest[y / 2] + 0.5) / (onBest[x / 2] + onBest[y / 2] + 1); int j = std::max(0, std::min(m, int(share * m + 0.5))); int made = 0;
            for (int d = 0; d < 3 && made < 60; d++) { int want = d == 0 ? j : d == 1 ? j - 1 : j + 1; if (want < 0 || want > m) continue; for (int mask = 0; mask < (1 << m) && made < 60; mask++) { int c = 0, ch = 0; for (int b = 0; b < m; b++) { bool isY = mask >> b & 1; c += isY; ch += isY != bool(at[b][2]); } if (c != want || ch < 2) continue; if (d && ch > 2) continue; State t = s; for (int b = 0; b < m; b++) if (bool(mask >> b & 1) != bool(at[b][2])) { int& z = t[at[b][0]][at[b][1]]; z = z == x ? y : z == (x ^ 1) ? y ^ 1 : z == y ? x : x ^ 1; } if (out.size() >= cap) return; out.push_back(std::move(t)); made++; } } } }
    // whole copies in another order: exchange two stretches that both run from one visit of a piece to a later visit
    void reorder(const State& s, std::vector<State>& out, size_t cap) const {
        for (size_t q = 0; q < s.size(); q++) { auto& w = s[q]; int n = int(w.size()); std::set<std::vector<int>> seen; std::map<int, std::vector<int>> occ; for (int i = 0; i < n; i++) occ[w[i]].push_back(i);
            for (auto& e : occ) { auto& v = e.second; int m = int(v.size()); if (m < 3 || m > 12) continue; for (int a = 0; a < m; a++) for (int b = a + 1; b < m; b++) for (int c = b; c < m; c++) for (int d = c + 1; d < m; d++) { std::vector<int> t(w.begin(), w.begin() + v[a]); t.insert(t.end(), w.begin() + v[c], w.begin() + v[d]); t.insert(t.end(), w.begin() + v[b], w.begin() + v[c]); t.insert(t.end(), w.begin() + v[a], w.begin() + v[b]); t.insert(t.end(), w.begin() + v[d], w.end()); if (t == w || !seen.insert(t).second) continue; if (out.size() >= cap) return; State z = s; z[q] = std::move(t); out.push_back(std::move(z)); } } } }
    bool linked(int u, int v) const { for (auto& e : suc[u]) if (e.to == v) return true; return false; }
    // exits left alone: tie two of them together, or let one take over the end of another walk (whose beginning may go to a second lonely exit)
    void connect(const State& s, std::vector<State>& out, size_t cap) {
        std::vector<int> lone; std::vector<size_t> at; for (size_t i = 0; i < s.size(); i++) if (s[i].size() == 1) { int n = s[i][0]; if (!port[n]) n ^= 1; if (port[n]) { lone.push_back(n); at.push_back(i); } } if (lone.empty()) return;
        auto put = [&](size_t i, size_t z, size_t j, std::vector<int> x, std::vector<int> y) { State t; for (size_t q = 0; q < s.size(); q++) if (q != i && q != z && q != j) t.push_back(s[q]); if (!x.empty()) t.push_back(std::move(x)); if (!y.empty()) t.push_back(std::move(y));
            for (size_t q = 0; q < t.size(); q++) { if (t[q].back() == (A ^ 1)) t[q] = flip(t[q]); if (t[q][0] == A) { std::swap(t[0], t[q]); if (out.size() < cap) out.push_back(std::move(t)); return; } } };
        const size_t none = size_t(-1); for (size_t i = 0; i < lone.size(); i++) { for (size_t z = i + 1; z < lone.size(); z++) { auto p = shortest(lone[i], lone[z] ^ 1); if (!p.empty()) put(at[i], at[z], none, p, {}); }
            for (size_t j = 0; j < s.size(); j++) if (s[j].size() > 2) for (int f = 0; f < 2; f++) { auto u = f ? flip(s[j]) : s[j]; std::vector<std::pair<int, int>> c; for (int a = 1; a + 1 < int(u.size()); a++) { int d = distTo(u[a])[lone[i]]; if (d < (1 << 20)) c.push_back({ d, a }); } ::steady::sort(c.begin(), c.end()); if (c.size() > 6) c.resize(6);
                for (auto& q : c) { auto x = shortest(lone[i], u[q.second]); if (x.empty()) continue; x.insert(x.end(), u.begin() + q.second + 1, u.end()); put(at[i], none, j, x, { u[0] });
                    for (size_t z = 0; z < lone.size(); z++) if (z != i) { std::vector<std::pair<int, int>> e; auto& d = distTo(lone[z] ^ 1); for (int b = 0; b + 1 < int(u.size()); b++) if (d[u[b]] < (1 << 20)) e.push_back({ d[u[b]], b }); ::steady::sort(e.begin(), e.end()); if (e.size() > 4) e.resize(4); for (auto& g : e) { auto y = shortest(u[g.second], lone[z] ^ 1); if (y.empty()) continue; y.insert(y.begin(), u.begin(), u.begin() + g.second); put(at[i], at[z], j, x, y); } } } } } }
    // chance that some piece of the right walk was never read and is therefore missing in the graph (score(s) must have run just before)
    // Reads never saw a word of the right walk and the graph lacks it: how likely? A long single-copy piece whose way on was read has no
    // other way on, so a gap can only sit where a copy leaves or enters a repeated piece. While every exit is joined, one gap is not
    // enough: the copy that leaves the graph must come back somewhere else through a second one. An exit that stays alone near our walk
    // says that at least one gap (or a second version of the genome) is really there.
    int loose = 0;                                  // exits without partner that lead to our walk
    double holeRisk(const State& s) {
        loose = 0; if (s.empty()) return 0; std::vector<int> mult(N / 2, 0); for (auto& w : s) for (int n : w) mult[n / 2]++; std::vector<int> ovs; for (int n = 0; n < N; n++) for (auto& e : suc[n]) ovs.push_back(e.ov); if (ovs.empty()) return 0; std::nth_element(ovs.begin(), ovs.begin() + ovs.size() / 2, ovs.end()); int k = ovs[ovs.size() / 2] + 1; double words = lib.cleanWords(k), sd = std::sqrt(lib.s1);
        if (!(words > 0)) { double e = 0; for (int q = 0; q < 2; q++) for (double x : lib.err[q]) e += x / 32; words = std::pow(1 - e, k) * std::max(0, lib.readLen - k + 1); }
        double risk = 0; for (auto& w : s) for (size_t i = 0; i < w.size(); i++) { int n = w[i], len = int(seq[n].size()); if (mult[n / 2] < 2) continue; for (int side = 0; side < 2; side++) { if (side ? i + 1 == w.size() : i == 0) continue; int c = cellOf(n, side ? len - 1 : 0); double eta = c < int(lastEta.size()) && lastEta[c] < 1e8 ? lastEta[c] : 0, r = 2 * lib.rho * lastCg[c] * std::exp(eta), pr = 0; static const double z[3] = { -1.732, 0, 1.732 }, wz[3] = { 1. / 6, 2. / 3, 1. / 6 };
                for (int q = 0; q < 3; q++) { double lam = r * words * std::exp(z[q] * sd), t = std::exp(-lam), cum = t; for (int j = 1; j < opt.minSeen; j++) { t *= lam / j; cum += t; } pr += wz[q] * cum; } risk += std::min(1.0, r * k) * pr; } }
        risk = 1 - std::exp(-risk);
        std::vector<char> on(N, 0); for (int n : s[0]) on[n] = on[n ^ 1] = 1; std::vector<char> joined(N, 0); for (auto& w : s) if (w.size() > 1) joined[w[0]] = joined[w.back() ^ 1] = 1;
        for (int n = 0; n < N; n++) if ((port[n] || (deadEnd[n] && !weak[n / 2])) && !joined[n] && !on[n]) { std::vector<int> q{ n }; std::vector<char> seen(N, 0); seen[n] = 1; bool hit = false; for (size_t h = 0; h < q.size() && !hit; h++) for (auto& e : suc[q[h]]) { if (on[e.to]) { hit = true; break; } if (!anchor[e.to] && !seen[e.to]) { seen[e.to] = 1; q.push_back(e.to); } } loose += hit; }
        return loose ? std::min(1.0, risk + opt.pLoose) : risk * risk; }
    // Does every letter of the walk stand? All reads are laid on the walks of the state; where many of them carry the same other letter, either
    // the machine misreads that place (one strand as a rule, its own law of rates) or one of the copies differs and the graph lost it.
    std::vector<std::array<Codes, 2>> reads; std::vector<Doubt> doubt;
    double letters(const State& s) {
        using namespace detail; doubt.clear(); if (s.empty()) return 0; std::vector<int> mult(N / 2, 0); for (auto& w : s) for (int n : w) mult[n / 2]++; struct At { int p, o; bool rev; }; std::vector<Codes> T; std::vector<std::vector<At>> org; std::vector<uint32_t> base; size_t tot = 0; int from0 = 0, to0 = 0;
        for (auto& w : s) { Codes t; std::vector<At> g; for (size_t i = 0; i < w.size(); i++) { int n = w[i], len = int(seq[n].size()), ov = i ? ovl(w[i - 1], n) : 0, st = int(t.size()) - ov; if (T.empty() && i == 1) from0 = st; if (T.empty() && i + 1 == w.size()) to0 = int(t.size()); t.insert(t.end(), seq[n].begin() + ov, seq[n].end()); g.resize(t.size(), At{ -1, 0, false }); for (int x = 0; x < len; x++) { At& a = g[st + x]; if (a.p < 0 || mult[n / 2] > mult[a.p] || (mult[n / 2] == mult[a.p] && n / 2 < a.p)) a = At{ n / 2, n & 1 ? len - 1 - x : x, bool(n & 1) }; } } base.push_back(uint32_t(tot)); tot += t.size() + 1; T.push_back(std::move(t)); org.push_back(std::move(g)); }
        Index ix; ix.w = std::min(21, std::max(12, lib.readLen / 2 - 2)); for (size_t i = 0; i < T.size(); i++) ix.add(T[i], base[i]); ix.done(); struct Pile { int n[2] = { 0, 0 }, c[2][4] = { { 0, 0, 0, 0 }, { 0, 0, 0, 0 } }; }; std::vector<std::vector<Pile>> pile(N / 2); for (int p = 0; p < N / 2; p++) if (mult[p]) pile[p].resize(seq[2 * p].size());
        std::vector<std::pair<uint32_t, bool>> cand; struct Lay { std::vector<std::pair<uint32_t, bool>> best; int bm = 0; Codes rr[2]; }; auto textOf = [&](uint32_t p) { return int(std::upper_bound(base.begin(), base.end(), p) - base.begin()) - 1; };
        for (auto& pr : reads) { Lay two[2]; for (int z = 0; z < 2; z++) { auto& r0 = pr[z]; auto& l = two[z]; int n = int(r0.size()); if (n < ix.w) continue; cand.clear(); l.rr[0] = r0; l.rr[1] = rc(r0); for (int d = 0; d < 2; d++) { int step = std::max(1, (n - ix.w) / 6); for (int o = 0; o + ix.w <= n; o += step) { uint64_t k; if (!seedAt(l.rr[d], o, ix.w, k)) continue; int m = 0; ix.find(k, [&](uint32_t p) { if (int(p) >= o) cand.push_back({ p - o, bool(d) }); return ++m < 60; }); } }
                ::steady::sort(cand.begin(), cand.end()); cand.erase(std::unique(cand.begin(), cand.end()), cand.end()); int lim = std::max(3, n / 12); l.bm = lim + 1; for (auto& c : cand) { int t = textOf(c.first); size_t q = c.first - base[t]; if (q + n > T[t].size()) continue; int m = 0; const uint8_t* g = &T[t][q]; for (int i = 0; i < n && m <= l.bm; i++) m += g[i] != l.rr[c.second][i]; if (m < l.bm) { l.bm = m; l.best.clear(); } if (m == l.bm && m <= lim) l.best.push_back(c); } }
            // a read that fits better somewhere else in the graph is at home there - unless its mate stands on a single-copy piece of ours, at the right distance
            bool away[2] = { false, false }; if (opt.elsewhere) for (int z = 0; z < 2; z++) if (!two[z].best.empty() && two[z].bm > 0) { std::string w; for (uint8_t c : pr[z]) w += "ACGTN"[c]; away[z] = opt.elsewhere(w) < two[z].bm; }
            for (int z = 0; z < 2; z++) if (away[z] && !away[!z] && two[!z].best.size() == 1) { auto& c = two[!z].best[0]; int t = textOf(c.first), q = int(c.first - base[t]), n = int(two[!z].rr[0].size()); if (org[t][q].p < 0 || mult[org[t][q].p] != 1 || mult[org[t][q + n - 1].p] != 1) continue; for (auto& d : two[z].best) if (textOf(d.first) == t && d.second != c.second) { int q2 = int(d.first - base[t]), n2 = int(two[z].rr[0].size()), L = c.second ? q + n - q2 : q2 + n2 - q; if (L >= std::max(n, n2) && L <= lib.Lmax) { auto keep = d; two[z].best.assign(1, keep); away[z] = false; break; } } }
            for (int z = 0; z < 2; z++) if (!two[z].best.empty() && !away[z]) { auto& best = two[z].best; int n = int(pr[z].size()), t0 = textOf(best[0].first); size_t q0 = best[0].first - base[t0]; auto& R = two[z].rr[best[0].second];
                for (int i = 0; i < n; i++) { const At& a = org[t0][q0 + i]; int st = int(best[0].second) ^ int(a.rev); if (R[i] == T[t0][q0 + i]) { pile[a.p][a.o].n[st]++; continue; } if (R[i] > 3) continue; bool same = true; for (size_t b = 1; b < best.size() && same; b++) { int t = textOf(best[b].first); const At& y = org[t][best[b].first - base[t] + i]; same = y.p == a.p && y.o == a.o; } if (!same) continue; auto& l = pile[a.p][a.o]; l.n[st]++; l.c[st][a.rev ? 3 - R[i] : R[i]]++; } } }
        double e = 0; for (int q = 0; q < 2; q++) for (double x : lib.err[q]) e += x / 32; e = std::max(1e-5, e / 3); auto lbb = [](double m, double n, double a, double b) { return std::lgamma(m + a) + std::lgamma(n - m + b) - std::lgamma(n + a + b) + std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b); }; double good = 1; std::set<std::pair<int, int>> seen;
        for (int x = from0; x < to0; x++) { const At& a = org[0][x]; if (a.p < 0 || !seen.insert({ a.p, a.o }).second) continue; auto& l = pile[a.p][a.o]; for (int z = 0; z < 4; z++) { double c[2] = { double(l.c[0][z]), double(l.c[1][z]) }, n[2] = { double(l.n[0]), double(l.n[1]) }, C = c[0] + c[1], M = n[0] + n[1]; if (C < 3 || C < 0.06 * M) continue;
                auto pl = [&](int q) { return c[q] * std::log(e) + (n[q] - c[q]) * std::log(1 - e); }; std::vector<double> h0{ pl(0) + pl(1) }, h1; double lt = std::log(lib.trapDen); for (int q = 0; q < 2; q++) h0.push_back(lt + std::log(0.4) + lbb(c[q], n[q], lib.trapA, lib.trapB) + pl(!q)); h0.push_back(lt + std::log(0.2) + lbb(c[0], n[0], lib.trapA, lib.trapB) + lbb(c[1], n[1], lib.trapA, lib.trapB));
                int m = std::max(1, mult[a.p]); std::vector<double> qs{ 1.0 / (m + 1), 0.95 }; for (int j = 1; j < m; j++) qs.push_back(double(j) / m); for (double q : qs) h1.push_back(std::log(opt.pLetter / qs.size()) + lbb(C, M, 20 * q, 20 * (1 - q))); double A0 = logSum(h0), A1 = logSum(h1), p = 1 / (1 + std::exp(std::max(-500.0, std::min(500.0, A0 - A1)))); if (p > 1e-3) doubt.push_back({ orig.empty() ? a.p : orig[a.p], a.o, "ACGT"[z], int(M), int(C), p, l.n[0], l.c[0][z] }); good *= 1 - p; } }
        return 1 - good; }
    // How many pairs does the walk leave unexplained? Reads that fit it but for one letter, and all name the same side branch, are put down
    // to a letter the machine likes to misread there - unless their number looks more like that of one more copy.
    // Only pairs that could say something about this walk count: both reads face the knot, near enough for one molecule, and one lies on the walk.
    int relevant = 0;
    double unexplained(const State& s) {
        std::vector<char> on(N, 0); for (int n : s[0]) on[n] = on[n ^ 1] = 1; relevant = 0; std::vector<char> rel(pd.size(), 0); for (size_t i = 0; i < pd.size(); i++) { auto& d = pd[i]; for (int o = 0; o < 2 && !rel[i]; o++) for (auto& x : d.L[o]) if (x.e > 0.99f) for (auto& y : d.R[o]) if (y.e > 0.99f && !rel[i]) { auto &P = paths[x.pid], &Q = paths[y.pid]; int n = P.front(), m = Q.back(); bool t = false; for (int q : P) t |= on[q]; for (int q : Q) t |= on[q]; if (!t) continue; int far = 1 << 20, dn = 0, dm = 0; if (anchor[n]) dn = suc[n].empty() ? far : int(seq[n].size()) - x.off; if (anchor[m]) { int at = y.off + d.rl[o]; for (size_t k = 0; k + 1 < Q.size(); k++) at -= int(seq[Q[k]].size()) - ovl(Q[k], Q[k + 1]); dm = pre[m].empty() ? far : at; } if (dn + dm <= lib.Lmax + 2 * lib.readLen / 3) rel[i] = 1; } relevant += rel[i]; }
        std::vector<double> j; junk = &j; setShift(0); score(s); junk = nullptr; if (j.size() != pd.size()) return lastU; std::vector<int> mult(N / 2, 0); for (auto& w : s) for (int n : w) mult[n / 2]++; std::vector<double> cnt(N / 2, 0), group(N / 2, 0); std::vector<int> par(N / 2, -1); double u = 0;
        std::vector<std::vector<std::array<int, 2>>> at(paths.size()); std::vector<char> known(paths.size(), 0); auto where = [&](int pid) -> const std::vector<std::array<int, 2>>& { auto& v = at[pid]; if (known[pid]) return v; known[pid] = 1; auto& p = paths[pid]; for (size_t q = 0; q < s.size(); q++) { auto& w = s[q]; int pos = 0; for (size_t n = 0; n < w.size(); n++) { if (n) pos += int(seq[w[n - 1]].size()) - ovl(w[n - 1], w[n]); if (n + p.size() <= w.size() && std::equal(p.begin(), p.end(), w.begin() + n)) v.push_back({ int(q), pos }); } } return v; };
        for (size_t i = 0; i < pd.size(); i++) { auto& d = pd[i]; std::set<int> best; for (int o = 0; o < 2; o++) for (auto* l : { &d.L[o], &d.R[o] }) for (auto& x : *l) if (x.e > 0.99f) for (int n : paths[x.pid]) best.insert(n / 2); for (int b : best) cnt[b] += 1; if (onWeak[i]) continue; if (i < trapOf.size() && trapOf[i] >= 0) { group[trapOf[i]] += 1; par[trapOf[i]] = trapPar[trapOf[i]]; continue; } if (!rel[i]) continue; if (j[i] < 0.02) { u += j[i]; continue; }
            int alt = -1, partner = -1; for (int b : best) if (!mult[b]) alt = b; if (alt >= 0) for (int o = 0; o < 2 && partner < 0; o++) for (auto& x : d.L[o]) for (auto& y : d.R[o]) for (auto& p : where(x.pid)) for (auto& q : where(y.pid)) if (p[0] == q[0] && partner < 0) { int L = q[1] + y.off + d.rl[o] - p[1] - x.off; if (L < std::max(d.ll[o], d.rl[o]) || L > lib.Lmax) continue; for (int pid : { x.pid, y.pid }) for (int n : paths[pid]) if (!best.count(n / 2)) partner = n / 2; }
            if (partner < 0) u += j[i]; else { group[alt] += j[i]; par[alt] = partner; } }
        // is it a letter often misread (its own law of rates) or a copy that no walk of ours has (one part in mult + 1)?
        auto lbb = [](double m, double n, double a, double b) { return std::lgamma(m + a) + std::lgamma(n - m + b) - std::lgamma(n + a + b) + std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b); };
        for (int p = 0; p < N / 2; p++) if (group[p] > 0) { double n = group[p] + cnt[par[p]], q = 1.0 / (std::max(1, mult[par[p]]) + 1), miss = std::log(opt.pMisfit) + lbb(group[p], n, 20 * q, 20 * (1 - q)), trap = std::log(std::min(1.0, 1000 * lib.trapDen)) + lbb(group[p], n, lib.trapA, lib.trapB); u += group[p] / (1 + std::exp(std::min(500.0, trap - miss))); }
        return u; }
    // more unexplained pairs than glued ones can be: something is wrong with every walk we know
    // log odds fits : does not fit; negative binomial (shape 2) round the expected number of glued pairs against "could be anything"
    double expectU = 0;
    double misfit(double u, const State& s) { double T = 0; for (auto& w : s) for (int n : w) T += seq[n].size(); double m = expectU = 0.1 + relevant * lib.oddAt(T / std::max<size_t>(1, s.size())), k = std::floor(u + 0.5), r = 2, a = std::lgamma(k + r) - std::lgamma(r) - std::lgamma(k + 1) + r * std::log(r / (r + m)) + k * std::log(m / (r + m)); if (k <= m) return 9; double b = -std::log((k + 2) * std::log((std::max<double>(relevant, 30) + 3) / 3)); return std::min(9.0, a - b); }   // a wrong walk may leave any number, from a few to all of them
    Answer run() {
        all.clear(); capped = false; mood = 0; capLeft = opt.maxWalks; topSoFar = -1e300; warm.clear(); seenS.clear(); std::mt19937 rg(12345);
        port.assign(N, 0); deadEnd.assign(N, 0); for (int n = 0; n < N; n++) { if (anchor[n]) { if (!suc[n].empty()) port[n] = 1; } else if (pre[n].empty() && !suc[n].empty()) deadEnd[n] = 1; } port[A] = 1; port[E ^ 1] = 1; ports.clear(); for (int n = 0; n < N; n++) if (port[n] && n != A) ports.push_back(n);
        // shortest way from everywhere to every exit
        auto dist = [&](int goal) { std::vector<int> d(N, 1 << 20); std::vector<int> q{ goal }; d[goal] = 0; for (size_t h = 0; h < q.size(); h++) for (auto& e : pre[q[h]]) if (d[e.to] > d[q[h]] + 1) { if (anchor[e.to]) { d[e.to] = d[q[h]] + 1; continue; } d[e.to] = d[q[h]] + 1; q.push_back(e.to); } return d; };
        std::map<int, std::vector<int>> toPort; toPort[E] = dist(E); for (int n : ports) toPort[n ^ 1] = dist(n ^ 1); std::vector<std::vector<int>> toDead; std::vector<int> deadGoal; for (int n = 0; n < N; n++) if (deadEnd[n]) { toDead.push_back(dist(n ^ 1)); deadGoal.push_back(n ^ 1); }
        hasLoose = !deadGoal.empty();
        // start: random pairings of the exits, random or shortest walks between them
        auto walkTo = [&](int from, int goal, const std::vector<int>& d, bool rnd) { std::vector<int> p{ from }; while (p.back() != goal && p.size() < 80) { std::vector<int> c; int bd = 1 << 20; for (auto& e : suc[p.back()]) if (d[e.to] < (1 << 20) && (!anchor[e.to] || e.to == goal)) bd = std::min(bd, d[e.to]); if (bd >= (1 << 20)) return std::vector<int>(); for (auto& e : suc[p.back()]) if (d[e.to] < (1 << 20) && (!anchor[e.to] || e.to == goal) && (rnd || d[e.to] == bd)) c.push_back(e.to); p.push_back(c[rg() % c.size()]); } if (p.back() != goal) return std::vector<int>(); return p; };
        int nStart = ports.size() <= 1 ? 12 : 24 + 8 * int(ports.size()); std::vector<State> starts; for (int k = 0; k < nStart; k++) { State few; for (int turn = 0; turn < 6; turn++) { std::vector<int> P = ports; ::ts::steady::shuffle(P, rg); std::vector<char> used(P.size(), 0); State s; bool rnd = k % 3 == 2;
            auto join = [&](int from, bool toE) { std::vector<size_t> o(P.size()); std::iota(o.begin(), o.end(), 0); if (toE) std::stable_sort(o.begin(), o.end(), [&](size_t a, size_t b) { return (P[a] == (E ^ 1)) > (P[b] == (E ^ 1)); }); for (size_t q : o) if (!used[q] && P[q] != from) { int goal = P[q] ^ 1; auto& d = toPort[goal]; if (d[from] >= (1 << 20)) continue; auto w = walkTo(from, goal, d, rnd); if (w.empty()) continue; used[q] = 1; s.push_back(w); return true; }
                if (!deadGoal.empty()) { size_t z = rg() % deadGoal.size(); for (size_t t = 0; t < deadGoal.size(); t++) { size_t q = (z + t) % deadGoal.size(); if (toDead[q][from] < (1 << 20) && deadGoal[q] != from) { auto w = walkTo(from, deadGoal[q], toDead[q], rnd); if (!w.empty()) { s.push_back(w); return true; } } } } s.push_back({ from }); return true; };
            join(A, k % 2 == 0); for (size_t q = 0; q < P.size(); q++) if (!used[q]) { used[q] = 1; join(P[q], false); }
            if (few.empty() || alone(s) < alone(few)) few = std::move(s); if (k % 4 == 3 || !alone(few)) break; } starts.push_back(std::move(few)); }
        prepareGuide(); for (int k = 0; k < 10; k++) { State s; std::set<int> used; std::vector<int> P = ports; ::ts::steady::shuffle(P, rg); if (k % 2) { P.erase(std::find(P.begin(), P.end(), E ^ 1)); P.push_back(A); P.insert(P.begin(), E ^ 1); } else P.insert(P.begin(), A);   // from A, from E, in turn
            for (int n : P) if (!used.count(n)) { std::vector<int> w; for (int t = 0; t < 4; t++) { w = guided(n, rg, 1 + 0.5 * k); if (!w.empty() && !used.count(w.back() ^ 1) && (w.back() ^ 1) != n) break; w.clear(); } used.insert(n); if (w.empty()) w = { n }; else used.insert(w.back() ^ 1); if (w.back() == (A ^ 1)) w = flip(w); if (w[0] == A) s.insert(s.begin(), w); else s.push_back(w); }
            if (!s.empty() && s[0][0] == A) starts.push_back(std::move(s)); } std::rotate(starts.begin(), starts.end() - std::min<size_t>(10, starts.size()), starts.end());
        minAlone = minBlind = 1 << 20; for (auto& s : starts) { minAlone = std::min(minAlone, alone(s)); minBlind = std::min(minBlind, blind(s)); } pLone = std::log(deadGoal.empty() ? opt.pOpenClosed : opt.pOpen); for (auto& s : starts) tryState(std::move(s));
        // climb: best first, only the best state of each A walk is opened, until nothing near the top is left
        std::unordered_map<uint64_t, int> bestOf; auto bestIndex = [&] { bestOf.clear(); for (size_t i = 0; i < all.size(); i++) { uint64_t h = hashWalk(all[i].st[0]); auto it = bestOf.find(h); if (it == bestOf.end() || all[i].total() > all[it->second].total()) bestOf[h] = int(i); } };
        int opened = 0; auto climb = [&] { for (; !capped;) { bestIndex(); int bi = -1; for (size_t i = 0; i < all.size(); i++) if (!all[i].done && (bi < 0 || all[i].total() > all[bi].total())) { int b = bestOf[hashWalk(all[i].st[0])]; if (b != int(i) && all[i].total() < all[b].total() - 4) continue; bi = int(i); } if (bi < 0 || (all[bi].total() < topSoFar - 12 && opened >= 8)) break;
            State s = all[bi].st; std::vector<State> nb; if (!all[bi].known) { all[bi].known = true; opened++; crossings(s, nb, 600); std::vector<State> first;
            for (auto& p : missing(s, 14)) for (size_t i = 0; i < s.size(); i++) { std::set<std::vector<int>> o; visit(s[i], p, o, 6); for (auto& w : o) { State t = s; t[i] = w; first.push_back(std::move(t)); } }
            connect(s, first, 400); swaps(s, first); { std::vector<State> more; deal(s, more, 300); reorder(s, more, 600); for (size_t i = more.size(); i > 1; i--) std::swap(more[i - 1], more[rg() % i]); for (auto& t : more) first.push_back(std::move(t)); }
            std::vector<char> cov(N, 0); for (auto& w : s) for (int n : w) cov[n] = cov[n ^ 1] = 1;
            for (size_t i = 0; i < s.size(); i++) { std::set<std::vector<int>> o; neighbours(s[i], o, i ? 150 : 400); for (int x = 0; x < N; x++) if (!cov[x] && !anchor[x]) visit(s[i], { x }, o); for (auto& w : o) { State t = s; t[i] = w; nb.push_back(std::move(t)); } }
            if (!deadGoal.empty()) { std::set<int> used; for (auto& w : s) { used.insert(w[0]); used.insert(w.back() ^ 1); } for (int g : deadGoal) { int n = g ^ 1; if (!used.count(n)) { State t = s; t.push_back({ n }); nb.push_back(t); for (size_t i = 0; i < s.size(); i++) if (deadEnd[s[i].back() ^ 1] || s[i].size() == 1) { } } } for (size_t i = 1; i < s.size(); i++) if (!port[s[i][0]] && !port[s[i].back() ^ 1]) { State t = s; t.erase(t.begin() + i); nb.push_back(t); }
                for (size_t i = 0; i < s.size(); i++) for (int f = 0; f < 2; f++) { if (i == 0 && f) continue; auto w = f ? flip(s[i]) : s[i]; if (port[w.back() ^ 1]) continue; for (auto& e : suc[w.back()]) if (!anchor[e.to]) { auto v = w; v.push_back(e.to); State t = s; t[i] = v; nb.push_back(t); } if (w.size() > 1) { auto v = w; v.pop_back(); State t = s; t[i] = v; nb.push_back(t); } } }
            for (size_t i = nb.size(); i > 1; i--) std::swap(nb[i - 1], nb[rg() % i]); nb.insert(nb.end(), first.rbegin(), first.rend()); all[bi].todo = std::move(nb); }
            // what the reads ask for comes first; a clear step up is taken at once, the rest of the list waits
            double here = all[bi].total(); while (!all[bi].todo.empty() && !capped) { State t = std::move(all[bi].todo.back()); all[bi].todo.pop_back(); double was = topSoFar; if (tryState(std::move(t)) && all.back().total() > was && all.back().total() > here + 3) break; } if (all[bi].todo.empty()) all[bi].done = true; } }; climb();
        // some places are far more uneven than the library as a whole: let the best walk say so, and look again
        { int t = 0; for (size_t i = 0; i < all.size(); i++) if (all[i].total() > all[t].total()) t = int(i); double b = all[t].ll + std::log(wild[0].p); int v = 0; for (int k = 1; k < 3; k++) { mood = k; double l = score(all[t].st) + std::log(wild[k].p); if (l > b + 1) { b = l; v = k; } } mood = v;
          if (v) { double old = topSoFar; topSoFar = -1e300; std::vector<size_t> o(all.size()); std::iota(o.begin(), o.end(), size_t(0)); ::steady::sort(o.begin(), o.end(), [&](size_t x, size_t y) { return all[x].total() > all[y].total(); }); size_t n = 0; for (size_t i : o) { auto& x = all[i]; if (x.total() > old - 150 && n++ < 400) { x.ll = score(x.st, topSoFar - x.prior); if (x.total() > topSoFar) { topSoFar = x.total(); warm = lastEta; } } else x.ll -= 1e5; } capLeft += opt.maxWalks / 2; capped = false; opened = 0; climb(); } }
        { setShift(0); Scored x; x.prior = std::log(deadGoal.empty() ? opt.pOpenClosed : opt.pOpen); x.ll = score({}); if (x.total() > topSoFar) topSoFar = x.total(); all.push_back(x); } refine(); byPairs(60);
        int top = -1; for (size_t i = 0; i < all.size(); i++) if (all[i].hits(E) && (top < 0 || all[i].total() > all[top].total())) top = int(i);
        // what every walk from A is worth, over all ways to solve the rest
        Answer a; a.walks = int(all.size()); a.used = pairsUsed; a.capped = capped; double T = opt.useCal ? lib.temp : 1; // every A walk counts with its best completion (sums would favour the walk whose rest was searched longest)
        std::map<std::vector<int>, double> bestT; for (auto& s : all) { auto it = bestT.insert({ s.st.empty() ? std::vector<int>() : s.st[0], -1e300 }).first; it->second = std::max(it->second, s.total() / T); }
        std::vector<double> v; for (auto& e : bestT) v.push_back(e.second); double z = detail::logSum(v); std::map<std::vector<int>, double> mass; for (auto& e : bestT) { double q = std::exp(e.second - z); if (!e.first.empty() && e.first.back() == E) mass[e.first] = q; else a.apart += q; }
        std::vector<std::pair<double, std::vector<int>>> m; for (auto& e : mass) m.push_back({ e.second, e.first }); ::steady::sort(m.rbegin(), m.rend()); if (!m.empty()) { a.walk = back(m[0].second); a.p = m[0].first; std::vector<double> u = v; for (double& x : u) x *= T; a.raw = std::exp(bestT[m[0].second] * T - detail::logSum(u)); double rest = a.apart; for (size_t i = 1; i < m.size(); i++) rest += m[i].first; a.margin = std::log(std::max(1e-300, m[0].first)) - std::log(std::max(1e-300, rest)); } if (m.size() > 1) { a.second = back(m[1].second); a.p2 = m[1].first; }
        if (top >= 0) { a.misfit = unexplained(all[top].st); double lo = misfit(a.misfit, all[top].st) + std::log((1 - opt.pMisfit) / opt.pMisfit); a.expect = expectU; a.hole = holeRisk(all[top].st); a.loose = loose; a.letters = letters(all[top].st); a.doubt = doubt; double late = double(top) / double(all.size()), cut = capped ? opt.pCut * std::min(1.0, 4 * late * late) : 0;   // cut short: the later the best walk turned up, the likelier a better one was still to come
            double okp = (1 - a.letters) * (1 - a.hole) * (opt.useCal ? 1 - lib.lapse : 1) / (1 + std::exp(-lo)) * (1 - cut); a.other = 1 - okp; a.p *= okp; a.p2 *= okp; }
        return a; }
};

inline bool sound(const Place& P) {               // a place we can work with
    int n = 2 * int(P.pieces.size()); if (P.A < 0 || P.E < 0 || P.A >= n || P.E >= n || P.A / 2 == P.E / 2) return false; for (auto& p : P.pieces) if (p.seq.empty()) return false;
    for (auto& l : P.links) if (l.from < 0 || l.to < 0 || l.from >= n || l.to >= n || l.ov < 0 || l.ov >= int(std::min(P.pieces[l.from / 2].seq.size(), P.pieces[l.to / 2].seq.size()))) return false; return true; }
inline Answer solve(const Library& lib, const Place& P, Options opt = Options()) { Answer a; a.apart = 1; if (!lib.ok || !sound(P)) return a; Solver s(lib, opt); s.build(P); return s.run(); }

// ------------------------------------------------------------------------------- phantom knots: the library examines us
// Real reads of the library lie on long unique contigs. We overwrite stretches of such a contig with copies of another stretch, and
// change the reads that lie there in the same way, keeping their errors. The result is a knot whose right walk is known, seen through the
// library's own fragment lengths, depth holes, twins, glued pairs and errors. How often we are right there tells how far we may be trusted.
namespace detail {
struct Mini { std::vector<std::string> seq; std::vector<Link> links; std::vector<std::vector<int>> path; };
inline std::string rcs(const std::string& s) { std::string t(s.rbegin(), s.rend()); for (char& c : t) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N'; return t; }
inline bool miniGraph(const std::vector<std::string>& src, int k, Mini& G) {
    std::unordered_set<std::string> S; for (auto& s : src) for (size_t i = 0; i + k <= s.size(); i++) { std::string x = s.substr(i, k); if (x.find('N') != std::string::npos) return false; S.insert(rcs(x)); S.insert(std::move(x)); }
    auto outs = [&](const std::string& x, std::string& one) { int n = 0; std::string y = x.substr(1) + 'A'; for (char c : { 'A', 'C', 'G', 'T' }) { y[k - 1] = c; if (S.count(y)) { n++; one = y; } } return n; };
    std::unordered_map<std::string, std::pair<int, int>> where;                      // k-mer -> oriented piece, position
    for (auto& s : src) for (size_t i = 0; i + k <= s.size(); i++) { std::string x = s.substr(i, k); if (where.count(x)) continue; std::string cur = x, one, prv;   // go back to the start of the piece
            size_t guard = 0; for (;;) { std::string r = rcs(cur); if (outs(r, one) != 1) break; prv = rcs(one); std::string t; if (outs(prv, t) != 1 || prv == x || prv == r || guard++ > 200000) break; cur = prv; }
            std::string u = cur, st = cur; int id = int(G.seq.size()); for (;;) { if (outs(cur, one) != 1) break; std::string t; if (outs(rcs(one), t) != 1 || one == st || one == rcs(cur)) break; cur = one; u += cur.back(); }
            G.seq.push_back(u); std::string ru = rcs(u); for (size_t j = 0; j + k <= u.size(); j++) { where.emplace(u.substr(j, k), std::make_pair(2 * id, int(j))); where.emplace(ru.substr(j, k), std::make_pair(2 * id + 1, int(j))); } }
    for (size_t i = 0; i < G.seq.size(); i++) for (int o = 0; o < 2; o++) { std::string u = o ? rcs(G.seq[i]) : G.seq[i], y = u.substr(u.size() - k + 1) + 'A'; for (char c : { 'A', 'C', 'G', 'T' }) { y[k - 1] = c; auto it = where.find(y); if (it != where.end() && it->second.second == 0) G.links.push_back({ int(2 * i + o), it->second.first, k - 1 }); } }
    for (auto& s : src) { std::vector<int> p; int pp = -1; for (size_t i = 0; i + k <= s.size(); i++) { auto w = where.at(s.substr(i, k)); if (p.empty() || w.first != p.back() || w.second != pp + 1) p.push_back(w.first); pp = w.second; } G.path.push_back(p); }
    return true; }
}  // namespace detail

struct PhantomResult { double margin; bool right; std::vector<std::pair<double, bool>> states; };
// k: overlap + 1 of the graph the real places come from; want: phantom knots to try (60 takes a few seconds); fills lib.temp and lib.lapse
inline std::vector<PhantomResult> calibrate(Library& lib, const std::vector<std::string>& contigs, const std::vector<Pair>& pairs, int k, int want = 40, int threads = 1, Options opt = Options(), unsigned seed = 1) {
    using namespace detail; std::vector<PhantomResult> res; if (!lib.ok || lib.mapped.empty()) return res; std::mt19937 r(seed); auto U = [&] { return (r() >> 4) * (1.0 / 268435456.0); }; auto LU = [&](double a, double b) { return std::exp(std::log(a) + U() * std::log(b / a)); };
    struct M { int c, lo; uint32_t i; bool operator<(const M& o) const { return c != o.c ? c < o.c : lo < o.lo; } }; std::vector<M> ms; for (size_t i = 0; i < lib.mapped.size(); i++) { auto& m = lib.mapped[i]; ms.push_back({ m.a.c, m.a.pos, uint32_t(i) }); } ::steady::sort(ms.begin(), ms.end());
    const int F = lib.Lmax + lib.readLen + 200; std::vector<double> cum{ 0 }; for (int c : lib.usedContigs) cum.push_back(cum.back() + std::max(0.0, double(contigs[c].size()) - 2 * F - 300)); if (cum.back() <= 0) return res; opt.useCal = false;
    struct Asked { Place P; std::vector<int> truth; bool apart; }; std::vector<Asked> asked;    // first all knots, in the order of the random numbers, then the answers, on all threads
    struct Reg { int c, s, T; std::string src, seq; };
    // The small graphs take the time, so those of the next tries are built on all threads. Only what follows a try with several places depends
    // on its graph (one number more where it passes, which is the guess here): a try drawn from other numbers than `r` now stands at is drawn again.
    struct Drawn { std::mt19937 from, to; std::vector<Reg> reg; std::vector<std::string> src; int nReg = 0; bool okp = true, whole = false; Mini G; }; std::vector<Drawn> ahead; size_t at = 0;
    auto draw = [&](Drawn& d) { std::vector<Reg>& reg = d.reg; bool& okp = d.okp; int& nReg = d.nReg; d.from = r;
        nReg = U() < 0.3 ? 2 + (U() < 0.3) : 1; int lenR = int(LU(std::max(20.0, 0.6 * k), std::min(900.0, 1.3 * lib.meanL + 50))), lenQ = int(LU(std::max(20.0, 0.6 * k), 400)); std::string R, Q;
        for (int g = 0; g < nReg && okp; g++) { std::vector<int> word; int nu = nReg > 1 ? 1 + (U() < 0.2) : 2 + int(U() * U() * 6); for (int i = 0; i < nu; i++) { double x = U(); word.push_back(nReg > 1 ? 0 : x < 0.60 ? 0 : x < 0.78 ? 1 : x < 0.92 ? 2 : 3); } double pg = U() < 0.4 ? 0 : 0.7; std::vector<int> gap; int len = 0; for (int w : word) { int sp = U() < pg ? int(LU(4, 300)) : 0; gap.push_back(sp); len += (w == 1 ? lenQ : lenR) + sp; }
            int T = 2 * F + len; bool put = false; for (int t = 0; t < 30 && !put; t++) { double x = U() * cum.back(); int q = int(std::upper_bound(cum.begin(), cum.end(), x) - cum.begin()) - 1; if (q >= int(lib.usedContigs.size())) continue; auto& C = contigs[lib.usedContigs[q]]; if (int(C.size()) < T) continue; int s = int(U() * (C.size() - T)); bool clash = false; for (auto& o : reg) clash |= o.c == q && s < o.s + o.T && o.s < s + T; if (clash) continue; Reg z; z.c = q; z.s = s; z.T = T; z.src = C.substr(s, T); for (char& c : z.src) c = "ACGTN"[code(c)]; z.seq = z.src; reg.push_back(z); put = true; }
            if (!put) { okp = false; break; } auto& z = reg.back(); int at = F; for (size_t i = 0; i < word.size(); i++) { std::string& B = word[i] == 1 ? Q : R; int L = word[i] == 1 ? lenQ : lenR; if (B.empty()) B = z.seq.substr(at, L); std::string b = word[i] == 3 ? rcs(B) : B; if (word[i] == 2 || (nReg > 1 && U() < 0.3)) for (int m = 1 + int(U() * 4); m > 0; m--) { int p = int(U() * L); b[p] = "ACGT"[(code(b[p]) + 1 + int(U() * 3)) & 3]; } z.seq.replace(at, L, b); at += L + gap[i]; } }
        d.to = r; okp &= !reg.empty(); if (okp) for (auto& z : reg) d.src.push_back(z.seq); if (okp && nReg > 1) U(); };
    for (int tries = 0; tries < want * 4 && int(asked.size()) < want; tries++, at++) {
        if (at == ahead.size() || !(ahead[at].from == r)) { ahead.clear(); ahead.resize(size_t(std::min(want * 4 - tries, threads > 1 ? 2 * threads : 1))); at = 0; const std::mt19937 now = r; for (auto& d : ahead) draw(d); r = now;
            share(ahead.size(), threads, [&](size_t i) { if (ahead[i].okp) ahead[i].whole = miniGraph(ahead[i].src, k, ahead[i].G); }); }
        r = ahead[at].to; const std::vector<Reg>& reg = ahead[at].reg; const int nReg = ahead[at].nReg; Mini& G = ahead[at].G;
        if (!ahead[at].whole) continue; auto& tr = G.path[0]; if (tr.size() < 3 || G.seq.size() > 120) continue; Place P; for (auto& s : G.seq) P.pieces.push_back({ s, false }); P.links = G.links; P.A = tr.front(); P.E = tr.back(); bool uniq = true; std::vector<int> mult(G.seq.size(), 0); for (auto& p : G.path) for (int n : p) mult[n / 2]++; for (auto& p : G.path) for (int n : { p.front(), p.back() }) { P.pieces[n / 2].anchor = true; uniq &= mult[n / 2] == 1; } if (!uniq) continue; if (std::set<int>(tr.begin(), tr.end()).size() == tr.size() && nReg == 1) { bool knot = false; for (int m : mult) knot |= m > 1; if (!knot) continue; }
        std::vector<int> truth = tr; bool apart = false; if (nReg > 1 && U() < 0.25) { P.E = G.path[1].back(); apart = true; }
        for (auto& z : reg) for (auto it = std::lower_bound(ms.begin(), ms.end(), M{ z.c, z.s, 0 }); it != ms.end() && it->c == z.c && it->lo < z.s + z.T; ++it) { auto& m = lib.mapped[it->i]; if (m.b.c != z.c || m.a.pos + m.la > z.s + z.T || m.b.pos < z.s || m.b.pos + m.lb > z.s + z.T) continue; Pair q = pairs[m.id]; q.a.resize(std::min(q.a.size(), size_t(m.la))); q.b.resize(std::min(q.b.size(), size_t(m.lb)));
                for (int e = 0; e < 2; e++) { std::string& x = e ? q.b : q.a; auto& h = e ? m.b : m.a; int n = int(x.size()); for (int t = 0; t < n; t++) { int g = h.rev ? h.pos + n - 1 - t - z.s : h.pos + t - z.s; char o = z.src[g], w = z.seq[g]; if (o == w) continue; if (h.rev) { o = rcs(std::string(1, o))[0]; w = rcs(std::string(1, w))[0]; } if (x[t] == o) x[t] = w; else if (x[t] == w) x[t] = o; } } P.pairs.push_back(std::move(q)); }
        asked.push_back({ std::move(P), std::move(truth), apart }); }
    const Work mine = work(); std::vector<std::vector<double>> spent(asked.size()); std::vector<char> told(asked.size(), 0); res.resize(asked.size()); std::mutex sum; std::vector<double> used(asked.size(), 0);
    share(asked.size(), threads, [&](size_t i) { const Place& P = asked[i].P; const std::vector<int>& truth = asked[i].truth; const bool apart = asked[i].apart; PhantomResult& pr = res[i];
        { std::lock_guard<std::mutex> l(sum); if (std::accumulate(used.begin(), used.begin() + long(i), 0.0) > 1.001 * mine.limit) return; }    // the ones before this one have used up the work
        work() = { 0, mine.limit, &spent[i] };
        try {
        Solver S(lib, opt); S.build(P); Answer a = S.run(); pr.margin = a.margin; pr.right = !apart && a.walk == truth; double top = -1e300; std::map<std::vector<int>, std::pair<double, bool>> byA; for (auto& x : S.all) top = std::max(top, x.total()); for (auto& x : S.all) if (x.total() > top - 60) { auto& y = byA.insert({ x.st.empty() ? std::vector<int>() : x.st[0], { -1e300, false } }).first->second; if (x.total() - top > y.first) y = { x.total() - top, apart ? !x.hits(S.E) : !x.st.empty() && S.back(x.st[0]) == truth }; } for (auto& e : byA) pr.states.push_back(e.second); told[i] = 1; }
        catch (const OutOfWork&) {}
        std::lock_guard<std::mutex> l(sum); used[i] = work().used; });
    work() = mine; for (size_t i = 0; i < asked.size(); i++) { for (double x : spent[i]) spend(x); if (!told[i]) throw OutOfWork(); }    // the work added up as if one had solved them all, up to the limit
    // temperature and lapse rate that make the phantoms most likely; without evidence they stay where they are
    lib.phantoms = int(res.size()); lib.phantomRight = 0; for (auto& p : res) lib.phantomRight += p.right; double best = -1e300, sT = 0, sW = 0, sE = 0; std::vector<std::array<double, 3>> grid;
    for (double lt = 0; lt <= 2.31; lt += 0.1) { double T = std::exp(lt); std::vector<double> q; for (auto& p : res) { double z = 0, t = 0; for (auto& x : p.states) { double w = std::exp(x.first / T); z += w; if (x.second) t += w; } q.push_back(z > 0 ? t / z : 0); }
        for (double e = 0.0002; e < 0.5; e *= 1.5) { double l = -0.5 * lt * lt / (0.35 * 0.35) + 200 * std::log(1 - e); for (double x : q) l += std::log((1 - e) * x + e * 0.1); grid.push_back({ l, T, e }); best = std::max(best, l); } }
    for (auto& g : grid) { double w = std::exp(g[0] - best); sW += w; sT += w * std::log(g[1]); sE += w * g[2]; } lib.temp = std::exp(sT / sW); lib.lapse = sE / sW; return res; }

}  // namespace route
