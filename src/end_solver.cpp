// See end_solver.h.
#include "end_solver.h"
#include "worker_pool.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <set>
#include <thread>
#include <tuple>
#include <unordered_map>

#include "end_bridge.h"
#include "memory_plan.h"
#include "shares.h"
#include "steady_sort.h"
#include "util.h"
#include "program.h"

namespace ts {
namespace endsolver {

using namespace endstate;
using endstate::Library;

namespace {

// ---- what is NOT learned from the library -------------------------------------------------------------------------------------------
constexpr int kMaxNodes = 3000;           // size of one tree of walks; a larger knot is asked with a shorter horizon
constexpr int kMaxMolecules = 4000;       // looked at per end, the nearest to the end first
constexpr int kMinAnchor = 30;            // bases of a read that must fit the contig before the read counts as "of this copy"
constexpr int kMargin = 8;                // by how much the fit on this contig must beat every other place
constexpr int kOwnBases = 12;             // bases of the contig's own (unshared) part that such a read must cover
constexpr double kWorstFit = -45;         // a mate is not laid where it fits so much worse than at its best place
constexpr double kRhoFloor = 0.01;        // foreign molecules: never assumed rarer than this
constexpr double kRhoStart = 0.02;        // ... and the share assumed before the library has been asked
constexpr double kPriorBoth = 0.05;       // prior that an end has two continuations, before the library has been asked
constexpr int kBothMols = 20;             // ... then learned from ends with so many molecules,
constexpr double kBothWeight = 20;        // drawn to the start value with the weight of so many ends
constexpr double kBothFloor = 0.005;
constexpr int kMixGroups = 5, kMixClasses = 10;   // "two versions" is tried for all pairs of the heaviest: joins, ways in all
constexpr double kColumnOdds = 12;        // a column with a base that no way of the graph has, against reading errors (log odds)
constexpr double kLengthOdds = 4.6;       // the lengths fit another distance so much better (log odds): this way is not the true one
constexpr double kClaim = 0.99;           // a join is written from this probability on (100 : 1, the price of a wrong join)
constexpr double kCap = 0.999;            // no join is stated surer than this
constexpr double kLikely = 0.9;           // a neighbour that is at least so likely is one of those that relatives are learned from
// What the depth can say at most about a second copy of an end's beginning, as odds: an even depth against it (the copy may share so few
// bases that the depth does not show it), a doubled depth for it. Measured at 996 ends with 20 and more molecules, which prove one
// neighbour or two by themselves: an even depth stands at 90 % of the ends with one and at 19 % of those with two, a doubled one at 1 %
// and 45 %.
constexpr double kEvenDepth = 0.2, kDoubleDepth = 50;

class Engine {
  public:
    const State& s;
    Params P;
    int nC, ov;
    double G = 0;  // contigs, k-1, bases in all contigs
    vector<double> f, surv;  // insert lengths: probability, and probability of "at least this long"
    int reach = 0, rmax = 0;
    float lmis[64];  // log of (error/3)/(1-error) by quality
    double eps = 0.02;  // prior that the graph lacks the true continuation at a node
    double stray = 1e-4, unmapped = 1e-2;
    vector<State::Exit> ex;
    std::unordered_map<int, vector<int>> entry;  // oriented segment -> contig ends entered through it
    vector<vector<int>> way;  // by end: its own way inwards (oriented segments), as far as the graph links it
    vector<char> wayWhole;  // ... and whether that is the whole contig
    // by end: stretches [lo, hi) in outward coordinates (0 = first base past the end) that a second way of the graph runs through
    vector<vector<std::pair<int, int>>> shared;
    vector<string> ori;  // oriented segment sequences

    explicit Engine(const State& st, const Params& p = Params()) : s(st), P(p) {
        nC = int(s.contigs.size());
        ov = s.overlap;
        for (auto& c : s.contigs) G += double(c.seq.size());
        const Library& L = s.lib;
        reach = L.reach;
        rmax = L.readMax;
        // insert lengths, smoothed over 9 bases, never zero
        const int M = int(L.insert.size());
        f.assign(size_t(M), 0);
        vector<double> cum(size_t(M) + 1, 0);
        for (int i = 0; i < M; ++i) cum[size_t(i) + 1] = cum[i] + L.insert[i];
        double tot = 0;
        for (int i = 0; i < M; ++i) {
            const int lo = std::max(0, i - 4), hi = std::min(M, i + 5);
            f[i] = (cum[hi] - cum[lo]) / (hi - lo) + 1e-3;
            tot += f[i];
        }
        for (auto& x : f) x /= tot;
        surv.assign(size_t(M) + 1, 0);
        for (int i = M - 1; i >= 0; --i) surv[i] = surv[size_t(i) + 1] + f[i];
        for (int q = 0; q < 64; ++q) {
            double e = std::pow(10.0, -q / 10.0);
            if (q < int(L.seenQ.size()) && L.seenQ[q] >= 2000) {
                e = (double(L.wrongQ[q]) + 1) / (double(L.seenQ[q]) + 2);
            }
            e = std::min(0.5, std::max(1e-4, e));
            lmis[q] = float(std::log(e / 3 / (1 - e)));
        }
        stray = std::max(1e-6, L.strayMate);
        ex.resize(size_t(s.ends()));
        for (int e = 0; e < s.ends(); ++e) {
            ex[e] = s.exit(e);
            if (ex[e].seg >= 0) entry[ex[e].seg ^ 1].push_back(e);
        }
        ori.resize(2 * s.segments.size());
        for (size_t o = 0; o < ori.size(); ++o) ori[o] = s.oriented(int(o));
        // prior of "the graph ends here although the genome goes on": the share of segment ends without any link
        {
            size_t dead = 0;
            for (auto& o : s.out) dead += o.empty();
            eps = (double(dead) + 1) / (double(s.out.size()) + 2);
        }
        // every end's own way inwards
        way.resize(size_t(s.ends()));
        wayWhole.assign(size_t(s.ends()), 0);
        for (int e = 0; e < s.ends(); ++e) {
            const Contig& C = s.contigs[e >> 1];
            const int T = int(C.tiles.size());
            if (!T) continue;
            auto tile = [&](int i) -> const Tile& { return (e & 1) ? C.tiles[T - 1 - i] : C.tiles[i]; };
            auto seg = [&](int i) { return (e & 1) ? tile(i).seg ^ 1 : tile(i).seg; };
            vector<int>& w = way[e];
            w.push_back(seg(0));
            bool whole = true;
            for (int i = 1; i < T; ++i) {
                const Tile &p = tile(i - 1), &q = tile(i);
                const Tile &lo = (e & 1) ? q : p, &hi = (e & 1) ? p : q;  // lo before hi in the contig
                const bool linked = hi.at - lo.at == int(s.segments[lo.seg >> 1].seq.size()) - ov;
                const auto& o = s.out[seg(i - 1)];
                if (!linked || std::find(o.begin(), o.end(), seg(i)) == o.end()) { whole = false; break; }
                w.push_back(seg(i));
            }
            // the whole contig: the way reaches the other end without a hole
            const Tile& last = tile(int(w.size()) - 1);
            const int n = int(C.seq.size());
            const bool reaches = (e & 1) ? last.at <= 0 : last.at + int(s.segments[last.seg >> 1].seq.size()) >= n;
            wayWhole[e] = whole && reaches && int(w.size()) == T;
        }
        // The contig's own bases. Walking the contig's way outwards from deep inside (taken as its own): where another way of the graph
        // joins, one more copy runs along (a repeat begins); where the ways part again, one copy leaves. A piece is the contig's own when
        // no extra copy is left on it. The second arm of a plain bubble brings back exactly the copies that parted into it.
        shared.assign(size_t(s.ends()), {});
        for (int e = 0; e < s.ends(); ++e) {
            const Contig& C = s.contigs[e >> 1];
            const int T = int(C.tiles.size()), n = int(C.seq.size());
            const auto& w = way[e];
            int m = 0;  // pieces within the window
            for (; m < int(w.size()) && m < T; ++m) {
                const Tile& t = (e & 1) ? C.tiles[T - 1 - m] : C.tiles[m];
                const int len = segLen(t.seg);
                const int outer = (e & 1) ? t.at + len - 1 - n : -1 - t.at;
                if (outer < -(reach + 3 * rmax)) break;
            }
            int excess = 0, run = 0;
            bool lost = false;
            // left[j]: copies that parted on the way out of piece j; run: bases of the shared stretch
            vector<int> left(size_t(std::max(m, 1)) + 2, 0);
            for (int i = m - 2; i >= 0; --i) {
                left[i + 1] = std::min(excess, int(s.out[w[i + 1] ^ 1].size()) - 1);
                excess -= left[i + 1];
                // Which of the parting ways the contig's own copy took is known only when single reads cross the whole shared stretch.
                // Otherwise everything further out may belong to the other copy: it is not the contig's own.
                if (left[i + 1] > 0 && excess == 0 && run + 2 * kOwnBases > rmax) lost = true;
                if (excess == 0) run = 0;
                if (lost) excess = std::max(excess, 1);
                bool armBack = false;
                for (int y : s.out[w[i]]) {
                    if (y == w[i + 1]) continue;  // other ways into piece i from inside
                    // the other arm of a bubble between piece i+2 and piece i: it brings back what parted there, and nothing new
                    if (i + 2 < m && s.out[y].size() == 1 && s.out[y][0] == w[i + 2] && s.out[y ^ 1].size() == 1) {
                        armBack = true;
                    } else ++excess;
                }
                if (armBack) excess += left[i + 2];
                if (excess > 0) {
                    const Tile& t = (e & 1) ? C.tiles[T - 1 - i] : C.tiles[i];
                    const int len = segLen(t.seg);
                    run += run ? std::max(0, len - s.overlap) : len;
                    const int lo = (e & 1) ? t.at - n : -(t.at + len), hi = lo + len;
                    shared[e].push_back({lo, std::min(0, hi)});
                }
            }
        }
        // share of mates that fit nowhere although their partner lies well inside a contig
        {
            uint64_t un = 0, of = 0;
            for (const Fragment& q : s.fragments) {
                for (int m = 0; m < 2; ++m) {
                    if (s.onContigs(q, m) != 1) continue;
                    const Hit& h = *s.hit(q, m);
                    const int n = int(s.contigs[h.target].seq.size());
                    if (h.to - h.from < 60 || h.pos < 2 * reach || h.pos + s.reads.length(q.id, m) > n - 2 * reach) {
                        continue;
                    }
                    ++of;
                    un += q.n[1 - m] == 0;
                }
            }
            unmapped = (double(un) + 1) / (double(of) + double(s.lib.plain) + 2);
        }
    }

    const string& oriented(int o) const { return ori[o]; }
    void letGo() {                                    // when all ends have been asked: of it all only pastGraph() is needed then
        vector<string>().swap(ori);
        vector<vector<int>>().swap(way);
        vector<vector<std::pair<int, int>>>().swap(shared);
        std::unordered_map<int, vector<int>>().swap(entry);
    }
    // the tip has more bases than the graph, beyond the few that hardly any read shows: a walk would cut them away
    bool pastGraph(int e) const { return ex[e].seg >= 0 && ex[e].beyond < -kOwnBases; }
    int segLen(int o) const { return int(s.segments[o >> 1].seq.size()); }

    // ---- the tree of walks out of one end ---------------------------------------------------------------------------------------------
    struct Node {
        int seg = 0, parent = -1, start = 0, end = 0, kid0 = 0, nk = 0;
        uint8_t kind = 0;
        double lprior = 0;
    };  // kind 0 inner, 1 horizon, 2 dead end
    struct Rec {
        int node;
        float lq;
        int beyond;
    };
    struct Mol {
        int x1 = 0;
        uint8_t pair = 0, mateKind = 0;
        uint32_t frag = 0;  // pair: has a forward anchor and a mate to lay; mateKind 0 on the tree, 1 elsewhere, 2 fits nowhere
        vector<Rec> ovr;  // the anchor read past the end: one record per node it reaches
        vector<std::pair<int, float>> mr;  // mate laid so that it ends in this node: log(f(L) * q)
        vector<std::pair<int, int>> at;
        int mate = 0, ovMate = -1, ovAt = 0;
        bool ovTurn = false;  // the same places again: node, coordinate of the mate's first base; the read past the end
    };
    struct Work {
        int a = 0, c0 = 0, H = 0, F = 0;
        string lv;
        vector<Node> n;
        vector<Mol> m;
    };

    bool grow(Work& w, int H) {
        const State::Exit A = ex[w.a];
        w.n.clear();
        w.H = H;
        Node r;
        r.seg = A.seg;
        r.end = A.beyond;
        r.start = A.beyond - segLen(A.seg);
        w.n.push_back(r);
        for (size_t i = 0; i < w.n.size(); ++i) {
            if (w.n[i].end >= H) { w.n[i].kind = 1; continue; }
            const auto& o = s.out[w.n[i].seg];
            if (o.empty()) { w.n[i].kind = 2; continue; }
            if (w.n.size() + o.size() > size_t(kMaxNodes)) return false;
            w.n[i].kid0 = int(w.n.size());
            w.n[i].nk = int(o.size());
            for (int x : o) {
                Node k;
                k.seg = x;
                k.parent = int(i);
                k.start = w.n[i].end - ov;
                k.end = k.start + segLen(x);
                w.n.push_back(k);
            }
        }
        w.c0 = std::min(0, A.beyond);
        // priors: at every inner node eps for "the genome leaves the graph here", the rest shared by the ways on
        w.n[0].lprior = 0;
        for (size_t i = 0; i < w.n.size(); ++i) {
            Node& u = w.n[i];
            if (u.kind) continue;
            const double down = u.lprior + std::log((1 - eps) / u.nk);
            for (int k = 0; k < u.nk; ++k) w.n[u.kid0 + k].lprior = down;
            u.lprior += std::log(eps);
        }
        return true;
    }

    struct ReadO { vector<uint8_t> b; vector<float> lm; };
    ReadO orient(uint32_t id, int mate, bool turn) const {
        const uint8_t* p = s.reads.raw(id, mate);
        const int n = s.reads.length(id, mate);
        ReadO r;
        r.b.resize(size_t(n));
        r.lm.resize(size_t(n));
        for (int i = 0; i < n; ++i) {
            const uint8_t y = p[turn ? n - 1 - i : i];
            r.b[i] = !y ? 4 : uint8_t(turn ? 3 - (y & 3) : (y & 3));
            r.lm[i] = lmis[y >> 2];
        }
        return r;
    }
    static int code(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4; }
    // bases of the read at coordinates [lo, hi) against node v (its own new bases) or, below c0, against the contig
    float cmpNode(Work& w, int v, const ReadO& R, int c, int lo, int hi) {
        if (hi <= lo) return 0;
        const Node& u = w.n[v];
        const string& g = oriented(u.seg);
        float lq = 0;
        for (int x = lo; x < hi; ++x) {
            const int j = x - u.start;
            if (j < 0 || j >= int(g.size())) continue;
            const int rb = R.b[x - c], gb = code(g[j]);
            if (rb < 4 && gb < 4 && rb != gb) lq += R.lm[x - c];
        }
        return lq;
    }
    float cmpContig(Work& w, const ReadO& R, int c, int lo, int hi) {
        float lq = 0;
        const int F = int(w.lv.size());
        for (int x = lo; x < hi; ++x) {
            const int j = F + x;
            if (j < 0 || j >= F) continue;
            const int rb = R.b[x - c], gb = code(w.lv[j]);
            if (rb < 4 && gb < 4 && rb != gb) lq += R.lm[x - c];
        }
        return lq;
    }
    int newStart(const Work& w, int v) const {
        return w.n[v].parent < 0 ? w.c0 : w.n[w.n[v].parent].end;
    }
    // from node v downwards; lq: the fit so far. all: a record at every node (anchor reads), else only where the read ends
    template <class Out> void down(Work& w, int v, const ReadO& R, int c, float lq, bool all, Out&& out) {
        const Node& u = w.n[v];
        const int e = c + int(R.b.size());
        lq += cmpNode(w, v, R, c, std::max(c, newStart(w, v)), std::min(e, u.end));
        if (!all && lq < 3 * kWorstFit) return;
        if (e <= u.end) { out(v, lq, 0); return; }
        if (all || !u.nk) out(v, lq, e - std::max(c, u.end));
        for (int k = 0; k < u.nk; ++k) down(w, u.kid0 + k, R, c, lq, all, out);
    }
    // a mate laid at coordinate c, known to touch node v
    template <class Out> void layAt(Work& w, int v, const ReadO& R, int c, Out&& out) {
        const int e = c + int(R.b.size());
        thread_local vector<int> path;
        path.clear();
        for (int u = v; u >= 0; u = w.n[u].parent) path.push_back(u);
        std::reverse(path.begin(), path.end());
        float lq = cmpContig(w, R, c, c, std::min(e, w.c0));
        int endNode = -1;
        for (int u : path) {
            lq += cmpNode(w, u, R, c, std::max(c, newStart(w, u)), std::min(e, w.n[u].end));
            if (endNode < 0 && e <= w.n[u].end) { endNode = u; break; }
        }
        if (lq < 3 * kWorstFit) return;
        if (endNode >= 0) { out(endNode, lq, 0); return; }
        const Node& u = w.n[v];
        if (!u.nk) { out(v, lq, e - u.end); return; }
        for (int k = 0; k < u.nk; ++k) down(w, u.kid0 + k, R, c, lq, false, out);
    }

    // the read of this fragment that is surely of contig a's own copy: where it lies in outward coordinates (0 = first base past the
    // end). It must fit this contig better than any other place, fit it without a cut inside the contig, and reach into the bases that no
    // other way of the graph shares (inwards of the innermost piece of the tail that a second way runs into).
    struct Anchor { bool ok = false, fwd = false; int x = 0, len = 0; };
    Anchor anchor(const Fragment& q, int m, int a) const {
        Anchor r;
        const int nc = s.onContigs(q, m);
        if (!nc) return r;
        const Hit* h = s.hit(q, m);
        if (h[0].target != (a >> 1)) return r;
        const int sc = h[0].to - h[0].from - 4 * h[0].diffs;
        if (h[0].to - h[0].from < kMinAnchor) return r;
        for (int k = 1; k < nc; ++k) if (h[k].to - h[k].from - 4 * h[k].diffs > sc - kMargin) return r;
        r.len = s.reads.length(q.id, m);
        const int n = s.length(a);
        int cutIn;
        if (a & 1) {
            r.x = h[0].pos - n;
            r.fwd = !h[0].rev;
            cutIn = h[0].pos + h[0].from > 0 ? h[0].from : 0;
        } else {
            r.x = -(h[0].pos + r.len);
            r.fwd = h[0].rev;
            cutIn = h[0].pos + h[0].to < n ? r.len - h[0].to : 0;
        }
        if (cutIn > 3) return r;  // the read leaves the contig on the inner side: another copy
        {
            int lo, hi;
            if (a & 1) { lo = h[0].pos + h[0].from - n; hi = h[0].pos + h[0].to - n; }
            else { lo = -(h[0].pos + h[0].to); hi = -(h[0].pos + h[0].from); }
            hi = std::min(hi, 0);
            int ownB = hi - lo;  // bases of the read on the contig that no second way of the graph shares
            for (auto& iv : shared[a]) ownB -= std::max(0, std::min(hi, iv.second) - std::max(lo, iv.first));
            if (ownB < kOwnBases) return r;
        }
        r.ok = true;
        return r;
    }

    void collect(Work& w) {
        const int a = w.a;
        w.m.clear();
        std::unordered_map<int, vector<int>> nodesOf;  // oriented segment -> nodes
        for (size_t i = 0; i < w.n.size(); ++i) nodesOf[w.n[i].seg].push_back(int(i));
        struct Cand { uint32_t frag; int dist; };
        vector<Cand> cand;
        for (uint32_t i : s.atEnd[a]) {
            const Fragment& q = s.fragments[i];
            if (q.copy) continue;
            const Anchor A0 = anchor(q, 0, a), A1 = anchor(q, 1, a);
            if (!A0.ok && !A1.ok) continue;
            int d = 1 << 30;
            for (const Anchor& A : {A0, A1}) if (A.ok) d = std::min(d, std::abs(A.x + A.len));
            cand.push_back({i, d});
        }
        std::stable_sort(cand.begin(), cand.end(), [](const Cand& x, const Cand& y) { return x.dist < y.dist; });
        if (int(cand.size()) > kMaxMolecules) cand.resize(size_t(kMaxMolecules));
        for (const Cand& cd : cand) {
            const Fragment& q = s.fragments[cd.frag];
            Anchor A[2] = {anchor(q, 0, a), anchor(q, 1, a)};
            int F = -1;
            for (int m = 0; m < 2; ++m) if (A[m].ok && A[m].fwd) F = F < 0 ? m : -2;
            if (F == -2) continue;  // both mates forward: not a proper molecule
            Mol mol;
            mol.frag = cd.frag;
            if (F >= 0) {
                const int M = 1 - F;
                mol.x1 = A[F].x;
                mol.pair = 1;
                mol.mate = M;
                if (A[F].x + A[F].len > w.c0) { mol.ovMate = F; mol.ovAt = A[F].x; }
                // the anchor read itself, where it runs past the end (a read that looks outwards is written along the outward strand as
                // it was read)
                if (A[F].x + A[F].len > w.c0) {
                    const ReadO R = orient(q.id, F, false);
                    down(w, 0, R, A[F].x, 0, true, [&](int v, float lq, int by) { mol.ovr.push_back({v, lq, by}); });
                }
                // the mate: inside the contig (says nothing), across the end, on the tree, elsewhere, nowhere
                const Hit* h = s.hit(q, M);
                const int nh = q.n[M], lenM = s.reads.length(q.id, M);
                bool inside = false, any = false;
                std::set<std::pair<int, int>> seen;
                struct Lay {
                    int v;
                    float lf, lq;
                    int c;
                };
                vector<Lay> lay;
                float lqRef = -1e30f;
                auto put = [&](int v, float lq, int by, int c) {
                    if (by && w.n[v].kind != 1) return;
                    const int L = c + lenM - mol.x1;
                    if (L < lenM || L >= int(f.size())) return;
                    if (!seen.insert({v, c}).second) return;
                    lay.push_back({v, float(std::log(f[L])), lq, c});
                    lqRef = std::max(lqRef, lq);
                };
                for (int k = 0; k < nh && !inside; ++k) {
                    if (h[k].target == (a >> 1)) {  // on this contig: the mate must look back at the anchor
                        const int n = s.length(a);
                        int x;
                        bool fwd;
                        if (a & 1) { x = h[k].pos - n; fwd = !h[k].rev; }
                        else { x = -(h[k].pos + lenM); fwd = h[k].rev; }
                        if (fwd) continue;
                        const int L = x + lenM - mol.x1;
                        if (L < lenM || L > 2 * reach) continue;
                        if (x + lenM <= w.c0) { inside = true; break; }
                        const ReadO R = orient(q.id, M, true);
                        const int c = x;
                        down(w, 0, R, c, cmpContig(w, R, c, c, std::min(c + lenM, w.c0)), false, [&](int v, float lq, int by) {
                            put(v, lq, by, c);
                        });
                    }
                }
                if (inside) continue;
                for (int k = 0; k < nh; ++k) {
                    if (h[k].target < nC) continue;
                    const int g = h[k].target - nC;
                    for (int d = 0; d < 2; ++d) {
                        if (h[k].rev == d) continue;  // the mate must lie backwards on the outward strand
                        auto it = nodesOf.find(2 * g + d);
                        if (it == nodesOf.end()) continue;
                        const ReadO R = orient(q.id, M, true);  // it lies backwards on the outward strand: turned, it reads along it
                        for (int v : it->second) {
                            const int c = d == 0 ? w.n[v].start + h[k].pos : w.n[v].start + segLen(2 * g) - (h[k].pos + lenM);
                            if (c + lenM <= w.c0) continue;
                            layAt(w, v, R, c, [&](int u, float lq, int by) { put(u, lq, by, c); });
                        }
                    }
                }
                // a mate with errors has them wherever it lies: only how much worse a place fits than its best place counts
                for (const Lay& x : lay) {
                    if (x.lq - lqRef >= kWorstFit) {
                        mol.mr.push_back({x.v, x.lf + x.lq - lqRef});
                        mol.at.push_back({x.v, x.c});
                        any = true;
                    }
                }
                mol.mateKind = any ? 0 : nh ? 1 : 2;
                if (!any && mol.ovr.empty() && mol.x1 + reach < w.c0) continue;  // too far inside to say anything
            } else {
                // only a read that looks inwards: it speaks when it hangs over the end
                int m = A[0].ok ? 0 : 1;
                if (A[0].ok && A[1].ok) m = A[0].x + A[0].len > A[1].x + A[1].len ? 0 : 1;
                if (A[m].x + A[m].len <= w.c0) continue;
                const ReadO R = orient(q.id, m, true);
                mol.ovMate = m;
                mol.ovAt = A[m].x;
                mol.ovTurn = true;
                down(w, 0, R, A[m].x, 0, true, [&](int v, float lq, int by) { mol.ovr.push_back({v, lq, by}); });
                if (mol.ovr.empty()) continue;
            }
            w.m.push_back(std::move(mol));
        }
    }

    // The posterior weighs ways against each other; it does not ask whether the best way fits at all. Here the end's own molecules are
    // laid on that way, and every column past the end is read: a base that many of them show alike and the way does not have is a second
    // version (another copy whose way the graph has lost), not reading errors. Returns the strongest such column: log odds, coordinate,
    // molecules.
    struct Col {
        double odds = 0;
        int x = 0, k = 0, n = 0;
        bool inText = false, most = false, all = false;
    };
    vector<int> pathTo(const Work& w, int node) const {
        vector<int> path;
        for (int u = node; u >= 0; u = w.n[u].parent) path.push_back(u);
        std::reverse(path.begin(), path.end());
        return path;
    }
    // the best place of a molecule's mate on this way (-1: none); of two equal ones the nearer, whatever the order of the hits
    static int placeOn(const Mol& m, const vector<int>& path) {
        int b = -1;
        for (size_t i = 0; i < m.mr.size(); ++i) {
            if (std::find(path.begin(), path.end(), m.mr[i].first) == path.end()) continue;
            if (b < 0 || m.mr[i].second > m.mr[b].second || (m.mr[i].second == m.mr[b].second && m.at[i].second < m.at[b].second)) {
                b = int(i);
            }
        }
        return b;
    }
    Col columns(const Work& w, int node, int gap) const {
        const vector<int> path = pathTo(w, node);
        const int hi = w.n[node].end, lo = w.c0;
        Col best;
        if (hi <= lo) return best;
        string t(size_t(hi - lo), 'N');
        for (int u : path) {
            const string& g = oriented(w.n[u].seg);
            for (int j = 0; j < int(g.size()); ++j) {
                const int x = w.n[u].start + j;
                if (x >= lo && x < hi) t[x - lo] = g[j];
            }
        }
        // the bases that any way of the tree has here: a version that the graph knows is not missing
        vector<uint8_t> offered(size_t(hi - lo), 0);
        for (const Node& u : w.n) {
            if (u.seg >= 0) {
                const string& g = oriented(u.seg);
                for (int j = std::max(0, lo - u.start); j < int(g.size()) && u.start + j < hi; ++j) {
                    const int b = code(g[j]);
                    if (b < 4) offered[u.start + j - lo] |= uint8_t(1 << b);
                }
            }
        }
        vector<std::array<int, 4>> pile(size_t(hi - lo), std::array<int, 4>{{0, 0, 0, 0}});
        auto add = [&](const ReadO& R, int c) {
            int bad = 0, cmp = 0;
            for (size_t i = 0; i < R.b.size(); ++i) {
                const int x = c + int(i);
                if (x < lo || x >= hi || R.b[i] > 3) continue;
                ++cmp;
                bad += R.b[i] != code(t[x - lo]);
            }
            if (bad * 5 > cmp) return;
            for (size_t i = 0; i < R.b.size(); ++i) {
                const int x = c + int(i);
                if (x >= lo && x < hi && R.b[i] < 4 && R.lm[i] < -4.5f) pile[x - lo][R.b[i]]++;
            }
        };
        for (const Mol& m : w.m) {
            const Fragment& q = s.fragments[m.frag];
            if (m.ovMate >= 0) add(orient(q.id, m.ovMate, m.ovTurn), m.ovAt);
            const int b = placeOn(m, path);
            if (b >= 0) add(orient(q.id, m.mate, true), m.at[b].second);
        }
        const double e = 0.01, few = std::min(0.25, rho);
        auto odds = [&](int k, int n) {
            const double pi = double(k) / n;
            return pi <= e ? 0.0 : k * std::log(pi / e) + (n - k) * std::log(std::max(1e-9, 1 - pi) / (1 - e));
        };
        for (int i = 0; i < hi - lo; ++i) {
            const auto& p = pile[i];
            const int c = code(t[i]);
            if (c > 3) continue;
            int k = 0, any = 0;
            for (int z = 0; z < 4; ++z) {
                if (z != c) { any = std::max(any, p[z]); if (!(offered[i] >> z & 1)) k = std::max(k, p[z]); }
            }
            // Another way has this base, so the posterior has weighed it; but when hardly any molecule shows the base of this way, the
            // truth is a way that the graph does not have
            const int own = p[c];
            const bool denied = any > k && own <= few * (any + own);
            if (denied) k = any;
            const int n = k + own;
            if (k < 3) continue;
            const double pi = double(k) / n;
            if (pi < few) continue;  // fewer than the foreign molecules: not asked, as for a second version
            const double o = odds(k, n);
            if (o <= kColumnOdds) {
                if (o > best.odds) best.odds = o, best.x = i + lo, best.k = k, best.n = n;
                continue;
            }
            const bool in = best.inText || i + lo < gap, mo = best.most || pi > 0.5, al = best.all || pi >= 1 - few;
            if (o > best.odds) best = {o, i + lo, k, n, in, mo, al};
            best.inText = in;
            best.most = mo;
            best.all = al;
        }
        return best;
    }
    // The molecules that this way fits (fit: against their best place), laid on the contig and the way: where they lie, and which letters
    // are not those of the text.
    vector<endrelatives::Witness> witnesses(const Work& w, int node, const vector<double>& fit) const {
        const vector<int> path = pathTo(w, node);
        const int hi = w.n[node].end, F = int(w.lv.size());
        string t = w.lv + string(size_t(std::max(0, hi)), 'N');
        for (int u : path) {
            const string& g = oriented(w.n[u].seg);
            for (int j = 0; j < int(g.size()); ++j) {
                const int x = w.n[u].start + j;
                if (x >= w.c0 && x < hi && x + F >= 0) t[size_t(x + F)] = g[size_t(j)];
            }
        }
        vector<endrelatives::Witness> out;
        for (size_t m = 0; m < w.m.size(); ++m) {
            if (fit[m] <= 0.5) continue;
            const Mol& q = w.m[m];
            const Fragment& z = s.fragments[q.frag];
            endrelatives::Witness x;
            x.molecule = z.id;
            auto lay = [&](int mate, bool turn, int c) {
                const ReadO R = orient(z.id, mate, turn);
                const uint8_t* raw = s.reads.raw(z.id, mate);
                const int len = int(R.b.size());
                endrelatives::Read r{c, c + len, {}, {}};
                for (int y = 0; y < len; ++y) {
                    const int at = c + y + F;
                    const int g = at < 0 || at >= int(t.size()) ? 4 : code(t[size_t(at)]);
                    if (R.b[size_t(y)] > 3 || g > 3) {
                        r.open.push_back(c + y);
                    } else if (R.b[size_t(y)] != g) {
                        r.other.push_back({c + y, uint8_t(raw[turn ? len - 1 - y : y] >> 2), R.b[size_t(y)]});
                    }
                }
                x.reads.push_back(std::move(r));
            };
            int done = -1;
            for (int k = 0; k < 2 && done < 0; ++k) {
                const Anchor A = anchor(z, k, w.a);
                if (A.ok && (A.fwd || !q.pair)) { lay(k, !A.fwd, A.x); done = k; }
            }
            const int at = placeOn(q, path);
            if (at >= 0 && q.mate != done) lay(q.mate, true, q.at[size_t(at)].second);
            out.push_back(std::move(x));
        }
        return out;
    }
    // The same question for the distance. A pair that starts in the contig and whose mate lies wholly beyond the junction has a length on
    // this way; with d bases more between the two ends all these lengths grow by d. Log odds of "another distance, in a share of the
    // copies" (every d within reach, every share alike) against the distance of the way. Only pairs whose mate lies beyond the junction
    // and before the end of the way are looked at, so every length is weighed among those that such a pair could have there. A pair can
    // always be a foreign one.
    struct Pair { int len, least, most; };
    struct Len { double odds = 0, share = 0; int by = 0, n = 0; };
    Len distance(vector<Pair> L) const {
        Len best;
        best.n = int(L.size());
        if (L.size() < 3) return best;
        const int M = int(f.size());
        ::steady::sort(L.begin(), L.end(), [](const Pair& x, const Pair& y) {
            return std::tie(x.len, x.least, x.most) < std::tie(y.len, y.least, y.most);
        });  // summed in one order, whatever that of the molecules
        auto like = [&](const Pair& x, int d) {
            const int len = x.len + d, least = std::min(M, std::max(0, x.least + d)), most = std::min(M - 1, std::max(-1, x.most + d));
            const double all = surv[least] - surv[most + 1];
            return (1 - rho) * (len > 0 && len < M && all > 1e-12 ? f[len] / all : 0.0) + rho / reach;
        };
        vector<double> now(L.size());
        for (size_t i = 0; i < L.size(); ++i) now[i] = like(L[i], 0);
        constexpr int step = 4;
        double top = -1e300, sum = 0;
        vector<double> lls, r(L.size());
        for (int d = -(reach / step) * step; d <= reach; d += step) {
            if (std::abs(d) < 2 * step) continue;
            for (size_t i = 0; i < L.size(); ++i) r[i] = like(L[i], d) / now[i];
            for (double pi : {0.25, 0.5, 0.75, 1.0}) {
                double ll = 0;
                for (double x : r) ll += std::log(pi * x + 1 - pi);
                lls.push_back(ll);
                if (ll > top) {
                    top = ll;
                    best.by = d;
                    best.share = pi;
                }
            }
        }
        for (double x : lls) sum += std::exp(x - top);
        best.odds = top + std::log(sum / double(lls.size()));
        return best;
    }
    Len distance(const Work& w, int node, int gap) const {
        const vector<int> path = pathTo(w, node);
        vector<Pair> L;
        const int from = std::max(0, gap), hi = w.n[node].end;
        for (const Mol& m : w.m) {
            if (!m.pair || m.mateKind) continue;
            const int b = placeOn(m, path);
            if (b < 0) continue;
            const int c = m.at[b].second, len = s.reads.length(s.fragments[m.frag].id, m.mate);
            if (c >= from && c + len <= hi) L.push_back({c + len - m.x1, from + len - m.x1, hi - m.x1});
        }
        return distance(L);
    }
    // The lengths at one place never follow the curve of the whole library exactly, and with many molecules a small misfit looks like
    // proof. So the same question is first asked where the answer is known: at a cut inside a long contig, as far before each of its ends
    // as most molecules reach. misfit: what each molecule must be discounted so that no more than one in a hundred of these true
    // distances is refused.
    // never assumed less: joins in repeats of high copy number show up to this much although their distance is right
    double misfit = 0.1;
    void learnMisfit() {
        vector<double> x;
        const int cut = -reach * 3 / 5;
        int asked = 0;
        for (int e = 0; e < s.ends(); ++e) {
            const int n = s.length(e);
            if (n < 4 * reach) continue;
            vector<Pair> L;
            for (uint32_t i : s.atEnd[e]) {
                const Fragment& q = s.fragments[i];
                if (q.copy || s.onContigs(q, 0) != 1 || s.onContigs(q, 1) != 1) continue;
                const Hit* h[2] = {s.hit(q, 0), s.hit(q, 1)};
                if (h[0]->target != (e >> 1) || h[1]->target != (e >> 1) || h[0]->rev == h[1]->rev) continue;
                const int out = (h[0]->rev != 0) == !(e & 1) ? 0 : 1;
                const int l0 = s.reads.length(q.id, out), l1 = s.reads.length(q.id, 1 - out);
                const Hit &a = *h[out], &b = *h[1 - out];
                const int x1 = (e & 1) ? a.pos - n : -(a.pos + l0), c = (e & 1) ? b.pos - n : -(b.pos + l1);
                if (x1 < cut && c >= cut && c + l1 <= 0) L.push_back({c + l1 - x1, cut + l1 - x1, -x1});
            }
            if (L.size() < 3) continue;
            const Len l = distance(L);
            ++asked;
            x.push_back(std::max(0.0, (l.odds - kLengthOdds) / double(l.n)));
        }
        ::steady::sort(x.begin(), x.end());
        if (!x.empty()) misfit = std::max(misfit, x[double(x.size()) * 0.99]);
    }

    // ---- the posterior ---------------------------------------------------------------------------------------------------------------
    using Wanted = std::set<std::tuple<int, int, int>>;       // joins (a, b, gap) whose molecules are to be laid out, letter by letter
    EndResult ask(int a, const Wanted* wanted = nullptr) {
        EndResult r;
        r.a = a;
        const State::Exit A = ex[a];
        if (s.contigs[a >> 1].closed) { r.note = "circular"; return r; }
        if (A.seg < 0) { r.note = "no place in the graph"; return r; }
        if (pastGraph(a)) { r.note = "the contig goes on past the graph"; return r; }
        Work w;
        w.a = a;
        w.F = reach + 2 * rmax;
        w.lv = s.leave(a, w.F);
        int H = reach + rmax;
        bool ok = false;
        for (int t = 0; t < 6 && !ok; ++t) { ok = grow(w, H); if (!ok) H = H * 6 / 10; }
        if (!ok || H < rmax / 2) { r.note = "knot too large"; return r; }
        r.asked = true;
        r.horizon = H;
        for (size_t v = 1; v < w.n.size(); ++v) {
            if (w.n[v].seg >= 0 && (w.n[v].seg >> 1) == (w.n[0].seg >> 1)) { r.loop = true; break; }
        }
        collect(w);
        r.mols = int(w.m.size());
        const int N = int(w.n.size()), M = int(w.m.size());
        // classes: the first contig end entered whose own way the walk then follows (to the horizon, or through the whole contig), and
        // when it is passed whole, the next one after it
        vector<Way> cls;
        vector<int> clsOf(size_t(N), -1);
        std::map<vector<int>, int> clsId;
        {
            vector<int> path;
            for (int v = 1; v < N; ++v) {
                const Node& u = w.n[v];
                path.clear();
                for (int x = v; x >= 0; x = w.n[x].parent) path.push_back(x);
                std::reverse(path.begin(), path.end());
                const int d = int(path.size()) - 1;
                auto segAt = [&](int i) { return w.n[path[i]].seg; };
                Way c;
                int hops = 0, i = 1, prevEnd = 0, lastNode = 0;
                while (i <= d && hops < 2) {
                    int j = i, nOk = 0, bOk = -1, kindOk = 0, T = 0, least = 1 << 30;
                    for (; j <= d; ++j) {
                        auto it = entry.find(segAt(j));
                        if (it == entry.end()) continue;
                        for (int b : it->second) {  // (also an end of this very contig: it may follow itself)
                            const auto& wy = way[b];
                            int k = 0;
                            while (k < int(wy.size()) && j + k <= d && wy[k] == segAt(j + k)) ++k;
                            int kind = 0;  // 1: the walk follows b's way up to the horizon; 2: it passes b whole
                            if (k == int(wy.size())) { if (wayWhole[b]) kind = 2; }
                            else if (j + k > d && u.kind == 1) kind = 1;
                            if (kind) {
                                ++nOk;
                                bOk = b;
                                kindOk = kind;
                                T = k;
                                least = std::min(least, ex[b].beyond);
                            }
                        }
                        if (nOk) break;
                    }
                    if (!nOk) break;
                    if (nOk > 1 && u.kind != 1) break;  // several contig ends fit and the walk stops here: says nothing more
                    const int gap = w.n[path[j]].start + (nOk > 1 ? least : ex[bOk].beyond) - prevEnd;
                    vector<int> walk;
                    for (int x = lastNode + 1; x < j; ++x) walk.push_back(segAt(x));
                    if (!hops) {
                        c.b = nOk > 1 ? -2 : bOk;
                        c.gap = gap;
                        c.walk = walk;
                    } else if (nOk == 1) {
                        c.b2 = bOk;
                        c.gap2 = gap;
                        c.walk2 = walk;
                    }
                    ++hops;
                    if (nOk > 1 || kindOk == 1) break;
                    lastNode = j + T - 1;
                    prevEnd = w.n[path[lastNode]].end - ex[bOk ^ 1].beyond;
                    i = j + T;
                }
                if (!hops) continue;
                vector<int> key{c.b, c.gap, int(c.walk.size())};
                key.insert(key.end(), c.walk.begin(), c.walk.end());
                key.push_back(c.b2);
                key.push_back(c.gap2);
                key.insert(key.end(), c.walk2.begin(), c.walk2.end());
                auto it = clsId.find(key);
                if (it == clsId.end()) { cls.push_back(c); it = clsId.emplace(key, int(cls.size()) - 1).first; }
                clsOf[v] = it->second;
            }
        }
        // the prior: every possible join (partner and distance) and "none of them" start equal, however the graph happens to branch;
        // within one of them the walks keep their shares
        {
            std::map<std::pair<int, int>, double> sum, most;
            auto keyOf = [&](int v) {
                const int c = clsOf[v];
                return c < 0 ? std::make_pair(-1, 0) : std::make_pair(cls[c].b, cls[c].gap);
            };
            for (int v = 0; v < N; ++v) {
                auto it = most.emplace(keyOf(v), w.n[v].lprior).first;
                it->second = std::max(it->second, w.n[v].lprior);
            }
            for (int v = 0; v < N; ++v) sum[keyOf(v)] += std::exp(w.n[v].lprior - most[keyOf(v)]);
            for (int v = 0; v < N; ++v) {
                w.n[v].lprior -= most[keyOf(v)] + std::log(sum[keyOf(v)] * double(sum.size()));
            }
        }
        // e_m(h) for every molecule and node, by one walk over the tree. Kept as a matrix: nodes x molecules can be large, so two passes.
        const double U = 1.0 / (2 * G);
        vector<vector<Rec>> ovAt(static_cast<size_t>(N));
        vector<vector<std::pair<int, float>>> mrAt(static_cast<size_t>(N));
        for (int m = 0; m < M; ++m) {
            for (const Rec& x : w.m[m].ovr) ovAt[x.node].push_back({m, x.lq, x.beyond});
            for (auto& x : w.m[m].mr) mrAt[x.first].push_back({m, x.second});
        }
        vector<double> best(size_t(M), 0), curOv(size_t(M), 0), curM(size_t(M), 0);
        vector<char> hasOv(size_t(M), 0);
        const double LOG4 = std::log(4.0);
        auto value = [&](int m, int v) {
            const Mol& mol = w.m[m];
            const Node& u = w.n[v];
            const double g = mol.ovr.empty() ? 1.0 : hasOv[m] ? std::exp(curOv[m]) : 1.0;
            if (!mol.pair) return g;
            double sm = curM[m] + (mol.mateKind == 2 ? unmapped : stray) * U;
            if (mol.mateKind && u.kind != 1) {
                const int d = u.end - mol.x1;
                sm += (d <= 0 ? 1.0 : d >= int(surv.size()) ? 0.0 : surv[d]) * U;
            }
            return g * sm;
        };
        vector<double> lpost(size_t(N), 0);
        for (int pass = 0; pass < 2; ++pass) {
            // depth first, with undo
            struct Undo {
                int m;
                double ov;
                char has;
                double sm;
                int what;
            };
            vector<Undo> undo;
            std::function<void(int)> go = [&](int v) {
                const size_t mark = undo.size();
                for (const Rec& x : ovAt[v]) {
                    undo.push_back({x.node, curOv[x.node], hasOv[x.node], 0, 0});
                    curOv[x.node] = double(x.lq) - (w.n[v].kind == 1 ? 0.0 : LOG4 * x.beyond);
                    hasOv[x.node] = 1;
                }
                for (auto& x : mrAt[v]) {
                    undo.push_back({x.first, 0, 0, curM[x.first], 1});
                    curM[x.first] += std::exp(double(x.second));
                }
                if (pass == 0) {
                    for (int m = 0; m < M; ++m) best[m] = std::max(best[m], value(m, v));
                } else {
                    double lp = w.n[v].lprior;
                    for (int m = 0; m < M; ++m) {
                        lp += std::log((1 - rho) * (best[m] > 0 ? value(m, v) / best[m] : 0) + rho);
                    }
                    lpost[v] = lp;
                }
                for (int k = 0; k < w.n[v].nk; ++k) go(w.n[v].kid0 + k);
                while (undo.size() > mark) {
                    const Undo& z = undo.back();
                    if (z.what == 0) { curOv[z.m] = z.ov; hasOv[z.m] = z.has; }
                    else curM[z.m] = z.sm;
                    undo.pop_back();
                }
            };
            go(0);
        }
        // class masses
        double top = -1e300;
        for (int v = 0; v < N; ++v) top = std::max(top, lpost[v]);
        {
            Way unk;
            unk.b = -1;
            cls.push_back(unk);
        }
        const int unkId = int(cls.size()) - 1;
        for (int v = 0; v < N; ++v) {
            Way& c = cls[clsOf[v] < 0 ? unkId : clsOf[v]];
            c.mass += std::exp(lpost[v] - top);
            if (lpost[v] > c.lbest) { c.lbest = lpost[v]; c.best = v; }
        }
        // groups: same partner, same distance
        vector<Partner> grp;
        std::map<std::pair<int, int>, int> gid;
        vector<int> grpOf(cls.size(), -1);
        for (size_t i = 0; i < cls.size(); ++i) {
            const auto key = std::make_pair(cls[i].b, cls[i].b < 0 ? 0 : cls[i].gap);
            auto it = gid.find(key);
            if (it == gid.end()) {
                Partner g;
                g.b = key.first;
                g.gap = key.second;
                grp.push_back(g);
                it = gid.emplace(key, int(grp.size()) - 1).first;
            }
            grp[it->second].cls.push_back(int(i));
            grpOf[i] = it->second;
            grp[it->second].p += cls[i].mass;
        }
        for (Partner& g : grp) {
            ::steady::sort(g.cls.begin(), g.cls.end(), [&](int x, int y) { return cls[x].mass > cls[y].mass; });
        }
        double tot = 0;
        for (const Partner& g : grp) tot += g.p;
        // the best hypotheses of the heaviest classes, molecule by molecule
        // (the heaviest class of each of the heaviest groups first, so that every rival join is among them; then the heaviest of the
        // rest)
        vector<int> order;
        {
            vector<int> gs(grp.size());
            for (size_t i = 0; i < gs.size(); ++i) gs[i] = int(i);
            std::stable_sort(gs.begin(), gs.end(), [&](int x, int y) { return grp[x].p > grp[y].p; });
            vector<char> used(cls.size(), 0);
            for (size_t i = 0; i < gs.size() && int(order.size()) < kMixGroups; ++i) {
                const int c = grp[gs[i]].cls[0];
                if (cls[c].best >= 0) { order.push_back(c); used[c] = 1; }
            }
            vector<int> rest;
            for (size_t i = 0; i < cls.size(); ++i) if (!used[i] && cls[i].best >= 0) rest.push_back(int(i));
            std::stable_sort(rest.begin(), rest.end(), [&](int x, int y) { return cls[x].mass > cls[y].mass; });
            for (size_t i = 0; i < rest.size() && int(order.size()) < kMixClasses; ++i) order.push_back(rest[i]);
            std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return cls[x].mass > cls[y].mass; });
        }
        const int K = int(order.size());
        vector<vector<double>> val(size_t(K), vector<double>(size_t(M), 0));
        for (int i = 0; i < K; ++i) {
            std::fill(curOv.begin(), curOv.end(), 0);
            std::fill(curM.begin(), curM.end(), 0);
            std::fill(hasOv.begin(), hasOv.end(), 0);
            vector<int> path;
            for (int u = cls[order[i]].best; u >= 0; u = w.n[u].parent) path.push_back(u);
            std::reverse(path.begin(), path.end());
            for (int v : path) {
                for (const Rec& x : ovAt[v]) {
                    curOv[x.node] = double(x.lq) - (w.n[v].kind == 1 ? 0.0 : LOG4 * x.beyond);
                    hasOv[x.node] = 1;
                }
                for (auto& x : mrAt[v]) curM[x.first] += std::exp(double(x.second));
            }
            for (int m = 0; m < M; ++m) val[i][m] = best[m] > 0 ? value(m, path.back()) / best[m] : 0;
        }
        {
            r.ways = 0;
            for (const Way& c : cls) r.ways += c.b != -1;
            r.nAll = M;
            for (int i = 0; i < K; ++i) {
                if (cls[order[i]].b >= 0) {
                    for (int m = 0; m < M; ++m) r.nLow += val[i][m] < 0.1;
                    break;
                }
            }
        }
        // two continuations in one sample: every pair of these, share unknown (flat prior), integrated. Within one group it is the same
        // join with other bases in between; across groups it is "both", which no single join answers.
        double scale = 0, both = 0;
        struct Pair { int ci, cj; double mass; };
        vector<Pair> pairs;
        const double shareMin = std::min(0.25, rho);
        for (int i = 0; i < K; ++i) {
            for (int j = i + 1; j < K; ++j) {
                const int ci = order[i], cj = order[j];
                double acc = 0;
                const int Q = 24;
                const double lpr = 0.5 * (w.n[cls[ci].best].lprior + w.n[cls[cj].best].lprior) - top - scale;
                double lps[Q], lm = -1e300;
                for (int q = 0; q < Q; ++q) {
                    const double pi = shareMin + (1 - 2 * shareMin) * (q + 0.5) / Q;
                    double lp = lpr;
                    for (int m = 0; m < M; ++m) {
                        lp += std::log((1 - rho) * (pi * val[i][m] + (1 - pi) * val[j][m]) + rho);
                    }
                    lps[q] = lp;
                    lm = std::max(lm, lp);
                }
                if (lm > 0) {
                    const double f = std::exp(-lm);
                    tot *= f;
                    both *= f;
                    for (Pair& x : pairs) x.mass *= f;
                    for (Way& c : cls) { c.mass *= f; c.shared *= f; }
                    for (Partner& g : grp) { g.p *= f; g.exist *= f; }
                    scale += lm;
                    for (double& x : lps) x -= lm;
                }
                for (double x : lps) acc += std::exp(x);
                const double mass = prior2[kindOf(a, r.ways)] * acc / Q;
                tot += mass;
                pairs.push_back({ci, cj, mass});
                if (grpOf[ci] == grpOf[cj] && cls[ci].b >= 0) {
                    grp[grpOf[ci]].p += mass;
                    cls[ci].shared += mass;
                    cls[cj].shared += mass;
                } else {
                    both += mass;
                    for (int c : {ci, cj}) if (cls[c].b >= 0) grp[grpOf[c]].exist += mass;
                }
            }
        }
        for (Partner& g : grp) { g.p /= tot; g.exist = g.p + g.exist / tot; }
        r.pBoth = both / tot;
        // support, counted on the best hypothesis of each group against those of all other groups
        for (int i = 0; i < K; ++i) {
            const int gi = grpOf[order[i]];
            if (grp[gi].cls[0] != order[i]) continue;
            for (int m = 0; m < M; ++m) {
                double other = 0, mine = 0;
                for (int j = 0; j < K; ++j) {
                    const double x = val[j][m];
                    if (grpOf[order[j]] == gi) mine = std::max(mine, x);
                    else other = std::max(other, x);
                }
                if (mine > 0.5 && other < 0.1) grp[gi].sup += 1;
                if (mine < 0.1 && other > 0.5) grp[gi].against += 1;
            }
        }
        for (int i = 0; wanted && i < K; ++i) {
            Partner& g = grp[grpOf[order[i]]];
            if (g.cls[0] == order[i] && g.b >= 0 && wanted->count(std::make_tuple(a, g.b, g.gap))) {
                g.seen = witnesses(w, cls[order[i]].best, val[i]);
            }
        }
        // the text: the walk of the heaviest class; where classes of weight differ in a base, N
        for (Partner& g : grp) {
            if (g.b >= 0 && g.p > 0.01) {
                Decision x;
                if (!byWalk(s, a, g.b, cls[g.cls[0]].walk, x)) continue;
                g.text = g.guess = x.text;
                g.trimA = x.trimA;
                g.trimB = x.trimB;
                g.textOk = true;
                // g.p is normalised by now; the masses of the classes are not
                for (size_t i = 1; i < g.cls.size(); ++i) {
                    if ((cls[g.cls[i]].mass + cls[g.cls[i]].shared) / tot < 0.01 * g.p) continue;
                    Decision y;
                    if (!byWalk(s, a, g.b, cls[g.cls[i]].walk, y) || y.text.size() != g.text.size() || y.trimA != g.trimA
                        || y.trimB != g.trimB) {
                        g.textOk = false;
                        break;
                    }
                    for (size_t j = 0; j < g.text.size(); ++j) if (g.text[j] != y.text[j]) g.text[j] = 'N';
                }
                int run = 0;
                for (char c : g.text) {
                    run = c == 'N' ? run + 1 : 0;
                    if (run >= 10) g.textOk = false;
                }
            }
        }
        // through the partner: when the walks of a group pass b whole, what they enter next
        for (Partner& g : grp) {
            if (g.b >= 0 && g.textOk && g.p > 0.5) {
                std::map<std::pair<int, int>, double> m2;
                for (int c : g.cls) m2[{cls[c].b2, cls[c].gap2}] += cls[c].mass;
                for (const Pair& x : pairs) {
                    const Way &ci = cls[x.ci], &cj = cls[x.cj];
                    if (ci.b == g.b && cj.b == g.b && ci.gap == g.gap && cj.gap == g.gap && ci.b2 == cj.b2 && ci.gap2 == cj.gap2) {
                        m2[{ci.b2, ci.gap2}] += x.mass;
                    }
                }
                std::pair<int, int> top{-1, 0};
                double mt = 0;
                for (auto& x : m2) if (x.first.first >= 0 && x.second > mt) { mt = x.second; top = x.first; }
                if (top.first < 0 || (top.first >> 1) == (g.b >> 1)) continue;
                g.b2 = top.first;
                g.gap2 = top.second;
                g.p2 = mt / tot;
                vector<int> mine;
                for (int c : g.cls) if (cls[c].b2 == g.b2 && cls[c].gap2 == g.gap2) mine.push_back(c);  // heaviest first, as g.cls is
                Decision x;
                if (!byWalk(s, g.b ^ 1, g.b2, cls[mine[0]].walk2, x)) continue;
                g.text2 = g.guess2 = x.text;
                g.trimA2 = x.trimA;
                g.trimB2 = x.trimB;
                g.ok2 = true;
                for (size_t i = 1; i < mine.size() && g.ok2; ++i) {
                    if ((cls[mine[i]].mass + cls[mine[i]].shared) / tot < 0.01 * g.p2) continue;
                    Decision y;
                    if (!byWalk(s, g.b ^ 1, g.b2, cls[mine[i]].walk2, y) || y.text.size() != g.text2.size() || y.trimA != g.trimA2
                        || y.trimB != g.trimB2) {
                        g.ok2 = false;
                        break;
                    }
                    for (size_t j = 0; j < g.text2.size(); ++j) if (g.text2[j] != y.text[j]) g.text2[j] = 'N';
                }
                int run = 0;
                for (char c : g.text2) {
                    run = c == 'N' ? run + 1 : 0;
                    if (run >= 10) g.ok2 = false;
                }
            }
        }
        // (The distance is asked only where most molecules go this way: elsewhere the mates of the others lie on it as well, where the
        // text is the same.) does the best way fit at all? Another version that the graph does not have: not all copies go this way. In
        // the text, or against most molecules: the way itself is not shown
        for (Partner& g : grp) {
            if (g.b >= 0 && std::max(g.p, g.exist) >= 0.5) {
                const int node = cls[g.cls[0]].best;
                const Col c = columns(w, node, g.gap);
                const Len l = g.p >= 0.5 ? distance(w, node, g.gap) : Len();
                if (c.odds > kColumnOdds) {
                    g.p = 0;
                    g.b2 = -1;
                    g.ok2 = false;
                    if (c.inText || c.most) g.textOk = false;
                    g.denied = g.denied || c.all;
                }
                if (l.odds > kLengthOdds + misfit * l.n) {
                    g.p = 0;
                    g.b2 = -1;
                    g.ok2 = false;
                    if (l.share > 0.5) g.textOk = false;
                    g.denied = g.denied || l.share > 0.99;
                }
            }
        }
        std::stable_sort(grp.begin(), grp.end(), [](const Partner& x, const Partner& y) {
            return x.p != y.p ? x.p > y.p : x.exist != y.exist ? x.exist > y.exist : x.sup > y.sup;
        });
        // (the groups hold indices into cls, which keeps its order)
        r.cls = std::move(cls);
        r.grp = std::move(grp);
        return r;
    }
    double rho = 0.02;  // share of molecules that belong to no hypothesis (foreign, chimeric, misread): learned, see solve()
    // prior of "two continuations in the sample", by kind of end (see kindOf): learned, see solve()
    double prior2[4] = {0.05, 0.05, 0.05, 0.05};
    // kinds of ends: the graph offers one contig end or several; the contig is longer than the horizon (its far part is its own) or not
    int kindOf(int a, int ways) const { return (ways <= 1 ? 0 : 1) + (s.length(a) > s.lib.reach + s.lib.readMax ? 0 : 2); }
};

// ---- from the posteriors of all ends to one answer
// -------------------------------------------------------------------------------------- A join is written when one side claims it (its
// molecules say: this, and nothing else, follows my end). A chain of joins is a true path when there is a root contig from which every
// join is claimed by the side nearer the root: then any copy of the root leads to it.
}  // namespace

Answer solve(const State& s, int threads, const Params& P, vector<EndResult>* keep) {
    threads = std::max(1, std::min(threads, 256));
    Engine E(s, P);
    const int n = s.ends();
    E.rho = kRhoStart;
    for (double& x : E.prior2) x = kPriorBoth;
    vector<EndResult> R(static_cast<size_t>(n));
    auto all = [&] {
        std::atomic<int> next{0};
        auto work = [&] {
            for (int a; (a = next++) < n;) R[a] = E.ask(a);
        };
        WorkerPool pool;
        for (int i = 1; i < std::max(1, threads); ++i) pool.emplace_back(work);
        work();
        for (auto& t : pool) t.join();
    };
    all();
    // the share of foreign molecules, from this library: at ends where the graph offers one single way on, the molecules that this way
    // cannot explain. (Ends where a quarter and more speak against it are left out: there the genome itself goes another way.)
    {
        double low = 0, of = 0;
        for (const EndResult& r : R) {
            if (r.asked && r.ways == 1 && r.nAll >= 10 && 4 * r.nLow < r.nAll) { low += r.nLow; of += r.nAll; }
        }
        E.rho = std::max(kRhoFloor, (low + 1) / (of + 50));
    }
    E.learnMisfit();
    all();
    // how often an end of this library shows two continuations, by what the graph offers there (one contig end, or several): from the
    // ends with enough molecules to know. This replaces a fixed prior.
    double k[4] = {0, 0, 0, 0}, m[4] = {0, 0, 0, 0};
    vector<double> seen[4];  // summed in the order of size: the same in every order of the contigs
    for (int a = 0; a < n; ++a) {
        const EndResult& r = R[a];
        if (r.asked && r.ways >= 1 && r.mols >= kBothMols) {
            const int c = E.kindOf(a, r.ways);
            m[c] += 1;
            seen[c].push_back(r.pBoth);
        }
    }
    for (int c = 0; c < 4; ++c) { ::steady::sort(seen[c].begin(), seen[c].end()); for (double x : seen[c]) k[c] += x; }
    for (int c = 0; c < 4; ++c) {
        E.prior2[c] = std::min(0.5, std::max(kBothFloor, (k[c] + kPriorBoth * kBothWeight) / (m[c] + kBothWeight)));
    }
    all();
    // ---- what the partner's side must show -------------------------------------------------------------------------------------------
    // the molecules of a cannot look through b (b goes on behind their horizon): what b is must then come from b itself
    auto seenWhole = [&](int a, const Partner& g) { return g.gap + s.length(g.b) <= R[a].horizon; };
    // depth of the 10 windows nearest to an end (without the outermost), and of the thinnest stretch of 5 windows of a contig
    auto depthNear = [&](int e) {
        const vector<float>& d = s.contigs[e >> 1].depth[e & 1];
        vector<float> x;
        const int n = int(d.size());
        for (int i = n > 2 ? 1 : 0; i < n && int(x.size()) < 10; ++i) x.push_back(d[i]);
        if (x.empty()) return 0.0;
        std::nth_element(x.begin(), x.begin() + long(x.size() / 2), x.end());
        return double(x[x.size() / 2]);
    };
    auto thinnestOf = [&](int c) {
        double best = 1e300;
        for (const vector<float>& d : s.contigs[c].depth) {  // from either end
            const int n = int(d.size()), lo = n > 3 ? 1 : 0, hi = n > 3 ? n - 1 : n, W = std::min(5, hi - lo);
            for (int i = lo; i + W <= hi; ++i) {
                double x = 0;
                for (int k = 0; k < W; ++k) x += d[i + k];
                best = std::min(best, x / W);
            }
        }
        return best > 1e299 ? 0.0 : best;
    };
    // asked again for every neighbour that any end has: once for all
    vector<double> nearDepth(static_cast<size_t>(n)), leastDepth(s.contigs.size());
    shares::parallel(nearDepth.size(), threads, [&](size_t e) { nearDepth[e] = depthNear(int(e)); });
    shares::parallel(leastDepth.size(), threads, [&](size_t c) { leastDepth[c] = thinnestOf(int(c)); });
    auto nearEnd = [&](int e) { return nearDepth[size_t(e)]; };
    auto thinnest = [&](int c) { return leastDepth[size_t(c)]; };
    // How far the depth wanders by itself in this library: two neighbouring stretches of 500 bases inside the long contigs, all of them,
    // read both ways, the log of their ratio, sorted. No bell curve: a library that loses some places has long tails, and they count.
    vector<double> wander;
    for (const Contig& c : s.contigs) {
        if (c.seq.size() < 10000) continue;
        for (const vector<float>& d : c.depth) {  // from both ends: a turned contig says the same
            auto mid = [&](int lo) {
                std::array<float, 5> x;
                std::copy(d.begin() + lo, d.begin() + lo + 5, x.begin());
                std::nth_element(x.begin(), x.begin() + 2, x.end());
                return double(x[2]);
            };
            for (int i = 10; i + 20 <= int(d.size()); i += 5) {
                const double x = mid(i), y = mid(i + 5);
                if (x > 0 && y > 0) wander.push_back(std::log(x / y));
            }
        }
    }
    ::steady::sort(wander.begin(), wander.end());
    // The depth at one place against the depth at its neighbour: how much better "one copy more here, where the neighbour stands once"
    // explains it than "as many as there". From the share of the pairs of neighbours that differ by as much as this.
    auto deeper = [&](double d, double than) {
        if (d <= 0 || than <= 0 || wander.size() < 200) return 1.0;
        const double x = std::log(d / than), n = double(wander.size()) + 1;
        const double same = double(wander.end() - std::lower_bound(wander.begin(), wander.end(), x) + 1) / n,
            twice = double(std::upper_bound(wander.begin(), wander.end(), x - std::log(2.0)) - wander.begin() + 1) / n;
        return std::min(kDoubleDepth, std::max(kEvenDepth, twice / same));
    };
    // Asked at the end y about its neighbour x at this distance, which is taken for granted: the chance that something else follows y as
    // well (another contig end, another copy whose way the graph does not have, a hole of the library). From y's molecules, or the prior
    // of such an end when it has none; and from its depth: one copy more at y than at x speaks for it.
    auto also = [&](int y, int x, int gap) {
        const EndResult& r = R[y];
        double o;
        if (r.asked && r.mols > 0) {
            double p = 0, ex = 0;
            for (const Partner& h : r.grp) if (h.b == x && h.gap == gap) { p = h.p; ex = h.exist; }
            o = ex > 0 ? 1 - p / ex : 1;
        } else o = E.prior2[E.kindOf(y, r.ways)];
        o = std::min(1 - 1e-9, std::max(1 - kCap, o));
        // near the ends of a contig fewer reads are counted than stand there: the depth of a short one is only a lower bound
        double much = deeper(nearEnd(y), nearEnd(x));
        if (s.length(x) < 500) much = std::min(1.0, much);
        if (s.length(y) < 500) much = std::max(1.0, much);
        const double odds = o / (1 - o) * much;
        return odds / (1 + odds);
    };
    // The hidden fork: when something else follows y too, y's first bases stand twice. Both neighbours are right only when the whole
    // contig y stands behind both: when even its thinnest stretch carries the sum of the two, that is, is nearer to the sum than to the
    // larger one alone. Otherwise one of the two meets a copy of y's beginning only, and nobody can say which: so half of that chance is
    // the risk of this join. (Of several others with the same weight the deepest counts, whatever their order.)
    auto risk = [&](int x, int y, int gap) {
        if (!P.forkCheck) return 0.0;
        double most = 0, dy = -1;
        const double dx = nearEnd(x);
        for (const Partner& h : R[y].grp) {
            if (h.b >= 0 && h.exist > 0 && !(h.b == x && h.gap == gap)) {
                const double d = nearEnd(h.b);
                if (h.exist > most || (h.exist == most && d > dy)) { most = h.exist; dy = d; }
            }
        }
        if (dy < 0) dy = dx;
        const double both = std::sqrt(std::max(dx, dy) * (dx + dy));
        return both <= 0 || thinnest(y >> 1) < both ? also(y, x, gap) / 2 : 0.0;
    };  // no depth known: as if it did not stand there twice
    auto forkRisk = [&](int a, const Partner& g) { return seenWhole(a, g) ? 0.0 : risk(a, g.b, g.gap); };
    // may a's claim "b follows me, whichever copy of me you take" carry a chain? Only when nothing else can follow a, by its depth too
    auto carries = [&](int a, int b, int gap) { return also(a, b, gap) <= 1 - kClaim; };
    // what the molecules of b say about this join: the probability that they show it at all
    auto consent = [&](int a, const Partner& g, bool& can) {
        const EndResult& rb = R[g.b];
        can = rb.asked && rb.mols > 0;
        double ex = 0;
        if (rb.asked) for (const Partner& h : rb.grp) if (h.b == a && h.gap == g.gap) ex = h.exist;
        return ex;
    };
    // do the molecules of a show another continuation, rather yes than no? (what a prior alone leaves open is not meant)
    auto rather = [&](int a, const Partner& g) {
        for (const Partner& h : R[a].grp) if (h.exist >= 0.5 && !(h.b == g.b && h.gap == g.gap)) return true;
        return false;
    };
    // Do b's molecules speak against this join, all of them? (Most of them may well go another way: b can stand at several places)
    auto deniedBy = [&](int a, const Partner& g) {
        for (const Partner& h : R[g.b].grp) if (h.b == a && h.gap == g.gap) return h.denied;
        return false;
    };
    // what an end is called by what it reads (outwards, the whole contig): the same in every order and orientation of the contig list
    vector<uint64_t> tag(static_cast<size_t>(n));
    shares::parallel(tag.size(), threads, [&](size_t a) {
        uint64_t h = 1469598103934665603ULL;
        for (char c : s.leave(int(a), s.length(int(a)))) h = (h ^ uint8_t(c)) * 1099511628211ULL;
        tag[a] = h;
    });
    // an edge is written from side a (= who); text: what both sides that speak agree on; dead: two distances, stays dead
    struct Edge {
        int a, b;
        double p;
        double sup;
        bool fromA, fromB;
        const Partner* g;
        int who;
        string text;
        bool dead = false;
        vector<int> loops{};
        double pg = 0;
    };
    // the same bases seen from the other side: N where the two do not say the same
    auto agree = [](Edge& e, const Partner& h) {
        const string t = rc(h.text);
        if (t.size() != e.text.size() || h.trimA != e.g->trimB || h.trimB != e.g->trimA) return;
        int run = 0;
        for (size_t i = 0; i < t.size(); ++i) {
            if (t[i] != e.text[i]) e.text[i] = 'N';
            run = e.text[i] == 'N' ? run + 1 : 0;
            if (run >= 10) e.dead = true;
        }
    };
    // which of the two sides writes the join: the surer (up to the cap), then the one with more molecules, then by name
    auto better = [&](int x, const Partner& g, double px, int y, const Partner& h, double py) {
        return std::make_tuple(std::min(kCap, px), g.sup, tag[x]) > std::make_tuple(std::min(kCap, py), h.sup, tag[y]);
    };
    auto turnTo = [&](Edge& e, int a, int b, const Partner& g, double pg) {
        const Partner& old = *e.g;
        e.a = e.who = a;
        e.b = b;
        e.g = &g;
        e.pg = pg;
        e.text = g.text;
        agree(e, old);
    };
    std::map<std::pair<int, int>, Edge> edges;
    vector<int> claim(size_t(n), -1);
    vector<string> why(static_cast<size_t>(n));
    vector<double> sure(size_t(n), 0);
    vector<char> carry(size_t(n), 0);  // of a claim: its probability with the risk of a hidden fork; whether it may carry a chain
    auto topOf = [&](int a) -> const Partner* {
        const EndResult& r = R[a];
        if (!r.asked || r.grp.empty()) return nullptr;
        const Partner& g = r.grp[0];
        return (g.b >= 0 && (g.b >> 1) != (a >> 1) && !s.contigs[g.b >> 1].closed && !E.pastGraph(g.b) && g.textOk && g.p >= kClaim
            && !r.loop && !deniedBy(a, g)) ? &g : nullptr;
    };
    shares::parallel(static_cast<size_t>(n), threads, [&](size_t end) {     // what an end says itself: nothing is asked here that another end writes
        const int a = int(end);
        const EndResult& r = R[a];
        if (!r.asked) { why[a] = r.note; return; }
        if (r.grp.empty()) { why[a] = "nothing found"; return; }
        const Partner& g = r.grp[0];
        char buf[200];
        snprintf(buf, sizeof buf, "best %s %d p %.4f, for %.0f against %.0f, two versions %.3f", g.b == -1 ? "unknown" : g.b == -2
            ? "several" : s.endName(g.b).c_str(), g.gap, g.p, g.sup, g.against, r.pBoth);
        why[a] = buf;
        if (topOf(a)) {
            sure[a] = g.p * (1 - forkRisk(a, g));
            carry[a] = carries(a, g.b, g.gap);
            if (sure[a] < kClaim) {
                snprintf(buf, sizeof buf,
                    "; but something else may follow %s too (chance %.3f), and it does not stand there as often: one of the two meets a "
                    "copy of its beginning only", s.endName(g.b).c_str(), also(g.b, a, g.gap));
                why[a] += buf;
            } else claim[a] = g.b;
        }
    });
    for (int a = 0; a < n; ++a) {
        if (claim[a] >= 0) {
            const int b = claim[a];
            const Partner* g = topOf(a);
            if (claim[b] >= 0 && claim[b] != a) {
                why[a] += "; but " + s.endName(b) + " claims another end";
                continue;
            }
            const auto key = std::make_pair(std::min(a, b), std::max(a, b));
            auto it = edges.find(key);
            if (it == edges.end()) {
                const double ps = sure[a];
                Edge e{a, b, ps, g->sup, true, false, g, a, g->text};
                e.pg = ps;
                edges.emplace(key, e);
            } else {
                Edge& e = it->second;
                if (e.g->gap != g->gap) { e.dead = true; continue; }
                e.fromB = true;
                const double ps = sure[a];
                e.p = std::max(e.p, ps);
                e.sup += g->sup;
                if (better(a, *g, ps, e.a, *e.g, e.pg)) turnTo(e, a, b, *g, ps);
                else agree(e, *g);
            }
        }
    }
    // "exists": the join holds in a part of the sample for sure (some copies of a repeat, one of two versions), claimed by neither side
    // for all
    for (int a = 0; a < n; ++a) {
        const EndResult& r = R[a];
        if (!r.asked) continue;
        for (size_t i = 0; i < r.grp.size() && i < 3; ++i) {
            const Partner& g = r.grp[i];
            if (g.b < 0 || (g.b >> 1) == (a >> 1) || s.contigs[g.b >> 1].closed || E.pastGraph(g.b) || !g.textOk
                || g.exist < kClaim || deniedBy(a, g) || (g.p >= kClaim && !r.loop)) {
                continue;
            }
            const int b = g.b;
            if (claim[b] >= 0 || claim[a] >= 0) continue;  // an end that is sure of one partner for all its copies keeps it
            const auto key = std::make_pair(std::min(a, b), std::max(a, b));
            auto it = edges.find(key);
            // how sure that the genome at hand shows it: sure when the versions are places of a repeat in one genome; only as sure as
            // this version's share of the molecules when they are two genomes in one sample. Which of the two is not known: half and
            // half.
            double pe = g.exist;
            double free = 1 - forkRisk(a, g);
            if (r.mols < kBothMols && rather(a, g) && !(g.gap + s.length(a) <= R[b].horizon)) {
                free *= 1 - risk(b, a, g.gap);
            }  // few molecules here, and they rather go elsewhere: the same question about this end itself
            if (g.exist * free < kClaim) {
                if (i == 0) {
                    why[a] += "; two neighbours at one of the two ends, and that contig does not stand there as often";
                }
                continue;
            }
            // an end with several continuations does not know which of its copies its molecules come from. Where b's own
            // molecules can speak (b is not looked through from a), they must show the same join; the weaker of the two witnesses
            // counts, once.
            if (!seenWhole(a, g)) {
                bool can = false;
                const double ex = consent(a, g, can);
                if (ex < kClaim) {
                    if (i == 0) {
                        why[a] += can ? "; " + s.endName(b) + " does not show it from its side"
                            : "; " + s.endName(b) + " has no molecules of its own to confirm it";
                    }
                    continue;
                }
                pe = std::min(pe, ex);
            }
            pe *= free;
            if (pe < kClaim) continue;
            if (it == edges.end()) {
                Edge e{a, b, pe, g.sup, false, false, &g, a, g.text};
                e.pg = pe;
                if (r.loop) e.loops.push_back(a);
                edges.emplace(key, e);
            } else if (it->second.g->gap != g.gap) it->second.dead = true;
            else if (!it->second.fromA && !it->second.fromB) {
                Edge& e = it->second;
                e.p = std::max(e.p, pe);
                if (r.loop) e.loops.push_back(a);
                if (e.a != a && better(a, g, pe, e.a, *e.g, e.pg)) { turnTo(e, a, b, g, pe); e.sup = g.sup; }
                else if (e.a != a) agree(e, g);
            }
        }
    }
    vector<Edge> list;
    for (auto& x : edges) if (!x.second.dead && x.second.p > 0) list.push_back(x.second);
    // Do the molecules of a join that holds in a part of the sample come from its two contigs, or from a relative that the assembly does
    // not hold (end_relatives.h)? Learned from all joins, and from every further neighbour that one end holds for likely.
    if constexpr (kMeta) if (P.relatives > 0) {
        using Key = std::tuple<int, int, int>;
        auto keyOf = [&](int a, int b, int gap) { return tag[a] <= tag[b] ? Key{a, b, gap} : Key{b, a, gap}; };
        std::map<Key, int> id;
        for (const Edge& e : list) id.emplace(keyOf(e.who, e.g->b, e.g->gap), 0);
        for (int a = 0; a < n; ++a) {
            for (const Partner& g : R[a].grp) {
                if (g.b < 0 || !g.textOk || g.exist < kLikely || (g.b >> 1) == (a >> 1) || s.contigs[g.b >> 1].closed || E.pastGraph(g.b)) {
                    continue;
                }
                id.emplace(keyOf(a, g.b, g.gap), 0);
            }
        }
        Engine::Wanted wanted;
        std::set<int> sides;
        vector<endrelatives::Candidate> all;
        for (auto& x : id) {
            const auto [a, b, gap] = x.first;
            x.second = int(all.size());
            all.emplace_back();
            all.back().gap = gap;
            all.back().heardA = R[a].mols > 0;
            all.back().heardB = R[b].mols > 0;
            wanted.insert({a, b, gap});
            wanted.insert({b, a, gap});
            sides.insert(a);
            sides.insert(b);
        }
        const vector<int> asked(sides.begin(), sides.end());
        std::atomic<size_t> next{0};
        auto work = [&] {                                     // every side of a join is written by one thread only
            for (size_t i; (i = next++) < asked.size();) {
                const int a = asked[i];
                EndResult r = E.ask(a, &wanted);
                for (Partner& g : r.grp) {
                    if (g.b < 0 || g.seen.empty()) continue;
                    const auto it = id.find(keyOf(a, g.b, g.gap));
                    if (it == id.end()) continue;
                    endrelatives::Candidate& c = all[size_t(it->second)];
                    if (std::get<0>(it->first) == a) { c.a = std::move(g.seen); continue; }
                    for (const endrelatives::Witness& q : g.seen) c.b.push_back(endrelatives::turned(q, g.gap));
                }
            }
        };
        WorkerPool pool;
        for (int i = 1; i < std::max(1, threads); ++i) pool.emplace_back(work);
        work();
        for (auto& t : pool) t.join();
        endrelatives::Learned learned;
        const vector<double> chance = endrelatives::judge(all, &learned, threads);
        size_t left = 0, part = 0;
        for (size_t i = 0; i < list.size(); ++i) {
            const Edge& e = list[i];
            const double x = chance[size_t(id.at(keyOf(e.who, e.g->b, e.g->gap)))];
            part += !e.fromA && !e.fromB;
            if (!e.fromA && !e.fromB && x * (1 + P.relatives) > 1) {
                char buf[200];
                snprintf(buf, sizeof buf, "; its molecules may be those of a relative that the assembly does not hold (chance %.3f)", x);
                why[e.a] += buf;
                why[e.b] += buf;
                const endrelatives::Candidate& c = all[size_t(id.at(keyOf(e.who, e.g->b, e.g->gap)))];
                std::fprintf(stderr, "[end-solver] open x=%s%c y=%s%c gap=%d p=%.6f relative=%.4f molecules=%zu,%zu\n",
                    s.contigs[e.who >> 1].name.c_str(), e.who & 1 ? '+' : '-', s.contigs[e.g->b >> 1].name.c_str(), e.g->b & 1 ? '-' : '+',
                    e.g->gap, e.p, x, c.a.size(), c.b.size());
                continue;
            }
            if (left != i) list[left] = list[i];
            ++left;
        }
        std::fprintf(stderr, "[end-solver] relatives: %d candidates, of %zu joins in a part of the sample %zu left open; chance by "
            "molecules of the weaker side", learned.candidates, part, list.size() - left);
        for (const double x : learned.relative) std::fprintf(stderr, " %.3f", x);
        std::fprintf(stderr, "; distances");
        for (const double x : learned.distance) std::fprintf(stderr, " %.3f", x);
        std::fprintf(stderr, "; mixed %.3f\n", learned.mixed);
        list.erase(list.begin() + long(left), list.end());
    }
    auto names = [&](const Edge& e) { return std::minmax(tag[e.a], tag[e.b]); };
    std::stable_sort(list.begin(), list.end(), [&](const Edge& x, const Edge& y) {
        const int mx = int(x.fromA) + int(x.fromB), my = int(y.fromA) + int(y.fromB);
        if ((mx == 2) != (my == 2)) return mx == 2;
        if ((mx > 0) != (my > 0)) return mx > 0;
        const double px = std::min(kCap, x.p), py = std::min(kCap, y.p);
        if (px != py) return px > py;
        if (x.sup != y.sup) return x.sup > y.sup;
        return names(x) < names(y);
    });
    // chains
    struct Link {
        int to = -1;
        bool mine = false, theirs = false;
        int edge = -1;
    };  // mine: claimed by this end
    vector<Link> link(static_cast<size_t>(n));
    vector<int> chosen;
    vector<char> blocked(size_t(n), 0);
    struct Thru {
        int x, y;
        const Partner* g;
        int from;
    };
    vector<Thru> thru;
    auto valid = [&](int a, int b, bool fa, bool fb) {
        // the chain that would arise: leftwards from a, rightwards from b
        vector<std::pair<bool, bool>> left, right;  // (claimed by the contig nearer the new join, by the farther one)
        bool circle = false;
        for (int e = a ^ 1, guard = 0; link[e].to >= 0 && guard < n; ++guard) {
            left.push_back({link[e].mine, link[e].theirs});
            const int o = link[e].to;
            if ((o >> 1) == (b >> 1)) { circle = true; break; }
            e = o ^ 1;
        }
        for (int e = b ^ 1, guard = 0; link[e].to >= 0 && guard < n && !circle; ++guard) {
            right.push_back({link[e].mine, link[e].theirs});
            e = link[e].to ^ 1;
        }
        if ((a >> 1) == (b >> 1)) circle = true;
        if (circle) {
            if (!(fa && fb)) return false;
            for (auto& x : left) if (!(x.first && x.second)) return false;
            return true;
        }
        // order along the chain: reversed left, the new join, right. forward = claimed by the left contig of a join
        vector<std::pair<bool, bool>> seq;  // (forward, backward)
        for (size_t i = left.size(); i-- > 0;) seq.push_back({left[i].second, left[i].first});
        seq.push_back({fa, fb});
        for (auto& x : right) seq.push_back({x.first, x.second});
        // one join of the chain need only exist (it picks the copies); to its left every join must be claimed backwards, to its right
        // forwards
        const int m = int(seq.size());
        for (int r = 0; r < m; ++r) {
            bool ok = true;
            for (int i = 0; i < m && ok; ++i) ok = i == r || (i < r ? seq[i].second : seq[i].first);
            if (ok) return true;
        }
        return false;
    };
    for (size_t i = 0; i < list.size(); ++i) {
        const Edge& e = list[i];
        if (link[e.a].to == e.b) continue;  // made already, through a neighbour
        if (link[e.a].to >= 0 || link[e.b].to >= 0) {
            for (int x : {e.a, e.b}) if (link[x].to < 0) why[x] += "; the partner is taken";
            continue;
        }
        if (blocked[e.a] || blocked[e.b]) {
            for (int x : {e.a, e.b}) {
                if (!blocked[x]) why[x] += "; the partner was reached over a loop, which copy of it is not known";
            }
            continue;
        }
        const bool ca = e.fromA && carry[e.a], cb = e.fromB && carry[e.b];  // what may carry a chain
        if (!valid(e.a, e.b, ca, cb)) {
            for (int x : {e.a, e.b}) why[x] += "; would lead from one copy of a repeat into another";
            continue;
        }
        // a join that only exists, seen from an end whose walks come back to where they began (tandem repeat): how often the unit is
        // passed is not known, so nothing may be chained on behind the partner
        if (!e.fromA && !e.fromB && !e.loops.empty()) {
            bool taken = false;
            for (int x : e.loops) taken = taken || link[(x == e.a ? e.b : e.a) ^ 1].to >= 0;
            if (taken) { why[e.who] += "; seen over a loop, and the partner is in a chain already"; continue; }
            for (int x : e.loops) blocked[(x == e.a ? e.b : e.a) ^ 1] = 1;
        }
        link[e.a] = {e.b, ca, cb, int(i)};
        link[e.b] = {e.a, cb, ca, int(i)};
        chosen.push_back(int(i));
        // what a side that claims this join also claims beyond its partner
        for (int side = 0; side < 2; ++side) {
            const int from = side ? e.b : e.a, to = side ? e.a : e.b;
            if (!(side ? e.fromB : e.fromA)) continue;
            const Partner* g = topOf(from);
            if (!g || g->b != to || !g->ok2 || g->p2 < kClaim) continue;
            if (R[to].loop || R[to ^ 1].loop) continue;  // the contig in between lies on a loop: how often it is passed is not known
            const int x = to ^ 1, y = g->b2;
            if (blocked[x] || blocked[y]) continue;
            if (s.contigs[y >> 1].closed || link[x].to >= 0 || link[y].to >= 0 || (x >> 1) == (y >> 1)) continue;
            const Partner* gy = topOf(y);
            const bool back = gy && gy->b == x;
            if (back && gy->gap != g->gap2) continue;
            if (E.pastGraph(y)) continue;
            // the same question as at every join: does something else stand before y as well? (unless the molecules of `from` look
            // through y too)
            if (g->gap + s.length(to) + g->gap2 + s.length(y) > R[from].horizon && g->p2 * (1 - risk(x, y, g->gap2)) < kClaim) {
                why[x] += "; something else may follow " + s.endName(y) + " too, and it does not stand there as often";
                continue;
            }
            if (claim[y] >= 0 && claim[y] != x) continue;  // y itself is sure of another partner
            const bool fwd = carry[from], rev = back && carry[y];
            if (!valid(x, y, fwd, rev)) continue;
            link[x] = {y, fwd, rev, -1};
            link[y] = {x, rev, fwd, -1};
            thru.push_back({x, y, g, from});
        }
    }
    Answer ans;
    auto join = [&](int a, int b, int trimA, int trimB, const string& text, const string& guess, double p, const string& reason,
        const vector<int>& walk) {
        Decision x;
        x.kind = Decision::Join;
        x.a = a;
        x.b = b;
        x.trimA = trimA;
        x.trimB = trimB;
        x.text = text;
        x.guess = guess;
        x.p = p;
        x.why = reason;
        x.walked = true;
        x.walk = walk;
        ans.d.push_back(x);
    };
    vector<char> said(size_t(n), 0);
    for (int i : chosen) {
        const Edge& e = list[i];
        const Partner& g = *e.g;
        char buf[200];
        snprintf(buf, sizeof buf, "%s, %.0f molecules for, %.0f against", e.fromA && e.fromB ? "claimed from both sides"
            : e.fromA || e.fromB ? "claimed from one side" : "holds in a part of the sample (p: the weaker of the two ends that show it)",
            g.sup, g.against);
        join(e.who, g.b, g.trimA, g.trimB, e.text, g.guess, std::min(kCap, e.p), buf, R[e.who].cls[g.cls[0]].walk);
        said[e.a] = said[e.b] = 1;
    }
    for (const Thru& x : thru) {
        const Partner& g = *x.g;
        char buf[200];
        snprintf(buf, sizeof buf, "claimed by %s through %s", s.endName(x.from).c_str(), s.contigs[x.x >> 1].name.c_str());
        const vector<Way>& ways = R[x.from].cls;
        const auto way = std::find_if(g.cls.begin(), g.cls.end(), [&](int c) { return ways[c].b2 == g.b2 && ways[c].gap2 == g.gap2; });
        join(x.x, x.y, g.trimA2, g.trimB2, g.text2, g.guess2, std::min(kCap, g.p2), buf, ways[*way].walk2);
        said[x.x] = said[x.y] = 1;
    }
    // Where the graph has no way on, the posterior above has no hypothesis and stays silent. There the bridge prover (end_bridge.h)
    // speaks: molecules that stand on both ends, and the reads at the two tips laid over each other. Its proof stands alone (no walk, no
    // posterior of this solver enters it), so nothing is counted twice. Only ends that are open here are given, and only where no chain
    // through a repeat can arise.
    if (P.bridges) {
        Answer other;
        const bool lean = memplan::lean();
        if (lean) { E.letGo(); util::giveBackMemory(); }
        try {
            if (!P.room || P.room(endbridge::needs(s), "bridges between contig ends")) other = endbridge::solve(s, threads);
        } catch (const std::bad_alloc&) {             // --meta: what the graph says stands without it
            if (!lean) throw;
            util::leftOut("bridges between contig ends", "not enough memory");
        }
        if (lean) util::giveBackMemory();
        for (Decision& d : other.d) {
            if (d.kind == Decision::Open) continue;
            if (tag[d.a] > tag[d.b]) {
                std::swap(d.a, d.b);
                std::swap(d.trimA, d.trimB);
                d.text = rc(d.text);
                d.guess = rc(d.guess);
            }
            // a pure overlap may be cut from either side: always from b, when both contigs hold the same bases there
            if (d.kind == Decision::Join && d.text.empty() && d.trimA > 0 && d.trimB == 0
                && s.leave(d.a, d.trimA) == s.enter(d.b, d.trimA)) {
                std::swap(d.trimA, d.trimB);
            }
        }
        auto key = [&](const Decision& x) {
            const bool o = x.kind == Decision::Open;
            return std::make_tuple(o, o ? uint64_t(0) : tag[x.a], o ? uint64_t(0) : tag[x.b]);
        };
        std::stable_sort(other.d.begin(), other.d.end(), [&](const Decision& x, const Decision& y) { return key(x) < key(y); });
        for (const Decision& d : other.d) {
            if (d.kind != Decision::Join && d.kind != Decision::Link) continue;
            // not its links "the graph holds several ways": there the posterior has hypotheses of its own
            const bool bridge = d.kind == Decision::Join && d.why.rfind("bridge;", 0) == 0, loose = d.kind == Decision::Link
                && d.why.rfind("link;", 0) == 0;
            if (!bridge && !loose) continue;
            if (said[d.a] || said[d.b] || link[d.a].to >= 0 || link[d.b].to >= 0 || blocked[d.a] || blocked[d.b]) {
                continue;
            }
            // the proof of the bridge says that the two ends meet, not that every copy of them does: an end whose own molecules show
            // another neighbour stands several times
            bool more = false;
            for (int x : {d.a, d.b}) {
                const EndResult& r = R[x];
                if (!r.asked) continue;
                for (const Partner& h : r.grp) {
                    more = more || (h.b >= 0 && h.b != (x == d.a ? d.b : d.a) && h.exist >= 0.5);
                }
            }
            if (more) continue;
            if (!valid(d.a, d.b, true, true)) continue;
            link[d.a] = {d.b, true, true, -1};
            link[d.b] = {d.a, true, true, -1};
            said[d.a] = said[d.b] = 1;
            Decision x = d;
            x.p = std::min(kCap, d.p);
            x.offReads = true;
            x.why = "no way in the graph: " + d.why;
            ans.d.push_back(x);
        }
    }
    for (int a = 0; a < n; ++a) if (!said[a] && !s.contigs[a >> 1].closed) ans.open(a, why[a]);
    if (keep) *keep = std::move(R);
    return ans;
}

}  // namespace endsolver
}  // namespace ts
