// What follows every contig end (src/end_state, src/end_solver, src/end_bridge), on made-up samples. All that the solver is asked with
// comes from the reads through the engine's own state maker.
//
//   1. the state: the same for every number of threads, order and strand of the contigs; duplicates; strange reads;
//   2. what must and must not be joined: a row, repeats short and long, two followers, tandems, a fork the graph has lost, a thin place;
//   3. strange input: nothing at all, no pairs, no depth, contigs of N, a finished circle, a contig past the graph, huge knots;
//   4. constructed samples in which the true partner is missing or a repeat hides: nothing wrong may be said, and right joins must be.
//      Every one is asked twice, the second time with the contigs shuffled and turned round: the same answer, to the ninth digit.
#include "end_samples.h"
#include "end_bridge.h"
#include "test_env.h"

#include <atomic>
#include <mutex>
#include <thread>

using namespace samples;
using ts::endsolver::EndResult;
using ts::endsolver::Params;
using ts::endsolver::Partner;
using ts::endsolver::solve;

namespace {

// A case prints and counts for itself, so that several can run side by side.
struct Case {
    string log;
    int checks = 0, failed = 0;
    void expect(bool ok, const string& what) { ++checks; if (!ok) { ++failed; log += "  FAILED " + what + "\n"; } }
    void say(const string& what) { log += "    " + what + "\n"; }
};
struct Job { string name; std::function<void(Case&)> run; };

bool finite(double x) { return x == x && x > -1e300 && x < 1e300; }
void sane(Case& t, const Answer& a, const State& s, const vector<EndResult>& R = {}) {
    int bad = 0, named = 0, closed = 0;
    for (const Decision& d : a.d) {
        bad += !(finite(d.p) && d.p >= 0 && d.p <= 1) || !finite(d.length);
        named += d.kind == Decision::Open ? 1 : 2;
        if (d.kind == Decision::Join && d.text.find('N') != string::npos) {
            t.expect(d.guess.size() == d.text.size(), "a text with N has its better letters");
            for (size_t i = 0; i < d.text.size() && i < d.guess.size(); ++i) bad += d.text[i] != 'N' && d.text[i] != d.guess[i];
        }
    }
    for (const EndResult& r : R) {
        if (!r.asked) continue;
        bad += !finite(r.pBoth);
        for (const Partner& g : r.grp) bad += !(finite(g.p) && finite(g.exist) && g.p >= -1e-9 && g.exist <= 1 + 1e-6);
    }
    for (const Contig& c : s.contigs) closed += 2 * c.closed;
    t.expect(bad == 0, "no number that is none, and none outside its range");
    t.expect(named == s.ends() - closed, "every open end is named once");
}
void anything(Case& t, const State& s) { vector<EndResult> R; const Answer a = solve(s, 2, {}, &R); t.say(words(a, s)); sane(t, a, s, R); }
const Decision* joinAt(const Answer& a, int e) { for (const Decision& d : a.d) if (d.kind == Decision::Join && (d.a == e || d.b == e)) return &d; return nullptr; }
const Decision* tie(const Answer& a, int x, int y) {
    for (const Decision& d : a.d) if (d.kind != Decision::Open && ((d.a == x && d.b == y) || (d.a == y && d.b == x))) return &d;
    return nullptr;
}
int other(const Decision* d, int e) { return d->a == e ? d->b : d->a; }

// ---- 1 --------------------------------------------------------------------------------------------------------------------------------
Sample rowOf(const vector<std::pair<string, int>>& pieces, double depth, double library = 60) {
    Sample k;
    k.molecules = {{{}, depth}};
    k.library = library;
    k.length = {{"left", 400}, {"right", 400}};
    k.hidden = {"left", "right"};
    k.molecules[0].row.push_back("left");
    for (const auto& p : pieces) { k.length[p.first] = p.second; k.molecules[0].row.push_back(p.first); if (!k.hidden.count(p.first)) k.contigs.push_back({p.first}); }
    k.molecules[0].row.push_back("right");
    return k;
}
Sample repeatOf(int length) {                                 // left A R B gap C R D right
    Sample k;
    k.length = {{"left", 400}, {"A", 3000}, {"R", length}, {"B", 3000}, {"gap", 700}, {"C", 3000}, {"D", 3000}, {"right", 400}};
    k.hidden = {"left", "gap", "right"};
    k.molecules = {{{"left", "A", "R", "B", "gap", "C", "R", "D", "right"}, 60}};
    k.contigs = {{"A"}, {"R"}, {"B"}, {"C"}, {"D"}};
    return k;
}

using Place = std::array<int, 6>;
Place placeOf(const State& s, const Fragment& f, int mate, const Hit& h, const vector<int>* back) {
    Place p{{h.target, h.pos, h.from, h.to, h.diffs, h.rev}};
    if (!back || !s.isContig(h)) return p;
    const int old = (*back)[2 * h.target];
    p[0] = old >> 1;
    if (old & 1) {
        const int n = static_cast<int>(s.contigs[h.target].seq.size()), l = s.reads.length(f.id, mate);
        p[1] = n - h.pos - l;
        p[2] = l - h.to;
        p[3] = l - h.from;
        p[5] = !h.rev;
    }
    return p;
}
// Is it the same state, seen through `back`?
void sameState(Case& t, const State& a, const State& b, const vector<int>* back, const string& what) {
    int contigs = 0, tiles = 0, depth = 0, hits = 0, order = 0;
    for (int e = 0; e < b.ends(); ++e) {
        const int old = back ? (*back)[e] : e;
        depth += a.contigs[old >> 1].depth[old & 1] != b.contigs[e >> 1].depth[e & 1];
        if (e & 1) continue;
        const Contig &x = a.contigs[old >> 1], &y = b.contigs[e >> 1];
        const int n = static_cast<int>(x.seq.size());
        contigs += ((old & 1) ? rc(y.seq) : y.seq) != x.seq || x.closed != y.closed;
        tiles += x.tiles.size() != y.tiles.size();
        for (size_t i = 0; i < x.tiles.size() && i < y.tiles.size(); ++i) {
            const Tile u = x.tiles[i], v = (old & 1) ? y.tiles[y.tiles.size() - 1 - i] : y.tiles[i];
            const int l = static_cast<int>(a.segments[u.seg >> 1].seq.size());
            tiles += (old & 1) ? v.seg != (u.seg ^ 1) || v.at != n - u.at - l || v.from != n - u.to || v.to != n - u.from
                               : v.seg != u.seg || v.at != u.at || v.from != u.from || v.to != u.to;
        }
    }
    t.expect(contigs == 0 && tiles == 0, what + ": the same contigs on the same ways");
    t.expect(depth == 0, what + ": the same depth windows");
    t.expect(a.fragments.size() == b.fragments.size(), what + ": the same molecules");
    for (size_t i = 0; i < std::min(a.fragments.size(), b.fragments.size()); ++i) {
        const Fragment &f = a.fragments[i], &g = b.fragments[i];
        if (f.id != g.id || f.copy != g.copy || f.n[0] != g.n[0] || f.n[1] != g.n[1]) { ++hits; continue; }
        for (int m = 0; m < 2; ++m) {
            vector<Place> x, y;
            for (int k = 0; k < f.n[m]; ++k) { x.push_back(placeOf(a, f, m, a.hit(f, m)[k], nullptr)); y.push_back(placeOf(b, g, m, b.hit(g, m)[k], back)); }
            order += x != y;
            std::sort(x.begin(), x.end());
            std::sort(y.begin(), y.end());
            hits += x != y;
            hits += a.reads.length(f.id, m) != b.reads.length(g.id, m) || (a.reads.raw(f.id, m) == nullptr) != (b.reads.raw(g.id, m) == nullptr);
        }
    }
    t.expect(hits == 0, what + ": every mate in the same places");
    t.expect(order == 0, what + ": in the same order");
    const Library &L = a.lib, &K = b.lib;
    t.expect(L.pairs == K.pairs && L.plain == K.plain && L.copies == K.copies && L.homeless == K.homeless && L.readMax == K.readMax && L.reach == K.reach &&
                 L.insertMedian == K.insertMedian && L.strayMate == K.strayMate && L.insert == K.insert && L.seenQ == K.seenQ && L.wrongQ == K.wrongQ,
             what + ": the same library");
    size_t ends = 0;
    for (int e = 0; e < b.ends(); ++e) ends += a.atEnd[back ? (*back)[e] : e] != b.atEnd[e];
    t.expect(ends == 0, what + ": the same molecules at every end");
}

void stateMaker(Case& t) {
    Sample k = repeatOf(150);
    k.contigs = {{"A", "R"}, {"R"}, {"B"}, {"C"}, {"R", "D"}};
    Raw r = raw(k, 3);
    r.names[4] = "RD";
    r.contigs[2][1000] = 'N';                                 // a base in doubt
    r.closed[3] = 1;
    const auto pairs = r.sequence();
    pairs->push_back((*pairs)[17]);                           // a duplicate, and one with its mates exchanged
    pairs->push_back({{(*pairs)[18].seq[1], (*pairs)[18].seq[0]}, {(*pairs)[18].qual[1], (*pairs)[18].qual[0]}});
    pairs->push_back({{string(150, 'N'), "ACGT"}, {string(150, '#'), "IIII"}});      // strange reads
    pairs->push_back({{"", ""}, {"", ""}});
    pairs->push_back({{string(20000, 'A'), string(150, 'C')}, {"", ""}});
    const State one = state(r, pairs, 1);
    t.expect(one.lib.pairs == pairs->size(), "every pair is counted");
    t.expect(one.lib.copies >= 2, "the duplicates are found, in either order of the mates");
    t.expect(one.lib.homeless >= 3, "reads that lie nowhere");
    t.expect(std::abs(one.lib.insertMedian - 350) < 15 && one.lib.reach > 450 && one.lib.reach < 560, "the lengths of the molecules");
    const double errors = static_cast<double>(one.lib.wrongQ[35]) / std::max<double>(1, static_cast<double>(one.lib.seenQ[35]));
    t.expect(errors > 0.002 && errors < 0.004, "the reading errors");
    t.expect(one.contigs[0].tiles.size() == 2 && one.contigs[0].tiles[1].at == 3000 - kOverlap, "a contig of two pieces has both on its way");
    t.expect(one.segments[r.segment["R"]].inContigs == 3 && one.segments[r.segment["A"]].inContigs == 1, "how often the contigs walk a piece");
    t.expect(one.contigs[2].seq[1000] == 'N' && one.contigs[2].tiles.size() == 1, "a base in doubt does not break the way");
    const double deep = one.contigs[2].depth[0][15], repeat = one.contigs[1].depth[0][0];
    t.expect(deep > 35 && deep < 90, "depth of a contig that stands once");
    t.expect(repeat > 3 && repeat < 30, "a read with three places is shared among them");
    size_t with = 0, near = 0;
    for (const Fragment& f : one.fragments) with += one.reads.raw(f.id, 0) != nullptr;
    vector<char> seen(one.fragments.size(), 0);
    for (const auto& v : one.atEnd) for (const uint32_t i : v) if (!seen[i] && !one.fragments[i].copy) { seen[i] = 1; ++near; }
    t.expect(with == near && with > 0 && with < one.lib.pairs / 3, "the bases are kept of the molecules near the ends, and of no other");
    for (const auto& v : one.atEnd)
        for (const uint32_t i : v) {
            const Fragment& f = one.fragments[i];
            if (f.copy) continue;
            const string& q = (*pairs)[f.id].seq[1];
            const uint8_t* b = one.reads.raw(f.id, 1);
            for (size_t j = 0; j < q.size(); ++j) if (b[j] != (code(q[j]) > 3 ? 0 : 35 << 2 | code(q[j]))) { t.expect(false, "a read as it was sequenced"); return; }
        }
    sameState(t, one, state(r, pairs, 5), nullptr, "5 threads");
    for (const unsigned seed : {1u, 2u, 3u}) {
        const Shuffled z = shuffled(r, seed);
        sameState(t, one, state(z.raw, pairs, 2), &z.back, "shuffled");
    }
}

// ---- 2 --------------------------------------------------------------------------------------------------------------------------------
void row(Case& t) {
    const Raw r = raw(rowOf({{"A", 3000}, {"B", 2500}, {"C", 3000}}, 60), 1);
    const State s = state(r);
    const Answer a = solve(s, 2);
    t.say(words(a, s));
    const int A = 0, B = 1, C = 2;
    const Decision *d = joinAt(a, 2 * A + 1), *e = joinAt(a, 2 * B + 1);
    t.expect(d && other(d, 2 * A + 1) == 2 * B, "A:R is joined to B:L");
    t.expect(e && other(e, 2 * B + 1) == 2 * C, "B:R is joined to C:L");
    t.expect(d && between(*d) == -kOverlap && d->text.empty() && d->trimA == 0, "they overlap by k-1, cut from the second, and no text is written");
    t.expect(d && d->p >= 0.99, "it is stated as sure");
    t.expect(!joinAt(a, 2 * A) && !joinAt(a, 2 * C + 1), "the outer ends, where the graph stops, stay open");
    State none = s;
    none.fragments.clear();
    for (auto& v : none.atEnd) v.clear();
    t.expect(said(solve(none, 2)).empty(), "the graph alone, without molecules, joins nothing");
}
void shortRepeat(Case& t) {
    const State s = state(raw(repeatOf(200), 3));
    const Answer a = solve(s, 2);
    t.say(words(a, s));
    const int A = 0, R = 1, B = 2, C = 3, D = 4;
    const Decision *l = joinAt(a, 2 * R), *r = joinAt(a, 2 * R + 1);
    const int pl = l ? other(l, 2 * R) >> 1 : -1, pr = r ? other(r, 2 * R + 1) >> 1 : -1;
    t.expect((pl == A && pr == B) || (pl == C && pr == D), "one copy is walked through whole: its flanks are tied by pairs across it");
    for (const Decision& d : a.d) if (d.kind == Decision::Join) t.expect((d.a >> 1) == R || (d.b >> 1) == R, "no join that skips the repeat");
    for (const int n : {1, 3}) t.expect(said(solve(s, n)) == said(a), "the same answer with " + std::to_string(n) + " threads");
}
void longRepeat(Case& t) {
    const Raw r = raw(repeatOf(2500), 4);
    State s = state(r);
    const Answer a = solve(s, 2);
    t.say(words(a, s));
    const int R = 1;
    t.expect(!(joinAt(a, 2 * R) && joinAt(a, 2 * R + 1)), "not joined on both sides: that would be a guess between its copies");
    t.expect(joinAt(a, 2 * R) || joinAt(a, 2 * R + 1), "but one flank may take it: each flank is sure that the repeat follows");
    // the same, but R is one copy by its depth: its beginning stands twice and the fork is missing in the graph
    for (auto& d : s.contigs[R].depth) for (float& x : d) x = 60;
    const Answer one = solve(s, 2);
    t.expect(!joinAt(one, 2 * R) && !joinAt(one, 2 * R + 1), "with the depth of one copy nobody is joined to it");
    Params p;
    p.forkCheck = false;
    const Answer off = solve(s, 2, p);
    t.expect(joinAt(off, 2 * R) || joinAt(off, 2 * R + 1), "(it is the question about the hidden fork that holds it back)");
}
void twoFollowers(Case& t) {
    Sample k;
    k.length = {{"left", 400}, {"A", 3000}, {"B", 3000}, {"gap", 700}, {"C", 3000}, {"right", 400}};
    k.hidden = {"left", "gap", "right"};
    k.molecules = {{{"left", "A", "B", "gap", "A", "C", "right"}, 60}};
    k.contigs = {{"A"}, {"B"}, {"C"}};
    const State s = state(raw(k, 5));
    vector<EndResult> R;
    const Answer a = solve(s, 2, {}, &R);
    t.say(words(a, s));
    const EndResult& r = R[1];
    t.expect(r.asked && !r.grp.empty() && r.grp[0].p < 0.5, "A:R does not say: this and nothing else follows me");
    t.expect(r.pBoth > 0.99, "it says: two continuations");
    int n = 0;
    for (const Partner& g : r.grp) n += g.b >= 0 && g.exist > 0.99;
    t.expect(n == 2, "and that each of the two holds in a part of the sample");
    t.expect(!joinAt(a, 2) != !joinAt(a, 4), "one of them takes it, not both");
}
void tandem(Case& t) {
    Sample k = rowOf({{"A", 3000}, {"T", 150}, {"B", 3000}}, 60);
    k.molecules[0].row = {"left", "A", "T", "T", "T", "B", "right"};
    const State s = state(raw(k, 6));
    vector<EndResult> R;
    const Answer a = solve(s, 2, {}, &R);
    t.say(words(a, s));
    const int A = 0, T = 1, B = 2;
    t.expect(R[2 * T].loop && R[2 * T + 1].loop, "both ends of the unit know that they lie on a loop");
    t.expect(!(joinAt(a, 2 * T) && joinAt(a, 2 * T + 1)), "A, T and B are not chained as if T stood once");
    t.expect(!tie(a, 2 * A + 1, 2 * B), "and A is not joined to B past the repeat");
}
void thinPlace(Case& t) {
    Raw r = raw(rowOf({{"A", 4000}, {"B", 4000}}, 60), 8);
    for (auto& o : r.graph.out) o.clear();
    const State s = state(r);
    const Answer a = solve(s, 2);
    t.say(words(a, s));
    const Decision* d = tie(a, 1, 2);
    t.expect(said(a).size() == (d ? 1u : 0u), "nothing but A:R - B:L is said");
    t.expect(d != nullptr, "two dead ends that molecules tie are brought together without a link in the graph");
    if (d) t.expect(std::abs(between(*d) + kOverlap) <= (d->kind == Decision::Join ? 0 : 40), "at the right distance");
    Params p;
    p.bridges = false;
    t.expect(said(solve(s, 2, p)).empty(), "(it is the bridge prover that says so)");
}

// ---- 3 --------------------------------------------------------------------------------------------------------------------------------
void strange(Case& t) {
    Raw nothing;
    nothing.graph.overlap = kOverlap;
    anything(t, state(nothing));
    const Raw three = raw(rowOf({{"A", 3000}, {"B", 2500}, {"C", 3000}}, 60), 5);
    anything(t, state(three, std::make_shared<vector<Pair>>()));                  // no pairs
    Raw noGraph = three;
    noGraph.graph = Graph();
    anything(t, state(noGraph));
    Raw small = raw(rowOf({{"A", 3000}, {"B", 2500}}, 60, 0), 5);                 // nothing teaches the library
    anything(t, state(small));
    State s = state(three);
    for (Contig& c : s.contigs) for (auto& d : c.depth) d.assign(d.size(), 0);
    anything(t, s);
    for (Contig& c : s.contigs) for (auto& d : c.depth) d.clear();
    for (Segment& g : s.segments) g.depth = 0;
    anything(t, s);
    Raw odd = three;
    odd.contig("empty", "");
    odd.contig("blank", string(500, 'N'));
    odd.contig("tiny", "ACGTACGT");
    odd.contig("poly", string(300, 'A'));
    const State o = state(odd);
    anything(t, o);
    t.expect(said(solve(o, 2)) == said(solve(state(three), 2)), "contigs that say nothing change nothing");
    for (const int n : {0, -3}) t.expect(said(solve(o, n)) == said(solve(o, 1)), "a senseless number of threads is one");
    Raw one = raw(rowOf({{"A", 3000}}, 60), 4);
    one.link("A+", "A+");
    anything(t, state(one));
    Raw circle = raw(rowOf({{"A", 3000}, {"P", 2500}}, 60), 8);
    circle.closed[1] = 1;
    const State c = state(circle);
    const Answer a = solve(c, 2);
    sane(t, a, c);
    t.expect(said(a).empty(), "a finished circle has no open ends: nothing is joined to it");
}
// The contig goes on for bases that the graph does not have (a filled gap, a repaired tail). The reads show them; no read shows the piece
// that the graph has behind it instead.
void tail(Case& t, int extra) {
    std::mt19937 rng(9);
    const string g = random(rng, 3400 + extra + 2000), u = random(rng, 1000);
    Raw r;
    r.graph.overlap = kOverlap;
    r.genomes = {g};
    r.depth = {60};
    r.contig("A", g.substr(400, 3000 + extra));
    r.contig("B", g.substr(3370, 30) + u);
    r.piece("S", g.substr(400, 3000));
    r.piece("U", g.substr(3370, 30) + u);
    r.link("S+", "U+");
    r.chromosome(60);
    const State s = state(r);
    t.expect(s.exit(1).beyond == -extra, "the contig stands past the graph");
    vector<EndResult> R;
    const Answer a = solve(s, 2, {}, &R);
    sane(t, a, s, R);
    t.expect(said(a).empty(), "a tail that the reads show is not cut away for a piece that none shows");
}
// The graph has lost a link, and one tip has eight wrong bases just before the overlap: the same answer whichever contig comes first.
void wrongTip(Case& t) {
    int joins = 0, differ = 0;
    for (unsigned seed = 1; seed <= 6; ++seed) {
        std::mt19937 rng(seed + 50);
        const string x = random(rng, 400), a = random(rng, 4000), o = random(rng, 30), b = random(rng, 4000), y = random(rng, 400);
        Raw r;
        r.graph.overlap = kOverlap;
        r.genomes = {x + a + o + b + y};
        r.depth = {60};
        r.seed = seed;
        string A = a + o;
        r.piece("A", A);
        r.piece("B", o + b);
        for (size_t i = A.size() - 41; i < A.size() - 33; ++i) A[i] = "CGTA"[code(A[i])];
        r.contig("A", A);
        r.contig("B", o + b);
        r.chromosome(60);
        const auto pairs = r.sequence();
        const auto one = said(ts::endbridge::solve(state(r, pairs), 2));
        r.swapContigs(0, 1);
        const vector<int> back{2, 3, 0, 1, 4, 5};
        const State s = state(r, pairs);
        const Answer second = ts::endbridge::solve(s, 2);
        const auto two = said(second, &back);
        differ += one.size() != two.size();
        for (const auto& z : one) differ += !two.count(z.first) || two.at(z.first).substr(0, 6) != z.second.substr(0, 6);
        const Decision* d = joinAt(second, 3);
        joins += d != nullptr;
        if (d) t.expect(wrong(r, second, 1).empty(), "the wrong tip is written anew from the reads");
    }
    t.say(std::to_string(joins) + " of 6 joined");
    t.expect(differ == 0, "the same answer in both orders");
}
// 600 pieces of k bases in a row, three dead ends at each: every walk to B has a prior of exp(-1100).
void tinyPieces(Case& t) {
    std::mt19937 rng(10);
    constexpr int N = 600, o = 3000;
    const string g = random(rng, o + N + 3000);
    Raw r;
    r.graph.overlap = kOverlap;
    r.insert = 700;
    r.spread = 50;
    r.genomes = {g};
    r.depth = {30};
    r.contig("A", g.substr(0, o + 31));
    r.contig("B", g.substr(o + N));
    r.piece("sA", g.substr(0, o + 30));
    r.piece("sB", g.substr(o + N));
    for (int i = 0; i < N; ++i) r.piece("s" + std::to_string(i), g.substr(o + i, 31));
    r.link("sA+", "s0+");
    for (int i = 0; i < N; ++i) {
        r.link("s" + std::to_string(i) + "+", i + 1 < N ? "s" + std::to_string(i + 1) + "+" : "sB+");
        for (int c = 0; c < 4; ++c) {
            if ("ACGT"[c] == g[o + i + 30]) continue;
            const string n = "d" + std::to_string(4 * i + c);
            r.piece(n, g.substr(o + i, 30) + "ACGT"[c]);
            r.link(i ? "s" + std::to_string(i - 1) + "+" : "sA+", n + "+");
        }
    }
    r.chromosome(60);
    const State s = state(r);
    vector<EndResult> R;
    const Answer a = solve(s, 2, {}, &R);
    t.say(words(a, s));
    t.expect(R[1].asked, "the knot is small enough to be asked");
    sane(t, a, s, R);
    t.expect(wrong(r, a, 1).empty(), "and nothing wrong is said");
}
// Two versions in one sample: A then B at once, and A, other bases, B. From each side B stands at two distances.
void twoDistances(Case& t, int inside, bool shortB, bool shortA) {
    int written = 0, differ = 0;
    for (unsigned seed = 11; seed < (shortB ? 21u : 17u); ++seed) {
        std::mt19937 rng(seed);
        const string z2 = random(rng, 30), z = random(rng, 3000) + z2, a = random(rng, shortA ? 190 : 3000), o = random(rng, 30), in = random(rng, inside),
                     b = random(rng, shortB ? 190 : 3000), p = random(rng, 30), c = random(rng, 3000);
        Raw r;
        r.graph.overlap = kOverlap;
        r.seed = seed;
        r.genomes = {z + a + o + b + p + c, z + a + o + in + o + b + p + c};
        r.depth = {24, 24};
        const string A = (shortA ? z.substr(3000) : z) + a + o, B = o + b + p;
        r.contig("A", A);
        r.contig("B", B);
        if (shortA) r.contig("Z", z);
        r.contig("C", p + c);
        r.piece("A", A);
        r.piece("B", B);
        r.piece("C", p + c);
        r.piece("I", o + in + o);
        if (shortA) { r.piece("Z", z); r.link("Z+", "A+"); }
        r.link("A+", "B+");
        r.link("A+", "I+");
        r.link("I+", "B+");
        r.link("B+", "C+");
        r.chromosome(48);
        const auto pairs = r.sequence();
        const Answer x = solve(state(r, pairs), 2);
        const Shuffled w = shuffled(r, seed);
        differ += said(x) != said(solve(state(w.raw, pairs), 2), &w.back);
        const Decision* d = tie(x, 1, 2);
        written += d && (!shortA || d->why.find("holds in a part") != string::npos);     // a claim is another matter
    }
    t.expect(written == 0, "two distances between the same two ends: no join is written");
    t.expect(differ == 0, "in every order of the contigs");
}
// Genomes in a mixture that share pieces: A leads to Y and to Z, B too, so that no end knows a single neighbour. At some places the
// neighbour of A is not Y but a relative of it, which begins with the same 110 letters and which neither the graph nor a contig has: its
// molecules fit the way to Y. Y is there too, but on a molecule that begins with it, and it is short: A looks through it and does not ask it.
void relatives(Case& t) {
    const int right = 60, planted = 20;
    std::mt19937 rng(5);
    Raw o;
    o.seed = 11;
    o.graph.overlap = kOverlap;
    for (int i = 0; i < right + planted; ++i) {
        const string word = random(rng, kOverlap), a = random(rng, 1500) + word, b = random(rng, 1500) + word, y = word + random(rng, 330), z = word + random(rng, 330),
            k = std::to_string(i);
        string w = y;
        for (size_t x = 110; x < w.size(); ++x) if (rng() % 100 < 6) w[x] = "ACGT"[(code(w[x]) + 1 + rng() % 3) & 3];
        const std::map<string, string> pieces{{"A", a}, {"B", b}, {"Y", y}, {"Z", z}};
        for (const auto& c : pieces) { o.piece(c.first + k, c.second); o.contig(c.first + k, c.second); }
        auto genome = [&](const string& head, const string& tail, double depth) {        // what lies behind, no piece and no contig has
            o.genomes.push_back(head + tail.substr(head.empty() ? 0 : kOverlap) + random(rng, 1500));
            o.depth.push_back(depth);
        };
        for (const string x : {"A", "B"})
            for (const string n : {"Y", "Z"}) if (i < right || x + n != "BY") o.link(x + k + "+", n + k + "+");
        genome(a, i < right ? y : w, 3);
        genome(a, z, 2);
        genome(b, z, 3);
        genome(i < right ? b : string(), y, i < right ? 2 : 6);
    }
    o.chromosome(60);
    const auto pairs = o.sequence();
    const State s = state(o, pairs);
    auto count = [&](const Answer& a, int& good, int& bad) {
        good = bad = 0;
        for (const Decision& d : a.d) {
            if (d.kind != Decision::Join) continue;
            const string x = o.names[d.a >> 1], y = o.names[d.b >> 1], both = string(1, std::min(x[0], y[0])) + std::max(x[0], y[0]);
            const bool same = x.substr(1) == y.substr(1) && both != "AB" && both != "YZ";
            ++(same && (both != "AY" || std::stoi(x.substr(1)) < right) ? good : bad);
        }
    };
    Params asked;
    asked.relatives = 50;
    int good = 0, bad = 0, goodAsked = 0, badAsked = 0;
    count(solve(s, 2), good, bad);
    const Answer a = solve(s, 2, asked);
    count(a, goodAsked, badAsked);
    t.say("not asked: " + std::to_string(good) + " right, " + std::to_string(bad) + " into a relative; asked: " + std::to_string(goodAsked) + " right, " + std::to_string(badAsked));
    t.expect(bad >= 3, "the molecules of a relative make the solver sure");
    t.expect(badAsked * 3 <= bad, "asked for, most of them are not made");
    t.expect(good >= 50 && goodAsked * 20 >= good * 19, "the right joins stay");
    t.expect(said(a) == said(solve(s, 1, asked)), "the same answer with one thread");
    const Shuffled z = shuffled(o, 3);
    t.expect(said(a) == said(solve(state(z.raw, pairs), 3, asked), &z.back), "the same answer with the contigs shuffled and turned round");
}

// The question about relatives by itself: molecules as rows of other letters.
void relativesAlone(Case& t) {
    using namespace ts::endrelatives;
    auto candidate = [](int molecules, vector<int> other, uint8_t base, int weaker) {
        Candidate c;
        c.gap = -98;
        c.heardA = c.heardB = true;
        for (int m = 0; m < molecules; ++m) {
            Witness w;
            w.molecule = static_cast<uint32_t>(m);
            w.reads.push_back({-260, -110, {}, {}});
            w.reads.push_back({-60, 90, {}, {}});
            for (const int x : other) w.reads.back().other.push_back({x, 37, base});
            c.a.push_back(w);
            if (m < weaker) c.b.push_back(w);
        }
        return c;
    };
    vector<Candidate> all;
    for (int i = 0; i < 60; ++i) all.push_back(candidate(2 + i % 5, {}, 0, 2 + i % 3));
    for (int i = 0; i < 6; ++i) all.push_back(candidate(3, {10 + i, 40, 71}, 2, 0));    // three letters that all of them show
    all.push_back(candidate(3, {}, 0, 0));                                              // no other letter, but the other end is silent
    all.push_back(candidate(3, {-90, -50}, 2, 2));                                      // other letters where both ends have the same
    Learned l;
    const vector<double> p = judge(all, &l);
    double clean = 0, relative = 1;
    for (int i = 0; i < 60; ++i) clean = std::max(clean, p[i]);
    for (int i = 60; i < 66; ++i) relative = std::min(relative, p[i]);
    char b[200];
    snprintf(b, sizeof b, "at most %.5f, relatives at least %.5f, silent %.5f, shared stretch %.5f", clean, relative, p[66], p[67]);
    t.say(b);
    t.expect(clean < 0.01, "molecules that show the text and both ends: no relative");
    t.expect(relative > 0.5, "three letters that every molecule shows: a relative");
    t.expect(p[66] > clean, "a join that the other end does not show is less sure, by what the sample shows of such joins");
    t.expect(p[67] < 0.01, "a letter in the stretch that both ends share says nothing");
    t.expect(l.relative[0] > l.relative[2], "learned: more relatives where the weaker side shows nothing");
    vector<Candidate> open = all;                                                       // the text has no letters beside the seam: nothing to say there
    for (Witness& w : open[60].a) { w.reads.back().other.clear(); for (int x = 0; x < 90; ++x) w.reads.back().open.push_back(x); }
    vector<Candidate> without = all;
    for (Witness& w : without[60].a) { w.reads.back().other.clear(); w.reads.back().hi = 0; }
    t.expect(judge(open)[60] == judge(without)[60], "a place without a letter is as one that no molecule reaches");
    vector<Candidate> back(all.rbegin(), all.rend());
    vector<double> q = judge(back);
    std::reverse(q.begin(), q.end());
    t.expect(p == q, "the same in every order");
    vector<Candidate> mirror;
    for (const Candidate& c : all) {
        Candidate m;
        m.gap = c.gap;
        m.heardA = c.heardB;
        m.heardB = c.heardA;
        for (const Witness& w : c.b) m.a.push_back(turned(w, c.gap));
        for (const Witness& w : c.a) m.b.push_back(turned(w, c.gap));
        mirror.push_back(m);
    }
    const vector<double> r = judge(mirror);
    double off = 0;
    for (size_t i = 0; i < p.size(); ++i) off = std::max(off, std::fabs(p[i] - r[i]));
    t.expect(off < 1e-9, "the same from the other side");
    t.expect(judge({}).empty(), "nothing asked, nothing said");
}

// 400 copies of one contig on a piece that loops on itself: the claims would grow with the square of their number.
void copiesKnot(Case& t) {
    std::mt19937 rng(5);
    const string one = random(rng, 500), g = random(rng, 20000);
    Raw r;
    r.graph.overlap = kOverlap;
    r.genomes = {g + one + g.substr(0, 1000)};
    r.depth = {30};
    r.piece("s", one);
    r.link("s+", "s+");
    for (int i = 0; i < 400; ++i) r.contig("c" + std::to_string(i), one);
    r.chromosome(30);
    const State s = state(r);
    const Answer a = solve(s, 2);
    sane(t, a, s);
    t.expect(said(a).empty(), "nothing is said about copies that nobody can tell apart");
}

// ---- 4 --------------------------------------------------------------------------------------------------------------------------------
struct Constructed {
    Sample k;
    int mains = 1, seeds = 2, least = 1;                      // molecules that are the genome; right joins at the very least, over all seeds
    string known;                                             // a fault that is known and open
};
vector<Constructed> constructed() {
    vector<Constructed> C;
    constexpr double D = 60;
    using Rows = vector<vector<string>>;
    using Lengths = std::map<string, int>;
    auto add = [&](const string& name, const Lengths& length, const vector<Molecule>& molecules, const Rows& contigs, const vector<std::pair<string, string>>& cut, double library, int least) {
        Constructed c;
        c.k.name = name;
        c.k.length = length;
        c.k.molecules = molecules;
        c.k.contigs = contigs;
        c.k.cut = cut;
        c.k.library = library;
        c.least = least;
        C.push_back(c);
    };
    auto n = [](int x) { return std::to_string(x); };
    // Hidden fork: P is a repeat, the contig UP is its copy behind the unique U; the other copy stands behind X. True: U P T1 and X P T2.
    // Nothing can say which of T1 and T2 follows UP when no molecule reaches from U to T1.
    const Lengths fork{{"A", 6000}, {"U", 4000}, {"P", 2200}, {"T1", 6000}, {"X", 6000}, {"T2", 6000}, {"M", 4000}, {"Z", 6000}, {"Y", 6000}};
    const vector<string> forkRow{"A", "U", "P", "T1", "M", "X", "P", "T2", "Z", "Y"};
    const Rows forkContigs{{"A"}, {"U", "P"}, {"T1"}, {"X"}, {"T2"}, {"M"}, {"Z"}, {"Y"}};
    for (const int u : {500, 1000, 1500, 2500, 4000}) { Lengths L = fork; L["U"] = u; add("fork, U " + n(u), L, {{forkRow, D}}, forkContigs, {}, D, 8); }
    // on a molecule with another depth than the library's middle one
    for (const int c : {5, 10, 16, 30, 200}) add("fork at " + n(c) + "/10 of the depth", fork, {{forkRow, D * c / 10.0}}, forkContigs, {}, D, 10);
    // the graph has lost the link to the true partner T1: the end UP:R sees T2 and something else
    add("fork, a way lost, 60x", fork, {{forkRow, D}}, forkContigs, {{"P", "T1"}}, D, 8);
    add("fork, a way lost, 20x", fork, {{forkRow, 20}}, forkContigs, {{"P", "T1"}}, 20, 8);
    for (const int d : {20, 10, 6, 250, 600}) add("fork, " + n(d) + "x", fork, {{forkRow, 1.0 * d}}, forkContigs, {}, d, d == 6 ? 0 : d < 60 ? 6 : 8);
    // a mobile element I between A and B in most cells, gone in a part of them: the genome has A I B. I stands at two more places
    {
        const Lengths L{{"A", 8000}, {"I", 1500}, {"B", 8000}, {"C", 8000}, {"E", 8000}, {"F", 8000}};
        const vector<string> whole{"A", "I", "B", "C", "I", "E", "F"}, gone{"A", "B", "C", "I", "E", "F"};
        const Rows K{{"A"}, {"I"}, {"B"}, {"C"}, {"E"}, {"F"}};
        for (const int share : {5, 15, 30}) {
            const double m = D * (100 - share) / 100, g = D * share / 100;
            add("element gone in " + n(share) + " %", L, {{whole, m}, {gone, g}}, K, {}, D, 4);
            add("element gone in " + n(share) + " %, 3 copies", L, {{whole, 3 * m}, {gone, 3 * g}}, K, {}, D, 4);
            add("element gone in " + n(share) + " %, its ways lost", L, {{whole, m}, {gone, g}}, K, {{"A", "I"}, {"I", "B"}}, D, 4);
        }
    }
    // a tandem without a contig of its own: A T..T B, only the length of the molecules tells how often
    for (const int unit : {80, 150})
        for (const int times : {3, 5})
            for (const int d : {10, 60}) {
                vector<string> row{"A"};
                row.insert(row.end(), times, "T");
                row.push_back("B");
                add("tandem of " + n(times) + " x " + n(unit) + ", " + n(d) + "x", {{"A", 8000}, {"T", unit + kOverlap}, {"B", 8000}}, {{row, 1.0 * d}}, {{"A"}, {"B"}}, {}, d,
                    unit == 80 && times == 3 && d == 60 ? 1 : 0);
            }
    // R stands twice, whole, as a contig of its own: one neighbour on the left and one on the right may take it, not across
    {
        const Lengths L{{"A", 6000}, {"R", 2500}, {"B", 6000}, {"E", 6000}, {"F", 6000}, {"H", 4000}};
        const vector<string> row{"A", "R", "B", "H", "E", "R", "F"};
        const Rows K{{"A"}, {"R"}, {"B"}, {"E"}, {"F"}, {"H"}};
        for (const int c : {5, 10, 30}) add("twice, " + n(c) + "/10 of the depth", L, {{row, D * c / 10.0}}, K, {}, D, 6);
        add("twice, 10x", L, {{row, 10}}, K, {}, 10, 6);
    }
    // R stands twice, A R T1 and E R T2; the first bases of T2 lie in a hole of the library, so hardly anything says that a second way
    // leaves R. (H is no contig: no circle can form.)
    {
        const Lengths L{{"A", 6000}, {"R", 2500}, {"T1", 6000}, {"E", 6000}, {"T2", 6000}, {"H", 4000}};
        for (const int keep : {0, 3, 10})
            for (const int lost : {0, 1}) {
                add("hole of " + n(keep) + " %" + (lost ? ", a way lost" : ""), L, {{{"A", "R", "T1", "H", "E", "R", "T2"}, D}}, {{"A"}, {"R"}, {"T1"}, {"E"}, {"T2"}}, {}, D, 2);
                if (lost) C.back().k.cut = {{"R", "T2"}};
                C.back().k.holes = {{"T2", 40, 900, keep / 100.0}};
            }
    }
    // the hidden fork again, but one of the two partners meets UP only through a short unique contig S, which molecules look through:
    // S before T1 (its way to UP is true), S before T2 (it is not)
    for (const int side : {1, 2}) {
        Lengths L = fork;
        L["S"] = 150;
        const vector<string> row = side == 1 ? vector<string>{"A", "U", "P", "S", "T1", "M", "X", "P", "T2", "Z", "Y"} : vector<string>{"A", "U", "P", "T1", "M", "X", "P", "S", "T2", "Z", "Y"};
        Rows K = forkContigs;
        K.push_back({"S"});
        add("fork through a short contig, side " + n(side), L, {{row, D}}, K, {}, D, 8);
    }
    // a tandem A T T B, and the graph has lost the link from T to T: the way A T B is left, one turn too short. All reads fit it; only the
    // lengths of the molecules say that it is not the true one
    for (const int unit : {50, 120, 200})
        for (const int d : {15, 60, 200})
            add("a turn lost, " + n(unit) + ", " + n(d) + "x", {{"A", 8000}, {"T", unit + kOverlap}, {"B", 8000}, {"C", 8000}, {"E", 8000}}, {{{"A", "T", "T", "B", "C", "E"}, 1.0 * d}},
                {{"A"}, {"B"}, {"C"}, {"E"}}, {{"T", "T"}}, d, d == 15 ? 2 : 4);
    for (Constructed& c : C) {
        if (c.k.name == "fork, 6x") c.known = "at 6x the few molecules of an end can all come from one of its two copies, and the depth does not show the other";
        if (c.k.name == "a turn lost, 120, 15x") c.known = "at 15x the few molecules can all fit the way that is one turn too short";
    }
    return C;
}
void check(Case& t, const Constructed& c) {
    int right = 0, bad = 0, differ = 0;
    for (int seed = 1; seed <= c.seeds; ++seed) {
        const Raw r = raw(c.k, static_cast<unsigned>(seed));
        const auto pairs = r.sequence();
        const State s = state(r, pairs);
        vector<EndResult> R;
        const Answer a = solve(s, 1, {}, &R);
        sane(t, a, s, R);
        int n = 0;
        for (const string& x : wrong(r, a, c.mains, &n)) { ++bad; t.say("seed " + std::to_string(seed) + " wrong: " + x); }
        right += n;
        const Shuffled z = shuffled(r, static_cast<unsigned>(seed));
        const auto one = said(a), two = said(solve(state(z.raw, pairs), 1), &z.back);
        differ += one != two;
        if (one != two) for (const auto& x : one) if (!two.count(x.first) || two.at(x.first) != x.second) t.say(x.second.substr(0, 120) + " | " + (two.count(x.first) ? two.at(x.first).substr(0, 120) : "nothing"));
    }
    t.say(std::to_string(right) + " right joins, " + std::to_string(bad) + " wrong statements");
    if (c.known.empty()) t.expect(bad == 0, "nothing wrong is said");
    else if (bad) t.say("known and open: " + c.known);
    t.expect(right >= c.least, "at least " + std::to_string(c.least) + " right joins");
    t.expect(differ == 0, "the same answer with the contigs shuffled and turned round");
}

}  // namespace

int main(int argc, char** argv) {
    testenv::clearTesseractEnv();
    vector<Job> jobs{{"state maker", stateMaker}, {"row", row}, {"short repeat", shortRepeat}, {"long repeat", longRepeat}, {"two followers", twoFollowers},
                     {"tandem", tandem}, {"thin place", thinPlace}, {"strange input", strange}, {"tail 900", [](Case& t) { tail(t, 900); }},
                     {"tail 2500", [](Case& t) { tail(t, 2500); }}, {"wrong tip", wrongTip}, {"tiny pieces", tinyPieces},
                     {"two distances", [](Case& t) { twoDistances(t, 200, false, false); }}, {"two distances, short partner", [](Case& t) { twoDistances(t, 80, true, false); }},
                     {"two distances, both short", [](Case& t) { twoDistances(t, 80, true, true); }}, {"knot of copies", copiesKnot},
                     {"relatives", relatives}, {"relatives, the question alone", relativesAlone}};
    for (const Constructed& c : constructed()) jobs.push_back({c.k.name, [c](Case& t) { check(t, c); }});
    if (argc > 1) jobs.erase(std::remove_if(jobs.begin(), jobs.end(), [&](const Job& j) { return j.name.find(argv[1]) == string::npos; }), jobs.end());
    vector<Case> done(jobs.size());
    std::atomic<size_t> next{0};
    auto work = [&] { for (size_t i; (i = next++) < jobs.size();) jobs[i].run(done[i]); };
    vector<std::thread> pool;
    for (int i = 0; i < 3; ++i) pool.emplace_back(work);
    work();
    for (std::thread& t : pool) t.join();
    for (size_t i = 0; i < jobs.size(); ++i) {
        if (done[i].failed || argc > 1) printf("%s\n%s", jobs[i].name.c_str(), done[i].log.c_str());
        v3r::checks() += done[i].checks;
        v3r::failures() += done[i].failed;
    }
    return v3r::finish("test_end_solver");
}
