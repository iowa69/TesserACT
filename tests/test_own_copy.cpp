// Every molecule its own copy of a shared piece (src/meta/own_copy.h), on drawn molecules where the truth is known: rings that share a piece with a
// passing molecule, pieces twice in a row, in two places of one molecule, in many molecules, rings of several shared pieces, and owners whose
// own letters or whose way out the graph has lost. A grown contig must be a stretch of one molecule, whatever the shape; and where nothing
// is to do, nothing may change.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <new>
#include <random>
#include <string>
#include <vector>

#include "own_copy.h"
#include "steady_draws.h"
#include "test_env.h"

// What the program holds, and the most of it (test_judge_memory.cpp).
static std::atomic<long long> live{0}, most{0};
static void* take(std::size_t n) {
    char* p = static_cast<char*>(std::malloc(n + 16));
    if (!p) throw std::bad_alloc();
    *reinterpret_cast<std::size_t*>(p) = n;
    const long long now = live += static_cast<long long>(n);
    for (long long m = most; now > m && !most.compare_exchange_weak(m, now);) {}
    return p + 16;
}
static void give(void* p) noexcept {
    if (!p) return;
    char* q = static_cast<char*>(p) - 16;
    live -= static_cast<long long>(*reinterpret_cast<std::size_t*>(q));
    std::free(q);
}
void* operator new(std::size_t n) { return take(n); }
void* operator new[](std::size_t n) { return take(n); }
void operator delete(void* p) noexcept { give(p); }
void operator delete[](void* p) noexcept { give(p); }
void operator delete(void* p, std::size_t) noexcept { give(p); }
void operator delete[](void* p, std::size_t) noexcept { give(p); }

using namespace ts;
using std::string;
using std::vector;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
// Never two draws in one expression: C++ leaves their order open, and clang drew other cases from the same seed than g++. The order is that of g++.
std::mt19937 rng(20261227);
double unit() { return draws::canonical(rng); }
const int kK = 55;
const size_t kLeast = 2 * kK, kRead = 150;

string dna(size_t n) { string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() & 3]; return s; }
size_t between(size_t a, size_t b) { return a + static_cast<size_t>(draws::below(rng, b - a + 1)); }
char another(char c) { char d = c; while (d == c) d = "ACGT"[rng() & 3]; return d; }

struct Molecule { string text; bool ring = false; double depth = 30; };
// Reads that start anywhere, on both strands, one letter in a thousand wrong.
vector<string> readsOf(const vector<Molecule>& all) {
    vector<string> out;
    for (const Molecule& m : all) {
        const string s = m.ring ? m.text + m.text.substr(0, kRead) : m.text;
        const double starts = static_cast<double>(m.ring ? m.text.size() : s.size() - kRead + 1);
        const int n = draws::poisson_distribution<int>(m.depth * starts / static_cast<double>(kRead))(rng);
        for (int i = 0; i < n; ++i) {
            string r = s.substr(static_cast<size_t>(draws::below(rng, static_cast<uint64_t>(starts))), kRead);
            for (char& c : r) if (unit() < 0.001) c = another(c);
            out.push_back((rng() & 1) ? reverseComplement(r) : r);
        }
    }
    draws::shuffle(out.begin(), out.end(), rng);
    return out;
}
UnitigGraph graphOf(const vector<Molecule>& all) {
    size_t most = 0;
    for (const Molecule& m : all) most += m.text.size() + kRead;
    KmerTable t(2 * most);
    for (const Molecule& m : all) {
        const string s = m.ring ? m.text + m.text.substr(0, kK - 1) : m.text;
        for (size_t i = 0; i + kK <= s.size(); ++i) {
            bool ok = false;
            const Kmer w = canonical(stringToKmer(s.substr(i, kK), kK, ok), kK);
            t.put(w, t.get(w) + static_cast<uint32_t>(m.depth));
        }
    }
    return UnitigGraph::build(t, kK, 1);
}
bool holds(const string& big, const string& small) { return big.find(small) != string::npos || big.find(reverseComplement(small)) != string::npos; }

struct Case {
    vector<Molecule> truth, shown;      // what is in the tube; what the graph still shows of it (default: all)
    vector<string> joined;              // contigs that go through shared pieces already
};
struct Got { owncopy::Result r; vector<string> before, after; vector<string> reads; UnitigGraph g; };
Got grow(const Case& c, int threads = 2, int forks = 0, const std::function<void(UnitigGraph&)>& change = {}) {
    Got got;
    got.g = graphOf(c.shown.empty() ? c.truth : c.shown);
    if (change) change(got.g);
    got.reads = readsOf(c.truth);
    got.before = c.joined;
    for (const Unitig& u : got.g.nodes) {
        if (u.deleted || u.seq.size() < kLeast) continue;
        bool there = false;
        for (const string& j : c.joined) there = there || holds(j, u.seq);
        if (!there) got.before.push_back(u.seq);
    }
    got.r = owncopy::run(got.g, got.before, kLeast, [&](const std::function<void(const string&, int)>& take) { for (const string& r : got.reads) take(r, 0); }, threads, {}, forks);
    for (size_t i = 0; i < got.before.size(); ++i) got.after.push_back(got.r.contigs[i].front + got.before[i] + got.r.contigs[i].back);
    for (const owncopy::Made& m : got.r.made) got.after.push_back(m.text);
    return got;
}
// A stretch of one molecule? N fits every letter.
bool isTrue(const string& s, const vector<Molecule>& truth) {
    for (const Molecule& m : truth) {
        const string t = m.ring ? m.text + m.text + m.text + m.text : m.text;
        for (const string& q : {s, reverseComplement(s)}) {
            size_t seed = 0;
            while (seed + 31 < q.size() && q.substr(seed, 31).find('N') != string::npos) ++seed;
            for (size_t p = t.find(q.substr(seed, 31)); p != string::npos; p = t.find(q.substr(seed, 31), p + 1)) {
                if (p < seed || p - seed + q.size() > t.size()) continue;
                bool same = true;
                for (size_t i = 0; i < q.size() && same; ++i) same = q[i] == 'N' || q[i] == t[p - seed + i];
                if (same) return true;
            }
        }
    }
    return false;
}
size_t wrongOnes(const Got& g, const vector<Molecule>& truth) {
    size_t n = 0;
    for (const string& s : g.after) n += !isTrue(s, truth);
    return n;
}
bool untouched(const Got& g) { return g.after == g.before && g.r.made.empty() && g.r.rows.empty(); }
bool wholeTurn(const Got& g, const Molecule& ring) {      // some contig holds every letter of the ring in one stretch
    for (const string& s : g.after) if (s.size() >= ring.text.size() && isTrue(s, {ring})) return true;
    return false;
}

// Draws `n` cases of a shape: none may hold a wrong contig, and `good` says whether the copies are the ones that were due.
void shape(const char* what, int n, const std::function<Case()>& draw, const std::function<bool(const Case&, const Got&)>& good) {
    size_t wrong = 0, due = 0, copies = 0, open = 0;
    bool told = true;
    for (int i = 0; i < n; ++i) {
        const Case c = draw();
        const Got g = grow(c);
        wrong += wrongOnes(g, c.truth);
        due += good(c, g);
        copies += g.r.rows.size();
        size_t letters = 0, unsure = 0;
        for (const owncopy::Row& w : g.r.rows) { letters += w.length; unsure += w.open.size(); }
        told = told && letters == g.r.stats.letters && unsure == g.r.stats.open;
        open += g.r.stats.open;
    }
    std::printf("  %-78s %2zu of %2d as they should be, %3zu copies, %3zu letters N, %zu contigs wrong\n", what, due, n, copies, open, wrong);
    expect(wrong == 0, string(what) + ": every contig is a stretch of one molecule");
    expect(due == static_cast<size_t>(n), string(what) + ": the copies that are due");
    expect(told, string(what) + ": the numbers of the log are those of the copies written");
}

void shapes() {
    const int n = 12;
    auto depth = [] { return 12 + 50 * unit(); };
    auto body = [] { return dna(between(150, 1500)); };
    auto arm = [] { return dna(between(400, 3000)); };
    auto copies = [](size_t want) { return [want](const Case&, const Got& g) { return g.r.rows.size() == want && g.r.stats.whole == want; }; };

    // A molecule that passes is a large ring: an arm that comes from nowhere gets no copy (silent()).
    auto passing = [&](const string& c) { return Molecule{dna(between(3000, 6000)) + c, true, depth()}; };

    shape("a ring and a passing molecule that has the piece", n, [&] {
        const string c = body(), x = arm(), y = arm();
        Case k; k.truth = {{dna(between(300, 2500)) + c, true, depth()}, {x + c + y, true, depth()}}; k.joined = {x + c + y}; return k;
    }, [](const Case& c, const Got& g) { return g.r.rows.size() == 1 && wholeTurn(g, c.truth[0]); });
    shape("a ring and a passing molecule, and nobody has it", n, [&] {
        const string c = body();
        Case k; k.truth = {{dna(between(300, 2500)) + c, true, depth()}, passing(c)}; return k;
    }, [](const Case& c, const Got& g) { return g.r.rows.size() == 2 && wholeTurn(g, c.truth[0]); });
    shape("a ring whose own part is too small for a record", n, [&] {
        const string c = body(), x = arm(), y = arm();
        Case k; k.truth = {{dna(1) + c, true, depth()}, {x + c + y, true, depth()}}; k.joined = {x + c + y}; return k;
    }, [](const Case& c, const Got& g) { return g.r.made.size() == 1 && wholeTurn(g, c.truth[0]); });
    shape("one molecule, the piece twice with a spacer", n, [&] {
        const string c = body(), y = arm(), x = arm();
        Case k; k.truth = {{x + c + y + c, true, depth()}}; return k;
    }, copies(2));
    shape("one molecule, the piece four times with the same spacer", n, [&] {
        const string c = body(), s = arm();
        Case k; k.truth = {{arm() + c + s + c + s + c + s + c, true, depth()}}; return k;
    }, copies(2));
    shape("one molecule, the piece three times in a row", n, [&] {
        const string c = body();
        Case k; k.truth = {{arm() + c + c + c, true, depth()}}; return k;
    }, copies(2));       // and the joint of the piece with itself, which is an arm as well
    shape("one molecule, the piece in two far places, once turned", n, [&] {
        const string c = body(), z = arm(), y = arm(), x = arm();
        Case k; k.truth = {{x + y + c + z + reverseComplement(c), true, depth()}}; return k;
    }, copies(2));
    shape("two rings", n, [&] {
        const string c = body();
        Case k; k.truth = {{arm() + c, true, depth()}, {arm() + c, true, depth()}}; return k;
    }, [](const Case& c, const Got& g) { return g.r.rows.size() == 2 && wholeTurn(g, c.truth[0]) && wholeTurn(g, c.truth[1]); });
    // Four owners that go on with four different letters on both sides of the piece.
    shape("two rings and two passing molecules", n, [&] {
        const string c = body();
        string first = "ACGT", last = "ACGT";
        draws::shuffle(first.begin(), first.end(), rng);
        draws::shuffle(last.begin(), last.end(), rng);
        Case k;
        for (size_t i = 0; i < 4; ++i) k.truth.push_back({first[i] + dna(i < 2 ? between(400, 2500) : between(3000, 6000)) + last[i] + c, true, depth()});
        return k;
    }, [](const Case& c, const Got& g) { return g.r.rows.size() == 4 && wholeTurn(g, c.truth[0]) && wholeTurn(g, c.truth[1]) && wholeTurn(g, c.truth[2]); });
    // With the same first letter two of them meet in a fork before the piece. Such arms are left alone (DESIGN.md, 7): what is there has to be true all the same.
    shape("six molecules, some of which go on alike behind the piece", n, [&] {
        const string c = body();
        Case k;
        for (int i = 0; i < 6; ++i) k.truth.push_back({arm() + c, true, depth()});
        return k;
    }, [](const Case&, const Got& g) { return !g.r.rows.empty(); });
    shape("a ring of two shared pieces, each with an owner of its own", n, [&] {
        const string c = body(), d = body(), y = arm(), x = arm();
        Case k; k.truth = {{x + c + y + d, true, depth()}, passing(c), passing(d)}; return k;
    }, copies(4));
    shape("a ring all of shared pieces: every joint is another molecule's too", n, [&] {
        const string c = body(), d = body(), e = body();
        Case k; k.truth = {{c + d + e, true, depth()}, passing(c + d), passing(d + e), passing(e + c)}; return k;
    }, [](const Case&, const Got& g) { return g.r.rows.size() >= 3; });
}

// The graph has lost something of an owner that hides in the depth of the others. Only the reads show it.
// A copy that ends before the place, for what nobody read there, has noticed it as well as one that the reads cut there. 30 other seeds: 39 or 40 of 40 in
// both loops; never more than one contig wrong in a loop.
bool wholeCopy(const Got& g, const string& arm) {      // the contig of this arm has all of the piece
    for (const owncopy::Row& w : g.r.rows) if (!w.made && w.length == w.full && holds(g.before[w.contig], arm)) return true;
    return false;
}
void hidden() {
    const int n = 40;
    size_t noted = 0, wrong = 0, open = 0;
    for (int i = 0; i < n; ++i) {        // a letter of the thin owner
        const string c = dna(900), x = dna(3000);
        string own = c;
        const size_t at = between(200, 700);
        own[at] = another(own[at]);
        const double thin = 8 + 10 * unit();
        Case k;
        k.truth = {{dna(2500) + c, true, 60}, {x + own, true, thin}};
        k.shown = {k.truth[0], {x + c, true, thin}};
        const Got g = grow(k);
        wrong += wrongOnes(g, k.truth);
        noted += g.r.stats.open + g.r.stats.changed > 0 || !wholeCopy(g, x.substr(100, 2800));
        open += g.r.stats.open;
    }
    std::printf("  a thin owner with a letter of its own that the graph lost: %zu of %d noticed, %zu letters N, %zu contigs wrong\n", noted, n, open, wrong);
    expect(noted >= static_cast<size_t>(0.95 * n), "a lost letter is noticed");
    expect(wrong <= static_cast<size_t>(0.05 * n), "a lost letter is not written wrongly");
    size_t cut = 0;
    wrong = 0;
    for (int i = 0; i < n; ++i) {        // a part of its own where the others go on
        const string c = dna(900), x = dna(3000);
        const size_t at = between(200, 700);
        const double thin = 8 + 10 * unit();
        Case k;
        k.truth = {{dna(2500) + c, true, 60}, {x + c.substr(0, at) + dna(1500) + c.substr(at + 20), true, thin}};
        k.shown = {k.truth[0], {x + c, true, thin}};
        const Got g = grow(k);
        wrong += wrongOnes(g, k.truth);
        cut += !wholeCopy(g, x.substr(100, 2800));
    }
    std::printf("  a thin owner that leaves inside the piece, and the graph does not know: the copy ends in %zu of %d, %zu contigs wrong\n", cut, n, wrong);
    expect(cut >= static_cast<size_t>(0.95 * n) && wrong <= static_cast<size_t>(0.05 * n), "a lost way out ends the copy");
}

void silent() {
    const string c = dna(700), x = dna(2000), y = dna(2500), z = dna(1800), w = dna(1600);
    { Case k; k.truth = {{x + c + y, false, 30}, {dna(4000), true, 50}}; expect(untouched(grow(k)), "nothing shared, nothing changes"); }
    { Case k; k.truth = {{x + c + y, false, 30}, {z + c + w, false, 20}}; expect(untouched(grow(k)), "arms that come from nowhere"); }
    { Case k; k.truth = {{x + c + y, true, 30}, {z + c, false, 20}}; expect(untouched(grow(k)), "arms lost on one side: the piece has one way on, no place to choose"); }
    { Case k; k.truth = {{x + c + y, true, 30}, {z + c + w, true, 20}}; k.joined = {x + c + y, z + c + w}; expect(untouched(grow(k)), "every molecule has the piece"); }
    { Case k; k.truth = {{x + c + y, true, 30}, {z + c + w, true, 20}}; k.joined = {x + c + y, reverseComplement(z + c + w)}; expect(untouched(grow(k)), "every molecule has it, one contig turned"); }
    {   // the arm x leads to two pieces: which one is not known, so it gets neither
        const string d = dna(600);
        Case k; k.truth = {{x + c + y + x + d + z, true, 30}, {w + c, true, 25}, {dna(1700) + d, true, 25}};
        const Got g = grow(k);
        expect(wrongOnes(g, k.truth) == 0 && !g.r.rows.empty(), "an arm with two ways on: nothing wrong");
        for (size_t i = 0; i < g.before.size(); ++i) if (holds(g.before[i], x.substr(100, 1500))) expect(g.r.contigs[i].front.empty() && g.r.contigs[i].back.empty(), "an arm with two ways on: no copy");
    }
    {   // a stranger that the graph does not hold reads another letter in a stretch of 50: the arms have all their reads, so it is not theirs
        const string behind = dna(400), before = dna(400);
        string s = before + c.substr(300, 50) + behind;
        s[430] = another(s[430]);
        Case k; k.truth = {{x + c, true, 40}, {z + c, true, 35}, {s, false, 6}}; k.shown = {k.truth[0], k.truth[1]};
        const Got g = grow(k);
        expect(g.r.stats.open == 0 && g.r.stats.cut == 0 && g.r.stats.changed == 0 && g.r.rows.size() == 2, "a stranger's letter is not an owner's");
    }
    {   // an arm that the graph holds and no read does
        const string v = "G" + dna(1900) + "G";         // three ways on, no two with the same letter
        Case k; k.truth = {{"A" + x + "A" + c, true, 40}, {"C" + z + "C" + c, true, 35}}; k.shown = {k.truth[0], k.truth[1], {v + c, true, 20}};
        const Got g = grow(k);
        bool given = false;
        for (const owncopy::Row& r : g.r.rows) given = given || holds(g.before[r.contig], v.substr(100, 1500));
        expect(!given && g.r.stats.none >= 1 && g.r.rows.size() == 2, "an arm without reads gets no copy");
    }
    {   // a circle is handed over with its beginning behind it: its joint is known
        const string r = x + c;
        Case k; k.truth = {{r, true, 40}, {z + c + w, true, 30}}; k.joined = {r + r.substr(0, kK), z + c + w};
        expect(untouched(grow(k)), "a circle that is whole");
    }
    {   // an organism that is written to a file of its own gives no arms
        Case k; k.truth = {{dna(1) + c, true, 40}, {z + c + w, true, 30}}; k.joined = {z + c + w};
        const Got g = grow(k);
        const owncopy::Reads reads = [&](const std::function<void(const string&, int)>& take) { for (const string& r : g.reads) take(r, 0); };
        expect(g.r.made.size() == 1 && owncopy::run(g.g, g.before, kLeast, reads, 1, vector<char>(g.g.nodes.size(), 1)).made.empty(), "unitigs of another organism are no arms");
    }
    {   // the same from any number of threads
        Case k; for (int i = 0; i < 6; ++i) k.truth.push_back({dna(1000) + c, true, 10.0 + 6 * i});
        const Got g = grow(k, 1);
        const owncopy::Result r = owncopy::run(g.g, g.before, kLeast, [&](const std::function<void(const string&, int)>& take) {
            for (size_t i = g.reads.size(); i-- > 0;) take(g.reads[i], static_cast<int>(i % 4)); }, 4);
        bool same = r.made.size() == g.r.made.size();
        for (size_t i = 0; i < g.before.size(); ++i) same = same && r.contigs[i].front == g.r.contigs[i].front && r.contigs[i].back == g.r.contigs[i].back;
        expect(same && !g.r.rows.empty(), "the order of the reads and the threads do not matter");
    }
}

// What the tables of a run say of the copies.
void tables() {
    vector<EmitPiece> pieces(1);
    pieces[0].name = "NODE_1";
    pieces[0].seq = dna(100);
    pieces[0].ownFront = "ACNGT";
    pieces[0].ownBack = "TTNNA";
    owncopy::Result r;
    r.rows.resize(2);                    // read outward from the contig, the front one as its other strand
    r.rows[0].front = true;  r.rows[0].length = 5; r.rows[0].open = {{2, 'A', 'C', 0.9, 1, 7}};
    r.rows[1].front = false; r.rows[1].length = 5; r.rows[1].open = {{2, 'A', 'C', 0.2, 9, 1}, {3, 'G', 'T', 0.6, 2, 4}};
    const vector<owncopy::OpenRow> rows = owncopy::openRows(r, pieces, {});
    // record, position, action, written, most probable, chance of an error, reads, reads for the written, reads for the most probable
    expect(rows.size() == 3 && rows[0].front && rows[0].row == "NODE_1\t2\tmasked\tT\tG\t0.9\t8\t1\t7", "an N at the front is told in the letters of the record");
    expect(rows.size() == 3 && rows[1].row == "NODE_1\t107\tmasked\tA\tA\t0.2\t10\t9\t9", "the written letter stays the most probable one when the other has less than half");
    expect(rows.size() == 3 && rows[2].row == "NODE_1\t108\tmasked\tG\tT\t0.6\t6\t2\t4", "the other letter is the most probable one from half on");
    const vector<owncopy::OpenRow> small = owncopy::openRows(r, pieces, {}, true);
    expect(small.size() == 3 && small[0].letter == 'G' && small[0].at == 2 && small[0].row == "NODE_1\t2\tguess\tG\tG\t0.1\t8\t7\t7", "written small: the likelier letter, in the letters of the record: " + small[0].row);
    expect(small[1].letter == 'A' && small[1].at == 107 && small[1].row == "NODE_1\t107\tguess\tA\tA\t0.2\t10\t9\t9" && small[2].letter == 'T', "... at the back too");
    expect(rows[0].letter == 'N', "without that choice it is N");
    expect(owncopy::moved("NODE_1\tx\tlowercase\t5\t9\tACGT\t", {{"NODE_1", 10}}) == "NODE_1\tx\tlowercase\t15\t19\tACGT\t", "an edit moves behind the copy");
    expect(owncopy::moved("NODE_2\tx\tlowercase\t5\t9\t", {{"NODE_1", 10}}) == "NODE_2\tx\tlowercase\t5\t9\t", "an edit of another record stays");
}

// The numbers alone: places of an arm of known depth among others.
void places() {
    using owncopy::Seen;
    auto count = [](double m) { return m > 0 ? static_cast<double>(draws::poisson_distribution<int>(m)(rng)) : 0.0; };
    vector<Seen> seen;
    size_t differ = 0;
    for (int i = 0; i < 40000; ++i) {
        const double all = count(20 + 60 * unit());
        double other = count(0.0008 * all);
        if (unit() < 0.002) { other = count(all * unit()); ++differ; }
        seen.push_back({static_cast<uint32_t>(all), static_cast<uint32_t>(std::min(all, other)), 1});
    }
    const owncopy::Learned l = owncopy::learn(seen);
    std::printf("  learned from 40000 places: error %.2e (true 8.0e-04), differ %.2e (true %.2e), shape %.1f\n", l.error, l.differ, static_cast<double>(differ) / 40000, l.shape);
    expect(l.error > 5e-4 && l.error < 1.2e-3, "the error rate is learned");
    expect(l.differ > 0.0007 && l.differ < 0.004, "the share of places that differ is learned");
    size_t wrongN = 0, missed = 0;
    const int n = 20000;
    for (int i = 0; i < n; ++i) {
        const double d = 4 + 40 * unit(), behind = 5 + 30 * unit(), rest = 60 * unit(), known = count(d * behind) / behind;
        const double slips = count(0.0008 * (d + rest)), own = count(d), strange = count(rest);
        wrongN += owncopy::holdsOther(known, behind, own + strange, slips, l) > 1.0 / 101;
        const double its = count(d), others = count(rest);
        missed += owncopy::holdsOther(known, behind, others, its, l) <= 1.0 / 101;
    }
    std::printf("  an arm of 4x to 44x: its own letter is called in doubt at %zu of %d places, another one is missed at %zu\n", wrongN, n, missed);
    expect(wrongN < 0.003 * n, "its own letter stands");
    expect(missed < 0.02 * n, "another letter is seen");
    // Is the arm the deepest of those that lead into the piece? Then the letters of the piece are its own.
    using owncopy::Arm;
    expect(std::fabs(owncopy::notDeepest({10, 20}, {{10, 20}}, 0) - 0.5) < 1e-9, "two arms as deep: one half");
    expect(owncopy::notDeepest({30, 20}, {{10, 20}}, 0) < 1e-3 && owncopy::notDeepest({10, 20}, {{30, 20}}, 0) > 0.999, "the deepest one and the other");
    expect(owncopy::notDeepest({12, 1}, {{10, 1}}, 0) > owncopy::notDeepest({12, 100}, {{10, 100}}, 0), "what few reads say is less sure");
    expect(owncopy::notDeepest({12, 10}, {{10, 10}, {9, 10}}, 0) > owncopy::notDeepest({12, 10}, {{10, 10}}, 0), "one more arm that may be deeper");
    expect(owncopy::notDeepest({12, 100}, {{10, 100}}, 0.1) > owncopy::notDeepest({12, 100}, {{10, 100}}, 0) && owncopy::notDeepest({12, 10}, {}, 0) == 0, "depth that goes up and down; no other arm");
    vector<owncopy::Doubt> where;
    auto shown = [](const vector<owncopy::Doubt>& w) { string o; for (const owncopy::Doubt& d : w) o += (o.empty() ? "" : " ") + std::to_string(d.at) + d.other; return o; };
    const string t = dna(120);
    string turned = t;
    turned[40] = another(turned[40]);
    expect(owncopy::comesBack(t, t, where) > 0.99 && where.empty(), "the text comes back");
    expect(owncopy::comesBack(turned, t, where) > 0.99 && shown(where) == string("40") + turned[40], "and shows where it differs again");
    expect(owncopy::comesBack(t.substr(1), t, where) > 0.99 && shown(where) == "0N", "a letter less: it comes back shifted, and that letter is in doubt");
    // Two strains of Alistipes: the reads of one have six letters less and differ once more behind the gap.
    const string six = "AGTGCGCAGATTCTCTACGGTTTTGTGATAGTAGACATAGCCTTTGTCCC";
    expect(owncopy::comesBack("AGTGCGCAGAACGGTTTTGTGATAGAAGACATAGCCTTTG", six, where) > 0.99 && shown(where) == "10N 11N 12N 13N 14N 15N 31A", "six letters less: all six are in doubt, and the letter behind them");
    expect(owncopy::comesBack("AGTGCGCAGATTCTCTGGACGGTTTTGTGATAGTAGACATAG", six, where) > 0.99 && shown(where) == "16N", "two letters more: one N stands for them");
    // The reads stand with the text and then run into a mobile element: what lies in the element says nothing about the letters of the text.
    int beyond = 0, few = 0;
    for (int i = 0; i < 300; ++i) {
        const string whole = dna(200);
        string on = whole.substr(0, 60);
        on[20] = another(on[20]);
        if (i % 3 == 1) on.erase(30, 1);
        if (i % 3 == 2) on.insert(30, dna(3));
        const double back = owncopy::comesBack(on + dna(25), whole, where);
        bool own = false;
        for (const owncopy::Doubt& d : where) { beyond += d.at > 63; own = own || d.at == 20; }
        few += back <= 0.99 || !own;
    }
    // Three of four letters of the element differ from the text; a few agree by chance right behind the place and carry the end a little on.
    expect(beyond * 100 < 300 * 25 * 3 / 4 && few == 0, "where the reads leave the text for good, they put no letter of it in doubt (" + std::to_string(beyond) + ", " + std::to_string(few) + ")");
    expect(owncopy::comesBack(dna(60), t, where) < 0.5, "another text does not");
}

// Owners with a rate of their own of differing from the piece, some differences read by nobody: how many copies are true as far as they are written?
void unseen() {
    owncopy::Learned longer, shorter;
    longer.error = shorter.error = 1e-3; longer.shape = shorter.shape = 64; longer.differ = shorter.differ = 1e-3; longer.widest = 200; shorter.widest = 460; shorter.scale = 2.3;
    auto count = [](double m) { return static_cast<uint32_t>(m > 0 ? draws::poisson_distribution<int>(m)(rng) : 0); };
    {
        owncopy::Place p; p.same = 40; p.shortSame = 92;
        auto odds = [&](double d, owncopy::Place q) { return owncopy::Owner(d, 5, longer, shorter).differs(q); };
        expect(odds(3, p) > 10 * odds(6, p) && odds(6, p) > 10 * odds(12, p), "the thinner the owner, the easier it differs unseen");
        owncopy::Place blind = p; for (uint32_t& x : blind.shortOther) x = owncopy::kNotAsked;
        expect(odds(6, blind) > 10 * odds(6, p), "what the short word cannot tell stays possible");
        owncopy::Place seen = p; seen.other[1] = 6; seen.shortOther[1] = 14;
        expect(odds(6, seen) > 1e4, "the reads of another letter speak for it");
    }
    struct Drawn { double depth, rate; vector<float> odds; vector<char> noted, differs; };
    vector<Drawn> all;
    vector<vector<float>> odds;
    const int n = 1500;
    for (int i = 0; i < n; ++i) {
        Drawn o;
        o.depth = std::exp(std::log(1.5) + unit() * std::log(16));
        o.rate = std::exp(std::log(1e-6) + unit() * std::log(2e4));
        const size_t length = static_cast<size_t>(between(100, 1500));
        const double others = 5 + 60 * unit();
        owncopy::Owner owner(o.depth, 5, longer, shorter);
        for (size_t x = 0; x < length; ++x) {
            const bool own = unit() >= o.rate;
            owncopy::Place p;
            const uint32_t mine = count(o.depth), more = count(1.3 * o.depth), theirs = count(others);
            const int letter = between(0, 2);
            p.same = theirs + (own ? mine : 0);
            p.shortSame = p.same + count(1.3 * others) + (own ? more : 0);
            for (int l = 0; l < 3; ++l) { p.other[l] = count(longer.error * (others + o.depth)); p.shortOther[l] = p.other[l] + count(1.3 * shorter.error * (others + o.depth)); }
            if (!own) { p.other[letter] += mine; p.shortOther[letter] += mine + more; }
            bool noted = false;
            for (int l = 0; l < 3; ++l) noted = noted || owncopy::holdsOther(o.depth, 5, p.same, p.other[l], longer) > 1.0 / 101 || owncopy::holdsOther(2.3 * o.depth, 5, p.shortSame, p.shortOther[l], shorter) > 1.0 / 101;
            o.odds.push_back(static_cast<float>(owner.differs(p)));
            o.noted.push_back(noted);
            o.differs.push_back(!own);
        }
        odds.push_back(o.odds);
        all.push_back(std::move(o));
    }
    const owncopy::Rates rates(odds);
    size_t before = 0, wrong = 0, whole = 0, deep = 0, deepWhole = 0, letters = 0, written = 0;
    for (const Drawn& o : all) {
        const size_t to = rates.sure(o.odds, o.noted, o.odds.size(), 1.0 / 101);
        size_t hidden = o.odds.size();
        for (size_t x = o.odds.size(); x-- > 0;) if (o.differs[x] && !o.noted[x]) hidden = x;
        before += hidden < o.odds.size();
        wrong += hidden < to;
        whole += to == o.odds.size();
        if (o.depth > 8) { ++deep; deepWhole += to == o.odds.size(); }
        letters += o.odds.size();
        written += to;
    }
    std::printf("  %d owners of 1.5x to 24x, each with its rate of differing: %zu copies wrong without the rule, %zu with it; %zu whole, %.0f %% of the letters, over 8x %zu of %zu whole\n",
                n, before, wrong, whole, 100.0 * static_cast<double>(written) / static_cast<double>(letters), deepWhole, deep);
    expect(wrong <= static_cast<size_t>(n / 101.0) && before > 3 * wrong, "what is written is true at 100 to 1");
    expect(deepWhole >= static_cast<size_t>(0.98 * static_cast<double>(deep)), "owners with enough reads keep all of the piece");
}

// TESSERACT_OWN_COPY_FORKS. Twelve times two rings that share a piece and behind it one that a third ring holds, too: nobody but the two meets in the first,
// and at one end only. And twelve times a thin ring that leaves the other in the first letters, and of which the graph has lost everything behind:
// its own letters stand so close that no read holds a word of the piece in front of one. The depth has to tell the two apart.
void forks() {
    const int n = 12;
    size_t plain = 0, due = 0, wrong = 0, lost = 0, kept = 0, blind = 0, twice = 0;
    bool equal = true;
    for (int round = 0; round < 3; ++round) {
        Case k;
        vector<Molecule> rings, thin, sole;
        for (int i = 0; i < n; ++i) {
            const string c = dna(between(1500, 4000)), d = dna(between(300, 900));
            const double deep = 20 + 40 * unit();
            const Molecule a{dna(between(3000, 6000)) + c + d, true, deep}, b{dna(between(3000, 6000)) + c + d, true, deep * (0.4 + 0.5 * unit())}, x{dna(between(3000, 6000)) + d, true, 30};
            for (const Molecule& m : {a, b, x}) { k.truth.push_back(m); k.shown.push_back(m); }
            rings.push_back(a);
            rings.push_back(b);
            // the thin one: the same first k - 1 letters, then another letter every 20
            const string e = dna(between(1500, 4000)), own = dna(4000), rest = dna(between(3000, 6000));
            string other = e;
            for (size_t j = kK + 5; j < e.size(); j += 20) other[j] = another(e[j]);
            k.truth.push_back({rest + e, true, deep});
            k.shown.push_back(k.truth.back());
            sole.push_back(k.truth.back());
            k.truth.push_back({own + other, true, deep * 0.5});
            k.shown.push_back({own + e.substr(0, kK), false, deep * 0.5});
            thin.push_back(k.truth.back());
        }
        const Got off = grow(k), on = grow(k, 1, 1);
        const owncopy::Result again = owncopy::run(on.g, on.before, kLeast, [&](const std::function<void(const string&, int)>& take) { for (size_t i = on.reads.size(); i-- > 0;) take(on.reads[i], 0); }, 3, {}, 1);
        for (const Molecule& m : rings) { plain += wholeTurn(off, m); due += wholeTurn(on, m); }
        wrong += wrongOnes(on, k.truth);
        for (const owncopy::Row& w : on.r.rows) lost += w.length > 0 && !w.made && holds(thin[0].text + thin[1].text + thin[2].text + thin[3].text + thin[4].text + thin[5].text + thin[6].text + thin[7].text + thin[8].text + thin[9].text + thin[10].text + thin[11].text, on.before[w.contig]);
        // a piece that is one molecule's alone, as the depths show, stands in the contigs already
        for (const owncopy::Row& w : on.r.rows) for (const Molecule& m : sole) twice += w.text.size() > 200 && holds(m.text + m.text, w.text);
        kept += off.r.rows.size();
        blind += on.r.rows.size();
        equal = equal && on.r.contigs.size() == again.contigs.size();
        for (size_t i = 0; i < again.contigs.size() && equal; ++i) equal = on.r.contigs[i].front == again.contigs[i].front && on.r.contigs[i].back == again.contigs[i].back;
    }
    std::printf("  pieces where molecules meet at one end only: whole turns %zu of %d without the switch, %zu with it; copies %zu and %zu, of thin rings whose own way the graph has lost %zu, contigs wrong %zu\n", plain, 6 * n, due, kept, blind, lost, wrong);
    expect(plain == 0 && due >= static_cast<size_t>(6 * n * 0.8), "two rings that part behind a piece of three both get all of it");
    expect(lost == 0 && wrong == 0, "a ring whose own way is lost gets no piece of the other");
    expect(twice == 0, "a piece with one molecule is not written to it a second time");
    expect(equal, "one thread and three, and the reads in another order, write the same copies");
}

// TESSERACT_OWN_COPY_FORKS=3: such a copy is whole or is not made. Thin rings share a long piece, and of many of them the reads do not show every letter
// up to its end: with 1 a part of the piece is written, which stands in the record of the piece already. And next to them pieces that molecules
// share at both ends: there a part is all that a ring can get, and it stays, however short.
void wholeOrNone() {
    const int n = 12;
    size_t parts = 0, wholes = 0, kept = 0, left = 0, other = 0, bothParts = 0, wrong = 0, made = 0;
    bool equal = true;
    for (int round = 0; round < 3; ++round) {
        Case k;
        vector<string> oneEnd;
        for (int i = 0; i < n; ++i) {
            const string c = dna(between(6000, 12000)), d = dna(between(300, 900)), e = dna(between(3000, 6000));
            const double thin = 4 + 5 * unit();
            k.truth.push_back({dna(between(3000, 6000)) + c + d, true, thin});
            k.truth.push_back({dna(between(3000, 6000)) + c + d, true, thin * (0.8 + 0.4 * unit())});
            k.truth.push_back({dna(between(3000, 6000)) + d, true, 30});
            k.truth.push_back({dna(between(3000, 6000)) + e, true, thin});
            k.truth.push_back({dna(between(3000, 6000)) + e, true, 30});
            oneEnd.push_back(c);
        }
        const Got part = grow(k, 1, 1);
        auto again = [&](int threads, bool turned) {
            return owncopy::run(part.g, part.before, kLeast, [&](const std::function<void(const string&, int)>& take) { for (size_t i = 0; i < part.reads.size(); ++i) take(part.reads[turned ? part.reads.size() - 1 - i : i], 0); }, threads, {}, 3);
        };
        const owncopy::Result whole = again(1, false), turned = again(3, true);
        auto atOneEnd = [&](const owncopy::Row& w) {
            const string first = part.g.nodes[w.walk[0] >> 1].seq;
            for (const string& c : oneEnd) if (holds(first, c.substr(kK, 1000))) return true;
            return false;
        };
        auto same = [](const owncopy::Row& a, const owncopy::Row& b) { return a.contig == b.contig && a.made == b.made && a.front == b.front && a.text == b.text && a.length == b.length; };
        // but for the k - 1 letters that the piece behind begins with
        auto toTheEnd = [&](const owncopy::Row& w) { return w.length + std::min(static_cast<size_t>(kK - 1), part.g.nodes[w.walk.back() >> 1].seq.size() - (kK - 1)) >= w.full; };
        for (const owncopy::Row& w : part.r.rows) {
            bool there = false;
            for (const owncopy::Row& x : whole.rows) there = there || same(w, x);
            const bool all = toTheEnd(w), one = atOneEnd(w);
            if (one && !all) { ++parts; left += there; }
            if (one && all) { ++wholes; kept += there; }
            if (!one) { ++other; bothParts += !all; equal = equal && there; }
        }
        for (const owncopy::Row& x : whole.rows) {
            bool there = false;
            for (const owncopy::Row& w : part.r.rows) there = there || same(w, x);
            made += !there;                                  // a copy that 1 does not write
            if (atOneEnd(x)) wrong += !toTheEnd(x);
        }
        expect(whole.stats.partial + whole.rows.size() == part.r.rows.size(), "the log counts the copies that were not made");
        equal = equal && whole.rows.size() == turned.rows.size() && whole.spare == turned.spare;
        for (size_t i = 0; i < turned.contigs.size() && equal; ++i) equal = whole.contigs[i].front == turned.contigs[i].front && whole.contigs[i].back == turned.contigs[i].back;
        // a record that is only the piece stays where a ring did not get its copy
        for (size_t j = 0; j < whole.spare.size(); ++j) if (whole.spare[j]) {
            size_t owners = 0;
            for (size_t i = 0; i < part.before.size(); ++i) owners += i != j && holds(whole.contigs[i].front + part.before[i] + whole.contigs[i].back, part.before[j]);
            expect(owners >= 1, "what is left out stands in a contig that stays");
        }
    }
    std::printf("  thin rings that part behind a piece of three: with 1 %zu parts and %zu whole copies; with 3 %zu and %zu, %zu that 1 has not; pieces of two ends: %zu copies the same, %zu of them parts\n", parts, wholes, left, kept, made, other, bothParts);
    expect(parts >= 10 && wholes >= 10, "the case has both kinds of copies");
    expect(left == 0 && wrong == 0, "a copy that would be a part is not made");
    expect(kept == wholes && made == 0, "and every whole one is the same as before");
    expect(equal && bothParts > 0, "a piece shared at both ends keeps its copies, and threads and the order of the reads change nothing");
}

}  // namespace

// A record that is one whole turn of a small ring, piece and arm, and was not proven to be a circle: the turn is not written a second time.
// A stretch of a large molecule that begins and ends with the same piece looks the same but for that word, and gets its copy.
void turns() {
    const size_t o = kK - 1;
    size_t once = 0, twice = 0, cut = 0, passing = 0;
    const int n = 12;
    for (int i = 0; i < n; ++i) {
        const string x = dna(between(600, 1500)), y = dna(between(150, 400));        // the shared piece; the ring's own part
        string z = dna(4000);                       // the passing molecule is a large ring: an arm from nowhere gets nothing, see silent()
        z[0] = another(y[0]);                       // they part exactly where the piece ends, on both sides: a record of the engine ends with a unitig
        z.back() = another(y.back());
        const vector<Molecule> truth = {{x + y, true, 40}, {x + z, true, 25}};
        const UnitigGraph g = graphOf(truth);
        const vector<string> reads = readsOf(truth);
        const string turn = x + y + x.substr(0, o);
        auto write = [&](const string& ringText, const vector<char>& ring) {
            vector<EmitPiece> pieces;
            auto add = [&](const string& s) { EmitPiece p; p.seq = s; p.scaffold = pieces.size(); pieces.push_back(p); };
            add(ringText);
            for (const Unitig& u : g.nodes) if (!u.deleted && u.seq.size() >= kLeast && !holds(turn, u.seq)) add(u.seq);
            owncopy::toRecords(g, pieces, {}, kLeast, [&](const std::function<void(const string&, int)>& take) { for (const string& r : reads) take(r, 0); }, 2, ring);
            size_t others = 0;
            for (size_t j = 1; j < pieces.size(); ++j) others += pieces[j].ownFront.size() + pieces[j].ownBack.size();
            passing += others > 0;
            return pieces[0].ownFront.size() + pieces[0].ownBack.size();
        };
        once += write(turn, {1}) == 0;
        cut += write(x + y, {1}) == 0;
        twice += write(turn, {}) > 0;
    }
    expect(once == static_cast<size_t>(n), "a whole turn that was taken for a circle is not written twice (" + std::to_string(once) + ")");
    expect(cut == static_cast<size_t>(n), "nor one whose second k - 1 letters were cut off (" + std::to_string(cut) + ")");
    expect(twice == static_cast<size_t>(n), "a record nobody took for a circle gets its copy (" + std::to_string(twice) + ")");
    expect(passing == static_cast<size_t>(3 * n), "the passing molecule gets the piece in every case (" + std::to_string(passing) + ")");
}

// A record that is only a shared piece goes when every molecule has it in its copy, and stays when it may be a molecule of its own.
void leftOver() {
    const int n = 10;
    size_t alone[3] = {0, 0, 0}, gone[3] = {0, 0, 0}, lost = 0, twice = 0, wrong = 0, unclosed = 0;
    for (int round = 0; round < 3; ++round) {
        Case k;
        vector<string> piece;
        for (int i = 0; i < 3 * n; ++i) {
            const string c = dna(between(700, 3000)), d = dna(between(300, 900));
            const double deep = 25 + 30 * unit();
            const bool oneEnd = i % 2;             // the molecules meet at one end of the piece only, or at both
            const string end = oneEnd ? d : "";
            k.truth.push_back({dna(between(3000, 6000)) + c + end, true, deep});
            k.truth.push_back({dna(between(3000, 6000)) + c + end, true, deep * (0.5 + 0.4 * unit())});
            if (oneEnd) k.truth.push_back({dna(between(3000, 6000)) + d, true, 30});
            if (i % 3 == 1) k.truth.push_back({c, true, deep * (0.6 + unit())});        // a ring of its own
            if (i % 3 == 2) k.truth.push_back({c, false, deep * (0.6 + unit())});       // a linear one, that ends where the piece does
            piece.push_back(c);
        }
        const Got off = grow(k), on = grow(k, 1, 1);
        const owncopy::Result again = owncopy::run(on.g, on.before, kLeast, [&](const std::function<void(const string&, int)>& take) { for (size_t i = on.reads.size(); i-- > 0;) take(on.reads[i], 0); }, 3, {}, 1);
        expect(again.spare == on.r.spare, "one thread and three, and the reads in another order, leave out the same");
        expect(off.r.spare.empty(), "without the switch every record stays");
        expect(on.r.spare.size() == on.before.size(), "one mark for every record");
        wrong += wrongOnes(on, k.truth);
        for (size_t j = 0; j < on.before.size(); ++j) if (on.r.spare[j]) {
            expect(on.after[j] == on.before[j], "a record that goes has no copies of its own");
            bool held = false;
            for (size_t x = 0; x < on.before.size(); ++x) held = held || (x != j && !on.r.spare[x] && holds(on.after[x], on.before[j]));
            lost += !held;
            for (size_t x = 0; x < j; ++x) twice += on.r.spare[x] && (holds(on.before[x].substr(0, kK - 1), on.before[j].substr(0, kK - 1)) || holds(on.before[x], on.before[j].substr(on.before[j].size() - kK + 1)) || holds(on.before[j], on.before[x].substr(on.before[x].size() - kK + 1)) || holds(on.before[j], on.before[x].substr(0, kK - 1)));
        }
        for (size_t i = 0; i < piece.size(); ++i) for (size_t j = 0; j < on.before.size(); ++j)
            if (holds(on.before[j], piece[i].substr(kK, piece[i].size() - 2 * kK)) && on.before[j].size() < piece[i].size() + kK) {
                ++alone[i % 3];
                gone[i % 3] += on.r.spare[j] != 0;
                if (i % 3 != 1 || !on.r.spare[j]) continue;      // the ring: what closes it is an arm, and with its copy the record of the ring
                bool ring = false;
                for (size_t x = 0; x < on.after.size(); ++x) ring = ring || ((x >= on.r.spare.size() || !on.r.spare[x]) && holds(on.after[x], piece[i].substr(piece[i].size() - 40) + piece[i].substr(0, 40)));
                unclosed += !ring;
            }
    }
    std::printf("  records that are only a shared piece, two owners: %zu of %zu left out; a ring of its own, too: %zu of %zu, without a record of the ring %zu; a linear molecule, too: %zu of %zu\n", gone[0], alone[0], gone[1], alone[1], unclosed, gone[2], alone[2]);
    expect(alone[0] >= static_cast<size_t>(3 * n * 0.8) && gone[0] >= alone[0] * 0.6, "with a copy for both owners the piece alone goes");
    expect(gone[2] == 0, "a linear molecule that is only this piece keeps its record");
    expect(unclosed == 0, "a ring that is only this piece has a record that goes on past where it closes");
    expect(lost == 0 && wrong == 0, "what goes stands letter by letter in a record that stays");
    expect(twice == 0, "no two that meet go");
}

// A long piece where many molecules meet, and hardly any goes in: the depths say so. In a large sample such walks hold hundreds of millions of letters, and
// what is counted for every word of them would have taken 18 GB. And a long piece that all go into: its words are those of one, however many copies there are.
void memory() {
    const string piece = dna(200000);
    for (const bool all : {false, true}) {
        Case k;
        const string front = dna(500);                       // what comes from nowhere gets no copy
        for (int i = 0; i < 8; ++i) k.truth.push_back({front + dna(1500) + (all || i == 0 ? piece + dna(400) : piece.substr(0, 300)), false, all ? 20.0 : 30.0});
        const Got got = grow(k, 2, 3);
        size_t letters = 0;
        for (const string& s : got.before) letters += s.size();
        const long long before = live;
        most = before;
        const auto take = [&](const std::function<void(const string&, int)>& f) { for (const string& r : got.reads) f(r, 0); };
        double asked = 0;                                    // what the step says that it needs, before it takes it
        const owncopy::Result r = owncopy::run(got.g, got.before, kLeast, take, 2, {}, 3, [&](double bytes, const char*) { asked = std::max(asked, bytes + static_cast<double>(live - before)); });
        const double held = static_cast<double>(most - before) / static_cast<double>(letters);
        std::printf("  a piece of %zu letters, 8 molecules at its end, %s: %zu copies, %zu letters; at most %.0f bytes for a letter of the contigs\n", piece.size(),
                    all ? "all go in" : "one goes in", r.rows.size(), r.stats.letters, held);
        // How many of the eight are whole is not promised: a copy ends where it is no longer true at 100 to 1, and over 200,000 letters at 20x that is often before the end.
        size_t whole = 0, wrong = 0;
        for (size_t i = 0; i < got.before.size(); ++i) wrong += !isTrue(r.contigs[i].front + got.before[i] + r.contigs[i].back, k.truth);
        for (const owncopy::Row& w : r.rows) whole += w.length == w.full && w.length + kK > piece.size();
        expect(wrong == 0, "every contig is a stretch of one molecule");
        expect(all ? whole > 0 : r.stats.letters < piece.size(), all ? "a copy goes through the whole piece" : "those that do not go in get no copy of it");
        expect(held < (all ? 160 : 60), "the step takes " + std::to_string(held) + " bytes for a letter of the contigs");
        expect(static_cast<double>(most - before) < 1.05 * asked + 4e6, "it takes no more than it asks for: " + std::to_string(most - before) + " of " + std::to_string(asked));
        // Where there is no memory the step is given up, and the records are what they were.
        vector<EmitPiece> pieces;
        for (const string& c : got.before) { EmitPiece p; p.seq = c; p.scaffold = pieces.size(); pieces.push_back(p); }
        for (int time = 1; time <= 2; ++time) {              // refused before the depths, and before the letters
            int calls = 0;
            bool thrown = false;
            try { owncopy::toRecords(got.g, pieces, {}, kLeast, take, 2, {}, 3, [&](double, const char*) { if (++calls == time) throw std::bad_alloc(); }); } catch (const std::bad_alloc&) { thrown = true; }
            bool same = thrown;
            for (size_t i = 0; i < pieces.size(); ++i) same = same && pieces[i].length() == got.before[i].size() && pieces[i].seq == got.before[i] && pieces[i].ownExact;
            expect(same, "without memory the records stay as they were");
        }
    }
}

// Steps that write a shared piece once for each of two genomes leave unitigs that hold the same words. Here the two arms of a piece end with the same
// letters, more than k of them: a contig's end belongs to one arm, and gets one copy.
void sameWords() {
    size_t wrong = 0, twice = 0, untold = 0, missing = 0, copies = 0, due = 0;
    for (const int forks : {0, 3}) for (int round = 0; round < 20; ++round) {
        Case k;
        const string c = dna(between(500, 1200));
        for (int i = 0; i < 2; ++i) k.truth.push_back({dna(between(1000, 3000)) + c, true, i ? 14.0 : 40.0});
        const size_t cut = between(1, 150);
        const Got g = grow(k, 2, forks, [&](UnitigGraph& graph) {
            for (Unitig& V : graph.nodes) {
                if (V.deleted || V.ends[0].size() != 2 || V.ends[1].size() != 2) continue;
                for (int e = 0; e < 2; ++e) {              // the first `cut` letters behind the k - 1 shared ones go to both arms
                    const string in = e == 0 ? V.seq : reverseComplement(V.seq), more = in.substr(kK - 1, cut);
                    for (const Link& l : V.ends[e]) {
                        string& arm = graph.nodes[l.to].seq;
                        arm = l.toEnd == 1 ? arm + more : reverseComplement(more) + arm;
                    }
                    V.seq = e == 0 ? in.substr(cut) : reverseComplement(in.substr(cut));
                }
            }
        });
        wrong += wrongOnes(g, k.truth);
        copies += g.r.rows.size();
        due += 2;
        std::map<std::pair<size_t, bool>, size_t> of;
        for (const owncopy::Row& w : g.r.rows) if (!w.made) { twice += of.count({w.contig, w.front}); of[{w.contig, w.front}] += w.length; }
        for (size_t i = 0; i < g.before.size(); ++i) {
            untold += g.r.contigs[i].front.size() != of[{i, true}];
            untold += g.r.contigs[i].back.size() != of[{i, false}];
        }
        size_t grown = 0;                                  // how far a copy goes is asked elsewhere
        for (size_t i = 0; i < g.before.size(); ++i) grown += g.after[i].size() > g.before[i].size();
        missing += 2 - std::min<size_t>(2, grown);
    }
    std::printf("  two arms that end with the same letters: %zu copies of %zu, ends with two copies %zu, copies that are not in the contig %zu, owners without a copy %zu, contigs wrong %zu\n", copies, due, twice, untold, missing, wrong);
    expect(twice == 0, "one end of a contig gets one copy");
    expect(untold == 0, "every row stands for letters of the contig");
    expect(missing == 0, "both owners have a copy");
    expect(wrong == 0, "and no contig is wrong");
}

int main() {
    shapes();
    hidden();
    silent();
    tables();
    places();
    unseen();
    turns();
    forks();
    wholeOrNone();
    leftOver();
    memory();
    sameWords();                                             // last: the cases before it draw the numbers that they always drew
    std::printf("own copy: %d checks, %d failed\n", checks, failed);
    return failed ? 1 : 0;
}
