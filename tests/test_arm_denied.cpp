// A join over a shared piece that the arm's own fragments deny (src/arm_denied.h, src/own_fragments.h), on drawn strains where the truth is known: a shared piece with two
// arms and one way out, for the way of one strain was lost. The strain whose way is left must keep it or get it, whoever had it before; and where
// both strains go on alike, or where the graph is right, nothing may change.
#include <algorithm>
#include <cstdio>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "arm_denied.h"
#include "own_copy.h"
#include "own_fragments.h"
#include "steady_draws.h"
#include "test_env.h"

using namespace ts;
using std::string;
using std::vector;

namespace {

int failures = 0, checks = 0;
#define CHECK(c) do { ++checks; if (!(c)) { ++failures; std::fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); } } while (0)

constexpr int K = 99;
constexpr size_t OV = static_cast<size_t>(K) - 1;

size_t below(std::mt19937_64& r, size_t n) { return static_cast<size_t>(r() % n); }
string letters(std::mt19937_64& r, size_t n) { string s(n, 'A'); for (char& c : s) c = "ACGT"[r() & 3]; return s; }
char otherThan(std::mt19937_64& r, char c) { char d; do d = "ACGT"[r() & 3]; while (d == c); return d; }

struct Pair { string a, b; };
// Fragments of `length` letters with reads of 150, `depth` reads over a letter, one letter in `wrong` misread.
void sequence(std::mt19937_64& r, const string& genome, double depth, size_t wrong, vector<Pair>& to) {
    const size_t n = static_cast<size_t>(depth * static_cast<double>(genome.size()) / 300);
    for (size_t i = 0; i < n; ++i) {
        const size_t length = 300 + below(r, 200), at = below(r, genome.size() - length + 1);
        string f = genome.substr(at, length);
        if (r() & 1) f = reverseComplement(f);
        Pair p{f.substr(0, 150), reverseComplement(f.substr(length - 150))};
        for (string* s : {&p.a, &p.b}) for (char& c : *s) if (below(r, wrong) == 0) c = otherThan(r, c);
        to.push_back(p);
    }
}
ownfrag::Fragments through(const vector<Pair>& reads, int threads = 1) {
    return [&reads, threads](const ownfrag::Take& take) { for (size_t i = 0; i < reads.size(); ++i) take(reads[i].a, reads[i].b, static_cast<int>(i % static_cast<size_t>(threads))); };
}
uint64_t node(uint32_t u, int d = 0) { return static_cast<uint64_t>(u) << 1 | static_cast<uint64_t>(d); }
void link(UnitigGraph& g, uint32_t a, uint32_t b) { g.nodes[a].ends[1].push_back({b, 0}); g.nodes[b].ends[0].push_back({a, 1}); }
uint32_t add(UnitigGraph& g, const string& s, double depth) { Unitig u; u.seq = s; u.coverage = depth; g.nodes.push_back(u); return static_cast<uint32_t>(g.nodes.size() - 1); }

// Two strains: left part, shared piece, right part. Only the way of strain `keeps` out of the piece is in the graph.
struct Place { uint32_t arm[2], piece, way; bool both; };
struct Drawn { UnitigGraph g; vector<Pair> reads; vector<Place> places; };
Drawn draw(std::mt19937_64& r, int n, double both, double depthA, double depthB) {
    Drawn d;
    d.g.setK(K);
    for (int i = 0; i < n; ++i) {
        const string piece = letters(r, OV + 20 + below(r, 60)), way = letters(r, 1500);
        string left[2] = {letters(r, 1500), letters(r, 1500)}, right[2] = {way, way};
        if (left[1].back() == left[0].back()) left[1].back() = otherThan(r, left[0].back());      // the last own letters differ, or the piece would begin earlier
        // The strains part again one to sixty letters behind the piece in one letter, and stay alike else.
        Place p;
        p.both = static_cast<double>(below(r, 1000)) < 1000 * both;
        if (!p.both) { const size_t at = below(r, 60); right[1][at] = otherThan(r, right[1][at]); }
        const double depth[2] = {depthA, depthB};
        for (int s = 0; s < 2; ++s) sequence(r, left[s] + piece + right[s], depth[s], 300, d.reads);
        const double share = 52.0 / 150;                     // words of 99 letters over a letter, for one read over it
        for (int s = 0; s < 2; ++s) p.arm[s] = add(d.g, left[s] + piece.substr(0, OV), depth[s] * share);
        p.piece = add(d.g, piece, (depthA + depthB) * share);
        p.way = add(d.g, piece.substr(piece.size() - OV) + right[0], depthA * share);
        for (const uint32_t a : p.arm) link(d.g, a, p.piece);
        link(d.g, p.piece, p.way);
        d.places.push_back(p);
    }
    return d;
}
armdenied::Setting setting() { armdenied::Setting s; s.act = true; s.reach = 500; s.prefix = 250; s.perDepth = 150.0 / 52; return s; }
bool has(const vector<armdenied::Path>& chains, const armdenied::Path& p) {
    armdenied::Path q; for (size_t i = p.size(); i-- > 0;) q.push_back(p[i] ^ 1);
    return std::find(chains.begin(), chains.end(), p) != chains.end() || std::find(chains.begin(), chains.end(), q) != chains.end();
}

void theAsking() {
    std::mt19937_64 r(1);
    const string own = letters(r, 1000), shared = letters(r, OV), right = letters(r, 700);
    string text = own + shared + right, other = text;
    const size_t at = own.size() + OV + 40;
    other[at] = otherThan(r, other[at]);
    vector<Pair> reads;
    sequence(r, other, 20, 1000000, reads);
    ownfrag::View v{text.substr(own.size() - 31), 31}, w{other.substr(own.size() - 31), 31};
    const auto said = ownfrag::ask({v, w}, OV, through(reads), 1);
    CHECK(said[0].fragments > 5 && said[1].fragments == said[0].fragments);
    CHECK(said[0].denied > 2 && said[0].at == OV + 40 && said[0].letter == other[at] && said[0].other >= said[0].denied);
    CHECK(said[1].denied == 0);
    // The letters that the graph has proven are not asked.
    string early = text;
    early[own.size() + 10] = otherThan(r, early[own.size() + 10]);
    CHECK(ownfrag::ask({{early.substr(own.size() - 31), 31}}, OV, through(reads), 1)[0].at == OV + 40);
    // One that agrees is enough.
    vector<Pair> some = reads;
    const size_t from = own.size() - 60;
    some.push_back({text.substr(from, 150 + 60), string()});
    const auto mixed = ownfrag::ask({v}, OV, through(some), 1);
    CHECK(mixed[0].denied == 0 && mixed[0].fragments == said[0].fragments + 1);
    // Neither the order nor the workers matter, and an empty view or none is no harm.
    vector<Pair> turned(reads.rbegin(), reads.rend());
    const auto again = ownfrag::ask({v, w, {"", 0}}, OV, through(turned, 3), 3);
    CHECK(again[0].denied == said[0].denied && again[0].other == said[0].other && again[0].at == said[0].at && again[0].fragments == said[0].fragments && again[2].fragments == 0);
    CHECK(ownfrag::ask({}, OV, through(reads), 1).empty());
}

void theChange() {
    using armdenied::Chains;
    using armdenied::Path;
    const uint64_t A = node(1), R = node(2), P = node(3), N = node(4), M = node(5), X = node(6), Y = node(7);
    const vector<uint32_t> asked{1, 2};
    const auto change = [&](vector<Path>& c, bool swap = true) { return Chains(c, asked).change(A, P, N, R, swap); };
    { vector<Path> c{{X, A, P, N, M}};                     CHECK(change(c) == Chains::Done::Swapped && c.size() == 2 && has(c, {X, A}) && has(c, {R, P, N, M})); }
    { vector<Path> c{{X, A, P, N, M}, {Y, R}};             CHECK(change(c) == Chains::Done::Swapped && c.size() == 2 && has(c, {X, A}) && has(c, {Y, R, P, N, M})); }
    { vector<Path> c{{M ^ 1, N ^ 1, P ^ 1, A ^ 1}, {R ^ 1, Y}}; CHECK(change(c) == Chains::Done::Swapped && has(c, {A}) && has(c, {Y ^ 1, R, P, N, M})); }
    { vector<Path> c{{X, A, P, N, M}, {Y, R, P, N}};       CHECK(change(c) == Chains::Done::Swapped && c.size() == 2 && has(c, {X, A}) && has(c, {Y, R, P, N, M})); }
    { vector<Path> c{{X, A, P, N}, {Y, R, P, N, M}};       CHECK(change(c) == Chains::Done::Swapped && c.size() == 2 && has(c, {X, A}) && has(c, {Y, R, P, N, M})); }
    // The rival goes on to somewhere else, stands in the same chain, or in two places: only opened.
    { vector<Path> c{{X, A, P, N, M}, {Y, R, P, X}};       CHECK(change(c) == Chains::Done::Taken && c.size() == 3 && has(c, {X, A}) && has(c, {P, N, M}) && has(c, {Y, R, P, X})); }
    { vector<Path> c{{R, A, P, N, M}};                     CHECK(change(c) == Chains::Done::Taken && has(c, {R, A}) && has(c, {P, N, M})); }
    { vector<Path> c{{X, A, P, N}, {Y, R}, {M, R}};        CHECK(change(c) == Chains::Done::Taken && c.size() == 4 && has(c, {P, N})); }
    { vector<Path> c{{X, A, P, N, M}, {Y, R}};             CHECK(change(c, false) == Chains::Done::Opened && has(c, {P, N, M}) && has(c, {Y, R})); }
    { vector<Path> c{{X, A, P}, {N, M}}, was = c;          CHECK(change(c) == Chains::Done::Moved && c == was); }
    // No letter goes: every unitig stands somewhere afterwards, a second change finds the chains as they are.
    { vector<Path> c{{X, A, P, N, M}, {Y, R}}; Chains on(c, asked); CHECK(on.change(A, P, N, R, true) == Chains::Done::Swapped && on.change(R, P, N, A, true) == Chains::Done::Swapped && has(c, {X, A, P, N, M}) && has(c, {Y, R})); }
}

// Every question has a measure as long as itself: of the arm where it is long enough, else from inside a unitig, spread over all of them; and none reaches farther than there are measures.
void theMeasures() {
    std::mt19937_64 r(5);
    UnitigGraph g;
    g.setK(K);
    for (const size_t n : {5000, 120, 900, 3000, 200}) add(g, letters(r, n), 10);
    vector<armdenied::Asked> q;
    for (size_t i = 0; i < 12; ++i) q.push_back({OV + 20 * i, i % 3 == 0 ? size_t{1000} : 10 * i});
    size_t reach = 500, own = 0;
    const auto self = [&](size_t, size_t n) { ++own; return ownfrag::View{string(31 + n, 'A'), 31}; };
    const vector<ownfrag::View> all = armdenied::measures(g, q, OV, reach, self);
    CHECK(reach == OV + 220 && own == 4 && all.size() == q.size());
    std::map<size_t, size_t> from;
    for (size_t i = 0; i < all.size(); ++i) {
        CHECK(all[i].own == 31 && all[i].text.size() == 31 + q[i].letters);
        for (size_t u = 0; u < g.nodes.size(); ++u) from[u] += g.nodes[u].seq.find(all[i].text) != string::npos;
    }
    CHECK(from[0] > 1 && from[3] > 1 && from[1] == 0 && from[4] == 0);
    // Too few places: only the short questions are asked; none at all: no question.
    UnitigGraph small;
    small.setK(K);
    add(small, letters(r, 700), 10);
    reach = 500;
    const size_t two = armdenied::measures(small, q, OV, reach, self).size();
    CHECK(reach > OV && reach < OV + 220 && two > 0);
    reach = 500;
    CHECK(armdenied::measures(UnitigGraph(), {{300, 0}, {200, 50}}, OV, reach, self).empty() && reach == OV);
}

// The chains take the wrong arm in `wrong` of the places; what comes out is counted against the truth.
struct Count { size_t right = 0, wrong = 0, open = 0; armdenied::Stats stats; };
Count played(uint64_t seed, double wrong, double both, double depthA, double depthB, int mode = 2) {
    std::mt19937_64 r(seed);
    Drawn d = draw(r, 300, both, depthA, depthB);
    vector<armdenied::Path> chains;
    for (const Place& p : d.places) {
        const int t = static_cast<double>(below(r, 1000)) < 1000 * wrong ? 1 : 0;
        chains.push_back({node(p.arm[t]), node(p.piece), node(p.way)});
        chains.push_back({node(p.arm[1 - t])});
    }
    const vector<armdenied::Path> was = chains;
    armdenied::Setting s = setting();
    s.act = mode == 2;
    armdenied::Bars bars;
    Count c;
    c.stats = armdenied::run(d.g, chains, s, through(d.reads), bars);
    if (mode == 1) CHECK(chains == was && bars.at.empty());
    for (const Place& p : d.places) {
        const bool a = has(chains, {node(p.arm[0]), node(p.piece), node(p.way)}), b = has(chains, {node(p.arm[1]), node(p.piece), node(p.way)});
        ++(a || (b && p.both) ? c.right : b ? c.wrong : c.open);
    }
    armdenied::logStats(c.stats, mode == 2);
    return c;
}

// Deep arms whose questions run to the end of what their fragments show, beside measures of thin arms with short ones: a letter that one fragment alone reaches is misread as often in
// both, and the deep arms have more of them. None of these goes on wrongly; one arm in twenty does, and is denied by many.
void theRim() {
    std::mt19937_64 r(41);
    const auto sign = [&](uint32_t own, uint16_t alone) {
        armdenied::Sign x;
        x.own = own;
        x.reached = {alone, 30, 40, 50};
        if (below(r, 500) < alone) { x.denied = x.other = 1; x.at = OV + 300; }
        return x;
    };
    vector<armdenied::Sign> inside;
    vector<std::pair<armdenied::Sign, armdenied::Sign>> forks;
    for (int i = 0; i < 2000; ++i) inside.push_back(sign(8 + static_cast<uint32_t>(below(r, 24)), 10));
    for (int i = 0; i < 1000; ++i) forks.push_back({sign(64 + static_cast<uint32_t>(below(r, 300)), 60), {}});
    for (int i = 0; i < 50; ++i) { armdenied::Sign x = sign(64, 60); x.denied = 12; x.other = 50; x.at = OV + 60; forks.push_back({x, {}}); }
    armdenied::Worth w;
    w.learn(inside, forks);
    int misread = 0, cut = 0, found = 0;
    for (size_t i = 0; i < forks.size(); ++i) {
        const bool on = w.goesOn(forks[i].first, forks[i].second) >= 0.5;
        if (i < 1000) { misread += forks[i].first.denied; cut += !on; } else found += !on;
    }
    std::fprintf(stderr, "a deep arm's far end: %d of 1000 misread, %d of them cut; %d of 50 that go elsewhere found\n", misread, cut, found);
    CHECK(misread > 80 && cut <= 2 && found == 50);
}


void theWhole() {
    // One join in eight wrong: nearly all of them go to the other arm, and hardly a right one goes.
    const Count a = played(11, 0.125, 0.1, 20, 8);
    std::fprintf(stderr, "one in eight wrong: right %zu wrong %zu open %zu\n", a.right, a.wrong, a.open);
    CHECK(a.stats.swapped > 20 && a.right >= 290 && a.wrong <= 6);
    // All of them right, and all with two strains that go on alike: nothing is to do.
    const Count b = played(12, 0, 0.1, 20, 8), c = played(13, 0.5, 1, 20, 8);
    std::fprintf(stderr, "none wrong: right %zu wrong %zu open %zu | all alike: right %zu open %zu\n", b.right, b.wrong, b.open, c.right, c.open);
    CHECK(b.right >= 298 && c.right >= 298);
    // The arm that was lost is the deep one.
    const Count d = played(14, 0.125, 0.1, 6, 40);
    std::fprintf(stderr, "the thin strain has the way: right %zu wrong %zu open %zu\n", d.right, d.wrong, d.open);
    CHECK(d.right + d.open >= 285 && d.wrong <= 15);
    // The log alone changes nothing, and counts the same.
    CHECK(played(11, 0.125, 0.1, 20, 8, 1).stats.swapped == a.stats.swapped);
}

void theBars() {
    // The end of a chain that would absorb the piece and the way behind it is asked, and barred where it is denied.
    std::mt19937_64 r(21);
    Drawn d = draw(r, 200, 0, 20, 10);
    for (const Place& p : d.places) d.g.nodes[p.way].seq.resize(OV + 80);
    vector<armdenied::Path> chains;
    for (const Place& p : d.places) for (const uint32_t a : p.arm) chains.push_back({node(a)});
    const vector<armdenied::Path> was = chains;
    armdenied::Bars bars;
    const armdenied::Stats s = armdenied::run(d.g, chains, setting(), through(d.reads), bars);
    armdenied::logStats(s, true);
    size_t rightly = 0, wrongly = 0;
    for (const Place& p : d.places) { rightly += bars.beyond(node(p.arm[1]), node(p.piece)); wrongly += bars.beyond(node(p.arm[0]), node(p.piece)); }
    std::fprintf(stderr, "barred: %zu of 200 that do not go on, %zu of 200 that do\n", rightly, wrongly);
    CHECK(chains == was && s.joined == 0 && wrongly <= 2 && rightly >= 150);
    // No room: nothing is asked, nothing changes.
    armdenied::Bars none;
    CHECK(!armdenied::run(d.g, chains, setting(), through(d.reads), none, [](double) { return false; }).room && chains == was && none.at.empty());
}

// The copy of a shared piece that a second arm gets (own_copy.h): it ends before the letter that the arm's own fragments deny, and nowhere else.
void theCopies() {
    std::mt19937_64 r(31);
    Drawn d = draw(r, 200, 0.5, 40, 12);
    for (const Place& p : d.places) for (const uint32_t a : p.arm) link(d.g, add(d.g, letters(r, 300) + d.g.nodes[a].seq.substr(0, OV), d.g.nodes[a].coverage), a);      // an arm from nowhere gets no copy
    vector<string> contigs;
    for (const Place& p : d.places) {
        const string a = d.g.nodes[p.arm[0]].seq, piece = d.g.nodes[p.piece].seq, way = d.g.nodes[p.way].seq;
        contigs.push_back(a + piece.substr(OV) + way.substr(OV));
        contigs.push_back(d.g.nodes[p.arm[1]].seq);
    }
    const owncopy::Reads single = [&](const std::function<void(const string&, int)>& take) { for (const Pair& p : d.reads) { take(p.a, 0); take(p.b, 0); } };
    size_t whole[2][2] = {{0, 0}, {0, 0}}, written[2] = {0, 0};      // copies that go beyond the place where the strain parts, for switch 0 and 2: strains that go on alike, that do not
    for (int mode = 0; mode < 2; ++mode) {
        const owncopy::Result made = owncopy::run(d.g, contigs, 1000, single, 1, {}, 2, {}, owncopy::Own{2 * mode, 500, through(d.reads)});
        for (size_t i = 0; i < d.places.size(); ++i) {
            const size_t n = made.contigs[2 * i + 1].back.size() + made.contigs[2 * i + 1].front.size();
            written[mode] += n;
            whole[mode][d.places[i].both ? 0 : 1] += n >= d.g.nodes[d.places[i].piece].seq.size() - OV + 60;
        }
        if (mode == 0) {                                     // the log alone changes nothing
            const owncopy::Result log = owncopy::run(d.g, contigs, 1000, single, 1, {}, 2, {}, owncopy::Own{1, 500, through(d.reads)});
            bool same = log.contigs.size() == made.contigs.size();
            for (size_t i = 0; same && i < log.contigs.size(); ++i) same = log.contigs[i].back == made.contigs[i].back && log.contigs[i].front == made.contigs[i].front;
            CHECK(same);
        }
    }
    std::fprintf(stderr, "copies that go beyond the place: alike %zu -> %zu, parted %zu -> %zu; letters %zu -> %zu\n", whole[0][0], whole[1][0], whole[0][1], whole[1][1], written[0], written[1]);
    CHECK(whole[0][0] > 20 && whole[0][1] > 20 && whole[1][0] + 2 >= whole[0][0] && 4 * whole[1][1] < whole[0][1]);
}

}  // namespace

int main() {
    theAsking();
    theChange();
    theMeasures();
    theRim();
    theWhole();
    theBars();
    theCopies();
    std::fprintf(stderr, "test_arm_denied: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
