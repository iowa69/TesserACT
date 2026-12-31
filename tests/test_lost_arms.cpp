// Letters of a thin genome that the graph has lost (src/meta/lost_arms.h): found in the reads, put back into the graph, and never
// made out of misread letters.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <random>

#include "core_wiring.h"
#include "lost_arms.h"
#include "steady_draws.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace ts;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
constexpr int k = 77;
constexpr double bar = 100.0 / 101, misread = 0.003;
std::mt19937 rng(41);

char other(char c) { return "CGTA"[baseCode(c)]; }
// Pairs of 150 letters at `depth`, a letter in 300 misread; `where`: a letter that every read of one strand misreads one time in `often`
void sample(std::vector<wpr::Pair>& out, const std::string& s, double depth, size_t where = std::string::npos, int often = 0) {
    draws::normal_distribution<double> ins(420, 70);
    for (int i = 0, n = static_cast<int>(depth * static_cast<double>(s.size()) / 300); i < n; ++i) {
        const size_t f = static_cast<size_t>(std::max(160.0, ins(rng))), p = rng() % (s.size() - f);
        std::string t = s;
        if (where >= p && where < p + 150 && often && rng() % static_cast<unsigned>(often) == 0) t[where] = other(t[where]);
        std::vector<wpr::Pair> one;
        wpr::fragment(one, t, p, f, 150);
        for (std::string* r : {&one[0].first, &one[0].second}) for (char& c : *r) if (rng() % 1000 < 1000 * misread) c = other(c);
        out.push_back(one[0]);
    }
}
UnitigGraph graphOf(const std::string& s, double depth) {
    UnitigGraph g;
    g.setK(k);
    Unitig u;
    u.seq = s; u.coverage = depth;
    g.nodes.push_back(u);
    return g;
}
// Every sequence the graph spells from its first unitig on, one choice at every fork: 0 the deep arm, 1 the thin one.
std::string walk(const UnitigGraph& g, int which) {
    std::string s = g.nodes[0].seq;
    for (uint32_t u = 0; !g.nodes[u].ends[1].empty();) {
        const auto& L = g.nodes[u].ends[1];
        uint32_t v = L[0].to;
        if (L.size() == 2 && (g.nodes[L[1].to].coverage < g.nodes[v].coverage) == (which == 1)) v = L[1].to;
        s += g.nodes[v].seq.substr(k - 1);
        u = v;
    }
    return s;
}
struct Outcome { lostarms::Stats st; UnitigGraph g; };
Outcome put(const std::string& deep, double depth, const std::vector<wpr::Pair>& p, int threads = 2) {
    Outcome o;
    o.g = graphOf(deep, depth);
    const auto reads = v3r::store(p, "lost-arms");
    o.st = lostarms::putBack(o.g, reads, threads, misread, bar, false);
    return o;
}

void foundAndPutBack() {
    // letters that differ, a stretch lost, a stretch won, two differences nearer than a word of the graph, and
    // three nearer than an anchoring word: no read holds the unitig's own letters right beside the middle one
    const std::string deep = v3r::dna(12000, 5);
    std::string thin = deep;
    size_t places = 0;
    for (size_t p = 500; p < 8000; p += 450) { thin[p] = other(thin[p]); ++places; }
    thin[8300] = other(thin[8300]); thin[8340] = other(thin[8340]); places += 2;
    for (const size_t p : {8600, 8604, 8620}) { thin[p] = other(thin[p]); ++places; }
    thin = thin.substr(0, 9000) + thin.substr(9012, 988) + "ACCTGGATC" + thin.substr(10000);
    places += 2;
    std::vector<wpr::Pair> p;
    sample(p, deep, 40);
    sample(p, thin, 20);
    const Outcome o = put(deep, 30, p);
    std::printf("  lost letters: %zu places seen, %zu real of %zu, %zu arms (error %.4f strand %.1e real %.1e together %.3f)\n", o.st.seen, o.st.real, places, o.st.arms.size(),
                o.st.rates.error, o.st.rates.strand, o.st.rates.real, o.st.rates.together);
    expect(o.st.real == places && o.st.put == places, "every lost letter is found, and none is made up");
    expect(o.st.rates.between > 0.5 * static_cast<double>(places) / static_cast<double>(deep.size()) && o.st.rates.between < 2 * static_cast<double>(places) / static_cast<double>(deep.size()), "how often the two genomes differ is measured");
    expect(o.st.arms.size() == places - 3, "places nearer than a word are one arm");
    expect(o.g.validate().empty(), "the graph is whole");
    expect(walk(o.g, 0) == deep, "along the deep arms it spells the deep genome");
    expect(walk(o.g, 1) == thin, "along the arms put back it spells the thin genome");
    for (const int threads : {1, 7}) {
        const Outcome b = put(deep, 30, p, threads);
        bool same = b.g.nodes.size() == o.g.nodes.size() && b.st.arms == o.st.arms;
        for (size_t u = 0; same && u < b.g.nodes.size(); ++u) same = b.g.nodes[u].seq == o.g.nodes[u].seq && b.g.nodes[u].coverage == o.g.nodes[u].coverage;
        expect(same, "the same with " + std::to_string(threads) + " threads");
    }
    UnitigGraph g = o.g;
    expect(lostarms::takeAway(g, o.st.arms) == o.st.arms.size(), "nothing decided: every arm is taken away again");
    g.removeDeleted();
    g.compact();
    expect(g.liveCount() == 1 && (g.nodes[0].seq == deep || reverseComplement(g.nodes[0].seq) == deep), "and the graph is what it was");
}

// Differences so close and so many that no read has a whole anchoring word on both sides: every read stands on one side of them.
void anchoredOnOneSide() {
    const std::string deep = v3r::dna(9000, 15);
    std::string thin = deep;
    size_t places = 0;
    for (size_t p = 4000; p < 4100; p += 20) { thin[p] = other(thin[p]); ++places; }
    std::vector<wpr::Pair> p;
    sample(p, deep, 40);
    sample(p, thin, 20);
    const Outcome o = put(deep, 30, p);
    expect(o.st.real == places && o.st.arms.size() == 1 && walk(o.g, 1) == thin, "a group of letters that no read spans is found from either side");
    // A unit lost in a tandem: behind it the read agrees with the unitig again when shifted, and is no row of other letters.
    std::string unit = "ACGGTCATTG", tandem;
    for (int i = 0; i < 14; ++i) tandem += unit;
    for (size_t i = 25; i < tandem.size(); i += 37) tandem[i] = other(tandem[i]);       // copies are not all alike
    const std::string longer = v3r::dna(4000, 16) + tandem + v3r::dna(4000, 17), shorter = longer.substr(0, 4060) + longer.substr(4070);
    p.clear();
    sample(p, longer, 40);
    sample(p, shorter, 20);
    const Outcome t = put(longer, 30, p);
    size_t wrong = 0;
    for (const std::string& s : t.st.arms) wrong += shorter.find(s) == std::string::npos;
    std::printf("  a unit lost in a tandem: %zu real, %zu arms, %zu wrong\n", t.st.real, t.st.arms.size(), wrong);
    expect(wrong == 0, "a lost unit of a tandem is not written as other letters");
}

void nothingMadeUp() {
    const std::string deep = v3r::dna(60000, 6);
    std::vector<wpr::Pair> p;
    sample(p, deep, 200);
    const Outcome a = put(deep, 100, p);
    std::printf("  one genome at 200x: %zu places seen, %zu real\n", a.st.seen, a.st.real);
    expect(a.st.seen > 100, "misread letters are there");
    expect(a.st.real == 0 && a.g.nodes.size() == 1, "misread letters are no genome");
    // one strand misreads one letter in three at one place
    p.clear();
    sample(p, deep, 60, 30000, 3);
    const Outcome b = put(deep, 60, p);
    expect(b.st.real == 0, "a letter that one strand alone misreads is no genome");
    // a genome too thin to prove anything: what is put back is right all the same
    std::string thin = deep;
    for (size_t q = 500; q < 59000; q += 450) thin[q] = other(thin[q]);
    p.clear();
    sample(p, deep, 40);
    sample(p, thin, 3);
    const Outcome c = put(deep, 40, p);
    size_t wrong = 0;
    for (const std::string& s : c.st.arms) wrong += thin.find(s) == std::string::npos;
    std::printf("  a genome at 3x beside one at 40x: %zu of 130 letters proven, %zu wrong\n", c.st.real, wrong);
    expect(wrong == 0, "what is put back beside a very thin genome is its own");
}

// Two genomes that part before and after one shared piece; the piece holds one more difference, which the graph has lost.
void piecesWithALostLetter() {
    const size_t half = 160;
    const std::string A1 = v3r::dna(5000, 1) + "A", A2 = v3r::dna(5000, 2) + "C", B1 = "G" + v3r::dna(5000, 3), B2 = "T" + v3r::dna(5000, 4);
    const std::string c1 = v3r::dna(half, 5), c2 = v3r::dna(half, 6), longer = v3r::dna(60000, 7);
    const std::string deep = A1 + c1 + "A" + c2 + B1, thin = A2 + c1 + "G" + c2 + B2;
    const size_t a = A1.size(), core = 2 * half + 1, ov = k - 1;
    std::vector<wpr::Pair> p;
    sample(p, deep, 80); sample(p, thin, 30); sample(p, longer, 80);
    const auto reads = v3r::store(p, "lost-arms-core");
    for (const int with : {0, 1, 2}) {                       // the chains, and the lost letters too
        const bool phase = with > 0, lost = with == 2;
        UnitigGraph g;
        g.setK(k);
        auto add = [&](const std::string& s, double cov) { Unitig u; u.seq = s; u.coverage = cov; g.nodes.push_back(u); };
        add(deep.substr(0, a + ov), 40); add(thin.substr(0, a + ov), 15);
        add(c1 + "A" + c2, 55);
        add(deep.substr(a + core - ov), 40); add(thin.substr(a + core - ov), 15);
        add(longer, 40);
        for (const auto& e : std::vector<std::pair<unsigned, unsigned>>{{0, 2}, {1, 2}, {2, 3}, {2, 4}}) wpr::edge(g, e.first, e.second);
        corewire::run(g, reads, 2, true, false, phase, nullptr, misread, lost);
        auto holds = [&](const std::string& s) {
            return std::any_of(g.nodes.begin(), g.nodes.end(), [&](const Unitig& u) { return !u.deleted && (u.seq == s || reverseComplement(u.seq) == s); });
        };
        std::string mixed = thin;
        mixed[a + half] = 'A';
        expect(g.validate().empty(), "the graph is whole after the wiring");
        expect(holds(deep), "the deep genome is one piece");
        if (lost) expect(holds(thin) && !holds(mixed), "the thin genome is one piece with its own letter");
        else expect(holds(mixed), "without the search it gets the letter of the deep one, chains or not");
    }
}

// One genome, and three letters of it far from one another that the machine misreads on one strand: the graph has two arms at each, as if a
// second genome ran along. Or a second genome that differs in the same three letters.
void misreadOnOneStrand() {
    using lostarms::Arms;
    using lostarms::Rates;
    using lostarms::Stretch;
    const auto second = [](std::vector<std::array<uint32_t, 4>> said, double letters) {        // chance of a second genome, among 200 stretches that have one
        std::vector<Stretch> all(201);
        for (size_t c = 0; c < all.size(); ++c) {
            all[c].letters = c ? 4000 : letters;
            const std::vector<std::array<uint32_t, 4>> clear(6, {8, 9, 3, 4});
            for (const auto& x : c ? clear : said) { Arms a; a.said[0][0] = x[0]; a.said[0][1] = x[1]; a.said[1][0] = x[2]; a.said[1][1] = x[3]; all[c].arms.push_back(a); }
        }
        Rates r;
        r.error = 0.003; r.strand = 5e-6; r.real = 4e-4; r.between = 1e-3; r.held = 0.3; r.letters = 1e7;
        lostarms::weigh(all, r);
        for (size_t c = 1; c < all.size(); ++c) expect(all[c].second > bar, "a genome seen on both strands is one");
        return all[0].second;
    };
    const double far = second({{9, 8, 5, 0}, {9, 8, 0, 4}, {8, 8, 3, 0}}, 200000), near = second({{9, 8, 5, 0}, {9, 8, 0, 4}, {8, 8, 3, 0}}, 900);
    const double both = second({{9, 8, 3, 2}, {9, 8, 1, 3}, {8, 8, 2, 1}}, 200000), silent = second({{9, 8, 0, 0}, {9, 8, 0, 0}}, 900), alone = second({{9, 8, 4, 0}}, 60000);
    std::printf("  a second genome? one strand each, far apart %.1e, close together %.4f; both strands, far apart %.4f; no read tells %.4f; one place %.4f\n", far, near, both, silent, alone);
    expect(far < 1 - bar, "three letters on one strand each and far apart: no second genome");
    expect(near > far, "close together two genomes would have them, too");
    expect(both > bar, "on both strands: a second genome, however rarely they differ");
    expect(silent > bar, "arms that no read tells about are left as they are");
    expect(alone < bar, "one place on one strand proves no genome");

    const std::string one = v3r::dna(90000, 11);
    const std::vector<size_t> spots{20000, 50000, 78000};
    std::string changed = one;
    for (size_t s : spots) changed[s] = other(changed[s]);
    for (const bool relative : {false, true}) {
        std::vector<wpr::Pair> p;
        if (relative) { sample(p, one, 20); sample(p, changed, 6); }
        else for (size_t s : spots) sample(p, one, 9, s, 1);
        const auto reads = v3r::store(p, relative ? "lost-arms-relative" : "lost-arms-strand");
        UnitigGraph g;
        g.setK(k);
        const auto add = [&](const std::string& s, double cov) { Unitig u; u.seq = s; u.coverage = cov; g.nodes.push_back(u); return static_cast<unsigned>(g.nodes.size() - 1); };
        size_t from = 0;
        unsigned last = 0;
        for (size_t i = 0; i <= spots.size(); ++i) {
            const size_t to = i < spots.size() ? spots[i] : one.size();
            const unsigned piece = add(one.substr(from, to - from), 13);
            if (i > 0) for (const unsigned arm : {last - 2, last - 1}) wpr::edge(g, arm, piece);
            if (i == spots.size()) break;
            wpr::edge(g, piece, add(one.substr(to - (k - 1), 2 * k - 1), 10));
            wpr::edge(g, piece, add(changed.substr(to - (k - 1), 2 * k - 1), 3));
            last = piece + 3;                                // the piece after the two arms
            from = to + 1;
        }
        const corewire::Stats st = corewire::run(g, reads, 2, true, false, true, nullptr, misread, true);
        size_t live = 0;
        bool whole = false;
        for (const Unitig& u : g.nodes) if (!u.deleted) { ++live; whole = whole || u.seq == one || reverseComplement(u.seq) == one; }
        std::printf("  %s: %zu chains of one genome, %zu arms taken away, %zu unitigs\n", relative ? "a relative that differs in three letters" : "one genome with three misread letters", st.oneGenome, st.misread, live);
        expect(g.validate().empty(), "the graph is whole");
        if (relative) expect(st.oneGenome == 0 && st.misread == 0 && live > 1, "the relative keeps its arms");
        else expect(whole && live == 1, "the genome is one piece with its own letters");
    }
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    foundAndPutBack();
    anchoredOnOneSide();
    nothingMadeUp();
    piecesWithALostLetter();
    misreadOnOneStrand();
    std::printf("lost arms: %d checks, %d failed\n", checks, failed);
    return failed ? 1 : 0;
}
