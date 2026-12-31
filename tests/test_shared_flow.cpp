// Shared pieces (src/meta/shared_flow.h): the decision on drawn counts for every shape of sharing, with the cases in which
// nothing may be said, and what is done to the graph. The bar is learned from drawn forks, as in the engine.
#include "test_env.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>

#include "shared_flow.h"
#include "steady_draws.h"

using namespace ts;
using sharedflow::Count;
using sharedflow::Noise;
using sharedflow::Piece;
using sharedflow::Pass;
using sharedflow::Verdict;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
std::mt19937 rng(41);
double count(double m) { return m > 0 ? draws::poisson_distribution<int>(m)(rng) : 0; }
double unit() { return static_cast<double>(rng() >> 5) / 134217728.0; }

const double kWord = 100;          // places of one word
const double kError = 0.002;
const double kShort = 270, kLong = 2500;   // places of a short arm (one changed letter between two strains) and of a long one

// The truth of a piece: the flow of every pass (templates per place; 0.33 is a hundredfold genome), and what the graph lost.
struct Truth {
    int R = 0, K = 0;
    std::vector<double> cell;               // R x K
    std::vector<int> back;                  // per exit: the entry that is the same unitig, or -1
    std::vector<double> lostIn, lostOut;    // per exit: flow that comes in by an arm the graph lost; per entry: that leaves by one
    std::vector<double> entryPlaces, exitPlaces;
    double bodyPlaces = 3000;
};
Truth truth(int R, int K, std::vector<double> cell) {
    Truth t;
    t.R = R; t.K = K;
    t.cell = std::move(cell);
    t.back.assign(static_cast<size_t>(K), -1);
    t.lostIn.assign(static_cast<size_t>(K), 0);
    t.lostOut.assign(static_cast<size_t>(R), 0);
    t.entryPlaces.assign(static_cast<size_t>(R), kLong);
    t.exitPlaces.assign(static_cast<size_t>(K), kLong);
    return t;
}
Piece drawn(const Truth& t) {
    Piece p;
    double all = 0, lostIn = 0, lostOut = 0;
    std::vector<double> row(static_cast<size_t>(t.R), 0), col(static_cast<size_t>(t.K), 0);
    for (int i = 0; i < t.R; ++i) for (int j = 0; j < t.K; ++j) {
        const double x = t.cell[static_cast<size_t>(i * t.K + j)];
        row[static_cast<size_t>(i)] += x; col[static_cast<size_t>(j)] += x; all += x;
    }
    for (int j = 0; j < t.K; ++j) { col[static_cast<size_t>(j)] += t.lostIn[static_cast<size_t>(j)]; lostIn += t.lostIn[static_cast<size_t>(j)]; }
    for (int i = 0; i < t.R; ++i) { row[static_cast<size_t>(i)] += t.lostOut[static_cast<size_t>(i)]; lostOut += t.lostOut[static_cast<size_t>(i)]; }
    all += lostIn + lostOut;
    p.body = {count(all * t.bodyPlaces), t.bodyPlaces};
    p.back = t.back;
    double in = 0, out = 0;
    for (int i = 0; i < t.R; ++i) {
        p.entry.push_back({count(row[static_cast<size_t>(i)] * t.entryPlaces[static_cast<size_t>(i)]), t.entryPlaces[static_cast<size_t>(i)]});
        p.entryTies.push_back(count(row[static_cast<size_t>(i)] * kWord));
        p.entryWords.push_back(t.entryPlaces[static_cast<size_t>(i)]);
        in += row[static_cast<size_t>(i)];
    }
    for (int j = 0; j < t.K; ++j) {
        const size_t q = static_cast<size_t>(j);
        p.exit.push_back(t.back[q] >= 0 ? p.entry[static_cast<size_t>(t.back[q])] : Count{count(col[q] * t.exitPlaces[q]), t.exitPlaces[q]});
        p.exitTies.push_back(count(col[q] * kWord));
        p.exitWords.push_back(t.exitPlaces[q]);
        out += col[q];
    }
    auto stray = [&](double hidden, double passing, int letters) {
        sharedflow::Stray s;
        s.blind = false;
        s.letters = letters;
        s.places = kWord;
        s.seen = letters ? count(kWord * (hidden + kError * letters / 3.0 * passing)) : 0;
        return s;
    };
    p.strayIn = stray(lostIn, all, std::max(0, 4 - t.R));
    p.strayOut = stray(lostOut, all, std::max(0, 4 - t.K));
    p.asideIn = stray(0, in, 3);
    p.asideOut = stray(0, out, 3);
    return p;
}

// The noise as the engine learns it: from forks, where the parent's flow is the sum of the arms.
Noise learned(int forks) {
    std::vector<double> misfits;
    for (int f = 0; f < forks; ++f) {
        const double deep = 0.02 + 0.4 * unit(), share = 0.1 + 0.8 * unit();
        Piece p;
        p.body = {count(deep * 1500), 1500};
        for (double x : {deep * share, deep * (1 - share)}) { p.exit.push_back({count(x * kShort), kShort}); }
        p.back = {-1, -1};
        p.strayOut.blind = false; p.strayOut.letters = 2; p.strayOut.places = kWord; p.strayOut.seen = count(kWord * kError * 2 / 3 * deep);
        p.asideOut.blind = false; p.asideOut.letters = 3; p.asideOut.places = kWord; p.asideOut.seen = count(kWord * kError * deep);
        misfits.push_back(sharedflow::misfit(p, kError));
    }
    return sharedflow::learn(misfits, kError, kWord);
}

// The passes a verdict hands on: none where one molecule may hold the piece several times in a row.
std::vector<Pass> handed(const Verdict& v) { return v.row > 0 ? std::vector<Pass>() : v.proven; }

struct Tally { int right = 0, wrong = 0, silent = 0, rings = 0, inRow = 0, unfit = 0; };
// `real(i, j)`: is this pass one of the truth?
template <class Real> Tally tally(const Truth& t, const Noise& n, int draws, Real&& real) {
    Tally s;
    for (int d = 0; d < draws; ++d) {
        const Piece p = drawn(t);
        const Verdict v = sharedflow::solve(p, n);
        const std::vector<Pass> a = handed(v);
        s.unfit += !v.fits;
        s.inRow += v.row > 0;
        if (a.empty()) ++s.silent;
        bool bad = false;
        for (const Pass& x : a) { bad = bad || !real(x.entry, x.exit); s.rings += p.back[static_cast<size_t>(x.exit)] == x.entry; }
        s.wrong += bad;
        s.right += !a.empty() && !bad;
    }
    return s;
}
void say(const char* what, const Tally& s, int draws) {
    std::printf("  %-58s of %d: right %d, wrong %d, silent %d (rings %d, in a row %d, no table %d)\n", what, draws, s.right, s.wrong, s.silent, s.rings, s.inRow, s.unfit);
}

const double x100 = 0.33, x65 = 0.217, x40 = 0.133, x25 = 0.083, x10 = 0.033, x5 = 0.0167;

void shapes(const Noise& n) {
    const int D = 300;
    // ---- a ring and a passing path: entries A (0) and C (1), exits C (0) and D (1); C leaves the piece and comes back
    auto ringPath = [&](double path, double ring, double both) {      // both: path molecules that hold the piece twice (A B C B D)
        Truth t = truth(2, 2, {both, path - both, ring - both, both});     // A>C, A>D, C>C, C>D
        t.back = {1, -1};
        t.entryPlaces = {kShort, kShort};
        t.exitPlaces = {kShort, kLong};
        return t;
    };
    {
        const Tally s = tally(ringPath(x65, x100, 0), n, D, [](int i, int j) { return (i == 0 && j == 1) || (i == 1 && j == 0); });
        say("ring 100x beside a path 65x", s, D);
        // three in a row and an owner of twelvefold depth whose arms left no read at the junction cannot be ruled out
        // at 100 to 1 here: the ring is closed in a few draws only, and then rightly. Linear in doubt.
        expect(s.wrong == 0, "ring deeper than the path: nothing wrong");
        // Where both are deep, an owner of twelvefold depth no longer explains the difference: the ring is closed.
        Truth deep = ringPath(10 * x65, 10 * x100, 0);
        deep.entryPlaces = {kLong, kLong};
        deep.exitPlaces = {kLong, kLong};
        const Tally f = tally(deep, n, D, [](int i, int j) { return (i == 0 && j == 1) || (i == 1 && j == 0); });
        say("ring 1000x beside a path 650x, long arms", f, D);
        expect(f.wrong == 0 && f.rings > D * 8 / 10, "a deep ring beside a deep path, not a whole number of times deeper: the ring is closed");
        // the path is not joined through the piece: that it passes once is not proven
        int joined = 0;
        for (int d = 0; d < 100; ++d) {
            const Piece p = drawn(ringPath(x65, x100, 0));
            for (const auto& x : sharedflow::solve(p, n).proven) joined += x.entry == 0 && x.exit == 1;
        }
        expect(joined == 0, "ring deeper than the path: the path through the piece is not called proven");
    }
    {
        const Tally s = tally(ringPath(x100, x25, 0), n, D, [](int i, int j) { return (i == 0 && j == 1) || (i == 1 && j == 0); });
        say("ring 25x beside a path 100x", s, D);
        expect(s.wrong == 0 && s.right > D * 9 / 10, "ring thinner than the path: the path is joined");
        expect(s.rings == 0, "ring thinner than the path: the ring is not called a ring (written linear)");
        const Piece p = drawn(ringPath(x100, x25, 0));
        const std::vector<Pass> a = handed(sharedflow::solve(p, n));
        expect(a.size() == 1 && a[0].entry == 0 && a[0].exit == 1, "ring thinner: the path is handed on, of the ring nothing is said");
    }
    {
        const Tally s = tally(ringPath(x65, x65, x65), n, D, [](int, int) { return false; });
        say("one molecule, twice in a row", s, D);
        expect(s.right + s.wrong <= D / 100 && s.inRow > D * 9 / 10, "twice in a row: silent");
    }
    {
        Truth t = ringPath(x65, 2 * x65, x65);
        const Tally s = tally(t, n, D, [](int, int) { return false; });
        say("one molecule, three times in a row", s, D);
        expect(s.right + s.wrong <= D / 100 && s.inRow > D * 9 / 10, "three times in a row: silent, though the lap is real");
    }
    {
        const Tally s = tally(ringPath(x5, 20 * x100, 0), n, D, [](int i, int j) { return i == 1 && j == 0; });
        say("ring 2000x beside a path 5x", s, D);
        expect(s.wrong == 0, "very deep ring: nothing wrong (a long row cannot be told from a ring: linear in doubt)");
    }
    {
        const Tally s = tally(ringPath(x65, x65, 0), n, D, [](int, int) { return false; });
        say("ring and path of one depth", s, D);
        expect(s.right + s.wrong <= D / 100, "ring and path of one depth: silent");
    }
    // ---- one molecule that holds the piece at two distant places; two molecules of one depth
    {
        const Tally s = tally(truth(2, 2, {x65, 0, 0, x65}), n, D, [](int i, int j) { return i == j; });
        say("two places, one depth", s, D);
        expect(s.right + s.wrong <= D / 100, "two places of one depth: silent");
        const Verdict w = sharedflow::solve(drawn(ringPath(x65, x65, 0)), n);
        expect(handed(w).empty(), "ring and path of one depth: no ring is closed");
    }
    // ---- two genomes of different depth
    {
        const Tally s = tally(truth(2, 2, {x100, 0, 0, x25}), n, D, [](int i, int j) { return i == j; });
        say("two genomes, 100x and 25x, long arms", s, D);
        expect(s.wrong == 0 && s.right > D * 9 / 10, "two genomes of different depth: the deep pass is proven");
        const Piece p = drawn(truth(2, 2, {x100, 0, 0, x25}));
        const Verdict v = sharedflow::solve(p, n);
        expect(v.proven.size() == 1 && v.proven[0].entry == 0 && v.proven[0].exit == 0, "only the deep pass: the thin one is not joined by what is left");
    }
    {
        Truth t = truth(2, 2, {x25, 0, 0, x10});
        t.entryPlaces = t.exitPlaces = {kShort, kShort};
        const Tally s = tally(t, n, D, [](int i, int j) { return i == j; });
        say("two strains, 25x and 10x, arms of one changed letter", s, D);
        expect(s.wrong == 0, "two thin strains: nothing wrong");
    }
    {
        // three genomes: the crossing table has the sums of the straight one. Nothing but the deep pass can be said.
        const Tally s = tally(truth(2, 2, {x100, x25, x25, 0}), n, D, [](int i, int j) { return !(i == 1 && j == 1); });
        say("three genomes whose sums look like two", s, D);
        expect(s.wrong == 0, "three genomes: the pass that does not exist is never proven");
    }
    // ---- two rings through one piece
    {
        Truth t = truth(2, 2, {x100, 0, 0, x40});
        t.back = {0, 1};
        t.entryPlaces = t.exitPlaces = {kShort, kShort};
        const Tally s = tally(t, n, D, [](int i, int j) { return i == j; });
        say("two rings, 100x and 40x", s, D);
        expect(s.wrong == 0 && s.rings > D * 8 / 10, "two rings of different depth: the deeper is closed");
        t.cell = {x65, 0, 0, x65};
        const Tally e = tally(t, n, D, [](int i, int j) { return i == j; });
        say("two rings of one depth", e, D);
        expect(e.right + e.wrong <= D / 100, "two rings of one depth: silent (one ring that holds the piece twice fits)");
    }
    // ---- three owners
    {
        const Tally s = tally(truth(3, 3, {x100, 0, 0, 0, x25, 0, 0, 0, x10}), n, D, [](int i, int j) { return i == j; });
        say("three owners, 100x, 25x, 10x", s, D);
        expect(s.wrong == 0 && s.right > D * 9 / 10, "three owners: the one deeper than the others together is proven");
        const Tally e = tally(truth(3, 3, {x40, 0, 0, 0, x40, 0, 0, 0, x40}), n, D, [](int i, int j) { return i == j; });
        say("three owners of one depth", e, D);
        expect(e.right + e.wrong <= D / 100, "three owners of one depth: silent");
    }
    // ---- a ring of several shared pieces: at each piece the ring is one pass among others
    {
        Truth t = truth(2, 2, {x100, 0, 0, x25});          // ring in by arm 0 and out by arm 0; a path by the other arms
        t.entryPlaces = {kShort, kLong};
        t.exitPlaces = {kShort, kLong};
        const Tally s = tally(t, n, D, [](int i, int j) { return i == j; });
        say("a ring of several pieces, at one of them", s, D);
        expect(s.wrong == 0 && s.right > D * 9 / 10, "ring of several pieces: its pass is proven at each");
    }
    // ---- an owner so thin that it hides in the depth of the others
    {
        const Tally s = tally(truth(2, 2, {20 * x100, 0, 0, x5}), n, D, [](int i, int j) { return i == j; });
        say("2000x and 5x", s, D);
        expect(s.wrong == 0 && s.right > D * 9 / 10, "a thin owner beside a very deep one: the deep pass is proven, the thin one keeps its arms");
    }
    // ---- arms lost to low depth
    {
        Truth t = truth(2, 2, {x100, 0, 0, 0});            // the second entry leaves by an arm the graph lost, the second exit comes from one
        t.lostOut = {0, x25};
        t.lostIn = {0, x25};
        const Tally s = tally(t, n, D, [](int i, int j) { return i == 0 && j == 0; });
        say("two owners whose arms the graph lost on one side each", s, D);
        expect(s.wrong == 0, "lost arms: what is left over is not joined");
        expect(s.unfit < D / 10, "lost arms: the strays explain the counts");
    }
    {
        Truth t = truth(2, 2, {x65, 0, 0, x65});
        t.lostIn = {x65, 0};                                // a third owner hides in exit 0
        const Tally s = tally(t, n, D, [](int i, int j) { return i == j; });
        say("a third owner whose entry the graph lost", s, D);
        expect(s.wrong == 0, "a hidden third owner: nothing wrong");
    }
    // ---- counts that no table explains
    {
        Truth t = truth(2, 2, {x65, 0, 0, x65});
        Piece p = drawn(t);
        p.body.seen *= 2;                                   // twice the flow of its arms, and nothing strays
        const Verdict v = sharedflow::solve(p, n);
        expect(v.decided && !v.fits && v.proven.empty(), "a piece deeper than its arms: no table fits, nothing is done");
    }
    // ---- an arm with another way: its count is a ceiling
    {
        Truth t = ringPath(x100, x25, 0);
        int wrong = 0, right = 0;
        for (int d = 0; d < 100; ++d) {
            Piece p = drawn(t);
            p.entry[0].seen += count(x100 * kShort);        // arm A also leads elsewhere
            p.entryOpen = {1, 0};
            p.asideIn.blind = true;
            const Verdict v = sharedflow::solve(p, n);
            for (const auto& x : v.proven) (x.entry == 0 && x.exit == 1 ? right : wrong) += 1;
        }
        std::printf("  %-58s of 100: right %d, wrong %d\n", "an entry with another way", right, wrong);
        expect(wrong == 0, "an arm with another way: nothing wrong");
    }
    // ---- no forks, no decision
    {
        const Piece p = drawn(truth(2, 2, {x100, 0, 0, x25}));
        expect(!sharedflow::solve(p, Noise()).decided, "noise not learned: nothing is decided");
        expect(!sharedflow::solve(p, sharedflow::learn(std::vector<double>(29, 0.4), kError, kWord)).decided, "29 forks: nothing is decided");
        Piece q = p;
        q.body = {};
        expect(!sharedflow::solve(q, n).decided, "a piece without counts: nothing is decided");
    }
}

// ---- the graph
std::string letters(size_t n) { std::string s; for (size_t i = 0; i < n; ++i) s += "ACGT"[rng() & 3]; return s; }
uint32_t add(UnitigGraph& g, const std::string& s, double depth) {
    Unitig u;
    u.seq = s;
    u.coverage = depth;
    g.nodes.push_back(u);
    return static_cast<uint32_t>(g.nodes.size() - 1);
}
void tie(UnitigGraph& g, uint32_t a, int ea, uint32_t b, int eb) {
    g.nodes[a].ends[ea].push_back(Link{b, static_cast<uint8_t>(eb)});
    g.nodes[b].ends[eb].push_back(Link{a, static_cast<uint8_t>(ea)});
}

// The whole step with reads: twenty pieces with two owners each, 31 of the 80 arms longer than the others. Three of the long ones have a stretch in common,
// far behind the junction: they are long enough for the longest window and do not fill it with words of their own. A shorter window has to do.
void windows(bool common) {
    const int k = 21;
    const size_t ov = static_cast<size_t>(k - 1);
    UnitigGraph g;
    g.setK(k);
    const std::string same = letters(40);
    std::vector<std::pair<std::string, double>> molecules;
    size_t arms = 0;
    auto arm = [&] {                                             // read away from the junction
        std::string s = letters(arms < 31 ? 1200 : 640);
        if (common && arms < 3) s.replace(800, same.size(), same);
        ++arms;
        return s;
    };
    for (int i = 0; i < 20; ++i) {
        std::string body = letters(300);
        const std::string head = body.substr(0, ov), tail = body.substr(body.size() - ov);
        const uint32_t b = add(g, body, 80);
        for (int o = 0; o < 2; ++o) {                            // the first letters behind the piece differ, as they do in a graph
            std::string in = reverseComplement(arm()), out = arm();
            in.back() = "AC"[o];
            out.front() = "GT"[o];
            const double depth = o ? 20 : 60;
            tie(g, b, 0, add(g, in + head, depth), 1);
            tie(g, b, 1, add(g, tail + out, depth), 0);
            molecules.push_back({in + body + out, depth});
        }
    }
    expect(g.validate().empty(), "windows: the graph holds");
    testenv::Scratch name("shared_flow");
    const int fd = mkstemp(name);
    expect(fd >= 0, "windows: a file for the reads");
    if (fd < 0) return;
    {
        std::ofstream f(name);
        size_t id = 0;
        for (const auto& m : molecules) {
            const size_t starts = m.first.size() - 100 + 1;
            const int reads = static_cast<int>(m.second * static_cast<double>(m.first.size()) / 100);
            for (int r = 0; r < reads; ++r) {
                const std::string s = m.first.substr(static_cast<size_t>(unit() * static_cast<double>(starts)), 100);
                f << "@r" << id++ << "\n" << ((rng() & 1) ? reverseComplement(s) : s) << "\n+\n" << std::string(100, 'I') << "\n";
            }
        }
    }
    SequenceStore reads;
    Library lib;
    lib.r1 = name;
    std::string error;
    const bool loaded = reads.load({lib}, 1, error);
    expect(loaded, "windows: the reads are read, " + error);
    if (loaded) {
        const sharedflow::Result r = sharedflow::run(g, reads, 2, nullptr);
        const sharedflow::Stats& st = r.stats;
        std::printf("  the whole step, %s: window %d, %zu passes for 20 pieces\n", common ? "three long arms with a stretch in common" : "every arm its own", st.window, st.passes);
        expect(st.window == (common ? 512 : 1024), "windows: the longest one that enough ends fill");
        expect(st.passes == 20 && st.alone == 20 && r.passes.size() == 20, "windows: the deep owner of every piece is proven, the other one is not said to be what is left");
        size_t held = 0;
        for (const sharedflow::Witness& w : r.passes) {           // arm + piece + arm is a stretch of one molecule
            const Unitig &a = g.nodes[w.from], &m = g.nodes[w.piece], &b = g.nodes[w.to];
            const std::string in = w.fromEnd == 1 ? a.seq : reverseComplement(a.seq), out = w.toEnd == 0 ? b.seq : reverseComplement(b.seq);
            const bool ahead = in.substr(in.size() - ov) == m.seq.substr(0, ov);
            const std::string text = in + (ahead ? m.seq : reverseComplement(m.seq)).substr(ov) + out.substr(ov), back = reverseComplement(text);
            for (const auto& x : molecules) held += x.first == text || x.first == back;
            expect(w.logOdds >= std::log(100.0) && w.flow > 0.5 && !w.ring, "windows: a witness carries its odds");
        }
        expect(held == 20, "windows: the text of every pass is one molecule");
    }
    std::remove(name);
}

}  // namespace

int main() {
    const Noise n = learned(2000);
    std::printf("learned from 2000 drawn forks: wide %.3f, bar %.2f\n", n.wide, n.bar);
    expect(n.wide < 1.3 && n.bar >= 2 * std::log(100.0) - 1e-9 && n.bar < 14, "drawn forks: Poisson counts, and the bar is near 100 to 1");
    shapes(n);
    windows(false);
    windows(true);
    // ---- the bar of a sample: many questions, and some pass 100 to 1 by chance
    {
        const double one = n.bar;
        expect(sharedflow::sampleBar({}, 10000, n) == one, "no proofs: the bar of one question");
        expect(sharedflow::sampleBar({one + 3}, 8, n) == one, "one proof among eight cells: it holds");
        expect(sharedflow::sampleBar({one + 3}, 10000, n) > one + 3, "one weak proof among ten thousand cells: it is a stray");
        std::vector<double> many;
        for (int i = 0; i < 400; ++i) many.push_back(30 + i);
        for (int i = 0; i < 12; ++i) many.push_back(one + 0.2 * i);          // what ten thousand empty cells throw up
        const double bar = sharedflow::sampleBar(many, 10000, n);
        expect(bar > one + 2.2 && bar <= 30, "strong proofs hold, the strays below them do not");
        expect(sharedflow::sampleBar(many, 10000, Noise()) > 1e300, "noise not learned: nothing holds");
    }
    std::printf("%d checks, %d failed\n", checks, failed);
    return failed ? 1 : 0;
}
