// The depth of one molecule along a way (src/meta/depth_floor.h, floor_depths.cpp, floor_stage.h): counted out on small graphs, on drawn depths where the answer is
// known, and on drawn strains with reads, up to the letters of the joined contigs.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "depth_floor.h"
#include "floor_stage.h"
#include "hole_law.h"
#include "mosaic.h"
#include "record_book.h"
#include "steady_draws.h"

using namespace ts;
using depthfloor::Piece;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
size_t below(std::mt19937& g, size_t n) { return static_cast<size_t>(draws::below(g, n)); }

// Genomes as walks over a few pieces; every depth is a number of passes. Least number of passes that go the whole way, over all ways to pair what comes into
// a piece with what leaves it: each piece of the way is counted out by itself, one pairing after the other.
struct Small {
    std::map<std::pair<Piece, Piece>, int> flow;
    std::vector<int> depth;
    depthfloor::Graph g;
    explicit Small(std::mt19937& r) : depth(4 + below(r, 5), 0) {
        const size_t n = depth.size();
        std::map<Piece, std::vector<Piece>> next;
        for (Piece u = 0; u < n; ++u) for (int i = 0, m = 1 + static_cast<int>(below(r, 2)); i < m; ++i) next[2 * u].push_back(static_cast<Piece>(2 * below(r, n)));
        for (int genome = 0, all = 2 + static_cast<int>(below(r, 3)); genome < all; ++genome) {
            const int deep = 1 + static_cast<int>(below(r, 3));     // a circle, so that every pass comes in and goes on
            std::vector<Piece> round{static_cast<Piece>(2 * below(r, n))};
            while (round.size() < 14 && (round.size() == 1 || round.back() != round.front())) round.push_back(next[round.back()][below(r, next[round.back()].size())]);
            if (round.back() != round.front()) continue;
            for (size_t i = 0; i + 1 < round.size(); ++i) { flow[{round[i], round[i + 1]}] += deep; depth[round[i] >> 1] += deep; }
        }
        std::vector<std::pair<Piece, Piece>> links;
        for (const auto& f : flow) links.push_back(f.first);
        g.letters.assign(n, 1000);
        g.shared = 98;
        depthfloor::linkUp(g, links);
        g.one.assign(n, 1);
        for (const int d : depth) for (int e = 0; e < 2; ++e) g.depth.push_back({static_cast<double>(d), 1e12});
        for (const auto& f : flow) g.across[g.step(f.first.first, f.first.second)->link] = {static_cast<double>(f.second), 1e12};
    }
    // Of `came` passes through x, those that go on into y in the worst pairing. Passes 0 .. depth - 1 of x; the first `came` are ours, the first `on` places lead into y.
    int worst(int came, int all, int on) const {
        std::vector<int> to(static_cast<size_t>(all));
        for (int i = 0; i < all; ++i) to[static_cast<size_t>(i)] = i;
        int least = came;
        do { int n = 0; for (int i = 0; i < came; ++i) n += to[static_cast<size_t>(i)] < on; least = std::min(least, n); } while (least > 0 && std::next_permutation(to.begin(), to.end()));
        return least;
    }
};

void countedOut() {
    std::mt19937 r(11);
    depthfloor::Noise n;
    n.odd = 1e-12;
    int ways = 0, above = 0, wrong = 0, other = 0;
    for (int round = 0; round < 6000; ++round) {
        const Small s(r);
        std::vector<Piece> way{static_cast<Piece>(2 * below(r, s.depth.size()))};
        for (int i = 0, steps = 1 + static_cast<int>(below(r, 4)); i < steps && s.g.ways(way.back()); ++i) way.push_back((s.g.begin(way.back()) + below(r, s.g.ways(way.back())))->to);
        if (way.size() < 2 || std::any_of(way.begin(), way.end(), [&](Piece p) { return s.depth[p >> 1] > 7 || s.depth[p >> 1] == 0; })) continue;
        int run = s.depth[way[0] >> 1];
        for (size_t i = 0; i + 1 < way.size() && run > 0; ++i) run = s.worst(run, s.depth[way[i] >> 1], s.flow.at({way[i], way[i + 1]}));
        const depthfloor::Floor f = depthfloor::floorOf(s.g, n, way);
        ++ways;
        above += f.at > 0.5;
        wrong += f.at > 0.5 && run == 0;
        other += std::fabs(std::max(0.0, f.at) - run) > 0.01;
    }
    std::printf("  counted out: %d ways, %d with a floor\n", ways, above);
    expect(ways > 700 && above > 150, "enough ways are counted out");
    expect(wrong == 0, "a floor above 0: a molecule runs through in every pairing (" + std::to_string(wrong) + " not)");
    expect(other == 0, "the floor is the least number of any pairing (" + std::to_string(other) + " are not)");
}

// Two pieces side by side that both fork: three strains a1 S b1, a2 S b2, a3 S b3, depths as given; `lost`: this arm is missing from the graph.
depthfloor::Graph crossing(const std::vector<double>& in, const std::vector<double>& out, double middle, int lostIn = -1, int lostOut = -1, double words = 3000) {
    depthfloor::Graph g;
    const size_t n = in.size();
    std::vector<std::pair<Piece, Piece>> links;
    for (size_t i = 0; i < n; ++i) {
        if (static_cast<int>(i) != lostIn) links.push_back({static_cast<Piece>(2 * (1 + i)), 0});
        if (static_cast<int>(i) != lostOut) links.push_back({0, static_cast<Piece>(2 * (1 + n + i))});
    }
    g.letters.assign(1 + 2 * n, 1000);
    g.shared = 98;
    depthfloor::linkUp(g, links);
    g.one.assign(1 + 2 * n, 1);
    std::vector<double> d{middle};
    d.insert(d.end(), in.begin(), in.end());
    d.insert(d.end(), out.begin(), out.end());
    for (const double x : d) for (int e = 0; e < 2; ++e) g.depth.push_back({x, words});
    return g;
}

void lostArms() {
    depthfloor::Noise n;
    n.forks = 100;
    n.odd = 0.03;
    const std::vector<Piece> way{2, 0, 2 * 4};
    const auto whole = depthfloor::floorOf(crossing({40, 12, 8}, {40, 12, 8}, 60), n, way);
    expect(std::fabs(whole.at - 20) < 0.1 && whole.wrong < 1e-3, "40 beside 12 and 8: a floor of 20");
    // 14 beside 12 and 8, and the 12 is lost behind the piece: what leaves seems to be 8 only, and the reading from there says 6.
    const auto out = depthfloor::floorOf(crossing({14, 12, 8}, {14, 12, 8}, 34, -1, 1), n, way);
    expect(out.leaving > 5 && out.wrong > 0.4, "an arm lost behind the piece makes the floor smaller, not larger");
    const auto in = depthfloor::floorOf(crossing({14, 12, 8}, {14, 12, 8}, 34, 1, -1), n, way);
    expect(in.joining > 5 && in.wrong > 0.4, "the same before it");
    // On both sides: the two readings agree on 6, and only the piece itself is deeper than its arms.
    const auto both = depthfloor::floorOf(crossing({14, 12, 8}, {14, 12, 8}, 34, 1, 1), n, way);
    expect(both.leaving > 5 && both.joining > 5 && both.wrong > 0.4, "lost on both sides: the depth of the piece itself says so");
    // Nothing leaves and nothing joins: no number is asked.
    depthfloor::Graph g = crossing({1.2}, {1.1}, 1.3, -1, -1, 5);
    expect(depthfloor::floorOf(g, n, {2, 0, 4}).wrong < 0.01, "a way without a fork is sure at any depth");
}

// Depths drawn with a known scatter at many forks: is it learned, and is the promised chance the one that comes true?
void learned() {
    std::mt19937 r(5);
    depthfloor::Graph g;
    g.shared = 98;
    std::vector<std::pair<Piece, Piece>> links;
    std::vector<double> truth;
    const auto piece = [&](double d) { truth.push_back(d); g.letters.push_back(1000); return static_cast<Piece>(2 * (truth.size() - 1)); };
    struct Core { Piece in[3], out[3]; int n; bool pass[3][3]; };
    std::vector<Core> cores;
    const double depths[] = {8, 12, 20, 35, 60};
    for (int i = 0; i < 3000; ++i) {
        Core c{};
        c.n = 2 + static_cast<int>(below(r, 2));
        double own[3], all = 0;
        for (int s = 0; s < c.n; ++s) all += own[s] = below(r, 3) ? depths[below(r, 5)] * (0.5 + draws::canonical(r)) : s ? own[0] : 10;       // every third has a sister of its own depth
        const Piece x = piece(all);
        const bool turned = below(r, 2);
        for (int s = 0; s < c.n; ++s) { c.in[s] = piece(own[s]); c.out[s] = piece(own[turned ? static_cast<size_t>((s + 1) % c.n) : static_cast<size_t>(s)]); }
        for (int a = 0; a < c.n; ++a) for (int b = 0; b < c.n; ++b) c.pass[a][b] = b == (turned ? (a + c.n - 1) % c.n : a);
        for (int s = 0; s < c.n; ++s) { links.push_back({c.in[s], x}); links.push_back({x, c.out[s]}); }
        cores.push_back(c);
    }
    depthfloor::linkUp(g, links);
    g.one.assign(truth.size(), 1);
    depthfloor::Noise real;
    real.scale = 1.4;
    real.uneven = 0.0025;
    draws::normal_distribution<double> bell(0, 1);
    for (const double d : truth) {
        depthfloor::Depth m{d, 900};
        m.at = std::max(0.0, d + bell(r) * std::sqrt(depthfloor::variance(g, m, real)));
        g.depth.push_back(m);
        g.depth.push_back(m);
    }
    const depthfloor::Noise n = depthfloor::learn(g, 2);
    expect(n.forks == 6000 && n.scale > 0.9 && n.scale < 2.2 && n.uneven > 0.0008 && n.uneven < 0.006, "the scatter is learned: scale " + std::to_string(n.scale) + ", unevenness " + std::to_string(n.uneven));
    expect(n.odd < 0.02, "every fork adds up: " + std::to_string(n.odd));
    std::vector<depthfloor::Floor> floors;
    std::vector<bool> passes;
    std::vector<double> z;
    for (const Core& c : cores) for (int a = 0; a < c.n; ++a) for (int b = 0; b < c.n; ++b) {
        floors.push_back(depthfloor::floorOf(g, n, {c.in[a], static_cast<Piece>(2 * (c.in[a] / 2 - (a ? 2 * static_cast<Piece>(a) : 0) - 1)), c.out[b]}));
        passes.push_back(c.pass[a][b]);
        if (!floors.back().cases.empty()) z.push_back(floors.back().at / floors.back().sigma);
    }
    const depthfloor::Odds odds = depthfloor::learnOdds(z);
    int sure = 0, no = 0, bare = 0, bareNo = 0;
    for (size_t i = 0; i < floors.size(); ++i) {
        if (depthfloor::wrongOf(floors[i], odds) <= 0.02) { ++sure; no += !passes[i]; }
        if (floors[i].wrong <= 0.02) { ++bare; bareNo += !passes[i]; }
    }
    std::printf("  crossings: %d ways sure at 1 in 50, %d of them false; by the tail alone %d, %d false; %.3f of the floors hold nothing\n", sure, no, bare, bareNo, odds.none);
    expect(sure > 500 && no * 100 <= sure, "of 100 that are sure at 1 in 50 not even one is false");
    expect(bareNo > 2 * no, "without the sample's own odds more are");
}

// Two strains come into a middle contig M and leave it by two arms. Each of them goes on into M, and each arm behind M comes from it, so every join is right by
// itself. Together they are a chimera, unless one molecule runs through both: 30 beside 20 has a floor of 10 from arm to arm, 25 beside 25 has none.
void chains() {
    std::mt19937 r(9);
    depthfloor::Graph g;
    g.shared = 98;
    std::vector<std::pair<Piece, Piece>> links;
    std::vector<double> truth;
    const auto piece = [&](double d) { truth.push_back(d); g.letters.push_back(1000); return static_cast<Piece>(2 * (truth.size() - 1)); };
    for (int i = 0; i < 80; ++i) {
        const double a = i % 2 ? 25 : 30, b = 50 - a;
        const Piece m = piece(50), k = piece(50), la = piece(a), lb = piece(b), ra = piece(a), rb = piece(b);
        links.push_back({m, k});
        for (const Piece l : {la, lb}) links.push_back({l, m});
        for (const Piece x : {ra, rb}) links.push_back({k, x});
    }
    depthfloor::linkUp(g, links);
    g.one.assign(truth.size(), 1);
    draws::normal_distribution<double> bell(0, 1);
    for (const double d : truth) { const double at = d + 0.7 * bell(r); g.depth.push_back({at, 3000}); g.depth.push_back({at, 3000}); }
    const depthfloor::Noise n = depthfloor::learn(g, 1);
    std::vector<depthfloor::Walk> contigs;
    for (Piece u = 0; u < truth.size(); u += 6) { contigs.push_back({{2 * u, 2 * u + 2}, 1902}); for (Piece x = 2; x < 6; ++x) contigs.push_back({{2 * (u + x)}, 1000}); }
    int through[2] = {0, 0}, chimeras = 0;
    for (const int back : {1, 0}) {
        depthfloor::Settings s;
        s.back = back;
        depthfloor::Stats st;
        const std::vector<depthfloor::Join> made = depthfloor::joins(g, n, contigs, s, 2, st);
        std::map<uint32_t, std::vector<uint32_t>> at;        // of M: which of its arms were joined
        for (const depthfloor::Join& j : made) { const uint32_t m = j.a % 5 == 0 ? j.a : j.b, arm = j.a % 5 == 0 ? j.b : j.a; at[m].push_back(arm % 5); }
        int whole[2] = {0, 0}, wrong = 0;
        for (const auto& m : at) {
            if (m.second.size() < 2) continue;
            ++whole[(m.first / 5) % 2];
            wrong += (m.second[0] % 2) != (m.second[1] % 2); // arms 1, 3: the first strain; 2, 4: the second
        }
        if (back) { through[0] = whole[0]; through[1] = whole[1]; expect(wrong == 0, "no chimera through a middle contig"); }
        else chimeras = whole[1];
    }
    std::printf("  middle contigs with a join on both sides: %d of 40 at 30 beside 20, %d at 25 beside 25; %d of those without the floor over the whole chain\n", through[0], through[1], chimeras);
    expect(through[0] >= 35 && through[1] == 0, "through a middle contig only where the floor holds from arm to arm");
    expect(chimeras >= 30, "the drawn case is one in which every join is sure by itself");
}

// ---- strains with letters and reads ----
std::string letters(std::mt19937& g, size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[g() & 3]; return s; }

// A contig runs from an arm of 20 over a shared piece into another arm of 20. In one sample all of its strains go on, in the other one half of them leave it there
// and as many others come in: nothing but the pairs tells the two apart. Behind the next shared piece the deeper arm looks 10 deep in both.
void lossInside() {
    for (const double own : {20.0, 10.0}) {
        std::mt19937 r(31);
        depthfloor::Graph g;
        g.shared = 98;
        std::vector<std::pair<Piece, Piece>> links;
        std::vector<double> truth;
        const auto piece = [&](double d) { truth.push_back(d); g.letters.push_back(1000); return static_cast<Piece>(2 * (truth.size() - 1)); };
        for (int i = 0; i < 80; ++i) {
            const Piece a = piece(20), b = piece(20), x = piece(40), c = piece(20), d = piece(20), y = piece(24), e = piece(4), f = piece(14), h = piece(10);
            for (const auto& l : std::vector<std::pair<Piece, Piece>>{{a, x}, {b, x}, {x, c}, {x, d}, {c, y}, {e, y}, {y, f}, {y, h}}) links.push_back(l);
        }
        depthfloor::linkUp(g, links);
        g.one.assign(truth.size(), 1);
        draws::normal_distribution<double> bell(0, 1);
        for (const double d : truth) { const double at = d + 0.5 * bell(r); g.depth.push_back({at, 3000}); g.depth.push_back({at, 3000}); }
        const depthfloor::Noise n = depthfloor::learn(g, 1);
        std::vector<depthfloor::Walk> contigs;
        for (Piece u = 0; u < truth.size(); u += 9) {
            contigs.push_back({{2 * u, 2 * u + 4, 2 * u + 6}, 2804});
            for (const Piece v : {1, 4, 6, 7, 8}) contigs.push_back({{2 * (u + v)}, 1000});
        }
        std::vector<depthfloor::Place> places{{0, 6, 902, 1, 1}};                    // asked for already
        const std::vector<depthfloor::Inside> inside = depthfloor::insideForks(g, contigs, places);
        expect(inside.size() == 80 && places.size() == 161 && inside[3].ways == 2 && places[inside[3].first].a == 54 && places[inside[3].first].b == 60 && places[inside[3].first].gap == 1804,
               "a fork inside a contig is asked for from every arm before it, ours first");
        std::vector<depthfloor::Shown> shown(places.size());
        for (size_t i = 0; i < inside.size(); ++i) {
            shown[inside[i].first] = {static_cast<size_t>(own / 2) + i % 5 - 2, 0.5};
            if (own < 20) shown[inside[i].first + 1] = {static_cast<size_t>((20 - own) / 2) + i % 3 - 1, 0.5};
        }
        const depthfloor::Share share = depthfloor::learnShare(g, n, inside, shown);
        size_t made[2] = {};
        for (int with = 0; with < 2; ++with) {
            depthfloor::Settings set;
            if (with) set.share = share.at;
            depthfloor::Stats st;
            for (const depthfloor::Join& j : depthfloor::joins(g, n, contigs, set, 2, st)) made[with] += std::min(j.a, j.b) % 6 == 0 && std::max(j.a, j.b) % 6 == 4 && j.a / 6 == j.b / 6;
        }
        std::printf("  strains that go on at a fork inside a contig: %.0f of 20, learned %.3f from %zu forks; joins behind it: %zu of 80 as if all went on, %zu with what is learned\n", own, share.at, share.forks, made[0], made[1]);
        expect(share.forks == 80 && std::fabs(share.at - own / 20) < 0.06, "the pairs tell how much of a contig goes on at its forks");
        expect(made[0] >= 70 && (own < 20 ? made[1] == 0 : made[1] >= 60), "a contig that has lost its strains is not joined by the depth of others");
        expect(depthfloor::learnShare(g, n, {inside.begin(), inside.begin() + 20}, shown).at == 0, "with few forks all that can be strangers are");
    }
}

struct Drawn {                                                // a graph, its genomes, and their reads
    static constexpr int k = 99;
    std::mt19937 r{23};
    UnitigGraph g;
    std::vector<std::string> genomes, reads;
    std::string dir;
    explicit Drawn(const std::string& name) : dir((std::filesystem::temp_directory_path() / name).string()) { g.setK(k); std::filesystem::create_directories(dir); }
    ~Drawn() { std::error_code ignored; std::filesystem::remove_all(dir, ignored); }
    Drawn(const Drawn&) = delete;
    Drawn& operator=(const Drawn&) = delete;
    std::string file(int mate) const { return dir + "/reads_" + std::to_string(mate + 1) + ".fq"; }
    std::vector<certainty::Library> library() const { return {{file(0), file(1), false}}; }
    uint32_t node(const std::string& s) { g.nodes.emplace_back(); g.nodes.back().seq = s; g.nodes.back().coverage = 1; return static_cast<uint32_t>(g.nodes.size() - 1); }
    void link(uint32_t a, uint32_t b) { g.nodes[a].ends[1].push_back({b, 0}); g.nodes[b].ends[0].push_back({a, 1}); }
    static char other(char c, int by) { return "ACGT"[(std::string("ACGT").find(c) + static_cast<size_t>(by)) % 4]; }
    void sequence(const std::string& genome, double depth) {  // its ends are thinner than the rest, so it goes on behind them
        const std::string t = letters(r, 500) + genome + letters(r, 500);
        draws::normal_distribution<double> wide(320, 40);
        for (size_t i = 0; i < static_cast<size_t>(depth * static_cast<double>(t.size()) / 300); ++i) {
            const size_t l = std::min(t.size(), static_cast<size_t>(std::max(160.0, wide(r))));
            std::string f = t.substr(below(r, t.size() - l + 1), l);
            if (r() & 1) f = reverseComplement(f);
            reads.push_back(f.substr(0, 150));
            reads.push_back(reverseComplement(f).substr(0, 150));
        }
    }
    // Places to learn the chance of a lost branch from: two strains over a piece that pairs reach across, their floor too thin for a join. With `lost` two strains
    // more run through it, the first without its arm behind it in the graph, the second without the one before: the floor shows a way from arm to arm that is none.
    std::vector<std::string> lessons, taught;                 // the arms: contigs; the genome that a join there writes
    bool isLesson(const std::string& t) const { const std::string u = reverseComplement(t); return std::any_of(taught.begin(), taught.end(), [&](const std::string& x) { return x == t || x == u; }); }
    std::vector<std::pair<uint32_t, uint32_t>> truth, lie;    // nodes
    void lesson(bool lost) {
        const std::string shared = letters(r, 160);
        const uint32_t x = node(shared);
        const double deep[3] = {lost ? 14.0 : 17.0, 9, 14};
        std::string in[3], out[3];
        for (int s = 0; s < 3; ++s) { in[s] = letters(r, 400); out[s] = letters(r, 400); }
        for (int s = 1; s < 3; ++s) { in[s].back() = other(in[0].back(), s); out[s].front() = other(out[0].front(), s); }
        uint32_t before[3] = {}, behind[3] = {};
        for (int s = 0; s < (lost ? 3 : 2); ++s) {
            sequence(in[s] + shared + out[s], deep[s]);
            if (s < 2) { lessons.push_back(in[s] + shared.substr(0, k - 1)); before[s] = node(lessons.back()); link(before[s], x); }
            if (s != 0 || !lost) { lessons.push_back(shared.substr(shared.size() - (k - 1)) + out[s]); behind[s] = node(lessons.back()); link(x, behind[s]); }
        }
        (lost ? lie : truth).push_back({before[0], behind[lost ? 2 : 0]});
        if (!lost) taught.push_back(in[0] + shared + out[0]);
        if (truth.size() % 8 == 1 && !lost) { const std::string t = letters(r, 3000); node(t); sequence(t, 20); }      // the length of the molecules is seen on long pieces
    }
    void write() const {
        for (int mate = 0; mate < 2; ++mate) {
            std::ofstream f(file(mate));
            for (size_t i = static_cast<size_t>(mate); i < reads.size(); i += 2) f << "@r" << i / 2 << "\n" << reads[i] << "\n+\n" << std::string(reads[i].size(), 'I') << "\n";
        }
    }
};

struct Strains : Drawn {
    std::vector<std::string> arms;                            // the contigs
    std::vector<std::vector<int>> of;                         // core -> strain -> contig number of the arm before; + 1 the one behind
    Strains() : Drawn("tesseract_depth_floor") {
        // Three strains that share 700 letters, longer than any pair; one of them is deeper than the two others together in every second core.
        for (int c = 0; c < 60; ++c) {
            const std::string shared = letters(r, 700);
            const double deep[2][3] = {{44, 12, 9}, {16, 16, 16}};
            std::string body[2][3];
            for (auto& side : body) for (std::string& s : side) s = letters(r, 900);
            for (int s = 1; s < 3; ++s) { body[0][s].back() = other(body[0][0].back(), s); body[1][s].front() = other(body[1][0].front(), s); }
            const uint32_t x = node(shared);
            of.emplace_back();
            for (int s = 0; s < 3; ++s) {
                const std::string a = body[0][s] + shared.substr(0, k - 1), b = shared.substr(shared.size() - (k - 1)) + body[1][s];
                link(node(a), x);
                link(x, node(b));
                of.back().push_back(static_cast<int>(arms.size()));
                arms.push_back(a);
                arms.push_back(b);
                genomes.push_back(body[0][s] + shared + body[1][s]);
                sequence(genomes.back(), deep[c % 2][s]);
            }
        }
        for (int i = 0; i < 80; ++i) lesson(false);
        write();
    }
};

void strains() {
    Strains s;
    // The depths from the reads: an arm has those of its strain, the piece those of all three.
    depthfloor::Graph f = depthfloor::fromUnitigs(s.g);
    const depthfloor::Counted c = depthfloor::count(f, s.g, [&](const std::function<void(const std::string&, int)>& take) { for (const std::string& x : s.reads) take(x, 0); return true; }, 52, 1);
    double shared = 0, arms = 0;
    for (size_t i = 0; i < s.of.size(); i += 2) { shared += f.depth[2 * 7 * i].at / 65; for (int a = 1; a < 3; ++a) arms += f.depth[2 * (7 * i + static_cast<size_t>(a)) + (a == 1)].at / 44; }
    expect(std::fabs(c.run - 52) < 0.01 && c.blind == 0, "a read of 150 letters holds 52 words of 99");
    expect(std::fabs(shared / 30 / (52.0 / 150) - 1) < 0.12 && std::fabs(arms / 60 / (52.0 / 150) - 1) < 0.12, "depths are reads at a word: " + std::to_string(shared / 30) + " " + std::to_string(arms / 60));

    // Contigs are laid on the graph by the words at the ends of its pieces, also with a letter changed and on the other strand.
    std::string whole = s.genomes[0], changed = whole;
    changed[950 + 40] = changed[990] == 'A' ? 'C' : 'A';
    const std::vector<depthfloor::Laid> laid = depthfloor::lay(s.g, {whole.substr(100), reverseComplement(whole), changed}, 2);
    const std::vector<Piece> want{2, 0, 4}, back{5, 1, 3};
    expect(laid[0].walk.pieces == want && laid[0].starts == std::vector<long>({-100, 800, 1402}), "a contig that begins inside a piece");
    expect(laid[1].walk.pieces == back, "and one on the other strand");
    expect(laid[2].walk.pieces.size() >= 2 && laid[2].walk.pieces.back() == 4, "a changed letter does not end the walk");

    // The records: every second contig stands on its other strand, some lost letters at their end, some have a changed one there.
    std::vector<std::string> contigs = s.arms;
    for (size_t i = 0; i < contigs.size(); ++i) {
        if (i % 7 == 3) contigs[i] = i % 2 ? contigs[i].substr(12) : contigs[i].substr(0, contigs[i].size() - 12);
        if (i % 5 == 2) { char& x = i % 2 ? contigs[i][200] : contigs[i][contigs[i].size() - 200]; x = x == 'A' ? 'C' : 'A'; }
        if (i % 4 >= 2) contigs[i] = reverseComplement(contigs[i]);
    }
    for (const std::string& t : s.lessons) contigs.push_back(t);
    const std::vector<certainty::Library> lib = s.library();
    book::Book b(contigs);
    b.rec.graph = &s.g;
    oneplace::Applied rows;
    const std::vector<std::string> before = b.texts();
    const depthfloor::Floored log = depthfloor::run(b.rec, rows, lib, {}, 2, 1, 50, 150, 500);
    expect(!log.wrote() && b.texts() == before && rows.editRows.empty(), "mode 1 writes nothing");
    const depthfloor::Floored done = depthfloor::run(b.rec, rows, lib, {}, 2, 2, 50, 150, 500);
    std::string why;
    expect(b.sound(&why), "the tables of the records speak of the same letters " + why);
    size_t joined = 0, right = 0, even = 0, learned = 0;
    for (const EmitPiece& p : b.pieces) {
        learned += !p.drop && s.isLesson(p.seq);
        if (p.drop || p.seq.size() < 2000) continue;
        ++joined;
        std::string t = p.seq;
        size_t core = s.of.size();                            // which strain it is; the changed letters stand in it still
        for (size_t x = 0; x < s.genomes.size(); ++x) for (const std::string& y : {s.genomes[x], reverseComplement(s.genomes[x])}) {
            for (size_t cut : {size_t{0}, size_t{12}}) if (y.size() >= t.size() + cut) {
                size_t differ = 0;
                for (size_t i = 0; i < t.size() && differ < 4; ++i) differ += t[i] != y[cut + i];
                if (differ < 4) core = x / 3;
            }
        }
        right += core < s.of.size();
        even += core < s.of.size() && core % 2;
    }
    std::printf("  strains: %zu joins, %zu contigs over a shared piece, %zu of them a genome of the sample, %zu where all are of one depth\n", done.joins, joined, right, even);
    expect(done.joins == joined + learned && joined >= 25 && right == joined, "the deepest strain goes through the piece that three share, letter by letter");
    expect(even == 0, "where all three are of one depth nobody can say, and nothing is joined");
    expect(rows.editRows.size() == done.joins && rows.editRows.size() > 0 && rows.editRows[0].find("join:depth_floor") != std::string::npos, "every join has its row in the table of edits");
    bool inside = done.proven.size() == done.joins;
    for (const depthfloor::Proven& p : done.proven) inside = inside && p.to > p.from + (s.isLesson(b.pieces[p.piece].seq) ? 160 : 700) && p.to <= b.pieces[p.piece].seq.size() && p.bits > 5;
    expect(inside, "the proven stretch holds the shared piece and is as sure as the bar at least");
}

// The shared piece is a record itself. The deepest strain takes it into its contig, and it stays a record for the two others.
// Two strains come together in a trunk behind which the graph ends. The trunk is a record; the deep strain takes it. Every second trunk has the second strain at
// a depth that is no more than the noise of the first one.
struct Trunks : Drawn {
    std::vector<std::string> contigs, trunk, deep;
    Trunks() : Drawn("tesseract_depth_floor_trunks") {
        for (int c = 0; c < 60; ++c) {
            const std::string shared = letters(r, 900);
            std::string in[2] = {letters(r, 900), letters(r, 900)};
            in[1].back() = other(in[0].back(), 1);
            const uint32_t x = node(shared);
            for (const std::string& s : in) { contigs.push_back(s + shared.substr(0, k - 1)); link(node(contigs.back()), x); }
            sequence(in[0] + shared, 40);
            sequence(in[1] + shared, c % 2 ? 1 : 24);
            contigs.push_back(c % 3 == 1 ? reverseComplement(shared) : shared);
            trunk.push_back(shared);
            deep.push_back(in[0] + shared);
        }
        for (int i = 0; i < 80; ++i) lesson(false);
        for (const std::string& t : lessons) contigs.push_back(t);
        write();
    }
};

void staysForOthers() {
    Trunks s;
    book::Book b(s.contigs);
    b.rec.graph = &s.g;
    for (size_t i = 0; i < s.trunk.size(); ++i) {             // a letter in doubt in every trunk
        certainty::Site y;
        y.record = static_cast<uint32_t>(3 * i + 2);
        y.position = 300;
        y.written = b.scaffolds[y.record][300];
        y.wrong = 0.2;
        b.uncertain.push_back(y);
    }
    oneplace::Applied rows;
    const depthfloor::Floored done = depthfloor::run(b.rec, rows, s.library(), {}, 2, 2, 50, 150, 500);
    std::string why;
    expect(b.sound(&why), "a record that stays: the tables speak of the same letters " + why);
    const std::vector<std::string> now = b.texts();
    size_t joined[2] = {}, stays[2] = {}, doubts = 0;
    for (size_t i = 0; i < s.trunk.size(); ++i) {
        const std::string p = s.trunk[i], q = reverseComplement(p), w = s.deep[i], v = reverseComplement(w);
        size_t alone = 0, in = 0;
        for (const std::string& t : now) { alone += t == p || t == q; in += t == w || t == v; }
        joined[i % 2] += in == 1;
        stays[i % 2] += in == 1 && alone == 1;
    }
    for (const certainty::Site& y : b.uncertain) doubts += y.record < b.scaffolds.size() && y.position < b.scaffolds[y.record].size() && (b.scaffolds[y.record][y.position] == y.written || b.scaffolds[y.record][y.position] == reverseComplement(std::string(1, y.written))[0]);
    std::printf("  a trunk of two strains: %zu of 30 in the contig of the deeper one, %zu of them stay a record for the other; of one strain and noise: %zu and %zu (the step says %zu, %zu letters); %zu letters in doubt\n", joined[0], stays[0], joined[1], stays[1], done.stay, done.stayLetters, doubts);
    expect(joined[0] >= 28 && stays[0] >= 28, "a record with a further owner goes into one contig and stays for the other");
    expect(joined[1] >= 28 && stays[1] <= 1, "a record without one does not stay");
    expect(done.stayLetters >= 900 * (stays[0] + stays[1]), "the step says how many letters stay");
    expect(doubts == b.uncertain.size() && doubts == s.trunk.size() + stays[0] + stays[1], "what is in doubt in its letters is said of both");
}

// Two shared pieces with a piece of 99 letters between them that no contig holds: it is shorter than the letters that it shares with the contigs on both
// sides. `far`: a longer piece of one strain between them, and the deep strain ends as another piece without a contig.
struct Bridges : Drawn {
    std::vector<std::string> contigs;
    std::vector<std::string> want;
    std::vector<uint32_t> between;
    explicit Bridges(bool far) : Drawn(far ? "tesseract_depth_floor_far" : "tesseract_depth_floor_near") {
        for (int c = 0; c < 45; ++c) {
            const std::string w = far ? letters(r, 520) : letters(r, 101);      // of the deep strain: shared, its own, shared
            const size_t first = far ? 150 : 99, second = far ? 370 : 2;       // the first piece ends, the second begins
            std::string in[3], out[3];
            for (int s = 0; s < 3; ++s) { in[s] = letters(r, 700); out[s] = letters(r, 700); }
            in[1].back() = other(in[0].back(), 1);                             // second strain: into the first piece, and away behind it
            out[1].front() = other(w[first], 1);
            in[2].back() = other(w[second - 1], 1);                            // third strain: into the second piece
            out[2].front() = other(out[0].front(), 1);
            const std::string one = w.substr(0, first), two = w.substr(second);
            const uint32_t x = node(one), y = node(two), p = node(w.substr(first - (k - 1), second + (k - 1) - (first - (k - 1))));
            const std::string end = two.substr(two.size() - (k - 1)) + (far ? out[0].substr(0, 60) : out[0]);
            const uint32_t last = node(end);
            link(x, p);
            link(p, y);
            link(y, last);
            const std::string a = in[0] + one.substr(0, k - 1), b = in[1] + one.substr(0, k - 1), d = one.substr(one.size() - (k - 1)) + out[1], e = in[2] + two.substr(0, k - 1), f = two.substr(two.size() - (k - 1)) + out[2];
            link(node(a), x);
            link(node(b), x);
            link(x, node(d));
            link(node(e), y);
            link(y, node(f));
            for (const std::string& t : {a, b, d, e, f}) contigs.push_back(t);
            if (!far) contigs.push_back(end);
            between.push_back(p);
            if (far) between.push_back(last);
            want.push_back(in[0] + w + (far ? out[0].substr(0, 60) : out[0]));
            sequence(in[0] + w + out[0], 60);
            sequence(in[1] + one + out[1], 12);
            sequence(in[2] + two + out[2], 9);
        }
        for (int i = 0; i < 80; ++i) lesson(false);
        for (const std::string& t : lessons) contigs.push_back(t);
        write();
    }
};

void loosePieces(bool far) {
    Bridges s(far);
    const std::string what = far ? "a longer piece between, and one at the end: " : "99 letters between: ";
    std::vector<uint32_t> loose = depthfloor::looseOf(s.g, s.contigs, depthfloor::lay(s.g, s.contigs, 2), {}, 2);
    std::sort(s.between.begin(), s.between.end());
    expect(loose == s.between, what + "the pieces that no contig holds are found");
    std::vector<std::string> more = s.contigs;
    more.push_back(s.g.nodes[s.between[0]].seq);
    more.back()[0] = more.back()[0] == 'A' ? 'C' : 'A';       // letters changed at both ends: no first and no last word is left, but in the long piece words are
    more.back().back() = more.back().back() == 'A' ? 'C' : 'A';
    loose = depthfloor::looseOf(s.g, more, depthfloor::lay(s.g, more, 2), {}, 2);
    expect(!far || (loose.size() + 1 == s.between.size() && loose[0] != s.between[0]), what + "a contig that holds the inside of a piece holds it");
    std::vector<char> foreign(s.g.nodes.size(), 0);
    foreign[s.between[0]] = 1;
    expect(depthfloor::looseOf(s.g, s.contigs, depthfloor::lay(s.g, s.contigs, 2), foreign, 2).size() + 1 == s.between.size(), what + "one of another organism is not asked");
    book::Book b(s.contigs);
    b.rec.graph = &s.g;
    oneplace::Applied rows;
    const depthfloor::Floored done = depthfloor::run(b.rec, rows, s.library(), {}, 2, 2, 50, 150, 500);
    std::string why;
    expect(b.sound(&why), what + "the tables speak of the same letters " + why);
    const std::vector<std::string> now = b.texts();
    size_t right = 0, wrong = 0;
    for (const std::string& t : now) {
        if (std::find(s.contigs.begin(), s.contigs.end(), t) != s.contigs.end() || s.isLesson(t)) continue;
        const std::string u = reverseComplement(t);
        const bool whole = std::any_of(s.want.begin(), s.want.end(), [&](const std::string& x) { return x == t || x == u; });
        right += whole;
        wrong += !whole && std::none_of(s.want.begin(), s.want.end(), [&](const std::string& x) { return x.find(t) != std::string::npos || x.find(u) != std::string::npos; });
    }
    std::printf("  %s%zu joins, %zu pieces taken in, %zu genomes whole from arm to arm, %zu wrong\n", what.c_str(), done.joins, done.taken, right, wrong);
    expect(wrong == 0, what + "nothing is written that no genome has");
    expect(right >= 30, what + "in most places the deep strain is written from arm to arm, each letter once");      // a piece of 99 letters has one word to count
    size_t alone = 0;
    for (const uint32_t u : s.between) for (const std::string& t : now) alone += t == s.g.nodes[u].seq;
    expect(done.unfit == 0 && done.taken > 30 && alone == 0, what + "a piece that is taken in stands in a contig, not beside them");
}

// The chance of a lost branch: its form, its size out of counted pairs, and both on a drawn sample where the false ways are known.
void lostBranches() {
    expect(std::fabs(depthfloor::holeIn(3, 52, 99) - 0.2837) < 0.001 && depthfloor::holeIn(8, 52, 99) < 0.006 && depthfloor::holeIn(0.5, 52, 99) > 0.6, "a branch of 99 words: a hole in 1 of 4 at depth 3, in 1 of 200 at depth 8");
    depthfloor::HoleLaw none;
    expect(none.wrong(1, 0.5) == 0, "not learned: not asked");
    // 1,000 ways of floor 2, 200 of them false; a right one shows 2.5 pairs.
    depthfloor::Graph g;
    std::mt19937 r(41);
    std::vector<depthfloor::Place> places(1000);
    std::vector<depthfloor::Shown> shown(1000);
    int within = 0;
    double mean = 0;
    for (int turn = 0; turn < 20; ++turn) {
        for (size_t i = 0; i < places.size(); ++i) {
            places[i] = {0, 2, 200, 2, 0.4};
            size_t n = 0;
            if (i >= 200) for (double p = std::exp(-2.5), q = p, u = below(r, 1000000) / 1e6; u > q && n < 30; q += p) p *= 2.5 / static_cast<double>(++n);
            shown[i] = {n, 1.25};
        }
        const depthfloor::HoleLaw law = depthfloor::learnHoles(g, places, shown);
        mean += law.found / 20;
        within += law.learned && law.places == 1000 && law.wrong(2, 0.4) >= 0.2 && law.wrong(2, 0.4) < 0.35;
    }
    expect(std::fabs(mean - 200) < 12 && within >= 18, "200 false ways of 1,000 are counted without knowing which: " + std::to_string(mean) + ", " + std::to_string(within) + " of 20 times no less than there are");
    for (depthfloor::Shown& x : shown) x.perDepth = 0.1;
    expect(!depthfloor::learnHoles(g, places, shown).learned, "where no pair can be expected nothing is learned");

    struct Sample : Drawn { Sample() : Drawn("tesseract_depth_floor_lost") { for (int i = 0; i < 160; ++i) lesson(i % 4 == 3); } } s;
    depthfloor::Graph f = depthfloor::fromUnitigs(s.g);
    depthfloor::count(f, s.g, [&](const std::function<void(const std::string&, int)>& take) { for (const std::string& x : s.reads) take(x, 0); return true; }, 52, 1);
    const depthfloor::Noise noise = depthfloor::learn(f, 2);
    const std::vector<depthfloor::Place> asked = depthfloor::placesToLearn(f, noise, 100000, 100000, 2);
    depthfloor::PairStats st;
    const depthfloor::Pairs pairs = [&](const std::function<void(const std::string&, const std::string&, int)>& take) { for (size_t i = 0; i + 1 < s.reads.size(); i += 2) take(s.reads[i], s.reads[i + 1], 0); return true; };
    const std::vector<depthfloor::Shown> seen = depthfloor::pairsOver(s.g, f, asked, pairs, 1, st);
    size_t right = 0, wrong = 0, rightNone = 0, wrongSome = 0, other = 0;
    double expected = 0, met = 0;
    for (size_t i = 0; i < asked.size(); ++i) {
        const auto is = [&](const std::vector<std::pair<uint32_t, uint32_t>>& in) { return std::any_of(in.begin(), in.end(), [&](const auto& p) { return (asked[i].a >> 1 == p.first && asked[i].b >> 1 == p.second) || (asked[i].a >> 1 == p.second && asked[i].b >> 1 == p.first); }); };
        if (is(s.truth)) { ++right; rightNone += seen[i].pairs == 0; met += static_cast<double>(seen[i].pairs); expected += seen[i].perDepth * 17 * 52 / 150; }
        else if (is(s.lie)) { ++wrong; wrongSome += seen[i].pairs > 0; }
        else ++other;
    }
    const depthfloor::HoleLaw law = depthfloor::learnHoles(f, asked, seen);
    std::printf("  lost branches: %zu right ways asked (%zu without a pair), %zu false ones (%zu with a pair), %zu others; %.0f pairs, %.0f expected; false by the pairs %.1f, insert %.0f, size %.2f and no less than %.2f\n", right, rightNone, wrong, wrongSome, other, met, expected, law.found, st.insert, law.likely, law.size);
    expect(right > 80 && wrong > 20 && wrongSome == 0, "the rule is asked where nothing is known, and a false way has no pair");
    expect(std::fabs(met / expected - 1) < 0.25, "a right way shows as many pairs as are expected of its depth");
    std::vector<depthfloor::Walk> walks;
    for (const auto* some : {&s.truth, &s.lie}) for (const auto& p : *some) for (const uint32_t u : {p.first, p.second}) walks.push_back({{2 * u}, s.g.nodes[u].seq.size()});
    size_t made[2][2] = {};                                // without the law, with it; right, false
    for (int with = 0; with < 2; ++with) {
        depthfloor::Settings set;
        set.wrong = 0.1;
        if (with) set.holes = law;
        depthfloor::Stats stats;
        for (const depthfloor::Join& j : depthfloor::joins(f, noise, walks, set, 1, stats)) ++made[with][j.a >= 2 * s.truth.size()];
    }
    std::printf("  joins without the law: %zu right, %zu false; with it: %zu and %zu\n", made[0][0], made[0][1], made[1][0], made[1][1]);
    expect(made[0][1] >= 5 && made[1][1] == 0, "ways over lost branches are joined without the law, none with it");
    expect(law.learned && std::fabs(law.found - static_cast<double>(wrong)) < 0.35 * static_cast<double>(wrong) && law.size > law.likely, "the false ways are counted");
}

// A contig A W R of two texts A W X and Y W R: it is opened, unless the way was proven with better odds than those against it.
void proven() {
    std::mt19937 r(101);
    const std::string plain = letters(r, 120000), A = letters(r, 3000), X = letters(r, 3000), Y = letters(r, 3000), R = letters(r, 3000), W = letters(r, 160);
    const std::string dir = (std::filesystem::temp_directory_path() / "tesseract_depth_floor_two").string();
    std::filesystem::create_directories(dir);
    {
        std::ofstream one(dir + "/1.fq"), two(dir + "/2.fq");
        int n = 0;
        for (const std::string& t : {plain, A + W + X, Y + W + R}) {
            draws::normal_distribution<double> wide(380, 50);
            for (size_t i = 0; i < t.size() / 30; ++i) {
                const size_t l = static_cast<size_t>(std::max(160.0, wide(r)));
                std::string f = t.substr(below(r, t.size() - l), l);
                if (r() & 1) f = reverseComplement(f);
                one << "@r" << n << "\n" << f.substr(0, 150) << "\n+\n" << std::string(150, 'F') << "\n";
                two << "@r" << n++ << "\n" << reverseComplement(f).substr(0, 150) << "\n+\n" << std::string(150, 'F') << "\n";
            }
        }
    }
    const std::vector<certainty::Library> lib{{dir + "/1.fq", dir + "/2.fq", false}};
    const auto opened = [&](const std::vector<mosaic::Held>& held) { std::vector<std::string> t{plain, A + W + R}; return mosaic::run(t, 100, lib, 2, 1, held).opened; };
    const int from = 2900, to = 3000 + 160 + 100;
    expect(opened({}) == 1, "two texts: opened");
    expect(opened({{1, from, to, 1000}}) == 0, "proven with better odds: it stays");
    expect(opened({{1, from, to, 0.5}}) == 1, "hardly proven: the molecules against it win");
    expect(opened({{1, 100, 900, 1000}}) == 1, "another stretch of the contig says nothing about it");
    std::error_code ignored;
    std::filesystem::remove_all(dir, ignored);
}

}  // namespace

// Two pieces that hold the same 250 letters at one end, as copies of a repeat do: its words say nothing about either of them, the letters beside it do.
void copies() {
    Drawn d("tesseract_depth_floor_copies");
    std::vector<uint32_t> ends;
    std::vector<double> want;
    for (int i = 0; i < 20; ++i) {
        const std::string twice = letters(d.r, 250);
        for (const double deep : {12.0, 48.0}) {
            const std::string piece = letters(d.r, 350) + twice, behind = piece.substr(piece.size() - (Drawn::k - 1)) + letters(d.r, 300);
            const uint32_t a = d.node(piece), b = d.node(behind);
            d.link(a, b);
            d.genomes.push_back(piece + behind.substr(Drawn::k - 1));
            d.sequence(d.genomes.back(), deep);
            ends.push_back(a);
            const double text = static_cast<double>(d.genomes.back().size()) + 1000;      // sequence() lays molecules of 320 letters wholly inside it, so its middle is deeper
            want.push_back(deep * 52 / 150 * text / (text - 319));
        }
    }
    depthfloor::Graph f = depthfloor::fromUnitigs(d.g);
    const depthfloor::Counted c = depthfloor::count(f, d.g, [&](const std::function<void(const std::string&, int)>& take) { for (const std::string& x : d.reads) take(x, 0); return true; }, 52, 1);
    double off[2] = {};
    for (size_t i = 0; i < ends.size(); ++i) off[i % 2] += f.depth[2 * ends[i] + 1].at / want[i] / 20;
    expect(c.blind > 0 && std::fabs(off[0] - 1) < 0.12 && std::fabs(off[1] - 1) < 0.12, "words that stand in two pieces count for neither: " + std::to_string(off[0]) + " " + std::to_string(off[1]));
}

int main() {
    countedOut();
    lostArms();
    learned();
    chains();
    lossInside();
    strains();
    staysForOthers();
    copies();
    loosePieces(false);
    loosePieces(true);
    lostBranches();
    proven();
    std::printf("test_depth_floor: %d checks, %d failed\n", checks, failed);
    return failed != 0;
}
