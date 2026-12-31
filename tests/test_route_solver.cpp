// RS (TESSERACT_ROUTE_SOLVER, src/route_knots.{h,cpp}, src/knot_solver.h, src/route_solver.cpp): a solver is
// asked for the walk through every knot of the graph before the resolver decides anything there.
//
//   1. the graph side with a solver made of cardboard: knots, exits, pairs, both ends must agree, any thread
//      count gives the same result, too large knots are not asked, how walks are laid into chains;
//   2. the real solver on a small genome (k=55) whose truth is known: a loop with one turn missing, two and three
//      copies of a repeat, an inverted repeat longer than the molecules, missing partners, a mixed sample; the
//      limit of work; depth alone never says who belongs to whom; a deep relative inside a knot;
//   3. the resolver: nothing laid = the sequences of before; a laid walk stays, also with the joint repeat solver.
#include "steady_draws.h"
#include "test_v3_resolve_util.h"
#include "test_env.h"
#include "repeat_joint.h"
#include "route_knots.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>

using namespace v3r;
using ts::knots::Answer;
using ts::knots::Knot;
using ts::knots::Walk;

namespace {

constexpr int kK = 55;

// ---- a compacted graph from texts ---------------------------------------------------------------------------
// texts: what is in the sample, each with its share of the depth. Every k-mer of them is in the graph.
ts::UnitigGraph graphOf(const std::vector<std::pair<std::string, double>>& texts, double depth) {
    std::unordered_map<std::string, double> words;                       // both strands
    for (const auto& t : texts)
        for (size_t i = 0; i + kK <= t.first.size(); ++i) {
            const std::string w = t.first.substr(i, kK);
            words[w] += t.second;
            words[rc(w)] += t.second;
        }
    auto next = [&](const std::string& w, std::vector<std::string>& out) {
        out.clear();
        std::string x = w.substr(1) + 'A';
        for (const char c : {'A', 'C', 'G', 'T'}) { x.back() = c; if (words.count(x)) out.push_back(x); }
    };
    auto onward = [&](const std::string& w, std::string& to) {           // the only way on, and the only way back
        std::vector<std::string> a, b;
        next(w, a);
        if (a.size() != 1) return false;
        next(rc(a[0]), b);
        to = a[0];
        return b.size() == 1;
    };
    ts::UnitigGraph g;
    g.setK(kK);
    std::unordered_map<std::string, uint64_t> first;                     // first word of an oriented unitig
    std::unordered_set<std::string> done;
    for (const auto& t : texts)
        for (size_t i = 0; i + kK <= t.first.size(); ++i) {
            std::string w = t.first.substr(i, kK), to;
            if (done.count(w)) continue;
            const std::string begun = w;
            for (std::string back = rc(w); onward(back, to) && rc(to) != begun;) { back = to; w = rc(to); }
            std::string text = w;
            double sum = words[w];
            size_t n = 1;
            done.insert(w);
            done.insert(rc(w));
            const std::string start = w;
            while (onward(w, to) && to != start && !done.count(to)) {
                w = to;
                text += w.back();
                sum += words[w];
                ++n;
                done.insert(w);
                done.insert(rc(w));
            }
            const uint64_t u = g.nodes.size();
            g.nodes.emplace_back();
            g.nodes.back().seq = text;
            g.nodes.back().coverage = depth * sum / static_cast<double>(n);
            first[text.substr(0, kK)] = u << 1;
            first[rc(text).substr(0, kK)] = (u << 1) | 1;
        }
    for (uint32_t u = 0; u < g.nodes.size(); ++u)
        for (int end = 0; end < 2; ++end) {
            const std::string o = g.oriented(u, end == 1 ? 0 : 1);
            std::vector<std::string> a;
            next(o.substr(o.size() - kK), a);
            for (const std::string& w : a) {
                const auto it = first.find(w);
                if (it == first.end()) continue;
                g.nodes[u].ends[end].push_back({static_cast<uint32_t>(it->second >> 1), static_cast<uint8_t>(it->second & 1)});
            }
        }
    return g;
}

std::string spell(const ts::UnitigGraph& g, const Walk& w) {
    std::string s;
    for (const uint64_t o : w) {
        const std::string p = g.oriented(static_cast<uint32_t>(o >> 1), static_cast<int>(o & 1));
        s += s.empty() ? p : p.substr(kK - 1);
    }
    return s;
}
Walk turned(Walk w) {
    std::reverse(w.begin(), w.end());
    for (uint64_t& o : w) o ^= 1;
    return w;
}

// ---- the small genome ---------------------------------------------------------------------------------------
struct World {
    std::string genome, other;                 // other: the second version of a mixed sample, 25 % of the molecules
    std::vector<std::string> S;                // unique stretches of 8 kb
    std::string lost;                          // a stretch the machine never read; its words are not in the graph
    ts::UnitigGraph g;
    std::vector<Pair> pairs;
    std::string dir;
    std::vector<ts::Library> files;
};

constexpr int kRead = 150;
void sequence(const std::string& t, double pairsPerBase, std::mt19937& rng, const std::string& lost, std::vector<Pair>& out) {
    draws::normal_distribution<double> length(430, 60);
    draws::uniform_real_distribution<double> U(0, 1);
    const size_t hole = lost.empty() ? std::string::npos : t.find(lost);
    const long n = static_cast<long>(pairsPerBase * static_cast<double>(t.size()));
    for (long i = 0; i < n; ++i) {
        const int f = std::max(kRead, static_cast<int>(length(rng)));
        const size_t p = static_cast<size_t>(U(rng) * static_cast<double>(t.size() - static_cast<size_t>(f)));
        if (hole != std::string::npos && p < hole + lost.size() && p + static_cast<size_t>(f) > hole) continue;
        Pair q{t.substr(p, kRead), rc(t.substr(p + static_cast<size_t>(f) - kRead, kRead))};
        for (std::string* r : {&q.first, &q.second})
            for (char& c : *r) if (U(rng) < 0.002) c = "ACGT"[rng() % 4];
        if (rng() % 2) std::swap(q.first, q.second);
        out.push_back(q);
    }
}
void write(World& w) {
    w.dir = (std::filesystem::temp_directory_path() / ("tesseract-route-" + std::to_string(getpid()))).string();
    std::filesystem::create_directories(w.dir);
    std::ofstream a(w.dir + "/r1.fq"), b(w.dir + "/r2.fq");
    for (size_t i = 0; i < w.pairs.size(); ++i) {
        a << "@" << i << "\n" << w.pairs[i].first << "\n+\n" << std::string(kRead, 'I') << "\n";
        b << "@" << i << "\n" << w.pairs[i].second << "\n+\n" << std::string(kRead, 'I') << "\n";
    }
    ts::Library l;
    l.r1 = w.dir + "/r1.fq";
    l.r2 = w.dir + "/r2.fq";
    w.files = {l};
}

// S0 TTT S1  R2 S2  R3 S3  R2 S4  R3 S5  I S6  R3 S7  rc(I) S8  M S9  M S10  N S11  N' S12  VV(V) S13
//   T   a tandem of 160 bases, three turns: the shortest way through has one
//   R2, R3  300 bases, two and three copies
//   I   1600 bases, a second copy the other way round: no molecule crosses it
//   M   1600 bases, twice; the stretch behind its second copy was never read
//   N   1600 bases, twice, the copies differ in one base; the stretches behind the first and before the second
//       copy were never read, so that one way in and one way out are left that do not belong together
//   V   a tandem of 160 bases: two turns in 75 % of the molecules, three in the others
struct Holes { std::string a, b, c; };
World makeWorld() {
    World w;
    for (unsigned i = 0; i < 14; ++i) w.S.push_back(dna(8000, 900 + i));
    const std::string T = dna(160, 1), R2 = dna(300, 2), R3 = dna(300, 3), I = dna(1600, 4), M = dna(1600, 5), N = dna(1600, 6), V = dna(160, 7);
    std::string N2 = N;
    N2[800] = N2[800] == 'A' ? 'C' : 'A';
    auto& S = w.S;
    const std::string head = S[0] + T + T + T + S[1] + R2 + S[2] + R3 + S[3] + R2 + S[4] + R3 + S[5] + I + S[6] + R3 + S[7] + rc(I) + S[8] +
                             M + S[9] + M + S[10] + N + S[11] + N2 + S[12];
    w.genome = head + V + V + S[13];
    w.other = head + V + V + V + S[13];
    // Unread: the first 700 bases behind the second M, the first behind N and the last before N2.
    std::string seen = w.genome, seen2 = w.other;
    const std::string holes[3] = {S[10].substr(0, 700), S[11].substr(0, 700), S[11].substr(7300)};
    std::mt19937 rng(77);
    const double perBase = 40.0 / (2 * kRead);
    std::vector<Pair> all;
    sequence(w.genome, 0.75 * perBase, rng, "", all);
    sequence(w.other, 0.25 * perBase, rng, "", all);
    std::unordered_set<std::string> gone;                                // words of 31 of the unread stretches
    for (const std::string& h : holes) for (size_t i = 0; i + 31 <= h.size(); ++i) { gone.insert(h.substr(i, 31)); gone.insert(rc(h.substr(i, 31))); }
    for (const Pair& p : all) {
        bool in = false;
        for (const std::string* r : {&p.first, &p.second}) for (size_t i = 0; i + 31 <= r->size() && !in; i += 7) in = gone.count(r->substr(i, 31)) != 0;
        if (!in) w.pairs.push_back(p);
    }
    auto pieces = [&](const std::string& t, double share) {              // the text without the unread stretches
        std::vector<std::pair<std::string, double>> out;
        size_t from = 0;
        for (const std::string& h : holes) { const size_t at = t.find(h); out.push_back({t.substr(from, at - from), share}); from = at + h.size(); }
        out.push_back({t.substr(from), share});
        return out;
    };
    std::vector<std::pair<std::string, double>> texts = pieces(w.genome, 0.75), more = pieces(w.other, 0.25);
    texts.insert(texts.end(), more.begin(), more.end());
    w.g = graphOf(texts, 40.0 * (kRead - kK + 1) / kRead);
    write(w);
    return w;
}
bool inGenome(const World& w, const std::string& t) {
    return w.genome.find(t) != std::string::npos || w.genome.find(rc(t)) != std::string::npos;
}
// The exit that ends stretch S[i] (right = true) or, turned round, begins it.
uint64_t exitOf(const World& w, size_t i, bool right) {
    const std::string mark = right ? w.S[i].substr(w.S[i].size() - 60) : rc(w.S[i].substr(0, 60));
    for (uint32_t u = 0; u < w.g.nodes.size(); ++u)
        for (int o = 0; o < 2; ++o) if (w.g.oriented(u, o).find(mark) != std::string::npos) return (static_cast<uint64_t>(u) << 1) | static_cast<uint64_t>(o);
    return ~0ull;
}
const ts::knots::Row* rowOf(const ts::knots::Result& r, uint64_t from) {
    for (const auto& x : r.rows) if (x.from == from) return &x;
    return nullptr;
}

ts::knots::Input inputOf(const World& w, int threads) {
    ts::knots::Input in;
    in.graph = &w.g;
    in.libraries = w.files;
    in.pairs = static_cast<double>(w.pairs.size());
    in.threads = threads;
    return in;
}

// ---- 1. cardboard --------------------------------------------------------------------------------------------
// Answers every exit with the shortest walk to another exit. `p` and `spoil` steer what the two ends say.
struct Cardboard : ts::knots::Solver {
    double p = 0.995;
    double rival = 0.005;             // how sure an exit is whose walk the other end does not give back
    int spoil = 0;                    // 1: one of the two ends is not sure enough; 2: one of them has no walk
    bool usable = true;
    mutable std::atomic<int> asked{0};
    mutable std::atomic<size_t> pairs{0};
    size_t learnt = 0;
    const char* name() const override { return "cardboard"; }
    bool learn(ts::knots::Library&& l, std::string& report) override { learnt = l.pairs.size(); report = "cardboard"; return usable; }
    std::vector<Answer> solve(Knot&& k) const override {
        ++asked;
        pairs += k.pairs.size();
        std::vector<Answer> out;
        for (const int from : k.exits) {
            std::vector<int> back(2 * k.pieces.size(), -1), q{from};
            back[static_cast<size_t>(from)] = from;
            int to = -1;
            for (size_t h = 0; h < q.size() && to < 0; ++h) {
                if (h && k.pieces[static_cast<size_t>(q[h] / 2)].end) { if (q[h] / 2 != from / 2) to = q[h]; continue; }
                for (const auto& l : k.links)
                    for (int r = 0; r < 2; ++r) {
                        const int a = r ? l.to ^ 1 : l.from, b = r ? l.from ^ 1 : l.to;
                        if (a == q[h] && back[static_cast<size_t>(b)] < 0) { back[static_cast<size_t>(b)] = a; q.push_back(b); }
                    }
            }
            Answer a;
            a.from = from;
            if (to >= 0) {
                for (int x = to; x != from; x = back[static_cast<size_t>(x)]) a.walk.push_back(x);
                a.walk.push_back(from);
                std::reverse(a.walk.begin(), a.walk.end());
                a.p = p;
                if (spoil == 1 && from / 2 > to / 2) a.p = 0.98;
                if (spoil == 2 && from / 2 > to / 2) a.walk.clear();
            }
            out.push_back(a);
        }
        for (Answer& a : out) {
            if (a.walk.empty()) continue;
            std::vector<int> back(a.walk.rbegin(), a.walk.rend());
            for (int& x : back) x ^= 1;
            bool given = false;
            for (const Answer& b : out) given = given || b.walk == back || (b.from == back.front() && b.walk.empty());
            if (!given) a.p = rival;
        }
        return out;
    }
};

void graphSide(const World& w) {
    double base = 0;
    const auto places = ts::knots::findKnots(w.g, &base);
    std::set<uint64_t> exits;
    size_t largest = 0;
    bool endsFirst = true, onlyRepeats = true, sorted = true;
    for (size_t i = 0; i < places.size(); ++i) {
        const auto& P = places[i];
        for (const int e : P.knot.exits) exits.insert((static_cast<uint64_t>(P.unitig[static_cast<size_t>(e / 2)]) << 1) | static_cast<uint64_t>(e & 1));
        for (size_t j = 0; j < P.unitig.size(); ++j) {
            endsFirst = endsFirst && (P.knot.pieces[j].end || j >= P.unitig.size() - static_cast<size_t>(P.inner()));
            onlyRepeats = onlyRepeats && (P.knot.pieces[j].end || w.g.nodes[P.unitig[j]].seq.size() < 2000);
        }
        largest = std::max(largest, static_cast<size_t>(P.inner()));
        sorted = sorted && (i == 0 || places[i - 1].inner() <= P.inner());
    }
    std::printf("knots %zu exits %zu largest %zu base %.1f\n", places.size(), exits.size(), largest, base);
    bool all = true;
    for (const auto& e : std::vector<std::pair<size_t, bool>>{{0, true}, {1, false}, {1, true}, {2, false}, {2, true}, {3, false}, {5, true}, {6, false}, {13, false}})
        all = all && exits.count(exitOf(w, e.first, e.second)) == 1;
    expect(all, "every long stretch next to a repeat is an exit");
    expect(endsFirst && onlyRepeats && sorted && largest > 1 && largest < 10, "a knot holds its ends and the short pieces between them, small knots first");
    expect(std::fabs(base - 40.0 * (kRead - kK + 1) / kRead) < 2, "the genome's depth");

    Cardboard c;
    const auto r1 = ts::knots::run(inputOf(w, 1), c);
    expect(c.learnt == w.pairs.size(), "a small library is learned from all of its pairs");
    expect(c.asked == static_cast<int>(places.size()) && c.pairs > 100, "every knot is asked once, with its pairs");
    bool same = !r1.rows.empty();
    for (const int threads : {4, 24}) {
        Cardboard d;
        const auto r = ts::knots::run(inputOf(w, threads), d);
        same = same && r.walks == r1.walks && r.rows.size() == r1.rows.size() && d.pairs == c.pairs;
        for (size_t i = 0; same && i < r.rows.size(); ++i) same = r.rows[i].walk == r1.rows[i].walk && r.rows[i].verdict == r1.rows[i].verdict && r.rows[i].from == r1.rows[i].from;
    }
    expect(same, "1, 4 and 24 threads give the same result");
    bool mirrored = !r1.walks.empty();
    std::set<uint64_t> used;
    for (const Walk& x : r1.walks) {
        const auto *a = rowOf(r1, x.front()), *b = rowOf(r1, x.back() ^ 1);
        mirrored = mirrored && a && b && a->walk == x && b->walk == turned(x) && a->verdict == "agreed" && b->verdict == "agreed";
        mirrored = mirrored && used.insert(x.front()).second && used.insert(x.back() ^ 1).second;
    }
    expect(mirrored, "a walk counts when its two ends give the same one; no end is used twice");
    for (const int spoil : {1, 2}) {
        Cardboard d;
        d.spoil = spoil;
        const auto r = ts::knots::run(inputOf(w, 2), d);
        bool one = false;
        for (const auto& x : r.rows) one = one || x.verdict == "one_side";
        expect(r.walks.empty() && one, spoil == 1 ? "one end at 0.98: no walk" : "one end without an answer: no walk");
    }
    {
        // A third exit of the knot that goes to one of the two ends as well, with 2 %: then the walk is not 99 % sure.
        Cardboard d;
        d.rival = 0.02;
        const auto r = ts::knots::run(inputOf(w, 2), d);
        size_t kept = 0, refused = 0;
        bool good = true;
        for (const Walk& x : r1.walks) {
            bool claimed = false;
            for (const auto& y : r1.rows) claimed = claimed || (!y.walk.empty() && y.from != x.front() && y.from != (x.back() ^ 1) && (y.walk.back() == x.back() || (y.walk.back() ^ 1) == x.front()));
            const bool laid = std::find(r.walks.begin(), r.walks.end(), x) != r.walks.end();
            const auto *a = rowOf(r, x.front()), *b = rowOf(r, x.back() ^ 1);
            good = good && laid == !claimed && a && b && a->verdict == (claimed ? "contradicted" : "agreed") && b->verdict == a->verdict;
            ++(laid ? kept : refused);
        }
        std::printf("a third exit claims an end: %zu walks refused, %zu without such an exit kept\n", refused, kept);
        expect(good && refused > 0 && kept > 0, "an end that another exit of the knot claims as well with more than 1 %: the walk is not laid");
    }
    {
        Cardboard d;
        ts::knots::Input in = inputOf(w, 2);
        in.maxPieces = -1;                            // two long pieces that meet directly are a knot of size 0
        const auto r = ts::knots::run(in, d);
        expect(d.asked == 0 && r.walks.empty() && !r.rows.empty(), "knots above the size limit are not asked");
        Cardboard u;
        u.usable = false;
        const auto s = ts::knots::run(inputOf(w, 2), u);
        expect(u.asked == 0 && s.walks.empty() && !s.idle.empty(), "a library the solver cannot learn: nothing is asked");
        ts::knots::Input none = inputOf(w, 2);
        none.libraries[0].r2.clear();
        Cardboard v;
        const auto t = ts::knots::run(none, v);
        expect(v.asked == 0 && t.walks.empty() && !t.idle.empty(), "single reads: nothing is asked");
        ts::knots::Input lost = inputOf(w, 2);
        lost.libraries[0].r2 += ".not_there";
        const auto q = ts::knots::run(lost, v);
        expect(v.asked == 0 && q.walks.empty() && !q.idle.empty(), "a read file that cannot be opened: nothing is asked");
    }
}

void laying() {
    using ts::knots::install;
    // unitigs 0..3 seeds, 4 a repeat, 5 a short seed
    const std::vector<char> seed{1, 1, 1, 1, 0, 1};
    const std::vector<Walk> start{{0}, {2}, {4}, {6}, {10}};
    auto alive = [](const std::vector<Walk>& c) { std::vector<Walk> o; for (const Walk& x : c) if (!x.empty()) o.push_back(x); return o; };
    {
        std::vector<Walk> c = start;
        const auto r = install({{0, 8, 10, 8, 3}}, seed, c);          // unitig 1 is entered from its far end
        const auto a = alive(c);
        expect(r.laid == 1 && a.size() == 3 && std::count(a.begin(), a.end(), Walk{0, 8, 10, 8, 3}) == 1, "a walk becomes one chain and takes in the short seed on its way");
        const std::set<uint64_t> f(r.fixed.begin(), r.fixed.end());
        expect(f == std::set<uint64_t>({1, 3, 10, 11}), "its ports are fixed: the inner sides of the two ends, both sides of the seed between them");
    }
    {
        std::vector<Walk> c = start;
        const auto r = install({{0, 8, 2}, {2, 8, 4}, {4, 0}}, seed, c);
        expect(r.laid == 2 && r.what[2] != "laid" && alive(c).size() == 3, "walks grow one chain; the one that would close it to a ring is left out");
    }
    {
        std::vector<Walk> c = start;
        const auto r = install({{0, 8, 2}, {5, 8, 2}}, seed, c);
        expect(r.laid == 1 && r.what[1] != "laid", "an end that is taken is not joined again");
        std::vector<Walk> d = start;
        const auto q = install({{8, 2}, {0}}, seed, d);
        expect(q.laid == 0 && d == start, "a walk that does not run between two seeds is left out");
    }
}

// ---- 2. the real solver ------------------------------------------------------------------------------------------
void realSolver(const World& w, ts::knots::Result& kept) {
    const auto solver = ts::knots::makeRouteSolver();
    const auto r = ts::knots::run(inputOf(w, 4), *solver);
    std::printf("library: %s\n%s\n", r.library.c_str(), r.idle.c_str());
    bool right = !r.walks.empty();
    for (const auto& x : r.rows) {
        const std::string t = spell(w.g, x.walk);
        std::printf("  knot %d from %llu verdict %s p %.4f len %zu %s | second p %.4f | %s | %s\n", x.knot, static_cast<unsigned long long>(x.from), x.verdict.c_str(),
                    x.answer.p, t.size(), t.empty() ? "-" : inGenome(w, t) ? "right" : "WRONG", x.answer.p2, x.answer.why.c_str(), x.answer.more.c_str());
        if (x.verdict == "agreed") right = right && inGenome(w, t);
    }
    expect(r.idle.empty() && !r.rows.empty(), "the solver learns the library and is asked");
    expect(right, "every walk both ends agree on is a piece of the genome, letter by letter");
    {
        const std::vector<ts::knots::Road> roads = ts::knots::roads(r, w.g, 127);
        bool good = roads.size() == r.walks.size() && !roads.empty();
        for (size_t i = 0; good && i < roads.size(); ++i)
            good = inGenome(w, roads[i].text) && static_cast<long>(roads[i].text.size()) == roads[i].length + 2 * 127 && roads[i].copies > 0.5 && roads[i].copies < 1.7;
        expect(good, "its text for the next step of the ladder: what lies between the ends and 127 bases of each");
    }
    auto joined = [&](size_t a, size_t b) {                 // the right end of S[a] and the left end of S[b]
        const auto* x = rowOf(r, exitOf(w, a, true));
        return x && x->verdict == "agreed" && !x->walk.empty() && (x->walk.back() ^ 1) == exitOf(w, b, false);
    };
    auto open = [&](size_t a, bool rightEnd) {
        const auto* x = rowOf(r, exitOf(w, a, rightEnd));
        return x && x->verdict != "agreed";
    };
    {
        const auto* x = rowOf(r, exitOf(w, 0, true));
        size_t most = 0;
        if (x) for (const uint64_t o : x->walk) most = std::max(most, static_cast<size_t>(std::count(x->walk.begin(), x->walk.end(), o)));
        expect(joined(0, 1) && most == 3, "a tandem of three turns: all three are walked, not the shortest way");
    }
    expect(joined(1, 2) && joined(3, 4), "a repeat with two copies: both are joined right");
    expect(joined(2, 3) && joined(4, 5) && joined(6, 7), "a repeat with three copies: all three are joined right");
    expect(open(5, true) && open(6, false) && open(7, true) && open(8, false), "an inverted repeat longer than the molecules stays open");
    expect(open(8, true) && open(9, false) && open(9, true), "a missing partner behind a long repeat: all its ends stay open");
    expect(open(10, true) && open(12, false), "two ways in and out whose partners are both missing: not joined to each other");
    {
        const auto* x = rowOf(r, exitOf(w, 12, true));
        const std::string major = "two", minor = "three";
        auto turns = [&](const Walk& v) { size_t m = 0; for (const uint64_t o : v) m = std::max(m, static_cast<size_t>(std::count(v.begin(), v.end(), o))); return m; };
        expect(x && !x->walk.empty() && !x->second.empty() && turns(x->walk) != turns(x->second), "a mixed sample: both versions are in the log");
        expect(x && (x->verdict != "agreed" || turns(x->walk) == 2), "a mixed sample: only the version with more molecules may be written");
    }
    kept = r;

    // a limit that cuts every solve short
    const auto poor = ts::knots::makeRouteSolver(0.0001);
    const auto q = ts::knots::run(inputOf(w, 4), *poor);
    bool said = !q.rows.empty();
    for (const auto& x : q.rows) said = said && x.verdict != "agreed" && (x.answer.why.find("work limit") == 0 || x.answer.why == "no other end within reach");
    expect(q.walks.empty() && said, "no work allowed: every exit stays open and says why");
    const auto again = ts::knots::makeRouteSolver();
    const auto s = ts::knots::run(inputOf(w, 24), *again);
    bool same = !r.walks.empty() && s.walks == r.walks && s.rows.size() == r.rows.size() && s.library == r.library;
    for (size_t i = 0; same && i < s.rows.size(); ++i) same = s.rows[i].answer.p == r.rows[i].answer.p && s.rows[i].walk == r.rows[i].walk && s.rows[i].answer.more == r.rows[i].answer.more;
    expect(same, "the solver gives the same answers with 4 and with 24 threads, digit by digit");
}

// ---- 2b. depth is no witness --------------------------------------------------------------------------------------
// A real case: 739 bases twice in the same direction, 4.6 kb apart, and no molecule crosses them. The solver
// left the piece between out, as a circle of its own, with p = 0.994. No pair said so: the coverage there jumps between
// half and three times the mean within a hundred bases, and laid along another walk the same pairs fall into other
// cells of the solver's depth, which was worth 8 nats. Ten places like that, S R B R S; B carries a repeat of its own
// (120 bases, twice); up to 2.5 kb round each place the coverage is as ragged.
//   length 740: no pair can say how the ends belong together. Every end stays open.
//   length 300: the pairs cross. The same coverage, and the ends are joined, all of them right.
World makeSkips(int length, unsigned seed) {
    constexpr unsigned kPlaces = 10;
    World w;
    for (unsigned i = 0; i <= kPlaces; ++i) w.S.push_back(dna(12000, 2000 + i));
    std::vector<std::pair<size_t, size_t>> places;
    for (unsigned i = 0; i < kPlaces; ++i) {
        const std::string R = dna(static_cast<size_t>(length), 2100 + i), r = dna(120, 2200 + i);
        w.genome += w.S[i];
        const size_t from = w.genome.size();
        w.genome += R + dna(1500, 2300 + i) + r + dna(1500, 2400 + i) + r + dna(1500, 2500 + i) + R;
        places.push_back({from, w.genome.size()});
    }
    w.genome += w.S[kPlaces];
    std::mt19937 rng(seed + 5000);
    draws::normal_distribution<double> N(0, 1), fragment(430, 60);
    draws::uniform_real_distribution<double> U(0, 1);
    std::vector<double> depth(w.genome.size(), 1);
    const double keep = std::exp(-1.0 / 40);
    double e = N(rng);
    for (size_t i = 0; i < depth.size(); ++i) {
        e = keep * e + std::sqrt(1 - keep * keep) * N(rng);
        for (const auto& p : places) if (i + 2500 > p.first && i < p.second + 2500) depth[i] = std::exp(e);
    }
    const double most = 2, perBase = 95.0 / (2 * kRead);
    for (long n = static_cast<long>(most * perBase * static_cast<double>(w.genome.size())); n > 0; --n) {
        const int f = static_cast<int>(fragment(rng));
        if (f < kRead) continue;
        const size_t p = static_cast<size_t>(U(rng) * static_cast<double>(w.genome.size() - static_cast<size_t>(f)));
        if (U(rng) * most > depth[p + static_cast<size_t>(f) / 2]) continue;
        Pair q{w.genome.substr(p, kRead), rc(w.genome.substr(p + static_cast<size_t>(f) - kRead, kRead))};
        for (std::string* x : {&q.first, &q.second}) for (char& c : *x) if (U(rng) < 0.002) c = "ACGT"[rng() % 4];
        if (rng() % 2) std::swap(q.first, q.second);
        w.pairs.push_back(q);
    }
    w.g = graphOf({{w.genome, 1.0}}, 95.0 * (kRead - kK + 1) / kRead);
    write(w);
    return w;
}
void depthIsNoWitness() {
    for (const int length : {740, 300}) {
        size_t wrong = 0, joined = 0, asked = 0;
        for (const unsigned seed : {2u, 3u}) {
            const World w = makeSkips(length, seed);
            const auto solver = ts::knots::makeRouteSolver();
            const auto r = ts::knots::run(inputOf(w, 4), *solver);
            for (const auto& x : r.rows) {
                bool through = false;                                    // the long repeat, not the weak one inside B
                for (const uint64_t o : x.walk) { const size_t n = w.g.nodes[o >> 1].seq.size(); through = through || (n >= 250 && n < 1000); }
                asked += through;
                if (!through || x.verdict != "agreed") continue;
                const bool good = inGenome(w, spell(w.g, x.walk));
                ++(good ? joined : wrong);
                if (!good || length == 740)
                    std::printf("  repeat %d seed %u knot %d from %llu p %.5f %s | %s\n", length, seed, x.knot, static_cast<unsigned long long>(x.from), x.answer.p, good ? "right" : "WRONG", x.answer.more.c_str());
            }
            std::filesystem::remove_all(w.dir);
        }
        std::printf("repeat of %d bases twice, 4.7 kb apart: exits with a walk through it %zu, agreed and right %zu, agreed and wrong %zu\n", length, asked, joined, wrong);
        if (length == 740) expect(asked > 0 && wrong == 0 && joined == 0, "a repeat no molecule crosses, ragged coverage: every end stays open");
        else expect(wrong == 0 && joined >= 70, "the same coverage and a repeat the molecules cross: the ends are joined, and right");
    }
}

// ---- 2c. a deep relative inside a knot ------------------------------------------------------------------------------
// A mixture: D is 2.5 times as deep as T and shares two stretches of 300 bases with it. To the knots every unitig deeper than
// 1.6 times the sample is a repeat, however long: D's own stretches lie inside the knot. Few pieces, but many bases, and the
// work grows with the cube of the bases. In a made-up metagenome four such knots (11 to 14 pieces, 71 to 79 kb inside) stood
// at the limit of work at 12 of their 22 exits, and the step took five minutes without a line in the log.
World makeDeepInside() {
    World w;
    for (unsigned i = 0; i < 6; ++i) w.S.push_back(dna(9000, 3000 + i));
    const std::string R1 = dna(300, 3010), R2 = dna(300, 3011);
    w.genome = w.S[0] + R1 + w.S[1] + R2 + w.S[2] + w.S[3] + w.S[4] + w.S[5];
    w.other = dna(2500, 3020) + R1 + dna(4000, 3021) + R2 + dna(2500, 3022);
    std::mt19937 rng(78);
    const double perBase = 20.0 / (2 * kRead);
    sequence(w.genome, perBase, rng, "", w.pairs);
    sequence(w.other, 2.5 * perBase, rng, "", w.pairs);
    w.g = graphOf({{w.genome, 1.0}, {w.other, 2.5}}, 20.0 * (kRead - kK + 1) / kRead);
    write(w);
    return w;
}
void deepInside() {
    const World w = makeDeepInside();
    const auto good = [&](const Walk& x) { const std::string t = spell(w.g, x); return inGenome(w, t) || w.other.find(t) != std::string::npos || w.other.find(rc(t)) != std::string::npos; };
    const auto places = ts::knots::findKnots(w.g);
    size_t longest = 0;
    int inner = 0;
    for (const auto& p : places) { inner = std::max(inner, p.inner()); for (const auto& x : p.knot.pieces) if (!x.end) longest = std::max(longest, x.seq.size()); }
    expect(places.size() == 1 && inner == 5 && longest > 3500, "the deep relative's own stretches lie inside the knot");
    const auto solver = ts::knots::makeRouteSolver();
    const auto r = ts::knots::run(inputOf(w, 1), *solver);
    double most = 0;
    size_t wrong = 0;
    for (const auto& x : r.rows) {
        most = std::max(most, x.answer.work);
        wrong += x.verdict == "agreed" && !good(x.walk);
        std::printf("  deep inside: from %llu %s p %.4f work %.2f %s\n", static_cast<unsigned long long>(x.from), x.verdict.c_str(), x.answer.p, x.answer.work, x.answer.why.c_str());
    }
    expect(r.idle.empty() && r.rows.size() == 4 && most > 0 && wrong == 0, "it is solved, nothing wrong is agreed on, and every exit says what it cost");
    // A tenth of the work the dearest exit needs: no solve goes further than its limit, three ends of two solves are asked at
    // most, and what was not finished stays open and says so.
    const double limit = most / 10;
    const auto poor = ts::knots::makeRouteSolver(limit);
    ts::knots::Result q[2];
    for (int i = 0; i < 2; ++i) q[i] = ts::knots::run(inputOf(w, i ? 4 : 1), *poor);
    size_t cut = 0;
    bool within = q[0].idle.empty(), open = true, same = q[0].rows.size() == q[1].rows.size();
    for (size_t i = 0; i < q[0].rows.size(); ++i) {
        const auto& x = q[0].rows[i];
        within = within && x.answer.work <= 6 * 1.05 * limit;
        if (x.answer.why.compare(0, 10, "work limit") == 0) { ++cut; open = open && x.verdict == "open" && x.answer.work > limit; }
        same = same && x.answer.work == q[1].rows[i].answer.work && x.answer.p == q[1].rows[i].answer.p && x.walk == q[1].rows[i].walk;
    }
    expect(within && cut > 0 && open && q[0].walks.empty(), "the work ends at the limit, and the exits that needed more stay open");
    expect(same, "the limit counts work, not time: the same with 1 and with 4 threads");
    StderrCapture cap;
    cap.start();
    ts::knots::log(q[0], w.g, 1);
    const std::string said = cap.stop();
    expect(said.find("[route-solver-work] all=") != std::string::npos && said.find("exits_left_open_at_the_limit=" + std::to_string(cut) + " dearest_knot=0") != std::string::npos &&
           said.find("longest_inside=" + std::to_string(longest)) != std::string::npos, "the log says how many exits, which knot and how much lies inside it");
    std::filesystem::remove_all(w.dir);
}

// ---- 3. in the resolver -----------------------------------------------------------------------------------------
struct Out { std::vector<std::string> seqs; std::string log; std::vector<ts::ResolvedPath> paths; };
Out resolver(const World& w, const ts::SequenceStore& reads, const std::vector<Walk>* laid, const char* joint, int support = 0) {
    releaseDefaults();
    setFlag("TESSERACT_REPEAT_JOINT", joint);
    Out o;
    StderrCapture cap;
    cap.start();
    ts::PairedResolver r(w.g, reads, 2, support, 2.0, 0.10);
    r.setScaffolding(false);
    r.buildSupport();
    if (laid) r.setWalks(*laid);
    std::vector<double> cov;
    r.resolve(o.seqs, cov);
    o.log = cap.stop();
    o.paths = r.paths();
    setFlag("TESSERACT_REPEAT_JOINT", nullptr);
    return o;
}
size_t holding(const Out& o, const std::string& t) {
    size_t n = 0;
    for (const std::string& s : o.seqs) n += s.find(t) != std::string::npos || s.find(rc(t)) != std::string::npos;
    return n;
}
void inResolver(const World& w, const ts::knots::Result& r) {
    const ts::SequenceStore reads = store(w.pairs, "route");
    const std::vector<Walk> none;
    for (const char* joint : {"0", "1"}) {
        const Out before = resolver(w, reads, nullptr, joint), empty = resolver(w, reads, &none, joint);
        expect(!before.seqs.empty() && before.seqs == empty.seqs && before.log.find("route-solver") == std::string::npos && empty.log.find("route-solver") == std::string::npos &&
               empty.log.find("settled") == std::string::npos, std::string("no walk laid: the sequences of before and not a word in the log, joint solver ") + joint);
        const Out after = resolver(w, reads, &r.walks, joint);
        size_t kept = 0;
        for (const Walk& x : r.walks) kept += holding(after, spell(w.g, x)) == 1;
        std::printf("joint=%s: %zu walks, %zu in the sequences before, %zu after\n", joint, r.walks.size(),
                    static_cast<size_t>(std::count_if(r.walks.begin(), r.walks.end(), [&](const Walk& x) { return holding(before, spell(w.g, x)) == 1; })), kept);
        expect(!r.walks.empty() && kept == r.walks.size(), std::string("every laid walk is in one sequence, joint solver ") + joint);
        const std::string tandem = spell(w.g, rowOf(r, exitOf(w, 0, true)) ? rowOf(r, exitOf(w, 0, true))->walk : Walk());
        expect(holding(after, tandem) == 1, std::string("the three turns of the tandem are written, joint solver ") + joint);
    }
    // A wrong walk on purpose: S1 R2 S4. The joint solver knows better (S1 R2 S2) and has to leave it alone.
    const uint64_t from = exitOf(w, 1, true), to = exitOf(w, 4, false) ^ 1;
    const auto* right = rowOf(r, from);
    if (!right || right->walk.size() < 3) { expect(false, "the two-copy repeat has a walk"); return; }
    Walk wrong = right->walk;
    wrong.back() = to;
    const std::vector<Walk> one{wrong};
    const Out forced = resolver(w, reads, &one, "1", 100000), free = resolver(w, reads, nullptr, "1", 100000);
    expect(holding(free, spell(w.g, right->walk)) == 1, "without a laid walk the joint solver joins the two-copy repeat");
    expect(holding(forced, spell(w.g, wrong)) == 1, "the joint solver does not undo a laid walk");
    // what the finished contigs do, for the log
    ts::knots::Result c = r;
    std::vector<ts::knots::Path> paths;
    for (const auto& p : free.paths) paths.push_back({&p.oriented, &p.gaps});
    ts::knots::compare(c, w.g, paths);
    const auto* row = rowOf(c, from);
    expect(row && row->engine == "same", "the log says where the resolver does the same");
    paths.clear();
    for (const auto& p : forced.paths) paths.push_back({&p.oriented, &p.gaps});
    ts::knots::compare(c, w.g, paths);
    row = rowOf(c, from);
    expect(row && row->engine.compare(0, 9, "other_end") == 0, "and where it goes elsewhere");
}

}  // namespace

int main(int argc, char** argv) {
    testenv::clearTesseractEnv();
    const World w = makeWorld();
    std::printf("genome %zu, unitigs %zu, pairs %zu\n", w.genome.size(), w.g.nodes.size(), w.pairs.size());
    laying();
    graphSide(w);
    ts::knots::Result r;
    if (argc < 2) realSolver(w, r);
    if (argc < 2) depthIsNoWitness();
    if (argc < 2) deepInside();
    if (argc < 2) inResolver(w, r);
    std::filesystem::remove_all(w.dir);
    return finish("test_route_solver");
}
