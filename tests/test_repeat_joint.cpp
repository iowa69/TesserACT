// RJ (TESSERACT_REPEAT_JOINT, src/repeat_joint.{h,cpp}): all repeats solved together.
//
//   1. the solver alone: clear evidence is answered, no evidence and split evidence stay open, the same
//      input gives the same answer;
//   2. the tables, the routes and the chains on a small genome (k=31): six repeats that occur twice and can
//      be crossed by a fragment, one of 1500 bp that cannot, one whose two copies differ in one base;
//      a join that contradicts a safe pair is taken apart and neither is made;
//   3. the hook in the resolver: 0 and unset change nothing, 2 only writes, 1 joins.
#include "steady_draws.h"
#include "test_v3_resolve_util.h"
#include "test_env.h"
#include "repeat_joint.h"

#include <algorithm>
#include <map>
#include <set>

using namespace v3r;
using ts::rjoint::Port;
using Chains = std::vector<std::vector<uint64_t>>;

namespace {

void solverAlone() {
    using namespace ts::rjoint;
    expect(seenLength(-76, 127) == 226 && seenLength(0, 31) == 110 && seenLength(-400, 127) == 0,
           "repeat length as the reads see it: shortest path + 2(k-1) + 50, never negative");
    std::mt19937 rng(5);
    draws::normal_distribution<double> length(450, 60);
    std::vector<int> known;
    for (int i = 0; i < 5000; ++i) known.push_back(static_cast<int>(length(rng)));
    auto one = [&](int minimum) { int v = 0; while (v < minimum) v = static_cast<int>(length(rng)); return v; };
    std::vector<Repeat> R;
    for (int t = 0; t < 30; ++t) {                 // clear: entrance i goes to exit (i + t) mod 2
        Repeat r{2, 300, {}};
        for (int i = 0; i < 2; ++i)
            for (int n = 0; n < 8; ++n) r.fragments.push_back({i, (i + t) % 2, one(300)});
        R.push_back(r);
    }
    R.push_back({3, 2500, {}});                    // too long to be crossed
    Repeat split{2, 300, {}};
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            for (int n = 0; n < 4; ++n) split.fragments.push_back({i, j, one(300)});
    R.push_back(split);
    const auto a = resolveRepeats(R, known), b = resolveRepeats(R, known);
    bool right = a.size() == R.size(), open = true, same = a.size() == b.size();
    for (size_t t = 0; t < 30 && right; ++t)
        for (size_t i = 0; i < 2; ++i) right = right && a[t][i].exit == static_cast<int>((i + t) % 2) && a[t][i].probability > 100.0 / 101.0;
    for (size_t t = 30; t < a.size(); ++t) for (const Connection& c : a[t]) open = open && c.exit == -1;
    for (size_t t = 0; t < a.size() && same; ++t)
        for (size_t i = 0; i < a[t].size(); ++i) same = same && a[t][i].exit == b[t][i].exit && a[t][i].probability == b[t][i].probability;
    expect(right, "solver: 30 repeats with 8 fragments per connection are all answered right");
    expect(open, "solver: a repeat without fragments and one with split fragments stay open");
    expect(same, "solver: the same input gives the same answer");
    bool wrong = false;                            // no long unitig to learn the lengths from
    const auto blind = resolveRepeats(R, {});
    for (size_t t = 0; t < 30; ++t)
        for (size_t i = 0; i < 2; ++i) wrong |= blind[t][i].exit >= 0 && blind[t][i].exit != static_cast<int>((i + t) % 2);
    expect(blind.size() == R.size() && !wrong && resolveRepeats({}, known).empty() && resolveRepeats({}, {}).empty(),
           "solver: no known lengths, no repeats: no wrong answer, no crash");
}

constexpr int kK = 31;
constexpr size_t kOv = kK - 1;

// Genome A0 R(o0) A1 R(o1) ... with every repeat twice. Unitigs: the anchors first, then the repeats.
struct Small {
    ts::UnitigGraph g;
    std::string genome;
    size_t anchors = 0;
    std::vector<int> order;                            // repeat between anchor i and i + 1
    std::vector<std::vector<uint64_t>> way;            // its unitigs there
    std::vector<Pair> pairs;
};

Small makeSmall() {
    Small s;
    s.order = {0, 1, 2, 3, 4, 5, 6, 7, 2, 0, 1, 4, 3, 7, 5, 6};
    s.anchors = s.order.size() + 1;
    std::vector<std::string> A, R;
    for (size_t i = 0; i < s.anchors; ++i) A.push_back(dna(6000, 100 + static_cast<unsigned>(i)));
    for (unsigned r = 0; r < 8; ++r) R.push_back(dna(r == 6 ? 1500 : 200, 200 + r));
    const std::string second = [&] { std::string x = R[7]; x[100] = x[100] == 'A' ? 'C' : 'A'; return x; }();   // copy 2 of repeat 7
    s.g.setK(kK);
    s.g.nodes.resize(s.anchors);
    auto edge = [&](size_t a, size_t b) {
        s.g.nodes[a].ends[1].push_back({static_cast<uint32_t>(b), 0});
        s.g.nodes[b].ends[0].push_back({static_cast<uint32_t>(a), 1});
    };
    auto node = [&](const std::string& q, double depth) {
        s.g.nodes.emplace_back();
        s.g.nodes.back().seq = q;
        s.g.nodes.back().coverage = depth;
        return s.g.nodes.size() - 1;
    };
    std::vector<size_t> in(8), out(8);                 // first and last unitig of every repeat
    for (size_t r = 0; r < 7; ++r) in[r] = out[r] = node(R[r], 80);
    in[7] = node(R[7].substr(0, 100), 80);             // the base at 100 splits repeat 7
    out[7] = node(R[7].substr(101), 80);
    const size_t v1 = node(R[7].substr(100 - kOv, 2 * kOv + 1), 40), v2 = node(second.substr(100 - kOv, 2 * kOv + 1), 40);
    for (const size_t v : {v1, v2}) { edge(in[7], v); edge(v, out[7]); }
    size_t seen7 = 0;
    for (size_t i = 0; i < s.anchors; ++i) {
        std::string q = A[i];
        if (i > 0) { const std::string& b = R[static_cast<size_t>(s.order[i - 1])]; q = b.substr(b.size() - kOv) + q; }
        if (i + 1 < s.anchors) q += R[static_cast<size_t>(s.order[i])].substr(0, kOv);
        s.g.nodes[i].seq = q;
        s.g.nodes[i].coverage = 40;
        s.genome += A[i];
        if (i + 1 == s.anchors) break;
        const size_t r = static_cast<size_t>(s.order[i]);
        edge(i, in[r]);
        if (r == 7) {
            const size_t v = seen7++ ? v2 : v1;
            s.way.push_back({in[7] << 1, v << 1, out[7] << 1});
            s.genome += seen7 == 2 ? second : R[7];
        } else {
            s.way.push_back({in[r] << 1});
            s.genome += R[r];
        }
    }
    for (size_t i = 1; i < s.anchors; ++i) edge(out[static_cast<size_t>(s.order[i - 1])], i);
    std::mt19937 rng(9);
    for (size_t p = 0; p + 650 <= s.genome.size(); p += 6) {
        const size_t f = 450 + rng() % 200;
        Pair q{s.genome.substr(p, 100), rc(s.genome.substr(p + f - 100, 100))};
        if (rng() % 2) std::swap(q.first, q.second);
        s.pairs.push_back(q);
    }
    return s;
}

struct Index {
    std::map<ts::Kmer, std::vector<std::array<uint32_t, 3>>> at;
    explicit Index(const ts::UnitigGraph& g) {
        for (uint32_t u = 0; u < g.nodes.size(); ++u) {
            ts::Kmer f = 0, r = 0;
            const std::string& s = g.nodes[u].seq;
            for (size_t i = 0; i < s.size(); ++i) {
                f = ts::pushBack(f, ts::baseCode(s[i]), kK);
                r = ts::pushFrontRc(r, ts::baseCode(s[i]), kK);
                if (i + 1 >= kK) at[std::min(f, r)].push_back({u, static_cast<uint32_t>(i + 1 - kK), f < r ? 0u : 1u});
            }
        }
    }
    bool operator()(const ts::Kmer& c, uint32_t& u, uint32_t& pos, int& strand) const {
        const auto it = at.find(c);
        if (it == at.end() || it->second.size() != 1) return false;
        u = it->second[0][0]; pos = it->second[0][1]; strand = static_cast<int>(it->second[0][2]);
        return true;
    }
};

// The stretches of anchors and repeats a set of chains spells, as "0+17+1+ ..." in the genome's direction.
std::set<std::string> names(const Chains& chains) {
    std::set<std::string> out;
    for (std::vector<uint64_t> c : chains) {
        if (c.empty()) continue;
        if (c.front() & 1) { std::reverse(c.begin(), c.end()); for (uint64_t& o : c) o ^= 1; }
        std::string s;
        for (const uint64_t o : c) s += std::to_string(o >> 1) + ((o & 1) ? "- " : "+ ");
        out.insert(s);
    }
    return out;
}

struct Ran { Chains chains; std::vector<Port> open; std::string log; };
Ran go(const Small& s, const ts::SequenceStore& reads, const Index& index, Chains chains, int mode, int threads, uint32_t shallow = UINT32_MAX) {
    ts::rjoint::Input in;
    in.graph = &s.g;
    in.reads = &reads;
    in.threads = threads;
    in.word = kK;
    in.lookup = [&](const ts::Kmer& c, uint32_t& u, uint32_t& p, int& st) { return index(c, u, p, st); };
    in.anchor.assign(s.g.nodes.size(), 0);
    std::fill(in.anchor.begin(), in.anchor.begin() + static_cast<std::ptrdiff_t>(s.anchors), 1);
    in.seed = in.anchor;
    if (shallow != UINT32_MAX) in.seed[shallow] = 1;   // a repeat the resolver took for a unitig that occurs once
    in.mode = mode;
    Ran r;
    StderrCapture cap;
    cap.start();
    r.open = ts::rjoint::run(in, chains);
    r.log = cap.stop();
    r.chains = std::move(chains);
    if (std::getenv("V3R_DUMP_LOG")) std::printf("%s", r.log.c_str());
    return r;
}

// The chains of the genome, cut after every anchor in `cuts`; the repeat there belongs to no chain.
Chains expected(const Small& s, const std::set<size_t>& cuts) {
    Chains out(1);
    for (size_t i = 0; i < s.anchors; ++i) {
        out.back().push_back(static_cast<uint64_t>(i) << 1);
        if (i + 1 == s.anchors) break;
        if (cuts.count(i)) out.emplace_back();
        else out.back().insert(out.back().end(), s.way[i].begin(), s.way[i].end());
    }
    return out;
}

void tablesAndChains(const Small& s, const ts::SequenceStore& reads) {
    const Index index(s.g);
    Chains alone;
    for (size_t i = 0; i < s.anchors; ++i) alone.push_back({static_cast<uint64_t>(i) << 1});
    alone[3][0] ^= 1;                                  // a chain may be stored the other way round
    std::set<size_t> tooLong;
    for (size_t i = 0; i < s.order.size(); ++i) if (s.order[i] == 6) tooLong.insert(i);

    const Ran on = go(s, reads, index, alone, 1, 1);
    expect(names(on.chains) == names(expected(s, tooLong)), "all repeats a fragment can cross are joined, each copy with its own bases; the long one stays open");
    expect(on.open.empty(), "no contradiction: no end is closed to the scaffolder");
    const auto result = lines(on.log, "[repeat-joint-result]");
    expect(result.size() == 1 && field(result[0], "joined") == 14 && field(result[0], "contradicted") == 0 && field(result[0], "open") == 2,
           "one result line: 14 joined, 0 contradicted, 2 open");
    expect(lines(on.log, "[repeat-joint-pair]").size() == 16, "one line per entrance");
    bool votes = false;
    for (const auto& l : lines(on.log, "[repeat-joint-pair]")) votes |= l.find("routes=2 by=reads") != std::string::npos;
    expect(votes, "the two ways through the repeat with the odd base are told apart by reads of that place");

    const Ran four = go(s, reads, index, alone, 1, 4);
    expect(four.chains == on.chains && four.log == on.log, "1 and 4 threads give the same chains and the same lines");

    const uint32_t shallow = static_cast<uint32_t>(s.way[2][0] >> 1);
    Chains withShallow = alone;
    withShallow.push_back({static_cast<uint64_t>(shallow) << 1});
    const Ran twice = go(s, reads, index, withShallow, 1, 1, shallow);
    expect(names(twice.chains) == names(on.chains), "a repeat that was a chain of its own is taken in at both of its places");

    Chains hanging = alone;                            // ... or hung at the end of the later place
    hanging[8].push_back(static_cast<uint64_t>(shallow) << 1);
    const Ran later = go(s, reads, index, hanging, 1, 1, shallow);
    expect(names(later.chains) == names(on.chains), "a join waits until the unitig it needs lies between two anchors");

    // The resolver had joined anchors 7 and 8 with the bases of the other copy.
    Chains other = alone;
    other[7] = {7u << 1, s.way[13][0], s.way[13][1], s.way[13][2], 8u << 1};
    other[8].clear();
    const Ran way = go(s, reads, index, other, 1, 1);
    expect(names(way.chains) == names(on.chains), "a join made with the bases of the other copy gets its own bases");
    const auto r3 = lines(way.log, "[repeat-joint-result]");
    expect(r3.size() == 1 && field(r3[0], "otherWay") == 1 && field(r3[0], "same") == 1 && field(r3[0], "joined") == 13, "1 way is replaced, 13 joins are made");

    const Ran quiet = go(s, reads, index, alone, 2, 1);
    expect(quiet.chains == alone && quiet.open.empty(), "mode 2 changes no chain");
    expect(lines(quiet.log, "[repeat-joint-pair]") == lines(on.log, "[repeat-joint-pair]"), "mode 2 writes the same decisions");

    // The resolver had crossed the two copies of repeat 0 (after anchor 0 and after anchor 9).
    Chains wrong = alone;
    wrong[0] = {0, s.way[0][0], 10u << 1};
    wrong[10].clear();
    const Ran cut = go(s, reads, index, wrong, 1, 1);
    std::set<size_t> gaps = tooLong;
    gaps.insert(0);
    gaps.insert(9);
    expect(names(cut.chains) == names(expected(s, gaps)), "a join that contradicts a safe pair is taken apart, and the safe pair is not made there either");
    const std::set<Port> open(cut.open.begin(), cut.open.end());
    using ts::rjoint::port;
    expect(open == std::set<Port>{port(0, 1), port(1, 0), port(9, 1), port(10, 0)}, "the four ends are closed to the scaffolder");
    const auto r2 = lines(cut.log, "[repeat-joint-result]");
    expect(r2.size() == 1 && field(r2[0], "contradicted") == 2 && field(r2[0], "joined") == 12, "2 contradictions are counted, 12 other joins are made");
    const Ran logged = go(s, reads, index, wrong, 2, 1);
    expect(logged.chains == wrong && logged.open.empty(), "mode 2 leaves the contradicted join alone");
}

// Libraries and graphs that give the stage nothing to do, or only a part of its evidence.
void oddInputs(const Small& s, const ts::SequenceStore& reads) {
    Small lone;
    lone.g.setK(kK);
    lone.g.nodes.resize(1);
    lone.g.nodes[0].seq = dna(3000, 77);
    lone.g.nodes[0].coverage = 40;
    lone.anchors = 1;
    const Ran r = go(lone, reads, Index(lone.g), {{0}}, 1, 2);
    expect(r.chains == Chains{{0}} && r.open.empty(), "a graph without repeats is left alone");

    Chains alone;
    for (size_t i = 0; i < s.anchors; ++i) alone.push_back({static_cast<uint64_t>(i) << 1});
    const Index index(s.g);
    const Ran none = go(s, store({}, "joint-none"), index, alone, 1, 2);
    expect(none.chains == alone, "without reads nothing is joined");

    // Single 400 bp reads only: they cross the short repeats by themselves.
    std::vector<Pair> single;
    for (size_t p = 0; p + 400 <= s.genome.size(); p += 12) single.push_back({s.genome.substr(p, 400), "A"});
    const Ran cross = go(s, store(single, "joint-single"), index, alone, 1, 2);
    std::set<std::string> pieces;
    const std::set<std::string> now = names(cross.chains);
    std::string all;
    for (size_t i = 0; i < s.anchors; ++i) {
        all += std::to_string(i) + "+ ";
        if (i + 1 < s.anchors) for (const uint64_t o : s.way[i]) all += std::to_string(o >> 1) + "+ ";
    }
    bool right = true;
    for (const std::string& c : now) right &= (" " + all).find(" " + c) != std::string::npos;
    std::printf("single reads only: %zu chains from %zu\n", now.size(), alone.size());
    expect(right && now.size() == 3, "single reads alone: every repeat a read can cross is joined, and right");
}

// One molecule is one observation, whatever it is asked: which ends belong together, which way lies between them,
// and whether there is any evidence at all.
std::string part(const std::string& row, const std::string& key) {      // the value of " key=value "
    const size_t at = row.find(" " + key + "=");
    if (at == std::string::npos) return "";
    const size_t from = at + key.size() + 2;
    return row.substr(from, row.find(' ', from) - from);
}
std::string rowOf(const Ran& r, const std::string& from) {
    for (const auto& l : lines(r.log, "[repeat-joint-pair]")) if (part(l, "from") == from) return l;
    return "";
}
size_t repeatAfter(const Small& s, size_t i) {                          // where the repeat after anchor i starts in the genome
    size_t at = (i + 1) * 6000;
    for (size_t j = 0; j < i; ++j) at += s.order[j] == 6 ? 1500 : 200;
    return at;
}

void moleculesCount(const Small& s, const ts::SequenceStore& reads) {
    const Index index(s.g);
    Chains alone;
    for (size_t i = 0; i < s.anchors; ++i) alone.push_back({static_cast<uint64_t>(i) << 1});

    // Every fragment read three times, once with reads 1 and 2 swapped: the evidence is that of one time.
    std::vector<Pair> thrice;
    for (const Pair& p : s.pairs) { thrice.push_back(p); thrice.push_back({p.second, p.first}); thrice.push_back(p); }
    const Ran once = go(s, reads, index, alone, 1, 2), more = go(s, store(thrice, "joint-thrice"), index, alone, 1, 3);
    const auto a = lines(once.log, "[repeat-joint-pair]"), b = lines(more.log, "[repeat-joint-pair]");
    bool counts = a.size() == b.size(), votes = counts;
    for (size_t i = 0; i < a.size() && counts; ++i) counts = part(a[i], "counts") == part(b[i], "counts");
    for (size_t i = 0; i < a.size() && votes; ++i) votes = part(a[i], "votes") == part(b[i], "votes");
    expect(counts, "copies of a molecule add nothing to the counts of a pair of ends");
    expect(votes, "copies of a molecule add no vote for a way through the repeat");

    // Only one fragment covers the odd base of repeat 7. Its two reads both cross from anchor to anchor.
    const size_t odd1 = repeatAfter(s, 7) + 100, odd2 = repeatAfter(s, 13) + 100;
    std::vector<Pair> few;
    for (size_t p = 0; p + 650 <= s.genome.size(); p += 6) {
        const size_t f = 450 + (p * 7) % 200;
        bool covers = false;
        for (const size_t m : {odd1, odd2}) covers |= (p <= m && m < p + 100) || (p + f - 100 <= m && m < p + f);
        if (!covers) few.push_back({s.genome.substr(p, 100), rc(s.genome.substr(p + f - 100, 100))});
    }
    const size_t q = repeatAfter(s, 7) - 40;
    few.push_back({s.genome.substr(q, 270), rc(s.genome.substr(q + 10, 270))});
    const std::string lone = rowOf(go(s, store(few, "joint-lone"), index, alone, 1, 2), "7R");
    std::printf("one fragment across the odd base: votes=%s by=%s\n", part(lone, "votes").c_str(), part(lone, "by").c_str());
    expect(part(lone, "to") == "8L" && part(lone, "by") == "none", "one fragment does not choose the way through a repeat (3 are asked for)");

    // The copy after anchor 2 has 25 bases more than the graph shows; six long reads cross it and show them.
    std::string longer = s.genome;
    longer.insert(repeatAfter(s, 2) + 100, dna(25, 777));
    std::vector<Pair> lib;
    for (size_t p = 0; p + 650 <= longer.size(); p += 6) {
        const size_t f = 450 + (p * 7) % 200;
        lib.push_back({longer.substr(p, 100), rc(longer.substr(p + f - 100, 100))});
    }
    for (size_t i = 0; i < 6; ++i) { const size_t p = repeatAfter(s, 2) - 40 - 3 * i; lib.push_back({longer.substr(p, 330), rc(longer.substr(p + 400, 100))}); }
    const Ran miss = go(s, store(lib, "joint-longer"), index, alone, 1, 2);
    std::printf("reads longer than the way: gaps=%s len=%s action=%s\n", part(rowOf(miss, "2R"), "gaps").c_str(), part(rowOf(miss, "2R"), "len").c_str(),
                part(rowOf(miss, "2R"), "action").c_str());
    expect(part(rowOf(miss, "2R"), "action") != "join", "a way that is shorter than the reads across it say is not written");

    // The solver: a very deep library (fragments arrive sorted by length), and an entrance nobody saw.
    using namespace ts::rjoint;
    std::mt19937 rng(7);
    draws::normal_distribution<double> length(300, 90);
    auto one = [&](int minimum) { int v = 0; while (v < minimum || v < 60) v = static_cast<int>(length(rng)); return v; };
    std::vector<int> known;
    for (int i = 0; i < 20000; ++i) known.push_back(one(60));
    std::vector<Repeat> deep;
    for (int t = 0; t < 10; ++t) {
        Repeat r{2, 150, {}};
        for (int i = 0; i < 2; ++i) {
            std::vector<int> l;
            for (int n = 0; n < 2500; ++n) l.push_back(one(150));
            std::sort(l.begin(), l.end());
            for (const int x : l) r.fragments.push_back({i, i, x});
        }
        for (int n = 0; n < 5; ++n) r.fragments.push_back({0, 1, one(150)});
        deep.push_back(r);
    }
    int right = 0;
    for (const auto& r : resolveRepeats(deep, known)) for (int i = 0; i < 2; ++i) right += r[static_cast<size_t>(i)].exit == i;
    std::printf("2500 fragments per connection: %d of 20 answered\n", right);
    expect(right == 20, "solver: more than 2000 fragments for a connection do not hide it");

    // 300 clean repeats, then one that hardly any fragment can cross: entrance 0 has three, entrance 1 has none.
    std::vector<Repeat> many;
    std::mt19937 pick(101), draw(7);
    auto len = [&](int minimum) { int v = 0; while (v < minimum || v < 60) v = static_cast<int>(length(draw)); return v; };
    length.reset();
    std::vector<int> seen;
    for (int i = 0; i < 20000; ++i) seen.push_back(len(60));
    for (int t = 0; t < 300; ++t) {
        const int tl = 80 + static_cast<int>(pick() % 300);
        double mean = 0;
        for (const int x : seen) mean += std::max(0, x - tl);
        Repeat r{2, tl, {}};
        for (int i = 0; i < 2; ++i) {
            draws::poisson_distribution<int> number(.1 * mean / static_cast<double>(seen.size()));
            for (int n = number(pick); n > 0; --n) r.fragments.push_back({i, i, len(tl)});
        }
        if (pick() % 100 < 2) r.fragments.push_back({0, 1, len(tl)});
        many.push_back(r);
    }
    bool bare = false;
    for (const int tl : {430, 460, 480, 500}) {
        std::vector<Repeat> all = many;
        Repeat r{2, tl, {}};
        for (int n = 0; n < 3; ++n) r.fragments.push_back({0, 0, len(tl)});
        all.push_back(r);
        const auto a = resolveRepeats(all, seen);
        std::printf("repeat of %d: entrance without a fragment gets exit %d, p=%.5f\n", tl, a.back()[1].exit, a.back()[1].probability);
        bare |= a.back()[1].exit >= 0;
    }
    expect(!bare, "solver: an entrance without any fragment is not joined because the other exit is taken");
}

struct Out { std::vector<std::string> seqs; std::string log; };
Out resolver(const Small& s, const ts::SequenceStore& reads, const char* value, int threads) {
    releaseDefaults();
    setFlag("TESSERACT_MIN_FALLBACK_DEST", "1000000000");          // no join on depth alone
    setFlag("TESSERACT_REPEAT_JOINT", value);
    ts::UnitigGraph g = s.g;
    Out o;
    StderrCapture cap;
    cap.start();
    ts::PairedResolver r(g, reads, threads, 100000, 2.0, 0.10);     // so many links asked for that the old rounds join nothing
    r.setScaffolding(false);
    r.buildSupport();
    std::vector<double> cov;
    r.resolve(o.seqs, cov);
    o.log = cap.stop();
    setFlag("TESSERACT_REPEAT_JOINT", nullptr);
    if (std::getenv("V3R_DUMP_LOG")) std::printf("%s", o.log.c_str());
    return o;
}

void hook(const Small& s, const ts::SequenceStore& reads) {
    const Out unset = resolver(s, reads, nullptr, 1), off = resolver(s, reads, "0", 1), quiet = resolver(s, reads, "2", 1);
    const Out on = resolver(s, reads, "1", 1), on3 = resolver(s, reads, "1", 3);
    expect(lines(unset.log, "[repeat-joint").empty() && lines(off.log, "[repeat-joint").empty(), "switch off: no line");
    expect(unset.seqs == off.seqs && unset.seqs == quiet.seqs, "switch 0 and 2: the sequences of the unset switch");
    expect(lines(quiet.log, "[repeat-joint-result]").size() == 1, "switch 2 writes its decisions");
    expect(on.seqs == on3.seqs, "switch 1: 1 and 3 threads give the same sequences");
    size_t inGenome = 0, longest = 0, before = 0;
    for (const std::string& q : on.seqs) {
        const bool in = s.genome.find(q) != std::string::npos || s.genome.find(rc(q)) != std::string::npos;
        inGenome += in;
        longest = std::max(longest, q.size());
    }
    for (const std::string& q : unset.seqs) before = std::max(before, q.size());
    expect(inGenome == on.seqs.size(), "switch 1: every sequence is a piece of the genome, base by base");
    std::printf("longest sequence: %zu without, %zu with\n", before, longest);
    expect(before < 9000 && longest > 50000, "switch 1: the longest sequence grows from one anchor with its repeats to the stretch between the long repeats");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    solverAlone();
    const Small s = makeSmall();
    const ts::SequenceStore reads = store(s.pairs, "joint");
    tablesAndChains(s, reads);
    oddInputs(s, reads);
    moleculesCount(s, reads);
    hook(s, reads);
    return finish("test_repeat_joint");
}
