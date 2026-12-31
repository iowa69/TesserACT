// The whole way through a shared piece (src/whole_way), on drawn samples:
//   1. how many fragments hold both arms of a way: as reckoned and as counted;
//   2. a chance of 0.99 is right 99 times in 100, where fragments reach from arm to arm and where none does, in a sample with even depths and in one whose depths mislead;
//   3. from the graph and the fragments: the same with every number of threads and with every piece and contig turned round;
//   4. joins that change the strain are given up, right ones stay; a contig that is the shared piece alone is seen from both of its joins; the other pairing is written where it is sure; a letter between two shared
//      pieces is exchanged and its join stands; nothing is said where nothing is known.
#include <map>
#include <set>

#include "end_samples.h"
#include "steady_draws.h"
#include "whole_way.h"

using namespace samples;
using namespace ts::wholeway;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const string& what) { ++checks; if (!ok) { ++failed; std::printf("  FAILED %s\n", what.c_str()); } }

int poisson(std::mt19937& r, double m) {                      // few: the exact way; many: a bell curve is near enough
    if (m > 60) { draws::normal_distribution<double> n(m, std::sqrt(m)); return std::max(0, static_cast<int>(std::lround(n(r)))); }
    draws::uniform_real_distribution<double> u(0, 1);
    double p = std::exp(-m), x = u(r);
    int n = 0;
    while (x > p && n < 1000) { x -= p; p *= m / ++n; }
    return n;
}

struct Drawn { Seen seen; std::array<bool, kWays> walked{}; };
// Pieces with two strains or more; `far`: the share out of the reach of fragments; `lies`: the share of arms that show half of their depth.
vector<Drawn> draw(size_t n, double three, double far, double lies, unsigned seed) {
    std::mt19937 r(seed);
    draws::uniform_real_distribution<double> u(0, 1);
    draws::normal_distribution<double> wander(0, 0.05);
    vector<Drawn> out(n);
    for (Drawn& d : out) {
        const bool pairing = u(r) < 0.5;
        d.walked = pairing ? std::array<bool, kWays>{{true, false, false, true}} : std::array<bool, kWays>{{false, true, true, false}};
        if (u(r) < three) d.walked[pairing ? (u(r) < 0.5 ? 1 : 2) : (u(r) < 0.5 ? 0 : 3)] = true;
        std::array<double, kArms> depth{};
        const double reach = u(r) < far ? 0 : 0.2 + 0.8 * u(r);
        for (size_t w = 0; w < kWays; ++w) {
            const double deep = d.walked[w] ? 2 * std::exp(u(r) * std::log(40.0)) : 0;
            depth[w / 2] += deep;
            depth[2 + w % 2] += deep;
            d.seen.expected[w] = reach;
            d.seen.fragments[w] = d.walked[w] ? poisson(r, deep * reach) : u(r) < 0.01 ? 1 : 0;
        }
        for (size_t a = 0; a < kArms; ++a) {
            d.seen.places[a] = 150 + 450 * u(r);
            const double shown = depth[a] * std::exp(wander(r)) * (u(r) < lies ? 0.5 : 1);
            d.seen.reads[a] = poisson(r, shown * d.seen.places[a] / 150);
        }
    }
    return out;
}

void chances(const char* name, double three, double far, double lies, double most) {
    const vector<Drawn> d = draw(6000, three, far, lies, 11);
    vector<Seen> seen;
    for (const Drawn& x : d) seen.push_back(x.seen);
    Strains s;
    s.learn(seen, 150, 2);
    struct Class { double said = 0, right = 0, n = 0; };
    std::array<Class, 5> c[2];
    for (const Drawn& x : d) {
        const auto p = s.chance(x.seen);
        for (size_t w = 0; w < kWays; ++w) {
            Class& k = c[x.seen.expected[w] > 0][p[w] < 0.2 ? 0 : p[w] < 0.5 ? 1 : p[w] < 0.9 ? 2 : p[w] < 0.99 ? 3 : 4];
            k.said += p[w];
            k.right += x.walked[w];
            k.n += 1;
        }
    }
    std::printf("  %-28s strains %.2f %.2f %.2f, stray %.3f, yield %.2f, uneven %.4f\n", name, s.common[0], s.common[1], s.common[2], s.stray, s.yield, s.uneven);
    for (int near = 0; near < 2; ++near) {
        std::printf("    %s", near ? "fragments reach:   " : "out of their reach:");
        for (const Class& k : c[near]) if (k.n > 0) std::printf("  said %.3f right %.3f of %.0f", k.said / k.n, k.right / k.n, k.n);
        std::printf("\n");
        const Class& top = c[near][4];
        if (top.n > 0) expect(1 - top.right / top.n <= most, string(name) + (near ? ", fragments reach" : ", out of reach") + ": 0.99 is right 99 times in 100");
        const Class& low = c[near][0];
        if (low.n > 0) expect(low.right / low.n < 0.25, string(name) + ": what is unlikely is rarely so");
    }
    expect(c[1][4].n > 5000, string(name) + ": where fragments reach most ways are known");
}

// ---- in the graph ----
struct Built { Raw raw; vector<Decision> right, wrong; vector<string> genomes; };
int end(const Raw& r, const string& name, bool behind) { return 2 * static_cast<int>(std::find(r.names.begin(), r.names.end(), name) - r.names.begin()) + behind; }

// Pieces of `length` letters, each with two strains of these depths; the arms are contigs. The even ones are the other way round in the graph.
Built build(size_t n, int length, double deep, double thin, unsigned seed, bool alone = false) {
    std::mt19937 r(seed);
    draws::uniform_real_distribution<double> u(0, 1);
    Built b;
    b.raw.graph.overlap = kOverlap;
    b.raw.seed = seed;
    for (size_t i = 0; i < n; ++i) {
        const string id = std::to_string(i), middle = random(r, length), head = middle.substr(0, kOverlap), tail = middle.substr(middle.size() - kOverlap);
        string arm[4];
        for (int a = 0; a < 4; ++a) arm[a] = random(r, 700);
        for (const int a : {0, 1}) if (arm[a].back() == arm[1 - a].back()) arm[a].back() = arm[a].back() == 'A' ? 'C' : 'A';
        if (arm[2][0] == arm[3][0]) arm[3][0] = arm[2][0] == 'A' ? 'C' : 'A';
        const double share = 0.8 + 0.4 * u(r);
        for (const int k : {0, 1}) {                          // the strains go on beyond their arms; fewer places of a molecule can begin a fragment than it has letters
            b.raw.genomes.push_back(random(r, 1000) + arm[k] + middle + arm[2 + k] + random(r, 1000));
            const double n = static_cast<double>(b.raw.genomes.back().size());
            b.raw.depth.push_back((k ? thin : deep) * share * (n - b.raw.insert) / n);
        }
        const bool turned = i % 2 == 0;
        b.raw.piece("P" + id, turned ? rc(middle) : middle);
        for (int a = 0; a < 4; ++a) {
            const string t = a < 2 ? arm[a] + head : tail + arm[a], name = "A" + id + "_" + std::to_string(a);
            b.raw.contig(name, t);
            b.raw.piece(name, t);
            if (a < 2) b.raw.link(name + "+", "P" + id + (turned ? "-" : "+"));
            else b.raw.link("P" + id + (turned ? "-" : "+"), name + "+");
        }
        if (alone) b.raw.contig("P" + id, middle);
    }
    b.raw.chromosome(40);
    for (size_t i = 0; i < n; ++i) for (const int in : {0, 1}) {
        const string id = "A" + std::to_string(i) + "_";
        Decision d;
        d.kind = Decision::Join;
        d.p = 0.999;
        d.walked = true;
        d.a = end(b.raw, id + std::to_string(in), true);
        const auto to = [&](int out) { return end(b.raw, id + std::to_string(2 + out), false); };
        const int p = b.raw.segment.at("P" + std::to_string(i));
        Decision w = d;
        if (alone) continue;
        d.walk = w.walk = {2 * p + (i % 2 == 0)};
        d.b = to(in);
        w.b = to(1 - in);
        b.right.push_back(d);
        b.wrong.push_back(w);
    }
    return b;
}
Fragments of(const std::shared_ptr<vector<Pair>>& pairs) {
    return [pairs](const Take& take) { for (const Pair& p : *pairs) take(p.seq[0], p.seq[1], 0); };
}
// Joins that are claimed: not those that are only written for their text, and opened again.
size_t left(const Answer& a) { size_t n = 0; for (const Decision& d : a.d) n += d.kind == Decision::Join && d.open.empty(); return n; }

// Joins of this list, told from whichever side.
size_t among(const Answer& a, const vector<Decision>& list) {
    std::set<std::pair<int, int>> pairs;
    for (const Decision& d : list) { pairs.insert({d.a, d.b}); pairs.insert({d.b, d.a}); }
    size_t n = 0;
    for (const Decision& d : a.d) n += d.kind == Decision::Join && d.open.empty() && pairs.count({d.a, d.b});
    return n;
}

void graph(const char* name, int length, double deep, double thin, double least, double most) {
    Built b = build(200, length, deep, thin, 5);
    const auto pairs = b.raw.sequence();
    const State s = state(b.raw, pairs, 2);
    for (vector<Decision>* v : {&b.right, &b.wrong}) for (Decision& d : *v) {
        Decision t;
        expect(byWalk(s, d.a, d.b, d.walk, t), "the join can be written");
        d.text = t.text;
    }
    const vector<Piece> pieces = piecesOf(s);
    expect(pieces.size() == 200, "every piece with two arms on each side is found");
    double readLength = 0;
    const vector<Seen> seen = see(s, pieces, of(pairs), 1, &readLength), again = see(s, pieces, of(pairs), 3, &readLength);
    double reads = 0, want = 0, fragments = 0, thought = 0, stray = 0;
    bool same = readLength == 150;
    for (size_t i = 0; i < seen.size(); ++i) {
        same &= seen[i].reads == again[i].reads && seen[i].fragments == again[i].fragments && seen[i].expected == again[i].expected && seen[i].places == again[i].places;
        for (size_t w = 0; w < kWays; ++w) {
            const double d = std::min(seen[i].reads[w / 2] * 150 / seen[i].places[w / 2], seen[i].reads[2 + w % 2] * 150 / seen[i].places[2 + w % 2]);
            const auto nameOf = [&](size_t a) { for (const auto& x : b.raw.segment) if (x.second == pieces[i].arm[a] >> 1) return x.first.back() - '0'; return -1; };
            if (nameOf(w / 2) % 2 == nameOf(2 + w % 2) % 2) { fragments += seen[i].fragments[w]; thought += seen[i].expected[w] * d; }
            else stray += seen[i].fragments[w];
        }
        for (size_t a = 0; a < kArms; ++a) { reads += seen[i].reads[a] * 150 / seen[i].places[a]; want += (deep + thin) / 2; }
    }
    std::printf("  %-34s depth of the arms %.3f of what was drawn; fragments on the ways %.0f, reckoned %.0f, on others %.0f\n", name, reads / want, fragments, thought, stray);
    expect(same, "the same with every number of threads");
    expect(std::fabs(reads / want - 1) < 0.08, "the depth of an arm is that of its strain");
    expect(std::fabs(fragments - thought) < 0.12 * thought + 5, "as many fragments as reckoned");
    expect(stray <= 0.002 * fragments + 1, "none on the other ways");
    Setting how;
    how.act = true;
    Answer right, wrong;
    right.d = b.right;
    wrong.d = b.wrong;
    const Stats x = check(s, right, of(pairs), how), y = check(s, wrong, of(pairs), how);
    const double kept = static_cast<double>(left(right)) / static_cast<double>(b.right.size()), passed = static_cast<double>(among(wrong, b.wrong)) / static_cast<double>(b.wrong.size());
    std::printf("  %-34s right joins that stand %.3f, wrong ones %.3f\n", "", kept, passed);
    expect(x.asked == b.right.size() && y.asked == b.wrong.size(), "every join over a piece is asked");
    expect(kept >= least, string(name) + ": right joins stand");
    expect(passed <= most, string(name) + ": wrong joins do not");
    size_t open = 0;
    for (const Decision& d : wrong.d) open += d.kind == Decision::Open;
    expect(open == 2 * (b.wrong.size() - left(wrong) - y.parted), "a join that is given up leaves two open ends, but for those that are joined the other way, or parted behind the piece");
    std::printf("  %-34s given up %zu, of them %zu with their text, %zu joined the other way\n", "", y.refused, y.parted, y.instead);
    expect(y.refused == b.wrong.size() - among(wrong, b.wrong) && (y.instead > 0 || y.parted == y.refused), "what is given up keeps its text");
    size_t whole = 0;
    for (const Decision& d : wrong.d) {
        if (d.open.empty()) continue;
        const auto text = [&](int e, bool out) { const string& c = s.contigs[static_cast<size_t>(e >> 1)].seq; return ((e & 1) != 0) == out ? c : rc(c); };
        const string from = text(d.a, true) + d.text.substr(0, static_cast<size_t>(d.open[0])), to = d.text.substr(static_cast<size_t>(d.open[0])) + text(d.b, false);
        const string id = s.contigs[static_cast<size_t>(d.a >> 1)].name.substr(1), piece = b.raw.graph.seq[static_cast<size_t>(b.raw.segment.at("P" + id.substr(0, id.find('_'))))];
        const auto stands = [&](const string& t) { for (const string& g : b.raw.genomes) if (g.find(t) != string::npos || g.find(rc(t)) != string::npos) return true; return false; };
const auto endsWith = [&](const string& x) { const string t = x.substr(0, x.size() - static_cast<size_t>(kOverlap)); return from.size() >= t.size() && from.compare(from.size() - t.size(), t.size(), t) == 0; };
        const bool ends = endsWith(piece) || endsWith(rc(piece));      // but for the letters that the next contig begins with
        whole += d.open.size() == 1 && ends && stands(from) && stands(to);
    }
    expect(whole == y.parted, "both parts stand in a genome, and the first one has the piece");
    expect(among(wrong, b.right) == y.instead && left(wrong) == among(wrong, b.wrong) + y.instead && x.instead == 0, "the other pairing is the right one");
    std::printf("  %-34s joined the other way %.3f\n", "", static_cast<double>(y.instead) / static_cast<double>(b.wrong.size()));
    expect(y.instead >= static_cast<size_t>(least * 0.95 * static_cast<double>(b.wrong.size())) && (deep != thin || fragments > 0 || y.instead == 0), string(name) + ": the other pairing is written where it is sure");
    how.act = false;
    Answer log;
    log.d = b.wrong;
    expect(check(s, log, of(pairs), how).refused == y.refused && left(log) == b.wrong.size(), "the log alone changes nothing");
}

void alone() {                                                // the shared piece is a contig of its own, joined on both sides
    Built b = build(150, 100, 30, 12, 9, true);
    const auto pairs = b.raw.sequence();
    const State s = state(b.raw, pairs, 2);
    for (const bool wrong : {false, true}) {
        Answer a;
        for (size_t i = 0; i < 150; ++i) {
            const string id = std::to_string(i);
            Decision in, out;
            in.kind = out.kind = Decision::Join;
            in.p = out.p = 0.999;
            in.walked = out.walked = true;
            in.a = end(b.raw, "A" + id + "_0", true);
            in.b = end(b.raw, "P" + id, false);
            out.a = end(b.raw, "A" + id + (wrong ? "_3" : "_2"), false);      // told from the other side
            out.b = end(b.raw, "P" + id, true);
            a.d.push_back(in);
            a.d.push_back(out);
        }
        Setting how;
        how.act = true;
        const Stats x = check(s, a, of(pairs), how);
        std::printf("  a contig that is the piece alone, %s: %zu of %zu joins stand\n", wrong ? "wrong" : "right", left(a), size_t{300});
        expect(x.asked == 300, "both joins of the piece are asked");
        expect(wrong ? left(a) == 0 : left(a) >= 290, "both joins of a piece stand or fall together");
    }
}

// An arm whose every word of 31 letters stands elsewhere, too: its depth is that of the graph, in whatever units.
void noOwnWords() {
    Built b = build(150, 100, 30, 12, 11);
    for (const auto& x : std::map<string, int>(b.raw.segment)) {
        const bool arm = x.first[0] == 'A';
        b.raw.graph.depth[static_cast<size_t>(x.second)] = 0.3 * (!arm ? 42 : (x.first.back() - '0') % 2 ? 12 : 30);
        if (!arm || x.first.back() != '0') continue;
        for (const size_t from : {0, 20, 40}) {
            string t = b.raw.graph.seq[static_cast<size_t>(x.second)];
            for (size_t q = from; q < t.size(); q += 60) t[q] = t[q] == 'A' ? 'C' : 'A';
            b.raw.piece("decoy" + x.first + "_" + std::to_string(from), t);
        }
    }
    const auto pairs = b.raw.sequence();
    const State s = state(b.raw, pairs, 2);
    double readLength = 0;
    size_t none = 0;
    double sum = 0;
    for (const Seen& x : see(s, piecesOf(s), of(pairs), 2, &readLength)) {
        size_t way = 0;
        for (const double e : x.expected) way += e == 0;
        none += way == 2;
        sum += std::max(x.reads[0] * readLength / x.places[0], x.reads[1] * readLength / x.places[1]);
    }
    expect(none == 150, "no fragment is expected from an arm without words of its own");
    expect(std::fabs(sum / 150 - 30) < 3, "its depth in reads");
    Setting how;
    how.act = true;
    Answer right, wrong;
    right.d = b.right;
    wrong.d = b.wrong;
    const Stats x = check(s, right, of(pairs), how), y = check(s, wrong, of(pairs), how);
    std::printf("  an arm without words of its own: right joins that stand %zu of %zu, wrong ones %zu; joined the other way %zu\n", left(right), b.right.size(), among(wrong, b.wrong), y.instead);
    expect(x.blind + y.blind == 0 && x.asked == b.right.size(), "all are asked");
    expect(left(right) >= b.right.size() * 9 / 10 && among(wrong, b.wrong) == 0 && among(wrong, b.right) == y.instead, "right joins stand, wrong ones do not");
}

// The other pairing, where neither, one or both of its contigs hold the piece between them: the joined text stands in a genome. An end that is joined elsewhere is left as it is, and no circle is closed.
void otherWay() {
    std::mt19937 r(33);
    Raw raw;
    raw.graph.overlap = kOverlap;
    raw.seed = 8;
    const size_t n = 160;
    for (size_t i = 0; i < n; ++i) {
        const string id = std::to_string(i), middle = random(r, 110), head = middle.substr(0, kOverlap), tail = middle.substr(middle.size() - kOverlap);
        string arm[4];
        for (string& a : arm) a = random(r, 700);
        for (const int a : {0, 1}) if (arm[a].back() == arm[1 - a].back()) arm[a].back() = arm[a].back() == 'A' ? 'C' : 'A';
        if (arm[2][0] == arm[3][0]) arm[3][0] = arm[2][0] == 'A' ? 'C' : 'A';
        for (const int k : {0, 1}) { raw.genomes.push_back(random(r, 1000) + arm[k] + middle + arm[2 + k] + random(r, 1000)); raw.depth.push_back(k ? 14 : 30); }
        const bool turned = i % 2 == 0;
        raw.piece("P" + id, turned ? rc(middle) : middle);
        const size_t kind = i % 4;                            // the piece in no contig; in 0 and 2; in both that come in; in 0 and 2, and these contigs told backwards
        for (int a = 0; a < 4; ++a) {
            const string t = a < 2 ? arm[a] + head : tail + arm[a], name = "A" + id + "_" + std::to_string(a);
            const bool holds = kind == 2 ? a < 2 : kind != 0 && a % 2 == 0;
            const string text = !holds ? t : a < 2 ? arm[a] + middle : middle + arm[a];
            raw.contig(name, kind == 3 && a % 2 == 0 ? rc(text) : text);
            raw.piece(name, t);
            if (a < 2) raw.link(name + "+", "P" + id + (turned ? "-" : "+")); else raw.link("P" + id + (turned ? "-" : "+"), name + "+");
        }
    }
    raw.chromosome(40);
    const auto pairs = raw.sequence();
    const State s = state(raw, pairs, 2);
    const auto endOf = [&](size_t i, int a) { return end(raw, "A" + std::to_string(i) + "_" + std::to_string(a), (a < 2) != (i % 4 == 3 && a % 2 == 0)); };
    const auto wrong = [&] {
        Answer x;
        for (size_t i = 0; i < n; ++i) for (const int in : {0, 1}) {
            Decision d;
            const int middle = 2 * raw.segment.at("P" + std::to_string(i)) + (i % 2 == 0);
            const vector<int> walk = i % 4 == 0 ? vector<int>{middle} : vector<int>();
            const bool ok = byWalk(s, endOf(i, in), endOf(i, 3 - in), walk, d);
            expect(ok, "the wrong join can be written");
            d.p = 0.999;
            d.walked = true;
            d.walk = walk;
            x.d.push_back(d);
        }
        return x;
    };
    Setting how;
    how.act = true;
    Answer a = wrong();
    const Stats x = check(s, a, of(pairs), how);
    string all;
    for (const string& g : raw.genomes) all += g + "#" + rc(g) + "#";
    size_t good = 0, shared = 0;
    for (const Decision& d : a.d) {
        if (d.kind != Decision::Join || !d.open.empty()) continue;
        const auto text = [&](int e, bool out) { const string& c = s.contigs[static_cast<size_t>(e >> 1)].seq; return ((e & 1) != 0) == out ? c : rc(c); };
        const string from = text(d.a, true), to = text(d.b, false);
        good += all.find(from.substr(0, from.size() - static_cast<size_t>(d.trimA)) + d.text + to.substr(static_cast<size_t>(d.trimB))) != string::npos;
        shared += d.trimB >= 110;
        expect(d.way >= how.price && d.p <= 0.999 && d.walked, "with its chance");
    }
    std::printf("  the other pairing: %zu of %zu written, %zu of them stand in a genome, %zu between contigs that both hold the piece\n", x.instead, 2 * n, good, shared);
    expect(x.refused == 2 * n, "no wrong join stands");
    expect(x.instead == left(a) && x.instead >= 2 * n * 95 / 100 && good == x.instead, "both ways of the other pairing, letter by letter");
    expect(shared >= n / 2 * 9 / 10, "one copy of a piece that both contigs hold is cut away");
    std::map<int, int> ends;
    for (const Decision& d : a.d) { ++ends[d.a]; if (d.b >= 0) ++ends[d.b]; }
    bool once = true;
    for (const auto& e : ends) once &= e.second == 1;
    expect(once && ends.size() == 4 * n, "every end is decided once");
    // The far ends of the two contigs that belong together are joined already: another join would close a circle. The rival's end is taken: nothing is written there.
    a = wrong();
    Decision taken;
    taken.kind = Decision::Join;
    taken.a = endOf(0, 0) ^ 1;
    taken.b = endOf(0, 2) ^ 1;
    a.d.push_back(taken);
    a.d.erase(a.d.begin() + 3);                               // piece 1: 1 to 2 is not joined, and 2 goes elsewhere
    taken.a = endOf(1, 2);
    taken.b = endOf(1, 1) ^ 1;
    a.d.push_back(taken);
    const Stats y = check(s, a, of(pairs), how);
    size_t bad = 0;
    for (const Decision& d : a.d) if (d.kind == Decision::Join && d.why.find("other way") != string::npos)
        for (const auto& e : vector<std::pair<int, int>>{{endOf(0, 0), endOf(0, 2)}, {endOf(1, 0), endOf(1, 2)}}) bad += (d.a == e.first && d.b == e.second) || (d.a == e.second && d.b == e.first);
    expect(bad == 0 && y.instead + 4 >= x.instead, "no circle, and no end twice");
}

// Two strains that differ in one letter before the shared piece: the contigs are the shared pieces themselves, and the letter between them is the arm.
void lettersBetween() {
    std::mt19937 r(21);
    Raw raw;
    raw.graph.overlap = kOverlap;
    raw.seed = 4;
    vector<string> first, second;                             // the letter that each strain has
    const size_t n = 150;
    for (size_t i = 0; i < n; ++i) {
        const string id = std::to_string(i), front = random(r, 600), middle = random(r, 100), x = "A", y = "C";
        string on[2] = {random(r, 700), random(r, 700)};
        if (on[0][0] == on[1][0]) on[1][0] = on[0][0] == 'A' ? 'C' : 'A';
        const string head = middle.substr(0, kOverlap), tail = middle.substr(middle.size() - kOverlap), before = front.substr(front.size() - kOverlap);
        for (const int k : {0, 1}) {
            raw.genomes.push_back(random(r, 1000) + front + (k ? y : x) + middle + on[k] + random(r, 1000));
            raw.depth.push_back(k ? 12 : 30);
        }
        raw.piece("F" + id, front);
        raw.piece("X" + id, before + x + head);
        raw.piece("Y" + id, before + y + head);
        raw.piece("P" + id, middle);
        for (const int k : {0, 1}) {
            raw.piece("O" + id + "_" + std::to_string(k), tail + on[k]);
            raw.link("F" + id + "+", (k ? "Y" : "X") + id + "+");
            raw.link((k ? "Y" : "X") + id + "+", "P" + id + "+");
            raw.link("P" + id + "+", "O" + id + "_" + std::to_string(k) + "+");
        }
        raw.contig("F" + id, front);
        raw.contig("P" + id, middle + on[0]);                 // the deep strain goes on, and it has the A
        raw.contig("O" + id, tail + on[1]);
    }
    raw.chromosome(40);
    const auto pairs = raw.sequence();
    const State s = state(raw, pairs, 2);
    for (const bool wrong : {false, true}) {
        Answer a;
        for (size_t i = 0; i < n; ++i) {
            const string id = std::to_string(i);
            Decision d;
            expect(byWalk(s, end(raw, "F" + id, true), end(raw, "P" + id, false), {2 * raw.segment.at((wrong ? "Y" : "X") + id)}, d), "the letter stands between the two");
            d.guess = d.text;
            d.p = 0.999;
            d.walked = true;
            d.walk = {2 * raw.segment.at((wrong ? "Y" : "X") + id)};
            a.d.push_back(d);
        }
        Setting how;
        how.act = true;
        const Stats x = check(s, a, of(pairs), how);
        size_t good = 0, open = 0;
        for (const Decision& d : a.d) { good += d.kind == Decision::Join && d.guess == "A"; open += d.text == "N"; }
        std::printf("  a letter between two shared pieces, %s: %zu joins stand, %zu with the letter of the strain that goes on, %zu letters exchanged, %zu in doubt\n", wrong ? "wrong" : "right", left(a), good, x.exchanged, x.doubted);
        expect(left(a) == n && x.lettered == n, "no join is given up for a letter");
        expect(good >= n * 98 / 100, "the letter is that of the strain that goes on");
        expect(open == x.doubted && x.doubted >= x.exchanged, "a letter that was exchanged, or whose rival is not ruled out, is open");
        expect(wrong ? x.exchanged == n : x.exchanged <= n / 50, "a letter is exchanged where the other strain goes on");
    }
}

void nothing() {
    const Built b = build(3, 100, 20, 10, 3);
    const auto pairs = b.raw.sequence();
    State s = state(b.raw, pairs);
    Answer none;
    Setting how;
    how.act = true;
    expect(check(s, none, of(pairs), how).asked == 0 && none.d.empty(), "no join, no question");
    Answer a;
    a.d = b.right;
    for (Decision& d : a.d) d.walked = false;
    expect(check(s, a, of(pairs), how).asked == 0 && left(a) == b.right.size(), "a join without a way through the graph is not asked");
    a.d = b.right;
    how.room = [](double, const char*) { return false; };
    expect(!check(s, a, of(pairs), how).room && left(a) == b.right.size(), "no room: all stands");
    Strains t;
    t.learn({}, 150);
    expect(t.chance(Seen{})[0] == 0 && t.pieces == 0, "nothing learned from nothing");
    how.room = {};
    a.d = b.right;
    check(s, a, of(pairs), how);
    expect(left(a) == b.right.size(), "three pieces alone, where fragments reach: right joins stand");
    a.d = b.wrong;
    check(s, a, of(pairs), how);
    expect(among(a, b.wrong) == 0, "... and wrong ones do not");
    a.d = b.right;
    check(s, a, [](const Take&) {}, how);
    expect(true, "no reads at all");
}

}  // namespace

int main() {
    std::printf("fragments as counted and as reckoned\n");
    {
        std::mt19937 r(3);
        draws::normal_distribution<double> length(350, 60);
        for (const auto& x : vector<std::array<double, 4>>{{{-300, -31, 105, 400}}, {{-40, -31, 300, 330}}, {{-300, -31, 500, 700}}, {{-20, 0, 30, 60}}, {{-300, -31, 60, 65}}}) {
            vector<std::pair<double, double>> inserts;
            const int n = 200000;
            double both = 0;
            for (int i = 0; i < n; ++i) {
                const double l = std::max(151.0, std::round(length(r))), at = -1500 + 3000 * (r() / 4294967296.0);
                if (i < 2000) inserts.push_back({l, 1.0 / 2000});
                const auto holds = [&](double from, double lo, double hi) { return from <= hi && from + 150 >= lo + 31 && std::ceil(std::max(from, lo)) + 31 <= std::min(from + 150, hi + 31); };
                const double mate = at + l - 150;
                both += (holds(at, x[0], x[1]) || holds(mate, x[0], x[1])) && (holds(at, x[2], x[3]) || holds(mate, x[2], x[3]));
            }
            const double counted = both / n * 3000 / 300, reckoned = expected({{x[0], x[1]}}, {{x[2], x[3]}}, 150, inserts);
            std::printf("  words of the arms %.0f to %.0f and %.0f to %.0f: %.4f counted, %.4f reckoned\n", x[0], x[1], x[2], x[3], counted, reckoned);
            expect(std::fabs(counted - reckoned) < 0.02 + 0.05 * counted, "fragments as reckoned");
        }
    }
    std::printf("chances\n");
    chances("two strains", 0.05, 0.4, 0, 0.012);
    chances("often three", 0.5, 0.4, 0, 0.012);
    chances("depths that mislead", 0.2, 0.4, 0.15, 0.02);
    std::printf("in the graph\n");
    graph("fragments reach, two depths", 100, 30, 12, 0.98, 0.01);
    graph("fragments reach, one depth", 100, 20, 20, 0.95, 0.02);
    graph("out of reach, two depths", 900, 30, 8, 0, 0.02);
    graph("out of reach, one depth", 900, 20, 20, 0, 0.02);
    alone();
    otherWay();
    noOwnWords();
    lettersBetween();
    nothing();
    std::printf("test_whole_way: %d checks, %d failures\n", checks, failed);
    return failed ? 1 : 0;
}
