// Contigs go on where the graph has one way only (src/meta/certain_ends.h), on drawn strains where the truth is known: strains that share a stretch, one that has a letter
// of its own there or leaves it while the graph has lost that, thin ones of which nobody can know, and the records that say nothing any more afterwards.
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include "certain_ends.h"
#include "base_certainty.h"
#include "emit_post.h"
#include "steady_draws.h"
#include "test_env.h"

using namespace ts;
using std::string;
using std::vector;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const string& what) { ++checks; if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); } }
std::mt19937 rng(20261230);
double unit() { return draws::canonical(rng); }
const int kK = 55;
const size_t kLeast = 2 * kK, kRead = 150;
const double kWrong = 1.0 / 51;
string dna(size_t n) { string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() & 3]; return s; }
size_t between(size_t a, size_t b) { return a + static_cast<size_t>(draws::below(rng, b - a + 1)); }
char another(char c) { char d = c; while (d == c) d = "ACGT"[rng() & 3]; return d; }

// Arms of one stretch, that end with different letters: with the same one they would meet a letter before it.
vector<string> armsOf(size_t n, size_t size) { vector<string> a; const string last = "ACGT"; for (size_t i = 0; i < n; ++i) { a.push_back(dna(size)); a.back().back() = last[i]; } return a; }
struct Strain { string text; double depth = 20; };
using Pair = std::pair<string, string>;
vector<Pair> pairsOf(const vector<Strain>& all) {
    vector<Pair> out;
    for (const Strain& m : all) {
        const int n = draws::poisson_distribution<int>(m.depth * static_cast<double>(m.text.size()) / (2.0 * kRead))(rng);
        for (int i = 0; i < n; ++i) {
            const size_t size = between(280, 420);
            if (size > m.text.size()) continue;
            string f = m.text.substr(static_cast<size_t>(draws::below(rng, m.text.size() - size + 1)), size);
            if (rng() & 1) f = reverseComplement(f);
            Pair p{f.substr(0, kRead), reverseComplement(f).substr(0, kRead)};
            for (string* r : {&p.first, &p.second}) for (char& c : *r) if (unit() < 0.001) c = another(c);
            out.push_back(p);
        }
    }
    draws::shuffle(out.begin(), out.end(), rng);
    return out;
}
UnitigGraph graphOf(const vector<Strain>& all) {
    size_t most = 0;
    for (const Strain& m : all) most += m.text.size();
    KmerTable t(2 * most);
    for (const Strain& m : all) for (size_t i = 0; i + kK <= m.text.size(); ++i) {
        bool ok = false;
        const Kmer w = canonical(stringToKmer(m.text.substr(i, kK), kK, ok), kK);
        t.put(w, t.get(w) + static_cast<uint32_t>(std::max(1.0, m.depth)));
    }
    return UnitigGraph::build(t, kK, 1);
}
bool holds(const string& big, const string& small) { return big.find(small) != string::npos || big.find(reverseComplement(small)) != string::npos; }

// Two strains or more: an arm of its own each, then what they share.
struct Drawn { vector<Strain> truth, shown; vector<string> arms; };
certainends::Result grow(const Drawn& d, const vector<string>& records, int threads = 2, bool asked = true) {
    const UnitigGraph g = graphOf(d.shown.empty() ? d.truth : d.shown);
    const vector<Pair> reads = pairsOf(d.truth);
    vector<certainends::Record> r;
    for (const string& s : records) { certainends::Record x; x.text = s; x.asked[0] = x.asked[1] = asked; r.push_back(x); }
    return certainends::run(g, r, kLeast, kWrong, [&](const std::function<void(const string&, const string&, int)>& take) { for (const Pair& p : reads) take(p.first, p.second, 0); }, threads);
}
// The contig of an arm as the graph has it: up to where the shared stretch begins.
string contigOf(const string& arm, const string& shared) { return arm + shared.substr(0, kK - 1); }
string grown(const certainends::Result& r, size_t i, const string& text) { return reverseComplement(r.ways[0][i].text) + text + r.ways[1][i].text; }

void sharedStretch() {
    size_t whole = 0, wrong = 0, small = 0;
    const int n = 20;
    for (int i = 0; i < n; ++i) {
        const string c = dna(between(300, 900));
        const vector<string> arm = armsOf(2, 700), out = armsOf(2, 500);
        const string &a = arm[0], &b = arm[1];
        Drawn d;
        d.truth = {{a + c + reverseComplement(out[0]), 15 + 20 * unit()}, {b + c + reverseComplement(out[1]), 15 + 20 * unit()}};
        const vector<string> records{contigOf(a, c), contigOf(b, c)};
        const certainends::Result r = grow(d, records);
        for (size_t j = 0; j < 2; ++j) {
            const string t = grown(r, j, records[j]);
            whole += t == (j ? b : a) + c;
            wrong += !holds(d.truth[j].text, t);
            for (const float x : r.ways[1][j].doubt) small += x > kWrong;
        }
    }
    std::printf("  two strains share a stretch: %zu of %d go through to its end, %zu wrong\n", whole, 2 * n, wrong);
    expect(whole >= static_cast<size_t>(2 * n - 2), "both strains go through the stretch that they share");
    expect(wrong == 0, "and what they get is theirs");
    expect(small == 0, "no letter behind the price");
}

void ownLetter() {      // the graph has the letter of the other strain at one place
    size_t own = 0, wrong = 0, past = 0;
    const int n = 20;
    for (int i = 0; i < n; ++i) {
        const string c = dna(700);
        const vector<string> arm = armsOf(2, 700);
        const string &a = arm[0], &b = arm[1];
        string mine = c;
        const size_t at = between(kK, 200);
        mine[at] = another(c[at]);
        Drawn d;
        d.truth = {{a + c, 25}, {b + mine, 15}};
        d.shown = {{a + c, 25}, {b + c, 15}};
        const vector<string> records{contigOf(a, c), contigOf(b, c)};
        const certainends::Result r = grow(d, records);
        const string t = grown(r, 1, records[1]);
        wrong += !holds(d.truth[1].text, t) || !holds(d.truth[0].text, grown(r, 0, records[0]));
        own += r.ways[1][1].changed == 1;
        past += t.size() > b.size() + at + 1;
    }
    std::printf("  a letter of its own that the graph has lost: %zu of %d go on behind it, %zu wrong\n", past, n, wrong);
    expect(wrong <= 1, "the strain gets its own letter, or ends before it");
    expect(past * 4 >= static_cast<size_t>(3 * n) && own >= past, "and mostly it goes on, with that letter");
}

void leaves() {         // the strain leaves the stretch, and the graph does not show it
    size_t wrong = 0, letters = 0;
    const int n = 30;
    for (int i = 0; i < n; ++i) {
        const size_t with = between(100, 500);
        const string c = dna(900), away = dna(600);
        const vector<string> arm = armsOf(2, 700);
        const string &a = arm[0], &b = arm[1];
        Drawn d;
        d.truth = {{a + c, 25}, {b + c.substr(0, with) + away, 6 + 14 * unit()}};
        d.shown = {{a + c, 25}, {b + c.substr(0, with), 10}};
        const vector<string> records{contigOf(a, c), contigOf(b, c)};
        const certainends::Result r = grow(d, records);
        const string t = grown(r, 1, records[1]);
        const size_t taken = t.size() - b.size();
        // a letter or two behind the place may be the same by chance
        wrong += taken > with + 4;
        letters += taken;
    }
    std::printf("  a strain leaves the stretch unseen by the graph: %zu of %d follow the other one, %zu letters taken\n", wrong, n, letters);
    expect(wrong <= 1, "the way ends where the strain leaves");
}

void thin() {           // nobody can know of a strain that is read once or twice
    size_t taken = 0, all = 0;
    for (int i = 0; i < 20; ++i) {
        const string c = dna(3000);
        const vector<string> arm = armsOf(2, 700);
        const string &a = arm[0], &b = arm[1];
        string mine = c;
        for (size_t p = 0; p < mine.size(); ++p) if (unit() < 0.005) mine[p] = another(c[p]);
        Drawn d;
        d.truth = {{a + c, 30}, {b + mine, 1.5}};
        d.shown = {{a + c, 30}, {b + c.substr(0, 100), 1.5}};
        const vector<string> records{contigOf(b, c)};
        const certainends::Result r = grow(d, records);
        taken += r.ways[1][0].text.size();
        all += c.size() - (kK - 1);
    }
    std::printf("  a strain read once or twice, that differs at one letter in 200: %zu of %zu letters taken\n", taken, all);
    expect(taken * 4 < all, "what may well be lost is not taken");
}

void held() {
    size_t left = 0, stays = 0;
    const int n = 12;
    for (int i = 0; i < n; ++i) {
        const string c = dna(600);
        const vector<string> arm = armsOf(3, 900);
        const string &a = arm[0], &b = arm[1], &z = arm[2];
        Drawn d;
        d.truth = {{a + c, 25}, {b + c, 20}};
        left += grow(d, {contigOf(a, c), contigOf(b, c), c}).held[2];
        d.truth.push_back({z + c, 30});
        stays += !grow(d, {contigOf(a, c), contigOf(b, c), c}).held[2];      // the third strain has no contig here
    }
    std::printf("  the stretch as a contig of its own: left out %zu of %d, kept for a third strain %zu of %d\n", left, n, stays, n);
    expect(left >= static_cast<size_t>(n - 1), "a contig is left out when others hold it with all its strains");
    expect(stays == static_cast<size_t>(n), "and stays when its depth speaks for one more");
}

void noStep() {
    const string c = dna(600), x = dna(500), y = dna(500);
    const vector<string> arm = armsOf(2, 900);
    const string &a = arm[0], &b = arm[1];
    Drawn d;
    d.truth = {{a + c + x, 25}, {b + c + y, 20}};
    const vector<string> records{contigOf(a, c), contigOf(b, c)};
    certainends::Result r = grow(d, records, 2, false);
    expect(r.ways[0][0].text.empty() && r.ways[1][0].text.empty() && r.ways[1][1].text.empty() && r.stats.doubted == 4, "no step from an end in doubt");
    r = grow(d, {contigOf(a, c).substr(0, 850)});
    expect(r.ways[1][0].text.empty() && r.stats.inside == 1, "no step from inside a piece of the graph");
    r = grow(d, records);
    expect(r.ways[1][0].text.size() <= c.size() - (kK - 1), "no step beyond a fork");
    expect(certainends::run(UnitigGraph(), {}, kLeast, kWrong, [](const auto&) {}, 1).ways[0].empty(), "nothing asked");
}

void sameForAnyThreads() {
    const string c = dna(800);
    const vector<string> arm = armsOf(2, 700);
    const string &a = arm[0], &b = arm[1];
    Drawn d;
    d.truth = {{a + c, 12}, {b + c, 9}};
    const UnitigGraph g = graphOf(d.truth);
    const vector<Pair> reads = pairsOf(d.truth);
    vector<certainends::Record> records(2);
    records[0].text = contigOf(a, c);
    records[1].text = contigOf(b, c);
    vector<string> seen;
    for (const int threads : {1, 4}) {
        const certainends::Result r = certainends::run(g, records, kLeast, kWrong, [&](const auto& take) { for (size_t i = 0; i < reads.size(); ++i) take(reads[i].first, reads[i].second, static_cast<int>(i % static_cast<size_t>(threads))); }, threads);
        string s;
        for (const auto& side : r.ways) for (const certainends::Way& w : side) { s += w.text + "|"; for (const float x : w.doubt) s += std::to_string(x) + ","; }
        seen.push_back(s);
    }
    expect(seen[0] == seen[1] && seen[0].size() > 100, "the same whatever worker hears a pair");
}

// Portions of the ways change what the memory holds, and no letter and no chance: what the sample teaches is learned once for all of them.
void portions() {
    const string c = dna(800);
    const vector<string> arm = armsOf(4, 700);
    Drawn d;
    vector<string> records;
    for (const string& a : arm) { d.truth.push_back({a + c, 20}); records.push_back(contigOf(a, c)); }
    const UnitigGraph g = graphOf(d.truth);
    const vector<Pair> reads = pairsOf(d.truth);
    vector<certainends::Record> asked(records.size());
    for (size_t i = 0; i < records.size(); ++i) asked[i].text = records[i];
    string whole;
    vector<float> chances;
    for (const size_t atOnce : {SIZE_MAX, size_t{1500}, size_t{1}}) {
        const certainends::Result r = certainends::run(g, asked, kLeast, kWrong, [&](const auto& take) { for (const Pair& p : reads) take(p.first, p.second, 0); }, 2, {}, {}, 0, atOnce);
        string s;
        vector<float> x;
        for (const certainends::Way& w : r.ways[1]) { s += w.text + "|"; x.insert(x.end(), w.doubt.begin(), w.doubt.end()); }
        if (whole.empty()) { whole = s; chances = x; }
        expect(x == chances && !x.empty(), "the same chances to the last bit in " + std::to_string(r.stats.portions) + " portions");
        expect(s == whole && s.size() > 2000, "the same letters in " + std::to_string(r.stats.portions) + " portions");
        expect(r.stats.portions == (atOnce == 1 ? 4u : atOnce == 1500 ? 2u : 1u), "as many portions as the letters need");
    }
    // By the room that a step gets: never smaller than the largest, and as many as it takes.
    double once = 0, all = 0, largest = 0;
    const certainends::Result little = certainends::run(g, asked, kLeast, kWrong, [&](const auto& take) { for (const Pair& p : reads) take(p.first, p.second, 0); }, 2, {},
        [&](double o, double a, double l, const char*) { once = o; all = a; largest = l; return a > 0 ? std::max(l, a / 2) : 0; });
    string t;
    for (const certainends::Way& w : little.ways[1]) t += w.text + "|";
    expect(t == whole && little.stats.portions > 1 && once > 0 && all > largest, "the same letters where the room holds half of them");
}

// Two strains share a piece and part again behind it, and nobody knows who goes on where. From both sides the piece is the only way: it is written twice, not four times.
void enoughCopies() {
    size_t left = 0, right = 0, twice = 0, wrong = 0, all = 0;
    const int n = 12;
    for (int i = 0; i < n; ++i) {
        const string c = dna(between(600, 900));
        const size_t longer = i % 2 ? 900 : 500, shorter = i % 2 ? 500 : 900;
        const vector<string> in = armsOf(2, longer), out = armsOf(2, shorter);
        Drawn d;
        for (int s = 0; s < 2; ++s) d.truth.push_back({in[static_cast<size_t>(s)] + c + reverseComplement(out[static_cast<size_t>(s)]), 25});
        const size_t o = static_cast<size_t>(kK - 1);
        vector<string> records;
        for (const string& a : in) records.push_back(a + c.substr(0, o));
        for (const string& a : out) records.push_back(c.substr(c.size() - o) + reverseComplement(a));
        const certainends::Result r = grow(d, records);
        size_t copies = 0;
        for (size_t j = 0; j < 4; ++j) {
            const string t = grown(r, j, records[j]);
            const bool has = holds(t, c);
            copies += has;
            (j < 2 ? left : right) += has;
            wrong += !holds(d.truth[j % 2].text, t);
        }
        twice += copies == 2;
        const UnitigGraph g = graphOf(d.truth);
        const vector<Pair> reads = pairsOf(d.truth);
        vector<certainends::Record> asked(4);
        for (size_t j = 0; j < 4; ++j) asked[j].text = records[j];
        const certainends::Result free = certainends::run(g, asked, kLeast, kWrong, [&](const auto& take) { for (const Pair& p : reads) take(p.first, p.second, 0); }, 2, {}, {}, 0, size_t{1} << 25, false);
        for (size_t j = 0; j < 4; ++j) all += holds(grown(free, j, records[j]), c);
    }
    std::printf("  a piece that two strains share and leave again: two copies in %zu of %d (%zu by the left contigs, %zu by the right ones), %zu wrong; without the count %zu copies\n", twice, n, left, right, wrong, all);
    expect(twice >= static_cast<size_t>(n - 1) && wrong == 0, "as many copies as owners");
    expect(left >= static_cast<size_t>(n - 2) && right >= static_cast<size_t>(n - 2), "the longer contigs get them");
    expect(all >= static_cast<size_t>(4 * n - 4), "each side would take the piece");
}

// The records that go: what the scaffolds and scaffolds.agp have of them afterwards.
void leftOut() {
    const string a = dna(500), b = dna(300), c = dna(200), z = dna(400);
    const size_t o = 54;
    // the record of `a` goes on through b and c; both have a record, c's on the other strand; z stands in a made record
    vector<EmitPiece> pieces(4);
    const string whole = a + b + c, second = whole.substr(500 - o, 300 + o), third = reverseComplement(whole.substr(800 - o)), made = dna(70) + z;
    const vector<string> seqs{a, second, third, z};
    vector<string> scaffolds = seqs, judged = seqs;
    for (size_t i = 0; i < 4; ++i) { pieces[i].scaffold = i; pieces[i].seq = seqs[i]; pieces[i].objEnd = seqs[i].size(); pieces[i].name = "C" + std::to_string(i); }
    pieces[0].ownBack = b + c;
    vector<certainends::Result::Place> place(4);
    place[1] = {0, 500 - o, false};
    place[2] = {0, 800 - o, true};
    place[3] = {4, 70, false};
    expect(certainends::leaveOut(pieces, {}, scaffolds, place) == 3 && pieces[0].drop == 0, "three records go");
    vector<certainty::Site> sites;
    giveUpHeldTwice(pieces, scaffolds, judged, sites, 1);
    expect(scaffolds[0] == a && scaffolds[1] == b && scaffolds[2] == reverseComplement(c) && scaffolds[3] == z, "no letter stands in two scaffolds, and none is lost");
    AgpGfaStats st;
    string error, text;
    testenv::Scratch file("certain_ends_agp");
    const int handle = mkstemp(file);
    if (handle >= 0) close(handle);
    expect(writeAgpV2(file.path(), scaffolds, {"S0", "S1", "S2", "S3"}, pieces, "paired-ends", st, error, 1, nullptr, {"M0"}), "scaffolds.agp is written");
    if (std::FILE* f = std::fopen(file.path().c_str(), "r")) { char line[400]; while (std::fgets(line, sizeof(line), f)) if (line[0] != '#') text += line; std::fclose(f); }
    expect(text == "S0\t1\t500\t1\tW\tC0\t1\t500\t+\nS1\t1\t300\t1\tW\tC0\t501\t800\t+\nS2\t1\t200\t1\tW\tC0\t801\t1000\t-\nS3\t1\t400\t1\tW\tM0\t71\t470\t+\n", "and names the record that holds them:\n" + text);
    // A shared piece that own copies had left out, without the letters at its front: it stands in two records now, and only one of them has a place for it.
    vector<EmitPiece> three(3);
    const string shared = a.substr(500 - o) + b;
    three[0].seq = a; three[0].ownBack = b; three[1].seq = c; three[1].ownBack = z + shared + dna(o);
    three[2].seq = shared; three[2].drop = 4;
    const vector<string> now{a, c, shared.substr(0, 300)};
    for (size_t i = 0; i < 3; ++i) { three[i].scaffold = i; three[i].objEnd = now[i].size(); }
    vector<certainends::Result::Place> none(3);
    expect(certainends::leaveOut(three, {}, now, none) == 0 && three[2].heldIn == 1 && three[2].heldAt == 600, "a piece that was left out before is shown where no other scaffold is");
    // One that would leave nothing to its scaffold stays.
    vector<EmitPiece> two(2);
    two[0].seq = a; two[1].seq = a.substr(100, 200);
    vector<certainends::Result::Place> in(2);
    in[1] = {0, 100, false};
    expect(certainends::leaveOut(two, {}, {a, two[1].seq}, in) == 0 && two[1].drop == 0, "a record that another scaffold shows whole is not for this step");
}

}  // namespace

int main() {
    expect(std::fabs(certainends::thinnest({{10, 0.0001}, {30, 0.0001}}) - 10) < 0.1, "the depth is that of the thinnest piece");
    expect(certainends::thinnest({{10, 4}, {10, 4}}) < 10 && certainends::thinnest({{10, 4}, {10, 4}}) > 7, "of two that count alike the thinner one is a little below");
    expect(certainends::thinnest({}) == 0, "no piece, no depth");
    sharedStretch();
    ownLetter();
    leaves();
    thin();
    held();
    noStep();
    sameForAnyThreads();
    portions();
    enoughCopies();
    leftOut();
    std::printf("%d checks, %d failed\n", checks, failed);
    return failed != 0;
}
