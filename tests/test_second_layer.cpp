// The second layer (second_layer.h) on made-up samples: who has to agree on a join, what the reads must bear out, and that nothing but the
// letters counts. What may never happen is checked at every place: a wrong neighbour, a wrong distance, a letter that is not in the genome.
#include "end_samples.h"
#include "second_layer.h"
#include "test_env.h"

using namespace samples;
using ts::secondlayer::Care;
using ts::secondlayer::Decided;
using ts::secondlayer::Join;
using ts::secondlayer::Named;
using v3r::expect;

namespace {

using Pairs = std::shared_ptr<vector<Pair>>;
struct Sample { Raw raw; vector<std::array<int, 3>> at; };          // by contig: molecule, from, to
// A molecule cut into contigs; gap(i): letters between two contigs, negative: they share letters.
void cut(Sample& s, const string& genome, double depth, const vector<int>& sizes, const std::function<int(int)>& gap) {
    const int g = static_cast<int>(s.raw.genomes.size()), n = static_cast<int>(genome.size());
    s.raw.genomes.push_back(genome);
    s.raw.depth.push_back(depth);
    int p = 0;
    for (size_t i = 0; p < n; ++i) {
        const int end = i < sizes.size() ? std::min(p + sizes[i], n) : n;
        s.raw.contig("c" + std::to_string(s.raw.contigs.size() + 1), genome.substr(p, end - p));
        s.at.push_back({{g, p, end}});
        if (end == n) break;
        p = end + gap(static_cast<int>(i));
    }
}
vector<int> sizes(unsigned seed, int n, int least, int most) {
    std::mt19937 r(seed);
    vector<int> v;
    for (int i = 0; i < n; ++i) v.push_back(least + static_cast<int>(r() % static_cast<unsigned>(most - least)));
    return v;
}
int someGap(int i) { return (i * 37) % 160 - 40; }
// A thin genome in pieces, with copies of a gene. `teacher`: with a long contig beside it.
Sample thin(double depth, bool teacher = true, int longest = 9000) {
    Sample s;
    std::mt19937 r(5);
    string g = random(r, 420000);
    const string gene = random(r, 1800);
    for (const int p : {90000, 210000, 330000}) g.replace(p, gene.size(), gene);
    if (teacher) { s.raw.chromosome(depth); s.at.push_back({{0, 0, 60000}}); }
    cut(s, g, depth, sizes(3, 400, 300, longest), someGap);
    s.raw.graph.overlap = 30;
    return s;
}
Pairs withFalsePairs(const Raw& raw, double share) {
    auto p = raw.sequence();
    std::mt19937 r(11);
    const size_t n = p->size();
    for (size_t i = 0; i < static_cast<size_t>(share * static_cast<double>(n)); ++i) std::swap((*p)[r() % n].seq[1], (*p)[r() % n].seq[1]);
    return p;
}
Decided ask(const Raw& r, const Pairs& pairs, int threads = 4, const Care& care = Care()) { return ts::secondlayer::solve(r.contigs, r.closed, r.graph, source(pairs), threads, care); }

struct Told { int joins = 0, links = 0, neighbour = 0, distance = 0, letters = 0, open = 0; };
Told judge(const Sample& s, const Decided& d) {
    Told t;
    for (const auto* list : {&d.joins, &d.links})
        for (const Join& j : *list) {
            ++(j.exact ? t.joins : t.links);
            const auto &x = s.at[j.a >> 1], &y = s.at[j.b >> 1];
            const bool along = x[1] < y[1];
            const auto &l = along ? x : y, &r = along ? y : x;
            // the first ends to the right, the second begins to the left of it
            if (l[0] != r[0] || ((along ? j.a : j.b) & 1) != 1 || ((along ? j.b : j.a) & 1) != 0 || r[1] - l[2] > 1000) { ++t.neighbour; continue; }
            if (!j.exact) continue;
            if (j.gap != r[1] - l[2]) { ++t.distance; continue; }
            const Join o = along ? j : ts::secondlayer::turned(j);
            const string truth = s.raw.genomes[l[0]].substr(l[2] - o.trimA, o.text.size());
            for (size_t i = 0; i < truth.size(); ++i) { t.letters += o.text[i] != 'N' && o.text[i] != truth[i]; t.open += o.text[i] == 'N'; }
        }
    return t;
}
void none(const Told& t, const string& where) {
    expect(t.neighbour == 0, where + ": no wrong neighbour");
    expect(t.distance == 0, where + ": no wrong distance");
    expect(t.letters == 0, where + ": no wrong letter");
}
string written(const Decided& d, const vector<int>* back = nullptr) {
    std::set<string> lines;
    for (const auto* list : {&d.joins, &d.links})
        for (Join j : *list) {
            if (back) { j.a = (*back)[j.a]; j.b = (*back)[j.b]; }
            if (j.a > j.b) j = ts::secondlayer::turned(j);
            char b[200];
            snprintf(b, sizeof b, "%d %d %d %d %d %d %.12g %.12g ", j.a, j.b, j.gap, j.trimA, j.trimB, j.exact, j.spread, j.p);
            lines.insert(b + j.text + " " + j.reason + "\n");
        }
    string t;
    for (const string& l : lines) t += l;
    return t;
}

// ---- who has to agree -------------------------------------------------------------------------------------------------------------------
Join join(int a, int b, int gap, const string& text, int trimA = 0, int trimB = 0) {
    Join j;
    j.a = a; j.b = b; j.gap = gap; j.trimA = trimA; j.trimB = trimB; j.text = text; j.exact = true; j.p = 0.999;
    return j;
}
Join link(int a, int b, int gap, double spread) { Join j; j.a = a; j.b = b; j.gap = gap; j.spread = spread; j.p = 0.999; return j; }

void agreement() {
    using namespace ts::secondlayer;
    std::mt19937 r(41);
    vector<string> c;
    for (int i = 0; i < 6; ++i) c.push_back(random(r, 2000));
    const string t = "ACGTTGCAAC", u = "ACGTTGGAAC";
    auto told = [&](const vector<std::pair<int, Join>>& v) { Named n; for (const auto& x : v) (x.second.exact ? n.by[x.first].joins : n.by[x.first].links).push_back(x.second); return vote(c, n, nullptr); };
    Decided d = told({{Trial, join(1, 2, 10, t)}, {Odds, join(1, 2, 10, t)}});
    expect(d.joins.size() == 1 && d.links.empty() && d.joins[0].text == t && d.joins[0].exact, "the trial and one other: a join");
    d = told({{Trial, join(1, 2, 10, t)}, {Local, turned(join(1, 2, 10, t))}});
    expect(d.joins.size() == 1 && d.joins[0].text == t, "told from the other side it is the same join");
    d = told({{Odds, join(1, 2, 10, t)}, {Local, join(1, 2, 10, t)}});
    expect(d.joins.empty() && d.links.empty(), "the other two alone are not enough");
    d = told({{Trial, join(1, 2, 10, t)}});
    expect(d.joins.empty() && d.links.empty(), "nor is the trial alone");
    d = told({{Trial, join(1, 2, 10, t)}, {Odds, join(1, 2, 10, u)}});
    expect(d.joins.size() == 1 && d.joins[0].text == "ACGTTGNAAC", "a letter on which they differ is N");
    d = told({{Trial, join(1, 2, 10, t)}, {Odds, join(1, 2, 10, "ACGNTGCAAC")}});
    expect(d.joins.size() == 1 && d.joins[0].text == "ACGNTGCAAC", "a letter that one of them leaves open stays open without the reads' word");
    d = told({{Trial, join(1, 2, 10, t)}, {Odds, join(1, 2, 11, t + "A")}});
    expect(d.joins.empty() && d.links.size() == 1 && !d.links[0].exact && d.links[0].text.empty(), "two distances: neighbours only");
    d = told({{Trial, join(1, 2, 10, t)}, {Local, link(1, 2, 14, 20)}});
    expect(d.joins.empty() && d.links.size() == 1 && d.links[0].gap == 10 && d.links[0].spread == 20, "a distance and an estimate: neighbours only, at the distance");
    d = told({{Trial, link(1, 2, 30, 25)}, {Odds, link(1, 2, 50, 20)}, {Local, link(1, 2, 44, 10)}});
    expect(d.links.size() == 1 && d.links[0].gap == 44, "three estimates: the middle one");
    d = told({{Trial, join(1, 2, 10, t)}, {Odds, join(1, 4, 10, t)}});
    expect(d.joins.empty() && d.links.empty(), "other neighbours: nothing");
    // the same join with letters given up on either side, told once from the outside and once from the inside
    const string inside = c[0].substr(1996) + t + c[1].substr(0, 3);
    d = told({{Trial, join(1, 2, 10, t)}, {Odds, join(1, 2, 10, inside, 4, 3)}});
    expect(d.joins.size() == 1 && d.joins[0].trimA == 0 && d.joins[0].trimB == 0 && d.joins[0].text == t, "letters given up and written again are given back");
    string other = inside;
    other[1] = other[1] == 'A' ? 'C' : 'A';
    d = told({{Trial, join(1, 2, 10, other, 4, 3)}, {Odds, join(1, 2, 10, other, 4, 3)}});
    expect(d.joins.size() == 1 && d.joins[0].trimA == 3 && d.joins[0].trimB == 0 && static_cast<int>(d.joins[0].text.size()) == 13, "a wrong last letter of a contig is given up, and what stands behind it");
}

// ---- what the reads bear out ------------------------------------------------------------------------------------------------------------
// Two contigs of 3000 letters with `between` in the genome, and molecules made by hand.
struct Place {
    Raw raw;
    Pairs pairs;
    string a, b, between;
    int first = 0;
    std::mt19937 r{77};
    Place(const string& mid, const string& teacher = "") : between(mid) {
        a = random(r, 3000);
        b = random(r, 3000);
        raw.insert = 350;
        if (teacher.empty()) raw.chromosome(20);
        else { raw.genomes.push_back(teacher); raw.depth.push_back(20); raw.contig("chromosome", teacher); raw.piece("chromosome", teacher); }
        raw.error = 0.002;
        pairs = raw.sequence();
        first = static_cast<int>(raw.contigs.size());
        raw.contig("a", a);
        raw.contig("b", b);
    }
    // the molecule of `l` letters that begins `at` letters before (negative: behind) the end of a
    void molecule(int at, int l, const string* other = nullptr) {
        const string g = a + (other ? *other : between) + b;
        const int p = static_cast<int>(a.size()) - at, R = raw.readLength;
        Pair x;
        x.seq[0] = g.substr(p, R);
        x.seq[1] = rc(g.substr(p + l - R, R));
        for (int m = 0; m < 2; ++m) x.qual[m].assign(R, static_cast<char>(33 + 35));
        if (r() & 1) std::swap(x.seq[0], x.seq[1]);
        pairs->push_back(x);
    }
    ts::secondlayer::Proof weigh(int gap, const string& text) const {
        const State s = makeState(raw.contigs, raw.closed, raw.graph, source(pairs), 2);
        return ts::secondlayer::Witnesses(s, 2).weigh({join(2 * first + 1, 2 * first + 2, gap, text)})[0];
    }
};
void letters() {
    std::mt19937 r(9);
    const string mid = random(r, 60);
    Place p(mid);
    for (const int at : {40, 50, 60, 70}) p.molecule(at, 400);          // four reads out of a over all of it
    ts::secondlayer::Proof q = p.weigh(60, mid);
    expect(q.text == mid && q.molecules == 4, "four molecules prove their letters");
    expect(q.lone.empty(), "none of them hangs on one molecule");
    expect(q.proven(), "and the distance, when they read into the other contig");
    string wrong = mid;
    wrong[30] = wrong[30] == 'G' ? 'T' : 'G';
    q = p.weigh(60, wrong);
    expect(q.text[30] == mid[30] || q.text[30] == 'N', "a letter that they do not say is not proven");
    // One molecule alone behind the end, and one whose last letters nobody shares
    Place one(mid);
    one.molecule(120, 400);                                                // reads 30 letters behind the end of a
    q = one.weigh(60, mid);
    expect(q.lone.size() == static_cast<size_t>(std::count_if(q.text.begin(), q.text.end(), [](char c) { return c != 'N'; })), "what one molecule alone says is marked");
    expect(!q.proven(), "one read that nothing else bears out proves no distance");
    // Two molecules that say different letters
    Place two(mid);
    string other = mid;
    other[20] = other[20] == 'A' ? 'C' : 'A';
    for (const int at : {60, 70, 85}) { two.molecule(at, 400); two.molecule(at - 3, 401, &other); }
    q = two.weigh(60, mid);
    expect(q.text[20] == 'N' && q.text[10] == mid[10], "a letter on which the molecules differ stays open");
}
void copiesOfOneMolecule() {
    std::mt19937 r(10);
    const string mid = random(r, 200);
    Place p(mid);
    for (int i = 0; i < 5; ++i) p.molecule(100, 420);
    expect(p.weigh(200, mid).molecules <= 1, "copies of a molecule are one witness");
}
// The reads of either side end in the same word, which stands there twice: they fit on top of each other, and what lies between is lost.
void wordThatStandsTwice() {
    std::mt19937 r(12);
    // a genome in which such words are frequent: the rate is learned from the contigs
    string teacher = random(r, 60000);
    for (size_t i = 200; i + 400 < teacher.size(); i += 300) teacher.replace(i + 84, 17, teacher.substr(i, 17));
    const string word = random(r, 17), x = random(r, 10), y = random(r, 67), z = random(r, 7);
    Place p(x + word + y + word + z, teacher);
    for (const int at : {123, 124, 125, 126}) p.molecule(at, 370);          // one mate as far as the first word, the other back to the second
    const string near = x + word + z;
    const ts::secondlayer::Proof q = p.weigh(static_cast<int>(near.size()), near);
    expect(!q.proven(), "a word that stands twice does not prove a distance");
}
void row() {
    std::mt19937 r(13);
    const string unit = random(r, 40);
    string four, three;
    for (int i = 0; i < 4; ++i) { four += unit; if (i) three += unit; }
    Place p(four);
    for (const int at : {140, 130, 120, 60, 40}) p.molecule(at, 500);       // none reads over the whole row
    expect(!p.weigh(120, three).proven() && !p.weigh(160, four).proven(), "a row of repeats that no read crosses has no known length");
    Place q(unit + unit);
    for (const int at : {60, 45, 30, 25, 50, 38}) q.molecule(at, 420);      // these do
    expect(q.weigh(80, unit + unit).proven(), "one that several molecules cross has");
    expect(!q.weigh(40, unit).proven(), "and no other");
}
// A molecule that folds back: behind the end of a it goes on with the other strand of a.
void folded() {
    std::mt19937 r(14);
    const string mid = random(r, 50);
    Place p(mid);
    const string wrong = rc(p.a.substr(2700, 200));
    for (const int at : {100}) {
        Pair x;
        x.seq[0] = p.a.substr(p.a.size() - at) + wrong.substr(0, 150 - at);
        x.seq[1] = p.a.substr(2600, 150);
        for (int m = 0; m < 2; ++m) x.qual[m].assign(150, static_cast<char>(33 + 35));
        p.pairs->push_back(x);
    }
    const ts::secondlayer::Proof q = p.weigh(50, wrong.substr(0, 50));
    expect(q.turned > 0 && !q.proven() && q.text == string(50, 'N'), "a molecule that folds back is no witness");
}

// One read alone leads across, and before the last 25 letters of a it says something else than a: these letters stand in two places, and the
// read is from the other one. Both solvers lean on it, so their agreement is one mistake and not two.
void loneReadThatContradicts() {
    std::mt19937 r(15);
    const string mid = random(r, 20), elsewhere = random(r, 60);
    for (const bool contradicts : {true, false}) {
        Place p(mid);
        const string g = (contradicts ? elsewhere : string()) + p.a.substr(p.a.size() - 25) + mid + p.b;
        Pair x;
        x.seq[0] = g.substr(0, 150);
        x.seq[1] = rc(p.b.substr(200, 150));
        for (int m = 0; m < 2; ++m) x.qual[m].assign(150, static_cast<char>(33 + 35));
        p.pairs->push_back(x);
        const ts::secondlayer::Proof q = p.weigh(20, mid);
        if (contradicts) expect(q.foreign == 1 && !q.proven(), "a lone read that contradicts the contig does not carry a join");
        else expect(q.foreign == 0 && q.proven(), "the same read without the contradiction does");
    }
}

// A unit of a hundred letters stands twice between the ends, and the join knows it once. The reads out of either side fit both; one read shows the
// end of the unit and its beginning again.
void readThatJumps() {
    std::mt19937 r(16);
    const string unit = random(r, 100), two = unit + unit;
    for (const bool shows : {true, false}) {
        Place p(two);
        for (const int by : {0, 5, 10}) { p.molecule(275 + by, 350); p.molecule(by - 140, 350); }     // out of a into the first, and from b back into the second
        if (shows) p.molecule(-20, 350);
        const ts::secondlayer::Proof q = p.weigh(100, unit);
        if (shows) expect(q.jumps == 1 && !q.proven(), "a read that jumps back by a unit leaves the number of units open");
        else expect(q.jumps == 0 && q.proven(), "without it nothing speaks of a second one");
    }
}
// Chromosome and plasmid share 400 letters, and nothing but reads inside them leads from the end of a contig of one to a contig of the other.
void copyWithTwoNeighbours() {
    std::mt19937 r(17);
    const string same = random(r, 400);
    for (const bool spans : {false, true}) {
        Place p(same.substr(200, 30));
        const string left = random(r, 1500), right = random(r, 1500);      // the other neighbours of the stretch
        const string genomes[2] = {p.a + same + right, left + same + p.b};
        p.raw.contigs[static_cast<size_t>(p.first)] = p.a + same.substr(0, 200);
        p.raw.contigs[static_cast<size_t>(p.first) + 1] = same.substr(230) + p.b;
        const auto pair = [&](const string& g, size_t at, size_t l) {
            Pair x;
            x.seq[0] = g.substr(at, 150);
            x.seq[1] = rc(g.substr(at + l - 150, 150));
            for (int m = 0; m < 2; ++m) x.qual[m].assign(150, static_cast<char>(33 + 35));
            p.pairs->push_back(x);
        };
        for (const size_t at : {3080, 3100, 3125}) pair(genomes[0], at, 270);       // inside
        for (const size_t at : {1400, 1420, 1440}) pair(genomes[1], at, 300);       // out of the other neighbour on the left
        for (const size_t at : {3180, 3200}) pair(genomes[0], at, 300);             // into the other neighbour on the right
        if (spans) for (const size_t at : {2900, 2920}) pair(p.a + same + p.b, at, 580);
        const ts::secondlayer::Proof q = p.weigh(30, same.substr(200, 30));
        if (spans) expect(!q.copy && q.proven(), "molecules that reach over the whole stretch say which two belong together");
        else expect(q.copy && !q.proven(), "a stretch with two neighbours on either side joins nothing");
    }
}
// The only read that crosses has a letter too few, and another does not fit on it.
void slippedLetter() {
    std::mt19937 r(18);
    const string mid = random(r, 60), less = mid.substr(0, 30) + mid.substr(31);
    for (const bool others : {true, false}) {
        Place p(mid);
        p.molecule(45, 420, &less);
        if (others) p.molecule(95, 420);
        const ts::secondlayer::Proof q = p.weigh(59, less);
        if (others) expect(q.slip > 1 && !q.proven(), "the number of letters is not that of one read when another needs one more");
        else expect(q.slip < 0.01 && q.proven(), "a read without contradiction carries it");
    }
}
// Two contigs share their last letters and differ in one of them.
void disputedLetter() {
    std::mt19937 r(19);
    const string x = random(r, 500), shared = random(r, 40), y = random(r, 500);
    string other = shared;
    other[25] = other[25] == 'A' ? 'C' : 'A';
    const vector<string> contigs{x + shared, other + y};
    Named n;
    for (const int k : {ts::secondlayer::Odds, ts::secondlayer::Trial}) { Join j = join(1, 2, -40, ""); j.trimB = 40; n.by[k].joins.push_back(j); }
    const Decided d = ts::secondlayer::vote(contigs, n, nullptr);
    expect(d.joins.size() == 1 && d.joins[0].text.size() == 1 && d.joins[0].trimA == 15 && d.joins[0].trimB == 26, "a letter on which two contigs differ is a matter of the text");
}
// A way through short pieces, read from its other end.
void waysTurned() {
    Join j = join(1, 8, 200, string(200, 'A'));
    j.through = {{4, 20, 50}, {7, 90, 60}};
    const Join t = ts::secondlayer::turned(j);
    expect(t.through.size() == 2 && t.through[0].end == 6 && t.through[0].gap == 50 && t.through[1].end == 5 && t.through[1].gap == 130 && t.through[1].size == 50, "the pieces of a way, seen from its other end");
    const Join b = ts::secondlayer::turned(t);
    expect(b.through[0].end == 4 && b.through[0].gap == 20 && b.through[1].end == 7 && b.through[1].gap == 90, "and back");
}

// ---- all of it --------------------------------------------------------------------------------------------------------------------------
void thinGenome() {
    const Sample s = thin(9);
    const Pairs pairs = withFalsePairs(s.raw, 0.01);
    const Decided d = ask(s.raw, pairs);
    const Told t = judge(s, d);
    std::printf("  thin genome: %zu contigs, %d joins, %d links, %d letters open; %s\n", s.raw.contigs.size(), t.joins, t.links, t.open, d.log.back().c_str());
    expect(t.joins >= 30, "most places of a thin genome are joined");
    none(t, "thin genome");
    const string all = written(d);
    expect(written(ask(s.raw, pairs, 1)) == all && written(ask(s.raw, pairs, 7)) == all, "one thread or seven, the same answer");
    for (const unsigned seed : {3u, 4u}) {
        const Shuffled z = shuffled(s.raw, seed);
        expect(written(ask(z.raw, pairs), &z.back) == all, "the contigs in another order and on the other strand, the same answer");
    }
    auto mixed = std::make_shared<vector<Pair>>(*pairs);
    std::mt19937 r(6);
    for (size_t i = mixed->size(); i > 1; --i) std::swap((*mixed)[i - 1], (*mixed)[r() % i]);
    expect(written(ask(s.raw, mixed)) == all, "the reads in another order, the same answer");
    auto swapped = std::make_shared<vector<Pair>>(*pairs);
    for (Pair& p : *swapped) { p.seq[0].swap(p.seq[1]); p.qual[0].swap(p.qual[1]); }
    expect(written(ask(s.raw, swapped)) == all, "the two read files the other way round, the same answer");
}
// Short pieces of the graph between the contigs: one record leads from contig to contig, and it is proven as a whole.
void waysThroughPieces() {
    Sample all;
    std::mt19937 r(23);
    all.raw.chromosome(12);
    all.at.push_back({{0, 0, 60000}});
    vector<int> size;
    for (int i = 0; i < 80; ++i) size.push_back(i % 2 ? 100 : 2500);
    cut(all, random(r, 104000), 12, size, [](int) { return 15; });
    all.raw.graph.overlap = 30;
    vector<size_t> order;
    for (const bool piece : {false, true}) for (size_t i = 0; i < all.raw.contigs.size(); ++i) if ((all.raw.contigs[i].size() < 500) == piece) order.push_back(i);
    Sample s = all;
    size_t own = 0;
    for (size_t k = 0; k < order.size(); ++k) {
        s.raw.contigs[k] = all.raw.contigs[order[k]];
        s.raw.closed[k] = all.raw.closed[order[k]];
        s.at[k] = all.at[order[k]];
        own += s.raw.contigs[k].size() >= 500;
    }
    const Decided d = ts::secondlayer::solve(s.raw.contigs, s.raw.closed, s.raw.graph, source(s.raw.sequence()), 4, Care(), nullptr, false, own);
    size_t through = 0, outside = 0, asked = 0, lone = 0;
    for (const Join& j : d.joins) {
        through += j.through.size() == 1 && j.through[0].size == 100 && j.through[0].gap == 15 && j.gap == 130;
        outside += static_cast<size_t>(std::max(j.a, j.b)) >= 2 * own;
        for (const auto& q : j.lone) lone += q.at < 0 || q.at >= static_cast<int>(j.text.size()) || j.text[static_cast<size_t>(q.at)] == 'N' || q.wrong > 0.01;
    }
    for (const string& l : d.log) asked += l.find(" pieces=1 ") != string::npos;
    std::printf("  ways through pieces: %zu contigs, %zu joins, %zu through a piece, %zu asked as a whole\n", own, d.joins.size(), through, asked);
    expect(through >= 12 && outside == 0 && asked >= through && d.through >= through, "ways through short pieces are records between contigs, asked as a whole");
    expect(lone == 0, "letters of single molecules are letters of the text");
    none(judge(s, d), "ways through pieces");
}
// A contig that ends in letters the genome does not have: the reads of the neighbour put them right, and the letters round them stay.
void wrongTip() {
    Sample s = thin(12);
    const string g = s.raw.genomes[1];
    const auto x = s.at[3], y = s.at[4];
    string l = g.substr(x[1], y[1] - x[1] + 40);                 // 40 letters shared, two of the last ones wrong
    for (const int i : {2, 5}) { char& c = l[l.size() - i]; c = c == 'A' ? 'C' : 'A'; }
    s.raw.contigs[3] = l;
    s.at[3][2] = y[1] + 40;
    const Decided d = ask(s.raw, s.raw.sequence());
    bool found = false;
    for (const Join& j : d.joins) {
        if (j.a != 7 || j.b != 8) continue;
        found = true;
        const string whole = l.substr(0, l.size() - j.trimA) + j.text + s.raw.contigs[4].substr(j.trimB), truth = g.substr(x[1], y[2] - x[1]);
        int wrong = 0, open = 0;
        for (size_t i = 0; i < std::min(whole.size(), truth.size()); ++i) { open += whole[i] == 'N'; wrong += whole[i] != 'N' && whole[i] != truth[i]; }
        expect(j.gap == -40 && whole.size() == truth.size() && wrong == 0 && open <= 2, "ends that disagree are written anew, with the letters of the reads or N");
    }
    expect(found, "a contig with a wrong tip is joined all the same");
}
// No contig is long: the library is learned from what there is.
void shortContigs() {
    const Sample s = thin(9, false, 4000);
    const Pairs pairs = withFalsePairs(s.raw, 0.01);
    Care old;
    old.thin = false;
    const Decided before = ask(s.raw, pairs, 4, old), d = ask(s.raw, pairs);
    expect(before.joins.empty() && !before.idle.empty(), "from long contigs alone nothing is learned, and it says so");
    const Told t = judge(s, d);
    std::printf("  short contigs: %zu contigs, %d joins, %d links\n", s.raw.contigs.size(), t.joins, t.links);
    expect(t.joins >= 40, "with the short ones it works");
    none(t, "short contigs");
    // the lengths: as in one long contig, though long molecules seldom fit into a short one
    Learning way;
    way.shortContigs = true;
    Raw whole;
    whole.chromosome(40);
    const double truth = makeState(whole.contigs, whole.closed, whole.graph, source(whole.sequence()), 2).lib.reach;
    Sample tiny;
    std::mt19937 r(15);
    cut(tiny, random(r, 300000), 9, vector<int>(1000, 900), [](int) { return 0; });
    const Library l = makeState(tiny.raw.contigs, tiny.raw.closed, tiny.raw.graph, source(tiny.raw.sequence()), 2, way).lib;
    double all = 0, sum = 0;
    for (size_t i = 0; i < l.insert.size(); ++i) { all += l.insert[i]; sum += l.insert[i] * static_cast<double>(i); }
    std::printf("  lengths from contigs of 900 letters: mean %.1f, reach %d (in one long contig %.0f)\n", sum / all, l.reach, truth);
    expect(std::fabs(sum / all - 350) < 4 && std::fabs(l.reach - truth) < 20, "the lengths of the molecules are not cut by the length of the contigs");
}
void nothingToDo() {
    Sample s;
    s.raw.chromosome(20);
    s.at.push_back({{0, 0, 60000}});
    std::mt19937 r(8);
    const string b = random(r, 90000);
    s.raw.genomes.push_back(b);
    s.raw.depth.push_back(20);
    s.raw.contig("whole", b);
    const Decided d = ask(s.raw, s.raw.sequence());
    expect(d.joins.empty() && d.links.empty(), "nothing to join, nothing joined");
    const Decided no = ask(s.raw, std::make_shared<vector<Pair>>());
    expect(no.joins.empty() && no.links.empty() && !no.idle.empty(), "without reads nothing is done, and it says so");
    expect(ts::secondlayer::solve({}, {}, Graph(), source(s.raw.sequence()), 1).joins.empty(), "no contigs, no answer");
}
// Places where the solvers may see something, and must not say it.
void traps() {
    Sample s = thin(12);
    std::mt19937 r(21);
    auto molecule = [&](const string& g, double depth) { s.raw.genomes.push_back(g); s.raw.depth.push_back(depth); return static_cast<int>(s.raw.genomes.size()) - 1; };
    // one contig for a repeat of the genome: four ends look at it, and nothing says which two belong together
    const string copy = random(r, 700), a = random(r, 9000), b = random(r, 8000), c = random(r, 7000);
    int m = molecule(a + copy + b + copy + c, 12);
    const int repeat = static_cast<int>(s.raw.contigs.size()) + 1;
    for (const string& x : {a, copy, b, c}) { s.raw.contig("r", x); s.at.push_back({{m, 0, 0}}); }
    // rows of repeats that no read crosses
    for (int k = 0; k < 6; ++k) {
        const string unit = random(r, 60), x = random(r, 5000), y = random(r, 5000);
        m = molecule(x + unit + unit + unit + unit + y, 12);
        s.raw.contig("before", x + unit.substr(0, 40)); s.at.push_back({{m, 0, 5040}});
        s.raw.contig("behind", unit.substr(20) + y); s.at.push_back({{m, 5200, 10240}});
    }
    // the same 22 letters behind one end and before the other, with something else between them
    for (int i = 0; i < 40; ++i) {
        const string x = random(r, 2500), y = random(r, 2500), same = random(r, 22);
        m = molecule(x + same + random(r, 80) + same + y, 3);
        s.raw.contig("before", x); s.at.push_back({{m, 0, 2500}});
        s.raw.contig("behind", y); s.at.push_back({{m, 2624, 5124}});
    }
    const Decided d = ask(s.raw, s.raw.sequence());
    int touched = 0;
    for (const Join& j : d.joins) touched += j.a >> 1 == repeat || j.b >> 1 == repeat;
    expect(touched == 0, "a repeat with two neighbours on either side stays open");
    const Told t = judge(s, d);
    std::printf("  traps: %d joins, %d links\n", t.joins, t.links);
    none(t, "rows of repeats and words that stand twice");
}
void closedContigs() {
    Sample s = thin(9);
    for (size_t i = 5; i < 12; ++i) s.raw.closed[i] = 1;
    int touched = 0;
    const Decided d = ask(s.raw, s.raw.sequence());
    for (const auto* list : {&d.joins, &d.links}) for (const Join& j : *list) touched += s.raw.closed[j.a >> 1] || s.raw.closed[j.b >> 1];
    expect(touched == 0 && !d.joins.empty(), "closed contigs are left alone");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    agreement();
    letters();
    copiesOfOneMolecule();
    wordThatStandsTwice();
    row();
    folded();
    loneReadThatContradicts();
    readThatJumps();
    copyWithTwoNeighbours();
    slippedLetter();
    disputedLetter();
    waysTurned();
    nothingToDo();
    closedContigs();
    thinGenome();
    waysThroughPieces();
    wrongTip();
    shortContigs();
    traps();
    return v3r::finish("test_second_layer");
}
