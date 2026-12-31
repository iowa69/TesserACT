// The second layer (second_layer.h) on made-up samples: who has to agree on a join, what the reads must bear out, and that nothing but the
// letters counts. What may never happen is checked at every place: a wrong neighbour, a wrong distance, a letter that is not in the genome.
#include "rule_count.h"
#include "end_bridge.h"
#include "end_samples.h"
#include "second_layer.h"
#include "second_layer_grow.h"
#include "second_layer_runs.h"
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

// Two that say the same are surer than each of them (TESSERACT_LAYER_CONFIRM): beside the trial it is enough that another solver leans to the pair.
void confirmed() {
    using namespace ts::secondlayer;
    std::mt19937 r(43);
    vector<string> c;
    for (int i = 0; i < 6; ++i) c.push_back(random(r, 2000));
    const string t = "ACGTTGCAAC";
    Join lean = join(1, 2, 10, t);
    lean.p = 0.7;
    auto told = [&](const vector<std::pair<int, Join>>& named, const vector<std::pair<int, Join>>& leaning) {
        Named n;
        for (const auto& x : named) (x.second.exact ? n.by[x.first].joins : n.by[x.first].links).push_back(x.second);
        for (const auto& x : leaning) n.by[x.first].leaning.push_back(x.second);
        return vote(c, n, nullptr);
    };
    Decided d = told({{Trial, join(1, 2, 10, t)}}, {{Odds, lean}});
    expect(d.joins.empty() && d.links.empty(), "without the switch a solver that leans says nothing");
    const struct Switch { Switch() { setenv("TESSERACT_LAYER_CONFIRM", "1", 1); } ~Switch() { unsetenv("TESSERACT_LAYER_CONFIRM"); } } on;
    d = told({{Trial, join(1, 2, 10, t)}}, {{Odds, lean}});
    expect(d.joins.size() == 1 && d.joins[0].text == t && d.joins[0].p == 0.999, "the trial names it and another leans to it: a join, as sure as the trial");
    expect(d.joins.size() == 1 && d.joins[0].reason == "trial+odds_leaning", "and the reason says who only leans");
    d = told({{Trial, join(1, 2, 10, t)}}, {{Local, turned(lean)}});
    expect(d.joins.size() == 1 && d.joins[0].text == t, "told from the other side it is the same");
    d = told({{Trial, join(1, 2, 10, t)}}, {});
    expect(d.joins.empty() && d.links.empty(), "the trial alone is still not enough");
    d = told({{Odds, join(1, 2, 10, t)}}, {{Local, lean}, {Trial, lean}});
    expect(d.joins.empty() && d.links.empty(), "nobody can confirm where the trial names nothing");
    d = told({{Trial, link(1, 2, 10, 20)}}, {{Odds, lean}});
    expect(d.joins.empty() && d.links.empty(), "nor where the trial does not know the distance");
    Join other = join(1, 2, 11, t + "A");
    other.p = 0.7;
    d = told({{Trial, join(1, 2, 10, t)}}, {{Odds, other}});
    expect(d.joins.empty() && d.links.empty(), "another distance confirms nothing");
    d = told({{Trial, join(1, 2, 10, t)}, {Local, join(1, 4, 10, t)}}, {{Odds, lean}});
    expect(d.joins.empty() && d.links.empty(), "nor does it where somebody names another neighbour of the first end");
    d = told({{Trial, join(1, 2, 10, t)}, {Local, link(2, 5, 30, 20)}}, {{Odds, lean}});
    expect(d.joins.empty() && d.links.empty(), "or of the second one");
    d = told({{Trial, join(1, 2, 10, t)}, {Odds, join(1, 2, 10, t)}}, {});
    expect(d.joins.size() == 1 && d.joins[0].reason == "odds+trial", "what two solvers name is a join as before");
    // the price up to which it is made: the least sure of the trial's word and of the distance by the one that knows it better
    expect(d.joins.size() == 1 && price(d.joins[0]) == 999, "wrong once in a thousand: made up to 999 to 1");
    lean.pGap = 0.95;
    d = told({{Trial, join(1, 2, 10, t)}}, {{Odds, lean}});
    expect(d.joins.size() == 1 && price(d.joins[0]) == 19 && d.joins[0].p == 0.95, "a distance that is wrong once in twenty: up to 19 to 1, and the join is no surer than that");
    Join better = lean;
    better.pGap = 0.98;
    d = told({{Trial, join(1, 2, 10, t)}}, {{Odds, lean}, {Local, better}});
    expect(d.joins.size() == 1 && price(d.joins[0]) == 49, "one that knows the distance better is enough");
    Join shaky = join(1, 2, 10, t);
    shaky.p = 0.9;
    d = told({{Trial, shaky}}, {{Odds, better}});
    expect(d.joins.size() == 1 && price(d.joins[0]) == 9, "never surer than the trial");
}

// The trial leaves a pair open only for a second neighbour or an open order, and both others name it (TESSERACT_LAYER_OUTVOTED).
void outvoted() {
    using namespace ts::secondlayer;
    std::mt19937 r(47);
    vector<string> c;
    for (int i = 0; i < 6; ++i) c.push_back(random(r, 2000));
    const string t = "ACGTTGCAAC";
    Join seen = join(1, 2, 10, "");                              // the trial gives no letters for a pair that it leaves open
    auto told = [&](const vector<std::pair<int, Join>>& named, const vector<Join>& torn) {
        Named n;
        for (const auto& x : named) (x.second.exact ? n.by[x.first].joins : n.by[x.first].links).push_back(x.second);
        n.by[Trial].torn = torn;
        return vote(c, n, nullptr);
    };
    const auto nothing = [](const Decided& d) { return d.joins.empty() && d.links.empty(); };
    const vector<std::pair<int, Join>> both = {{Odds, join(1, 2, 10, t)}, {Local, turned(join(1, 2, 10, t))}};
    expect(nothing(told(both, {seen})), "without the switch the trial cannot be outvoted");
    const struct Switch { Switch() { setenv("TESSERACT_LAYER_OUTVOTED", "1", 1); } ~Switch() { unsetenv("TESSERACT_LAYER_OUTVOTED"); } } on;
    Decided d = told(both, {seen});
    expect(d.joins.size() == 1 && d.joins[0].text == t && d.joins[0].reason == "odds+local_outvoting_trial", "both others name what it leaves open: a join, and the reason says so");
    expect(d.joins.size() == 1 && string(madeBy(d.joins[0])) == ":rule=outvoted", "it is marked for the tables");
    Join less = join(1, 2, 10, t);
    less.p = 0.9;
    d = told({{Odds, join(1, 2, 10, t)}, {Local, less}}, {seen});
    expect(d.joins.size() == 1 && price(d.joins[0]) == 9 && d.joins[0].p == 0.9, "it is as sure as the less sure of the two");
    d = told(both, {turned(seen)});
    expect(d.joins.size() == 1 && d.joins[0].text == t, "told from the other side it is the same");
    d = told(both, {link(1, 2, 25, 20)});
    expect(d.joins.size() == 1 && d.joins[0].gap == 10, "the trial need not know the distance");
    expect(nothing(told(both, {join(1, 2, 11, "")})), "but where it knows another one, nothing is made");
    expect(nothing(told(both, {})), "a pair of which the trial has no word stays open");
    expect(nothing(told({{Odds, join(1, 2, 10, t)}}, {seen})), "one of the others is not enough");
    expect(nothing(told({{Odds, join(1, 2, 10, t)}, {Local, join(1, 2, 11, t + "A")}}, {seen})), "nor are two that differ in the distance");
    expect(nothing(told({{Odds, join(1, 2, 10, t)}, {Local, link(1, 2, 10, 20)}}, {seen})), "nor one that only estimates it");
    d = told({{Odds, join(1, 2, 10, t)}, {Local, join(1, 2, 10, t)}, {Trial, join(2, 5, 30, random(r, 30))}}, {seen});
    expect(nothing(d), "where the trial itself names another neighbour, nothing is made");
    d = told({{Trial, join(1, 2, 10, t)}, {Odds, join(1, 2, 10, t)}, {Local, join(1, 2, 10, t)}}, {});
    expect(d.joins.size() == 1 && d.joins[0].reason == "odds+trial+local" && string(madeBy(d.joins[0])).empty(), "what all three name is a join as before, without a mark");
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

// Joins of 5 to 10 letters, every third one between contigs with a wrong letter near the end, so that 30 letters are given up at either side.
// TESSERACT_LAYER_LAW_GAP: how usual its distance is does not depend on what is given up. No wrong distance is proven either way.
void lawOfDistances() {
    std::mt19937 r(7);
    const int cut = 30;
    Raw raw;
    raw.chromosome(8);
    vector<Join> right, wrong;
    for (int i = 0; i < 60; ++i) {
        const string g = random(r, 3600);
        const int gap = 5 + static_cast<int>(r() % 6), a = static_cast<int>(raw.contigs.size());
        raw.genomes.push_back(g);
        raw.depth.push_back(2 + static_cast<double>(r() % 5));
        string x = g.substr(0, 1800), y = g.substr(1800 + gap);
        const bool foul = i % 3 == 0;
        if (foul) for (char* c : {&x[1800 - cut], &y[cut - 1]}) *c = *c == 'A' ? 'C' : 'A';
        raw.contig("a", x);
        raw.contig("b", y);
        right.push_back(foul ? join(2 * a + 1, 2 * a + 2, gap, g.substr(1800 - cut, gap + 2 * cut), cut, cut) : join(2 * a + 1, 2 * a + 2, gap, g.substr(1800, gap)));
        wrong.push_back(right.back());
        ++wrong.back().gap;
        wrong.back().text.insert(wrong.back().text.size() / 2, 1, "ACGT"[r() & 3]);
    }
    const auto pairs = raw.sequence();
    const State s = makeState(raw.contigs, raw.closed, raw.graph, source(pairs), 2);
    const auto was = ts::secondlayer::Witnesses(s, 2).weigh(right);
    setenv("TESSERACT_LAYER_LAW_GAP", "1", 1);
    ts::secondlayer::Witnesses now(s, 2);
    const auto is = now.weigh(right), no = now.weigh(wrong);
    unsetenv("TESSERACT_LAYER_LAW_GAP");
    expect(ts::fired::count(ts::fired::LayerLawGap) > 0, "the log counts the joins that are asked with another distance");
    double most = 1;
    int proven = 0, before = 0, lies = 0;
    bool same = true;
    for (size_t i = 0; i < is.size(); ++i) {
        if (!right[i].trimA) same = same && was[i].wrong == is[i].wrong;
        else if (was[i].wrong < 0.5) most = std::max(most, was[i].wrong / is[i].wrong);
        proven += is[i].proven();
        before += was[i].proven();
        lies += no[i].proven();
    }
    expect(same, "where no letters are given up nothing changes");
    expect(most > 10 && proven >= before && proven > 50, "where they are, a usual distance is one (up to " + std::to_string(static_cast<int>(most)) + " times too doubtful before)");
    expect(lies == 0, "a distance one letter too long is proven nowhere");
}

// An overlap with its letters given up at the second contig, at the first, or some at each. TESSERACT_LAYER_TRIM_BOTH: that is one record, and the
// same evidence.
void overlapForms() {
    std::mt19937 r(5);
    Raw raw;
    raw.chromosome(12);
    vector<Join> form[3];
    for (int i = 0; i < 20; ++i) {
        const string g = random(r, 3600);
        const int n = 20 + static_cast<int>(r() % 40), a = static_cast<int>(raw.contigs.size());
        raw.genomes.push_back(g);
        raw.depth.push_back(4 + static_cast<double>(r() % 8));
        raw.contig("a", g.substr(0, 1800));
        raw.contig("b", g.substr(1800 - n));
        form[0].push_back(join(2 * a + 1, 2 * a + 2, -n, "", 0, n));
        form[1].push_back(join(2 * a + 1, 2 * a + 2, -n, "", n, 0));
        form[2].push_back(join(2 * a + 1, 2 * a + 2, -n, "", n / 2, n - n / 2));
    }
    const auto pairs = raw.sequence();
    const State s = makeState(raw.contigs, raw.closed, raw.graph, source(pairs), 2);
    setenv("TESSERACT_LAYER_TRIM_BOTH", "1", 1);
    ts::secondlayer::Witnesses W(s, 2);
    const auto one = W.weigh(form[0]), two = W.weigh(form[1]), three = W.weigh(form[2]);
    unsetenv("TESSERACT_LAYER_TRIM_BOTH");
    expect(ts::fired::count(ts::fired::LayerTrimBoth) == form[1].size() + form[2].size(), "the log counts the joins with letters given up at the first contig");
    const auto old = ts::secondlayer::Witnesses(s, 2).weigh(form[0]), other = ts::secondlayer::Witnesses(s, 2).weigh(form[1]);
    bool same = true, kept = true, differ = false;
    int proven = 0;
    for (size_t i = 0; i < one.size(); ++i) {
        same = same && one[i].weakest == two[i].weakest && one[i].weakest == three[i].weakest && one[i].proven() == two[i].proven() && one[i].proven() == three[i].proven();
        kept = kept && old[i].weakest == one[i].weakest && old[i].wrong == one[i].wrong;
        differ = differ || other[i].weakest != two[i].weakest;
        proven += one[i].proven();
    }
    expect(same && differ && proven > 15, "an overlap is proven or not, however its letters are given up");
    expect(kept, "given up at the second contig alone it is judged as before");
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
// Switches that are on as long as this lives.
struct Rules {
    vector<const char*> names;
    explicit Rules(vector<const char*> n) : names(std::move(n)) { for (const char* x : names) setenv(x, "1", 1); }
    ~Rules() { for (const char* x : names) unsetenv(x); }
};
// How often reads err is counted over all reads (TESSERACT_LAYER_ALL_READS): the state keeps every read that errs, and of the good ones only
// those near an end.
double toldRate(const string& log, const string& what, const string& of) {
    const size_t p = log.find(what), q = p == string::npos ? p : log.find(" " + of + ":", p);
    return q == string::npos ? -1 : std::atof(log.c_str() + q + of.size() + 2);
}
void ratesOverAllReads() {
    std::mt19937 r(21);
    Raw raw;
    raw.chromosome(20);
    raw.graph.overlap = 30;
    raw.error = 0;
    const string g = random(r, 6000);
    raw.genomes.push_back(g);
    raw.depth.push_back(20);
    raw.contig("a", g.substr(0, 3000));
    raw.contig("b", g.substr(3000));
    const auto pairs = raw.sequence();
    // one letter lost in the middle of a few reads, wherever they stand; how often runs of four are counted wrongly by that
    int slipped = 0;
    double letters = 0;
    for (Pair& p : *pairs)
        for (int m = 0; m < 2; ++m) {
            letters += 150 - 2 * 23;
            if (r() % 200) continue;
            p.seq[m].erase(static_cast<size_t>(60 + r() % 30), 1);
            p.qual[m].pop_back();
            ++slipped;
        }
    const State s = makeState(raw.contigs, raw.closed, raw.graph, source(pairs), 2);
    double kept = 0, runs = 0, spread = 0;
    for (size_t n = 0; n < s.lib.quietReads.size(); ++n) kept += static_cast<double>(s.lib.quietReads[n]);
    expect(kept == 2 * static_cast<double>(s.lib.plain) && s.fragments.size() + s.lib.plain == pairs->size(), "every pair is kept or counted");
    double stand = 0;
    for (const auto& f : s.fragments) if (!f.copy) stand += s.lib.standsFor(f);
    expect(std::abs(stand / (static_cast<double>(pairs->size()) * s.lib.unique()) - 1) < 0.01, "the kept pairs stand for all");
    for (size_t l = 1; l < s.lib.quietRuns.size(); ++l) { runs += static_cast<double>(s.lib.quietRuns[l]); spread += static_cast<double>(l * s.lib.quietRuns[l]); }
    expect(std::abs(spread / runs - 4.0 / 3) < 0.03 && spread / kept > 150 - 2 * 31 - 2 && spread / kept < 150 - 2 * 31, "the runs of a random text, but for those at the rims of a read, where nobody would see them miscounted");
    const string what = "a_letter_too_many_or_too_few_per_letter";
    const double truth = slipped / letters, before = toldRate(ts::secondlayer::Witnesses(s, 2).learned(), what, "1");
    setenv("TESSERACT_LAYER_ALL_READS", "1", 1);
    const double now = toldRate(ts::secondlayer::Witnesses(s, 2).learned(), what, "1");
    unsetenv("TESSERACT_LAYER_ALL_READS");
    expect(before > 4 * truth, "counted near the ends alone, slips are far too frequent (" + std::to_string(before / truth) + " times)");
    expect(now > truth / 2 && now < 2 * truth, "counted over all reads they are as frequent as they are (" + std::to_string(now / truth) + " times)");
    const auto runsOf = [&](bool all) {
        if (all) setenv("TESSERACT_LAYER_ALL_READS", "1", 1);
        const Decided d = ask(raw, pairs);
        unsetenv("TESSERACT_LAYER_ALL_READS");
        string t;
        for (const string& l : d.log) t += l + "\n";
        return toldRate(t, "miscounted_runs", "3");
    };
    const double some = runsOf(false), all = runsOf(true);
    expect(all > 0 && some > 4 * all, "and so are miscounted runs of one letter (" + std::to_string(some) + " and " + std::to_string(all) + ")");
}
// The same for the share of reads with many errors (TESSERACT_BRIDGE_ALL_READS): in one pair of two hundred a part of one read fits nowhere, and the
// other one has eight wrong letters.
void poorReadsOverAll() {
    std::mt19937 r(23);
    Raw raw;
    raw.chromosome(20);
    raw.graph.overlap = 30;
    raw.error = 0;
    const string g = random(r, 40000);
    raw.genomes.push_back(g);
    raw.depth.push_back(20);
    raw.contig("a", g.substr(0, 20000));
    raw.contig("b", g.substr(20000));
    const auto pairs = raw.sequence();
    for (Pair& p : *pairs) {
        if (r() % 200) continue;
        for (int i = 0; i < 8; ++i) { char& c = p.seq[0][static_cast<size_t>(15 + 15 * i)]; c = c == 'A' ? 'C' : 'A'; }
        for (size_t i = 100; i < p.seq[1].size(); ++i) p.seq[1][i] = "ACGT"[r() % 4];
    }
    const State s = makeState(raw.contigs, raw.closed, raw.graph, source(pairs), 2);
    const auto poor = [&](vector<const char*> on) { const Rules rules(std::move(on)); return ts::endbridge::poorReads(s); };
    const auto old = poor({}), now = poor({"TESSERACT_BRIDGE_ALL_READS"});
    expect(old.first > 0.0075 && now.first > 0.00125 && now.first < 0.005, "one read in four hundred has many errors: " + std::to_string(old.first) + ", over all reads " + std::to_string(now.first));
}
// A molecule shorter than its reads: behind its other end they show the adapter. That is no contradiction (TESSERACT_LAYER_FOREIGN); what they show
// before that end is.
void adapterBehindTheMolecule() {
    std::mt19937 r(22);
    const string mid = random(r, 30), tail[2] = {random(r, 50), random(r, 50)}, elsewhere = random(r, 40);
    for (const bool foreign : {false, true}) {
        Place p(mid);
        p.molecule(60, 330);
        p.molecule(75, 350);
        const string piece = p.a.substr(p.a.size() - 60) + (foreign ? elsewhere : mid + p.b.substr(0, 10));     // a hundred letters
        Pair x;
        x.seq[0] = piece + tail[0];
        x.seq[1] = rc(piece) + tail[1];
        for (int m = 0; m < 2; ++m) x.qual[m].assign(150, static_cast<char>(33 + 35));
        p.pairs->push_back(x);
        const ts::secondlayer::Proof was = p.weigh(30, mid);
        setenv("TESSERACT_LAYER_FOREIGN", "1", 1);
        const size_t fired = ts::fired::count(ts::fired::LayerForeign);
        const ts::secondlayer::Proof is = p.weigh(30, mid);
        unsetenv("TESSERACT_LAYER_FOREIGN");
        expect(was.foreign == 1 && was.hanging == is.hanging, "a tail of adapter was taken for a contradiction");
        if (foreign) expect(is.foreign == 1 && is.wrong == was.wrong, "a molecule that says something else before its end still contradicts");
        else expect(is.foreign == 0 && is.wrong < was.wrong && is.proven() && ts::fired::count(ts::fired::LayerForeign) > fired, "what comes behind the end of the molecule does not");
    }
}
// A good read over the place with an error in its last letter: no contradiction. With all letters behind the place other ones it is.
void errorAtTheRim() {
    std::mt19937 r(23);
    const string mid = random(r, 30), elsewhere = random(r, 40);
    for (const int wrong : {1, 40}) {
        Place p(mid);
        p.molecule(75, 350);
        Pair x;
        const string g = p.a + mid + p.b;
        x.seq[0] = g.substr(p.a.size() - 80, 150);                  // 80 letters of a, all between, 40 of b
        x.seq[1] = rc(g.substr(p.a.size() + 150, 150));
        if (wrong == 1) x.seq[0][149] = x.seq[0][149] == 'A' ? 'C' : 'A';
        else x.seq[0].replace(110, 40, elsewhere);
        for (int m = 0; m < 2; ++m) x.qual[m].assign(150, static_cast<char>(33 + 35));
        p.pairs->push_back(x);
        setenv("TESSERACT_LAYER_FOREIGN", "1", 1);
        const ts::secondlayer::Proof is = p.weigh(30, mid);
        unsetenv("TESSERACT_LAYER_FOREIGN");
        const ts::secondlayer::Proof was = p.weigh(30, mid);
        expect(was.foreign == 1, "a single wrong letter at the rim of a read was taken for a contradiction");
        expect(is.foreign == (wrong > 1), wrong > 1 ? "a read that goes elsewhere behind the place still contradicts" : "it is an error");
    }
}
// The two reads of a molecule differ in a letter: it is the one of the better read, when that is so much better, and unknown when both are good.
void matesThatDiffer() {
    std::mt19937 r(26);
    const string mid = random(r, 30);
    for (const int quality : {10, 35}) {
        Place p(mid);
        const string g = p.a + mid + p.b;
        const size_t from = p.a.size() - 75;                        // a molecule of 200 letters: both reads know all of the place
        Pair x;
        x.seq[0] = g.substr(from, 150);
        x.seq[1] = rc(g.substr(from + 50, 150));
        for (int m = 0; m < 2; ++m) x.qual[m].assign(150, static_cast<char>(33 + 35));
        const size_t at = 149 - (75 + 15 - 50);                     // letter 15 of the place in the second read
        x.seq[1][at] = x.seq[1][at] == 'A' ? 'C' : 'A';
        x.qual[1][at] = static_cast<char>(33 + quality);
        p.pairs->push_back(x);
        State s = makeState(p.raw.contigs, p.raw.closed, p.raw.graph, source(p.pairs), 2);
        s.lib.seenQ[10] = 100000; s.lib.wrongQ[10] = 10000;
        s.lib.seenQ[35] = 1000000; s.lib.wrongQ[35] = 500;
        const vector<Join> asked{join(2 * p.first + 1, 2 * p.first + 2, 30, mid)};
        const string was = ts::secondlayer::Witnesses(s, 2).weigh(asked)[0].text;
        setenv("TESSERACT_LAYER_FOREIGN", "1", 1);
        const string is = ts::secondlayer::Witnesses(s, 2).weigh(asked)[0].text;
        unsetenv("TESSERACT_LAYER_FOREIGN");
        string open = mid;
        open[15] = 'N';
        expect(was == open && is == (quality == 10 ? mid : open), quality == 10 ? "a poor letter does not hide the good one of its own molecule" : "two good ones that differ leave it open");
    }
}
// So many runs of `length` this sample has seen, and none of them was miscounted: a read miscounts one in about as many.
State knowing(State s, int length, uint64_t runs) {
    s.lib.quietRuns.resize(std::max(s.lib.quietRuns.size(), static_cast<size_t>(length) + 1), 0);
    s.lib.quietRuns[static_cast<size_t>(length)] += runs;
    return s;
}
// A longer run is miscounted at least as often as a shorter one. A length with few runs takes the rate of the longer ones, never that of the shorter.
void ratesOfRuns() {
    std::mt19937 r(31);
    Place p(random(r, 60));
    const State s = knowing(knowing(makeState(p.raw.contigs, p.raw.closed, p.raw.graph, source(p.pairs), 2), 5, 1000000), 11, 400);
    const vector<double> was = ts::secondlayer::miscountedRuns(s);
    const Rules on({"TESSERACT_LAYER_ALL_READS"});
    const vector<double> is = ts::secondlayer::miscountedRuns(s);
    expect(std::is_sorted(is.begin(), is.end()) && std::is_sorted(was.begin(), was.end()), "a longer run is never easier");
    expect(is[5] < 1e-5 && is[10] == is[11] && is[11] > 50 * is[5] && is[11] < 0.003, "ten, of which there are few, are as hard as eleven: " + std::to_string(is[10]) + ", eleven " + std::to_string(is[11]));
    expect(is[12] >= 0.3 && is[40] >= 0.3, "what is longer than all that is known stays unknown: " + std::to_string(is[12]));
}
// A row of nine of the same letter in the gap. Where a read miscounts nine more often than one letter in a hundred may be wrong, one molecule alone
// cannot prove that they are nine, and two can. Where it does so less often the row stands, and the table names the chance.
void rowsThatOneMoleculeCounts() {
    std::mt19937 r(27);
    string mid = random(r, 40);
    mid.replace(14, 11, "GTTTTTTTTTG");
    const Rules on({"TESSERACT_LAYER_ALL_READS"});
    for (const int molecules : {1, 2}) for (const uint64_t runs : {40, 150}) {
        Place p(mid);
        for (int i = 0; i < molecules; ++i) p.molecule(70 + 10 * i, 350);
        const State s = knowing(makeState(p.raw.contigs, p.raw.closed, p.raw.graph, source(p.pairs), 2), 9, runs);
        const ts::secondlayer::Proof is = ts::secondlayer::Witnesses(s, 2).weigh({join(2 * p.first + 1, 2 * p.first + 2, 40, mid)})[0];
        const double once = ts::secondlayer::miscounts(ts::secondlayer::miscountedRuns(s), 9);
        int open = 0, named = 0, outside = 0;
        for (const auto& l : is.lone) { open += l.count; const bool in = l.at >= 15 && l.at <= 23; named += in && l.wrong >= once; outside += l.count && !in; }
        const string which = std::to_string(molecules) + " molecules, a read miscounts nine with " + std::to_string(once) + ": ";
        expect((once > 0.01) == (runs == 40), which + "the sample is as meant");
        expect(is.text == mid && outside == 0 && open == (molecules == 1 && runs == 40), which + std::to_string(open) + " letters open");
        expect(molecules == 2 || named == 1, which + "the table names the chance once");
    }
}
// The same behind an end that grows (TESSERACT_LAYER_GROW): the row lies in the gap, or begins in the contig, or the text ends in it.
void rowsBehindAnEnd() {
    const Rules on({"TESSERACT_LAYER_ALL_READS"});
    std::mt19937 r(29);
    const string plain = random(r, 700);
    const auto row = [&](size_t n) { string t = plain; return t.replace(40, n + 2, "G" + string(n, 'T') + "G"); };       // from letter 41 on
    const string mid = row(11);
    string starts = plain;
    starts.replace(0, 9, "TTTTTTTTG");
    const auto grownBy = [&](Place& p, uint64_t runs) { return ts::secondlayer::grow(knowing(makeState(p.raw.contigs, p.raw.closed, p.raw.graph, source(p.pairs), 2), 11, runs), 2)[static_cast<size_t>(2 * p.first + 1)]; };
    const auto told = [](const ts::secondlayer::Grown& g) { string t = std::to_string(g.text.size()) + " letters, rows:"; for (const auto& i : g.counted) t += " " + std::to_string(i.at) + (i.count ? " open " : " ") + std::to_string(i.wrong); return t; };
    const auto rows = [](const ts::secondlayer::Grown& g, int at, bool open) { return g.counted.size() == 1 && g.counted[0].at == at && g.counted[0].count == open; };
    for (const int molecules : {1, 2}) {
        Place p(mid);
        for (int i = 0; i < molecules; ++i) p.molecule(300 + 20 * i, 400 + 30 * i);
        const ts::secondlayer::Grown g = grownBy(p, 150);
        expect(g.text.size() > 80 && g.text == mid.substr(0, g.text.size()), "the end grows over the row: " + told(g));
        expect(molecules == 1 ? rows(g, 51, false) && g.counted[0].wrong > 0.002 : g.counted.empty(), molecules == 1 ? "a row that one molecule counted stands with its chance: " + told(g) : "one that two counted stands as it is");
    }
    {
        Place p(mid);                                         // reads miscount eleven too often for one of them: nothing behind the row is sure
        p.molecule(300, 400);
        const ts::secondlayer::Grown g = grownBy(p, 40);
        expect(g.text == mid.substr(0, 51) && g.counted.empty(), "the end stops in the row, without the letter in doubt: " + told(g));
    }
    {
        Place p(mid);                                         // a second read ends in the row, so all its letters have two molecules, and its length has one
        p.molecule(300, 400);
        p.molecule(300, 352);
        const ts::secondlayer::Grown g = grownBy(p, 40);
        expect(g.text.size() > 80 && g.text == mid.substr(0, g.text.size()) && !g.counted.empty() && g.counted[0].at >= 41 && g.counted[0].at <= 51 && g.counted[0].count, "one letter of the row is open: " + told(g));
    }
    {
        Place p(starts);
        p.a.replace(2996, 4, "GTTT");
        p.raw.contigs[static_cast<size_t>(p.first)] = p.a;
        p.molecule(300, 400);
        const ts::secondlayer::Grown g = grownBy(p, 150);
        expect(g.text.size() > 80 && g.text == starts.substr(0, g.text.size()) && !g.counted.empty() && g.counted[0].at == 7, "of a row that begins in the contig a letter behind the end is named: " + told(g));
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
// The price of a wrong join as the owner of the sample sets it (TESSERACT_LAYER_BAR), agreement that counts (TESSERACT_LAYER_CONFIRM), and one doubt
// that is not counted twice (TESSERACT_LAYER_DOUBT_ONCE): more joins where the genome is thin, none of them wrong; 100 is what holds without a word.
void priceOfAJoin() {
    const Sample s = thin(4);
    const Pairs pairs = s.raw.sequence();
    const Told plain = judge(s, ask(s.raw, pairs));
    const string all = written(ask(s.raw, pairs));
    setenv("TESSERACT_LAYER_BAR", "100", 1);
    expect(written(ask(s.raw, pairs)) == all, "a price of 100 is the price without a word");
    setenv("TESSERACT_LAYER_BAR", "5", 1);
    const Told cheap = judge(s, ask(s.raw, pairs));
    setenv("TESSERACT_LAYER_BAR", "10000", 1);
    const Told dear = judge(s, ask(s.raw, pairs));
    unsetenv("TESSERACT_LAYER_BAR");
    expect(written(ask(s.raw, pairs)) == all, "and holds again when the word is gone");
    Told more;
    { const Rules on({"TESSERACT_LAYER_CONFIRM", "TESSERACT_LAYER_DOUBT_ONCE"}); more = judge(s, ask(s.raw, pairs)); }
    std::printf("  price of a wrong join: 10000: %d joins, 100: %d, 5: %d; at 100 with agreement that counts: %d; wrong letters %d, %d, %d, %d\n", dear.joins, plain.joins, cheap.joins, more.joins, dear.letters, plain.letters, cheap.letters, more.letters);
    expect(dear.joins < plain.joins && plain.joins < cheap.joins, "the dearer a wrong join, the fewer joins");
    expect(more.joins > plain.joins, "agreement that counts joins more at the same price");
    // Letters keep their own price, at every price of a join: of so thin a genome one of a hundred single ones may be wrong.
    expect(plain.neighbour + plain.distance + more.neighbour + more.distance + cheap.neighbour + cheap.distance == 0, "and none of the joins is wrong");
    expect(more.letters <= plain.letters + more.joins - plain.joins, "nor do more joins bring more wrong letters than one each");
}
// Gaps so wide that the reads over the two ends do not meet, but mates of reads that stand before the ends lie between them
// (TESSERACT_LAYER_GAP_MATES). All rules of the thin places together: more joins, none of them wrong, and nothing but the letters counts.
void matesInTheGap() {
    Sample s;
    std::mt19937 r(25);
    s.raw.chromosome(12);
    s.at.push_back({{0, 0, 60000}});
    string g = random(r, 260000);
    const string gene = random(r, 1800);
    for (const int p : {60000, 130000, 200000}) g.replace(p, gene.size(), gene);
    cut(s, g, 7, sizes(4, 200, 500, 6000), [](int i) { return 120 + (i * 37) % 160; });
    s.raw.graph.overlap = 30;
    const Pairs pairs = withFalsePairs(s.raw, 0.01);
    const char *A = "TESSERACT_LAYER_ALL_READS", *B = "TESSERACT_LAYER_FOREIGN", *C = "TESSERACT_LAYER_GAP_MATES";
    Told without, with;
    string all;
    { const Rules on({A, B}); without = judge(s, ask(s.raw, pairs)); }
    const Rules on({A, B, C});
    const Decided d = ask(s.raw, pairs);
    with = judge(s, d);
    all = written(d);
    std::printf("  wide gaps: %zu contigs, %d joins without the mates between, %d with them; %d letters open\n", s.raw.contigs.size(), without.joins, with.joins, with.open);
    expect(with.joins > without.joins && ts::fired::count(ts::fired::LayerGapMates) > 0, "mates that lie in the gap find the neighbour");
    none(without, "wide gaps, without the mates");
    none(with, "wide gaps, with the mates");
    ts::secondlayer::Named n;                                  // a pair that stands in the list twice is its own rival: both stay open
    ts::secondlayer::solve(s.raw.contigs, s.raw.closed, s.raw.graph, source(pairs), 4, Care(), &n);
    std::set<string> places;
    int pairsAsked = 0, twice = 0;
    for (const string& l : n.by[ts::secondlayer::Odds].log) {
        const size_t r0 = l.find("place round="), a = l.find(" a="), b = l.find(" b="), m = l.find(" molecules=");
        if (r0 != 0 || a == string::npos || b == string::npos || m == string::npos) continue;
        const string x = l.substr(a + 3, b - a - 3), y = l.substr(b + 3, m - b - 3);
        ++pairsAsked;
        twice += !places.insert(l.substr(0, a) + " " + std::min(x, y) + " " + std::max(x, y)).second;
    }
    std::printf("  wide gaps: %d pairs asked with the mates, %d of them twice in one round\n", pairsAsked, twice);
    expect(pairsAsked > 20 && !twice, "no pair of ends is asked twice in one round");
    expect(written(ask(s.raw, pairs, 1)) == all, "one thread or four, the same answer");
    const Shuffled z = shuffled(s.raw, 3);
    expect(written(ask(z.raw, pairs), &z.back) == all, "the contigs in another order and on the other strand, the same answer");
}
// Two contigs that share a few letters, and no molecule that says more (TESSERACT_LAYER_GAP_MATES): the many letters that the mates show behind other
// ends are no more places where these few could match by chance, for they were found without them.
void fewLettersAmongMates() {
    Sample s;
    std::mt19937 r(59);
    s.raw.chromosome(12);
    s.at.push_back({{0, 0, 60000}});
    s.raw.graph.overlap = 30;
    for (int i = 0; i < 30; ++i) {                             // the contigs share twelve to fourteen letters; the reads end five letters behind each of them
        const string g = random(r, 5000);
        const int genome = static_cast<int>(s.raw.genomes.size()), shared = 12 + i % 3;
        s.raw.genomes.push_back(g);
        s.raw.depth.push_back(0);
        for (const string& x : {g.substr(0, 2505), g.substr(2495 - static_cast<size_t>(shared))}) { s.raw.genomes.push_back(x); s.raw.depth.push_back(12); }
        s.raw.contig("a", g.substr(0, 2500));
        s.at.push_back({{genome, 0, 2500}});
        s.raw.contig("b", g.substr(2500 - static_cast<size_t>(shared)));
        s.at.push_back({{genome, 2500 - shared, 5000}});
    }
    for (int i = 0; i < 60; ++i) {                             // and ends over which no read hangs, and behind which the mates know hundreds of letters
        const string g = random(r, 2600);
        const int genome = static_cast<int>(s.raw.genomes.size());
        s.raw.genomes.push_back(g);
        s.raw.depth.push_back(12);
        s.raw.contig("c", g.substr(600, 1400));
        s.at.push_back({{genome, 600, 2000}});
        s.raw.holes.push_back({genome, 570, 601, 0});
        s.raw.holes.push_back({genome, 1999, 2030, 0});
    }
    const Pairs pairs = s.raw.sequence();
    const char *A = "TESSERACT_LAYER_ALL_READS", *B = "TESSERACT_LAYER_FOREIGN", *C = "TESSERACT_LAYER_GAP_MATES";
    const auto odds = [&] {                                    // the solver that weighs letters by where they could match by chance
        ts::secondlayer::Named n;
        ts::secondlayer::solve(s.raw.contigs, s.raw.closed, s.raw.graph, source(pairs), 4, Care(), &n);
        return n.by[ts::secondlayer::Odds];
    };
    Decided without, with;
    { const Rules on({A, B}); without = odds(); }
    { const Rules on({A, B, C}); with = odds(); }
    std::set<std::pair<int, int>> have;
    for (const Join& j : with.joins) have.insert(std::minmax(j.a, j.b));
    size_t lost = 0;
    for (const Join& j : without.joins) lost += !have.count(std::minmax(j.a, j.b));
    std::printf("  a few shared letters: %zu joins without the mates of other ends, %zu with them, %zu lost\n", without.joins.size(), with.joins.size(), lost);
    expect(without.joins.size() >= 10, "a few letters are enough where few are there to match");
    expect(lost == 0, "and the mates behind other ends change nothing in that");
    none(judge(s, without), "a few shared letters");
    none(judge(s, with), "a few shared letters, with the mates");
}
// Open ends grow by what the mates of their molecules show behind them (TESSERACT_LAYER_GROW): in gaps too wide for a join, among pairs that do
// not belong together and reads that go on with letters from elsewhere, and not at all where the genome goes on with a contig that is there.
void lettersBehindEnds() {
    Sample s;
    std::mt19937 r(31);
    s.raw.chromosome(8);
    s.at.push_back({{0, 0, 60000}});
    cut(s, random(r, 300000), 5, sizes(6, 200, 600, 5000), [](int i) { return 500 + (i * 37) % 300; });
    const string copy = random(r, 900), a = random(r, 6000), b = random(r, 6000), c = random(r, 6000);
    s.raw.genomes.push_back(a + copy + b + copy + c);
    s.raw.depth.push_back(8);
    const size_t repeat = s.raw.contigs.size();
    for (const string& x : {copy, a, b, c}) { s.raw.contig("r", x); s.at.push_back({{-1, 0, 0}}); }
    s.raw.graph.overlap = 30;
    const Pairs pairs = withFalsePairs(s.raw, 0.005);
    const string other = random(r, 40000);
    for (Pair& p : *pairs)                                    // every hundredth read breaks off
        for (string& x : p.seq) {
            const size_t from = 20 + r() % (x.size() - 20);
            if (r() % 200 == 0) x.replace(from, string::npos, other, r() % 30000, x.size() - from);
            else if (r() % 200 == 0) x.replace(from, string::npos, (ts::endstate::rc(x.substr(0, from)) + other.substr(r() % 30000, x.size())).substr(0, x.size() - from));    // or turns back on itself
        }
    expect(ask(s.raw, pairs).grown.empty(), "without the switch no end grows");
    const Rules on({"TESSERACT_LAYER_ALL_READS", "TESSERACT_LAYER_FOREIGN", "TESSERACT_LAYER_GROW"});
    const Decided d = ask(s.raw, pairs);
    const auto told = [](const Decided& x, const vector<int>* back) {
        std::set<string> lines;
        for (const auto& g : x.grown) {
            char b[60];
            snprintf(b, sizeof b, " %.6g", g.wrong);
            string l = std::to_string(back ? (*back)[static_cast<size_t>(g.end)] : g.end) + " " + g.text + b;
            for (const auto& q : g.lone) l += " " + std::to_string(q.at) + (q.count ? "?" : "");
            lines.insert(l);
        }
        string t;
        for (const string& l : lines) t += l + "\n";
        return t;
    };
    size_t letters = 0, wrong = 0, lone = 0, ends = 0, atRepeat = 0, rows = 0;
    for (const auto& g : d.grown) {
        const size_t k = static_cast<size_t>(g.end >> 1);
        if (k >= repeat) { ++atRepeat; continue; }
        const string& w = s.raw.genomes[static_cast<size_t>(s.at[k][0])];
        const auto at = static_cast<size_t>(s.at[k][1]), to = static_cast<size_t>(s.at[k][2]);
        const string truth = (g.end & 1) ? w.substr(to, g.text.size()) : ts::endstate::rc(w.substr(at < g.text.size() ? 0 : at - g.text.size(), std::min(at, g.text.size())));
        ++ends;
        lone += g.lone.size();
        letters += g.text.size();
        for (const auto& q : g.lone) rows += q.count;
        for (size_t i = 0; i < g.text.size(); ++i) wrong += i >= truth.size() || truth[i] != g.text[i];
        expect(g.wrong <= 1 / 101.0 + 1e-6, "no letter is less sure than one in a hundred");
    }
    std::printf("  letters behind ends: %zu ends, %zu letters, %zu of one molecule, %zu wrong, %zu open in rows\n", ends, letters, lone, wrong, rows);
    expect(ends > 40 && letters > 2000 && lone > 200, "ends in wide gaps grow");
    expect(wrong * 100 <= letters, "less than one letter in a hundred is wrong: " + std::to_string(wrong) + " of " + std::to_string(letters));
    expect(atRepeat == 0, "an end behind which another contig comes does not grow");
    const string four = told(d, nullptr);
    const auto same = [&](const string& x, const string& what) {
        size_t i = 0;
        while (i < x.size() && i < four.size() && x[i] == four[i]) ++i;
        i = i ? x.rfind('\n', i - 1) + 1 : 0;                  // the first line that differs
        expect(x == four, what + (x == four ? "" : "\n    " + x.substr(i, 700) + "\n    " + four.substr(i, 700)));
    };
    same(told(ask(s.raw, pairs, 1), nullptr), "one thread or four, the same letters");
    const Shuffled z = shuffled(s.raw, 3);
    same(told(ask(z.raw, pairs), &z.back), "the contigs in another order and on the other strand, the same letters");
}
// Ends that go on in two ways, in a sample of which some molecules go the one and some the other (TESSERACT_LAYER_SECOND). With few molecules
// only one way is seen at some of them, and that is no reason to join. Where many molecules go one way and none the other, nothing changes.
void secondNeighbour() {
    for (const bool deep : {false, true}) {
        Sample s = thin(deep ? 24 : 3);
        std::mt19937 r(43);
        vector<char> twoWays(2 * s.raw.contigs.size(), 0);
        for (int i = 0; i < 40; ++i) {
            const string a = random(r, 2000), same = random(r, 98), b = random(r, 2000), c = random(r, 2000), other = random(r, 2000);
            if (deep) { s.raw.genomes.push_back(a + same + b); s.raw.depth.push_back(24); s.raw.genomes.push_back(other + same + c); s.raw.depth.push_back(24); }
            else for (const string& x : {b, c}) { s.raw.genomes.push_back(a + same + x); s.raw.depth.push_back(1.5); }
            for (const string& x : {a + same, same + b, same + c}) { s.raw.contig("w", x); s.at.push_back({{-2 - 3 * i, 0, 0}}); twoWays.insert(twoWays.end(), {0, 0}); }
            const size_t k = twoWays.size() - 6;
            twoWays[k + 1] = twoWays[k + 2] = twoWays[k + 4] = 1;
        }
        const Pairs pairs = s.raw.sequence();
        const auto there = [&](const Decided& d, bool two) { int n = 0; for (const auto* list : {&d.joins, &d.links}) for (const Join& j : *list) n += (twoWays[static_cast<size_t>(j.a)] || twoWays[static_cast<size_t>(j.b)]) == two; return n; };
        const Decided without = ask(s.raw, pairs);
        const Rules on({"TESSERACT_LAYER_SECOND"});
        const auto before = ts::fired::count(ts::fired::LayerSecond);
        const Decided with = ask(s.raw, pairs);
        const auto left = ts::fired::count(ts::fired::LayerSecond) - before;
        std::printf("  two ways, %s: %d records there and %d elsewhere without the rule, %d and %d with it\n", deep ? "many molecules" : "few", there(without, true), there(without, false), there(with, true), there(with, false));
        expect(there(with, false) == there(without, false), "where no other end goes on with the same letters the rule says nothing");
        if (deep) expect(there(without, true) > 0 && written(with) == written(without) && left == 0, "with many molecules nothing changes");
        else expect(there(without, true) > 0 && there(with, true) == 0 && left > 0, "one molecule that shows one of two ways joins nothing");
    }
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
// A short piece behind which the assembler has nothing: the end before it takes it along (TESSERACT_LAYER_END_PIECES), and grows on from there.
void piecesAtTheEnd() {
    Sample s;
    std::mt19937 r(47);
    s.raw.chromosome(12);
    s.at.push_back({{0, 0, 60000}});
    const int n = 50;
    vector<string> pieces;
    for (int i = 0; i < n; ++i) {
        const string g = random(r, 3400);                      // contig 2500, 15 letters, piece 120, and 765 letters of which no contig is
        s.raw.genomes.push_back(g);
        s.raw.depth.push_back(12);
        s.raw.contig("c", i % 2 ? g.substr(0, 2500) : rc(g.substr(0, 2500)));
        pieces.push_back(i % 3 ? g.substr(2515, 120) : rc(g.substr(2515, 120)));
    }
    const size_t own = s.raw.contigs.size();
    for (const string& x : pieces) s.raw.contig("p", x);
    s.raw.graph.overlap = 30;
    const Pairs pairs = s.raw.sequence();
    const auto ask = [&] { return ts::secondlayer::solve(s.raw.contigs, s.raw.closed, s.raw.graph, source(pairs), 4, Care(), nullptr, false, own); };
    const Decided without = ask();
    expect(without.grown.empty() && without.stopped > 10, "without the switch the way that ends in a piece is left out");
    size_t took[2] = {0, 0}, letters[2] = {0, 0};
    for (const bool grow : {false, true}) {
        const Rules on(grow ? vector<const char*>{"TESSERACT_LAYER_END_PIECES", "TESSERACT_LAYER_GROW"} : vector<const char*>{"TESSERACT_LAYER_END_PIECES"});
        const Decided d = ask();
        size_t wrong = 0, inside = 0, open = 0;
        for (const auto& g : d.grown) {
            if (!g.known) continue;
            const int k = (g.end >> 1) - 1;
            const bool right = k >= 0 && k < n && (g.end & 1) == (k % 2 ? 1 : 0);
            const string truth = right ? s.raw.genomes[static_cast<size_t>(k) + 1].substr(2500 - static_cast<size_t>(g.trim), g.text.size()) : "";
            ++took[grow];
            letters[grow] += g.text.size();
            inside += g.known - g.trim == 135 && g.text.size() >= static_cast<size_t>(g.known);
            for (size_t i = 0; i < g.text.size(); ++i) { open += g.text[i] == 'N'; wrong += i >= truth.size() || (g.text[i] != 'N' && g.text[i] != truth[i]); }
            for (const auto& q : g.lone) wrong += q.at < 0 || q.at >= static_cast<int>(g.text.size());
        }
        std::printf("  pieces at the end%s: %zu of %d taken, %zu letters, %zu wrong, %zu open\n", grow ? ", and mates behind them" : "", took[grow], n, letters[grow], wrong, open);
        expect(took[grow] == without.stopped && inside == took[grow], "every way that ends in a piece takes it along, whole");
        expect(wrong <= (grow ? letters[1] / 200 : 0), "with the letters of the genome");
        expect(written(d) == written(without), "and no join and no link changes");
    }
    expect(letters[1] > letters[0] + 20 * took[0], "behind the piece the end grows on");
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
    confirmed();
    outvoted();
    letters();
    copiesOfOneMolecule();
    wordThatStandsTwice();
    row();
    folded();
    lawOfDistances();
    overlapForms();
    loneReadThatContradicts();
    readThatJumps();
    copyWithTwoNeighbours();
    slippedLetter();
    ratesOverAllReads();
    poorReadsOverAll();
    adapterBehindTheMolecule();
    errorAtTheRim();
    matesThatDiffer();
    ratesOfRuns();
    rowsThatOneMoleculeCounts();
    rowsBehindAnEnd();
    disputedLetter();
    waysTurned();
    nothingToDo();
    closedContigs();
    thinGenome();
    matesInTheGap();
    fewLettersAmongMates();
    lettersBehindEnds();
    priceOfAJoin();
    { const Rules on({"TESSERACT_LAYER_ALL_READS", "TESSERACT_LAYER_FOREIGN", "TESSERACT_LAYER_GAP_MATES", "TESSERACT_LAYER_GROW"}); traps(); }
    { const Rules on({"TESSERACT_LAYER_CONFIRM", "TESSERACT_LAYER_DOUBT_ONCE"}); traps(); }
    { const Rules on({"TESSERACT_LAYER_CONFIRM", "TESSERACT_LAYER_DOUBT_ONCE", "TESSERACT_LAYER_OUTVOTED"}); traps(); }
    secondNeighbour();
    waysThroughPieces();
    piecesAtTheEnd();
    wrongTip();
    shortContigs();
    traps();
    return v3r::finish("test_second_layer");
}
