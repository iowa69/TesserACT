// Does the genome of an arm have the text of the copy that it was given (src/meta/copy_owner.h)? A made-up case for each of the three answers, and those that
// are easily taken for another one: a third genome, two genomes in one arm, a repeat of one genome, a letter misread on one strand, no read at all.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

#include "copy_owner.h"
#include "steady_draws.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace ts;
namespace co = ts::copyowner;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
constexpr double bar = 100.0 / 101;
constexpr int k = 77;
std::mt19937 rng(23);
char other(char c) { return "CGTA"[baseCode(c)]; }

// ---- one letter --------------------------------------------------------------------------------
co::Learned learned() { co::Learned l; l.rate = {1e-4, 1e-3, 1e-2}; l.share = {0.3, 0.4, 0.3}; return l; }
co::Votes votes(double same, double shown, double shownBack = 0) {
    co::Votes v;
    v.all[0] = std::ceil(same / 2) + shown; v.all[1] = std::floor(same / 2) + shownBack;
    v.other[1][0] = shown; v.other[1][1] = shownBack;
    return v;
}
void oneLetter() {
    const co::Learned l = learned();
    const auto odds = [&](const co::Votes& v) { return co::letter(v, l, l.hidden, 0.1).odds; };
    expect(std::fabs(odds(votes(0, 0)) - 1) < 1e-9, "no molecule says nothing");
    expect(odds(votes(3, 0)) < 1e-5 && odds(votes(1, 0)) > odds(votes(3, 0)), "each molecule with the letter speaks for it");
    expect(odds(votes(0, 1, 1)) > 1e4, "two molecules with another letter, one on each strand");
    expect(odds(votes(0, 2)) < odds(votes(0, 1, 1)), "one strand alone may misread the letter");
    expect(odds(votes(12, 1)) < 10, "one of thirteen is misread");
    expect(co::letter(votes(0, 2, 2), l, l.hidden, 0.1).most && !co::letter(votes(6, 3, 3), l, l.hidden, 0.1).most && odds(votes(6, 3, 3)) > 1e4, "both letters in numbers: two genomes, and the place is real");
    co::Votes gone;
    gone.all[0] = 1; gone.all[1] = 1; gone.other[3][0] = gone.other[3][1] = 1;
    expect(odds(gone) > 1e4 && co::letter(gone, l, l.hidden, 0.1).what == 3, "two molecules leave the text at one place");
    const std::vector<double> flat = co::rates({}, l), many = co::rates({{std::log(1e4), 5}, {-20, 200}}, l), none = co::rates({{-20, 5000}}, l);
    expect(many[2] > flat[2] && none[2] < 1e-6, "an owner that differs often is one of the rates that do");
    expect(co::real(1e4, many, l) > bar && co::real(1, many, l) < 0.02, "the odds of a place and the rate make its chance");
    const auto most = [&](double same, double shown, double loose, double room) { return 1 - co::whose({same, shown, loose, room, false}, l, l.hidden, 0.02).less; };
    expect(most(0, 6, 5, 5) > bar && most(1, 9, 5, 5) > bar, "nearly all of an arm shows the other text: it is the owner's");
    expect(most(6, 6, 5, 10) < 0.9 && most(20, 4, 1, 6) < 0.01, "half of it, or few: it may be another genome's");
    expect(most(0, 2, 0, 20) < bar && most(0, 2, 0, 20) < most(0, 2, 20, 20), "two tied molecules, and none of the others at so deep a place shows it: a rarer genome");
    expect(co::whose({0, 6, 5, 5, false}, l, l.hidden, 0.02).two < 0.1 && co::whose({6, 6, 5, 10, false}, l, l.hidden, 0.02).two > 0.99, "one genome shows one text");
}

// ---- a sample ----------------------------------------------------------------------------------
struct Genome { std::string text; double depth; };
struct Sample {
    UnitigGraph g;
    std::vector<co::Shared> shared;
    std::vector<wpr::Pair> pairs;
    unsigned seed = 1000;
    Sample() { g.setK(k); }
    std::string dna(size_t n) { return v3r::dna(n, ++seed); }
    uint32_t unitig(const std::string& s, double depth) { Unitig u; u.seq = s; u.coverage = depth; g.nodes.push_back(u); return static_cast<uint32_t>(g.nodes.size() - 1); }
    // `strand`: a place that a third of the reads of the forward strand misread
    void reads(const std::string& s, double depth, size_t strand = std::string::npos) {
        draws::normal_distribution<double> ins(280, 25);
        for (int i = 0, n = static_cast<int>(depth * static_cast<double>(s.size()) / 300); i < n; ++i) {
            const size_t f = static_cast<size_t>(std::clamp(ins(rng), 200.0, 350.0)), p = rng() % (s.size() - f);
            std::vector<wpr::Pair> one;
            wpr::fragment(one, s, p, f, 150);
            if (strand >= p && strand < p + 150 && rng() % 3 == 0) one[0].first[strand - p] = other(one[0].first[strand - p]);
            if (rng() % 2) std::swap(one[0].first, one[0].second);
            for (std::string* r : {&one[0].first, &one[0].second}) for (char& c : *r) if (rng() % 1000 < 1) c = other(c);
            pairs.push_back(one[0]);
        }
    }
    co::Stats ask(std::vector<co::Row>& rows, co::Copies& where, bool act = false, int threads = 2, std::vector<dsingle::Junction>* open = nullptr) {
        const auto store = v3r::store(pairs, "copy-owner");
        lostarms::Rates r;
        r.error = 1e-3; r.between = 1e-3; r.held = 0.1; r.alone = 3e-3;
        where = co::locate(g, shared, threads);
        return co::ask(g, store, threads, shared, where, r, 352, 280, 0.02, bar, act, open, &rows);
    }
};
const co::Row* rowOf(const std::vector<co::Row>& rows, const co::Copies& where, uint32_t unitig) {
    for (size_t c = 0; c < where.copies.size(); ++c) if (where.copies[c].unitig == unitig) return &rows[c];
    return nullptr;
}
std::string changed(std::string s, size_t every, size_t from = 0, size_t to = std::string::npos) {
    for (size_t p = from + every / 2; p < std::min(to, s.size()); p += every) s[p] = other(s[p]);
    return s;
}

struct Case { std::string name, x, thin; double deep, depth; uint32_t of[2]; size_t at = 0; };
// A deep and a thin genome with a shared piece each, all of them in one sample, as the wiring leaves them: both copies hold the deep one's text.
void answers() {
    Sample s;
    std::vector<Case> cases;
    const auto add = [&](const std::string& name, size_t size, double depth, auto thin) {
        Case c{name, s.dna(size), "", 80, depth, {0, 0}};
        c.thin = thin(c.x);
        const std::string a = s.dna(900), b = s.dna(900), d = s.dna(900), e = s.dna(900);
        c.of[0] = s.unitig(a + c.x + b, 80);
        c.of[1] = s.unitig(cases.size() % 2 ? reverseComplement(d + c.x + e) : d + c.x + e, depth);
        c.at = 900;
        s.reads(a + c.x + b, 80);
        s.reads(d + c.thin + e, depth);
        s.shared.push_back({c.x, 1, "chain", 0.999});
        cases.push_back(c);
    };
    for (int i = 0; i < 4; ++i) add("same", 350, 14, [](const std::string& x) { return x; });
    for (int i = 0; i < 4; ++i) add("differs", 3000, 9, [](const std::string& x) { return changed(x, 70); });
    for (int i = 0; i < 2; ++i) add("lost", 700, 14, [](const std::string& x) { return x.substr(0, 150) + x.substr(190); });
    add("thin", 3000, 0.7, [](const std::string& x) { return changed(x, 70); });
    add("no reads", 1500, 0, [](const std::string& x) { return x; });
    add("far", 5000, 9, [](const std::string& x) { return changed(x, 60, 2200, 2800); });      // nothing ties a molecule to the middle

    std::vector<co::Row> rows;
    co::Copies where;
    const co::Stats st = s.ask(rows, where);
    expect(where.copies.size() == 2 * cases.size() && rows.size() == where.copies.size(), "every copy is asked once");
    for (const Case& c : cases) {
        const co::Row *deep = rowOf(rows, where, c.of[0]), *thin = rowOf(rows, where, c.of[1]);
        if (!deep || !thin) { expect(false, c.name + ": no answer"); continue; }
        expect(deep->answer != co::Answer::Differs, c.name + ": the deep genome has its own text");
        const size_t size = c.x.size();
        expect(thin->own + thin->differs + thin->unknown == size, c.name + ": every letter has one answer");
        if (c.name == "same") expect(thin->answer == co::Answer::Own && thin->places == 0, "same: its own molecules agree: own");
        if (c.name == "differs") {
            expect(thin->answer == co::Answer::Differs && thin->places >= 4 && thin->chained > 0, "differs: two molecules and more show other letters");
            const size_t from = c.of[1] % 4 == 3 ? size - 1 - thin->last : thin->first, to = c.of[1] % 4 == 3 ? size - 1 - thin->first : thin->last;
            expect(c.x[from] != c.thin[from] && c.x[to] != c.thin[to] && thin->differs > size / 2, "differs: from a true difference to another one, by the chain through most of the piece");
        }
        if (c.name == "lost") expect(thin->answer == co::Answer::Differs && (thin->shows == '<' || thin->shows == '>') , "lost: its reads leave the text where letters are missing");
        if (c.name == "thin" || c.name == "no reads" || c.name == "far") expect(thin->answer == co::Answer::Unknown && thin->unknown > size / 2, c.name + ": nobody can know");
        if (c.name == "far") expect(thin->own > 100 && thin->own < 2300, "far: near its arms the owner has the text");
    }
    expect(st.answers[0] + st.answers[1] + st.answers[2] == rows.size() && st.answers[1] == 6 && st.ended == 0, "the answers are counted, and nothing is changed");

    // the same for any number of threads
    std::vector<co::Row> again;
    co::Copies there;
    s.ask(again, there, false, 5);
    bool equal = again.size() == rows.size();
    for (size_t i = 0; equal && i < rows.size(); ++i) equal = again[i].answer == rows[i].answer && again[i].chance == rows[i].chance && again[i].whole == rows[i].whole && again[i].own == rows[i].own && again[i].chained == rows[i].chained;
    expect(equal, "five threads say what two say");

    // and the copies end where their owners differ
    const UnitigGraph before = s.g;
    const co::Stats act = s.ask(rows, where, true);
    expect(act.ended == 6 && s.g.validate().empty(), "six copies end");
    for (const Case& c : cases) {
        expect(s.g.nodes[c.of[0]].seq == before.nodes[c.of[0]].seq, c.name + ": the deep copy stands as it was");
        if (c.name != "differs" && c.name != "lost") expect(s.g.nodes[c.of[1]].seq == before.nodes[c.of[1]].seq, c.name + ": only a proven difference ends a copy");
        else expect(s.g.nodes[c.of[1]].seq.size() >= c.at && before.nodes[c.of[1]].seq.compare(0, s.g.nodes[c.of[1]].seq.size(), s.g.nodes[c.of[1]].seq) == 0, c.name + ": the arm and what is not disproven stay");
    }
}

// ---- those that look alike ---------------------------------------------------------------------
void notTheOwner() {
    Sample s;
    const auto plain = [&](double depth) { const std::string x = s.dna(400), a = s.dna(900) + x + s.dna(900), b = s.dna(900) + x + s.dna(900); s.unitig(a, 60); s.unitig(b, depth); s.reads(a, 60); s.reads(b, depth); s.shared.push_back({x, 1, "chain", 1}); };
    for (int i = 0; i < 3; ++i) plain(12);
    // A third relative differs from both at one letter and is as deep as the thin one. Its arms are its own, or lost: its reads fit the thin arm by number, but are not tied to it.
    const std::string x = s.dna(500), thinA = s.dna(900), thinB = s.dna(900);
    std::string third = x;
    third[250] = other(third[250]);
    const std::string deep = s.dna(900) + x + s.dna(900), thin = thinA + x + thinB;
    s.unitig(deep, 200);
    const uint32_t t = s.unitig(thin, 7);
    s.reads(deep, 200); s.reads(thin, 9); s.reads(s.dna(900) + third + s.dna(900), 8);
    s.shared.push_back({x, 2, "chain", 1});
    // Two genomes run through one arm; one has the text of the copy, the other has not.
    const std::string y = s.dna(900), armA = s.dna(900), armB = s.dna(900), deepY = s.dna(900) + y + s.dna(900);
    s.unitig(deepY, 100);
    const uint32_t two = s.unitig(armA + y + armB, 20);
    s.reads(deepY, 100); s.reads(armA + y + armB, 10); s.reads(armA + changed(y, 90) + armB, 10);
    s.shared.push_back({y, 2, "chain", 1});
    // A repeat of one genome, and a plasmid of many copies that has it, too
    const std::string z = s.dna(450), genome = s.dna(900) + z + s.dna(900) + reverseComplement(z) + s.dna(900), plasmid = s.dna(900) + z + s.dna(900);
    const uint32_t rep = s.unitig(genome, 30), ring = s.unitig(plasmid, 300);
    s.reads(genome, 30); s.reads(plasmid, 300);
    s.shared.push_back({z, 1, "templates", 1});
    // A letter that one strand misreads one time in three
    const std::string w = s.dna(400), one = s.dna(900) + w + s.dna(900), other_ = s.dna(900) + w + s.dna(900);
    s.unitig(one, 60);
    const uint32_t bad = s.unitig(other_, 25);
    s.reads(one, 60, 1100); s.reads(other_, 25, 1100);
    s.shared.push_back({w, 1, "chain", 1});

    std::vector<co::Row> rows;
    co::Copies where;
    const co::Stats st = s.ask(rows, where);
    const auto answer = [&](uint32_t u) { const co::Row* r = rowOf(rows, where, u); return r ? r->answer : co::Answer::Differs; };
    expect(st.answers[1] == 0, "no owner differs here");
    expect(answer(t) != co::Answer::Differs, "a third genome with a letter of its own does not end the copy of the thin one");
    const co::Row* r = rowOf(rows, where, two);
    expect(r && r->answer == co::Answer::Unknown, "two genomes in one arm: nobody can know");
    size_t repeats = 0;
    for (size_t c = 0; c < where.copies.size(); ++c) repeats += where.copies[c].unitig == rep;
    expect(repeats == 2 && answer(rep) != co::Answer::Differs && answer(ring) == co::Answer::Own, "a repeat, and a plasmid of many copies, have their text");
    expect(answer(bad) != co::Answer::Differs, "a letter misread on one strand is no difference");
}

// ---- places ------------------------------------------------------------------------------------
void places() {
    Sample s;
    const std::string x = s.dna(500), inner = x.substr(200, 150), left = s.dna(200);
    s.unitig(left + x + s.dna(200), 5);
    s.unitig(s.dna(300) + reverseComplement(x), 9);
    s.unitig(s.dna(100) + inner + s.dna(100), 9);
    s.shared = {{inner, 1, "chain", 1}, {x, 2, "chain", 1}, {reverseComplement(x), 3, "chain", 1}, {s.dna(200), 3, "chain", 1}};
    co::Copies c = co::locate(s.g, s.shared, 2);
    expect(c.copies.size() == 3 && c.copies[0].of == 1 && c.copies[0].from == 200 && c.copies[0].to == 700 && !c.copies[0].reverse, "a copy inside a larger one is part of it");
    expect(c.copies.size() == 3 && c.copies[1].reverse && c.copies[1].from == 300 && c.copies[2].of == 0 && c.held[0].size() == 3 && c.held[1].size() == 2, "either strand; and every unitig that holds the piece");
    co::moved(c, {{0, 650, 1, 1}, {0, 300, 4, 0}, {0, 100, 0, 2}, {1, 300, 1, 3}});
    expect(c.copies[0].from == 202 && c.copies[0].to == 698 && c.copies[1].from == 300 && c.copies[1].to == 802, "a copy moves with the letters that were changed");
}

// A copy that ends in a graph with links, and the open letters in it.
void links() {
    Sample s;
    const std::string x = s.dna(2500), a = s.dna(700), b = s.dna(700), before = s.dna(500), behind = s.dna(500), deep = s.dna(900) + x + s.dna(900), own = changed(x, 80);
    s.unitig(deep, 90);
    const uint32_t u = s.unitig(a + x + b, 12), v = s.unitig(before + a.substr(0, k - 1), 12), w = s.unitig(reverseComplement(b.substr(b.size() - (k - 1)) + behind), 12);
    wpr::edge(s.g, v, u);
    s.g.nodes[u].ends[1].push_back({w, 1}); s.g.nodes[w].ends[1].push_back({u, 1});
    expect(s.g.validate().empty(), "the graph of the test is sound");
    s.reads(deep, 90); s.reads(before + a + own + b + behind, 12);
    s.shared.push_back({x, 1, "bridge", 0.995});
    std::vector<dsingle::Junction> open(3);
    const std::string text = a + x + b;
    for (size_t i = 0; i < 3; ++i) {                         // one in the letters that go, one in the arm, one that says nothing of its record
        const size_t p = i == 1 ? 300 : a.size() + 1200, word = i == 1 ? 340 : a.size() - 100;
        open[i].left = text.substr(p - 40, 40); open[i].gap = text.substr(p, 1); open[i].right = text.substr(p + 1, 40);
        open[i].blank = true;
        if (i < 2) { open[i].tell = text.substr(word, 31); open[i].tellAt = static_cast<int64_t>(word) - static_cast<int64_t>(p); }
    }
    std::vector<co::Row> rows;
    co::Copies where;
    const co::Stats st = s.ask(rows, where, true, 2, &open);
    expect(st.ended == 1 && s.g.validate().empty(), "links stay sound");
    expect(open.size() == 2 && !open[0].tell.empty() && open[1].tell.empty(), "an open letter goes with its text");
    s.g.removeDeleted();
    s.g.compact();
    expect(s.g.validate().empty() && s.g.nodes.size() == 3, "the two arms and the deep genome are left");
    size_t found = 0;
    const std::string truth = before + a + own + b + behind;
    for (const Unitig& y : s.g.nodes) found += (y.seq.find(before.substr(0, 100)) != std::string::npos && y.seq.find(a) != std::string::npos) || (reverseComplement(y.seq).find(behind) != std::string::npos || y.seq.find(behind) != std::string::npos);
    expect(found == 2, "each arm goes on to what it was linked with");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    oneLetter();
    places();
    answers();
    notTheOwner();
    links();
    std::printf("test_copy_owner: %d checks, %d failed\n", checks, failed);
    return failed ? 1 : 0;
}
