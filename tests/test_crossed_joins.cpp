// A join of the solver for contig ends, held against the reads that cross it (src/crossed_joins.{h,cpp}, TESSERACT_CROSSED_JOINS).
//
//   1. a letter more or fewer at a place of the join, and where two ends overlap: the text that comes out, base by base;
//   2. the place stands whole in another contig, too: the state has none of the reads across at these ends. A text that is a letter too short gets the length
//      and the letters that the reads show; one of the right length stays; one that came through the graph is left alone;
//   3. a thin place: one read against one, and nobody knows the length: a link. One read alone: its length;
//   4. an open letter that a join read off reads of elsewhere: N where no read shows it in the joined text, small where one does, and small where the
//      graph has it.
#include "crossed_joins.h"
#include "end_samples.h"
#include "end_stage.h"
#include "record_book.h"
#include "test_env.h"

using namespace samples;
using book::Book;
using v3r::expect;
namespace crossed = ts::crossed;
namespace oneplace = ts::oneplace;
namespace certainty = ts::certainty;

namespace {

constexpr double kBar = 5;

string dna(int n, unsigned seed) { std::mt19937 r(seed); return random(r, n); }
Decision join(int a, int b, int trimA, int trimB, const string& text, const string& guess, bool offReads) {
    Decision d;
    d.kind = Decision::Join;
    d.a = a; d.b = b; d.trimA = trimA; d.trimB = trimB; d.text = text; d.guess = guess; d.p = 0.996; d.offReads = offReads;
    return d;
}
// Both contigs with the text between them, `near` letters of either.
string whole(const State& s, const Decision& d, bool guess, int near = 100) {
    string left = s.leave(d.a, near + d.trimA);
    left.resize(left.size() - static_cast<size_t>(d.trimA));
    return left + (guess && !d.guess.empty() ? d.guess : d.text) + s.enter(d.b, near + d.trimB).substr(static_cast<size_t>(d.trimB));
}

// ---- 1 --------------------------------------------------------------------------------------------------------------------------------
void edits() {
    const string a = dna(500, 1), b = dna(500, 2), o = dna(20, 3);
    Raw r;
    r.graph.overlap = kOverlap;
    r.contig("A", a + o);
    r.contig("B", o + b);
    r.piece("A", a + o);
    r.piece("B", o + b);
    r.chromosome(20);
    const State s = state(r);
    const auto after = [&](Decision d, int more, int at) { const int gap = between(d); const bool done = crossed::edit(s, d, more, at); expect(done && between(d) == gap + more && d.text.size() == d.guess.size(), "the distance is the old one and the letters won or lost"); return whole(s, d, false); };
    const string x = a.substr(400), y = b.substr(0, 100);
    const Decision plain = join(1, 2, 0, 0, "ACGTA", "", true), overlap = join(1, 2, 0, 20, "", "", true);
    const string A = (a + o).substr(420), B = (o + b).substr(0, 100);
    expect(after(plain, 1, 2) == A + "ACNGTA" + B, "a letter more within the text");
    expect(after(plain, 2, 5) == A + "ACGTANN" + B, "two behind its last");
    expect(after(plain, -1, 0) == A + "CGTA" + B, "its first letter less");
    expect(after(plain, -2, 4) == A + "ACGT" + (o + b).substr(1, 100), "its last letter less, and the first one of the contig behind it");
    expect(after(overlap, 1, 0) == (a + o).substr(420) + "N" + y, "behind an overlap");
    expect(after(overlap, 1, -5).find(o.substr(0, 15) + "N" + o.substr(15) + b.substr(0, 50)) != string::npos, "within an overlap: the letters on both sides are kept once");
    expect(after(overlap, -2, -5).find(o.substr(0, 15) + o.substr(17) + b.substr(0, 50)) != string::npos, "two letters less within it");
    Decision d = plain;
    expect(!crossed::edit(s, d, 1, 6), "no place of the join");
}

// ---- 2 --------------------------------------------------------------------------------------------------------------------------------
struct Places { Raw raw; string middle; };
Places places(double own, unsigned seed) {                    // A x B, and C = left x right with 130 letters of A and of B beside x: no read across reaches out of what the two places share
    Places p;
    const string L = dna(3000, seed), F = dna(130, seed + 1), G = dna(130, seed + 2), R = dna(3000, seed + 3);
    p.middle = dna(9, seed + 4);
    const string left = dna(2000, seed + 5), right = dna(2000, seed + 6), one = L + F + p.middle + G + R, two = left + F + p.middle + G + right;
    p.raw.seed = seed;
    p.raw.graph.overlap = kOverlap;
    p.raw.genomes = {one, two};
    p.raw.depth = {own, 40};
    p.raw.contig("A", L + F);
    p.raw.contig("B", G + R);
    p.raw.contig("C", two);
    for (const char* n : {"A", "B", "C"}) p.raw.piece(n, p.raw.contigs[static_cast<size_t>(n[0] - 'A')]);
    p.raw.chromosome(40);
    return p;
}
string text(const Answer& a) { string t; for (const auto& x : said(a)) t += std::to_string(x.first.first) + "," + std::to_string(x.first.second) + " " + x.second + "\n"; return t; }

void copies() {
    for (const unsigned seed : {100u, 200u, 300u}) {
        const Places p = places(30, seed);
        const auto pairs = p.raw.sequence();
        const State s = state(p.raw, pairs, 2);
        const string shorter = p.middle.substr(0, 4) + p.middle.substr(5), open(8, 'N');
        size_t across = 0, seen = 0;                          // that the state has them not is what the fault rests on
        for (const Fragment& f : s.fragments)
            for (int m = 0; m < 2; ++m)
                for (int h = 0; h < s.onContigs(f, m); ++h) {
                    const Hit& x = s.hit(f, m)[h];
                    across += x.target == 2 && x.pos + x.from < 2130 - 23 && x.pos + x.to > 2139 + 23;
                    seen += (x.target == 0 && x.pos + s.reads.length(f.id, m) > 3130 + 9 + 23) || (x.target == 1 && x.pos < -9 - 23);
                }
        expect(across > 10 && !seen, "the reads across lie in the contig that holds the place whole, and the state has none of them at the two ends (" + std::to_string(across) + ", " + std::to_string(seen) + ")");
        const auto ask = [&](const Decision& d, int threads, crossed::Counts* n = nullptr) {
            Answer a;
            a.d = {d};
            const crossed::Counts c = crossed::decide(s, a, kBar, source(pairs), threads);
            if (n) *n = c;
            return a;
        };
        crossed::Counts n;
        const Answer a = ask(join(1, 2, 0, 0, open, shorter, true), 1, &n);
        const Decision& d = a.d.at(0);
        expect(n.asked == 1 && n.changed == 1 && n.open == 0 && n.copies == 1, "one join, changed, by reads that lie at the copy");
        expect(d.kind == Decision::Join && between(d) == 9 && d.guess == p.middle && d.offReads, "a letter too short: the length and the letters that the reads show, " + d.guess + " for " + p.middle);
        expect(p.raw.genomes[0].find(whole(s, d, true)) != string::npos, "the joined text stands in the genome");
        expect(text(a) == text(ask(join(1, 2, 0, 0, open, shorter, true), 5)), "1 and 5 threads say the same");
        const Answer turned = ask(join(2, 1, 0, 0, open, rc(shorter), true), 2);
        expect(text(turned) == text(a), "asked from the other end: the same");

        const Decision right = join(1, 2, 0, 0, string(9, 'N'), p.middle, true);
        const Answer same = ask(right, 2, &n);
        expect(n.changed == 0 && n.open == 0 && same.d.at(0).text == right.text && same.d.at(0).guess == right.guess && between(same.d.at(0)) == 9, "the right length stays, to the letter");
        ask(join(1, 2, 0, 0, open, shorter, false), 2, &n);
        expect(n.copies == 0, "a text that came through the graph is not held against reads of a copy");
        Answer none;
        none.open(1);
        none.link(1, 2, 9, 5, 0.9);
        expect(crossed::decide(s, none, kBar, source(pairs), 2).asked == 0 && none.d.size() == 2, "links and open ends are not asked");
    }
}

// ---- 3 --------------------------------------------------------------------------------------------------------------------------------
void ties() {
    const string L = dna(3000, 41), R = dna(3000, 42), x = "GATTCACTG", less = "GATTACTG";
    Raw r;
    r.graph.overlap = kOverlap;
    r.genomes = {L + x + R};
    r.depth = {30};
    r.holes.push_back({0, 2990, 3020, 0});                    // no read but those written here
    r.contig("A", L);
    r.contig("B", R);
    r.piece("A", L);
    r.piece("B", R);
    r.chromosome(40);
    const auto across = [&](const string& middle, int before) {
        const string g = L + middle + R;
        Pair p;
        p.seq[0] = g.substr(static_cast<size_t>(3000 - before), 150);
        p.seq[1] = rc(g.substr(static_cast<size_t>(3000 - before + 250), 150));
        for (int m = 0; m < 2; ++m) p.qual[m].assign(150, static_cast<char>(33 + 35));
        return p;
    };
    const auto ask = [&](const vector<Pair>& more, crossed::Counts& n) {
        const auto pairs = r.sequence();
        pairs->insert(pairs->end(), more.begin(), more.end());
        const State s = state(r, pairs, 2);
        Answer a;
        a.d = {join(1, 2, 0, 0, less, "", true)};
        n = crossed::decide(s, a, kBar, source(pairs), 2);
        return a.d.at(0);
    };
    crossed::Counts n;
    Decision d = ask({across(x, 60), across(x, 80), across(less, 70)}, n);
    expect(n.changed == 1 && d.kind == Decision::Join && between(d) == 9, "two reads against one: their length");
    d = ask({across(x, 60), across(less, 70)}, n);
    expect(n.open == 1 && d.kind == Decision::Link && std::abs(d.length - 8) < 1 && d.a == 1 && d.b == 2, "one read against one: nobody knows the length, a link");
    d = ask({across(less, 60)}, n);
    expect(n.changed + n.open == 0 && d.kind == Decision::Join && d.text == less, "one read, and it shows what is written: nothing changes");
    d = ask({across(x, 60)}, n);
    expect(n.changed == 1 && between(d) == 9, "one read, and it shows another length: that one");
    d = ask({}, n);
    expect(n.changed + n.open == 0 && d.text == less, "no read across: nothing is said against the length");
}

// ---- 4 --------------------------------------------------------------------------------------------------------------------------------
void letters() {
    const string a = dna(500, 51), b = dna(600, 52);
    const vector<string> contigs{a, b};
    const auto file = [&](bool on, bool offReads, certainty::Action look, bool meta = false) {
        if (meta) for (const char* s : {"TESSERACT_BEST_LETTER", "TESSERACT_THIN_LETTERS"}) ::setenv(s, "1", 1);
        ::setenv("TESSERACT_CROSSED_JOINS", on ? "1" : "0", 1);
        Book k(contigs);
        Answer q;
        q.d = {join(1, 2, 0, 0, "ACNNGT", "ACTGGT", offReads)};
        oneplace::apply(ts::endstage::asJoins(q, contigs, contigs), k.rec);
        ::unsetenv("TESSERACT_CROSSED_JOINS");
        for (const char* s : {"TESSERACT_BEST_LETTER", "TESSERACT_THIN_LETTERS"}) ::unsetenv(s);
        expect(k.uncertain.size() == 2, "two open letters");
        vector<certainty::Site> fresh = k.uncertain;           // the judge, once more on the joined text
        for (certainty::Site& y : fresh) {
            y.offReads = false;
            y.action = look;
            y.wrong = 0;
            if (look == certainty::Action::Mask) { y.best = y.written; y.wrong = 0.02; y.fragments = y.forWritten = y.forBest = 1; for (int c = 0; c < 4; ++c) y.chance[static_cast<size_t>(c)] = "ACGT"[c] == y.written ? 0.98f : 0.0067f; }
        }
        oneplace::Review v;
        oneplace::renew({{0, {{0, 1106}}}}, fresh, k.uncertain, v, true);
        string t = k.pieces[0].seq;
        certainty::applyMask(t, "c", k.judged, k.uncertain, 0, 0, nullptr, 2);
        const size_t at = std::min(t.find("AC", 498), t.size() - 6);
        return t.substr(at == string::npos ? 500 : t[500] == 'A' && t[501] == 'C' ? 500 : at, 6);
    };
    using certainty::Action;
    expect(file(true, true, Action::Unseen) == "ACNNGT", "no read shows the letters in the joined text and no way through the graph has them: N");
    expect(file(true, false, Action::Unseen) == "ACtgGT", "the graph has them: small, as before");
    expect(file(true, true, Action::Mask) == "ACtgGT", "a read shows them: small");
    expect(file(false, true, Action::Unseen) == "ACtgGT", "without the switch nothing changes");
    expect(file(false, true, Action::Unseen, true) == "ACNNGT", "--meta does not ask for the lengths of the joins, but a letter that no read shows and no way through the graph has is N there too");
    expect(file(false, false, Action::Unseen, true) == "ACtgGT" && file(false, true, Action::Mask, true) == "ACtgGT", "... and one that the graph has, or a read shows, is small");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    edits();
    copies();
    ties();
    letters();
    return v3r::finish("test_crossed_joins");
}
