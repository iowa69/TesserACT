// The second layer's books (src/second_layer_apply.{h,cpp}): decided joins and links into the records of a finished assembly.
//
//   1. one join: both strands of both contigs, letters given up, shared letters, letters nobody proves;
//   2. links and the scaffold gaps of before: a free one stays, a gap between the same two contigs gets the new length, one at a taken end goes;
//   3. what does not fit is left out with a reason, and nothing else changes: strange records, two at one end, rings, circles;
//   4. the edit rows of the steps before still name the same letters;
//   5. made-up genomes cut at random: whatever was joined and linked, every scaffold is the genome letter by letter, in any order of the records;
//   6. short pieces of the graph: a way through them is one join or link between contigs; one that stops there is not written;
//   7. the whole stage on read files: letters that the reads do not bear out are N; 1 and 5 threads; log only; no files.
#include "test_v3_resolve_util.h"
#include "test_env.h"
#include "record_book.h"
#include "second_layer_apply.h"
#include "second_layer_parallel.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <random>

using namespace v3r;
using namespace ts;
using book::Book;
using secondlayer::Books;
using secondlayer::Decided;
using secondlayer::Join;

namespace {

int L(int contig) { return 2 * contig; }
int R(int contig) { return 2 * contig + 1; }

Join join(int a, int b, int trimA, int trimB, const std::string& text) {
    Join j;
    j.a = a; j.b = b; j.trimA = trimA; j.trimB = trimB; j.text = text; j.exact = true; j.p = 0.999;
    j.gap = static_cast<int>(text.size()) - trimA - trimB;
    return j;
}
Join shared(int a, int b, int letters) { Join j = join(a, b, 0, letters, ""); return j; }
Join link(int a, int b, int gap) { Join j; j.a = a; j.b = b; j.gap = gap; j.exact = false; j.p = 0.99; j.spread = 20; return j; }

struct Done { Books books; oneplace::Applied before; };
Done apply(Book& k, const std::vector<Join>& joins, const std::vector<Join>& links = {}, std::vector<std::string> rows = {}, std::vector<size_t> at = {}) {
    Decided d;
    d.joins = joins;
    d.links = links;
    Done o;
    o.before.editRows = std::move(rows);
    o.before.editPieces = std::move(at);
    o.books = secondlayer::apply(d, oneplace::written(k.rec), k.rec, o.before, {}, 1);
    return o;
}

// `s` (N = any letter) at one place of the genome or of its other strand.
bool fits(const std::string& s, const std::string& genome) {
    for (const std::string& g : {genome, rc(genome)}) {
        size_t from = s.find_first_not_of('N'), to = from;
        while (to < s.size() && s[to] != 'N') ++to;
        for (size_t p = g.find(s.substr(from, to - from)); p != std::string::npos; p = g.find(s.substr(from, to - from), p + 1)) {
            if (p < from || p - from + s.size() > g.size()) continue;
            size_t i = 0;
            while (i < s.size() && (s[i] == 'N' || s[i] == g[p - from + i])) ++i;
            if (i == s.size()) return true;
        }
    }
    return false;
}
size_t open(const std::string& s) { return static_cast<size_t>(std::count(s.begin(), s.end(), 'N')); }
std::vector<std::string> shown(const Book& k) { return oneplace::written(k.rec).texts; }
// scaffolds.fasta as it is written: the records hold a placeholder where the file has N.
std::vector<std::string> shownScaffolds(const Book& k) {
    std::vector<std::string> s = k.scaffolds;
    for (const certainty::Site& u : k.uncertain) if (u.action == certainty::Action::Mask) s[u.record][u.position] = 'N';
    return s;
}

void one() {
    const std::string g = dna(3000, 7);
    for (int turn = 0; turn < 4; ++turn) {
        const std::string x = g.substr(0, 1000), y = g.substr(1040, 1000);
        const int a = turn & 1 ? L(0) : R(0), b = turn & 2 ? R(1) : L(1);
        Book k({turn & 1 ? rc(x) : x, turn & 2 ? rc(y) : y, g.substr(2100, 900)});
        std::string text = g.substr(990, 70), why;            // 10 letters of x and 20 of y are given up
        text[30] = 'N';
        const Done d = apply(k, {join(a, b, 10, 20, text)});
        const std::vector<std::string> t = shown(k);
        expect(t.size() == 2 && k.sound(&why) && d.books.joins == 1 && d.books.letters == 70 && d.books.open == 1, "one join, strands " + std::to_string(turn) + " " + why);
        expect(fits(t[0], g) && t[0].size() == 2040 && open(t[0]) == 1, "the joined contig is the genome, one letter open");
        expect(t[1] == g.substr(2100, 900), "the other contig is untouched");
        expect(d.before.joins == 1 && d.before.editRows.size() == 1 && d.before.editRows[0].compare(0, 3, "SL\t") == 0, "the join has its row");
        Book m({turn & 1 ? rc(x) : x, turn & 2 ? rc(y) : y, g.substr(2100, 900)});
        apply(m, {secondlayer::turned(join(a, b, 10, 20, text))});
        expect(m.scaffolds == k.scaffolds && shown(m) == t, "said from the other side: the same");
    }
    std::string x = g.substr(0, 1000), y = g.substr(975, 1000);     // 25 letters shared
    Book k({x, y});
    apply(k, {shared(R(0), L(1), 25)});
    expect(shown(k) == std::vector<std::string>{g.substr(0, 1975)}, "shared letters stand once");
    y[5] = y[5] == 'A' ? 'C' : 'A';
    Book n({x, rc(y)});
    const Done d = apply(n, {shared(R(0), R(1), 25)});
    const std::vector<std::string> t = shown(n);
    expect(t.size() == 1 && fits(t[0], g) && open(t[0]) == 1 && t[0][980] == 'N' && d.books.open == 1, "where the two differ, neither is written");
    // A short contig between two joins that share letters with it on both sides.
    Book s({g.substr(0, 1000), g.substr(970, 50), g.substr(990, 1000)});
    apply(s, {shared(R(0), L(1), 30), shared(R(1), L(2), 30)});
    expect(shown(s) == std::vector<std::string>{g.substr(0, 1990)}, "a short contig between two joins");
    Book u({g.substr(0, 1000), g.substr(1000, 60), g.substr(1060, 1000)});
    const Done f = apply(u, {join(R(0), L(1), 0, 40, g.substr(1000, 40)), join(R(1), L(2), 40, 0, g.substr(1020, 40))});
    expect(f.books.joins == 1 && f.books.leftOut == 1 && u.sound() && fits(shown(u)[0], g), "two joins that give up the same letters: one is written");
}

std::string N(size_t n) { return std::string(n, 'N'); }

void gaps() {
    const std::string g = dna(9000, 8), a = g.substr(0, 1000), b = g.substr(1100, 1000), c = g.substr(2200, 1000), d = g.substr(3300, 1000);
    const auto scaffold = [&] { return Book({a + N(100) + b, c, d}); };
    std::string why;
    Book k = scaffold();
    Done o = apply(k, {}, {link(R(1), L(2), 100)});
    expect(k.scaffolds.size() == 2 && k.scaffolds[0] == a + N(100) + b + N(100) + c && k.sound(&why) && o.books.links == 1 && o.books.joins == 0, "a link beside a gap: both stand " + why);
    expect(shown(k) == std::vector<std::string>{a, b, c, d}, "a link does not touch contigs.fasta");
    Book r = scaffold();
    o = apply(r, {}, {link(R(0), L(1), 60)});
    expect(r.scaffolds[0] == a + N(60) + b && r.scaffolds.size() == 3 && r.sound() && o.books.gapsRenewed == 1, "the same two contigs: the new distance");
    Book t = scaffold();
    o = apply(t, {}, {link(R(0), L(2), 50)});
    expect(t.scaffolds.size() == 3 && t.scaffolds[0] == a + N(50) + c && t.sound() && o.books.gapsGivenUp == 1, "another neighbour: the old gap goes, no contig is lost");
    Book j = scaffold();
    o = apply(j, {join(R(0), L(1), 0, 0, g.substr(1000, 100))});
    expect(j.scaffolds[0] == g.substr(0, 2100) && j.scaffolds.size() == 3 && o.books.gapsClosed == 1 && j.sound(), "a join closes the gap");
    Book q = scaffold();
    o = apply(q, {join(R(1), L(2), 0, 0, g.substr(2100, 100))});
    expect(q.scaffolds.size() == 2 && q.scaffolds[0] == a + N(100) + g.substr(1100, 2100) && q.sound(), "a gap at a free end stays beside a join");
    Book e = scaffold();
    o = apply(e, {join(R(0), L(2), 0, 0, "ACGT")}, {link(R(0), L(1), 100)});
    expect(o.books.joins == 1 && o.books.links == 0 && o.books.leftOut == 1 && e.sound(), "a join has the end: no link");
    expect(o.books.entries[1].open == "a join has its end", "and the link says why");
    // A piece that is not written (too short for contigs.fasta) stands in the scaffold behind the end: a link there would lose it.
    Book w({a + N(50) + g.substr(1050, 30) + N(20) + b, c});
    w.pieces[1].drop = true;
    w.stage.rows.erase(w.stage.rows.begin() + 1);
    const std::vector<std::string> was = w.scaffolds;
    expect(w.sound(&why) && shown(w).size() == 3, "a scaffold with a piece that is not written " + why);
    o = apply(w, {}, {link(R(0), L(2), 50)});
    expect(o.books.links == 0 && o.books.leftOut == 1 && w.scaffolds == was && w.sound(&why), "no link where it would lose a piece " + why);
    o = apply(w, {}, {link(R(1), L(2), 50)});
    expect(o.books.links == 1 && w.scaffolds == std::vector<std::string>{was[0] + N(50) + c} && w.sound(&why), "at its other end there is one " + why);
    // The scaffold shows letters that a trim took from the contig: the distance is reckoned from the contig's end.
    Book h({a + g.substr(1000, 20) + N(80) + b, c});
    h.pieces[0].seq = a;
    h.pieces[0].cutBackSeq = g.substr(1000, 20);
    for (p2::RecordRow& row : h.stage.rows) row.lenAfter = h.pieces[row.piece].seq.size();
    expect(h.sound(&why), "the scaffold shows a trimmed end " + why);
    apply(h, {}, {link(R(0), L(1), 90)});
    expect(h.scaffolds[0] == a + g.substr(1000, 20) + N(70) + b && h.sound(&why), "the shown letters are part of the distance " + why);
}

void strange() {
    const std::string g = dna(5000, 9);
    const std::vector<std::string> contigs{g.substr(0, 1000), g.substr(1000, 1000), g.substr(2000, 1000), g.substr(3000, 30)};
    const auto refused = [&](const std::vector<Join>& joins, const std::vector<Join>& links, size_t n, const std::string& what) {
        Book k(contigs);
        const Done o = apply(k, joins, links);
        expect(o.books.leftOut == n && o.books.joins + o.books.links == joins.size() + links.size() - n && k.sound(), what);
        if (n == joins.size() + links.size()) expect(k.scaffolds == contigs && k.uncertain.empty() && o.before.editRows.empty() && !o.books.wrote(), what + ": nothing changed");
        for (const secondlayer::Entry& e : o.books.entries) if (!e.open.empty()) expect(e.open != "left out", what + ": it says why");
    };
    refused({join(-1, 2, 0, 0, "A"), join(1, 99, 0, 0, "A")}, {link(-1, -1, 5)}, 3, "no such ends");
    refused({join(R(0), L(0), 0, 0, "ACGT")}, {link(R(1), L(1), 40)}, 2, "a circle is proven elsewhere");
    refused({join(R(0), R(0), 0, 0, "ACGT")}, {}, 1, "an end with itself");
    refused({join(R(0), L(1), 1000, 0, "A")}, {}, 1, "a whole contig given up");
    refused({join(R(0), L(1), -3, 0, "A")}, {}, 1, "letters given up that are none");
    refused({shared(R(0), L(3), 30)}, {}, 1, "an overlap as long as a contig");
    refused({join(R(0), L(1), 0, 0, "ACRT")}, {}, 1, "other letters");
    Join j = join(R(0), L(1), 2, 2, "ACGT");
    j.gap = 3;
    refused({j}, {}, 1, "text and distance do not agree");
    refused({link(R(0), L(1), 40)}, {join(R(1), L(2), 0, 0, "A")}, 2, "a link among the joins, a join among the links");
    refused({join(R(0), L(1), 0, 0, ""), join(R(0), L(2), 0, 0, "")}, {}, 2, "two joins at one end speak against each other");
    refused({}, {link(R(0), L(1), 40), link(R(0), L(2), 40)}, 2, "two links at one end");
    refused({join(R(0), L(1), 0, 0, ""), join(R(1), L(2), 0, 0, ""), join(R(2), L(0), 0, 0, "")}, {}, 1, "a ring of three: one stays open");
    refused({}, {link(R(0), L(1), 40), link(R(1), L(2), 40), link(R(2), L(0), 40)}, 1, "a ring of links: one stays open");
    refused({join(R(0), L(1), 0, 0, "")}, {link(R(1), L(0), 40)}, 1, "a link that would make a ring of a joined contig");
    refused({}, {}, 0, "nothing decided");
    Book k(contigs);
    k.pieces[1].tag = k.tags[1] = "_circular";
    std::vector<char> closed{0, 1, 0, 0};
    expect(!secondlayer::misfit(join(R(0), L(1), 0, 0, ""), {1000, 1000, 1000, 30}, closed).empty(), "a finished molecule has no open end");
}

// "feature, operation, start, end, bases": lower-case the letters each row names, before and after.
void rows() {
    const std::string g = dna(4000, 10);
    const std::vector<std::string> contigs{rc(g.substr(0, 1000)), g.substr(1020, 1000), rc(g.substr(2020, 1000))};
    const auto row = [](long s, long e) { return "OP\tx\t" + std::to_string(s) + "\t" + std::to_string(e) + "\t" + std::to_string(e - s); };
    const std::vector<std::string> before{row(100, 130), row(0, 12), row(3, 5), row(985, 1000), row(500, 500), row(700, 720)};
    const std::vector<size_t> at{0, 0, 0, 1, 2, 2};
    Book k(contigs);
    // Contig 1 gives up 5 letters at its left end, contig 2 gives up 10 at its right; contig 3 shares 30 with nothing.
    const Done d = apply(k, {join(L(0), L(1), 5, 0, g.substr(995, 25)), join(R(1), R(2), 10, 0, g.substr(2010, 10))}, {}, before, at);
    const std::vector<std::string> t = k.texts();
    std::string why;
    expect(t.size() == 1 && fits(t[0], g) && k.sound(&why), "three contigs, two joins " + why);
    std::vector<std::string> letters;
    for (size_t i = 0; i < d.before.editRows.size(); ++i) {
        const std::string& r = d.before.editRows[i];
        if (r.compare(0, 2, "OP") != 0) continue;
        long s = 0, e = 0, n = 0;
        expect(std::sscanf(r.c_str(), "OP\tx\t%ld\t%ld\t%ld", &s, &e, &n) == 3 && e - s == n && s >= 0 && e <= static_cast<long>(t[0].size()), "a row in the contig: " + r);
        letters.push_back(t[d.before.editPieces[i]].substr(static_cast<size_t>(s), static_cast<size_t>(n)));
    }
    const auto same = [&](size_t i, const std::string& w) { return i < letters.size() && (letters[i] == w || letters[i] == rc(w)); };
    expect(letters.size() == 5, "a row whose letters are gone goes, the others stay: " + std::to_string(letters.size()));
    expect(same(0, contigs[0].substr(100, 30)) && same(1, contigs[0].substr(5, 7)) && same(2, contigs[1].substr(985, 5)) && same(3, "") && same(4, contigs[2].substr(700, 20)), "the rows name the letters they named");
}

// A genome cut into contigs of any strand and order, some of them in scaffolds already; joins and links that are true.
void cutAtRandom() {
    size_t joins = 0, links = 0, renewed = 0, closed = 0;
    for (unsigned seed = 1; seed <= 400; ++seed) {
        std::mt19937 rng(seed);
        const std::string g = dna(20000, 1000 + seed);
        struct Cut { size_t from, to; bool back; int number; };
        std::vector<std::vector<Cut>> groups;                 // scaffolds of before
        std::vector<Cut> cuts;
        for (size_t at = rng() % 50; at + 100 < g.size();) {
            const size_t to = std::min(g.size(), at + 40 + rng() % 1500);
            Cut c{at, to, false, 0};
            if (!cuts.empty() && c.from >= cuts.back().to + 30 && rng() % 3 == 0) groups.back().push_back(c); else groups.push_back({c});
            cuts.push_back(c);
            at = rng() % 3 == 0 ? to - std::min<size_t>(to - at - 1, rng() % 30) : to + 30 + rng() % 200;
        }
        std::vector<size_t> order(groups.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        for (size_t i = order.size(); i > 1; --i) std::swap(order[i - 1], order[rng() % i]);
        std::vector<std::string> scaffolds;
        std::vector<Cut> placed;
        for (const size_t i : order) {
            std::string s;
            const bool back = rng() & 1;
            for (size_t c = 0; c < groups[i].size(); ++c) s += (c ? N(groups[i][c].from - groups[i][c - 1].to) : "") + g.substr(groups[i][c].from, groups[i][c].to - groups[i][c].from);
            if (back) { s = rc(s); std::reverse(groups[i].begin(), groups[i].end()); }
            for (Cut c : groups[i]) { c.back = back; c.number = static_cast<int>(placed.size()); placed.push_back(c); }
            scaffolds.push_back(s);
        }
        std::sort(placed.begin(), placed.end(), [](const Cut& x, const Cut& y) { return x.from < y.from; });
        std::vector<Join> js, ls;
        for (size_t i = 0; i + 1 < placed.size(); ++i) {
            const Cut &x = placed[i], &y = placed[i + 1];
            const int a = x.back ? L(x.number) : R(x.number), b = y.back ? R(y.number) : L(y.number);
            const long gap = static_cast<long>(y.from) - static_cast<long>(x.to);
            const int kind = static_cast<int>(rng() % 5);
            if (kind == 0) continue;
            Join j;
            if (gap < 0) j = shared(a, b, static_cast<int>(-gap));
            else if (kind < 3) {
                const int ta = static_cast<int>(rng() % std::min<size_t>(20, (x.to - x.from) / 2)), tb = static_cast<int>(rng() % std::min<size_t>(20, (y.to - y.from) / 2));
                std::string text = g.substr(x.to - ta, ta + gap + tb);
                for (char& c : text) if (rng() % 15 == 0) c = 'N';
                j = join(a, b, ta, tb, text);
            } else if (gap >= secondlayer::kShortestRun) j = link(a, b, static_cast<int>(gap));      // a shorter run of N is written longer
            else continue;
            if (-gap >= static_cast<long>(std::min(x.to - x.from, y.to - y.from))) continue;
            if (rng() & 1) j = secondlayer::turned(j);
            (j.exact ? js : ls).push_back(j);
        }
        Book k(scaffolds);
        const size_t before = shown(k).size();
        const Done d = apply(k, js, ls);
        std::string why;
        bool genome = true;
        for (const std::string& s : shownScaffolds(k)) genome &= fits(s, g);
        const std::vector<std::string> t = shown(k);
        for (const std::string& s : t) genome &= fits(s, g);
        const std::string which = " (genome " + std::to_string(seed) + ") ";
        expect(k.sound(&why), "the tables agree" + which + why);
        expect(genome, "every contig and scaffold is the genome" + which);
        expect(t.size() + d.books.joins == before, "no contig is lost" + which);
        expect(d.books.joins + d.books.links + d.books.leftOut == js.size() + ls.size(), "every record is accounted for" + which);
        joins += d.books.joins; links += d.books.links; renewed += d.books.gapsRenewed; closed += d.books.gapsClosed;
        for (size_t i = js.size(); i > 1; --i) std::swap(js[i - 1], js[rng() % i]);
        for (size_t i = ls.size(); i > 1; --i) std::swap(ls[i - 1], ls[rng() % i]);
        for (Join& j : js) if (rng() & 1) j = secondlayer::turned(j);
        Book m(scaffolds);
        apply(m, js, ls);
        expect(m.scaffolds == k.scaffolds && shown(m) == t, "another order of the records: the same" + which);
    }
    std::printf("  400 genomes: %zu joins, %zu links, %zu gaps renewed, %zu closed\n", joins, links, renewed, closed);
    expect(joins > 1000 && links > 500 && renewed > 50 && closed > 50, "all of it has been tried");
}

void pieces() {
    const std::string g = dna(6000, 11);
    const auto ask = [](const std::vector<std::string>& texts, size_t contigs, const std::vector<Join>& joins, const std::vector<Join>& links, Books& b) {
        Decided d;
        d.joins = joins;
        d.links = links;
        return secondlayer::throughPieces(d, texts, contigs, b);
    };
    const std::string x = g.substr(0, 1000), y = g.substr(1100, 1000), s = g.substr(1005, 90);
    for (int turn = 0; turn < 8; ++turn) {                    // either strand of the two contigs and of the piece
        const std::vector<std::string> texts{turn & 1 ? rc(x) : x, turn & 2 ? rc(y) : y, turn & 4 ? rc(s) : s};
        const int a = turn & 1 ? L(0) : R(0), b = turn & 2 ? R(1) : L(1), in = turn & 4 ? R(2) : L(2);
        Books w;
        const Decided d = ask(texts, 2, {secondlayer::turned(join(a, in, 3, 4, g.substr(997, 12))), join(in ^ 1, b, 0, 0, "NNNNN")}, {}, w);
        expect(d.joins.size() == 1 && d.links.empty() && w.through == 1 && w.stopped == 0, "one join instead of two, strands " + std::to_string(turn));
        Book k({texts[0], texts[1]});
        const Done o = apply(k, d.joins, {});
        expect(o.books.joins == 1 && k.sound() && fits(shown(k)[0], g) && open(shown(k)[0]) == 5, "with the letters of the piece");
        Books v;
        const Decided l = ask(texts, 2, {join(a, in, 0, 0, g.substr(1000, 5))}, {link(in ^ 1, b, 12)}, v);
        expect(l.joins.empty() && l.links.size() == 1 && l.links[0].gap == 5 + 90 + 12 && l.links[0].spread == 20 && l.links[0].text.empty() && v.through == 1, "a join and a link: a link");
        Books u;
        const Decided n = ask(texts, 2, {join(a, in, 0, 0, g.substr(1000, 5))}, {}, u);
        expect(n.joins.empty() && n.links.empty() && u.stopped == 1 && u.through == 0, "a way that stops in the piece is not written");
    }
    // Two pieces in a row that reach over each other and over the contigs, so that nothing but the contigs' own letters is left.
    const std::vector<std::string> row{g.substr(0, 1000), g.substr(1020, 900), g.substr(960, 70), g.substr(1000, 60)};
    Books b;
    Decided d = ask(row, 2, {shared(R(0), L(2), 40), shared(R(2), L(3), 30), shared(R(3), L(1), 40), join(R(1), L(3), 0, 0, "")}, {}, b);
    expect(d.joins.empty() && b.stopped == 3, "two records at one end of a piece: no way");
    b = Books();
    d = ask(row, 2, {shared(R(0), L(2), 40), shared(R(2), L(3), 30), shared(R(3), L(1), 40)}, {}, b);
    Book k({row[0], row[1]});
    apply(k, d.joins, {});
    expect(b.through == 1 && shown(k) == std::vector<std::string>{g.substr(0, 1920)}, "through two pieces that share letters with everything");
    // The next join gives up more of the piece than was added: the rest is of the contig, which says the same letters.
    const std::vector<std::string> deep{g.substr(0, 1000), g.substr(1010, 900), g.substr(940, 80)};
    b = Books();
    d = ask(deep, 2, {shared(R(0), L(2), 60), join(R(2), L(1), 40, 10, g.substr(980, 40))}, {}, b);
    Book m({deep[0], deep[1]});
    apply(m, d.joins, {});
    expect(d.joins.size() == 1 && d.joins[0].trimA == 20 && shown(m) == std::vector<std::string>{g.substr(0, 1910)}, "letters given up behind the piece and before it");
    b = Books();
    d = ask(deep, 2, {shared(R(0), L(2), 80), join(R(2), L(1), 0, 0, "")}, {}, b);
    expect(d.joins.empty() && b.stopped == 2, "a piece of which nothing would be left");
    b = Books();
    d = ask({x, s}, 1, {join(R(0), L(1), 0, 0, ""), join(R(1), L(0), 0, 0, "")}, {}, b);
    Book ring({x});
    const Done o = apply(ring, d.joins, {});
    expect(o.books.leftOut == d.joins.size() && !o.books.wrote() && shown(ring) == std::vector<std::string>{x}, "a ring through a piece stays open");
    b = Books();
    d = ask({x, s, s}, 1, {join(R(1), L(2), 0, 0, ""), join(R(2), L(1), 0, 0, "")}, {link(-1, 99, 5)}, b);
    expect(d.joins.empty() && d.links.size() == 1 && b.through + b.stopped == 0, "a ring of pieces belongs to no contig; a strange record is left to the applier");

    // Genomes cut into contigs and pieces at random, with all true joins.
    size_t through = 0;
    for (unsigned seed = 1; seed <= 200; ++seed) {
        std::mt19937 rng(seed);
        const std::string h = dna(12000, 5000 + seed);
        struct Cut { size_t from, to; bool back, piece; int number; };
        std::vector<Cut> cuts;
        for (size_t at = 0; at + 200 < h.size();) {
            const bool piece = !cuts.empty() && rng() % 2;
            const size_t to = std::min(h.size(), at + (piece ? 40 + rng() % 60 : 300 + rng() % 900));
            cuts.push_back({at, to, (rng() & 1) != 0, piece, 0});
            at = rng() % 2 ? to - rng() % 35 : to + rng() % 40;
        }
        std::vector<std::string> texts, contigs;
        for (const bool piece : {false, true})
            for (Cut& c : cuts) {
                if (c.piece != piece) continue;
                c.number = static_cast<int>(texts.size());
                const std::string t = h.substr(c.from, c.to - c.from);
                texts.push_back(c.back ? rc(t) : t);
                if (!piece) contigs.push_back(texts.back());
            }
        std::vector<Join> joins;
        size_t ways = 0;
        for (size_t i = 0; i + 1 < cuts.size(); ++i) {
            const Cut &p = cuts[i], &q = cuts[i + 1];
            const long gap = static_cast<long>(q.from) - static_cast<long>(p.to);
            Join j = shared(p.back ? L(p.number) : R(p.number), q.back ? R(q.number) : L(q.number), static_cast<int>(std::max(0L, -gap)));
            if (gap >= 0) { j.text = h.substr(p.to, static_cast<size_t>(gap)); j.gap = static_cast<int>(gap); }
            joins.push_back(rng() & 1 ? secondlayer::turned(j) : j);
            ways += q.piece && !p.piece;
        }
        if (cuts.back().piece) --ways;                        // the last ones lead nowhere
        for (size_t i = joins.size(); i > 1; --i) std::swap(joins[i - 1], joins[rng() % i]);
        Books w;
        const Decided t = ask(texts, contigs.size(), joins, {}, w);
        Book q(contigs);
        const Done done = apply(q, t.joins, {});
        std::string why;
        size_t last = cuts.size();
        while (cuts[last - 1].piece) --last;
        const std::string all = h.substr(0, cuts[last - 1].to);
        const std::vector<std::string> got = shown(q);
        expect(w.through == ways && done.books.leftOut == 0 && got.size() == 1 && (got[0] == all || got[0] == rc(all)) && q.sound(&why), "a genome in contigs and short pieces is whole again (" + std::to_string(seed) + ") " + why);
        through += w.through;
    }
    expect(through > 500, "with many ways through pieces: " + std::to_string(through));
}

// What one thread throws reaches the caller, and every number is asked once.
void threads() {
    for (const int n : {1, 4}) {
        std::vector<int> asked(1000, 0);
        secondlayer::parallel(asked.size(), n, [&](size_t i) { ++asked[i]; });
        expect(asked == std::vector<int>(1000, 1), "every number once");
        bool caught = false;
        try { secondlayer::parallel(1000, n, [](size_t i) { if (i == 700) throw std::bad_alloc(); }); } catch (const std::bad_alloc&) { caught = true; }
        expect(caught, "no memory in a thread is no memory for the caller");
    }
}

std::string file(const std::string& name) {
    static const std::filesystem::path dir = std::filesystem::temp_directory_path() / ("second_layer_apply_" + std::to_string(std::random_device{}()));
    std::filesystem::create_directories(dir);
    return (dir / name).string();
}

void stage() {
    const std::string g = dna(12000, 40);
    std::mt19937 rng(41);
    {
        std::ofstream one(file("a_1.fq")), two(file("a_2.fq")), three(file("b_1.fq")), four(file("b_2.fq"));
        for (int i = 0; i < 1600; ++i) {                      // 40-fold
            const size_t l = 250 + rng() % 160, a = rng() % (g.size() - l + 1);
            std::string m = g.substr(a, l);
            const bool over = (a < 6030 && a + 150 > 6025) || (a + l - 150 < 6030 && a + l > 6025);
            if (rng() & 1) m = rc(m);
            if (!over) {
                three << "@r" << i << "\n" << m.substr(0, 150) << "\n+\n" << std::string(150, 'I') << "\n";
                four << "@r" << i << "\n" << rc(m).substr(0, 150) << "\n+\n" << std::string(150, 'I') << "\n";
            }
            one << "@r" << i << "\n" << m.substr(0, 150) << "\n+\n" << std::string(150, 'I') << "\n";
            two << "@r" << i << "\n" << rc(m).substr(0, 150) << "\n+\n" << std::string(150, 'I') << "\n";
        }
    }
    const std::vector<std::string> contigs{g.substr(0, 6000), rc(g.substr(6040, 5960))};
    std::string text = g.substr(6000, 40);
    text[7] = 'N';                                            // open, though the reads know it
    text[20] = text[20] == 'A' ? 'C' : 'A';                   // wrong
    const std::vector<certainty::Library> lib{{file("a_1.fq"), file("a_2.fq"), false}}, none, missing{{file("none_1.fq"), file("none_2.fq"), false}};
    int asked = 0;
    secondlayer::voter() = [&](const oneplace::Written& now, const oneplace::Records&, const std::vector<certainty::Library>&, int) {
        ++asked;
        expect(now.texts == contigs, "the vote sees the contigs");
        Decided d;
        d.joins = {join(R(0), R(1), 0, 0, text)};
        return d;
    };
    UnitigGraph graph;
    const auto with = [&](const std::vector<certainty::Library>& l, int threads, int mode, const char* judge = "1") {
        setenv("TESSERACT_BASE_CERTAINTY", judge, 1);
        Book k(contigs);
        k.rec.graph = &graph;
        oneplace::Applied before;
        secondlayer::run(k.rec, {}, l, threads, mode, before);
        unsetenv("TESSERACT_BASE_CERTAINTY");
        return k;
    };
    const Book one = with(lib, 1, 1), five = with(lib, 5, 1), plain = with(lib, 2, 1, "0"), log = with(lib, 2, 2);
    const char wrong = text[20];                              // the same reads without those over the letters 6025 to 6030, and the right text
    text[20] = g[6020];
    const Book gap = with({{file("b_1.fq"), file("b_2.fq"), false}}, 2, 1);
    text[20] = wrong;
    const std::vector<std::string> t = shown(one);
    std::string why;
    expect(t.size() == 1 && one.sound(&why) && fits(t[0], g) && open(t[0]) == 2 && t[0][6007] == 'N' && t[0][6020] == 'N', "the open letter and the wrong one are N, the rest is the genome " + why);
    expect(shown(five) == t && five.scaffolds == one.scaffolds && five.uncertain.size() == one.uncertain.size(), "1 and 5 threads write the same");
    expect(shown(plain).size() == 1 && open(shown(plain)[0]) == 1, "without base certainty the vote's own N stay");
    expect(log.scaffolds == contigs && shown(log) == contigs && log.uncertain.empty(), "log only: nothing is changed");
    size_t masked = 0, unseen = 0;
    for (const certainty::Site& u : gap.uncertain) { masked += u.action == certainty::Action::Mask; unseen += u.action == certainty::Action::Unseen; }
    expect(shown(gap).size() == 1 && fits(shown(gap)[0], g) && unseen > 0 && open(shown(gap)[0]) == masked && shown(gap)[0].find('N') != std::string::npos, "letters that no read covers stay and are listed: " + std::to_string(unseen));
    const int before = asked;
    expect(with(none, 2, 1).scaffolds == contigs && asked == before, "no pairs: nobody is asked");
    secondlayer::voter() = [&](const oneplace::Written&, const oneplace::Records&, const std::vector<certainty::Library>&, int) -> Decided { throw std::bad_alloc(); };
    expect(with(lib, 2, 1).scaffolds == contigs, "not enough memory: the assembly stays as it was");
    secondlayer::voter() = [&](const oneplace::Written&, const oneplace::Records&, const std::vector<certainty::Library>&, int) -> Decided { throw std::runtime_error("a file ends early"); };
    expect(with(lib, 2, 1).scaffolds == contigs && with(missing, 2, 1).scaffolds == contigs, "a file that ends early, or is not there: the same");
    secondlayer::voter() = [&](const oneplace::Written& now, const oneplace::Records&, const std::vector<certainty::Library>&, int) -> Decided { return {{}, {}, {now.texts.at(99)}, "", ""}; };
    expect(with(lib, 2, 1).scaffolds == contigs, "any other mishap: the same");
    // Something goes wrong in the middle of the writing (here a row of the tables that is none): nothing of it stays behind.
    secondlayer::voter() = [&](const oneplace::Written&, const oneplace::Records&, const std::vector<certainty::Library>&, int) {
        Decided d;
        d.joins = {join(R(0), R(1), 0, 0, text)};
        return d;
    };
    setenv("TESSERACT_BASE_CERTAINTY", "1", 1);
    Book half(contigs);
    half.rec.graph = &graph;
    oneplace::Applied rows;
    rows.editRows = {"none\tx\ty\tz\t0"};
    rows.editPieces = {1};
    const Books failed = secondlayer::run(half.rec, {}, lib, 2, 1, rows);
    expect(!failed.idle.empty() && !failed.wrote() && failed.contigs == 2 && half.scaffolds == contigs && shown(half) == contigs && half.sound(&why) && rows.editRows.size() == 1 && rows.joins == 0,
           "a mishap while the joins are written: the assembly stays as it was");
    // With a short piece of the graph in the gap: the vote sees it behind the contigs, and the contig holds its letters.
    secondlayer::voter() = [&](const oneplace::Written& now, const oneplace::Records&, const std::vector<certainty::Library>&, int) {
        expect(now.texts.size() == 3 && now.finished.size() == 3 && now.texts[2] == rc(g.substr(5990, 45)), "the vote sees the short piece behind the contigs");
        Decided d;
        d.joins = {shared(R(0), R(2), 10), join(L(2), R(1), 0, 0, g.substr(6035, 5))};
        return d;
    };
    Book piece(contigs);
    piece.rec.graph = &graph;
    oneplace::Applied before2;
    const Books b = secondlayer::run(piece.rec, {rc(g.substr(5990, 45))}, lib, 2, 1, before2);
    expect(shown(piece) == std::vector<std::string>{g.substr(0, 12000)} && piece.sound(&why) && b.joins == 1 && b.through == 1 && b.pieces == 1, "a way through it is one join " + why);
    // Letters that a single molecule bears out stay, and stand in the table, from whichever side the join is told.
    for (const bool other : {false, true}) {
        secondlayer::voter() = [&](const oneplace::Written&, const oneplace::Records&, const std::vector<certainty::Library>&, int) {
            Join j = join(R(0), R(1), 0, 0, g.substr(6000, 40));
            j.lone = {{10, 0.002}, {21, 0.003}};
            Decided d;
            d.joins = {other ? secondlayer::turned(j) : j};
            return d;
        };
        Book k(contigs);
        k.rec.graph = &graph;
        oneplace::Applied before3;
        const Books l = secondlayer::run(k.rec, {}, lib, 2, 1, before3);
        size_t listed = 0;
        for (const certainty::Site& u : k.uncertain) {
            const size_t at = fits(k.scaffolds[0], g) ? u.position : k.scaffolds[0].size() - 1 - u.position;
            listed += u.action == certainty::Action::Doubt && u.fragments == 1 && u.written == k.scaffolds[0][u.position] && ((at == 6010 && u.wrong == 0.002) || (at == 6021 && u.wrong == 0.003));
        }
        expect(l.lone == 2 && listed == 2 && k.uncertain.size() == 2 && open(shown(k)[0]) == 0, "letters of a single molecule stay and are listed: " + std::to_string(listed));
    }
    secondlayer::voter() = [&](const oneplace::Written&, const oneplace::Records&, const std::vector<certainty::Library>&, int) {
        Decided d;
        d.quiet = "nothing was sure enough";
        return d;
    };
    Book silent(contigs);
    silent.rec.graph = &graph;
    oneplace::Applied before4;
    const Books q = secondlayer::run(silent.rec, {}, lib, 2, 1, before4);
    expect(q.idle.empty() && !q.wrote() && secondlayer::html(q).find("joined nothing: nothing was sure enough") != std::string::npos && secondlayer::json(q).find("nothing was sure enough") != std::string::npos,
           "a layer that joins nothing says why");
    unsetenv("TESSERACT_BASE_CERTAINTY");
    std::filesystem::remove_all(std::filesystem::path(file("x")).parent_path());
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    one();
    gaps();
    strange();
    rows();
    cutAtRandom();
    pieces();
    threads();
    stage();
    return finish("test_second_layer_apply");
}
