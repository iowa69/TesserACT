// OP (TESSERACT_ONE_PLACE, src/one_place.{h,cpp}): the last joining step, on the finished contigs.
//
//   1. the question alone, on small invented genomes: a hole that reads cross, a tandem copy too many, two rivals,
//      a repeat longer than the fragments, a circle, reads on one side only, strange input;
//   2. the records after a join: scaffolds, gaps, tags, order, N, walks, the tables of the record stage;
//   3. the whole stage on read files: 1 and 5 threads, log only, files that do not exist;
//   3b. many short contigs of related genomes with TESSERACT_LEAN off and on: the same answer in every field;
//   4. the bases a join wrote, judged once more: a wrong one is N, a right one stays, a wrong stretch is not written.
// Whatever is joined must stand in the genome base by base; everything else must stay open.
#include "steady_draws.h"
#include "test_v3_resolve_util.h"
#include "test_env.h"
#include "head_letters.h"
#include "one_place.h"
#include "record_book.h"

#include <algorithm>
#include <set>

using namespace v3r;
using namespace ts;
using oneplace::Join;
using book::Book;

namespace {

struct Reads {
    std::vector<oneplace::Pair> pairs;
    size_t at = 0;
    oneplace::PairSource source() {
        at = 0;
        return [this](oneplace::Pair& p) { if (at == pairs.size()) return false; p = pairs[at++]; return true; };
    }
};

// Pairs of 2 x 150 bases, `depth` fold, one base in 300 wrong and known as doubtful. Molecules 330 +- 40.
void sequence(Reads& r, const std::string& genome, double depth, unsigned seed, bool circle = false) {
    std::mt19937 rng(seed);
    draws::normal_distribution<double> length(330, 40);
    const std::string g = circle ? genome + genome.substr(0, 1000) : genome;
    const size_t n = static_cast<size_t>(depth * static_cast<double>(genome.size()) / 300);
    for (size_t i = 0; i < n; ++i) {
        const size_t l = static_cast<size_t>(std::min(900.0, std::max(170.0, length(rng))));
        if (g.size() < l) return;
        const size_t a = rng() % (circle ? genome.size() : g.size() - l + 1);
        std::string m = g.substr(a, l);
        if (rng() & 1) m = rc(m);
        oneplace::Pair p;
        p.seq[0] = m.substr(0, 150);
        p.seq[1] = rc(m).substr(0, 150);
        for (int k = 0; k < 2; ++k) {
            p.qual[k].assign(p.seq[k].size(), 'I');
            for (size_t b = 0; b < p.seq[k].size(); ++b)
                if (rng() % 300 == 0) { p.seq[k][b] = "ACGT"[rng() % 4]; p.qual[k][b] = '+'; }
        }
        r.pairs.push_back(std::move(p));
    }
}

bool inside(const std::string& s, const std::string& genome) {
    return genome.find(s) != std::string::npos || genome.find(rc(s)) != std::string::npos;
}

struct Case { size_t made = 0, wrong = 0, contigs = 0; std::vector<Join> joins; std::string idle; std::vector<std::string> out; };

Case ask(const std::vector<std::string>& contigs, Reads& reads, const std::string& genome, oneplace::Graph g = oneplace::Graph(),
         const std::vector<char>& finished = {}, int threads = 2, const std::vector<double>& depths = {}) {
    Case c;
    oneplace::Answer a = oneplace::solve(contigs, finished, std::move(g), reads.source(), threads, depths);
    c.joins = a.joins;
    c.idle = a.idle;
    for (const Join& j : a.joins) c.made += j.made();
    std::vector<std::string> based;                           // contigs without a base stand last and have no record
    for (const std::string& t : contigs) if (t.find_first_of("ACGT") != std::string::npos) based.push_back(t);
    Book b(based);
    oneplace::apply(a.joins, b.rec);
    c.out = b.texts();
    c.contigs = c.out.size();
    for (std::string s : c.out) {
        std::string t;                                        // N of a junction may stand for any base
        for (char ch : s) if (ch != 'N') t += ch;
        if (t.size() == s.size() && !inside(s, genome)) ++c.wrong;
    }
    if (!b.sound()) c.wrong += 1000;
    for (const Join& j : a.joins)
        if (j.odds >= 1 || j.made())
            std::printf("    %d%c-%d%c gap %d %s reads %d pairs %d odds %.2g length %.2g %s\n", j.x >> 1, j.x & 1 ? '-' : '+', j.y >> 1, j.y & 1 ? '-' : '+', j.gap,
                        oneplace::roadName(j.road), j.reads, j.pairs, j.odds, j.lengthOdds, j.open.c_str());
    return c;
}

void question() {
    const std::string g = dna(40000, 1);
    {
        Reads r;
        sequence(r, g, 40, 2);
        const std::vector<std::string> contigs{g.substr(0, 15000), rc(g.substr(15040, 12000)), g.substr(27010, 12990)};
        const Case c = ask(contigs, r, g);
        expect(c.made == 2 && c.contigs == 1 && c.wrong == 0 && (c.out[0] == g || c.out[0] == rc(g)), "two holes of 40 and -30 bases that reads cross: one contig, the genome base by base");
        const Case d = ask(contigs, r, g, {}, {}, 7);
        bool same = c.joins.size() == d.joins.size();
        for (size_t i = 0; same && i < c.joins.size(); ++i)
            same = c.joins[i].x == d.joins[i].x && c.joins[i].y == d.joins[i].y && c.joins[i].gap == d.joins[i].gap && c.joins[i].odds == d.joins[i].odds &&
                   c.joins[i].lengthOdds == d.joins[i].lengthOdds && c.joins[i].junction == d.joins[i].junction;
        expect(same, "2 and 7 threads: the same candidates, odds and bases");
        const Case f = ask(contigs, r, g, {}, {0, 1, 0});
        expect(f.made == 0 && f.contigs == 3, "a finished molecule is not joined, whatever the reads say");
    }
    {   // a letter that every read across leaves out: its place in the text is held by an A, and the join says that nobody knows it
        Reads r;
        sequence(r, g, 40, 2);
        const size_t blind = g.find_first_not_of('A', 15020);
        for (oneplace::Pair& p : r.pairs) for (int m = 0; m < 2; ++m) for (const bool turn : {false, true}) {
            const std::string s = turn ? rc(p.seq[m]) : p.seq[m];
            for (const size_t from : {0u, 60u, 120u}) if (const size_t at = g.find(s.substr(from, 30)); at != std::string::npos && at >= from) {
                const size_t begin = at - from;
                if (begin <= blind && blind < begin + 150) { const size_t i = turn ? 149 - (blind - begin) : blind - begin; p.seq[m][i] = 'N'; p.qual[m][i] = '#'; }
                break;
            }
        }
        const Case c = ask({g.substr(0, 15000), g.substr(15040)}, r, g);
        bool said = false;
        for (const Join& j : c.joins) if (j.made()) {
            const std::string m = j.junction.substr(static_cast<size_t>(j.cut), 40), held = j.plain.substr(static_cast<size_t>(j.cut), 40), right = g.substr(15000, 40);
            const size_t at = m.find('N');
            said = (at == blind - 15000 || at == 39 + 15000 - blind) && m.rfind('N') == at && held[at] == 'A' && j.unknown == std::vector<size_t>{static_cast<size_t>(j.cut) + at};
        }
        std::string held = g;
        held[blind] = 'A';
        expect(c.made == 1 && said && c.out.size() == 1 && (c.out[0] == held || c.out[0] == rc(held)), "a letter that no read shows is N in the junction and unknown to the join");
    }
    {   // TESSERACT_BARE_OVERLAP_OPEN: ends that share 60 letters stay open, without a link; the hole that reads cross is closed as before
        Reads r;
        sequence(r, g, 40, 2);
        const std::vector<std::string> contigs{g.substr(0, 15000), g.substr(14940, 12060), g.substr(27040)};
        const Case off = ask(contigs, r, g);
        size_t bare = 0, claims = 0;
        for (const Join& j : off.joins) { bare += j.made() && j.road == oneplace::Road::Overlap; claims += j.bare; }
        expect(off.made == 2 && bare == 1 && claims == 0 && off.wrong == 0, "without the switch: an overlap and a hole, both joined");
        ::setenv("TESSERACT_BARE_OVERLAP_OPEN", "1", 1);
        const Case on = ask(contigs, r, g);
        ::unsetenv("TESSERACT_BARE_OVERLAP_OPEN");
        size_t open = 0;
        bool rest = on.joins.size() == off.joins.size();
        for (size_t i = 0; rest && i < on.joins.size(); ++i) {
            const Join &j = on.joins[i], &k = off.joins[i];
            rest = j.x == k.x && j.y == k.y && j.gap == k.gap && j.odds == k.odds && (j.road == oneplace::Road::Overlap ? j.bare && !j.made() && !j.link : !j.bare && j.made() == k.made() && j.link == k.link);
            open += j.open == "a bare overlap";
        }
        expect(rest && open == 1 && on.made == 1 && on.contigs == 2 && on.wrong == 0, "with it: the overlap is open and no link, everything else is the same");
    }
    {   // TESSERACT_RELATED_ENDS: 40 places u + w + v whose stretch w of 40 letters stands in a relative too (z + w + y). The contigs are u + w, w + v and
        // w + y: every u + w has its neighbour and one other partner, and at half of them a false pair crosses to that one.
        Reads r;
        sequence(r, g, 40, 2);
        std::vector<std::string> contigs{g.substr(0, 20000), g.substr(20500)};
        const auto pair = [&](const std::string& left, const std::string& right) {      // a molecule of 300 letters, half of it in each contig
            oneplace::Pair p;
            p.seq[0] = left.substr(left.size() - 170, 130);
            p.seq[1] = rc(right.substr(50, 130));
            for (int k = 0; k < 2; ++k) p.qual[k].assign(p.seq[k].size(), 'I');
            r.pairs.push_back(p);
        };
        std::set<std::pair<int, int>> real, relative;
        for (unsigned i = 0; i < 40; ++i) {
            const std::string u = dna(500, 100 + i), w = dna(40, 200 + i), v = dna(500, 300 + i), z = dna(500, 400 + i), y = dna(500, 500 + i);
            sequence(r, u + w + v, 20, 600 + i);
            sequence(r, z + w + y, 20, 700 + i);
            const int at = static_cast<int>(contigs.size());
            for (const std::string& t : {u + w, w + v, w + y}) contigs.push_back(t);
            real.insert({at, at + 1});
            relative.insert({at, at + 2});
            if (i % 2) pair(u + w, w + y);
        }
        // Two pairs of ends of which the neighbours are missing, each with one false molecule across: the same 60 letters, and 60 that differ in 8 places.
        const int same = static_cast<int>(contigs.size());
        for (const bool differ : {false, true}) {
            const std::string u = dna(600, differ ? 801 : 811), w = dna(60, differ ? 802 : 812), y = dna(600, differ ? 803 : 813);
            std::string other = w;
            if (differ) for (size_t i = 4; i < 60; i += 7) other[i] = other[i] == 'A' ? 'C' : 'A';
            sequence(r, u + w, 20, differ ? 804 : 814);
            sequence(r, other + y, 20, differ ? 805 : 815);
            contigs.push_back(u + w);
            contigs.push_back(other + y);
            pair(u + w, other + y);
            if (differ) r.pairs.back().seq[0] = (u + w).substr(560) + y.substr(0, 50), r.pairs.back().qual[0].assign(150, 'I');      // only a read proposes such a place: one of a third relative
        }
        const auto run = [&](const char* on, int threads) {
            ::setenv("TESSERACT_RELATED_ENDS", on, 1);
            oneplace::Answer a = oneplace::solve(contigs, {}, oneplace::Graph(), r.source(), threads);
            ::unsetenv("TESSERACT_RELATED_ENDS");
            return a;
        };
        const auto odds = [&](const oneplace::Answer& a, int x, int y) {
            double best = 0;
            for (const Join& j : a.joins) if (std::minmax(j.x >> 1, j.y >> 1) == std::minmax(x, y)) best = std::max(best, j.odds);
            return best;
        };
        const oneplace::Answer off = run("0", 2), on = run("1", 2), again = run("1", 7);
        expect(off.rates.relatives == 0 && off.rates.weaker == 0, "related ends, without the switch nothing is counted");
        expect(on.rates.relatives == 40 && on.rates.relativesCrossed == 20 && on.rates.weaker == 20 && on.rates.weakerTwice == 0,
               "with it: 40 partners beside the neighbour, a molecule crosses to 20 of them (" + std::to_string(on.rates.relatives) + ", " + std::to_string(on.rates.relativesCrossed) + ", " +
                   std::to_string(on.rates.weaker) + ", " + std::to_string(on.rates.weakerTwice) + ")");
        size_t kept = 0, before = 0, wrong = 0;
        for (const auto& t : real) { before += odds(off, t.first, t.second) >= oneplace::kLossRatio; kept += odds(on, t.first, t.second) >= oneplace::kLossRatio; }
        for (const auto& t : relative) wrong += odds(on, t.first, t.second) >= oneplace::kLossRatio;
        expect(before == 40 && kept == 40 && wrong == 0, "the real neighbours stay proven (" + std::to_string(before) + ", " + std::to_string(kept) + "), no relative is");
        for (const int k : {0, 2}) {
            const double a = odds(off, same + k, same + k + 1), b = odds(on, same + k, same + k + 1);
            char text[200];
            std::snprintf(text, sizeof(text), "ends that share letters%s and one false molecule: proven before (%.2g), not with it (%.2g)", k ? " but for 8 of 60" : "", a, b);
            expect(a >= oneplace::kLossRatio && b < oneplace::kLossRatio, text);
        }
        bool equal = on.joins.size() == again.joins.size();
        for (size_t i = 0; equal && i < on.joins.size(); ++i) equal = on.joins[i].odds == again.joins[i].odds && on.joins[i].x == again.joins[i].x && on.joins[i].y == again.joins[i].y;
        expect(equal, "2 and 7 threads: the same odds with it");
    }
    {   // both ends hold two copies of a tandem repeat
        const std::string unit = dna(70, 3);
        for (const int copies : {2, 3, 5}) {
            std::string t, a = g.substr(0, 14000), b = g.substr(14000, 14000);
            for (int i = 0; i < copies; ++i) t += unit;
            Reads r;
            sequence(r, a + t + b, 40, 4);
            const Case c = ask({a + unit + unit, unit + unit + b}, r, a + t + b);
            expect(c.wrong == 0, "tandem repeat of " + std::to_string(copies) + " copies, two at each end: right length or open (" + std::to_string(c.made) + " made)");
        }
        std::string t;
        for (int i = 0; i < 20; ++i) t += unit;
        const std::string whole = g.substr(0, 14000) + t + g.substr(14000, 14000);
        Reads r;
        sequence(r, whole, 40, 5);
        const Case c = ask({whole.substr(0, 14210), whole.substr(14000 + t.size() - 210)}, r, whole);
        expect(c.made == 0, "tandem repeat of 1400 bases, longer than the molecules: open");
    }
    for (const int part : {100, 75, 50}) {   // both lengths are in the sample: a unit pair once more in `part` % of the cells
        std::string one = dna(102, 30), two = one;
        for (const size_t at : {9u, 37u, 60u, 81u, 98u}) two[at] = two[at] == 'A' ? 'C' : 'A';
        const std::string a = g.substr(0, 14000), b = g.substr(14000, 14000), longer = a + one + two + one + two + b, shorter = a + one + two + b;
        size_t longs = 0, shorts = 0;
        for (unsigned seed = 1; seed <= 6; ++seed) {
            Reads r;
            sequence(r, longer, 0.6 * part, 40 + seed);
            sequence(r, shorter, 0.6 * (100 - part), 60 + seed);
            const Case c = ask({a + one, two + b}, r, longer);
            for (const std::string& s : c.out) { longs += inside(s, longer) && s.size() > 20000 && !inside(s, shorter); shorts += inside(s, shorter) && s.size() > 20000; }
        }
        std::printf("    two lengths, longer one in %d %%: long %zu short %zu of 6\n", part, longs, shorts);
        expect(part == 50 ? longs + shorts <= 1 : shorts == 0, "two units once more in the genome: the shorter text is not written");
    }
    {   // the graph knows a road of 100 bases, and only one, but no molecule walks it
        Reads r;
        sequence(r, g.substr(0, 20000), 40, 15);
        sequence(r, g.substr(20100), 40, 16);
        oneplace::Graph road;
        road.seq = {g.substr(0, 20000), g.substr(19970, 160), g.substr(20100)};
        road.out = {{2}, {}, {4}, {1}, {}, {3}};
        road.depth = {40, 40, 40};
        road.overlap = 30;
        const Case c = ask({g.substr(0, 20000), g.substr(20100)}, r, g, road);
        expect(c.made == 0, "a graph road that no molecule walks: open");
        bool link = false;
        for (const Join& j : c.joins) link |= j.link;
        expect(!link, "and no link, for nothing crosses");
        // 400 bases: hardly a molecule could cross, so none seen is no surprise, and no other road is left. Among many
        // contigs that is proof enough of the neighbour.
        oneplace::Graph far = road;
        far.seq = {g.substr(0, 20000), g.substr(19970, 460), g.substr(20400)};
        Reads apart;
        sequence(apart, g.substr(0, 20000), 40, 15);
        sequence(apart, g.substr(20400), 40, 16);
        std::vector<std::string> many{g.substr(0, 20000), g.substr(20400)};
        std::string whole = g;
        for (unsigned i = 0; i < 200; ++i) {
            many.push_back(dna(1000, 1000 + i));
            sequence(apart, many.back(), 20, 2000 + i);
            whole += "N" + many.back();
            far.seq.push_back(many.back());                   // small circles: they end nowhere
            far.out.push_back({static_cast<int>(2 * i + 6)});
            far.out.push_back({static_cast<int>(2 * i + 7)});
            far.depth.push_back(40);
        }
        const Case e = ask(many, apart, whole, far);
        bool guess = false;
        for (const Join& j : e.joins) guess |= j.odds >= oneplace::kLossRatio && !j.made() && !j.link;
        expect(e.made == 0 && guess, "the neighbour by elimination only: the road is a guess, neither text nor link");
        Reads all;
        sequence(all, g, 40, 17);
        const Case d = ask({g.substr(0, 20000), g.substr(20100)}, all, g, road);
        expect(d.made == 1 && d.wrong == 0 && d.contigs == 1, "the same road with molecules on it: written");
    }
    {   // a contig far thinner than any molecule of the culture
        Reads r;
        sequence(r, g, 40, 18);
        const std::vector<std::string> contigs{g.substr(0, 15000), g.substr(15000, 1000), g.substr(16000)};
        const Case real = ask(contigs, r, g, {}, {}, 2, {40, 40, 40}), thin = ask(contigs, r, g, {}, {}, 2, {40, 14, 40}), stray = ask(contigs, r, g, {}, {}, 2, {40, 0.8, 40});
        bool why = false;
        for (const Join& j : stray.joins) why |= j.open == "foreign molecule";
        expect(real.made == 2 && thin.made == 2, "contigs of the usual depth and of a third of it are joined");
        expect(stray.made == 0 && why, "a contig at a fiftieth of the depth is foreign: not joined");
    }
    {   // X is followed by Y in one half of the culture and by Z in the other
        const std::string x = g.substr(0, 12000), y = g.substr(12000, 12000), z = g.substr(24000, 12000);
        Reads r;
        sequence(r, x + y, 20, 6);
        sequence(r, x + z, 20, 7);
        const Case c = ask({x, y, z}, r, x + y + "N" + x + z);
        expect(c.made == 0 && c.contigs == 3, "two rivals with the same support: open");
    }
    {   // a repeat of 2500 bases in two places
        const std::string R = dna(2500, 8), a = g.substr(0, 9000), b = g.substr(9000, 9000), c1 = g.substr(18000, 9000), d = g.substr(27000, 9000);
        const std::string whole = a + R + b + c1 + R + d;
        Reads r;
        sequence(r, whole, 40, 9);
        const Case c = ask({a, R, b, c1, d}, r, whole);
        bool only = true;                                     // b and c1 are neighbours
        for (const Join& j : c.joins) if (j.made()) only &= std::min(j.x >> 1, j.y >> 1) == 2 && std::max(j.x >> 1, j.y >> 1) == 3;
        expect(only && c.wrong == 0, "a repeat longer than the fragments is not entered");
    }
    {   // a plasmid cut open, and a chromosome in two pieces
        const std::string p = dna(5000, 10);
        Reads r;
        sequence(r, p, 60, 11, true);
        sequence(r, g, 40, 12);
        const Case c = ask({g.substr(0, 20000), g.substr(20000), p}, r, g + "N" + p + p);
        bool own = false;
        for (const Join& j : c.joins) if ((j.x >> 1) == (j.y >> 1)) { own = true; if (j.made()) own = false; }
        expect(c.made == 1 && c.contigs == 2 && c.wrong == 0 && own, "a circle is not joined to itself, the chromosome is");
        const Case halves = ask({g.substr(0, 20000), g.substr(20000), p.substr(0, 2500), p.substr(2500)}, r, g + "N" + p + p);
        expect(halves.contigs == 2 && halves.wrong == 0, "two halves of a circle become one linear contig, once around");
    }
    {   // nothing reads across: only reads that end at the hole
        Reads r;
        sequence(r, g.substr(0, 20000), 40, 13);
        sequence(r, g.substr(20000, 60), 0, 14);
        const Case c = ask({g.substr(0, 19900), g.substr(20100)}, r, g);
        expect(c.made == 0, "reads that leave one end and meet nothing: open");
        Reads two;
        sequence(two, g.substr(0, 20000), 40, 13);
        sequence(two, g.substr(20000), 40, 14);
        const Case d = ask({g.substr(0, 20000), g.substr(20000)}, two, g);
        expect(d.made == 0, "two pieces that no molecule connects: open");
    }
}

void strange() {
    const std::string g = dna(30000, 20);
    Reads none, r;
    sequence(r, g, 30, 21);
    expect(ask({}, none, g).idle == "fewer than two contigs" && ask({g}, r, g).idle == "fewer than two contigs", "no contig, one contig: nothing to ask");
    expect(ask({g.substr(0, 9000), g.substr(9000)}, none, g).idle == "too few pairs inside contigs", "no reads: nothing is learned, nothing joined");
    Reads odd;
    sequence(odd, g, 30, 22);
    for (size_t i = 0; i < odd.pairs.size(); i += 5) {
        oneplace::Pair& p = odd.pairs[i];
        if (i % 4 == 0) p.seq[0].clear();
        else if (i % 4 == 1) p.seq[1] = std::string(150, 'N');
        else if (i % 4 == 2) p.qual[0] = "I";
        else p.seq[0] = "AC*-acgtRYK";
    }
    const Case c = ask({g.substr(0, 9000), g.substr(9000, 9000), g.substr(18000), "A", std::string(500, 'A'), "", "NNNNNNNNNN"}, odd, g + "N" + std::string(500, 'A'));
    expect(c.wrong == 0 && c.contigs == 3, "empty reads, wrong letters, short qualities, empty and one-base contigs: no crash, nothing wrong");
    oneplace::Graph broken;
    broken.seq = {g.substr(0, 9000), "", g.substr(9000, 100)};
    broken.out = {{2}, {}, {4}};
    broken.overlap = 30;
    expect(ask({g.substr(0, 9000), g.substr(9000)}, odd, g, broken).wrong == 0, "a graph with an empty segment and missing links: no crash, nothing wrong");
    // fragments of one length, and all reads the same molecule
    Reads one;
    oneplace::Pair p;
    p.seq[0] = g.substr(8900, 150);
    p.seq[1] = rc(g.substr(9100, 150));
    one.pairs.assign(5000, p);
    expect(ask({g.substr(0, 9000), g.substr(9000)}, one, g).made == 0, "one molecule read 5000 times is one molecule");
}

Join join(int x, int y, int gap, const std::string& middle) {
    Join j;
    j.x = x; j.y = y; j.gap = gap;
    j.junction = "ACGT" + middle + "AC";
    j.plain = j.junction;
    j.cut = 4;
    return j;
}

void records() {
    const std::string a = dna(900, 30), b = dna(700, 31), c = dna(500, 32), d = dna(400, 33), n10(10, 'N');
    std::string why;
    {
        Book k({a + n10 + b, c, d});
        const oneplace::Applied w = oneplace::apply({}, k.rec);
        expect(w.joins == 0 && k.scaffolds.size() == 3 && k.texts() == std::vector<std::string>({a, b, c, d}) && k.sound(&why), "no join: nothing is touched " + why);
    }
    {   // the join across the gap of a scaffold fills it
        Book k({a + n10 + b, c, d});
        const oneplace::Applied w = oneplace::apply({join(0, 2, 3, "TTG")}, k.rec);
        expect(w.joins == 1 && w.gapsClosed == 1 && w.gapsCut == 0 && k.scaffolds[0] == a + "TTG" + b && k.scaffolds.size() == 3 && k.sound(&why), "a join inside a scaffold closes its gap " + why);
        expect(w.editRows.size() == 1 && w.editRows[0].find("OP\tjoin:") == 0 && w.editPieces[0] == 0, "the join is an edit record of its contig");
        std::vector<EmitPiece> named = k.pieces;
        for (size_t i = 0; i < named.size(); ++i) if (!named[i].drop) named[i].name = "NODE_" + std::to_string(i + 1);
        const std::vector<std::string> rows = oneplace::editRows(w, named);
        expect(rows.size() == 1 && rows[0] == "NODE_1\t" + w.editRows[0], "in p2_edits.tsv it stands behind the name of the contig");
        named[0].drop = 4;                   // a later step left the contig out: other records hold its letters
        named[0].name.clear();
        expect(oneplace::editRows(w, named).empty(), "no row for a contig that a later step left out: it has no name");
    }
    {   // the join says otherwise: the gap is cut
        Book k({a + n10 + b, c, d});
        const oneplace::Applied w = oneplace::apply({join(0, 5, 2, "GG")}, k.rec);
        const std::vector<std::string> t = k.texts();
        expect(w.joins == 1 && w.gapsCut == 1 && k.scaffolds.size() == 3 && std::count(t.begin(), t.end(), a + "GG" + rc(c)) == 1 && std::count(t.begin(), t.end(), b) == 1 && k.sound(&why),
               "a join against a scaffold cuts it, the rest is kept " + why);
    }
    {   // a contig joined at the outer end of a scaffold brings the scaffold along
        Book k({a + n10 + b, c, d});
        const oneplace::Applied w = oneplace::apply({join(2, 4, -5, b.substr(b.size() - 5))}, k.rec);
        expect(w.joins == 1 && w.gapsCut == 0 && k.scaffolds.size() == 2 && k.sound(&why), "a join at the end of a scaffold keeps its gap " + why);
        expect(k.scaffolds[0] == a + n10 + b + c.substr(5) || k.scaffolds[0] == rc(a + n10 + b + c.substr(5)), "an overlap of 5 is written once");
    }
    {   // ring of joins: once around, one join left out
        Book k({a, b, c});
        const oneplace::Applied w = oneplace::apply({join(0, 2, 1, "A"), join(2, 4, 1, "C"), join(4, 0, 1, "G")}, k.rec);
        expect(w.joins == 2 && w.closing == 1 && k.texts() == std::vector<std::string>({a + "A" + b + "C" + c}) && k.sound(&why), "a ring of joins is written linear " + why);
    }
    {   // N of the contigs and of the junction
        Book k({a, b});
        k.uncertain.resize(3);
        k.uncertain[0].record = 0; k.uncertain[0].position = 100; k.uncertain[0].action = certainty::Action::Mask;
        k.uncertain[1].record = 1; k.uncertain[1].position = 10; k.uncertain[1].action = certainty::Action::Mask;
        k.uncertain[2].record = 1; k.uncertain[2].position = 2; k.uncertain[2].action = certainty::Action::Mask;
        Join j = join(0, 3, -4, a.substr(a.size() - 4));
        j.junction[5] = 'N';
        oneplace::apply({j}, k.rec);
        std::string t = k.pieces[0].seq;
        certainty::applyMask(t, "x", k.judged, k.uncertain, 0, 0, nullptr);
        std::string want = a + rc(b).substr(4);
        want[100] = want[a.size() - 3] = want[a.size() - 4 + b.size() - 11] = want[a.size() - 4 + b.size() - 3] = 'N';
        expect(k.pieces.size() == 1 && t == want && k.sound(&why), "masked bases move with their bases, a doubtful junction base is N " + why);
    }
    {   // tags, groups, order
        Book k({a, b, c, d});
        k.tags = {"_chr", "_plas_1", "_plas_2_circular", "_unk"};
        k.blocks = {0, 1, 2, 4};
        k.rec.groups = 2;
        for (size_t i = 0; i < 4; ++i) k.pieces[i].tag = k.tags[i];
        const oneplace::Applied w = oneplace::apply({join(2, 6, 1, "A")}, k.rec);
        expect(w.joins == 1 && k.sound(&why) && std::set<std::string>(k.tags.begin(), k.tags.end()) == std::set<std::string>({"_chr", "_plas_1", "_plas_2_circular"}),
               "an unassigned piece joined to a plasmid takes its name, the circle keeps its own " + why);
    }
    {   // only the neighbour is proven: the contigs stay apart, the scaffold names the distance
        const auto link = [](int x, int y, int distance) { Join j = join(x, y, 5, "ACGTA"); j.open = "number of copies"; j.link = true; j.distance = distance; return j; };
        Book k({a, b, c, d});
        k.uncertain.resize(1);
        k.uncertain[0].record = 1; k.uncertain[0].position = 10; k.uncertain[0].action = certainty::Action::Mask;
        const oneplace::Applied w = oneplace::apply({link(0, 3, 37), link(1, 5, -60)}, k.rec);
        const std::vector<std::string> t = k.texts();
        const std::string whole = c + "N" + a + std::string(37, 'N') + rc(b);
        expect(w.joins == 0 && w.links == 2 && w.editRows.empty() && (k.scaffolds[0] == whole || k.scaffolds[0] == rc(whole)) && k.sound(&why),
               "links: N of the estimated length between the contigs, one N where they overlap " + why);
        expect(t.size() == 4 && std::count(t.begin(), t.end(), a) == 1 && std::count(t.begin(), t.end(), d) == 1 && std::count(t.begin(), t.end(), b) + std::count(t.begin(), t.end(), rc(b)) == 1,
               "links: the contigs themselves are what they were");
        std::string s = k.scaffolds[0];
        certainty::applyMask(s, "x", k.judged, k.uncertain, 0, 0, nullptr);
        std::string want = whole;
        want[want.size() - 11] = 'N';
        expect(s == want || s == rc(want), "links: a masked base stays with its contig");
        Book m({a + n10 + b, c, d});
        const oneplace::Applied v = oneplace::apply({link(0, 4, 20), join(4, 6, 1, "A"), link(6, 4, 20)}, m.rec);
        expect(v.links == 0 && v.linksLeft == 2 && v.joins == 1 && m.scaffolds.size() == 2 && m.sound(&why), "a link gives way to a gap of a scaffold and to a circle " + why);
        // --no-scaffold: only what has a text is written.
        Book p({a, b, c, d});
        p.rec.links = false;
        std::vector<Join> both{link(0, 3, 37), join(4, 6, 1, "A")};
        oneplace::Review checked;
        const oneplace::Applied u = oneplace::carry(both, p.rec, {}, 1, 500, checked);
        expect(u.links == 0 && u.joins == 1 && !both[0].link && p.scaffolds.size() == 3 && p.sound(&why), "without links a neighbour is no scaffold, a join is written " + why);
    }
    {   // contigs.fasta: block by block, the longest first, though a scaffold holds a short one before a long one; a layout keeps its order
        const auto cut = [&](size_t n) { return a.substr(0, n); };
        Book k({cut(300) + n10 + cut(500), cut(200), cut(350), cut(100) + n10 + cut(900) + n10 + cut(30) + n10 + cut(350)});
        k.blocks = {0, 0, 1, 2};
        k.phases = {0, 0, 1, 1};
        k.pieces[6].drop = 1;
        k.stage.rows.erase(k.stage.rows.begin() + 6);
        std::vector<size_t> rows, order = oneplace::fileOrder(k.pieces, k.blocks, k.phases, &k.stage);
        for (const p2::RecordRow& row : k.stage.rows) rows.push_back(row.piece);
        const std::vector<size_t> want{0, 1, 2, 3, 5, 7, 4};
        expect(k.pieces.size() == 8 && order == want && rows == want, "the order of contigs.fasta and of its rows");
        k.phases = {1, 1, 1, 1};
        order = oneplace::fileOrder(k.pieces, k.blocks, k.phases, nullptr);
        expect(order == std::vector<size_t>({1, 0, 2, 3, 5, 7, 4}), "without a layout the first block stands by length too");
    }
    {   // the same end twice, numbers that do not exist
        Book k({a, b, c});
        const oneplace::Applied w = oneplace::apply({join(0, 2, 1, "A"), join(0, 4, 1, "C"), join(0, 99, 1, "C"), join(-1, 2, 1, "C")}, k.rec);
        expect(w.joins == 1 && k.sound(&why), "an end is joined once " + why);
    }
}

std::string file(const std::string& name) {
    const auto d = std::filesystem::temp_directory_path() / ("tesseract-op-" + std::to_string(getpid()));
    std::filesystem::create_directories(d);
    return (d / name).string();
}

void write(const Reads& r, const std::string& name) {
    std::ofstream f1(file(name + "_1.fq")), f2(file(name + "_2.fq"));
    for (size_t i = 0; i < r.pairs.size(); ++i) {
        f1 << "@" << i << "\n" << r.pairs[i].seq[0] << "\n+\n" << r.pairs[i].qual[0] << "\n";
        f2 << "@" << i << "\n" << r.pairs[i].seq[1] << "\n+\n" << r.pairs[i].qual[1] << "\n";
    }
}

// The bases a join wrote are judged by the reads as every other base was.
void reviewed() {
    const std::string g = dna(40000, 50);
    Reads r;
    sequence(r, g, 40, 51);
    write(r, "b");
    const std::vector<certainty::Library> lib{{file("b_1.fq"), file("b_2.fq"), false}};
    const std::string a = g.substr(0, 15000), b = g.substr(15040);
    auto other = [](char c) { return c == 'A' ? 'C' : 'A'; };
    // `turnedFirst`: the first contig stands in the file as its reverse complement
    auto look = [&](std::string middle, bool turnedFirst, std::string& written, std::vector<std::string>& rows, bool& untouched) {
        Book k({turnedFirst ? rc(a) : a, rc(b)});
        k.uncertain.resize(2);                                // one known site far away, one beside the join
        for (int i = 0; i < 2; ++i) { k.uncertain[i].record = 1; k.uncertain[i].action = certainty::Action::Mask; k.uncertain[i].best = 'A'; k.uncertain[i].written = 'C'; }
        k.uncertain[0].position = 100;
        k.uncertain[1].position = b.size() - 51;
        const oneplace::Applied w = oneplace::apply({join(turnedFirst ? 1 : 0, 3, 40, middle)}, k.rec);
        std::vector<certainty::Site> fresh;
        certainty::run(k.scaffolds, lib, 2, 1, fresh);
        oneplace::Review v;
        const std::vector<certainty::Site> before = k.uncertain;
        const std::vector<size_t> refused = oneplace::review(w, k.rec, fresh, 500, 1e-4, v);
        untouched = before.size() == k.uncertain.size();
        written = k.pieces[0].seq;
        certainty::applyMask(written, "x", k.judged, k.uncertain, 0, 0, &rows);
        return refused.size();
    };
    const std::string right = g.substr(15000, 40);
    for (const bool first : {false, true}) {
        const std::string how = first ? " (first contig turned)" : "";
        std::string t, wrong = right, want = g;
        std::vector<std::string> rows;
        bool same = false;
        want[40000 - 101] = 'N';                              // base 100 of the second contig, which stands turned
        expect(look(right, first, t, rows, same) == 0 && (t == want || t == rc(want)), "right text stays, the known N far away too, the one beside the join is judged anew" + how);
        wrong[20] = other(wrong[20]);
        want[15020] = 'N';
        rows.clear();
        expect(look(wrong, first, t, rows, same) == 0 && (t == want || t == rc(want)), "a wrong base in the inserted text becomes N, nothing else changes" + how);
        const size_t at = t == want ? 15020 : 40000 - 1 - 15020;
        bool listed = false;
        for (const std::string& row : rows) listed |= row.find("x\t" + std::to_string(at) + "\tmasked\t") == 0;
        expect(listed, "the table names its place in the joined contig" + how);
        for (int i = 3; i < 40; i += 6) wrong[i] = other(wrong[i]);
        expect(look(wrong, first, t, rows, same) == 1 && same, "a stretch with many wrong bases: the join is refused, the tables stay" + how);
    }
    // a join of the solver for ends: the letters it leaves open itself are no reason to refuse it, letters that the reads contradict are
    const std::vector<certainty::Library>* from = &lib;
    std::vector<std::string> told;
    auto weighed = [&](std::string middle, const std::string& open, oneplace::Road road, std::string& written, bool named = true, bool unknown = false) {
        Book k({a, rc(b)});
        Join j = join(0, 3, 40, middle);
        for (size_t i = 0; i < 40; ++i) if (open[i] == 'N') {
            const size_t at = static_cast<size_t>(j.cut) + i;
            j.junction[at] = 'N';
            if (unknown) { j.plain[at] = 'A'; j.unknown.push_back(at); }
        }
        j.road = road;
        const oneplace::Applied w = oneplace::apply({j}, k.rec);
        std::vector<certainty::Site> fresh;
        certainty::run(k.scaffolds, *from, 2, 1, fresh, nullptr, nullptr, nullptr, named ? &k.uncertain : nullptr, oneplace::agreedLetters());
        oneplace::Review v;
        const size_t refused = oneplace::review(w, k.rec, fresh, 500, 1e-4, v).size();
        written = k.pieces[0].seq;
        std::string why;
        expect(k.sound(&why) && k.judged == k.scaffolds, "the records hold what was written " + why);
        told.clear();
        certainty::applyMask(written, "x", k.judged, k.uncertain, 0, 0, &told);
        return refused;
    };
    // No capital at a letter that was open without a row that says where it comes from.
    const auto sourced = [&](const std::string& open, const std::string& written) {
        const bool plain = written.substr(14000, 900) == g.substr(14000, 900);
        size_t without = 0;
        for (size_t i = 0; i < 40; ++i) if (open[i] == 'N') {
            const size_t at = plain ? 15000 + i : written.size() - 1 - (15000 + i);
            const std::string row = "x\t" + std::to_string(at) + "\t";
            if (written[at] != 'N') without += std::none_of(told.begin(), told.end(), [&](const std::string& r) { return r.find(row + "agreed\t") == 0 || r.find(row + "kept\t") == 0; });
        }
        return without == 0;
    };
    std::string open(40, 'A'), t, want = g, wrong = right;
    for (const size_t i : {5u, 17u, 18u, 30u}) { open[i] = 'N'; want[15000 + i] = 'N'; }
    expect(weighed(right, open, oneplace::Road::Ends, t) == 0 && (t == want || t == rc(want)), "the solver's join with four open letters is written, and they are N");
    expect(weighed(right, open, oneplace::Road::Read, t) == 1, "the same from a read is refused");
    {   // TESSERACT_JOIN_LETTERS: the letters that the join leaves open are asked of the reads that lie over the joined text
        setenv("TESSERACT_JOIN_LETTERS", "1", 1);
        expect(weighed(right, open, oneplace::Road::Ends, t) == 0 && (t == g || t == rc(g)), "asked: all four are what the reads show, and stand");
        std::string guess = right, one = g;
        guess[17] = other(guess[17]);
        one[15017] = 'N';
        expect(weighed(guess, open, oneplace::Road::Ends, t) == 0 && (t == one || t == rc(one)), "asked: a guess that the reads contradict stays N, the others stand");
        // one molecule left over the join, and its machine was unsure of two of the four letters: these two are a guess still
        Reads thin;
        bool have = false;
        for (oneplace::Pair p : r.pairs) {
            bool across = false, all = false;
            for (int m = 0; m < 2; ++m) for (const bool turn : {false, true}) {
                const size_t at = g.find((turn ? rc(p.seq[m]) : p.seq[m]).substr(0, 30)), end = g.find((turn ? rc(p.seq[m]) : p.seq[m]).substr(120, 30));
                const size_t begin = at != std::string::npos ? at : end != std::string::npos ? end - 120 : std::string::npos;
                if (begin == std::string::npos || begin >= 15040 || begin + 150 <= 15000) continue;
                across = true;
                if (begin > 14960 || begin + 150 < 15080 || g.substr(begin, 150) != (turn ? rc(p.seq[m]) : p.seq[m]) || have) continue;
                all = true;
                for (const size_t i : {5u, 30u}) p.qual[m][turn ? 149 - (15000 + i - begin) : 15000 + i - begin] = '#';
            }
            if (across && !all) continue;
            have |= all;
            thin.pairs.push_back(p);
        }
        // TESSERACT_LAYER_AGREED: whatever letter two molecules or more agree on, also where the join had guessed another one or knew none
        expect(weighed(right, open, oneplace::Road::Ends, t, true, true) == 0 && std::count(t.begin(), t.end(), 'N') >= 1, "asked: of the unknown letters only those stand that are an A");
        setenv("TESSERACT_LAYER_AGREED", "1", 1);
        expect(weighed(right, open, oneplace::Road::Ends, t, true, true) == 0 && (t == g || t == rc(g)), "agreed: the unknown letters are those of the reads");
        expect(weighed(guess, open, oneplace::Road::Ends, t) == 0 && (t == g || t == rc(g)), "agreed: a wrong guess gives way to the letter of the reads");
        expect(sourced(open, t), "agreed: each of these letters has its row");
        unsetenv("TESSERACT_LAYER_AGREED");
        write(thin, "t");
        const std::vector<certainty::Library> few{{file("t_1.fq"), file("t_2.fq"), false}};
        from = &few;
        std::string two = g;
        for (const size_t i : {5u, 30u}) two[15000 + i] = 'N';
        expect(have && weighed(right, open, oneplace::Road::Ends, t) == 0 && (t == two || t == rc(two)), "asked: what one read shows badly stays N, what it shows well stands");
        expect(weighed(right, open, oneplace::Road::Ends, t, false) == 0 && (t == g || t == rc(g)), "a guess that is not named to the judge passes for a letter of the assembly");
        setenv("TESSERACT_LAYER_AGREED", "1", 1);
        expect(weighed(right, open, oneplace::Road::Ends, t, true, true) == 0 && (t == want || t == rc(want)), "agreed: one molecule alone does not close a place that no letter was known for");
        expect(weighed(right, open, oneplace::Road::Ends, t) == 0 && (t == two || t == rc(two)), "agreed: a right guess that one molecule shows well stands as before");
        expect(sourced(open, t) && std::count_if(told.begin(), told.end(), [](const std::string& r) { return r.find("\tkept\t") != std::string::npos; }) == 2, "agreed: and the table names it as kept");
        unsetenv("TESSERACT_LAYER_AGREED");
        from = &lib;
        unsetenv("TESSERACT_JOIN_LETTERS");
        const auto site = [](size_t at, certainty::Action action, char best, bool placeholder) {
            certainty::Site y;
            y.record = 0; y.position = at; y.written = 'A'; y.best = best; y.action = action; y.wrong = 0.5; y.placeholder = placeholder;
            return y;
        };
        using certainty::Action;
        const std::vector<certainty::Site> known{site(5, Action::Mask, 'N', false), site(10, Action::Mask, 'N', true), site(11, Action::Mask, 'N', false), site(12, Action::Mask, 'N', false),
                                                 site(13, Action::Mask, 'N', false), site(14, Action::Mask, 'C', false), site(15, Action::Mask, 'C', true),
                                                 site(16, Action::Mask, 'A', true), site(90, Action::Mask, 'N', false)};
        const std::vector<certainty::Site> fresh{site(10, Action::Doubt, 'C', false), site(11, Action::Unseen, 'N', false), site(12, Action::Mixed, 'A', false), site(15, Action::Doubt, 'C', false)};
        const auto after = [&](bool ask, oneplace::Review& v) {
            std::vector<certainty::Site> y = known;
            oneplace::renew({{0, {{8, 80}}}}, fresh, y, v, ask);
            std::string all;
            for (const certainty::Site& s : y) all += std::to_string(s.position) + (s.action == Action::Mask ? "N" : s.action == Action::Mixed ? "both" : "?") + (s.placeholder ? "p " : " ");
            return all;
        };
        oneplace::Review plain, asked;
        expect(after(false, plain) == "5N 10Np 11N 12N 13N 15Np 16Np 90N " && plain.asked == 0, "not asked: what the join left open stays open, also when a judgement before this one has seen it");
        expect(after(true, asked) == "5N 10Np 11N 12both 15Np 90N " && asked.asked == 6 && asked.open == 3,
               "asked: in doubt or without a read N, both letters real or none in doubt a letter; outside the zones nothing changes");
    }
    {   // --meta marks every letter that one molecule alone shows. A join over which one good read lies is no worse for that
        Reads one;
        bool have = false;
        for (const oneplace::Pair& p : r.pairs) {
            bool across = false, all = false;
            for (int m = 0; m < 2; ++m) for (const bool turn : {false, true}) {
                const std::string t = turn ? rc(p.seq[m]) : p.seq[m];
                const size_t at = g.find(t.substr(0, 30)), end = g.find(t.substr(120, 30)), begin = at != std::string::npos ? at : end != std::string::npos ? end - 120 : std::string::npos;
                if (begin == std::string::npos || begin >= 15040 || begin + 150 <= 15000) continue;
                across = true;
                all = !have && begin <= 14960 && begin + 150 >= 15080 && g.substr(begin, 150) == t;
            }
            if (across && !all) continue;
            have |= all;
            one.pairs.push_back(p);
        }
        write(one, "o");
        Reads worse = one;                                    // the same with every sixth letter of that molecule in doubt
        for (oneplace::Pair& p : worse.pairs)
            for (int m = 0; m < 2; ++m) for (const bool turn : {false, true}) {
                const std::string t = turn ? rc(p.seq[m]) : p.seq[m];
                const size_t begin = g.find(t);
                if (begin != std::string::npos && begin <= 14960 && begin + 150 >= 15080)
                    for (size_t i = 15001; i < 15040; i += 6) p.qual[m][turn ? 149 - (i - begin) : i - begin] = '+';
            }
        write(worse, "w");
        const std::vector<certainty::Library> single{{file("o_1.fq"), file("o_2.fq"), false}}, poor{{file("w_1.fq"), file("w_2.fq"), false}};
        for (const char* name : {"TESSERACT_THIN_LETTERS", "TESSERACT_BEST_LETTER"}) setenv(name, "1", 1);
        setenv("TESSERACT_SMALL_LETTERS", "2", 1);
        for (const bool turned : {false, true}) {
            const std::string how = turned ? " (first contig turned)" : "";
            Book k({turned ? rc(a) : a, rc(b)});
            const oneplace::Applied w = oneplace::apply({join(turned ? 1 : 0, 3, 40, right)}, k.rec);
            std::vector<certainty::Site> fresh;
            certainty::run(k.scaffolds, single, 2, 1, fresh);
            oneplace::Review v;
            const size_t refused = oneplace::review(w, k.rec, fresh, 500, 1e-4, v).size();
            size_t small = 0;
            std::string text = k.pieces[0].seq;
            certainty::applyMask(text, "x", k.judged, k.uncertain, 0, 0, nullptr, 2, &small);
            expect(refused == 0, "one read lies over the join: it stands" + how);
            expect(have && small >= 30 && std::count(text.begin(), text.end(), 'N') == 0, "its letters are small in the file" + how);
            const std::vector<std::string> read = oneplace::written(k.rec).texts;
            expect(read.size() == 1 && (read[0] == g || read[0] == rc(g)), "a later step reads all its letters" + how);
            Book q({turned ? rc(a) : a, rc(b)});
            const oneplace::Applied x = oneplace::apply({join(turned ? 1 : 0, 3, 40, right)}, q.rec);
            certainty::run(q.scaffolds, poor, 2, 1, fresh);
            expect(oneplace::review(x, q.rec, fresh, 500, 1e-4, v).empty(), "it stands also where every sixth letter of that read is poor" + how);
            const std::string steps = oneplace::written(q.rec).texts[0], ends = oneplace::written(q.rec, certainty::kForEnds).texts[0];
            expect(std::count(steps.begin(), steps.end(), 'N') >= 6 && (ends == g || ends == rc(g)), "the poor ones are N for other steps, the solver of ends reads them" + how);
            std::string bad = right;
            for (int i = 3; i < 40; i += 6) bad[static_cast<size_t>(i)] = other(bad[static_cast<size_t>(i)]);
            Book z({turned ? rc(a) : a, rc(b)});
            const oneplace::Applied y = oneplace::apply({join(turned ? 1 : 0, 3, 40, bad)}, z.rec);
            certainty::run(z.scaffolds, single, 2, 1, fresh);
            expect(oneplace::review(y, z.rec, fresh, 500, 1e-4, v).size() == 1, "a text that this one read contradicts is refused as before" + how);
        }
        for (const char* name : {"TESSERACT_THIN_LETTERS", "TESSERACT_BEST_LETTER", "TESSERACT_SMALL_LETTERS"}) unsetenv(name);
    }
    for (int i = 3; i < 40; i += 6) wrong[static_cast<size_t>(i)] = other(wrong[static_cast<size_t>(i)]);
    expect(weighed(wrong, std::string(40, 'A'), oneplace::Road::Ends, t) == 1, "the solver's join with a text that the reads contradict is refused");

    // the whole stage: with the judgement and without, right joins are the same; without it nothing is listed
    const auto all = [&](const char* judge) {
        setenv("TESSERACT_BASE_CERTAINTY", judge, 1);
        Book k({a, rc(b)});
        oneplace::run(k.rec, lib, 3, 1);
        unsetenv("TESSERACT_BASE_CERTAINTY");
        return k;
    };
    const Book on = all("1"), off = all("0");
    std::string why;
    expect(on.scaffolds.size() == 1 && on.scaffolds == off.scaffolds && inside(on.scaffolds[0], g) && on.sound(&why), "the stage with and without base certainty: the genome " + why);
    expect(off.uncertain.empty(), "without base certainty nothing is judged");
}

void stage() {
    const std::string g = dna(40000, 40);
    Reads r;
    sequence(r, g, 40, 41);
    write(r, "a");
    const std::vector<std::string> contigs{g.substr(0, 15000), g.substr(15040, 12000), g.substr(27010, 12990)};
    const std::vector<certainty::Library> lib{{file("a_1.fq"), file("a_2.fq"), false}};
    const std::vector<certainty::Library> none, missing{{file("none_1.fq"), file("none_2.fq"), false}}, single{{file("a_1.fq"), "", false}};
    auto with = [&](const std::vector<certainty::Library>& l, int threads, int mode) { Book k(contigs); oneplace::run(k.rec, l, threads, mode); return k; };
    const Book one = with(lib, 1, 1), five = with(lib, 5, 1), log = with(lib, 5, 2);
    std::string why;
    expect(one.scaffolds.size() == 1 && inside(one.scaffolds[0], g) && one.sound(&why), "from read files: the genome " + why);
    expect(one.scaffolds == five.scaffolds, "1 and 5 threads write the same");
    expect(log.scaffolds == contigs, "log only: nothing is changed");
    expect(with(missing, 2, 1).scaffolds == contigs, "files that do not exist: nothing is changed");
    expect(with(single, 2, 1).scaffolds == contigs && with(none, 2, 1).scaffolds == contigs, "single reads, no library: nothing is changed");
    {   // held in memory or read from the files: the same pairs in the same order, letters of every kind
        Reads odd = r;
        std::mt19937 rng(5);
        for (oneplace::Pair& p : odd.pairs) for (int m = 0; m < 2; ++m) {
            const size_t n = 1 + rng() % p.seq[m].size();
            p.seq[m].resize(n);
            p.qual[m].resize(n);
            if (rng() % 9 == 0) p.seq[m][rng() % n] = "NnacgtRY"[rng() % 8];
            if (rng() % 9 == 0) p.qual[m][rng() % n] = static_cast<char>(33 + rng() % 60);
        }
        write(odd, "o");
        const std::vector<certainty::Library> files{{file("o_1.fq"), file("o_2.fq"), false}, lib[0]};
        std::vector<certainty::Library> kept = files;
        certainty::hold(kept);
        const oneplace::PairSource slow = oneplace::readPairs(files), fast = oneplace::readPairs(kept);
        size_t pairs = 0, differ = 0;
        for (oneplace::Pair p, q; slow(p); ++pairs) differ += !fast(q) || p.seq[0] != q.seq[0] || p.seq[1] != q.seq[1] || p.qual[0] != q.qual[0] || p.qual[1] != q.qual[1];
        oneplace::Pair more;
        expect(kept[0].held && kept[1].held && pairs == 2 * r.pairs.size() && pairs > 3 * certainty::HeldPairs::kBlock && differ == 0 && !fast(more),
               "held reads and read files give the same pairs");
        const oneplace::PairSource left = oneplace::readPairs(kept);        // left in the middle
        expect(left(more) && more.seq[0].size() == odd.pairs[0].seq[0].size(), "a source that is left early ends");
        expect(with(kept, 5, 1).scaffolds == with(files, 1, 1).scaffolds, "the stage on held reads writes the same");
    }
    Book empty({});
    oneplace::run(empty.rec, lib, 2, 1);
    expect(empty.scaffolds.empty(), "no contigs: no crash");
    std::filesystem::remove_all(std::filesystem::path(file("x")).parent_path());
}

// TESSERACT_LEAN looks at the hits of short words as bits before it weighs them (head_letters.h). Genomes of few different letters, so that a word
// stands at many contig starts by chance, relatives, contigs shorter than a read, letters that are unknown or small, reads of any quality.
void sifted() {
    std::mt19937 rng(77);
    const auto one = [&](const char* of) { return of[rng() % 10]; };
    std::vector<std::string> genomes;
    for (int i = 0; i < 4; ++i) {
        std::string g;
        while (g.size() < 40000) g += one(i % 2 ? "AAAATTTTCG" : "ACGTACGTAC");
        genomes.push_back(g);
        for (char& c : g) if (rng() % 12 == 0) c = one("ACGTACGTAC");
        genomes.push_back(g);
    }
    Reads r;
    std::vector<std::string> contigs{dna(30000, 78)};         // long enough to teach the usual depth
    sequence(r, contigs[0], 20, 79);
    for (size_t i = 0; i < genomes.size(); ++i) {
        const std::string& g = genomes[i];
        sequence(r, g, i % 2 ? 6 : 20, static_cast<unsigned>(900 + i));
        for (size_t at = 0; at + 1000 < g.size();) {
            const size_t len = rng() % 5 ? 200 + rng() % 700 : 40 + rng() % 120;
            std::string c = g.substr(at, len);
            if (rng() % 4 == 0) c[rng() % c.size()] = 'N';
            if (rng() % 4 == 0) { char& x = c[rng() % c.size()]; if (x != 'N') x = static_cast<char>(x - 'A' + 'a'); }
            contigs.push_back(rng() % 2 ? c : rc(c));
            at += len + 60 - rng() % 120;
        }
    }
    for (oneplace::Pair& p : r.pairs) for (int k = 0; k < 2; ++k) {
        if (rng() % 3 == 0) for (size_t b = 100 + rng() % 40; b < p.qual[k].size(); ++b) { p.qual[k][b] = "#+0:"[rng() % 4]; if (p.qual[k][b] == '#') p.seq[k][b] = "ACGTN"[rng() % 5]; }
        if (rng() % 50 == 0) { p.seq[k] += p.seq[k] + p.seq[k]; p.qual[k] += p.qual[k] + p.qual[k]; }        // longer than what is stored of a contig
    }
    const auto run = [&](const char* on, int threads) {
        ::setenv("TESSERACT_LEAN", on, 1);
        oneplace::Answer a = oneplace::solve(contigs, {}, oneplace::Graph(), r.source(), threads);
        ::unsetenv("TESSERACT_LEAN");
        return a;
    };
    const oneplace::Answer plain = run("0", 2), lean = run("1", 2);
    bool equal = plain.joins.size() == lean.joins.size() && plain.rates.falseRead == lean.rates.falseRead && plain.rates.falsePair == lean.rates.falsePair;
    size_t made = 0, overlaps = 0;
    for (size_t i = 0; equal && i < plain.joins.size(); ++i) {
        const Join &a = plain.joins[i], &b = lean.joins[i];
        equal = a.x == b.x && a.y == b.y && a.gap == b.gap && a.road == b.road && a.junction == b.junction && a.plain == b.plain && a.reads == b.reads && a.pairs == b.pairs &&
                a.odds == b.odds && a.lengthOdds == b.lengthOdds && a.shown == b.shown && a.open == b.open && a.link == b.link && a.distance == b.distance;
        made += a.made();
        overlaps += a.road == oneplace::Road::Overlap;
    }
    expect(equal && made > 20 && overlaps > 100 && plain.joins.size() > 1000,
           std::to_string(contigs.size()) + " short contigs, bits before letters: the same " + std::to_string(plain.joins.size()) + " pairs of ends (" + std::to_string(lean.joins.size()) + "), " +
               std::to_string(made) + " joins, " + std::to_string(overlaps) + " by shared letters" + (plain.idle.empty() ? "" : ", idle: " + plain.idle + " " + std::to_string(plain.rates.proper) + " of " + std::to_string(plain.rates.molecules)));

    // the count itself against the plain one
    size_t wrong = 0;
    for (int i = 0; i < 3000; ++i) {
        const std::string a = genomes[i % 8].substr(rng() % 39000, 1 + rng() % 300), b = genomes[(i / 8) % 8].substr(rng() % 39000, 1 + rng() % 300);
        std::vector<uint64_t> x(LetterBits::size(a.size()), 0), y(LetterBits::size(b.size()), 0);
        LetterBits::fill(a, a.size(), x.data(), [](size_t k) { return k % 5 != 0; });
        LetterBits::fill(b, b.size(), y.data(), [](size_t) { return true; });
        const size_t from = rng() % a.size(), at = rng() % b.size(), n = 1 + rng() % std::min(a.size() - from, b.size() - at);
        int differ = 0;
        for (size_t k = 0; k < n; ++k) differ += (from + k) % 5 != 0 && a[from + k] != b[at + k];
        wrong += LetterBits::differ(x.data(), static_cast<int>(from), y.data(), static_cast<int>(at), static_cast<int>(n), 1000) != differ;
        const int most = static_cast<int>(rng() % 60);
        wrong += (LetterBits::differ(x.data(), static_cast<int>(from), y.data(), static_cast<int>(at), static_cast<int>(n), most) > most) != (differ > most);
    }
    expect(wrong == 0, "differences counted 64 letters at once are those counted one by one");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    expect(oneplace::mode() == 0, "off without the switch");
    question();
    strange();
    sifted();
    records();
    reviewed();
    stage();
    return finish("test_one_place");
}
