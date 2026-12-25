// OP (TESSERACT_ONE_PLACE, src/one_place.{h,cpp}): the last joining step, on the finished contigs.
//
//   1. the question alone, on small invented genomes: a hole that reads cross, a tandem copy too many, two rivals,
//      a repeat longer than the fragments, a circle, reads on one side only, strange input;
//   2. the records after a join: scaffolds, gaps, tags, order, N, walks, the tables of the record stage;
//   3. the whole stage on read files: 1 and 5 threads, log only, files that do not exist;
//   4. the bases a join wrote, judged once more: a wrong one is N, a right one stays, a wrong stretch is not written.
// Whatever is joined must stand in the genome base by base; everything else must stay open.
#include "test_v3_resolve_util.h"
#include "test_env.h"
#include "one_place.h"

#include <algorithm>
#include <set>

using namespace v3r;
using namespace ts;
using oneplace::Join;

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
    std::normal_distribution<double> length(330, 40);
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

// One scaffold per contig, as the assembler would hold them.
struct Book {
    std::vector<EmitPiece> pieces;
    std::vector<std::string> scaffolds, tags, judged;
    std::vector<double> covs;
    std::vector<GfaPath> paths;
    std::vector<size_t> blocks;
    std::vector<int> phases;
    std::vector<certainty::Site> uncertain;
    p2::RecordStageResult stage;
    oneplace::Records rec;
    explicit Book(std::vector<std::string> s) : scaffolds(std::move(s)) {
        tags.assign(scaffolds.size(), "_chr");
        covs.assign(scaffolds.size(), 30);
        paths.resize(scaffolds.size());
        blocks.assign(scaffolds.size(), 0);
        phases.assign(scaffolds.size(), 1);
        judged = scaffolds;
        pieces = splitAtGaps(scaffolds, tags, covs);
        for (size_t i = 0; i < pieces.size(); ++i) { p2::RecordRow r; r.piece = i; r.lenBefore = r.lenAfter = pieces[i].seq.size(); stage.rows.push_back(r); }
        rec.pieces = &pieces; rec.scaffolds = &scaffolds; rec.tags = &tags; rec.covs = &covs; rec.paths = &paths;
        rec.blocks = &blocks; rec.phases = &phases; rec.recordStage = &stage; rec.uncertain = &uncertain; rec.judged = &judged;
    }
    std::vector<std::string> texts() const { std::vector<std::string> t; for (const EmitPiece& p : pieces) if (!p.drop) t.push_back(p.seq); return t; }
    // Every table must speak of the same bases.
    bool sound(std::string* why = nullptr) const {
        auto no = [&](const std::string& w) { if (why) *why = w; return false; };
        const size_t n = scaffolds.size();
        if (tags.size() != n || covs.size() != n || paths.size() != n || blocks.size() != n || phases.size() != n || judged.size() != n) return no("sizes");
        size_t last = 0, end = 0, ordinal = 0, written = 0;
        for (size_t i = 0; i < pieces.size(); ++i) {
            const EmitPiece& p = pieces[i];
            if (p.scaffold >= n || p.scaffold < last || (i == 0 && p.scaffold != 0) || p.scaffold > last + 1) return no("order of pieces");
            if (p.scaffold != last) { if (end != scaffolds[last].size()) return no("end of scaffold"); end = 0; ordinal = 0; }
            last = p.scaffold;
            if (p.ordinal != ordinal++) return no("ordinal");
            const std::string whole = p.cutFrontSeq + p.seq + p.cutBackSeq;
            if (p.objBegin < end || p.objEnd != p.objBegin + whole.size() || p.objEnd > scaffolds[last].size()) return no("interval");
            if (scaffolds[last].compare(p.objBegin, whole.size(), whole) != 0) return no("bases of a piece");
            for (size_t b = end; b < p.objBegin; ++b) if (scaffolds[last][b] != 'N') return no("gap");
            end = p.objEnd;
            if (p.tag != tags[last]) return no("tag");
            written += !p.drop;
        }
        if (last + 1 != n || end != scaffolds[last].size()) return no("last scaffold");
        if (stage.rows.size() != written) return no("rows");
        for (const p2::RecordRow& r : stage.rows) if (r.piece >= pieces.size() || pieces[r.piece].drop || r.lenAfter != pieces[r.piece].seq.size()) return no("row");
        for (size_t s = 0; s + 1 < n; ++s) if (blocks[s] > blocks[s + 1]) return no("order of blocks");
        return true;
    }
};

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
    Book empty({});
    oneplace::run(empty.rec, lib, 2, 1);
    expect(empty.scaffolds.empty(), "no contigs: no crash");
    std::filesystem::remove_all(std::filesystem::path(file("x")).parent_path());
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    expect(oneplace::mode() == 0, "off without the switch");
    question();
    strange();
    records();
    reviewed();
    stage();
    return finish("test_one_place");
}
