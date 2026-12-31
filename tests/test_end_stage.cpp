// The solver for contig ends as a stage (TESSERACT_END_SOLVER, src/end_stage.{h,cpp}).
//
//   1. its statements as joins of one_place: overlaps, texts with N, bases in doubt, links; written into the records base by base;
//   2. the plan of both steps: the same claim, one that reaches past a chain, contradictions, contigs too short for two joins;
//   3. the whole stage on read files: chains through repeats, N, copies, a circle that is not joined, a link, log only, threads;
//      what is joined must stand in the genome, and no base may be lost.
#include "end_samples.h"
#include "end_stage.h"
#include "reads_place.h"
#include "record_book.h"
#include "test_env.h"
#include "util.h"

#include <filesystem>
#include <fstream>
#include <unistd.h>

using namespace samples;
using book::Book;
using ts::oneplace::Join;
using ts::oneplace::Road;
using v3r::expect;
namespace endstage = ts::endstage;
namespace oneplace = ts::oneplace;
namespace certainty = ts::certainty;

namespace {

string dna(int n, unsigned seed) { std::mt19937 r(seed); return random(r, n); }
Decision join(int a, int b, int trimA, int trimB, const string& text = "", const string& guess = "", double p = 0.999) {
    Decision d;
    d.kind = Decision::Join;
    d.a = a; d.b = b; d.trimA = trimA; d.trimB = trimB; d.text = text; d.guess = guess; d.p = p;
    return d;
}
Decision link(int a, int b, double length, double spread) { Decision d; d.kind = Decision::Link; d.a = a; d.b = b; d.length = length; d.spread = spread; d.p = 0.99; return d; }
Answer answer(const vector<Decision>& d) { Answer a; a.d = d; return a; }

// ---- 1 --------------------------------------------------------------------------------------------------------------------------------
void asJoins() {
    const string a = dna(500, 1), o = dna(40, 2), b = dna(600, 3), c = dna(300, 4);
    const vector<string> contigs{a + o, o + b, rc(c)};
    string why;
    auto written = [&](const vector<Decision>& d, const vector<string>& texts, const vector<string>& masked, string* n = nullptr) {
        Book k(texts);
        for (size_t i = 0; i < texts.size(); ++i)
            for (size_t p = 0; p < texts[i].size(); ++p)
                if (masked[i][p] == 'N') { certainty::Site y; y.record = i; y.position = p; y.written = texts[i][p]; y.best = 'A'; y.action = certainty::Action::Mask; k.uncertain.push_back(y); }
        const oneplace::Applied w = oneplace::apply(endstage::asJoins(answer(d), texts, masked), k.rec);
        expect(k.sound(&why), "all tables speak of the same bases " + why);
        for (const auto& t : w.spots) expect(t.at + t.length <= k.pieces[t.piece].seq.size(), "the place of a join lies in its contig");
        if (n) { *n = k.pieces[0].seq; certainty::applyMask(*n, "", k.judged, k.uncertain, 0, 0, nullptr); }
        return k.pieces[0].seq;
    };
    auto either = [](const string& x, const string& y) { return x == y || x == rc(y); };
    // ends: 2 * contig is the left one, + 1 the right one
    const string both = a + o + b;
    {   // a letter of the text that nobody knows: an A holds its place in the record, and no file ever shows that one, however small letters are written
        for (const bool asked : {false, true}) for (const certainty::Action look : {certainty::Action::Unseen, certainty::Action::Doubt, certainty::Action::Mask, certainty::Action::Mixed}) {
            Book k(contigs);
            const oneplace::Applied w = oneplace::apply(endstage::asJoins(answer({join(1, 2, 7, 45, "GNT")}), contigs, contigs), k.rec);
            const string right = a + o.substr(0, 33) + "GAT" + b.substr(5);
            const bool turned = k.pieces[0].seq != right;
            expect(w.joins == 1 && either(k.pieces[0].seq, right) && k.uncertain.size() == 1 && k.uncertain[0].placeholder && k.uncertain[0].position == (turned ? right.size() - 535 : 534), "the record holds a letter there, and its site says that it is none");
            certainty::Site y = k.uncertain[0];
            y.placeholder = false; y.action = look; y.best = 'N'; y.wrong = 0;      // the judge once more, without a read that calls a letter
            if (look != certainty::Action::Unseen) { y.best = y.written; y.wrong = 0.02; y.fragments = 2; y.chance = {{0.4f, 0.2f, 0.2f, 0.2f}}; }      // reads that call others, or none well
            oneplace::Review v;
            oneplace::renew({{0, {{0, right.size()}}}}, {y}, k.uncertain, v, asked);
            string want = right;
            want[534] = 'N';
            for (const int small : {0, 1, 2}) {
                string t = k.pieces[0].seq;
                vector<string> rows;
                certainty::applyMask(t, "c", k.judged, k.uncertain, 0, 0, &rows, small);
                expect(either(t, want) && rows.size() == 1 && rows[0].find("\tmasked\tN\t") != string::npos, "no read shows it: N, and its row says N" + (rows.empty() ? string() : ": " + rows[0]));
            }
        }
    }
    expect(either(written({join(1, 2, 0, 40)}, contigs, contigs), both) && either(written({join(1, 2, 40, 0)}, contigs, contigs), both), "an overlap is written once, from either side");
    expect(either(written({join(2, 1, 0, 40)}, contigs, contigs), both), "seen from the other contig");
    expect(either(written({join(1, 2, 0, 40), join(3, 5, 0, 0, "ACGTT")}, contigs, contigs), both + "ACGTT" + c), "a text between two contigs, the second one turned");
    string n;
    expect(either(written({join(1, 2, 7, 45, "ANT", "AGT")}, contigs, contigs, &n), a + o.substr(0, 33) + "AGT" + b.substr(5)) && either(n, a + o.substr(0, 33) + "ANT" + b.substr(5)),
           "different cuts, an uncertain letter: the better guess in the record, N in the file");
    vector<string> masked = contigs;
    masked[0][505] = 'N';
    masked[1][5] = masked[1][9] = 'N';
    masked[0][100] = 'N';
    vector<string> wrong = contigs;
    wrong[0][505] = wrong[0][505] == 'A' ? 'C' : 'A';        // the letter in doubt is wrong in A; B has it in doubt as well
    masked[1][5] = wrong[1][5];
    string want = both;
    want[100] = 'N';
    expect(either(written({join(1, 2, 0, 40)}, wrong, masked, &n), both) && either(n, want), "in the overlap the letter comes from the contig that is sure of it");
    masked[1][5] = 'N';
    want[505] = 'N';
    written({join(1, 2, 0, 40)}, contigs, masked, &n);
    expect(either(n, want), "neither is sure: N");
    const vector<Join> l = endstage::asJoins(answer({link(1, 3, 61.6, 20)}), contigs, contigs);
    expect(l.size() == 1 && !l[0].made() && l[0].link && l[0].distance == 62 && l[0].x == 0 && l[0].y == 3, "a link has a distance and no text");
    Book k(contigs);
    oneplace::apply(l, k.rec);
    expect(k.pieces.size() == 3 && k.scaffolds.size() == 2 && k.sound(&why) && either(k.scaffolds[0], a + o + string(62, 'N') + rc(o + b)), "a link is N between two contigs of a scaffold " + why);
}

// ---- 2 --------------------------------------------------------------------------------------------------------------------------------
Join claim(int x, int y, int gap, const string& text) {
    Join j;
    j.x = x; j.y = y; j.gap = gap; j.junction = j.plain = text; j.odds = 1e6; j.reads = 5; j.pairs = 9;
    return j;
}
Join only(int x, int y, int gap, bool link) { Join j = claim(x, y, gap, string(static_cast<size_t>(std::abs(gap)), 'A')); j.open = "not settled"; j.link = link; j.distance = gap; return j; }

void settle() {
    constexpr int O = 40;
    // genome A R B C, neighbours overlap by 40; S has nothing to do with it
    const string g = dna(9000, 7);
    const string A = g.substr(0, 3000), R = g.substr(2960, 200), B = g.substr(3120, 2000), C = g.substr(5080, 2000), S = dna(2000, 8);
    const vector<string> t{A, R, B, C, S};
    const int a = 0, r = 2, b = 4, c = 6, s = 8;              // oriented: forwards
    auto plan = [&](const vector<Decision>& d, vector<Join> place, vector<Join>* left = nullptr) {
        vector<Join> ends = endstage::asJoins(answer(d), t, t);
        const endstage::Settled v = endstage::settle(ends, place, t, O, 500);
        if (left) *left = place;
        Book k(t);
        vector<Join> all = ends;
        all.insert(all.end(), place.begin(), place.end());
        oneplace::apply(all, k.rec);
        string why;
        expect(k.sound(&why), "the records are sound " + why);
        for (const string& x : k.texts()) expect(g.find(x) != string::npos || g.find(rc(x)) != string::npos || x == S || x == rc(S), "every contig stands in the genome");
        return std::make_pair(v, k);
    };
    auto longest = [](const Book& k) { size_t m = 0; for (const string& x : k.texts()) m = std::max(m, x.size()); return m; };
    const Decision AR = join(a + 1, r, 0, O), RB = join(r + 1, b, 0, O), BC = join(b + 1, c, 0, O);
    vector<Join> left;
    {
        const auto v = plan({AR}, {claim(b, c, -O, g.substr(5080, O))});
        expect(v.first.same + v.first.beyond + v.first.against == 0 && v.second.pieces.size() == 3, "claims at different ends: both are written");
    }
    {
        const auto v = plan({BC}, {claim(b, c, -O, g.substr(5080, O))}, &left);
        expect(v.first.same == 1 && !left[0].made() && v.second.pieces.size() == 4, "both say the same: written once");
        const auto w = plan({AR, RB}, {claim(b + 1, a + 1, 120, rc(g.substr(3000, 120)))}, &left);
        expect(w.first.same == 1 && w.first.against == 0 && longest(w.second) == 5120, "the claim that skips R is the chain through R, seen from the other side");
    }
    {
        const auto v = plan({BC}, {claim(b, c, -O + 6, g.substr(5080, O - 6))}, &left);
        expect(v.first.against > 0 && !left[0].made() && v.second.pieces.size() == 5, "the same neighbour at another distance: nothing is written");
        const auto w = plan({AR, BC}, {claim(b, s, 3, "ACG")});
        expect(w.first.against > 0 && w.second.pieces.size() == 4 && longest(w.second) == 3160, "another neighbour: that place stays open, the rest is written");
        const auto x = plan({BC}, {claim(s, c, 3, "ACG")});
        expect(x.first.against > 0 && x.second.pieces.size() == 5, "the same, seen from the partner");
        const auto y = plan({BC}, {only(b, s, 20, true)}), z = plan({BC}, {only(b, s, 20, false)});
        expect(y.first.against > 0 && y.second.pieces.size() == 5 && y.second.scaffolds.size() == 5, "a link of one_place contradicts as well");
        expect(z.first.against > 0 && z.second.pieces.size() == 5, "and so does a neighbour without a text");
        const auto u = plan({AR, RB}, {claim(a, s, 700, dna(700, 9))});
        expect(u.first.against > 0 && u.second.pieces.size() == 5, "the chain passes the place where the claim puts another contig: all of it stays open");
        const auto q = plan({BC}, {claim(b, c ^ 1, 3, "ACG")});
        expect(q.first.against > 0 && q.second.pieces.size() == 5, "the other end of the same contig");
    }
    {   // TESSERACT_BARE_OVERLAP_OPEN: shared letters alone claim nothing against the solver, whatever their odds
        auto bare = [&](int x, int y, int gap) { Join j = only(x, y, gap, false); j.open = "a bare overlap"; j.bare = true; return j; };
        const auto v = plan({BC}, {bare(b, s, -20)}, &left);
        expect(v.first.against == 0 && !left[0].made() && !left[0].link && v.second.pieces.size() == 4 && longest(v.second) == 3960, "a bare overlap with another neighbour: the join of the solver is written");
        const auto w = plan({link(b + 1, c, -20, 30)}, {bare(b, c, -O)}, &left);
        expect(w.first.against == 0 && !left[0].made() && w.second.pieces.size() == 5 && w.second.scaffolds.size() == 4, "the same two ends: the link of the solver stays a link");
    }
    {
        const auto v = plan({AR}, {claim(a, b, 120, g.substr(3000, 120))}, &left);
        expect(v.first.beyond == 1 && v.first.against == 0 && longest(v.second) == 5120 && v.second.pieces.size() == 3, "a claim past the end of the chain goes on from there");
        expect(left[0].made() && left[0].x == r && left[0].y == b && left[0].gap == -O, "it now ties R and B by their overlap");
        const auto w = plan({RB}, {claim(b ^ 1, a ^ 1, 120, rc(g.substr(3000, 120)))});
        expect(w.first.beyond == 1 && longest(w.second) == 5120 && w.second.pieces.size() == 3, "the same from the other side");
        const auto x = plan({AR, BC}, {claim(a, c, 2080, g.substr(3000, 2080))});
        expect(x.first.beyond == 1 && longest(x.second) == 7080 && x.second.pieces.size() == 2, "chains on both sides, B and R inside the text");
        {   // letters that its text leaves open: between two contigs they stay open, where the contigs overlap those have them
            Join j = claim(a, c, 2080, g.substr(3000, 2080));
            for (const size_t i : {130u, 135u, 1990u, 2000u}) j.junction[i] = 'N';
            for (const size_t i : {130u, 1990u}) { j.plain[i] = 'A'; j.unknown.push_back(i); }
            expect(longest(plan({AR, BC}, {j}).second) == 7080, "where R and B overlap, their letters");
            const string shorter = B.substr(0, 1900);
            Join l = claim(a, c, 2080, j.plain);
            l.junction = j.junction;
            l.unknown = j.unknown;
            vector<Join> ends = endstage::asJoins(answer({AR, RB}), {A, R, shorter, C, S}, {A, R, shorter, C, S}), place{l};
            endstage::settle(ends, place, {A, R, shorter, C, S}, O, 500);
            expect(place[0].made() && place[0].x == b && place[0].y == c && place[0].gap == 60 && place[0].unknown.empty() && place[0].junction == g.substr(5020, 60), "behind the last open letter nothing is open");
            l.junction[2050] = l.junction[2060] = 'N';
            l.plain[2050] = 'A';
            l.unknown.push_back(2050);
            place = {l};
            ends = endstage::asJoins(answer({AR, RB}), {A, R, shorter, C, S}, {A, R, shorter, C, S});
            endstage::settle(ends, place, {A, R, shorter, C, S}, O, 500);
            string shown = g.substr(5020, 60), held = shown;
            shown[30] = shown[40] = 'N';
            held[30] = 'A';
            expect(place[0].made() && place[0].x == b && place[0].junction == shown && place[0].plain == held && place[0].unknown == vector<size_t>{30}, "behind the end of the chain: what was open stays open, and what nobody knew is known by nobody");
        }
        const auto y = plan({AR}, {claim(a, b, 120, dna(120, 10))}, &left);
        expect(y.first.against > 0 && !left[0].made() && y.second.pieces.size() == 5, "its text does not show R: a contradiction");
        const auto z = plan({AR}, {only(a, b, 150, true)}, &left);
        expect(z.first.beyond == 1 && left[0].link && left[0].x == r && left[0].distance == -10 && z.second.pieces.size() == 4 && z.second.scaffolds.size() == 3, "a link past the chain starts at its end");
        const auto u = plan({AR}, {only(a, b, 150, false)});
        expect(u.first.against == 0 && u.second.pieces.size() == 4, "a neighbour without a text, further on, changes nothing");
    }
    {
        const auto v = plan({link(b + 1, c, -20, 30)}, {claim(b, c, -O, g.substr(5080, O))}, &left);
        expect(v.first.same == 1 && left[0].made() && v.second.pieces.size() == 4, "the solver has the distance, one_place the text: the text is written");
        const auto w = plan({link(a + 1, r, -20, 30)}, {claim(a, b, 120, g.substr(3000, 120))}, &left);
        expect(w.first.beyond == 1 && left[0].x == a && longest(w.second) == 5120 && w.second.pieces.size() == 4, "a link inside the text gives way to it");
        for (const int far : {454, -500}) {
            const auto u = plan({link(b + 1, c, far, 5)}, {claim(b, c, -O, g.substr(5080, O))}, &left);
            expect(u.first.same == 1 && u.first.against == 0 && left[0].made() && u.second.pieces.size() == 4 && u.second.scaffolds.size() == 4, "a link to the same end, its distance far off: the text is written, the link is not");
            const auto n = plan({link(b + 1, c, far, 5)}, {claim(c ^ 1, b ^ 1, -O, rc(g.substr(5080, O)))}, &left);
            expect(n.first.same == 1 && left[0].made() && n.second.pieces.size() == 4, "the same, claimed from the partner's side");
            const auto m = plan({link(b + 1, c, far, 5)}, {only(b, c, -O, true)}, &left);
            expect(m.first.against > 0 && m.second.pieces.size() == 5 && m.second.scaffolds.size() == 5, "two links at different distances still contradict each other");
        }
        const auto x = plan({link(b + 1, s, 40, 30)}, {claim(b, c, -O, g.substr(5080, O))});
        expect(x.first.against > 0 && x.second.pieces.size() == 5 && x.second.scaffolds.size() == 5, "a link elsewhere contradicts");
    }
    {   // R is 200 long: 40 are cut at one end, 170 at the other
        const vector<Decision> d{AR, join(r + 1, b, 170, 0, g.substr(2990, 130), "", 0.991)};
        const auto v = plan(d, {});
        expect(v.first.narrow == 1 && longest(v.second) == 3160 && v.second.pieces.size() == 4, "a contig too short for both of its joins keeps the surer one");
    }
    expect(plan({}, {}).second.pieces.size() == 5, "nothing said, nothing written");
}

// ---- 3 --------------------------------------------------------------------------------------------------------------------------------
string file(const string& name) {
    const auto d = std::filesystem::temp_directory_path() / ("tesseract-es-" + std::to_string(getpid()));
    std::filesystem::create_directories(d);
    return (d / name).string();
}
struct Kit {                                                  // a sample on disk, with the engine's own graph
    Raw raw;
    ts::UnitigGraph graph;
    vector<certainty::Library> files;
    Kit(const Raw& r, const string& name) : raw(r) {
        graph.setK(r.graph.overlap + 1);
        graph.nodes.resize(r.graph.seq.size());
        for (size_t i = 0; i < graph.nodes.size(); ++i) {
            graph.nodes[i].seq = r.graph.seq[i];
            graph.nodes[i].coverage = r.graph.depth[i];
            for (int o = 0; o < 2; ++o)
                for (const int to : r.graph.out[2 * i + o]) graph.nodes[i].ends[o ? 0 : 1].push_back({static_cast<uint32_t>(to >> 1), static_cast<uint8_t>(to & 1)});
        }
        files = {{file(name + "_1.fq"), file(name + "_2.fq"), false}};
        std::ofstream f[2] = {std::ofstream(files[0].r1), std::ofstream(files[0].r2)};
        const auto pairs = r.sequence();
        for (size_t i = 0; i < pairs->size(); ++i) for (int m = 0; m < 2; ++m) f[m] << "@" << i << "\n" << (*pairs)[i].seq[m] << "\n+\n" << (*pairs)[i].qual[m] << "\n";
    }
    Book run(int threads, int mode, int onePlace, oneplace::Applied* done = nullptr) {
        Book k(raw.contigs);
        for (size_t i = 0; i < raw.closed.size(); ++i) if (raw.closed[i]) k.tags[i] = k.pieces[i].tag = "_plas_circular";
        k.rec.graph = &graph;
        const oneplace::Applied a = endstage::run(k.rec, files, threads, mode, onePlace);
        if (done) *done = a;
        return k;
    }
    bool inside(const string& s) const {
        for (const string& g : raw.genomes) { if ((g + g).find(s) != string::npos || (g + g).find(rc(s)) != string::npos) return true; }
        return false;
    }
    // Every contig stands in a molecule, and every base of the contigs before is still there.
    void judge(const Book& k, const string& what) const {
        string why;
        expect(k.sound(&why), what + ": the tables agree " + why);
        size_t strange = 0, lost = 0;
        for (const string& t : k.texts()) strange += !inside(t);
        for (const string& c : raw.contigs)
            for (size_t at = 0; at + 100 <= c.size(); at += 50) {
                bool found = false;
                const string w = c.substr(at, 100), v = rc(w);
                for (const string& t : k.texts()) found = found || t.find(w) != string::npos || t.find(v) != string::npos;
                lost += !found;
            }
        expect(strange == 0, what + ": every contig stands in a molecule");
        expect(lost == 0, what + ": no sequence is lost");
    }
};
Sample chain() {                                              // left A R B gap C R D right, R two copies; E alone; a small circle P
    Sample k;
    k.length = {{"left", 400}, {"A", 5000}, {"R", 200}, {"B", 4000}, {"gap", 700}, {"C", 4500}, {"D", 3000}, {"right", 400}};
    k.hidden = {"left", "gap", "right"};
    k.molecules = {{{"left", "A", "R", "B", "gap", "C", "R", "D", "right"}, 60}};
    k.contigs = {{"A"}, {"R"}, {"B"}, {"C"}, {"D"}};
    return k;
}
size_t longest(const Book& k, size_t least = 0) { size_t n = 0; for (const string& t : k.texts()) if (t.size() != 60000 && t.size() > least) n = std::max(n, t.size()); return n; }

void stage() {
    ::setenv("TESSERACT_BASE_CERTAINTY", "1", 1);
    ::setenv("TESSERACT_COPY_BASES", "1", 1);
    Raw r = raw(chain(), 21);
    Kit kit(r, "chain");
    oneplace::Applied done;
    const Book one = kit.run(1, 1, 1, &done), five = kit.run(5, 1, 1), alone = kit.run(3, 1, 0), logged = kit.run(3, 2, 0);
    kit.judge(one, "both steps");
    kit.judge(alone, "the solver alone");
    expect(done.joins >= 2 && longest(one) >= 7000, "one copy of the repeat is walked through");
    expect(one.scaffolds == five.scaffolds && one.uncertain.size() == five.uncertain.size(), "1 and 5 threads write the same");
    expect(logged.scaffolds == r.contigs && logged.tags == Book(r.contigs).tags, "log only: nothing is changed");
    bool named = false;
    for (const string& e : done.editRows) named |= e.find("OP\tjoin:ends:gap=-30:p=0.99") == 0;
    expect(named, "the edit record names the solver");
    {
        Book k(r.contigs);
        k.rec.graph = &kit.graph;
        const vector<certainty::Library> none, missing{{file("no_1.fq"), file("no_2.fq"), false}};
        endstage::run(k.rec, none, 2, 1, 1);
        endstage::run(k.rec, missing, 2, 1, 1);
        expect(k.scaffolds == r.contigs, "no reads, or files that are not there: nothing is changed");
        k.rec.graph = nullptr;
        endstage::run(k.rec, kit.files, 2, 1, 0);
        expect(k.scaffolds == r.contigs, "no graph: nothing is asked");
    }
    // the same, but A is a finished circle: it takes no join, whatever the reads say
    Raw closed = r;
    closed.closed[0] = 1;
    Kit ring(closed, "closed");
    const Book c = ring.run(3, 1, 1);
    bool whole = false;
    for (size_t i = 0; i < c.pieces.size(); ++i) whole |= c.pieces[i].seq == r.contigs[0] && c.pieces[i].tag == "_plas_circular" && c.scaffolds[c.pieces[i].scaffold] == r.contigs[0];
    expect(whole, "a finished circle is not joined and keeps its name");
    ring.judge(c, "with a circle");

    // two dead ends without a way in the graph, and a wrong letter in one of them
    Sample thin;
    thin.length = {{"left", 400}, {"A", 5000}, {"B", 4000}, {"right", 400}};
    thin.hidden = {"left", "right"};
    thin.molecules = {{{"left", "A", "B", "right"}, 60}};
    thin.contigs = {{"A"}, {"B"}};
    thin.cut = {{"A", "B"}};
    Raw d = raw(thin, 22);
    const Book t = Kit(d, "thin").run(3, 1, 0);
    expect(longest(t) == 5000 + 4000 - kOverlap && Kit(d, "thin").inside(t.texts()[0].size() == 60000 ? t.texts()[1] : t.texts()[0]), "dead ends that molecules tie are joined from the reads");

    // --meta: the same answer; and where the memory has no room for the bridges and the evidence they are left out, and the run goes on without them
    {
        ::setenv("TESSERACT_EVIDENCE", "1", 1);
        const Book as = Kit(d, "plain").run(3, 1, 0);
        ::setenv("TESSERACT_LEAN", "1", 1);
        const Book lean = Kit(d, "lean").run(3, 1, 0);
        expect(lean.scaffolds == as.scaffolds && lean.uncertain.size() == as.uncertain.size() && longest(lean) == 5000 + 4000 - kOverlap, "--meta writes the same");
        ts::util::allowMemory(1);
        expect(Kit(d, "limit").run(3, 1, 0).scaffolds == lean.scaffolds, "--max-memory changes no letter");
        ts::readsplace::atMost(1);
        const Book full = Kit(d, "full").run(3, 1, 0);
        ts::util::allowMemory(0);
        ts::readsplace::atMost(0);
        ::unsetenv("TESSERACT_LEAN");
        ::unsetenv("TESSERACT_EVIDENCE");
        expect(longest(full) == 5000, "no memory: the dead ends stay apart");
        size_t said = 0;
        for (const auto& s : ts::util::stepsLeftOut()) said += s.first == "bridges between contig ends" || s.first == "evidence at the open contig ends";
        expect(said == 2, "and the log names both");
    }

    // The two copies of R differ in one letter, and the contig R shows that of one of them. Wherever it is joined, the letter of that place
    // must be written.
    for (const bool shown : {true, false}) {
        Raw w = raw(chain(), 23);
        const string own = w.genomes[0];
        const size_t at = own.find(w.contigs[1]), second = own.find(w.contigs[1], at + 1);
        expect(second != string::npos, "R stands twice");
        char& letter = w.genomes[0][(shown ? second : at) + 100];
        letter = letter == 'A' ? 'C' : 'A';
        Kit two(w, "copies");
        oneplace::Applied y;
        const Book k = two.run(3, 1, 0, &y);
        two.judge(k, shown ? "the contig has the letter of the first copy" : "the contig has the letter of the second copy");
        std::printf("    joins %zu, letters written anew %zu, N %zu\n", y.joins, y.changed.size(), k.uncertain.size());
        for (const string& c : k.texts()) std::printf("    %zu %s\n", c.size(), two.inside(c) ? "stands in the genome" : "does not");
    }
    std::filesystem::remove_all(std::filesystem::path(file("x")).parent_path());
}

// TESSERACT_ENDS_LETTERS: which letters the solver of ends reads. Where letters are not made small, none of a single read, whatever is set.
void letters() {
    Book k({string(300, 'C')});
    const auto site = [&](size_t at, double wrong, uint32_t reads, char best) {
        certainty::Site y;
        y.position = at; y.action = certainty::Action::Mask; y.written = 'C'; y.best = best; y.wrong = wrong;
        y.fragments = reads; y.forWritten = 1; y.forBest = reads; y.single = wrong <= 0.01;
        return y;
    };
    k.uncertain = {site(50, 0.001, 1, 'C'), site(60, 0.05, 1, 'C'), site(70, 0.6, 3, 'A')};
    const auto read = [&](const char* small, const char* ends) {
        ::setenv("TESSERACT_SMALL_LETTERS", small, 1);
        ::setenv("TESSERACT_ENDS_LETTERS", ends, 1);
        const string t = endstage::ask(k.rec, {}, 1).contigs.texts.at(0);
        ::unsetenv("TESSERACT_SMALL_LETTERS");
        ::unsetenv("TESSERACT_ENDS_LETTERS");
        string open;
        for (size_t i = 0; i < t.size(); ++i) if (t[i] == 'N') open += std::to_string(i) + " ";
        return open;
    };
    expect(read("2", "0") == "60 70 " && read("2", "2") == "60 70 ", "the solver reads a letter of one molecule where it is wrong once in 100 at most");
    expect(read("2", "1") == "70 ", "1: every one that no read contradicts");
    for (certainty::Site& y : k.uncertain) y.single = false;
    expect(read("0", "0") == "50 60 70 " && read("0", "1") == "50 60 70 " && read("0", "2") == "50 60 70 ", "without small letters no switch changes what it reads");
}

// TESSERACT_WHOLE_WAY: a join over a piece of two strains whose way is not claimed (here at a price that nothing reaches) is written and opened again behind the piece. Two contigs each, with all their letters.
void opened() {
    Sample k;
    for (const string i : {"0", "1", "2", "3"}) {
        for (const string p : {"A", "B", "C", "D"}) k.length[p + i] = 2500;
        k.length["P" + i] = 300;
        for (const string p : {"l", "r", "m", "s"}) { k.length[p + i] = 400; k.hidden.insert(p + i); }
        k.molecules.push_back({{"l" + i, "A" + i, "P" + i, "B" + i, "r" + i}, 24});
        k.molecules.push_back({{"m" + i, "C" + i, "P" + i, "D" + i, "s" + i}, 12});
        for (const string p : {"A", "B", "C", "D"}) k.contigs.push_back({p + i});
    }
    ::setenv("TESSERACT_LEAN", "1", 1);
    Raw r = raw(k, 22);
    Kit kit(r, "opened");
    oneplace::Applied claimed, parted;
    ::setenv("TESSERACT_WHOLE_WAY", "2", 1);
    const Book joined = kit.run(2, 1, 0, &claimed);
    ::setenv("TESSERACT_WHOLE_WAY_ODDS", "2000000000", 1);
    const Book cut = kit.run(2, 1, 0, &parted);
    ::unsetenv("TESSERACT_WHOLE_WAY_ODDS");
    ::unsetenv("TESSERACT_WHOLE_WAY");
    ::unsetenv("TESSERACT_LEAN");
    kit.judge(joined, "claimed");
    kit.judge(cut, "opened again");
    size_t with = 0, rows = 0, ways = 0;
    for (const string& e : claimed.editRows) ways += e.find("OP\tjoin:ends:") == 0 && e.find(":way=") != string::npos;
    size_t begins = 0, ends = 0;                              // the row stands at the end of the one part and at the begin of the other
    for (size_t i = 0; i < parted.editRows.size(); ++i) {
        const string& e = parted.editRows[i];
        if (e.find("OP\topen:ends:way=") != 0) continue;
        const size_t at = std::stoul(e.substr(e.find('\t', 3) + 1));
        ++rows;
        begins += at == 0;
        ends += at == cut.pieces[parted.editPieces[i]].seq.size();
    }
    for (size_t i = 0; i < 16; ++i) {                         // the piece stands behind one arm of every pair
        const string all = r.graph.seq[static_cast<size_t>(r.segment.at("P" + std::to_string(i / 4)))], piece = all.substr(static_cast<size_t>(kOverlap), all.size() - 2 * static_cast<size_t>(kOverlap));
        for (const string& t : cut.texts()) with += (t.find(piece) != string::npos || t.find(rc(piece)) != string::npos) && (t.find(r.contigs[i].substr(0, 2000)) != string::npos || rc(t).find(r.contigs[i].substr(0, 2000)) != string::npos);
    }
    std::printf("whole way: %zu contigs joined, %zu opened again, %zu arms with the piece, %zu rows\n", joined.texts().size(), cut.texts().size(), with, rows);
    const size_t joins = r.contigs.size() - joined.texts().size();
    expect(joins >= 3 && ways == joins && cut.texts().size() == r.contigs.size(), "the joins are claimed with their chance, or opened again");
    expect(with >= joins && rows == 2 * joins && begins == joins && ends == joins, "the piece stays with an arm of every join, and the table says where the contig was opened");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    letters();
    asJoins();
    settle();
    stage();
    opened();
    return v3r::finish("test_end_stage");
}
