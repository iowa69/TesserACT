// What is known of a gap (src/gap_note.h), from the place that leaves it to scaffolds.agp and gaps.tsv: 100 N of an unknown gap are not an estimate
// of 100; letters that later steps turn into N beside it get a row of their own; a repeat between two contigs is found in the graph, and named.
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "../src/emit_post.h"
#include "../src/gap_note.h"
#include "../src/graph.h"
#include "../src/one_place.h"
#include "../src/resolve.h"
#include "record_book.h"
#include "test_env.h"

using namespace ts;
using std::string;
using std::vector;
using Length = GapNote::Length;

namespace {
int checks = 0, failed = 0;
void expect(bool ok, const string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
std::mt19937 rng(20261228);
string dna(size_t n) { string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() & 3]; return s; }
string read(const string& path) { std::ifstream f(path); std::ostringstream o; o << f.rdbuf(); return o.str(); }

GapNote note(size_t at, size_t length, Length kind, int estimate, double spread = 0, int repeat = -1, double copies = 0) {
    GapNote n;
    n.at = at; n.length = length; n.kind = kind; n.measured = kind != Length::Unrecorded; n.estimate = estimate; n.spread = spread; n.repeat = repeat; n.copies = copies;
    return n;
}
// "from-to kind estimate" of every row
string told(const vector<GapRow>& rows) {
    string s;
    for (const GapRow& r : rows)
        s += (s.empty() ? "" : " ") + std::to_string(r.from) + "-" + std::to_string(r.to) + (r.typeU() ? "U" : "N") + (r.counted ? "counted" : r.note.kind == Length::Unrecorded ? "?" : std::to_string(r.note.estimate)) + (r.note.repeat >= 0 ? "R" : "");
    return s;
}

void helpers() {
    const GapNotes two = {note(100, 100, Length::Unknown, -7, 9), note(500, 40, Length::Estimated, 40, 12)};
    const GapNotes in = notesWithin(two, 50, 300);
    expect(in.size() == 1 && in[0].at == 50 && in[0].length == 100, "the notes of a part of a sequence, in its letters");
    expect(notesWithin(two, 150, 600).size() == 1, "a gap that the part begins in has none");
    // EmitPiece::gap counts back from the piece; turned, from the piece on the other side
    const GapNotes gap = {note(130, 100, Length::Unknown, -7), note(20, 5, Length::Estimated, 5)};
    const GapNotes turned = notesTurned(gap, 140);                // N: 10, then 100, then 10, then 5, then 15
    expect(turned.size() == 2 && turned[0].length == 5 && turned[0].at == 125 && turned[1].length == 100 && turned[1].at == 110, "a gap read from its other side");
    const GapNotes twice = notesTurned(turned, 140);
    expect(twice.size() == 2 && twice[0].at == 130 && twice[1].at == 20, "turned twice is as before");
    const GapNote sum = notesTogether({note(0, 30, Length::Estimated, 30, 3), note(0, 40, Length::Estimated, 40, 4)}, 80);
    expect(sum.kind == Length::Estimated && sum.estimate == 80 && sum.spread > 4.99 && sum.spread < 5.01, "two estimates and ten counted letters are one estimate");
    expect(notesTogether({note(0, 30, Length::Estimated, 30, 3), note(0, 100, Length::Unknown, -20, 4)}, 130).kind == Length::Unknown, "with an unknown part the whole is unknown");
    expect(notesTogether({}, 12).kind == Length::Unrecorded, "nothing recorded");
    GapNotes v = {note(3, 2, Length::Unknown, 0), note(9, 1, Length::Estimated, 1)};
    notesFollow(v, runsOfN("ACGNNACGTNAC"), "ACCGNNACGTTNAC");
    expect(v[0].at == 4 && v[1].at == 11 && v[0].kind == Length::Unknown, "the notes follow their runs when the letters beside them change in number");
    notesFollow(v, runsOfN("ACCGNNACGTTNAC"), "ACCGNNACGTTNNAC");
    expect(v.size() == 2 && v[0].kind == Length::Unrecorded && v[1].kind == Length::Unrecorded && v[1].length == 2, "runs that no longer pair up: gaps, and nothing known of them");
}

void rows() {
    expect(told(gapRows(0, 1000, 1100, {note(100, 100, Length::Unknown, -30)})) == "1000-1100U-30", "an unknown gap is one U row");
    expect(told(gapRows(0, 1000, 1100, {note(100, 100, Length::Estimated, 100, 8)})) == "1000-1100N100", "an estimate of 100 is no unknown gap");
    expect(told(gapRows(0, 1000, 1103, {note(102, 100, Length::Unknown, -30)})) == "1000-1001Ncounted 1001-1101U-30 1101-1103Ncounted", "letters blanked on both sides get rows of a known length");
    expect(told(gapRows(0, 1000, 1052, {note(52, 50, Length::Estimated, 50, 8)})) == "1000-1052N52", "beside an estimate they are part of it");
    expect(told(gapRows(0, 1000, 1200, {note(200, 100, Length::Unknown, 1), note(100, 100, Length::Unknown, 2)})) == "1000-1100U1 1100-1200U2", "two unknown gaps");
    expect(told(gapRows(0, 1000, 1001, {note(1, 1, Length::Unknown, -5)})) == "1000-1001N-5", "an unknown gap that is written with one N is no U: that needs 100");
    expect(told(gapRows(0, 1000, 1020, {})) == "1000-1020Ncounted", "nothing known, nothing claimed");
    expect(told(gapRows(0, 1000, 1010, {note(100, 100, Length::Unknown, 1)})) == "1000-1010N?", "a note that does not fit the gap is not used, and the length is not called certain");
}

// A - R - B and C - R - D: two contigs of one molecule that a repeat parts.
UnitigGraph knot(const string& a, const string& r, const string& b, const string& c, const string& d, int k, double deep) {
    UnitigGraph g;
    g.setK(k);
    const size_t ov = static_cast<size_t>(k - 1);
    const vector<string> texts = {a, a.substr(a.size() - ov) + r + b.substr(0, ov), b, c.substr(0, c.size() - ov) + a.substr(a.size() - ov), b.substr(0, ov) + d.substr(ov)};
    for (size_t i = 0; i < texts.size(); ++i) { Unitig u; u.seq = texts[i]; u.coverage = i == 1 ? deep : 20; g.nodes.push_back(u); }
    const auto link = [&](uint32_t x, uint32_t y) { g.nodes[x].ends[1].push_back({y, 0}); g.nodes[y].ends[0].push_back({x, 1}); };
    link(0, 1); link(3, 1); link(1, 2); link(1, 4);
    return g;
}

void repeats(const string& dir) {
    const int k = 21;
    const string A = dna(500), R = dna(60), B = dna(400), C = dna(500), D = dna(400);
    const UnitigGraph g = knot(A, R, B, C, D, k, 41);
    const double way = static_cast<double>(R.size());             // letters between the end of A and the start of B
    const RepeatBetween r = repeatBetween(g, 0, 4, way - 20, way + 20);
    expect(r.unitig == 1 && r.copies > 2 && r.copies < 2.1, "the repeat between two contigs, and its copies: " + std::to_string(r.unitig) + " " + std::to_string(r.copies));
    const RepeatBetween back = repeatBetween(g, 5, 1, way - 20, way + 20);
    expect(back.unitig == 1, "from the other strand too");
    expect(repeatBetween(g, 0, 4, way + 100, way + 200).unitig == -1, "a way of another length than the pairs say is none");
    expect(repeatBetween(knot(A, R, B, C, D, k, 22), 0, 4, way - 20, way + 20).unitig == -1, "a segment as deep as one copy is no repeat");
    UnitigGraph alone = g;
    alone.nodes[3].ends[1].clear();
    alone.nodes[1].ends[0] = {{0, 1}};
    expect(repeatBetween(alone, 0, 4, way - 20, way + 20).unitig == -1, "a segment with one way in is no repeat");

    // to the files: the repeat gap, an unknown gap with a blanked letter, an estimate of 100, and a gap nobody recorded
    const string repeat = g.nodes[1].seq, e = dna(300), f3 = dna(50), f = dna(300) + repeat + f3;
    const string s = A + string(60, 'N') + B + string(101, 'N') + e + string(100, 'N') + f + string(7, 'N') + C;
    GapNotes n = {note(500, 60, Length::Estimated, 60, 11.5, 1, 2.05), note(960, 100, Length::Unknown, -12, 20), note(1361, 100, Length::Estimated, 100, 9)};
    n.push_back(note(1461 + f.size(), 7, Length::Unrecorded, 0));
    vector<EmitPiece> pieces = splitAtGaps({s}, {"_unk"}, {20.0}, {n});
    expect(pieces.size() == 5 && pieces[1].gap.size() == 1 && pieces[2].gap.size() == 1 && pieces[2].gap[0].at == 101 && pieces[0].gap.empty(), "every piece has the notes of the gap before it");
    for (size_t i = 0; i < pieces.size(); ++i) pieces[i].name = "C" + std::to_string(i + 1);
    AgpGfaStats st;
    string error;
    vector<GapRow> table;
    expect(writeAgpV2(dir + ".agp", {s}, {"S"}, pieces, "align_genus", st, error, 1, &table), "scaffolds.agp is written");
    string gaps;
    std::istringstream in(read(dir + ".agp"));
    for (string l; std::getline(in, l);) if (l[0] != '#' && l.find("\tW\t") == string::npos) gaps += l + "\n";
    const string want =
        "S\t501\t560\t2\tN\t60\trepeat\tyes\tpaired-ends\n"
        "S\t961\t1060\t4\tU\t100\tscaffold\tyes\tpaired-ends\n"
        "S\t1061\t1061\t5\tN\t1\tscaffold\tyes\tpaired-ends\n"
        "S\t1362\t1461\t7\tN\t100\tscaffold\tyes\tpaired-ends\n";
    expect(gaps.compare(0, want.size(), want) == 0, "the gap rows: got\n" + gaps);
    expect(gaps.substr(want.size()).find("\tN\t7\tscaffold\tyes\talign_genus\n") != string::npos, "the evidence of a gap that nobody recorded is that of the model that ran");
    expect(st.u == 1 && st.repeats == 1 && st.nPaired == 4 && st.nUnspecified == 1, "the counts of the log");
    const auto same = [](const string& contig, size_t, size_t) { return contig; };
    expect(writeGapTable(dir + ".tsv", table, {"S"}, pieces, g, same, error), "gaps.tsv is written");
    const string head = "scaffold\tstart\tend\tcomponent_type\tgap_type\tlength_is\testimate\tstandard_deviation\trepeat_contig\trepeat_segment\trepeat_length\trepeat_copies\n";
    const string rowsWant = head +
        "S\t501\t560\tN\trepeat\testimated\t60\t11.5\tC4\t1\t" + std::to_string(repeat.size()) + "\t2.0\n"
        "S\t961\t1060\tU\tscaffold\tunknown\t-12\t20.0\t-\t-\t-\t-\n"
        "S\t1061\t1061\tN\tscaffold\tcounted\t-\t-\t-\t-\t-\t-\n"
        "S\t1362\t1461\tN\tscaffold\testimated\t100\t9.0\t-\t-\t-\t-\n";
    const string got = read(dir + ".tsv");
    expect(got.compare(0, rowsWant.size(), rowsWant) == 0 && got.find("\tnot_recorded\t-\t-\t-\t-\t-\t-\n") != string::npos, "gaps.tsv: got\n" + got);
    pieces[3].seq = pieces[3].seq.substr(0, 300);                  // now no contig holds the repeat
    expect(writeGapTable(dir + ".tsv", table, {"S"}, pieces, g, same, error) && read(dir + ".tsv").find("\t11.5\t-\t1\t") != string::npos, "a repeat that no contig shows whole has no contig, and keeps its segment");
    std::remove((dir + ".agp").c_str());
    std::remove((dir + ".tsv").c_str());
}
// A link that a later step writes: the graph shows the repeat between the two contigs, on either strand and in either order.
void later() {
    const int k = 21;
    const string A = dna(500), R = dna(260), B = dna(400), C = dna(500), D = dna(400);
    const UnitigGraph g = knot(A, R, B, C, D, k, 41);
    for (int turn = 0; turn < 4; ++turn) {
        const bool x = turn & 1, y = turn & 2;
        for (const int off : {0, 120}) {                       // 120: the pairs say another distance than the way has
            book::Book b({x ? reverseComplement(A) : A, y ? reverseComplement(B) : B, C});
            b.rec.graph = &g;
            b.paths[0].oriented = {x ? 1u : 0u};
            b.paths[1].oriented = {y ? 5u : 4u};
            b.paths[2].oriented = {6u};
            oneplace::Join j;
            j.x = x ? 1 : 0; j.y = y ? 3 : 2; j.gap = j.distance = static_cast<int>(R.size()) + off;
            j.open = "no read across"; j.link = true; j.road = oneplace::Road::Graph;
            const oneplace::Applied a = oneplace::apply({j}, b.rec);
            GapNotes n;
            for (const EmitPiece& p : b.pieces) n.insert(n.end(), p.gap.begin(), p.gap.end());
            expect(a.links == 1 && n.size() == 1 && n[0].kind == Length::Estimated && n[0].estimate == j.distance && n[0].repeat == (off ? -1 : 1) && (off || (n[0].copies > 2 && n[0].copies < 2.1)),
                   "the repeat in the gap of a link, strands " + std::to_string(turn) + ", off by " + std::to_string(off) + ": " + (n.empty() ? "no note" : std::to_string(n[0].repeat)));
        }
    }
}
}  // namespace

int main() {
    helpers();
    rows();
    testenv::Scratch own("gap_note");      // a folder of its own: make -j runs this test in two groups at the same time
    expect(mkdtemp(own) != nullptr, "a folder of the test's own");
    repeats(own.path() + "/scaffolds");
    later();
    std::printf("%s %d checks, %d failed\n", failed ? "FAIL" : "PASS", checks, failed);
    return failed ? 1 : 0;
}
