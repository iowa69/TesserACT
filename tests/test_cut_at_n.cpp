// --cut-at-n (src/cut_at_n.h): names, lengths, circles, the minimum, the tables told in pieces, and an AGP that rebuilds every scaffold from the pieces.
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "../src/cut_at_n.h"
#include "test_env.h"

using namespace ts;
using std::string;
using std::vector;

namespace {
int checks = 0, failed = 0;
void expect(bool ok, const string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}
void same(const string& got, const string& want, const string& what) { expect(got == want, what + ": got [" + got + "], want [" + want + "]"); }

string turned(string s) {
    std::reverse(s.begin(), s.end());
    for (char& c : s) { const size_t i = string("ACGTNacgtn").find(c); c = "TGCANtgcan"[i]; }
    return s;
}
vector<string> cells(const string& row) {
    vector<string> v;
    std::istringstream in(row);
    for (string c; std::getline(in, c, '\t');) v.push_back(c);
    return v;
}
string read(const string& path) { std::ifstream f(path); std::ostringstream o; o << f.rdbuf(); return o.str(); }

void names() {
    //                        0         1         2
    const vector<string> t = {"ACGTACGTNACGTACGTACGTNNACG", "ACGTACGT", "acgNACGTACGT", "ACGTNACGTA"};
    const vector<string> n = {"NODE_1_length_26_cov_31.0000_plas_2_circular", "NODE_2_length_8_cov_7.5000_plas_1_circular", "NODE_3_length_12_cov_9.0000_chr", "NODE_4_length_10_cov_2.0000_own"};
    const cutn::Cuts c(t, n, 5, false);
    expect(c.any() && c.cut(n[0]) && !c.cut(n[1]) && c.cut(n[2]) && !c.cut("NODE_9"), "which contigs are cut");
    const vector<string> got = c.names();
    const vector<string> want = {"NODE_1_length_8_cov_31.0000_cut1_plas_2", "NODE_1_length_12_cov_31.0000_cut2_plas_2", n[1], "NODE_3_length_8_cov_9.0000_cut2_chr", "NODE_4_length_5_cov_2.0000_cut2_own"};
    expect(got == want, "names of the pieces: number, depth and marks stay, own length, counted from the front, no circle; an uncut circle keeps its name");
    for (const string& g : got) std::printf("%s", g.empty() ? "FAIL empty name\n" : "");
    const CutAtN& k = c.counts();
    expect(k.contigs == 4 && k.cut == 3 && k.pieces == 4 && k.open == 5 && k.tooShort == 3 && k.tooShortLetters == 10, "the counts");
    expect(c.parts(t) == vector<string>({"ACGTACGT", "ACGTACGTACGT", "ACGTACGT", "ACGTACGT", "ACGTA"}), "the texts of the pieces");
    // the longest piece of a contig stays when no minimum was asked for
    const cutn::Cuts all(t, n, 100, true);
    expect(all.names() == vector<string>({"NODE_1_length_12_cov_31.0000_cut2_plas_2", n[1], "NODE_3_length_8_cov_9.0000_cut2_chr", "NODE_4_length_5_cov_2.0000_cut2_own"}), "no contig goes altogether");
    const cutn::Cuts none(t, n, 100, false);
    expect(none.names() == vector<string>({n[1]}), "a minimum that was asked for holds; an uncut contig is not judged here");
    // letters
    vector<string> u = t;
    u[0][3] = 't';
    expect(c.fits(u), "small letters change nothing");
    u[0][3] = 'N';
    expect(!c.fits(u), "an N more is noticed");
    u = t; u[2][3] = 'A';
    expect(!c.fits(u), "an N less is noticed");
    u = t; u[3] += "A";
    expect(!c.fits(u), "another length is noticed");
    vector<string> small = c.parts(t);
    small[1][0] = 'a';
    vector<string> back = c.joined(small, t);
    expect(back[0] == "ACGTACGTNaCGTACGTACGTNNACG" && back[1] == t[1] && back[2] == t[2] && back[3] == t[3], "pieces put back");
    const cutn::Cuts plain({"ACGT", "GGG"}, {"NODE_1_length_4_cov_1.0000", "NODE_2_length_3_cov_1.0000"}, 5, false);
    expect(!plain.any() && plain.names().size() == 2 && plain.table({"ACGT", "GGG"}, {}, "a\tb\tc").find('\n') == plain.table({"ACGT", "GGG"}, {}, "a\tb\tc").size() - 1, "nothing to cut: nothing but the header");
}

void tables() {
    // 0-8 | N 8 | 9-21 | NN 21,22 | 23-26, the last one too short
    const vector<string> t = {"ACGTACGTNACGTACGTACGTNNACG", "ACGTACGT"}, n = {"NODE_1_length_26_cov_31.0000", "NODE_2_length_8_cov_7.5000"};
    const string a = "NODE_1_length_8_cov_31.0000_cut1", b = "NODE_1_length_12_cov_31.0000_cut2";
    const cutn::Cuts c(t, n, 5, false);
    const auto edit = [&](const string& r) { string s; for (const string& x : c.edits({r})) s += (s.empty() ? "" : "|") + x; return s; };
    same(edit(n[1] + "\tX\tlowercase\t0\t3\t3"), n[1] + "\tX\tlowercase\t0\t3\t3", "a row of an uncut contig stays");
    same(edit(n[0] + "\tX\tlowercase\t2\t5\t3"), a + "\tX\tlowercase\t2\t5\t3", "a row inside a piece");
    same(edit(n[0] + "\tX\tlowercase\t10\t12\t2"), b + "\tX\tlowercase\t1\t3\t2", "a row inside the second piece");
    same(edit(n[0] + "\tX\tjoin\t5\t15\t10"), a + "\tX\tjoin\t5\t8\t3|" + b + "\tX\tjoin\t0\t6\t6", "a row across a cut: one for each piece");
    same(edit(n[0] + "\tX\tlowercase\t23\t25\t2"), "", "a row of a piece that is left out");
    same(edit(a + "\tET\tlowercase\t0\t3\t3"), a + "\tET\tlowercase\t0\t3\t3", "a row that names a piece already");
    // --uncertain-letters N: weak ends, 0-3 and 10-12 are N; and a contig of which every letter is one
    const string open = "NODE_3_length_12_cov_3.0000", none = "NODE_4_length_5_cov_1.0000", left = "NODE_3_length_7_cov_3.0000_cut1";
    for (const bool first : {false, true}) {
        const vector<string> texts = first ? vector<string>{"NNNNN", "NNNACGTACGNN"} : vector<string>{"NNNACGTACGNN", "NNNNN"}, contigs = first ? vector<string>{none, open} : vector<string>{open, none};
        const cutn::Cuts e(texts, contigs, 5, true);
        const auto moved = [&](const string& r) { string s; for (const string& x : e.edits({r})) s += (s.empty() ? "" : "|") + x; return s; };
        same(moved(open + "\tMO\topen\t12\t12\t0"), left + "\tMO\topen\t7\t7\t0", "a place at an end that is N: the end of the piece");
        same(moved(open + "\tMO\topen\t0\t0\t0"), left + "\tMO\topen\t0\t0\t0", "... and the other end");
        same(moved(open + "\tMO\topen\t5\t5\t0"), left + "\tMO\topen\t2\t2\t0", "a place inside");
        same(moved(open + "\tX\tjoin\t1\t8\t7"), left + "\tX\tjoin\t0\t5\t5", "a row that begins in the N");
        same(moved(none + "\tMO\topen\t0\t0\t0") + moved(none + "\tX\tjoin\t1\t3\t2"), "", "a contig of N alone has no piece, and no row");
        expect(e.names() == vector<string>({left}) && e.fits(texts) && e.parts(texts) == vector<string>({"ACGTACG"}) && e.joined({"acgtacg"}, texts)[first] == "NNNacgtacgNN" && e.counts().cut == 2 && e.counts().open == 10, "its piece, and the counts");
        const string listed = e.table(texts, {}, "contig\tposition\taction");
        expect(std::count(listed.begin(), listed.end(), '\n') == 12, "cut_at_n.tsv: ten N and a piece");
        same(e.place(none, 0, 2), none + ":0-2", "a place in N alone keeps the name of the contig");
        same(e.copies("record\tside\tstart\tend\tpiece_letters\tsegments\tchanged\topen\n" + none + "\tfront\t0\t5\t5\t7+\t0\t0,1,2,3,4\n"), "record\tside\tstart\tend\tpiece_letters\tsegments\tchanged\topen\n", "a copy of N alone");
    }
    vector<string> out;
    const string tail = "\tmasked\tN\tA\t0.4\t2\t1\t1";
    const vector<string> kept = c.bases({n[0] + "\t8" + tail, n[0] + "\t10\tlone\ta\tA\t0.1\t1\t1\t1", n[0] + "\t24\tlone\tc\tC\t0.1\t1\t1\t1", n[1] + "\t2\tlone\tg\tG\t0.1\t1\t1\t1"}, out);
    expect(kept == vector<string>({b + "\t1\tlone\ta\tA\t0.1\t1\t1\t1", n[1] + "\t2\tlone\tg\tG\t0.1\t1\t1\t1"}), "base_certainty.tsv: rows of letters that are written");
    expect(out == vector<string>({n[0] + "\t8" + tail, n[0] + "\t24\tlone\tc\tC\t0.1\t1\t1\t1"}), "base_certainty.tsv: rows of the N and of what is left out");
    same(c.copies("record\tside\tstart\tend\tpiece_letters\tsegments\tchanged\topen\n" + n[0] + "\tfront\t0\t12\t12\t7+\t0\t8\n" + n[1] + "\tback\t4\t8\t4\t7+\t0\t-\n"),
         "record\tside\tstart\tend\tpiece_letters\tsegments\tchanged\topen\n" + a + "\tfront\t0\t8\t12\t7+\t0\t-\n" + b + "\tfront\t0\t3\t12\t7+\t0\t-\n" + n[1] + "\tback\t4\t8\t4\t7+\t0\t-\n", "own_copies.tsv");
    same(c.place(n[0], 10, 12), b + ":1-3", "a place in a piece");
    same(c.place(n[0], 5, 15), a + ":5-8", "a place across a cut begins in the first");
    same(c.place(n[1], 1, 2), n[1] + ":1-2", "a place in an uncut contig");
    const string table = c.table(t, out, "contig\tposition\taction\twritten\tmost_probable");
    const string want = "contig\tstart\tend\twhat\tname\tletters\twritten\tmost_probable\n" +
        n[0] + "\t0\t8\tpiece\t" + a + "\t-\t-\t-\n" + n[0] + "\t8\t9\tN\t-\tN\tN\tA\n" + n[0] + "\t9\t21\tpiece\t" + b + "\t-\t-\t-\n" +
        n[0] + "\t21\t22\tN\t-\tN\t-\t-\n" + n[0] + "\t22\t23\tN\t-\tN\t-\t-\n" + n[0] + "\t23\t26\ttoo_short\t-\tACG\t-\t-\n";
    same(table, want, "cut_at_n.tsv: every piece, every N, and the letters of what was left out");
}

// Contigs with random N, laid on random strands into scaffolds: the rewritten AGP has to rebuild every letter from the pieces.
void agps(const string& path) {
    std::mt19937 rng(20261228);
    size_t unlisted = 0, back = 0, open = 0, atEnd = 0;
    for (int round = 0; round < 60; ++round) {
        const int contigs = 1 + static_cast<int>(rng() % 6);
        vector<string> t, n, sn, st;
        string agp = "##agp-version\t2.1\n";
        for (int i = 0; i < contigs; ++i) {
            string s;
            const size_t len = 20 + rng() % 200;
            for (size_t k = 0; k < len; ++k) s += "ACGT"[rng() & 3];
            for (size_t k = 1; k + 1 < len; ++k) if (rng() % 25 == 0) s[k] = 'N';
            if (rng() % 4 == 0) for (size_t k = 0; k < 3; ++k) s[k] = 'N';                    // --uncertain-letters N: weak ends
            if (rng() % 4 == 0) for (size_t k = 0; k < 2; ++k) s[len - 1 - k] = 'N';
            t.push_back(s);
            n.push_back("NODE_" + std::to_string(i + 1) + "_length_" + std::to_string(len) + "_cov_3.0000");
        }
        for (int i = 0; i < contigs;) {
            string text;
            const string name = "NODE_" + std::to_string(sn.size() + 1);
            size_t part = 0;
            for (const int last = std::min(contigs, i + 1 + static_cast<int>(rng() % 3)); i < last; ++i) {
                if (part) {
                    const size_t gap = 1 + rng() % 40;
                    agp += name + "\t" + std::to_string(text.size() + 1) + "\t" + std::to_string(text.size() + gap) + "\t" + std::to_string(++part) + "\tN\t" + std::to_string(gap) + "\tscaffold\tyes\tpaired-ends\n";
                    text += string(gap, 'N');
                }
                const bool minus = rng() & 1;
                // as with copies at an end: the scaffold does not hold the first letters
                const size_t off = t[static_cast<size_t>(i)].find('N') > 5 && t[static_cast<size_t>(i)][4] != 'N' && rng() % 3 == 0 ? 4 : 0;
                const string use = t[static_cast<size_t>(i)].substr(off);
                agp += name + "\t" + std::to_string(text.size() + 1) + "\t" + std::to_string(text.size() + use.size()) + "\t" + std::to_string(++part) + "\tW\t" + n[static_cast<size_t>(i)] + "\t" + std::to_string(off + 1) + "\t" +
                       std::to_string(off + use.size()) + "\t" + (minus ? "-" : "+") + "\n";
                text += minus ? turned(use) : use;
            }
            sn.push_back(name);
            st.push_back(text);
        }
        { std::ofstream f(path); f << agp; }
        const bool last = rng() & 1;
        const cutn::Cuts c(t, n, 1 + rng() % 30, last);
        string error;
        expect(c.agp(path, sn, st, error), "the AGP is rewritten");
        const vector<string> pn = c.names(), pt = c.parts(t);
        std::unordered_map<string, string> piece;
        for (size_t i = 0; i < pn.size(); ++i) piece[pn[i]] = pt[i];
        expect(piece.size() == pn.size(), "every name once");
        for (const auto& x : piece) expect(x.second.find('N') == string::npos && x.first.find("_length_" + std::to_string(x.second.size()) + "_") != string::npos, "no N, and the length in the name");
        std::unordered_map<string, string> made;
        std::unordered_map<string, size_t> parts;
        std::unordered_map<string, size_t> used;
        std::unordered_map<string, string> ends;                  // the types of its rows
        std::istringstream in(read(path));
        bool fine = true;
        for (string l; std::getline(in, l);) {
            if (l[0] == '#') continue;
            const vector<string> v = cells(l);
            string& s = made[v[0]];
            ends[v[0]] += v[4];
            fine = fine && v.size() == 9 && std::stoull(v[1]) == s.size() + 1 && std::stoull(v[3]) == ++parts[v[0]];
            const size_t len = std::stoull(v[2]) - std::stoull(v[1]) + 1;
            if (v[4] == "N") { fine = fine && std::stoull(v[5]) == len && len > 0; s += string(len, 'N'); ++open; continue; }
            const string& truth = st[static_cast<size_t>(std::find(sn.begin(), sn.end(), v[0]) - sn.begin())];
            if (v[5].find("_unlisted_") != string::npos) { fine = fine && std::stoull(v[7]) == len; s += truth.substr(s.size(), len); ++unlisted; continue; }
            if (!piece.count(v[5])) { fine = false; break; }
            const string x = piece[v[5]].substr(std::stoull(v[6]) - 1, std::stoull(v[7]) - std::stoull(v[6]) + 1);
            fine = fine && x.size() == len;
            s += v[8] == "-" ? turned(x) : x;
            back += v[8] == "-";
            used[v[5]] += len;
        }
        for (size_t i = 0; i < sn.size(); ++i) fine = fine && made[sn[i]] == st[i];
        for (const auto& x : ends) { fine = fine && x.second.front() == 'W' && x.second.back() == 'W'; atEnd += st[static_cast<size_t>(std::find(sn.begin(), sn.end(), x.first) - sn.begin())][0] == 'N'; }      // no object begins or ends with a gap
        for (const auto& u : used) fine = fine && u.second <= piece[u.first].size();
        expect(fine, "round " + std::to_string(round) + ": the AGP rebuilds the scaffolds from the pieces, letter by letter");
        for (const auto& x : piece) expect(used[x.first] + 4 >= x.second.size(), "every piece stands in a scaffold");
    }
    std::remove(path.c_str());
    expect(unlisted > 20 && back > 50 && open > 100 && atEnd > 5, "the drawn cases hold pieces under the minimum, turned contigs, gaps, and scaffolds that begin with N");
}

// replicons.tsv and report.json: the ring that is cut is linear, the other stays one
void rings() {
    const vector<string> t = {"ACGTACGTACNACGTACGTACGTACGT", "ACGTACGTACGT"};
    vector<EmitPiece> pieces(3);
    pieces[0].name = "NODE_1_length_27_cov_5.0000_plas_1_circular"; pieces[0].seq = t[0]; pieces[0].tag = "_plas_1_circular";
    pieces[2].name = "NODE_2_length_12_cov_5.0000_plas_2_circular"; pieces[2].seq = t[1]; pieces[2].tag = "_plas_2_circular";
    p2::RecordStageResult whole;
    for (const size_t i : {0, 2}) { p2::RecordRow r; r.piece = i; r.topology = "circular"; r.verdict = "PASS"; r.lenAfter = pieces[i].seq.size(); whole.rows.push_back(r); }
    whole.st.writtenCircular = 2;
    const cutn::Cuts c(t, {pieces[0].name, pieces[2].name}, 5, false);
    vector<EmitPiece> cut;
    const p2::RecordStageResult out = cutn::molecules(c, whole, pieces, {0, 2}, c.parts(t), cut);
    expect(out.rows.size() == 3 && cut.size() == 3, "one row for each piece");
    if (out.rows.size() != 3 || cut.size() != 3) return;
    expect(out.rows[0].topology == "linear" && out.rows[0].edit == "cut" && out.rows[0].verdict == "-" && out.rows[0].lenAfter == 10 && out.rows[1].lenAfter == 16, "a ring that is cut is linear");
    expect(cut[0].tag == "_plas_1" && cut[0].seq == "ACGTACGTAC" && cut[1].name == "NODE_1_length_16_cov_5.0000_cut2_plas_1", "its pieces keep the plasmid mark");
    expect(out.rows[2].topology == "circular" && out.rows[2].verdict == "PASS" && cut[2].name == pieces[2].name, "the ring without an N stays");
    expect(out.st.writtenCircular == 1 && out.st.writtenLinear == whole.st.writtenLinear + 1, "the count of the circles");
}
}  // namespace

int main() {
    names();
    tables();
    testenv::Scratch agp("cut_at_n");      // a file of its own: make -j runs this test in two groups at the same time
    const int made = mkstemp(agp);
    expect(made >= 0, "a file of the test's own");
    if (made >= 0) close(made);
    agps(agp.path());
    rings();
    std::printf("%s %d checks, %d failed\n", failed ? "FAIL" : "PASS", checks, failed);
    return failed ? 1 : 0;
}
