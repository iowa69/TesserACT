// The late steps (src/late_steps.h) on a finished run, as a program of its own: the repair of contigs that run from one place of the genome into
// another, the second layer, and the question whether the length of a circle is proven.
//
//   late-steps RUN READS_1 READS_2 OUT [THREADS] [--rewrite]
//
// RUN: folder of a finished TesserACT run. OUT: a new folder, gets contigs.fasta, scaffolds.fasta, scaffolds.agp, assembly_graph.gfa,
// base_certainty.tsv, replicons.tsv and p2_edits.tsv as the whole assembly would have written them with the same switches. The switches are
// those of the assembly (TESSERACT_MOSAIC, TESSERACT_SECOND_LAYER, TESSERACT_RING_PROOF: 0 off, 1 act, 2 log only), but here all three act
// unless told otherwise. When no step changes anything the files are copies; --rewrite writes them all the same, a test of the reader.
//
// What a finished run does not hold, and what follows:
//   * the corrected reads: the ends of new contigs are not audited, so ends.tsv, p2_self_qa.*, the reports, and the lower case of unsupported
//     bases at an end that is new are missing. Lower case at an end that stays is taken over;
//   * the walk of a circle before its ends were closed: found again in the graph. Where that fails the claim stays, and the log says so;
//   * the letters under an N in the few bases of a scaffold that the terminal trim took from its contigs: they count as open.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

#include "gfa.h"
#include "late_steps.h"
#include "rules.h"
#include "seqio.h"

using namespace ts;
using std::string;
using std::vector;

namespace {

std::ifstream file(const string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot read " + path);
    return f;
}
bool there(const string& path) { return std::filesystem::exists(path); }
vector<string> fields(const string& l) {
    vector<string> v;
    size_t a = 0;
    for (size_t b; (b = l.find('\t', a)) != string::npos; a = b + 1) v.push_back(l.substr(a, b - a));
    v.push_back(l.substr(a));
    return v;
}
void fasta(const string& path, vector<string>& names, vector<string>& texts) {
    std::ifstream f = file(path);
    for (string l; std::getline(f, l);) {
        if (!l.empty() && l[0] == '>') { names.push_back(l.substr(1)); texts.emplace_back(); }
        else if (!texts.empty()) texts.back() += l;
    }
}
char upper(char c) { return c >= 'a' && c <= 'z' ? static_cast<char>(c - 'a' + 'A') : c; }
void split(const string& name, double& depth, string& tag) {  // NODE_1_length_100_cov_30.1234_chr
    const size_t c = name.find("_cov_");
    if (c == string::npos) throw std::runtime_error("not a record of TesserACT: " + name);
    char* end = nullptr;
    depth = std::strtod(name.c_str() + c + 5, &end);
    tag = end;
}
size_t number(const string& s) { return s == "-" ? 0 : std::stoul(s); }
double real(const string& s) { return s == "-" ? 0 : std::stod(s); }

struct Run {
    vector<EmitPiece> pieces;
    vector<string> scaffolds, tags, judged;
    vector<double> covs;
    vector<GfaPath> paths;
    vector<size_t> blocks;
    vector<int> phases;
    vector<certainty::Site> uncertain;
    p2::RecordStageResult stage;
    bool replicons = false;
    UnitigGraph graph;
    oneplace::Applied placed;
    vector<late::Piece> behind;
    size_t least = 0, groups = 0;
    bool pairs = true, certain = false, addPieces = true;
    string gapEvidence = "paired-ends";
};

string between(const string& s, const string& from, const string& key, const string& to) {   // the value behind `key`, somewhere behind `from`
    size_t a = s.find(from);
    if (a == string::npos || (a = s.find(key, a)) == string::npos) return "";
    a += key.size();
    return s.substr(a, s.find_first_of(to, a) - a);
}

void readGraph(const string& path, Run& r, const std::map<string, size_t>& pieceOf) {
    std::ifstream f = file(path);
    std::set<std::tuple<uint32_t, int, uint32_t, int>> known;
    for (string l; std::getline(f, l);) {
        const vector<string> v = fields(l);
        if (v[0] == "S") {
            const size_t u = std::stoul(v.at(1));
            while (r.graph.nodes.size() <= u) { r.graph.nodes.emplace_back(); r.graph.nodes.back().deleted = true; }
            Unitig& n = r.graph.nodes[u];
            n.deleted = false;
            n.seq = v.at(2);
            for (const string& x : v) if (x.compare(0, 5, "dp:f:") == 0) n.coverage = std::stod(x.substr(5));
        } else if (v[0] == "L") {                             // stored on both sides
            const uint32_t a = static_cast<uint32_t>(std::stoul(v.at(1))), b = static_cast<uint32_t>(std::stoul(v.at(3)));
            const int x = v.at(2) == "+" ? 1 : 0, y = v.at(4) == "+" ? 0 : 1;
            r.graph.setK(std::stoi(v.at(5)) + 1);
            if (known.insert({a, x, b, y}).second) r.graph.nodes.at(a).ends[x].push_back(Link{b, static_cast<uint8_t>(y)});
            if (known.insert({b, y, a, x}).second) r.graph.nodes.at(b).ends[y].push_back(Link{a, static_cast<uint8_t>(x)});
        } else if (v[0] == "P") {
            const auto p = pieceOf.find(v.at(1));
            if (p == pieceOf.end()) continue;
            std::istringstream s(v.at(2));
            for (string x; std::getline(s, x, ',');) r.pieces[p->second].walk.push_back((std::stoull(x) << 1) | (x.back() == '-' ? 1U : 0U));
        }
    }
}

// The walk of n pieces that spells `s`: neighbours in the graph share k-1 letters, so the next letter tells every step.
vector<uint64_t> walkOf(const string& s, size_t n, const UnitigGraph& g) {
    const size_t shared = static_cast<size_t>(g.k() - 1);
    const auto fits = [&](size_t at, const string& t) { return at + t.size() <= s.size() && s.compare(at, t.size(), t) == 0; };
    const auto text = [&](uint64_t o) { const string& t = g.nodes[o >> 1].seq; return (o & 1) ? reverseComplement(t) : t; };
    for (uint64_t start = 0; start < 2 * g.nodes.size(); ++start) {
        if (g.nodes[start >> 1].deleted) continue;
        const string first = text(start);
        if (!fits(0, first)) continue;
        vector<uint64_t> w{start};
        size_t end = first.size();
        for (bool on = true; on && end < s.size() && w.size() < n;) {
            on = false;
            for (const Link& l : g.nodes[w.back() >> 1].ends[(w.back() & 1) ? 0 : 1]) {
                const uint64_t o = (static_cast<uint64_t>(l.to) << 1) | l.toEnd;
                const string t = text(o);
                if (t.size() <= shared || !fits(end - shared, t)) continue;
                w.push_back(o);
                end += t.size() - shared;
                on = true;
                break;
            }
        }
        if (end == s.size() && w.size() == n) return w;
    }
    return {};
}

Run readRun(const string& dir) {
    Run r;
    vector<string> names, texts;
    fasta(dir + "/contigs.fasta", names, texts);
    string report;
    { std::ifstream f = file(dir + "/report.json"); std::stringstream s; s << f.rdbuf(); report = s.str(); }
    r.pairs = between(report, "\"r2\"", "\"fired\": ", ",}") != "1";
    const string window = between(report, "\"r3\"", "\"window\": [", "]");                    // "80, 873"
    r.stage.st.verify.windowHi = window.find(',') == string::npos ? 0 : std::stoi(window.substr(window.find(',') + 1));
    const bool model = between(report, "\"organism_model\"", "\"run\": ", ",}\n") == "true" || between(report, "\"layout\"", "\"run\": ", ",}\n") == "true";
    if (model) r.gapEvidence = "unspecified";

    // ---- contigs, and behind them the short pieces of the graph
    vector<vector<char>> weak;                                // lower case
    std::map<string, size_t> contig;
    vector<string> tags;
    vector<double> depths;
    for (size_t i = 0; i < names.size(); ++i) {
        double depth = 0;
        string tag;
        split(names[i], depth, tag);
        if (tag == "_short") { r.behind.push_back({texts[i], depth}); continue; }
        if (!r.behind.empty()) throw std::runtime_error("a contig behind the short pieces: " + names[i]);
        weak.emplace_back(texts[i].size(), 0);
        for (size_t k = 0; k < texts[i].size(); ++k) { const char c = upper(texts[i][k]); weak.back()[k] = c != texts[i][k]; texts[i][k] = c; }
        contig[names[i]] = i;
        tags.push_back(tag);
        depths.push_back(depth);
    }
    const size_t contigs = tags.size();
    names.resize(contigs);
    texts.resize(contigs);

    // ---- the letters under N
    struct Row { size_t contig, at; certainty::Site site; };
    vector<Row> rows;
    r.certain = there(dir + "/base_certainty.tsv");
    if (r.certain) {
        std::ifstream f = file(dir + "/base_certainty.tsv");
        string l;
        std::getline(f, l);
        while (std::getline(f, l)) {
            const vector<string> v = fields(l);
            Row x;
            x.contig = contig.at(v.at(0));
            x.at = std::stoul(v.at(1));
            certainty::Site& y = x.site;
            y.written = v.at(3)[0];
            y.action = v[2] == "masked" ? certainty::Action::Mask : v[2] == "doubtful" ? certainty::Action::Doubt : certainty::Action::Unseen;
            y.best = y.written;
            if (y.action != certainty::Action::Unseen) {
                y.best = v.at(4)[0];
                y.wrong = std::stod(v.at(5));
                y.fragments = static_cast<uint32_t>(std::stoul(v.at(6)));
                y.forWritten = static_cast<uint32_t>(std::stoul(v.at(7)));
                y.forBest = static_cast<uint32_t>(std::stoul(v.at(8)));
            }
            if (y.action == certainty::Action::Mask) texts[x.contig].at(x.at) = y.written;
            rows.push_back(x);
        }
    }
    for (size_t i = 0; i < contigs; ++i)
        if (texts[i].find('N') != string::npos) throw std::runtime_error("an N in " + names[i] + " that base_certainty.tsv does not explain");

    // ---- scaffolds
    vector<string> scaffoldNames, shown;
    if (there(dir + "/scaffolds.fasta") && there(dir + "/scaffolds.agp")) {
        fasta(dir + "/scaffolds.fasta", scaffoldNames, shown);
        std::map<string, size_t> scaffold;
        for (size_t s = 0; s < scaffoldNames.size(); ++s) scaffold[scaffoldNames[s]] = s;
        struct Part { size_t begin, end; int own; size_t from, to; };     // between two gaps; [from, to): of its own contig
        vector<vector<Part>> parts(scaffoldNames.size());
        std::ifstream f = file(dir + "/scaffolds.agp");
        vector<char> gap(scaffoldNames.size(), 1);
        size_t next = 0;                                      // the contigs stand in the order of the file
        for (string l; std::getline(f, l);) {
            if (l.empty() || l[0] == '#') continue;
            const vector<string> v = fields(l);
            const size_t s = scaffold.at(v[0]), from = std::stoul(v.at(1)) - 1, to = std::stoul(v.at(2));
            if (v.at(4) != "W") { gap[s] = 1; continue; }
            if (gap[s]) { parts[s].push_back({from, to, -1, from, from}); gap[s] = 0; }
            Part& p = parts[s].back();
            p.end = to;
            if (p.own < 0 && next < contigs && v.at(5) == names[next] && v.at(6) == "1" && std::stoul(v.at(7)) == texts[next].size() && v.at(8) == "+") {
                p.own = static_cast<int>(next++);
                p.from = from;
                p.to = to;
            }
        }
        if (next != contigs) throw std::runtime_error("scaffolds.agp does not hold the contigs in their order");
        for (size_t s = 0; s < parts.size(); ++s) {
            double depth = 0;
            string tag, text(shown[s].size(), 'N');
            split(scaffoldNames[s], depth, tag);
            for (size_t k = 0; k < parts[s].size(); ++k) {
                const Part& p = parts[s][k];
                EmitPiece e;
                e.scaffold = s;
                e.ordinal = k;
                e.piecesInScaffold = parts[s].size();
                e.objBegin = p.begin;
                e.objEnd = p.end;
                e.tag = tag;
                e.cov = depth;
                string whole = shown[s].substr(p.begin, p.end - p.begin);
                for (char& c : whole) if (c == 'N') c = 'A';   // a trimmed base in doubt: its letter is not in the files
                if (p.own < 0) { e.drop = 1; e.seq = whole; }
                else {
                    const size_t c = static_cast<size_t>(p.own);
                    e.seq = texts[c];
                    e.tag = tags[c];
                    e.cov = depths[c];
                    e.name = names[c];
                    e.cutFrontSeq = whole.substr(0, p.from - p.begin);
                    e.cutBackSeq = whole.substr(p.to - p.begin);
                    whole = e.cutFrontSeq + e.seq + e.cutBackSeq;
                }
                text.replace(p.begin, whole.size(), whole);
                r.pieces.push_back(std::move(e));
            }
            r.scaffolds.push_back(std::move(text));
            r.tags.push_back(tag);
            r.covs.push_back(depth);
        }
    } else {
        r.pieces = splitAtGaps(texts, tags, depths);
        for (size_t i = 0; i < contigs; ++i) r.pieces.at(i).name = names[i];
        r.scaffolds = shown = texts;
        r.tags = tags;
        r.covs = depths;
    }
    r.paths.resize(r.scaffolds.size());
    vector<size_t> pieceOf;
    std::map<string, size_t> byName;
    for (size_t i = 0; i < r.pieces.size(); ++i) if (!r.pieces[i].drop) { byName[r.pieces[i].name] = i; pieceOf.push_back(i); }

    r.judged = r.scaffolds;
    for (Row& x : rows) {
        const EmitPiece& p = r.pieces[pieceOf[x.contig]];
        x.site.record = p.scaffold;
        x.site.position = p.objBegin + p.cutFrontSeq.size() + x.at;
        // No contig ends with N, but the scaffold shows it there.
        if (x.site.action == certainty::Action::Doubt && shown[p.scaffold][x.site.position] == 'N') x.site.action = certainty::Action::Mask;
        r.uncertain.push_back(x.site);
    }
    std::stable_sort(r.uncertain.begin(), r.uncertain.end(), [](const auto& a, const auto& b) { return std::tie(a.record, a.position) < std::tie(b.record, b.position); });

    // ---- the graph, and which circles it closes
    readGraph(dir + "/assembly_graph.gfa", r, byName);
    const string least = between(report, "\"command\"", "--min-contig ", " \"");
    r.addPieces = least.empty() || least == "0";
    r.least = least.empty() || least == "0" ? 2 * static_cast<size_t>(r.graph.k()) : std::stoul(least);
    r.replicons = there(dir + "/replicons.tsv");
    if (r.replicons) {
        std::ifstream f = file(dir + "/replicons.tsv");
        for (string l; std::getline(f, l);) {
            if (l.empty() || l[0] == '#' || l.compare(0, 7, "record\t") == 0) continue;
            const vector<string> v = fields(l);
            if (v.size() < 43) throw std::runtime_error("replicons.tsv: a row is too short");
            p2::RecordRow row;
            row.piece = byName.at(v[0]);
            const string& text = r.pieces[row.piece].seq;
            row.lenAfter = text.size();
            row.topology = v[3];
            row.candidate = v[4] == "1";
            row.verdict = v[5];
            row.edit = v[6];
            row.lenBefore = number(v[7]);
            row.trimBp = number(v[8]);
            row.insertBp = number(v[9]);
            row.kMinusOneTrim = number(v[10]);
            p2::ClosureResult& c = row.closure;
            for (const p2::Closure m : {p2::Closure::NoPath, p2::Closure::EndsChanged, p2::Closure::RepeatEnd, p2::Closure::Self, p2::Closure::Via, p2::Closure::None, p2::Closure::Gapped})
                if (v[11] == p2::closureName(m)) c.mode = m;
            if (v[12] != "-") { c.closed = true; c.seq = string(number(v[12]), 'N'); }
            c.pathN = number(v[13]);
            c.isolated = v[14] == "-" ? -1 : std::stoi(v[14]);
            c.outLast = v[15] == "-" ? -1 : std::stoi(v[15]);
            c.inFirst = v[16] == "-" ? -1 : std::stoi(v[16]);
            c.alts = number(v[17]);
            if (v[18] != "-") { c.viaSeg = v[18]; c.viaLen = number(v[19]); c.viaDp = real(v[20]); }
            if (v[21] != "-") c.altDp = v[21];
            if (v[22] != "-") c.interior = std::stol(v[22]);
            c.viaOtherLinks = number(v[23]);
            p2::JunctionStats& j = row.junction;
            j.computed = v[24] != "-";
            j.circleLen = number(v[24]);
            j.selfOvTrimmed = number(v[25]);
            j.spanReads = number(v[26]);
            j.clipReads = number(v[27]);
            j.clipFrac = real(v[28]);
            j.ctrlSpan = number(v[29]);
            j.ctrlClip = number(v[30]);
            j.reads = number(v[31]);
            j.mateElsewhere = number(v[32]);
            j.nearJoin = number(v[33]);
            j.exitsNearJoin = number(v[34]);
            j.exitRatio = real(v[35]);
            row.passG = v[36] == "1"; row.passI = v[37] == "1"; row.passJ = v[38] == "1"; row.passX = v[39] == "1";
            if (v[40] != "-") row.phixFrac = real(v[40]);
            row.spikein = v[41] == "1";
            if (v[42] != "-") row.oldTag = v[42];
            const bool circle = r.pieces[row.piece].tag.find("_circular") != string::npos;
            if (circle) ++r.stage.st.writtenCircular; else ++r.stage.st.writtenLinear;
            if (circle && c.closed && c.pathN) {
                const size_t n = text.size();                 // as it was before its ends were closed
                const string s = row.lenBefore <= n ? text.substr(0, row.lenBefore) : text + text.substr(0, std::min(n, row.lenBefore - n));
                const vector<uint64_t> walk = walkOf(s, c.pathN, r.graph);
                p2::ClosureResult again = p2::closeWalk(s, walk, r.graph);
                // The way that closes the circle may be one that the reads chose (closureRoutes): what the graph says at the ends must agree.
                if (!walk.empty() && again.outLast == c.outLast && again.inFirst == c.inFirst && again.alts == c.alts) {
                    p2::lookForTurns(again, walk, r.graph);
                    c.turn = again.turn;
                    c.turnAt = again.turnAt;
                    c.neighbours = again.neighbours;
                } else std::fprintf(stderr, "[late-steps] %s: its walk through the graph was not found again, the circle keeps its name\n", v[0].c_str());
            }
            r.stage.rows.push_back(std::move(row));
        }
    }

    // ---- the edit table; single weak letters are rows of their own until the end
    if (there(dir + "/p2_edits.tsv")) {
        std::ifstream f = file(dir + "/p2_edits.tsv");
        string l;
        std::getline(f, l);
        while (std::getline(f, l)) {
            const vector<string> v = fields(l);
            const size_t piece = byName.at(v.at(0));
            if (v.at(1) == "R3" || v[1] == "F5") {
                p2::EditRow e;
                e.piece = piece; e.feature = v[1]; e.operation = v.at(2);
                e.start = std::stoul(v.at(3)); e.end = std::stoul(v.at(4)); e.bases = std::stoul(v.at(5));
                r.stage.edits.push_back(e);
                continue;
            }
            r.placed.editRows.push_back(l.substr(v[0].size() + 1));
            r.placed.editPieces.push_back(piece);
        }
    }
    for (size_t i = 0; i < contigs; ++i) {
        const size_t n = weak[i].size();
        size_t left = 0, right = n;
        while (left < n && weak[i][left]) ++left;
        while (right > left && weak[i][right - 1]) --right;
        for (size_t k = 0; k < n; ++k)
            if (weak[i][k]) {
                r.placed.editRows.push_back(string(k < left || k >= right ? "weak-end" : "weak") + "\t-\t" + std::to_string(k) + "\t" + std::to_string(k + 1) + "\t1");
                r.placed.editPieces.push_back(pieceOf[i]);
            }
    }

    // ---- the order of the file: chromosome, plasmids by group, other plasmids, the rest (assembler.cpp, blockOf)
    vector<string> tagWas = r.tags;                           // the spike-in got its name after the ordering
    for (const p2::RecordRow& row : r.stage.rows) if (row.spikein && !row.oldTag.empty()) tagWas[r.pieces[row.piece].scaffold] = row.oldTag;
    const auto group = [](const string& t) { return t.compare(0, 6, "_plas_") == 0 && t.size() > 6 && t[6] >= '0' && t[6] <= '9' ? std::stoul(t.substr(6)) : 0UL; };
    for (const string& t : tagWas) r.groups = std::max(r.groups, static_cast<size_t>(group(t)));
    for (const string& t : tagWas) r.blocks.push_back(t.compare(0, 4, "_chr") == 0 ? 0 : group(t) ? group(t) : t.compare(0, 5, "_plas") == 0 ? r.groups + 1 : r.groups + 2);
    size_t laidOut = 0;                                       // scaffolds of a layout come first, in the order of the genome
    if (model) for (size_t s = 0; s + 1 < r.scaffolds.size() && r.blocks[s + 1] == 0; ++s) if (r.scaffolds[s].size() < r.scaffolds[s + 1].size()) laidOut = s + 2;
    for (size_t s = 0; s < r.scaffolds.size(); ++s) {
        r.phases.push_back(s < laidOut ? 0 : 1);
        if (s && r.blocks[s] < r.blocks[s - 1]) throw std::runtime_error("the records do not stand in the order of TesserACT: " + scaffoldNames.at(s));
    }
    return r;
}

string named(size_t i, const string& text, double depth, const string& tag) {
    char n[256];
    std::snprintf(n, sizeof(n), "NODE_%zu_length_%zu_cov_%.4f%s", i, text.size(), depth, tag.c_str());
    return n;
}
void must(bool good, const string& error) { if (!good) throw std::runtime_error(error); }

// As assembler.cpp writes them.
void write(Run& r, const string& dir) {
    string error;
    vector<string> scaffoldNames, texts = r.scaffolds;
    bool gaps = false;
    for (size_t s = 0; s < texts.size(); ++s) {
        scaffoldNames.push_back(named(s + 1, texts[s], r.covs[s], r.tags[s]));
        gaps = gaps || texts[s].find('N') != string::npos;
        certainty::applyMask(texts[s], scaffoldNames[s], r.judged, r.uncertain, s, 0, nullptr);
    }
    if (gaps) must(writeFasta(dir + "/scaffolds.fasta", texts, scaffoldNames, 80, error), error);

    vector<size_t> live;
    for (size_t i = 0; i < r.pieces.size(); ++i) {
        if (r.pieces[i].drop) continue;
        live.push_back(i);
        r.pieces[i].name = named(live.size(), r.pieces[i].seq, r.pieces[i].cov, r.pieces[i].tag);
    }
    vector<vector<char>> weak(r.pieces.size()), weakEnd(r.pieces.size());
    for (const size_t i : live) { weak[i].assign(r.pieces[i].seq.size(), 0); weakEnd[i] = weak[i]; }
    vector<string> rows = p2::formatEditRows(r.stage, r.pieces), atEnds, others;
    vector<std::pair<size_t, vector<string>>> tips;
    for (size_t i = 0; i < r.placed.editRows.size(); ++i) {
        const size_t piece = r.placed.editPieces[i];
        const vector<string> v = fields(r.placed.editRows[i]);
        if (v[0] == "weak" || v[0] == "weak-end") (v[0] == "weak" ? weak : weakEnd)[piece].at(std::stoul(v.at(2))) = 1;
        else if (v[0] == "tips_lowercase") tips.push_back({piece, v});
        else (v[0] == "OP" || v[0] == "SL" || v[0] == "MO" ? rows : others).push_back(r.pieces[piece].name + "\t" + r.placed.editRows[i]);
    }
    for (const size_t i : live) {                             // an end that was joined is none
        const size_t n = weak[i].size();
        size_t left = 0, right = n;
        while (left < n && (weak[i][left] || weakEnd[i][left])) ++left;
        while (right > left && (weak[i][right - 1] || weakEnd[i][right - 1])) --right;
        for (size_t k = 0; k < n; ++k) if (weakEnd[i][k] && (k < left || k >= right)) weak[i][k] = 1;
    }
    std::stable_sort(tips.begin(), tips.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    for (const auto& t : tips) {
        const size_t from = std::stoul(t.second.at(2)), to = std::stoul(t.second.at(3)), n = r.pieces[t.first].seq.size();
        if (from != 0 && to != n) continue;
        const bool left = from == 0 && (to != n || t.second[1] == "lowercase_left");                     // the contig may have been turned
        atEnds.push_back(r.pieces[t.first].name + "\ttips_lowercase\t" + (left ? "lowercase_left" : "lowercase_right") + "\t" + t.second[2] + "\t" + t.second[3] + "\t" + t.second.at(4));
    }
    rows.insert(rows.end(), atEnds.begin(), atEnds.end());
    rows.insert(rows.end(), others.begin(), others.end());
    must(p2::writeEditLog(dir + "/p2_edits.tsv", rows, error), error);

    vector<string> names;
    texts.clear();
    rows.clear();
    for (const size_t i : live) {
        const EmitPiece& p = r.pieces[i];
        string t = p.seq;
        for (size_t k = 0; k < t.size(); ++k) if (weak[i][k]) t[k] = static_cast<char>(t[k] - 'A' + 'a');
        certainty::applyMask(t, p.name, r.judged, r.uncertain, p.scaffold, p.objBegin + p.cutFrontSeq.size(), &rows);
        names.push_back(p.name);
        texts.push_back(std::move(t));
    }
    for (const late::Piece& p : r.behind) { names.push_back(named(names.size() + 1, p.text, p.depth, "_short")); texts.push_back(p.text); }
    must(writeFasta(dir + "/contigs.fasta", texts, names, 80, error), error);
    if (r.certain || !rows.empty()) {                         // letters may be left open here for the first time
        std::ofstream o(dir + "/base_certainty.tsv");
        o << certainty::tableHeader() << '\n';
        for (const string& x : rows) o << x << '\n';
        must(static_cast<bool>(o.flush()), "cannot write " + dir + "/base_certainty.tsv");
    }
    if (r.replicons) must(p2::writeRepliconsTsv(dir + "/replicons.tsv", r.stage, r.pieces, error), error);
    AgpGfaStats st;
    if (gaps) must(writeAgpV2(dir + "/scaffolds.agp", r.scaffolds, scaffoldNames, r.pieces, r.gapEvidence, st, error), error);
    size_t segments = 0, links = 0;
    must(writeGfa(dir + "/assembly_graph.gfa", r.graph, contigPathsV2(r.scaffolds, r.paths, r.graph, r.pieces, st), segments, links, error), error);
}

}  // namespace

int main(int argc, char** argv) {
    const bool rewrite = argc > 1 && string(argv[argc - 1]) == "--rewrite";
    if (rewrite) --argc;
    if (argc < 5 || argc > 6) {
        std::fprintf(stderr, "usage: late-steps RUN READS_1 READS_2 OUT [THREADS] [--rewrite]\n"
                             "  TESSERACT_MOSAIC, TESSERACT_SECOND_LAYER, TESSERACT_RING_PROOF: 0 off, 1 act (default here), 2 log only\n"
                             "  --rewrite: write the files anew even when nothing changes, instead of copies (a test of the reader)\n");
        return 2;
    }
    rules::apply();
    for (const char* v : {"TESSERACT_MOSAIC", "TESSERACT_SECOND_LAYER", "TESSERACT_RING_PROOF"}) setenv(v, "1", 0);
    try {
        const string in = argv[1], out = argv[4];
        if (there(out) && !std::filesystem::is_empty(out)) throw std::runtime_error(out + " holds files already");
        const late::Modes modes = late::modes();
        Run r = readRun(in);
        oneplace::Records rec;
        rec.pieces = &r.pieces; rec.scaffolds = &r.scaffolds; rec.tags = &r.tags; rec.covs = &r.covs; rec.paths = &r.paths;
        rec.blocks = &r.blocks; rec.phases = &r.phases; rec.groups = r.groups; rec.graph = &r.graph;
        rec.recordStage = r.replicons ? &r.stage : nullptr;
        rec.uncertain = &r.uncertain;
        rec.judged = &r.judged;
        late::Task t;
        t.records = &rec;
        t.placed = &r.placed;
        t.behind = &r.behind;
        t.libraries = {{argv[2], argv[3], false}};
        t.threads = argc > 5 ? std::max(1, std::stoi(argv[5])) : 4;
        t.least = r.least;
        t.pieces = r.addPieces;
        t.pairs = r.pairs;
        const late::Done d = late::run(t, modes);
        std::filesystem::create_directories(out);
        if (d.wrote() || rewrite) write(r, out);
        else for (const char* f : {"contigs.fasta", "scaffolds.fasta", "scaffolds.agp", "assembly_graph.gfa", "base_certainty.tsv", "replicons.tsv", "p2_edits.tsv"})
            if (there(in + "/" + f)) std::filesystem::copy_file(in + "/" + f, out + "/" + f);
        std::fprintf(stderr, "[late-steps] opened=%zu rewritten=%zu joins=%zu links=%zu circles_taken_back=%zu%s\n", d.opened.opened, d.opened.rewritten, d.layer.joins, d.layer.links, d.circles,
                     d.wrote() ? "" : " nothing changed, the files are copies");
    } catch (const std::exception& e) {
        std::fprintf(stderr, "late-steps: %s\n", e.what());
        return 1;
    }
    return 0;
}
