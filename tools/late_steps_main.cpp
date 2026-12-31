// The late steps (src/late_steps.h) on a finished run, as a program of its own: the repair of contigs that run from one place of the genome into
// another, the second layer, and the question whether the length of a circle is proven.
//
//   late-steps RUN READS_1 READS_2 OUT [THREADS] [--rewrite]
//
// RUN: folder of a finished TesserACT run. OUT: a new folder, gets contigs.fasta, scaffolds.fasta, scaffolds.agp, assembly_graph.gfa,
// base_certainty.tsv, replicons.tsv and p2_edits.tsv as the whole assembly would have written them with the same switches. The switches are
// those of the assembly (TESSERACT_MOSAIC, TESSERACT_SECOND_LAYER, TESSERACT_LAST_LINKS, TESSERACT_RING_PROOF: 0 off, 1 act, 2 log only), but
// here all of them act unless told otherwise. TESSERACT_SECOND_COPY acts too, as in every isolate. It alone acts with TESSERACT_MOSAIC=2, which then only
// measures how long a molecule is, and the others at 0. When no step changes anything the files are copies; --rewrite writes them all the same, a test of the reader.
//
// What a finished run does not hold, and what follows:
//   * the corrected reads: the ends of new contigs are not audited, so ends.tsv, p2_self_qa.*, the reports, and the lower case of unsupported
//     bases at an end that is new are missing. Lower case at an end that stays is taken over;
//   * the walk of a circle before its ends were closed: found again in the graph. Where that fails the claim stays, and the log says so;
//   * the letters under an N in the few bases of a scaffold that the terminal trim took from its contigs: they count as open;
//   * what a corrected letter was before. Letters that TESSERACT_GENE_WITNESS or --meta chose cannot be read back: such a run is refused.
// How uncertain letters are written (N or small) is taken from the run, unless TESSERACT_SMALL_LETTERS says it.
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

#include "envflags.h"
#include "gfa.h"
#include "late_steps.h"
#include "p2_ends.h"
#include "rules.h"
#include "seqio.h"
#include "util.h"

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

// "reads A 4.42:1, gene against it 796:1", and the chance that both make, each printed short: odds within what was printed that give all three again.
void oddsOf(const vector<string>& row, certainty::Site& y) {
    double reads = 0, gene = 0;
    if (std::sscanf(row.back().c_str(), "reads %*c %lf:1, gene against it %lf:1", &reads, &gene) != 2 || reads <= 0) throw std::runtime_error("base_certainty.tsv: no odds in a row \"breaks_gene\"");
    const auto shown = [](const char* how, double x) { char t[32]; std::snprintf(t, sizeof(t), how, x); return string(t); };
    for (int step = 0; step <= 50; ++step) {
        const double turn = (step % 2 ? 1e-4 : -1e-4) * ((step + 1) / 2);
        y.readOdds = static_cast<float>(reads * (1 + turn));
        y.geneOdds = static_cast<float>(gene * (1 - turn));
        const double against = static_cast<double>(y.geneOdds) / static_cast<double>(y.readOdds);
        if (shown("%.4g", against / (1 + against)) == row.at(5) && shown("%.3g", static_cast<double>(y.readOdds)) == shown("%.3g", reads) && shown("%.3g", static_cast<double>(y.geneOdds)) == shown("%.3g", gene)) return;
    }
    y.readOdds = static_cast<float>(reads);
    y.geneOdds = static_cast<float>(gene);
}

Run readRun(const string& dir, bool asked) {                  // asked: the caller has said how uncertain letters are written
    Run r;
    vector<string> names, texts;
    fasta(dir + "/contigs.fasta", names, texts);
    string report;
    { std::ifstream f = file(dir + "/report.json"); std::stringstream s; s << f.rdbuf(); report = s.str(); }
    r.pairs = between(report, "\"r2\"", "\"fired\": ", ",}") != "1";
    const string window = between(report, "\"r3\"", "\"window\": [", "]");                    // "80, 873"
    r.stage.st.verify.windowHi = window.find(',') == string::npos ? 0 : std::stoi(window.substr(window.find(',') + 1));
    const bool model = between(report, "\"organism_model\"", "\"run\": ", ",}\n") == "true" || between(report, "\"layout\"", "\"run\": ", ",}\n") == "true";
    if (model) r.gapEvidence = "align_genus";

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

    // ---- the letters under N, and those that are small because the reads do not prove them
    struct Row { size_t contig, at; certainty::Site site; };
    vector<Row> rows;
    r.certain = there(dir + "/base_certainty.tsv");
    if (r.certain) {
        std::ifstream f = file(dir + "/base_certainty.tsv");
        string l;
        std::getline(f, l);
        vector<vector<string>> table;
        while (std::getline(f, l)) table.push_back(fields(l));
        // How the run wrote uncertain letters: small ones have names of their own, and an N for which a read speaks is only left where not all are small.
        bool little = false, open = false;
        for (const vector<string>& v : table) {
            const string& how = v.at(2);
            if (how == "strain" || how == "mixed" || how == "weighed" || how.compare(0, 5, "gene_") == 0)
                throw std::runtime_error("base_certainty.tsv names letters that were chosen by TESSERACT_GENE_WITNESS or with --meta: its rows do not hold what this program would need");
            little = little || how == "lone" || how == "guess" || how == "second_look" || how == "bridge" || how == "weak_end" || how == "breaks_gene";
            open = open || (how == "masked" && v.at(6) != "0" && (v.at(3) != "N" || (v.at(4) != "N" && v.at(8) != "0")));
        }
        const bool all = report.find("\"letters_n\"") != string::npos;       // --uncertain-letters N: every small letter is an N
        if (all && between(report, "\"metagenome\"", ": ", ",}\n") == "true") throw std::runtime_error("base_certainty.tsv is that of a run with --meta: its rows do not hold what this program would need");
        const int mode = all || (little && !open) ? 2 : little ? 1 : open ? 0 : certainty::smallLetters();
        if (!asked) {                                         // written as the run wrote them, unless the caller wants it otherwise
            setenv("TESSERACT_SMALL_LETTERS", std::to_string(mode).c_str(), 1);
            setenv("TESSERACT_ALL_N", all ? "1" : "0", 1);
        }
        for (const vector<string>& v : table) {
            const string& how = v.at(2);
            Row x;
            x.contig = contig.at(v.at(0));
            x.at = std::stoul(v.at(1));
            certainty::Site& y = x.site;
            char& letter = texts[x.contig].at(x.at);
            const bool small = weak[x.contig].at(x.at) == 1;
            y.written = v.at(3).at(0);
            y.action = how == "unseen" ? certainty::Action::Unseen : how == "agreed" || how == "kept" || how == "bridge" || how == "weak_end" ? certainty::Action::Keep : how == "doubtful" ? certainty::Action::Doubt : certainty::Action::Mask;
            y.closed = how == "agreed" || how == "kept";
            y.kept = how == "kept";
            y.again = how == "second_look";
            y.weak = how == "bridge" || (how == "masked" && v.at(4) == "NA") ? 'b' : how == "weak_end" ? 'e' : 0;       // small already, for what a step said of it; or it would be
            y.best = y.written;
            if (y.weak && v.at(4) == "NA") y.wrong = 0.75;
            else if (y.action != certainty::Action::Unseen) {
                y.best = v.at(4)[0];
                y.wrong = std::stod(v.at(5));
                y.fragments = static_cast<uint32_t>(std::stoul(v.at(6)));
                y.forWritten = static_cast<uint32_t>(std::stoul(v.at(7)));
                y.forBest = static_cast<uint32_t>(std::stoul(v.at(8)));
            }
            if (how == "breaks_gene") {                       // the letter that was taken back, and both odds
                letter = y.best = y.written;
                y.gene = 'n';
                oddsOf(v, y);
            } else if (how == "masked") {
                y.placeholder = y.written == 'N';             // nobody knew one
                letter = y.placeholder ? 'A' : y.written;
            } else if (how == "corrected") {                  // which letter stood there before is not in the files: any other one
                y.replaced = true;
                y.agree = y.forBest;
                y.chance[static_cast<size_t>(string("ACGT").find(y.best))] = static_cast<float>(1.0 - y.wrong);
                y.written = letter = y.best == 'A' ? 'C' : 'A';
            } else if (how == "guess" && certainty::lone(y)) y.action = certainty::Action::Doubt;      // another letter stood there: not one that its read alone made
            y.oneMolecule = how == "doubtful" && small && mode > 0;
            if (how == "lone" || how == "guess" || how == "second_look" || y.oneMolecule || (how == "corrected" && small))
                weak[x.contig][x.at] = 2;                     // small for its row, not for the end it stands at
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
        vector<char> found(contigs, 0);
        for (string l; std::getline(f, l);) {
            if (l.empty() || l[0] == '#') continue;
            const vector<string> v = fields(l);
            const size_t s = scaffold.at(v[0]), from = std::stoul(v.at(1)) - 1, to = std::stoul(v.at(2));
            if (v.at(4) != "W") { gap[s] = 1; continue; }
            if (gap[s]) { parts[s].push_back({from, to, -1, from, from}); gap[s] = 0; }
            Part& p = parts[s].back();
            p.end = to;
            const auto c = contig.find(v.at(5));
            if (p.own < 0 && c != contig.end() && !found[c->second] && v.at(6) == "1" && std::stoul(v.at(7)) == texts[c->second].size() && v.at(8) == "+") {
                found[c->second] = 1;
                p.own = static_cast<int>(c->second);
                p.from = from;
                p.to = to;
            }
        }
        if (std::count(found.begin(), found.end(), 1) != static_cast<long>(contigs)) throw std::runtime_error("scaffolds.agp does not hold every contig");
        vector<GapNotes> known(scaffoldNames.size());         // by the letters of the scaffold
        if (there(dir + "/gaps.tsv")) {
            std::ifstream g = file(dir + "/gaps.tsv");
            string l;
            std::getline(g, l);
            while (std::getline(g, l)) {
                const vector<string> v = fields(l);           // scaffold, start, end, component_type, gap_type, length_is, estimate, standard_deviation, repeat_contig, _segment, _length, _copies
                if (v.at(5) == "counted") continue;
                GapNote n;
                n.at = std::stoul(v.at(1)) - 1;
                n.length = std::stoul(v.at(2)) - n.at;
                n.kind = v[5] == "estimated" ? GapNote::Length::Estimated : v[5] == "unknown" ? GapNote::Length::Unknown : v[5] == "overlap" ? GapNote::Length::Overlap : GapNote::Length::Unrecorded;
                n.measured = v.at(6) != "-";
                if (n.measured) n.estimate = std::stoi(v[6]);
                if (v.at(7) != "-") n.spread = std::stod(v[7]);
                if (v.at(9) != "-") { n.repeat = std::stoi(v[9]); n.copies = std::stod(v.at(11)); }
                known[scaffold.at(v[0])].push_back(n);
            }
        }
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
                for (char& c : whole) c = c == 'N' ? 'A' : upper(c);   // a trimmed base in doubt: its letter is not in the files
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
                if (k > 0) e.gap = notesWithin(known[s], parts[s][k - 1].end, p.begin);
                for (GapNote& n : e.gap) n.at = p.begin - parts[s][k - 1].end - n.at;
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
    vector<size_t> pieceOf(contigs);                          // the contigs stand in the order of the file, the pieces in that of the scaffolds
    std::map<string, size_t> byName;
    for (size_t i = 0; i < r.pieces.size(); ++i) if (!r.pieces[i].drop) { byName[r.pieces[i].name] = i; pieceOf[contig.at(r.pieces[i].name)] = i; }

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
                    if (!again.closed && env::on("TESSERACT_RING_PROOF_ROUTES", false)) { again.closed = true; again.seq = text; }   // closed by the reads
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
            if (weak[i][k] == 1 || (weak[i][k] && (k < left || k >= right))) {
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
    giveUpHeldTwice(r.pieces, r.scaffolds, r.judged, r.uncertain);        // a run of long ago may still show them
    const vector<size_t> kept = dropEmptyScaffolds(r.pieces, r.scaffolds, r.uncertain);
    keepOnly(kept, r.scaffolds);
    keepOnly(kept, r.tags);
    keepOnly(kept, r.covs);
    keepOnly(kept, r.paths);
    keepOnly(kept, r.blocks);
    keepOnly(kept, r.phases);
    keepOnly(kept, r.judged);
    vector<string> scaffoldNames, texts = r.scaffolds;
    bool gaps = false;
    for (size_t s = 0; s < texts.size(); ++s) {
        scaffoldNames.push_back(named(s + 1, texts[s], r.covs[s], r.tags[s]));
        gaps = gaps || texts[s].find('N') != string::npos;
        certainty::applyMask(texts[s], scaffoldNames[s], r.judged, r.uncertain, s, 0, nullptr, certainty::fileLetters());
    }
    if (gaps) must(writeFasta(dir + "/scaffolds.fasta", texts, scaffoldNames, 80, error), error);

    const vector<size_t> live = oneplace::fileOrder(r.pieces, r.blocks, r.phases, &r.stage);
    vector<size_t> rank(r.pieces.size(), 0);
    for (size_t j = 0; j < live.size(); ++j) {
        rank[live[j]] = j;
        EmitPiece& p = r.pieces[live[j]];
        p.name = named(j + 1, p.seq, p.cov, p.tag);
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
    std::stable_sort(tips.begin(), tips.end(), [&](const auto& a, const auto& b) { return rank[a.first] < rank[b.first]; });
    for (const auto& t : tips) {
        const size_t from = std::stoul(t.second.at(2)), to = std::stoul(t.second.at(3)), n = r.pieces[t.first].seq.size();
        if (from != 0 && to != n) continue;
        const bool left = from == 0 && (to != n || t.second[1] == "lowercase_left");                     // the contig may have been turned
        atEnds.push_back(r.pieces[t.first].name + "\ttips_lowercase\t" + (left ? "lowercase_left" : "lowercase_right") + "\t" + t.second[2] + "\t" + t.second[3] + "\t" + t.second.at(4));
    }
    rows.insert(rows.end(), atEnds.begin(), atEnds.end());
    rows.insert(rows.end(), others.begin(), others.end());
    must(p2::writeEditLog(dir + "/p2_edits.tsv", rows, error), error);

    const vector<string> edits = std::move(rows);
    vector<string> names;
    texts.clear();
    rows.clear();
    for (const size_t i : live) {
        const EmitPiece& p = r.pieces[i];
        string t = p.seq;
        for (size_t k = 0; k < t.size(); ++k) if (weak[i][k]) t[k] = static_cast<char>(t[k] - 'A' + 'a');
        certainty::applyMask(t, p.name, r.judged, r.uncertain, p.scaffold, p.objBegin + p.cutFrontSeq.size(), &rows, certainty::fileLetters());
        names.push_back(p.name);
        texts.push_back(std::move(t));
    }
    p2::keepTipsSmall(texts, names, edits);
    for (const late::Piece& p : r.behind) { names.push_back(named(names.size() + 1, p.text, p.depth, "_short")); texts.push_back(p.text); }
    must(writeFasta(dir + "/contigs.fasta", texts, names, 80, error), error);
    if (r.certain || !rows.empty()) {                         // letters may be left open here for the first time
        std::ofstream o(dir + "/base_certainty.tsv");
        const auto taken = [](const string& x) { return x.find("\tbreaks_gene\t") != string::npos; };
        const bool genes = std::any_of(rows.begin(), rows.end(), taken);      // then every row has one field more
        o << certainty::tableHeader() << (genes ? "\treads_and_gene" : "") << '\n';
        for (const string& x : rows) o << x << (genes && !taken(x) ? "\t." : "") << '\n';
        must(static_cast<bool>(o.flush()), "cannot write " + dir + "/base_certainty.tsv");
    }
    if (r.replicons) must(p2::writeRepliconsTsv(dir + "/replicons.tsv", r.stage, r.pieces, error), error);
    AgpGfaStats st;
    if (gaps) {
        vector<GapRow> table;
        must(writeAgpV2(dir + "/scaffolds.agp", r.scaffolds, scaffoldNames, r.pieces, r.gapEvidence, st, error, 1, &table), error);
        must(writeGapTable(dir + "/gaps.tsv", table, scaffoldNames, r.pieces, r.graph, [](const string& contig, size_t, size_t) { return contig; }, error), error);
    }
    size_t segments = 0, links = 0;
    must(writeGfa(dir + "/assembly_graph.gfa", r.graph, contigPathsV2(r.scaffolds, r.paths, r.graph, r.pieces, st), segments, links, error), error);
}

}  // namespace

int main(int argc, char** argv) {
    const bool rewrite = argc > 1 && string(argv[argc - 1]) == "--rewrite";
    if (rewrite) --argc;
    if (argc < 5 || argc > 6) {
        std::fprintf(stderr, "usage: late-steps RUN READS_1 READS_2 OUT [THREADS] [--rewrite]\n"
                             "  TESSERACT_MOSAIC, TESSERACT_SECOND_LAYER, TESSERACT_LAST_LINKS, TESSERACT_RING_PROOF: 0 off, 1 act (default here), 2 log only\n"
                             "  --rewrite: write the files anew even when nothing changes, instead of copies (a test of the reader)\n");
        return 2;
    }
    const bool asked = std::getenv("TESSERACT_SMALL_LETTERS") != nullptr;
    rules::apply();
    for (const char* v : {"TESSERACT_MOSAIC", "TESSERACT_SECOND_LAYER", "TESSERACT_LAST_LINKS", "TESSERACT_RING_PROOF"}) setenv(v, "1", 0);
    try {
        const string in = argv[1], out = argv[4];
        if (there(out) && !std::filesystem::is_empty(out)) throw std::runtime_error(out + " holds files already");
        for (const char* f : {argv[2], argv[3]}) if (!std::ifstream(f)) throw std::runtime_error(string("cannot read ") + f);
        const late::Modes modes = late::modes();
        Run r = readRun(in, asked);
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
        for (const auto& l : util::stepsLeftOut()) throw std::runtime_error(l.first + ": " + l.second);   // a copy would look like a result
        std::filesystem::create_directories(out);
        if (d.copy.wrote()) {
            string error;
            vector<string> texts;
            for (const secondcopy::Left& x : d.copy.whole) texts.push_back(x.text);
            must(writeFasta(out + "/second_copies.fasta", texts, secondcopy::names(d.copy), 80, error), error);
        }
        if (d.wrote() || rewrite) write(r, out);
        else for (const char* f : {"contigs.fasta", "scaffolds.fasta", "scaffolds.agp", "gaps.tsv", "assembly_graph.gfa", "base_certainty.tsv", "replicons.tsv", "p2_edits.tsv", "second_copies.fasta"})
            if (there(in + "/" + f)) std::filesystem::copy_file(in + "/" + f, out + "/" + f);
        std::fprintf(stderr, "[late-steps] opened=%zu rewritten=%zu joins=%zu links=%zu links_closed=%zu circles_taken_back=%zu%s\n", d.opened.opened, d.opened.rewritten, d.layer.joins, d.layer.links, d.links.joins, d.circles,
                     d.wrote() ? "" : " nothing changed, the files are copies");
    } catch (const std::exception& e) {
        std::fprintf(stderr, "late-steps: %s\n", e.what());
        return 1;
    }
    return 0;
}
