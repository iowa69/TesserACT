// Every molecule its own copy of a shared piece (src/meta/own_copy.h) on a finished run, as a program of its own.
//
//   own-copy RUN READS_1 READS_2 OUT [THREADS]
//
// RUN: folder of a finished TesserACT run (contigs.fasta, assembly_graph.gfa, base_certainty.tsv for the letters under the N, replicons.tsv for
//   the records that are one turn of a circle nobody proved). Writes
//   OUT.contigs.fasta   the contigs with their copies; letters that the run wrote as N stay N
//   OUT.copies.tsv      every copy: contig, end, letters written, letters the piece has, the walk, the open letters, the 2k letters before it
//                       and the copy, read outward
//   OUT.open.tsv        a row of base_certainty.tsv for every letter that a copy leaves open
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "base_certainty.h"
#include "own_copy.h"

using namespace ts;
using std::string;
using std::vector;

namespace {

std::ifstream file(const string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot read " + path);
    return f;
}
UnitigGraph readGraph(const string& path) {
    UnitigGraph g;
    std::ifstream f = file(path);
    struct L { uint32_t a, ea, b, eb; };
    vector<L> links;
    int k = 0;
    for (string l; std::getline(f, l);) {
        std::istringstream s(l);
        string t;
        s >> t;
        if (t == "S") {
            size_t u; string q, x;
            s >> u >> q;
            if (g.nodes.size() <= u) { const size_t had = g.nodes.size(); g.nodes.resize(u + 1); for (size_t i = had; i <= u; ++i) g.nodes[i].deleted = true; }
            g.nodes[u].seq = q;
            g.nodes[u].deleted = false;
            while (s >> x) if (x.compare(0, 5, "dp:f:") == 0) g.nodes[u].coverage = std::stod(x.substr(5));
        } else if (t == "L") {
            uint32_t a, b; string oa, ob, o;
            s >> a >> oa >> b >> ob >> o;
            links.push_back({a, oa == "+" ? 1u : 0u, b, ob == "+" ? 0u : 1u});
            k = std::stoi(o) + 1;
        }
    }
    g.setK(k);
    auto add = [&](uint32_t a, uint32_t ea, uint32_t b, uint32_t eb) {
        Link x;
        x.to = b;
        x.toEnd = static_cast<uint8_t>(eb);
        auto& e = g.nodes[a].ends[ea];
        if (std::find(e.begin(), e.end(), x) == e.end()) e.push_back(x);
    };
    for (const L& x : links) { add(x.a, x.ea, x.b, x.eb); add(x.b, x.eb, x.a, x.ea); }
    return g;
}

}  // namespace

int main(int argc, char** argv) try {
    if (argc < 5) { std::fprintf(stderr, "own-copy RUN READS_1 READS_2 OUT [THREADS]\n"); return 2; }
    const string dir = argv[1], out = argv[4];
    const int threads = argc > 5 ? std::max(1, std::atoi(argv[5])) : 1;
    const UnitigGraph g = readGraph(dir + "/assembly_graph.gfa");
    vector<string> names, shown;
    {
        std::ifstream f = file(dir + "/contigs.fasta");
        for (string l; std::getline(f, l);) { if (!l.empty() && l[0] == '>') { names.push_back(l.substr(1)); shown.emplace_back(); } else shown.back() += l; }
    }
    vector<string> contigs, shortNames, shorts;
    {
        vector<string> n, s;
        for (size_t i = 0; i < names.size(); ++i) {
            const bool piece = names[i].size() > 6 && names[i].compare(names[i].size() - 6, 6, "_short") == 0;
            (piece ? shortNames : n).push_back(names[i]);
            (piece ? shorts : s).push_back(shown[i]);
        }
        names.swap(n);
        shown.swap(s);
    }
    contigs = shown;
    for (string& s : contigs) for (char& c : s) c = static_cast<char>(std::toupper(c));
    {
        std::map<string, size_t> number;
        for (size_t i = 0; i < names.size(); ++i) number[names[i]] = i;
        std::ifstream f(dir + "/base_certainty.tsv");
        size_t back = 0, not_ = 0;
        for (string l; std::getline(f, l);) {
            std::istringstream s(l);
            string name, at, action, letter;
            s >> name >> at >> action >> letter;
            const auto it = number.find(name);
            if (action != "masked" || it == number.end()) continue;
            string& c = contigs[it->second];
            const size_t p = std::stoul(at);
            if (p < c.size() && c[p] == 'N') { c[p] = letter[0]; ++back; } else ++not_;
        }
        std::fprintf(stderr, "letters under N: %zu known again, %zu not found\n", back, not_);
    }
    // records that were taken for a circle and are written linear (the last column of replicons.tsv is the tag they had), as in toRecords()
    const size_t k = static_cast<size_t>(g.k());
    std::set<string> circles;
    std::ifstream table(dir + "/replicons.tsv");
    for (string l; std::getline(table, l);) if (l.size() > 9 && l.compare(l.size() - 9, 9, "_circular") == 0) circles.insert(l.substr(0, l.find('\t')));
    vector<string> asked = contigs;
    size_t turns = 0;
    for (size_t i = 0; i < names.size(); ++i) {
        const bool proven = names[i].find("_circular") != string::npos, one = !proven && circles.count(names[i]) && owncopy::meets(contigs[i], k);
        if (proven || one) asked[i] = owncopy::turn(contigs[i], k);
        turns += one;
    }
    std::fprintf(stderr, "one turn of a circle that nobody proved: %zu records\n", turns);
    vector<certainty::Library> files{{argv[2], argv[3], false, nullptr}};
    certainty::hold(files);
    const owncopy::Reads reads = [&](const std::function<void(const string&, int)>& take) {
        certainty::eachPair(files, threads, 0, [&](size_t, const certainty::Read& a, const certainty::Read& b, int worker) { take(a.seq, worker); if (!b.seq.empty()) take(b.seq, worker); });
    };
    const owncopy::Result r = owncopy::run(g, asked, 2 * k, reads, threads);
    owncopy::logStats(r.stats);
    std::FILE* f = std::fopen((out + ".contigs.fasta").c_str(), "w");
    if (!f) throw std::runtime_error("cannot write " + out);
    vector<EmitPiece> pieces(names.size());
    for (size_t i = 0; i < names.size(); ++i) {
        const string text = r.contigs[i].front + shown[i] + r.contigs[i].back;
        string name = names[i];                          // NODE_1_length_5000_cov_...: the length it has now
        const size_t at = name.find("_length_"), from = at + 8;
        if (at != string::npos) name.replace(from, name.find_first_not_of("0123456789", from) - from, std::to_string(text.size()));
        std::fprintf(f, ">%s\n%s\n", name.c_str(), text.c_str());
        pieces[i].name = name;
        pieces[i].seq = shown[i];
        pieces[i].ownFront = r.contigs[i].front;
        pieces[i].ownBack = r.contigs[i].back;
    }
    vector<string> madeNames;
    for (size_t i = 0; i < r.made.size(); ++i) {
        char name[96];
        std::snprintf(name, sizeof(name), "OWN_%zu_length_%zu_cov_%.4f", i + 1, r.made[i].text.size(), r.made[i].depth);
        madeNames.emplace_back(name);
        std::fprintf(f, ">%s\n%s\n", name, r.made[i].text.c_str());
    }
    for (size_t i = 0; i < shorts.size(); ++i) std::fprintf(f, ">%s\n%s\n", shortNames[i].c_str(), shorts[i].c_str());
    std::fclose(f);
    f = std::fopen((out + ".copies.tsv").c_str(), "w");
    std::fprintf(f, "contig\tend\tletters\tof\twalk\topen\tbefore\tcopy\n");
    for (const owncopy::Row& w : r.rows) {
        std::fprintf(f, "%s\t%s\t%zu\t%zu\t", w.made ? ("unitig " + std::to_string(r.made[w.contig].unitig)).c_str() : names[w.contig].c_str(), w.front ? "front" : "back", w.length, w.full);
        for (size_t i = 0; i < w.walk.size(); ++i) std::fprintf(f, "%s%llu", i ? "," : "", static_cast<unsigned long long>(w.walk[i] >> 1));
        std::fprintf(f, "\t");
        for (size_t i = 0; i < w.open.size(); ++i) std::fprintf(f, "%s%u", i ? "," : "", w.open[i].at);
        string own = w.made ? g.nodes[r.made[w.contig].unitig].seq : contigs[w.contig];
        if (w.front) own = reverseComplement(own);
        std::fprintf(f, "\t%s\t%s\n", own.substr(own.size() - std::min(own.size(), 2 * static_cast<size_t>(g.k()))).c_str(), w.text.c_str());
    }
    std::fclose(f);
    f = std::fopen((out + ".open.tsv").c_str(), "w");
    std::fprintf(f, "%s\n", certainty::tableHeader());
    for (const owncopy::OpenRow& w : owncopy::openRows(r, pieces, madeNames)) std::fprintf(f, "%s\n", w.row.c_str());
    std::fclose(f);
    return 0;
} catch (const std::exception& e) { std::fprintf(stderr, "%s\n", e.what()); return 1; }
