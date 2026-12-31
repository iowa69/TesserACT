// The second layer (src/isolate/second_layer.h) on a finished run, as a program of its own.
//
//   second-layer RUN READS_1 READS_2 OUT [THREADS] [--said FILE] [--without PART]...
//
// RUN: folder of a finished TesserACT run (contigs.fasta, assembly_graph.gfa, ends.tsv). Writes
//   OUT.contigs.fasta   the contigs with the joins; a contig that is not joined keeps its record. Without a join a copy of the file
//   OUT.joins.tsv       every join and link (second_layer_join.h), the ends as NAME:L and NAME:R
//   OUT.log             what was learned, and a line for every place that a solver named
// The scaffolds with their links are the engine's business. --said FILE keeps what the three solvers said, and takes it from there when the
// file exists (development: the vote alone takes seconds). --without letters|thin leaves out that part (secondlayer::Care).
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "second_layer.h"

using namespace ts;
using secondlayer::Join;
using std::string;
using std::vector;

namespace {

struct Run {
    vector<string> names, texts;                     // contigs as written; a mark of doubt is a letter in lower case
    vector<char> closed;
    size_t width = 0;
    oneplace::Graph graph;
};
std::ifstream file(const string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot read " + path);
    return f;
}
Run readRun(const string& dir) {
    Run r;
    std::ifstream f = file(dir + "/contigs.fasta");
    for (string l; std::getline(f, l);) {
        if (!l.empty() && l[0] == '>') { r.names.push_back(l.substr(1)); r.texts.emplace_back(); }
        else if (!r.texts.empty()) { r.texts.back() += l; r.width = std::max(r.width, l.size()); }
    }
    std::map<string, bool> closed;                   // circles and the spike-in have no open ends
    f = file(dir + "/ends.tsv");
    string l;
    std::getline(f, l);
    while (std::getline(f, l)) {
        std::istringstream s(l);
        string name, end, length, topology;
        s >> name >> end >> length >> topology;
        if (topology != "linear") closed[name] = true;
    }
    for (const string& n : r.names) r.closed.push_back(closed.count(n) > 0);
    f = file(dir + "/assembly_graph.gfa");
    std::map<string, int> number;
    vector<std::array<string, 4>> links;
    while (std::getline(f, l)) {
        std::istringstream s(l);
        string kind, x;
        s >> kind;
        if (kind == "S") {
            string name, seq;
            double depth = 0;
            s >> name >> seq;
            while (s >> x) if (x.compare(0, 5, "dp:f:") == 0) depth = std::stod(x.substr(5));
            number[name] = static_cast<int>(r.graph.seq.size());
            r.graph.seq.push_back(seq);
            r.graph.depth.push_back(depth);
        } else if (kind == "L") {
            std::array<string, 4> a;
            s >> a[0] >> a[1] >> a[2] >> a[3] >> x;
            r.graph.overlap = std::stoi(x);
            links.push_back(a);
        }
    }
    r.graph.out.resize(2 * r.graph.seq.size());
    auto add = [&](int a, int b) { auto& o = r.graph.out[a]; if (std::find(o.begin(), o.end(), b) == o.end()) o.push_back(b); };
    for (const auto& a : links) {
        const int x = 2 * number.at(a[0]) + (a[1] == "+" ? 0 : 1), y = 2 * number.at(a[2]) + (a[3] == "+" ? 0 : 1);
        add(x, y);
        add(y ^ 1, x ^ 1);
    }
    return r;
}

string turn(const string& s) {                       // the other strand; the marks of doubt stay
    static const string a = "ACGTNacgtn", b = "TGCANtgcan";
    string r(s.rbegin(), s.rend());
    for (char& c : r) { const size_t i = a.find(c); c = i == string::npos ? 'N' : b[i]; }
    return r;
}
void record(std::ostream& o, const string& name, const string& text, size_t width) {
    o << '>' << name << '\n';
    for (size_t i = 0; i < text.size(); i += width) o << text.substr(i, width) << '\n';
}
void writeContigs(const string& path, const Run& run, const vector<Join>& joins) {
    vector<const Join*> at(2 * run.names.size(), nullptr);
    for (const Join& j : joins) at[static_cast<size_t>(j.a)] = at[static_cast<size_t>(j.b)] = &j;
    auto across = [&](int e) { return at[static_cast<size_t>(e)]->a == e ? *at[static_cast<size_t>(e)] : secondlayer::turned(*at[static_cast<size_t>(e)]); };
    vector<char> done(run.names.size(), 0);
    std::ofstream o(path);
    for (size_t c = 0; c < run.names.size(); ++c) {
        if (done[c]) continue;
        int e = static_cast<int>(2 * c);             // to the left end of the row
        while (at[static_cast<size_t>(e)]) e = across(e).b ^ 1;
        string text = (e & 1) ? turn(run.texts[static_cast<size_t>(e >> 1)]) : run.texts[static_cast<size_t>(e >> 1)];
        size_t parts = 1;
        done[static_cast<size_t>(e >> 1)] = 1;
        for (e ^= 1; at[static_cast<size_t>(e)]; ++parts) {
            const Join j = across(e);
            const string next = (j.b & 1) ? turn(run.texts[static_cast<size_t>(j.b >> 1)]) : run.texts[static_cast<size_t>(j.b >> 1)];
            text.resize(text.size() - static_cast<size_t>(j.trimA));
            text += j.text + next.substr(static_cast<size_t>(j.trimB));
            done[static_cast<size_t>(j.b >> 1)] = 1;
            e = j.b ^ 1;
        }
        record(o, parts == 1 ? run.names[c] : "JOINED_" + std::to_string(c + 1) + "_length_" + std::to_string(text.size()) + "_parts_" + std::to_string(parts), text, run.width);
    }
    if (!o.flush()) throw std::runtime_error("cannot write " + path);
}

// ---- what the solvers said, on disk (development) ----
void keep(const string& path, const secondlayer::Named& n) {
    std::ofstream o(path);
    o.precision(17);
    for (int k = 0; k < secondlayer::kSolvers; ++k) {
        if (!n.by[k].idle.empty()) o << "idle\t" << k << '\t' << n.by[k].idle << '\n';
        for (const string& l : n.by[k].log) o << "log\t" << k << '\t' << l << '\n';
        for (const auto* list : {&n.by[k].joins, &n.by[k].links})
            for (const Join& j : *list)
                o << "join\t" << k << '\t' << j.a << '\t' << j.b << '\t' << j.gap << '\t' << j.trimA << '\t' << j.trimB << '\t' << j.exact << '\t' << j.spread << '\t' << j.p << '\t' << (j.text.empty() ? "-" : j.text) << '\n';
    }
}
bool said(const string& path, secondlayer::Named& n) {
    std::ifstream f(path);
    if (!f) return false;
    for (string l; std::getline(f, l);) {
        std::istringstream s(l);
        string kind;
        int k = 0;
        s >> kind >> k;
        if (kind != "join") { s.get(); string rest; std::getline(s, rest); if (kind == "log") n.by[k].log.push_back(rest); else n.by[k].idle = rest; continue; }
        Join j;
        s >> j.a >> j.b >> j.gap >> j.trimA >> j.trimB >> j.exact >> j.spread >> j.p >> j.text;
        if (j.text == "-") j.text.clear();
        (j.exact ? n.by[k].joins : n.by[k].links).push_back(j);
    }
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    const auto start = std::chrono::steady_clock::now();
    vector<string> a;
    string saidFile;
    secondlayer::Care care;
    for (int i = 1; i < argc; ++i) {
        const string x = argv[i];
        if (x == "--said" && i + 1 < argc) saidFile = argv[++i];
        else if (x == "--without" && i + 1 < argc) {
            const string part = argv[++i];
            if (part == "letters") care.letters = false;
            else if (part == "thin") care.thin = false;
            else { a.clear(); break; }
        }
        else a.push_back(x);
    }
    if (a.size() < 4 || a.size() > 5) {
        std::fprintf(stderr, "usage: second-layer RUN READS_1 READS_2 OUT [THREADS] [--said FILE] [--without letters|thin]...\n");
        return 2;
    }
    try {
        const int threads = a.size() > 4 ? std::max(1, std::stoi(a[4])) : 4;
        const Run run = readRun(a[0]);
        const vector<certainty::Library> files{{a[1], a[2], false}};
        const auto open = [&] { return oneplace::readPairs(files); };
        vector<string> contigs = run.texts, everything;
        for (string& s : contigs) for (char& c : s) if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
        secondlayer::Named named;
        const bool known = !saidFile.empty() && said(saidFile, named);
        secondlayer::Decided d = secondlayer::solve(contigs, run.closed, run.graph, open, threads, care, &named, known);
        for (secondlayer::Growth& g : d.grown) for (const secondlayer::Lone& q : g.lone) if (q.count) g.text[static_cast<size_t>(q.at)] = 'N';
        for (Join& j : d.joins) for (const secondlayer::Lone& q : j.lone) if (q.count) j.text[static_cast<size_t>(q.at)] = 'N';   // as the engine writes them by default
        if (!saidFile.empty() && !known) keep(saidFile, named);
        const string& out = a[3];
        Run grown = run;                                      // the letters behind open ends belong to the contig that is written
        for (const secondlayer::Growth& g : d.grown) {
            string& t = grown.texts[static_cast<size_t>(g.end >> 1)];
            t = (g.end & 1) ? t + g.text : turn(g.text) + t;
        }
        if (d.joins.empty() && d.grown.empty()) {
            std::ifstream from(a[0] + "/contigs.fasta", std::ios::binary);
            std::ofstream to(out + ".contigs.fasta", std::ios::binary);
            to << from.rdbuf();
        } else writeContigs(out + ".contigs.fasta", grown, d.joins);
        std::ofstream t(out + ".joins.tsv");
        t << "kind\ta\tb\tgap\tspread\tcut_a\tcut_b\tp\ttext\treason\n";
        auto end = [&](int e) { return run.names[static_cast<size_t>(e >> 1)] + ((e & 1) ? ":R" : ":L"); };
        for (const auto* list : {&d.joins, &d.links})
            for (const Join& j : *list)
                t << (j.exact ? "join" : "link") << '\t' << end(j.a) << '\t' << end(j.b) << '\t' << j.gap << '\t' << j.spread << '\t' << j.trimA << '\t' << j.trimB << '\t' << j.p << '\t' << (j.text.empty() ? "-" : j.text) << '\t' << j.reason << '\n';
        for (const secondlayer::Growth& g : d.grown) t << "grown\t" << end(g.end) << "\t-\t" << g.text.size() << "\t0\t0\t0\t" << 1 - g.wrong << '\t' << g.text << "\tletters of one molecule " << g.lone.size() << '\n';
        std::ofstream log(out + ".log");
        if (!d.idle.empty()) log << "[second-layer] idle: " << d.idle << '\n';
        for (const string& l : d.log) log << "[second-layer] " << l << '\n';
        for (int k = 0; k < secondlayer::kSolvers; ++k) for (const string& l : named.by[k].log) log << "[second-layer] " << secondlayer::solverName(k) << ' ' << l << '\n';
        if (!t.flush() || !log.flush()) throw std::runtime_error("cannot write " + out + ".*");
        std::fprintf(stderr, "[second-layer] joins=%zu links=%zu%s%s seconds=%.0f\n", d.joins.size(), d.links.size(), d.idle.empty() ? "" : " idle: ", d.idle.c_str(), std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    } catch (const std::exception& e) {
        std::fprintf(stderr, "second-layer: %s\n", e.what());
        return 1;
    }
    return 0;
}
