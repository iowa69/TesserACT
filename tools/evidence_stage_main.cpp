// The question at the open contig ends (src/evidence_stage.h) on a finished run, as a program of its own: what would the solver for
// ends and the evidence stage say about the ends this assembly leaves open? Nothing is written into an assembly; this is for measuring.
//
//   evidence-stage RUN READS_1 READS_2 [THREADS] [--short]  2> LOG
//
// RUN: folder of a finished TesserACT run (contigs.fasta, assembly_graph.gfa, ends.tsv). The contigs are the records of contigs.fasta
// without the short pieces written behind them (names that end in _short); --short takes these in as contigs too.
// The log has the lines of the engine: [end-solver] join|link ..., [evidence] join|link|left ..., and the summaries.
// TESSERACT_EVIDENCE_DUMP=PATH writes the contigs as they were asked about and every candidate (evidence_stage.cpp).
// TESSERACT_EVIDENCE_PRICE=N: what a wrong join costs in open ends (100 unless stated; lower = bold).
// Ends at which the engine opened a contig itself (RUN/p2_edits.tsv, feature MO) are not asked: in the engine the stage runs before
// that step. EVIDENCE_STAGE_ASK_OPENED=1 asks them all the same (for measuring what that does).
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "base_certainty.h"
#include "end_solver.h"
#include "end_state.h"
#include "envflags.h"
#include "evidence_stage.h"
#include "one_place.h"

using namespace ts;
using endstate::Decision;
using std::string;
using std::vector;

namespace {

struct Run {
    vector<string> names, texts;
    vector<char> closed;
    vector<char> opened;                 // per end: the engine opened the contig here itself (p2_edits.tsv, feature MO, open)
    oneplace::Graph graph;
};
std::ifstream file(const string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot read " + path);
    return f;
}
bool shortPiece(const string& name) { return name.size() >= 6 && name.compare(name.size() - 6, 6, "_short") == 0; }
Run readRun(const string& dir, bool withShort) {
    Run r;
    std::ifstream f = file(dir + "/contigs.fasta");
    bool take = false;
    for (string l; std::getline(f, l);) {
        if (!l.empty() && l[0] == '>') {
            const string name = l.substr(1, l.find_first_of(" \t") == string::npos ? string::npos : l.find_first_of(" \t") - 1);
            take = withShort || !shortPiece(name);
            if (take) { r.names.push_back(name); r.texts.emplace_back(); }
        } else if (take) r.texts.back() += l;
    }
    for (string& s : r.texts) for (char& c : s) if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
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
    // The places where the engine opened a contig itself, because it ran from one place into another (mosaic.h; in the engine that step
    // comes behind the stage): its two new ends are a statement of the engine, no thin place. They are not asked.
    r.opened.assign(2 * r.names.size(), 0);
    if (std::ifstream e{dir + "/p2_edits.tsv"}) {
        std::map<string, size_t> at;
        for (size_t i = 0; i < r.names.size(); ++i) at[r.names[i]] = i;
        while (std::getline(e, l)) {
            std::istringstream s(l);
            string name, feature, operation;
            long start = -1;
            s >> name >> feature >> operation >> start;
            const auto it = at.find(name);
            if (feature != "MO" || operation.compare(0, 5, "open:") != 0 || it == at.end()) continue;
            if (start == 0) r.opened[2 * it->second] = 1;
            else if (start == static_cast<long>(r.texts[it->second].size())) r.opened[2 * it->second + 1] = 1;
        }
    }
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
    auto add = [&](int a, int b) { auto& o = r.graph.out[static_cast<size_t>(a)]; if (std::find(o.begin(), o.end(), b) == o.end()) o.push_back(b); };
    for (const auto& a : links) {
        const int x = 2 * number.at(a[0]) + (a[1] == "+" ? 0 : 1), y = 2 * number.at(a[2]) + (a[3] == "+" ? 0 : 1);
        add(x, y);
        add(y ^ 1, x ^ 1);
    }
    return r;
}
string name(int o) { return std::to_string((o >> 1) + 1) + ((o & 1) ? "-" : "+"); }

}  // namespace

int main(int argc, char** argv) {
    vector<string> a;
    bool withShort = false;
    for (int i = 1; i < argc; ++i) {
        const string x = argv[i];
        if (x == "--short") withShort = true;
        else a.push_back(x);
    }
    if (a.size() < 3 || a.size() > 4) {
        std::fprintf(stderr, "usage: evidence-stage RUN READS_1 READS_2 [THREADS] [--short]\n");
        return 2;
    }
    try {
        const int threads = a.size() > 3 ? std::max(1, std::stoi(a[3])) : 2;
        const Run run = readRun(a[0], withShort);
        const vector<certainty::Library> files{{a[1], a[2], false}};
        const auto open = [&] { return oneplace::readPairs(files); };
        endstate::State s = endstate::makeState(run.texts, run.closed, run.graph, open, threads);
        if (evidencestage::blind(s)) {
            endstate::Learning way;
            way.shortContigs = true;
            s = endstate::makeState(run.texts, run.closed, run.graph, open, threads, way);
            std::fprintf(stderr, "[evidence] no contig long enough to teach the library: learned from the longest contigs, reach=%d\n", s.lib.reach);
        }
        endsolver::Params params;
        if (env::on("TESSERACT_END_RELATIVES", false)) params.relatives = evidencestage::price();
        endstate::Answer answer = endsolver::solve(s, threads, params);
        size_t joins = 0, links = 0;
        for (const Decision& d : answer.d) {
            if (d.kind == Decision::Open) continue;
            ++(d.kind == Decision::Join ? joins : links);
            std::fprintf(stderr, "[end-solver] %s x=%s y=%s lengths=%d,%d ", d.kind == Decision::Join ? "join" : "link", name(d.a ^ 1).c_str(), name(d.b).c_str(),
                         static_cast<int>(run.texts[static_cast<size_t>(d.a >> 1)].size()), static_cast<int>(run.texts[static_cast<size_t>(d.b >> 1)].size()));
            if (d.kind == Decision::Join) std::fprintf(stderr, "gap=%d cut=%d,%d ", endstate::between(d), d.trimA, d.trimB);
            else std::fprintf(stderr, "distance=%.0f spread=%.0f ", d.length, d.spread);
            std::fprintf(stderr, "p=%.6f why=%s\n", d.p, d.why.c_str());
        }
        std::fprintf(stderr, "[end-solver] mode=2 contigs=%zu joins=%zu links=%zu\n", run.texts.size(), joins, links);
        const int mode = evidencestage::mode();
        const evidencestage::Done done = evidencestage::ask(s, answer, mode ? mode : 2, std::getenv("EVIDENCE_STAGE_ASK_OPENED") ? vector<char>() : run.opened, threads);
        std::fprintf(stderr, "[evidence] ends that the engine opened itself (p2_edits.tsv, MO) and that are not asked: %zu\n", done.left);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "evidence-stage: %s\n", e.what());
        return 1;
    }
    return 0;
}
