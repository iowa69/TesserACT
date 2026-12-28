// shared-flow GRAPH.gfa R1 [R2] [-t THREADS] [-o PASSES.tsv]: the step of shared_flow.h on a finished graph and its reads, without an
// assembly. Prints what it learned and one line per shared piece; -o writes the proven passes. For checking against a truth.
#include <cstdio>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "graph.h"
#include "seqio.h"
#include "shared_flow.h"

using namespace ts;

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: shared-flow GRAPH.gfa R1 [R2] [-t THREADS] [-o PASSES.tsv]\n"); return 2; }
    std::vector<std::string> files;
    std::string written;
    int threads = 8;
    for (int a = 2; a < argc; ++a) {
        const std::string x = argv[a];
        if (x == "-t" && a + 1 < argc) threads = std::stoi(argv[++a]);
        else if (x == "-o" && a + 1 < argc) written = argv[++a];
        else files.push_back(x);
    }
    UnitigGraph g;
    {
        std::ifstream f(argv[1]);
        if (!f) { std::fprintf(stderr, "cannot read %s\n", argv[1]); return 2; }
        std::set<std::tuple<uint32_t, int, uint32_t, int>> known;
        for (std::string l; std::getline(f, l);) {
            std::vector<std::string> v;
            std::istringstream s(l);
            for (std::string x; std::getline(s, x, '\t');) v.push_back(x);
            if (v.empty()) continue;
            if (v[0] == "S") {
                const size_t u = std::stoul(v.at(1));
                while (g.nodes.size() <= u) { g.nodes.emplace_back(); g.nodes.back().deleted = true; }
                Unitig& n = g.nodes[u];
                n.deleted = false;
                n.seq = v.at(2);
                for (const std::string& x : v) if (x.compare(0, 5, "dp:f:") == 0) n.coverage = std::stod(x.substr(5));
            } else if (v[0] == "L") {
                const uint32_t a = static_cast<uint32_t>(std::stoul(v.at(1))), b = static_cast<uint32_t>(std::stoul(v.at(3)));
                const int x = v.at(2) == "+" ? 1 : 0, y = v.at(4) == "+" ? 0 : 1;
                g.setK(std::stoi(v.at(5)) + 1);
                if (known.insert({a, x, b, y}).second) g.nodes.at(a).ends[x].push_back(Link{b, static_cast<uint8_t>(y)});
                if (known.insert({b, y, a, x}).second) g.nodes.at(b).ends[y].push_back(Link{a, static_cast<uint8_t>(x)});
            }
        }
    }
    std::vector<Library> libs(1);
    libs[0].r1 = files.at(0);
    if (files.size() > 1) libs[0].r2 = files[1];
    SequenceStore reads;
    std::string error;
    if (!reads.load(libs, threads, error)) { std::fprintf(stderr, "reads: %s\n", error.c_str()); return 2; }
    std::fprintf(stderr, "graph: %zu unitigs, k=%d; reads: %zu\n", g.nodes.size(), g.k(), reads.size());
    const sharedflow::Result r = sharedflow::run(g, reads, threads, stdout);
    std::printf("%s\n", sharedflow::shown(r.stats).c_str());
    if (!written.empty()) {
        FILE* o = std::fopen(written.c_str(), "w");
        if (!o) { std::fprintf(stderr, "cannot write %s\n", written.c_str()); return 2; }
        std::fprintf(o, "from\tend\tpiece\tto\tend\tln_odds\tflow\talone\tring\n");
        for (const sharedflow::Witness& w : r.passes) std::fprintf(o, "%u\t%d\t%u\t%u\t%d\t%.2f\t%.4f\t%d\t%d\n", w.from, w.fromEnd, w.piece, w.to, w.toEnd, w.logOdds, w.flow, w.alone, w.ring);
        std::fclose(o);
    }
    return 0;
}
