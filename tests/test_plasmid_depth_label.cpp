// The copy number a reader takes from the output (Assembler::run on a made-up isolate: a chromosome at 40x, a
// circle of 1,675 bases at 40 copies, which DEEP_NORM thins to about 2, and one of 2,725 at 5 copies).
//   * contig names, dp:f: of the graph file and report.json say about 40 copies, not 2;
//   * bases and graph links are those of a run in which nothing else changed: the circle is whole;
//   * TESSERACT_LABEL_READS_ONLY=1 takes the constant of the carried contigs off: 5 copies read 5;
//   * TESSERACT_REPLICON_TRUE_DEPTH=1 changes no base, and at 15x the 40-copy circle is called a plasmid: on the
//     graph's depth it reads about 1.6 copies, under the bar of 1.75, and is tagged unk.
// Uses nothing but the assembler's own interface, so it also builds against the sources before the fix, where
// the first group fails with 1.8 copies.
#include "assembler.h"
#include "graph.h"
#include "test_env.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

namespace fs = std::filesystem;

namespace {
int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", what.c_str());
    if (!ok) ++failures;
}

std::string dir, r1, r2;

void makeReads(double main) {
    std::mt19937 rng(5);
    auto dna = [&](size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() % 4]; return s; };
    std::ofstream a(r1), b(r2);
    size_t n = 0;
    auto write = [&](std::ofstream& out, std::string s, int mate) {
        for (char& c : s) if (rng() % 500 == 0) c = "ACGT"[rng() % 4];
        out << "@p" << n << '/' << mate << '\n' << s << "\n+\n" << std::string(s.size(), 'F') << '\n';
    };
    auto pairs = [&](const std::string& molecule, double depth, bool circle) {
        const std::string text = circle ? molecule + molecule : molecule;
        const size_t starts = circle ? molecule.size() : molecule.size() - 450;
        const size_t count = static_cast<size_t>(depth * static_cast<double>(molecule.size()) / 300);
        for (size_t i = 0; i < count; ++i, ++n) {
            const size_t length = 300 + rng() % 150;
            std::string f = text.substr(rng() % starts, length);
            if (rng() % 2) f = ts::reverseComplement(f);
            write(a, f.substr(0, 150), 1);
            write(b, ts::reverseComplement(f.substr(f.size() - 150)), 2);
        }
    };
    pairs(dna(60000), main, false);
    pairs(dna(1675), main * 40, true);
    pairs(dna(2725), main * 5, true);
}

struct Run {
    std::map<size_t, double> name, graph;   // depth by length: contigs.fasta; segments without their overlap
    std::vector<std::string> bases, links;
    std::string json;
    std::map<size_t, std::string> title;
};

Run assemble(const std::string& tag) {
    ts::AssemblyOptions opt;
    ts::Library lib; lib.r1 = r1; lib.r2 = r2;
    opt.libraries.push_back(lib);
    opt.outDir = dir + "/" + tag;
    opt.kValues = {21, 55, 77};
    opt.threads = 2;
    opt.verbose = false;
    opt.emitHtml = false;
    ts::Assembler assembler(std::move(opt));
    std::string error;
    check(assembler.run(error), tag + ": the run ends well " + error);
    Run out;
    std::string line;
    std::ifstream f(dir + "/" + tag + "/contigs.fasta");
    while (std::getline(f, line)) {
        if (line[0] == '>') {
            const size_t at = line.find("_length_"), cov = line.find("_cov_");
            out.name[std::stoul(line.substr(at + 8))] = std::stod(line.substr(cov + 5));
            out.title[std::stoul(line.substr(at + 8))] = line;
        } else {
            out.bases.push_back(line);
        }
    }
    std::ifstream g(dir + "/" + tag + "/assembly_graph.gfa");
    while (std::getline(g, line)) {
        if (line[0] == 'L') out.links.push_back(line);
        if (line[0] != 'S') continue;
        std::stringstream s(line);
        std::string x, id, seq, ln, dp;
        s >> x >> id >> seq >> ln >> dp;
        out.graph[seq.size() - 76] = std::stod(dp.substr(5));
    }
    std::stringstream j;
    j << std::ifstream(dir + "/" + tag + "/report.json").rdbuf();
    out.json = j.str();
    return out;
}

double copies(const std::map<size_t, double>& depth, size_t length) {
    const auto it = depth.find(length);
    if (it == depth.end() || depth.rbegin()->first < 10000) return 0;
    return it->second / depth.rbegin()->second;       // the longest is the chromosome
}
bool near(double x, double truth, double share) { return std::fabs(x / truth - 1) <= share; }
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    dir = (fs::temp_directory_path() / ("plasmid-depth-label-" + std::to_string(getpid()))).string();
    fs::create_directories(dir);
    r1 = dir + "/r1.fq"; r2 = dir + "/r2.fq";
    makeReads(40);
    setenv("TESSERACT_P2_CIRC", "verify", 1);

    const Run whole = assemble("all-reads");          // nothing left out
    setenv("TESSERACT_DEEP_NORM", "30", 1);
    setenv("TESSERACT_DEEP_NORM_MATE", "both", 1);
    const Run a = assemble("thinned");
    check(a.name.count(1675) == 1, "the circle is one whole contig");
    const double said = copies(a.name, 1675);
    check(near(said, 40, 0.2), "contig name: " + std::to_string(said) + " copies of 40");
    const double inGraph = copies(a.graph, 1675);
    check(near(inGraph, 40, 0.2), "dp:f: of the graph: " + std::to_string(inGraph) + " copies of 40");
    char want[64];
    std::snprintf(want, sizeof want, "\"coverage\":%.4f", a.name.count(1675) ? a.name.at(1675) : -1.0);
    check(a.json.find(want) != std::string::npos, std::string("report.json has the same number, ") + want);
    for (const auto& x : whole.name)
        if (x.first != 1675) check(a.name.count(x.first) && a.name.at(x.first) == x.second,
                                   "nothing left out of it, same name: length " + std::to_string(x.first));

    setenv("TESSERACT_LABEL_READS_ONLY", "1", 1);
    const Run b = assemble("reads-only");
    check(near(copies(b.name, 2725), 5, 0.1), "reads only: " + std::to_string(copies(b.name, 2725)) + " copies of 5");
    check(near(copies(b.name, 1675), 40, 0.1), "reads only: " + std::to_string(copies(b.name, 1675)) + " copies of 40");
    setenv("TESSERACT_REPLICON_TRUE_DEPTH", "1", 1);
    const Run d = assemble("replicon");
    auto sorted = [](std::vector<std::string> v) { std::sort(v.begin(), v.end()); return v; };
    check(b.bases == a.bases && b.links == a.links, "reads only: same bases, same links");
    check(sorted(d.bases) == sorted(a.bases) && d.links == a.links, "plasmid call on the true depth: same bases, same links");

    makeReads(15);
    unsetenv("TESSERACT_LABEL_READS_ONLY");
    const Run thin = assemble("thin");
    const std::string title = thin.title.count(1675) ? thin.title.at(1675) : "missing";
    check(title.find("_plas_circular") != std::string::npos, "15x, plasmid call on the true depth: " + title);
    check(near(copies(thin.name, 1675), 40, 0.3), "15x: " + std::to_string(copies(thin.name, 1675)) + " copies of 40");

    fs::remove_all(dir);
    std::printf("test_plasmid_depth_label: %d checks, %d failed\n", checks, failures);
    return failures ? 1 : 0;
}
