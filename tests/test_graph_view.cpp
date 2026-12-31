// report_graph_view: the graph as data for report.html (no sequence, contigs placed, plasmids
// marked, nothing that could end a <script>), and the switch that leaves it out.
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <unistd.h>
#include <vector>

#include "report_graph_view.h"
#include "test_env.h"

using namespace ts;
namespace fs = std::filesystem;

namespace {
int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("  FAIL  %s\n", what.c_str()); }
}
bool has(const std::string& h, const std::string& n) { return h.find(n) != std::string::npos; }
std::size_t count(const std::string& h, const std::string& n) {
    std::size_t c = 0;
    for (std::size_t p = h.find(n); p != std::string::npos; p = h.find(n, p + n.size())) ++c;
    return c;
}
std::string dna(std::size_t n, unsigned x) {
    std::string s;
    for (std::size_t i = 0; i < n; ++i) { x = x * 1664525u + 1013904223u; s += "ACGT"[x >> 30]; }
    return s;
}
std::string rc(const std::string& s) {
    std::string o(s.rbegin(), s.rend());
    for (char& c : o) c = c == 'A' ? 'T' : c == 'T' ? 'A' : c == 'C' ? 'G' : 'C';
    return o;
}
void spit(const fs::path& p, const std::string& t) { std::ofstream(p, std::ios::binary) << t; }
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const fs::path root = fs::temp_directory_path() / ("test_graph_view_" + std::to_string(::getpid()));
    fs::create_directories(root);
    const std::string gfa = (root / "g.gfa").string();
    const std::string a = dna(4000, 1), b = dna(3000, 2), c = dna(2500, 3), ring = dna(2000, 4), piece = dna(300, 5);
    spit(gfa, "H\tVN:Z:1.0\nS\t1\t" + a + "\tdp:f:40.126\nS\t2\t" + b + "\tdp:f:41\nS\t3\t" + c + "\tKC:i:50000\nS\t4\t" + ring +
                  ring.substr(0, 126) + "\tdp:f:320\nS\t5\t" + piece + "\tdp:f:3\nL\t1\t+\t2\t-\t126M\nL\t4\t+\t4\t+\t126M\nL\t1\t+\t99\t+\t0M\n"
                  "P\tNODE_1_chr\t1+,2-\t126M\n");
    // NODE_2 has no P line and is written the other way round; the ring is written from another
    // place; the last record is a piece no contig holds, with a name that tries to end the script.
    const std::vector<std::string> names = {"NODE_1_chr", "NODE_2_unk", "NODE_3_plas_circular", "x</script>_short"};
    const std::vector<std::string> seqs = {a + rc(b), rc(c), ring.substr(700) + ring.substr(0, 700), piece};
    report_graph_view::Input in;
    in.gfaPath = gfa; in.names = &names; in.seqs = &seqs; in.highlight = {"2"};
    std::string why;
    const std::string j = report_graph_view::dataJson(in, why);
    check(why.empty() && !j.empty(), "data are made");
    check(!has(j, a.substr(100, 40)) && !has(j, ring.substr(100, 40)), "no sequence is carried");
    check(has(j, "[\"1\",4000,40.13,") && has(j, "[\"3\",2500,20,"), "length and depth, also from KC: " + j.substr(0, 200));
    check(has(j, "\"link\":[[0,0,1,1,126],[3,0,3,0,126]]"), "links with orientation; one to a missing segment is dropped");
    check(has(j, "[\"NODE_1_chr\",[0,1]]"), "a P line is taken as it is");
    check(has(j, "[\"NODE_2_unk\",[2]]"), "a contig without P line is placed by its sequence, either strand");
    check(has(j, "\"plas\":[[\"NODE_3_plas_circular\",2000,") && has(j, ",[3]]],\"mark\":[\"2\"]"), "the closed plasmid is marked and placed over its end");
    check(!has(j, "short"), "a _short record is no contig");
    check(has(j, "\"left_out\":0}"), "nothing left out");

    const std::string html = report_graph_view::render(in);
    check(count(html, "<script") == count(html, "</script>") && count(html, "</script>") == 3, "three scripts, each closed once");
    check(has(html, "PlastrDraw") && has(html, "data-view=\"contigs\"") && has(html, "data-save=\"png\""), "script and buttons are there");
    check(!has(html, "http://") || count(html, "http://") == count(html, "http://www.w3.org/"), "no address but the SVG name space");
    {
        const std::vector<std::string> bad = {"p</script><b>_plas", "NODE_2_unk", "c", "d"};
        report_graph_view::Input ib = in; ib.names = &bad;
        const std::string h = report_graph_view::render(ib);
        check(count(h, "</script>") == 3 && has(h, "p\\u003c/script\\u003e"), "a contig name cannot end the script");
    }
    setenv("TESSERACT_GRAPH_VIEW", "0", 1);
    check(report_graph_view::render(in).empty(), "TESSERACT_GRAPH_VIEW=0 leaves the section out");
    unsetenv("TESSERACT_GRAPH_VIEW");

    // Contigs that are no whole segment. HALVES: joined from the end of one segment and the beginning of another, neither holds more than half of it; ten more
    // segments hold copies of its first half. THREE: of three pieces. INSIDE: the smaller part of one segment. STRANGE: only a tenth of it is in the graph.
    {
        const std::string p1 = dna(4000, 11), p2 = dna(3000, 12), p3 = dna(5000, 13), copy = p1.substr(3480);
        std::string t = "H\tVN:Z:1.0\n";
        for (unsigned i = 0; i < 10; ++i) t += "S\tc" + std::to_string(i) + "\t" + dna(1500, 20 + i) + copy + dna(1500, 40 + i) + "\tdp:f:9\n";
        spit(root / "parts.gfa", t + "S\tp1\t" + p1 + "\tdp:f:5\nS\tp2\t" + rc(p2) + "\tdp:f:5\nS\tp3\t" + p3 + "\tdp:f:5\n");
        const std::vector<std::string> who = {"HALVES", "THREE", "INSIDE", "STRANGE"};
        const std::vector<std::string> what = {copy + dna(41, 60) + p2.substr(0, 480), p1.substr(2000, 400) + p2.substr(1000, 400) + p3.substr(2000, 400),
                                               p3.substr(1000, 700), dna(900, 61) + p3.substr(4000, 100)};
        report_graph_view::Input parts;
        parts.gfaPath = (root / "parts.gfa").string(); parts.names = &who; parts.seqs = &what;
        const std::string jp = report_graph_view::dataJson(parts, why);
        const std::string walks = jp.substr(jp.find("\"walk\""));
        check(has(walks, "[\"HALVES\",[0,11]]"), "a contig of two halves gets the segments of both, one for each half: " + walks.substr(0, 200));
        check(has(walks, "[\"THREE\",[10,11,12]]"), "a contig of three pieces is shown too");
        check(has(walks, "[\"INSIDE\",[12]]"), "a contig inside one segment gets that one");
        check(!has(walks, "STRANGE"), "a contig that is mostly not in the graph has no place there");
    }

    report_graph_view::Input none;
    check(has(report_graph_view::render(none), "--no-gfa") && count(report_graph_view::render(none), "<script") == 0, "no GFA: one line, no script");
    none.gfaPath = (root / "missing.gfa").string();
    check(has(report_graph_view::render(none), "could not be read"), "unreadable GFA: one line");
    spit(root / "empty.gfa", "H\tVN:Z:1.0\n");
    none.gfaPath = (root / "empty.gfa").string();
    check(has(report_graph_view::render(none), "is empty"), "empty graph: one line");

    std::string big;
    for (std::size_t i = 0; i < report_graph_view::kMaxSegments + 7; ++i)
        big += "S\ts" + std::to_string(i) + "\t*\tLN:i:" + std::to_string(i < 7 ? 50 : 500) + "\tdp:f:1\n";
    spit(root / "big.gfa", big);
    none.gfaPath = (root / "big.gfa").string();
    const std::string jb = report_graph_view::dataJson(none, why);
    check(has(jb, "\"left_out\":7}") && !has(jb, "\"s6\"") && has(jb, "\"s7\""), "a very large graph: the shortest stay out and are counted");

    fs::remove_all(root);
    std::printf("test_graph_view: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
