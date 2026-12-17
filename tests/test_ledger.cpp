// v1.8 scaffold (WP0): the decision ledger, src/ledger.{h,cpp} (TESSERACT_LEDGER).
//
//   1. Off (flag unset or 0): open() returns false, creates no file, and every call is a no-op.
//   2. On: one header line, then one row per call in call order; every row has the 27 columns
//      of the header; a value that is not known is "."; tabs and line breaks in a text
//      argument are written as spaces.
//   3. Thread safety: rows written from 8 threads are all there, whole, numbered 1..N in file
//      order.
//   4. A second open() starts a new file; close() is safe twice; calls after close() are no-ops.
//   5. A file that cannot be created turns the ledger off with a message; nothing fails.
//   7. obj_key: a stable function of the sequences (reverse-complement invariant, k-dependent,
//      independent of node ids); the 27th column carries it ("." when none).
//   8. The rule histogram of the close line, and the optional gzip of a large decisions.tsv
//      (TESSERACT_LEDGER_GZIP_BYTES): the round trip gives back the plain file.
//   6. Report-only: a hand-built graph (real k-1 overlaps, validate()) simplifies to the same
//      unitigs with the ledger on as with it off.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unistd.h>
#include <vector>
#include <zlib.h>

#include "graph.h"
#include "ledger.h"
#include "test_env.h"

using namespace ts;
namespace fs = std::filesystem;

namespace {

int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("  FAIL  %s\n", what.c_str()); }
}

std::vector<std::string> lines(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    std::vector<std::string> out;
    std::string l;
    while (std::getline(in, l)) out.push_back(l);
    return out;
}

std::vector<std::string> split(const std::string& l) {
    std::vector<std::string> f;
    size_t a = 0;
    for (;;) {
        const size_t b = l.find('\t', a);
        f.push_back(l.substr(a, b == std::string::npos ? std::string::npos : b - a));
        if (b == std::string::npos) break;
        a = b + 1;
    }
    return f;
}

std::string join(const std::vector<std::string>& f) {
    std::string s;
    for (size_t i = 0; i < f.size(); ++i) s += (i ? "\t" : "") + f[i];
    return s;
}

void off(const fs::path& dir) {
    for (const char* v : {static_cast<const char*>(nullptr), "0"}) {
        testenv::clearTesseractEnv();
        if (v) setenv("TESSERACT_LEDGER", v, 1);
        const std::string tag = v ? "TESSERACT_LEDGER=0" : "TESSERACT_LEDGER unset";
        std::string err = "x";
        check(!ledger::open(dir.string(), &err) && err.empty(), tag + ": open() returns false, no error");
        check(!ledger::enabled(), tag + ": not enabled");
        ledger::graph(127, 1, "tip", 7, 300, 4.0, 60.0, 0.066, 55.0, 1, 0, "remove", "cov<ratio*sibling");
        ledger::join(127, "pair", 1, 1, 2, 0, 14, 12, 3, 1, 0, "1:14/1", "accept", "pairs>=bar");
        ledger::note("k", "127");
        ledger::flush();
        check(ledger::rows() == 0 && ledger::path().empty(), tag + ": no rows, no path");
        check(ledger::close() == 0, tag + ": close() returns 0");
        check(!fs::exists(dir / "decisions.tsv"), tag + ": no decisions.tsv is created");
        check(fs::is_empty(dir), tag + ": the output directory is untouched");
    }
}

void rowsAndColumns(const fs::path& dir) {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_LEDGER", "1", 1);
    check(ledger::open(dir.string()), "on: open() returns true");
    check(ledger::enabled(), "on: enabled");
    check(ledger::path() == (dir / "decisions.tsv").string(), "on: path() names <outdir>/decisions.tsv");

    ledger::note("version", "1.7.0");
    ledger::graph(127, 3, "path_bulge", 1806, 254, 11.25, 96.5, 0.1166, 88.0, 1, 1, "remove", "cov<=0.2*path_min");
    ledger::graph(99, 1, "tip", 12, 180, 3.0, ledger::kNA, ledger::kNA, ledger::kNA, -1, 0, "keep", "");
    ledger::join(127, "thread", 498, 1, 1159, 0, 46.0, 17.0, 1452, 0.0, 46, "2181:46/0;2383:17/0", "accept",
                 "dominant_diagonal");
    ledger::join(127, "scaffold", 31, 1, 59, 1, 65, 7, -1, ledger::kNA, -1, "", "refuse", "runner_up\twithin\nratio");
    check(ledger::rows() == 5, "on: rows() counts the data rows");
    check(ledger::close() == 5, "on: close() returns the rows written");
    check(!ledger::enabled(), "closed: not enabled");

    const std::vector<std::string> l = lines(dir / "decisions.tsv");
    check(l.size() == 6, "file: one header and five rows");
    if (l.size() != 6) return;
    check(l[0] == ledger::header(), "file: the first line is the header");
    const std::vector<std::string> h = split(l[0]);
    check(h.size() == 27, "header: 27 columns");
    check(join(h) == "seq\ttype\tk\tround\trule\tnode\tlen_bp\tcov\tcompetitor_cov\tratio\tlocal_expected_depth\t"
                     "in_deg\tout_deg\tkind\tfrom_node\tfrom_end\tto_node\tto_end\tpairs_from\tpairs_to\t"
                     "best_rival\trival_pairs\tthread_reads\tper_source_split\tdecision\treason\tobj_key",
          "header: the documented column names, in order");
    for (size_t i = 1; i < l.size(); ++i)
        check(split(l[i]).size() == 27, "row " + std::to_string(i) + ": 27 columns");

    check(l[1] == "1\tnote\t.\t.\tversion\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t1.7.0\t.",
          "note row: key in `rule`, value in `reason`:\n    " + l[1]);
    check(l[2] == "2\tgraph\t127\t3\tpath_bulge\t1806\t254\t11.25\t96.5\t0.1166\t88\t1\t1\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t"
                  "remove\tcov<=0.2*path_min\t.",
          "graph row: every graph column filled, join columns '.':\n    " + l[2]);
    check(l[3] == "3\tgraph\t99\t1\ttip\t12\t180\t3\t.\t.\t.\t.\t0\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\tkeep\t.\t.",
          "graph row: kNA, a negative degree and an empty reason are '.':\n    " + l[3]);
    check(l[4] == "4\tjoin\t127\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\tthread\t498\t1\t1159\t0\t46\t17\t1452\t0\t46\t"
                  "2181:46/0;2383:17/0\taccept\tdominant_diagonal\t.",
          "join row: every join column filled, graph columns '.':\n    " + l[4]);
    check(l[5] == "5\tjoin\t127\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\tscaffold\t31\t1\t59\t1\t65\t7\t.\t.\t.\t.\trefuse\t"
                  "runner_up within ratio\t.",
          "join row: no rival is '.', and a tab or line break in text becomes a space:\n    " + l[5]);
}

void threads(const fs::path& dir) {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_LEDGER", "1", 1);
    setenv("TESSERACT_LEDGER_MODE", "full", 1);   // every graph row, not the bounded default
    check(ledger::open(dir.string()), "threads: open");
    const int T = 8, N = 2500;
    std::vector<std::thread> pool;
    for (int t = 0; t < T; ++t) {
        pool.emplace_back([t] {
            for (int i = 0; i < N; ++i) {
                if (i % 2 == 0) ledger::graph(127, t, "tip", i, 100 + i, 1.5, 40.0, 0.0375, 40.0, 1, 0, "remove", "t");
                else ledger::join(127, "pair", t, 1, i, 0, 5, 5, -1, ledger::kNA, 0, "", "accept", "t");
            }
        });
    }
    for (std::thread& th : pool) th.join();
    check(ledger::close() == static_cast<size_t>(T) * N, "threads: close() returns T*N rows");
    const std::vector<std::string> l = lines(dir / "decisions.tsv");
    check(l.size() == static_cast<size_t>(T) * N + 1, "threads: every row is in the file");
    bool whole = true, numbered = true;
    std::set<std::pair<int, int>> seen;
    for (size_t i = 1; i < l.size(); ++i) {
        const std::vector<std::string> f = split(l[i]);
        if (f.size() != 27) { whole = false; continue; }
        if (f[0] != std::to_string(i)) numbered = false;
        if (f[1] == "graph") seen.insert({std::atoi(f[3].c_str()), std::atoi(f[5].c_str())});       // round = thread, node = i
        else if (f[1] == "join") seen.insert({std::atoi(f[14].c_str()), std::atoi(f[16].c_str())}); // from = thread, to = i
        else whole = false;
    }
    check(whole, "threads: every row is whole (27 columns, a known type)");
    check(numbered, "threads: seq is 1..N in file order");
    check(seen.size() == static_cast<size_t>(T) * N, "threads: each (thread, i) row is there exactly once");
}

void lifecycle(const fs::path& dir, const fs::path& dir2) {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_LEDGER", "1", 1);
    check(ledger::open(dir.string()), "lifecycle: first open");
    ledger::note("a", "1");
    ledger::note("b", "2");
    // a second open without close(): the first file is finished, the second starts at 1
    check(ledger::open(dir2.string()), "lifecycle: second open while the first is open");
    check(lines(dir / "decisions.tsv").size() == 3, "lifecycle: the first file was flushed and closed (header + 2)");
    ledger::note("c", "3");
    check(ledger::rows() == 1, "lifecycle: the row count restarts");
    ledger::flush();
    check(lines(dir2 / "decisions.tsv").size() == 2, "lifecycle: flush() writes the buffered rows");
    check(ledger::close() == 1 && ledger::close() == 0, "lifecycle: close() twice is safe");
    ledger::note("d", "4");
    ledger::graph(21, 1, "tip", 1, 1, 1, 1, 1, 1, 1, 1, "remove", "after close");
    check(lines(dir2 / "decisions.tsv").size() == 2, "lifecycle: calls after close() write nothing");

    // re-open into the first directory: an older decisions.tsv is replaced, not appended to
    check(ledger::open(dir.string()), "lifecycle: re-open");
    ledger::note("e", "5");
    ledger::close();
    const std::vector<std::string> l = lines(dir / "decisions.tsv");
    check(l.size() == 2 && split(l[1])[0] == "1" && split(l[1])[4] == "e",
          "lifecycle: an older decisions.tsv is truncated");

    // the flag turned off between two runs of one process: the next open() is off
    setenv("TESSERACT_LEDGER", "0", 1);
    check(!ledger::open(dir2.string()) && !ledger::enabled(), "lifecycle: flag off at the next open() -> off");
    check(lines(dir2 / "decisions.tsv").size() == 2, "lifecycle: an off open() leaves an existing file alone");

    // a directory that does not exist: off, with a reason, and nothing fails
    setenv("TESSERACT_LEDGER", "1", 1);
    std::string err;
    std::fprintf(stderr, "  (the next warning line is expected)\n");
    check(!ledger::open((dir / "no" / "such" / "dir").string(), &err), "unwritable: open() returns false");
    check(!ledger::enabled() && err.find("decisions.tsv") != std::string::npos, "unwritable: off, and the reason names the file");
    ledger::note("f", "6");
    check(ledger::close() == 0, "unwritable: calls are no-ops");
}

// ---- 6. report-only on a hand-built graph ----------------------------------------------------

void link(UnitigGraph& g, uint32_t u, int ue, uint32_t v, int ve) {
    g.nodes[u].ends[ue].push_back({v, static_cast<uint8_t>(ve)});
    g.nodes[v].ends[ve].push_back({u, static_cast<uint8_t>(ue)});
}

// k=21: trunk X forks into Y (40x) and a weak tip T (5x); Y runs into a single-base bubble
// (arms of 2k-1 bases, 40x and 6x) that rejoins into Z; Z forks into two strong exits.
std::vector<std::pair<std::string, double>> simplified(bool& valid) {
    std::mt19937 rng(18);
    auto rnd = [&](size_t n) {
        std::string s(n, 'A');
        for (auto& c : s) c = "ACGT"[rng() & 3];
        return s;
    };
    const int k = 21;
    const size_t K1 = k - 1;
    UnitigGraph g;
    g.setK(k);
    const std::string X = rnd(1000);
    const std::string sx = X.substr(X.size() - K1);
    const std::string Y = sx + "A" + rnd(600);
    const std::string T = sx + "C" + rnd(30);
    const std::string sy = Y.substr(Y.size() - K1);
    const std::string tail = rnd(K1);
    const std::string B1 = sy + "G" + tail;
    const std::string B2 = sy + "T" + tail;
    const std::string Z = tail + rnd(700);
    const std::string sz = Z.substr(Z.size() - K1);
    const std::string E1 = sz + "A" + rnd(900);
    const std::string E2 = sz + "C" + rnd(900);
    auto add = [&](const std::string& s, double c) {
        Unitig u;
        u.seq = s;
        u.coverage = c;
        g.nodes.push_back(u);
        return static_cast<uint32_t>(g.nodes.size() - 1);
    };
    const uint32_t x = add(X, 40), y = add(Y, 40), t = add(T, 5), b1 = add(B1, 40), b2 = add(B2, 6),
                   z = add(Z, 40), e1 = add(E1, 40), e2 = add(E2, 38);
    link(g, x, 1, y, 0);
    link(g, x, 1, t, 0);
    link(g, y, 1, b1, 0);
    link(g, y, 1, b2, 0);
    link(g, b1, 1, z, 0);
    link(g, b2, 1, z, 0);
    link(g, z, 1, e1, 0);
    link(g, z, 1, e2, 0);
    valid = g.validate().empty();
    std::vector<std::pair<std::string, double>> out;
    if (!valid) return out;
    g.simplify(40.0, 100, false, 0.35, 12, nullptr, 0.0);
    valid = g.validate().empty();
    for (const Unitig& u : g.nodes)
        if (!u.deleted) out.emplace_back(u.seq, u.coverage);
    std::sort(out.begin(), out.end());
    return out;
}

void reportOnly(const fs::path& dir) {
    testenv::clearTesseractEnv();
    bool validOff = false, validOn = false;
    const auto offGraph = simplified(validOff);
    setenv("TESSERACT_LEDGER", "1", 1);
    check(ledger::open(dir.string()), "report-only: ledger open");
    const auto onGraph = simplified(validOn);
    ledger::close();
    check(validOff && validOn, "report-only: the hand-built graph is valid before and after simplify()");
    check(!offGraph.empty() && offGraph.size() < 8, "report-only: simplify() removed something");
    check(onGraph == offGraph, "report-only: the same unitigs with the ledger on as with it off");
    const std::vector<std::string> l = lines(dir / "decisions.tsv");
    check(!l.empty() && l[0] == ledger::header(), "report-only: decisions.tsv has its header");
    for (size_t i = 1; i < l.size(); ++i) check(split(l[i]).size() == 27, "report-only: row has 27 columns");
}


std::string revcomp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c;
    return r;
}

std::string randomSeq(std::mt19937& rng, size_t n) {
    std::string s;
    for (size_t i = 0; i < n; ++i) s += "ACGT"[rng() & 3];
    return s;
}

std::string readGz(const fs::path& p) {
    gzFile g = gzopen(p.string().c_str(), "rb");
    std::string out;
    if (!g) return out;
    char buf[1 << 14];
    int n;
    while ((n = gzread(g, buf, sizeof buf)) > 0) out.append(buf, static_cast<size_t>(n));
    gzclose(g);
    return out;
}

std::string slurp(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

void keys() {
    std::mt19937 rng(7);
    const int k = 31;
    const std::string u = randomSeq(rng, 300), v = randomSeq(rng, 250), w = randomSeq(rng, 300);
    const uint64_t ku = ledger::key::unitig(u, k);
    check(ku != 0, "key: a unitig key is never 0");
    check(ku == ledger::key::unitig(u, k), "key: deterministic");
    check(ku == ledger::key::unitig(revcomp(u), k), "key: a unitig and its reverse complement have one key");
    check(ku != ledger::key::unitig(w, k), "key: different sequences, different keys");
    check(ku != ledger::key::unitig(u, k + 2), "key: the rung is part of the key");
    // only the two end k-mers count: the middle of the unitig may differ (an arm of a bubble keeps its ends)
    std::string mid = u;
    mid[150] = mid[150] == 'A' ? 'C' : 'A';
    check(ku == ledger::key::unitig(mid, k), "key: depends on the end k-mers only");
    std::string end = u;
    end[3] = end[3] == 'A' ? 'C' : 'A';
    check(ku != ledger::key::unitig(end, k), "key: a change inside an end k-mer changes the key");
    // a pinned value: a change of the hash would silently break every label file made from earlier ledgers
    check(ledger::key::kmer("ACGTACGTACGTACGTACGTACGTACGTACG") == ledger::key::kmer(revcomp("ACGTACGTACGTACGTACGTACGTACGTACG")),
          "key: a k-mer and its reverse complement hash alike");
    check(ledger::key::kmer("ACGTACGTACGTACGTACGTACGTACGTACG") == 13260347846598655029ull &&
              ledger::key::unitig("ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT", 11) == 12623442508350213981ull,
          "key: pinned values (a change of the hash would orphan every earlier label file)");
    // joins
    const uint64_t kj = ledger::key::join(u, 1, v, 0, k);
    check(kj != 0 && kj == ledger::key::join(u, 1, v, 0, k), "key: a join key is deterministic");
    check(kj == ledger::key::join(revcomp(v), 1, revcomp(u), 0, k), "key: a join and its reverse complement have one key");
    check(kj == ledger::key::join(v, 0, u, 1, k), "key: the order of the two ends does not matter");
    check(kj != ledger::key::join(u, 1, w, 0, k), "key: a different partner, a different key");
    check(kj != ledger::key::join(u, 0, v, 0, k), "key: a different end of the same unitig, a different key");
    check(kj != ledger::key::join(u, 1, v, 0, k + 2), "key: the rung is part of a join key");
    check(kj != ledger::key::unitig(u, k), "key: a join key is not a unitig key");
    // a short unitig (shorter than k) is hashed whole
    check(ledger::key::unitig("ACGTACGT", 31) != 0, "key: a unitig shorter than k still has a key");
    // gap flanks
    check(ledger::key::flanks(u.substr(0, k), v.substr(0, k), k) == ledger::key::flanks(v.substr(0, k), u.substr(0, k), k),
          "key: gap flanks are order-free");
}

void keyColumnAndOutput(const fs::path& dir) {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_LEDGER", "1", 1);
    setenv("TESSERACT_LEDGER_MODE", "full", 1);
    check(ledger::open(dir.string()), "output: open");
    ledger::graph(31, 1, "tip", 5, 100, 2.0, 40.0, 0.05, 40.0, 1, 0, "remove", "cov<ratio*sibling", 12345678901234567ull);
    ledger::graph(31, 1, "tip", 6, 100, 2.0, 40.0, 0.05, 40.0, 1, 0, "remove", "cov<ratio*sibling");
    ledger::graph(31, 2, "tip", 7, 100, 30.0, 40.0, 0.75, 40.0, 1, 0, "keep", "");
    ledger::graph(31, 2, "bubble", 8, 100, 2.0, 40.0, 0.05, 40.0, 1, 1, "remove", "loser<=cap", 99);
    ledger::join(31, "pair", 1, 1, 2, 0, 14, 12, -1, ledger::kNA, -1, "", "accept", "mutual_best", 777);
    ledger::join(31, "pair", 3, 1, 4, 0, 2, 1, -1, ledger::kNA, -1, "", "refuse", "below_bar");
    ledger::join(31, "scaffold", 5, 1, 6, 0, 9, 9, -1, ledger::kNA, -1, "", "accept", "mutual_best", 778);
    ledger::note("k", "31");
    check(ledger::close() == 8, "output: rows written");
    const std::vector<std::string> l = lines(dir / "decisions.tsv");
    check(l.size() == 9 && split(l[1])[26] == "12345678901234567", "column: a graph row carries its obj_key in decimal");
    check(split(l[2])[26] == ".", "column: no key is '.'");
    check(split(l[5])[26] == "777" && split(l[6])[26] == ".", "column: a join row carries its key, or '.'");
    check(split(l[8])[26] == ".", "column: a note row has none");
    const ledger::Closed& c = ledger::lastClosed();
    check(c.rows == 8 && c.path == (dir / "decisions.tsv").string() && !c.gzipped, "close: lastClosed names the plain file");
    check(c.histogram == "tip=keep:1,remove:2 join/pair=accept:1,refuse:1 bubble=remove:1 join/scaffold=accept:1",
          "close: the rule histogram, busiest rules first, ties in name order: '" + c.histogram + "'");
    const std::string plain = slurp(dir / "decisions.tsv");

    // gzip: above the cap the plain file is replaced by decisions.tsv.gz with the same content
    for (int pass = 0; pass < 3; ++pass) {
        const fs::path d2 = dir / ("gz" + std::to_string(pass));
        fs::create_directories(d2);
        if (pass == 0) setenv("TESSERACT_LEDGER_GZIP_BYTES", "100", 1);
        else if (pass == 1) setenv("TESSERACT_LEDGER_GZIP_BYTES", "100000000", 1);
        else unsetenv("TESSERACT_LEDGER_GZIP_BYTES");
        std::ofstream(d2 / "decisions.tsv.gz") << "stale";
        check(ledger::open(d2.string()), "gzip: open");
        check(!fs::exists(d2 / "decisions.tsv.gz"), "gzip: an older decisions.tsv.gz is removed at open");
        ledger::graph(31, 1, "tip", 5, 100, 2.0, 40.0, 0.05, 40.0, 1, 0, "remove", "cov<ratio*sibling", 12345678901234567ull);
        ledger::graph(31, 1, "tip", 6, 100, 2.0, 40.0, 0.05, 40.0, 1, 0, "remove", "cov<ratio*sibling");
        ledger::graph(31, 2, "tip", 7, 100, 30.0, 40.0, 0.75, 40.0, 1, 0, "keep", "");
        ledger::graph(31, 2, "bubble", 8, 100, 2.0, 40.0, 0.05, 40.0, 1, 1, "remove", "loser<=cap", 99);
        ledger::join(31, "pair", 1, 1, 2, 0, 14, 12, -1, ledger::kNA, -1, "", "accept", "mutual_best", 777);
        ledger::join(31, "pair", 3, 1, 4, 0, 2, 1, -1, ledger::kNA, -1, "", "refuse", "below_bar");
        ledger::join(31, "scaffold", 5, 1, 6, 0, 9, 9, -1, ledger::kNA, -1, "", "accept", "mutual_best", 778);
        ledger::note("k", "31");
        ledger::close();
        const ledger::Closed& g = ledger::lastClosed();
        if (pass == 0) {
            check(g.gzipped && g.path == (d2 / "decisions.tsv.gz").string() && fs::exists(d2 / "decisions.tsv.gz") &&
                      !fs::exists(d2 / "decisions.tsv"),
                  "gzip: above the cap the file is decisions.tsv.gz and the plain file is gone");
            check(readGz(d2 / "decisions.tsv.gz") == plain, "gzip: the round trip gives back exactly the plain file");
            check(g.bytes == fs::file_size(d2 / "decisions.tsv.gz") && g.bytes > 0, "gzip: lastClosed reports the compressed size");
        } else {
            check(!g.gzipped && fs::exists(d2 / "decisions.tsv") && !fs::exists(d2 / "decisions.tsv.gz"),
                  std::string("gzip: ") + (pass == 1 ? "below the cap" : "with no cap") + " the plain file stays");
            check(slurp(d2 / "decisions.tsv") == plain, "gzip: and its content is the same");
        }
        check(fs::exists(d2 / "decisions.summary.tsv"), "gzip: the summary file is never compressed");
    }
    // the 'truncated' note row written at close() has all 27 columns too
    {
        const fs::path d3 = dir / "trunc";
        fs::create_directories(d3);
        unsetenv("TESSERACT_LEDGER_MODE");
        setenv("TESSERACT_LEDGER_MAX_ROWS", "2", 1);
        check(ledger::open(d3.string()), "trunc: open");
        for (int i = 0; i < 6; ++i)
            ledger::graph(31, 1, "tip", i, 100, 30.0, 40.0, 0.75, 40.0, 1, 0, "keep", "");
        ledger::close();
        const std::vector<std::string> t = lines(d3 / "decisions.tsv");
        bool all27 = !t.empty(), sawTrunc = false;
        for (const std::string& r : t) {
            all27 = all27 && split(r).size() == 27;
            sawTrunc = sawTrunc || r.find("\ttruncated\t") != std::string::npos;
        }
        check(all27 && sawTrunc, "trunc: the truncated note row has 27 columns");
        unsetenv("TESSERACT_LEDGER_MAX_ROWS");
    }
    // the 'truncated_dm' note row (decision-matrix rows past their own cap) has 27 columns too
    {
        const fs::path d4 = dir / "trunc_dm";
        fs::create_directories(d4);
        unsetenv("TESSERACT_LEDGER_MODE");
        setenv("TESSERACT_LEDGER_MAX_DM_ROWS", "1", 1);
        check(ledger::open(d4.string()), "trunc_dm: open");
        for (int i = 0; i < 4; ++i)
            ledger::graph(31, 1, "dm:TIP.1", i, 100, 30.0, 40.0, 0.75, 40.0, 1, 0, "keep", "cell=TIP.1");
        ledger::graph(31, 1, "tip", 9, 100, 30.0, 40.0, 0.75, 40.0, 1, 0, "keep", "");
        ledger::close();
        const std::vector<std::string> t = lines(d4 / "decisions.tsv");
        bool all27 = !t.empty(), sawTrunc = false;
        size_t dmRows = 0, graphRows = 0;
        for (const std::string& r : t) {
            all27 = all27 && split(r).size() == 27;
            sawTrunc = sawTrunc || r.find("\ttruncated_dm\t") != std::string::npos;
            dmRows += r.find("\tdm:TIP.1\t") != std::string::npos;
            graphRows += r.find("\ttip\t") != std::string::npos;
        }
        check(all27 && sawTrunc, "trunc_dm: the truncated_dm note row has 27 columns");
        check(dmRows == 1 && graphRows == 1, "trunc_dm: one dm row under the dm cap, the graph row still written");
        unsetenv("TESSERACT_LEDGER_MAX_DM_ROWS");
    }
    unsetenv("TESSERACT_LEDGER_GZIP_BYTES");
    unsetenv("TESSERACT_LEDGER_MODE");
    unsetenv("TESSERACT_LEDGER");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const fs::path root = fs::temp_directory_path() / ("test_ledger_" + std::to_string(::getpid()));
    fs::remove_all(root);
    const char* names[] = {"off", "rows", "threads", "life1", "life2", "graph", "out"};
    for (const char* n : names) fs::create_directories(root / n);

    off(root / "off");
    rowsAndColumns(root / "rows");
    threads(root / "threads");
    lifecycle(root / "life1", root / "life2");
    reportOnly(root / "graph");
    keys();
    keyColumnAndOutput(root / "out");

    ledger::close();
    fs::remove_all(root);
    std::printf("test_ledger: %s (%d checks, %d failure%s)\n", failures ? "FAILED" : "ALL PASSED", checks,
                failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
