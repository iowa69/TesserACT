// Review fixes of the graph area (graph-1, 3, 4, 5, 6, 7, 8). Each check fails on the code
// before the fix.
//   1. ISOLATED_FINAL: error-level islands of any length go in the rounds and in
//      removeIsolatedFinal(covBound); plausible depth is kept.
//   3. The ledger writes a bounded default (summary file, sampled low-ratio removals).
//   4. BUBBLE_GUARDS + SPADES_BULGE_RATIO: F7(a) only where r_b >= 0.2.
//   5. PATH_BULGE guard flanks are s and t, not the unitigs beyond them.
//   6. EC_ALL_LINKS does not cut a hairpin whose two links go to one end of a unitig.
//   8. The counter keeps a reads-only histogram while counting the carry-over.
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

#include "counter.h"
#include "graph.h"
#include "ledger.h"
#include "seqio.h"
#include "spades_graph_fixture.h"
#include "test_env.h"

using namespace ts;
using sgf::expect;
namespace fs = std::filesystem;

namespace {
const int kK = 21;

void isolated() {
    {
        sgf::Builder b(kK, 5);
        const std::string thin = b.rnd(400 + b.K1), deep = b.rnd(400 + b.K1);
        b.add(thin, 2);
        b.add(deep, 60);
        UnitigGraph g = b.g;
        expect(g.removeIsolatedFinal(100) == 0, "1: no bound: both 400-k-mer islands stay");
        expect(g.removeIsolatedFinal(100, 10.0) == 1 && sgf::find(g, thin) < 0 && sgf::find(g, deep) >= 0,
               "1: bound 10 drops the 2x island at any length, keeps the 60x one");
    }
    {
        // through simplify(): a 1500-base 2x island is longer than tipLen, so 1.7 keeps it
        sgf::Builder b(kK, 6);
        const std::string main = b.rnd(3000), thin = b.rnd(1500), deep = b.rnd(1500);
        b.add(main, 100);
        b.add(thin, 2);
        b.add(deep, 50);
        for (const char* v : {"0", "1"}) {
            setenv("TESSERACT_SPADES_ISOLATED_FINAL", v, 1);
            UnitigGraph g = b.g;
            std::vector<SimplifyRoundStats> rounds;
            g.simplify(100.0, 150, false, 0.35, 12, &rounds, 0.0);
            const bool on = v[0] == '1';
            expect((sgf::find(g, thin) < 0) == on, std::string("1: simplify, flag ") + v + ": error island " + (on ? "removed" : "kept"));
            expect(sgf::find(g, deep) >= 0, std::string("1: simplify, flag ") + v + ": plausible island kept");
        }
        unsetenv("TESSERACT_SPADES_ISOLATED_FINAL");
    }
}

void ledgerBounded() {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_LEDGER", "1", 1);
    char tmpl[] = "/tmp/tesseract-review-ledger-XXXXXX";
    const char* d = mkdtemp(tmpl);
    if (!d) { expect(false, "3: tmpdir"); return; }
    for (int pass = 0; pass < 2; ++pass) {
        if (pass == 1) setenv("TESSERACT_LEDGER_MODE", "full", 1);
        expect(ledger::open(d), "3: open");
        for (int i = 0; i < 2000; ++i)
            ledger::graph(127, 1, "tip", i, 100 + i % 50, 1.0 + i % 7, 90.0, 0.011, 90.0, 1, 0, "remove", "cov<ratio*sibling");
        ledger::graph(127, 1, "tip", 5, 100, 80.0, 90.0, 0.9, 90.0, 1, 0, "keep", "");
        const size_t rows = ledger::close();
        if (pass == 0) expect(rows < 100 && rows >= 2, "3: default mode samples low-ratio removals, rows=" + std::to_string(rows));
        else expect(rows == 2001, "3: full mode writes every row, rows=" + std::to_string(rows));
        std::ifstream in(std::string(d) + "/decisions.summary.tsv");
        std::string l, all;
        while (std::getline(in, l)) all += l + "\n";
        expect(all.find("tip\tremove\tcov<ratio*sibling\t2000\t") != std::string::npos, "3: summary counts all 2000 removals");
        expect(all.find("tip\tkeep\t\t1\t1") != std::string::npos, "3: summary counts the kept decision and its row");
    }
    unsetenv("TESSERACT_LEDGER_MODE");
    unsetenv("TESSERACT_LEDGER");
    fs::remove_all(d);
}

void bulgeRatioGuards() {
    for (double loser : {10.0, 30.0}) {
        sgf::Builder b(kK, 71);
        const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1), mid = b.rnd(100);
        std::string wm = mid;
        wm[30] = sgf::Builder::other(wm[30]);
        wm[70] = sgf::Builder::other(wm[70]);   // two edits
        b.add(b.rnd(500) + j1, 100);
        b.add(j1 + mid + j2, 100);
        b.add(j1 + wm + j2, loser);
        b.add(j2 + b.rnd(500), 100);
        b.linkAll();
        BulgeOptions go;
        go.guards = true;
        UnitigGraph g = b.g;
        const size_t removed = g.removeBulgesSpades(0.5, 0.95, nullptr, go);
        // loser 10x: r_b = 0.1 < 0.2, popped as BUL.1 says; 30x: r_b = 0.3, F7(a) keeps the two-edit bubble
        expect(removed == (loser < 20 ? 1u : 0u), "4: two-edit bubble, loser " + std::to_string(static_cast<int>(loser)) +
                                                    "x: removed=" + std::to_string(removed));
    }
}

void pathBulgeFlanks() {
    for (int outer = 0; outer < 2; ++outer) {
        sgf::Builder b(kK, 81);
        const std::string js = b.rnd(b.K1), j1 = b.rnd(b.K1), j2 = b.rnd(b.K1), jt = b.rnd(b.K1), mid = b.rnd(100);
        std::string wm = mid;
        wm[50] = sgf::Builder::other(wm[50]);
        const double flank = outer ? 250.0 : 60.0;
        b.add(b.rnd(300) + js, flank);
        b.add(b.rnd(300) + js, flank);
        b.add(js + b.rnd(300) + j1, 60);        // s
        b.add(j1 + mid + j2, 130);
        b.add(j1 + wm + j2, 20);
        b.add(j2 + b.rnd(300) + jt, 60);        // t
        b.add(jt + b.rnd(300), flank);
        b.add(jt + b.rnd(300), flank);
        b.linkAll();
        UnitigGraph g = b.g;
        const size_t removed = g.removePathBulges(0.2, 600, 0.95, 60.0, true);
        expect(removed == 0, std::string("5: neighbours at ") + (outer ? "250x" : "60x") +
                                 ": R7 keeps the raised region's minor path, removed=" + std::to_string(removed));
    }
}

void hairpin() {
    sgf::Builder b(kK, 91);
    const std::string v = b.rnd(600);
    const std::string J = b.tail(v);
    const uint32_t nv = b.add(v, 40);
    const uint32_t nu = b.add(J + b.rnd(10) + sgf::rc(J), 2);
    b.link(nv, 1, nu, 0);
    b.link(nv, 1, nu, 1);
    expect(b.g.validate().empty(), "6: fixture valid: " + b.g.validate());
    UnitigGraph a = b.g, c = b.g;
    expect(a.removeErroneousConnections(5.0, 1000, true) == 0, "6: EC_ALL_LINKS keeps the hairpin that holds v's only end");
    expect(c.removeErroneousConnections(5.0, 1000, false) == 1, "6: 1.7.0 path unchanged (cuts it)");
}

void readsOnlyHistogram() {
    const std::string g = sgf::Builder(kK, 3).rnd(300);
    char tmpl[] = "/tmp/tesseract-review-reads-XXXXXX";
    const char* d = mkdtemp(tmpl);
    if (!d) { expect(false, "8: tmpdir"); return; }
    {
        std::ofstream o(std::string(d) + "/r.fa");
        for (int i = 0; i < 3; ++i) o << ">r" << i << "\n" << g << "\n";
    }
    Library lib;
    lib.r1 = std::string(d) + "/r.fa";
    SequenceStore store;
    std::string err;
    expect(store.load({lib}, 1, err), "8: load reads");
    fs::remove_all(d);
    const std::string carry = sgf::Builder(kK, 4).rnd(200);
    KmerCounter c1(kK, 2), c2(kK, 2);
    c1.setReadsOnlyHistogram(true);
    c1.count(store, {carry}, 4);
    c2.count(store, {}, 0);
    KmerTable t1, t2;
    c1.extractSolid(1, t1);
    c2.extractSolid(1, t2);
    expect(c1.stats().readsOnlyHistogram == c2.stats().histogram, "8: reads-only histogram equals the reads-alone count");
    expect(c1.stats().histogram != c2.stats().histogram, "8: the main histogram still carries the contigs");
    expect(t1.size() == t2.size() + (carry.size() - kK + 1), "8: the final table holds reads and carry");
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    isolated();
    ledgerBounded();
    bulgeRatioGuards();
    pathBulgeFlanks();
    hairpin();
    readsOnlyHistogram();
    return sgf::finish("test_graph_review_fixes");
}
