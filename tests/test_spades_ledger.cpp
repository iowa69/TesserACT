// v1.8, package WP-G part A: the decision-ledger rows of the graph rules (src/ledger.h,
// TESSERACT_LEDGER=1; UnitigGraph::ledgerRow, src/graph_spades.cpp).
//
// Every removal by a SPAdes-port rule, and every removal by the release rules (tips, bubbles,
// connections, isolated, locally weak), writes one "graph" row with the unitig's length,
// coverage, the best competitor's coverage, their ratio, the rung's expected depth when the
// rule ran inside simplify(), the unitig's degrees, the rule and the decision. The bulge rule
// also writes a "keep" row for a bulge whose alternative the ratio or the identity guard
// refused, so that another ratio can be costed from one run.
//
//   1. The new rules, called directly: tip_multitrunk, tip (queued), spades_bulge remove and
//      keep, ec_order, ec_order_relative, isolated_final; the features of each row.
//   2. The release rules through simplify(), flags off: tip, bubble, ec, isolated, local_weak,
//      with the round and the expected depth.
//   3. The new rules through simplify() and simplifyAfterGapClose(): round, depth, and the
//      "cleanup:" mark on rows written after gap closing.
//   4. Report-only: the same graph with the ledger on as with it off, flags off and flags on.
//   5. Ledger off: no file, no rows.
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <unistd.h>
#include <vector>

#include "graph.h"
#include "ledger.h"
#include "spades_graph_fixture.h"
#include "test_env.h"

using namespace ts;
using sgf::expect;
namespace fs = std::filesystem;

namespace {

const int kK = 21;

enum Col { SEQ, TYPE, K, ROUND, RULE, NODE, LEN, COV, COMP, RATIO, DEPTH, INDEG, OUTDEG, DECISION = 24, REASON = 25 };

typedef std::vector<std::string> Row;

std::vector<Row> rowsOf(const fs::path& dir) {
    std::ifstream in(dir / "decisions.tsv", std::ios::binary);
    std::vector<Row> out;
    std::string l;
    bool header = true;
    while (std::getline(in, l)) {
        if (header) {
            header = false;
            expect(l == ledger::header(), "decisions.tsv starts with the header");
            continue;
        }
        Row f;
        size_t a = 0;
        for (;;) {
            const size_t b = l.find('\t', a);
            f.push_back(l.substr(a, b == std::string::npos ? std::string::npos : b - a));
            if (b == std::string::npos) break;
            a = b + 1;
        }
        expect(f.size() == 27, "row has 27 columns: " + l);
        if (f.size() == 27) out.push_back(f);
    }
    return out;
}

std::vector<Row> pick(const std::vector<Row>& rows, const std::string& rule, const std::string& decision = "") {
    std::vector<Row> out;
    for (const Row& r : rows) {
        if (r[RULE] == rule && (decision.empty() || r[DECISION] == decision)) out.push_back(r);
    }
    return out;
}

std::string show(const Row& r) {
    std::string s;
    for (size_t i = 0; i < r.size(); ++i) s += (i ? "|" : "") + r[i];
    return s;
}

// One row, checked field by field. "*" accepts anything.
void expectRow(const std::vector<Row>& found, const std::string& what, const Row& want) {
    expect(found.size() == 1, what + ": exactly one row, got " + std::to_string(found.size()));
    if (found.size() != 1) return;
    const Row& r = found[0];
    const Col cols[] = {TYPE, K, ROUND, RULE, NODE, LEN, COV, COMP, RATIO, DEPTH, INDEG, OUTDEG, DECISION, REASON};
    bool same = true;
    for (size_t i = 0; i < sizeof cols / sizeof cols[0]; ++i) {
        if (want[i] != "*" && want[i] != r[cols[i]]) same = false;
    }
    expect(same, what + ": got " + show(r));
    bool joinBlank = true;
    for (int c = 13; c <= 23; ++c) joinBlank = joinBlank && r[static_cast<size_t>(c)] == ".";
    expect(joinBlank, what + ": the join columns of a graph row are blank");
}

struct Ledger {
    fs::path dir;
    explicit Ledger(const fs::path& d) : dir(d) {
        fs::create_directories(dir);
        setenv("TESSERACT_LEDGER", "1", 1);
        setenv("TESSERACT_LEDGER_MODE", "full", 1);   // these tests count every row
        expect(ledger::open(dir.string()), "ledger opens in " + dir.string());
    }
    std::vector<Row> done() {
        ledger::close();
        return rowsOf(dir);
    }
};

void newRulesDirect(const fs::path& root) {
    testenv::clearTesseractEnv();
    {   // a tip on two trunks
        sgf::Builder b(kK, 111);
        const std::string j = b.rnd(b.K1);
        b.add(b.rnd(800) + "A" + j, 40);
        b.add(b.rnd(800) + "C" + j, 40);
        b.add(j + "A" + b.rnd(900), 40);
        const uint32_t t = b.add(j + "C" + b.rnd(29), 5);
        b.linkAll();
        Ledger L(root / "tip_multitrunk");
        expect(b.g.removeTipsSpades(100, 1.0, 0, 0.0, true, false) == 1, "1: tip on two trunks clipped");
        const std::vector<Row> rows = L.done();
        expect(rows.size() == 1, "1: one row for one removal");
        expectRow(pick(rows, "tip_multitrunk"), "1 tip_multitrunk",
                  {"graph", "21", "0", "tip_multitrunk", std::to_string(t), "50", "5", "40", "0.125", ".", "2", "0",
                   "remove", "cov<ratio*sibling"});
    }
    {   // a tip on one trunk, queued pass, absolute rule on: the +1 in the reference
        sgf::Builder b(kK, 112);
        const std::string X = b.rnd(800);
        b.add(X, 40);
        b.add(b.tail(X) + "A" + b.rnd(900), 39);
        const uint32_t t = b.add(b.tail(X) + "C" + b.rnd(29), 5);
        const uint32_t thin = b.add(b.rnd(150), 1);   // unrelated
        // A long thin tip that only the absolute rule takes.
        const std::string X2 = b.rnd(800);
        b.add(X2, 40);
        b.add(X2.substr(X2.size() - b.K1) + "A" + b.rnd(900), 39);
        const uint32_t lng = b.add(X2.substr(X2.size() - b.K1) + "C" + b.rnd(129), 2);
        b.linkAll();
        Ledger L(root / "tip");
        expect(b.g.removeTipsSpades(100, 1.0, 210, 4.8, false, true) == 2, "1: two tips clipped by the queued pass");
        const std::vector<Row> rows = L.done();
        expect(rows.size() == 2, "1: two rows");
        std::vector<Row> rel, abs;
        for (const Row& r : pick(rows, "tip")) (r[REASON] == "cov<ratio*(sibling+1)" ? rel : abs).push_back(r);
        expectRow(rel, "1 tip (relative)",
                  {"graph", "21", "0", "tip", std::to_string(t), "50", "5", "39", "0.125", ".", "1", "0", "remove",
                   "cov<ratio*(sibling+1)"});
        expectRow(abs, "1 tip (absolute)",
                  {"graph", "21", "0", "tip", std::to_string(lng), "150", "2", "39", ".", ".", "1", "0", "remove",
                   "len<=abs_len&cov<=abs_bound"});
        (void)thin;
    }
    {   // bulges: one removed, one kept by the ratio, one kept by the identity guard
        sgf::Builder b(kK, 113);
        auto bubble = [&](double covA, double covB, bool related, uint32_t& weak) {
            const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1);
            b.add(b.rnd(700) + j1, 300);
            const std::string midA = b.rnd(40);
            std::string midB = related ? midA : b.rnd(40);
            midB[0] = sgf::Builder::other(midA[0]);
            b.add(j1 + midA + j2, covA);
            weak = b.add(j1 + midB + j2, covB);
            b.add(j2 + "A" + b.rnd(700), 150);
            b.add(j2 + "C" + b.rnd(700), 150);
        };
        uint32_t popped = 0, byRatio = 0, byIdentity = 0;
        bubble(100, 50, true, popped);
        bubble(100, 51, true, byRatio);
        bubble(100, 10, false, byIdentity);
        b.linkAll();
        expect(sgf::broken(b.g).empty(), "1: bulge fixture valid: " + sgf::broken(b.g));
        Ledger L(root / "bulge");
        expect(b.g.removeBulgesSpades(0.5, 0.95) == 1, "1: one bulge removed");
        const std::vector<Row> rows = L.done();
        expect(rows.size() == 3, "1: three rows: one removal, two kept bulges, got " + std::to_string(rows.size()));
        expectRow(pick(rows, "spades_bulge", "remove"), "1 spades_bulge remove",
                  {"graph", "21", "0", "spades_bulge", std::to_string(popped), "80", "50", "100", "0.5", ".", "1", "2",
                   "remove", "cov<=ratio*alt"});
        std::vector<Row> ratio, ident;
        for (const Row& r : pick(rows, "spades_bulge", "keep")) (r[REASON] == "cov>ratio*alt" ? ratio : ident).push_back(r);
        expectRow(ratio, "1 spades_bulge keep (ratio)",
                  {"graph", "21", "0", "spades_bulge", std::to_string(byRatio), "80", "51", "100", "0.51", ".", "1", "2",
                   "keep", "cov>ratio*alt"});
        expectRow(ident, "1 spades_bulge keep (identity)",
                  {"graph", "21", "0", "spades_bulge", std::to_string(byIdentity), "80", "10", "100", "0.1", ".", "1", "2",
                   "keep", "identity<min"});
    }
    {   // connections: one below the bound, one by the relative ratio
        sgf::Builder b(kK, 114);
        const std::string T = b.rnd(1000), j2 = b.rnd(b.K1), j3 = b.rnd(b.K1);
        b.add(T, 500);
        const uint32_t low = b.add(b.tail(T) + "A" + b.rnd(40) + "A" + j2, 3);
        const uint32_t rel = b.add(b.tail(T) + "C" + b.rnd(40) + "A" + j3, 30);
        b.add(b.tail(T) + "T" + b.rnd(900), 400);
        for (const std::string& j : {j2, j3}) {
            b.add(j + b.rnd(900), 500);
            b.add(b.rnd(900) + "C" + j, 200);
        }
        b.linkAll();
        Ledger L(root / "ec");
        expect(b.g.removeErroneousConnectionsOrdered(10.0, 10.0, 500, 0.2) == 2, "1: two connections removed");
        const std::vector<Row> rows = L.done();
        expect(rows.size() == 2, "1: two rows");
        // The weaker of the two junctions' best siblings: 200 (the second trunk at the far end)
        // against 400 (the real continuation at the fork).
        expectRow(pick(rows, "ec_order"), "1 ec_order",
                  {"graph", "21", "0", "ec_order", std::to_string(low), "82", "3", "200", "0.015", ".", "1", "1", "remove",
                   "cov<=bound"});
        expectRow(pick(rows, "ec_order_relative"), "1 ec_order_relative",
                  {"graph", "21", "0", "ec_order_relative", std::to_string(rel), "82", "30", "200", "0.15", ".", "1", "1",
                   "remove", "cov<rel*weaker_junction_best"});
    }
    {   // the final isolated rule
        sgf::Builder b(kK, 115);
        b.add(b.rnd(3000), 40);
        const uint32_t iso = b.add(b.rnd(120), 77);
        Ledger L(root / "isolated_final");
        expect(b.g.removeIsolatedFinal(100) == 1, "1: one isolated unitig removed");
        const std::vector<Row> rows = L.done();
        expect(rows.size() == 1, "1: one row");
        expectRow(pick(rows, "isolated_final"), "1 isolated_final",
                  {"graph", "21", "0", "isolated_final", std::to_string(iso), "120", "77", ".", ".", ".", "0", "0",
                   "remove", "isolated&kmers<=max(RL,150)"});
    }
    testenv::clearTesseractEnv();
}

// One graph with something for every rule, each in its own component. Peak 100.
struct Everything {
    sgf::Builder b{kK, 116};
    std::string tip, tip2, bubbleWeak, bulgeWeak, connector, island, weak;
    Everything() {
        {   // a tip on one trunk
            const std::string X = b.rnd(800);
            tip = b.tail(X) + "C" + b.rnd(29);
            b.add(X, 100);
            b.add(b.tail(X) + "A" + b.rnd(900), 100);
            b.add(tip, 3);
        }
        {   // a tip on two trunks
            const std::string j = b.rnd(b.K1);
            tip2 = j + "C" + b.rnd(29);
            b.add(b.rnd(800) + "A" + j, 100);
            b.add(b.rnd(800) + "C" + j, 100);
            b.add(j + "A" + b.rnd(900), 100);
            b.add(tip2, 12);   // 12x: above what removeLocallyWeak takes between two 100x trunks
        }
        {   // a bubble between one trunk and one exit
            const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1);
            bubbleWeak = j1 + "C" + j2;
            b.add(b.rnd(700) + j1, 100);
            b.add(j1 + "A" + j2, 95);
            b.add(bubbleWeak, 5);
            b.add(j2 + b.rnd(700), 100);
        }
        {   // a bubble between two trunks and two exits, the weak side above the release cap
            const std::string j1 = b.rnd(b.K1), j2 = b.rnd(b.K1);
            bulgeWeak = j1 + "C" + j2;
            b.add(b.rnd(700) + "A" + j1, 100);
            b.add(b.rnd(700) + "C" + j1, 100);
            b.add(j1 + "A" + j2, 160);
            b.add(bulgeWeak, 40);
            b.add(j2 + "A" + b.rnd(700), 100);
            b.add(j2 + "C" + b.rnd(700), 100);
        }
        {   // a connection. The two unitigs it joins are at 28x, so that it is not also locally
            // weak (3 is not below a tenth of 28); its siblings are at 100x.
            const std::string T = b.rnd(1000), j2 = b.rnd(b.K1);
            connector = b.tail(T) + "C" + b.rnd(40) + "A" + j2;
            b.add(T, 28);
            b.add(connector, 3);
            b.add(b.tail(T) + "A" + b.rnd(900), 100);
            b.add(j2 + b.rnd(900), 28);
            b.add(b.rnd(900) + "C" + j2, 100);
        }
        island = b.rnd(60);
        b.add(island, 2);
        {   // a locally weak unitig: two in, two out, no sibling
            const std::string jl = b.rnd(b.K1), jr = b.rnd(b.K1);
            weak = jl + b.rnd(300) + jr;
            b.add(b.rnd(600) + "A" + jl, 100);
            b.add(b.rnd(600) + "C" + jl, 100);
            b.add(weak, 2);
            b.add(jr + "A" + b.rnd(600), 100);
            b.add(jr + "C" + b.rnd(600), 100);
        }
        b.linkAll();
    }
};

struct Outcome {
    std::vector<std::pair<std::string, double>> graph;
    bool valid = false;
    PostGapCloseStats post;
};

Outcome runEverything() {
    Everything f;
    Outcome o;
    if (!sgf::broken(f.b.g).empty()) return o;
    f.b.g.simplify(100.0, 100, false, 0.35, 12, nullptr, 0.0);
    o.post = f.b.g.simplifyAfterGapClose(100.0, 100, false);
    o.valid = sgf::broken(f.b.g).empty();
    o.graph = sgf::snapshot(f.b.g);
    return o;
}

void releaseRules(const fs::path& root) {
    testenv::clearTesseractEnv();
    const Outcome off = runEverything();
    Ledger L(root / "release");
    const Outcome on = runEverything();
    const std::vector<Row> rows = L.done();
    expect(off.valid && on.valid, "2: fixture valid before and after simplify()");
    expect(on.graph == off.graph, "4: flags off, the same unitigs with the ledger on as with it off");
    const Everything f;
    // Round 1 (ramp 0.4): tip 3 < 0.4 x 101; bubble 5 <= 35; connection 3 < 4.8; island 2 < 10;
    // weak 2 < 0.1 x 100 and < 25.
    expectRow(pick(rows, "tip"), "2 tip",
              {"graph", "21", "1", "tip", "*", std::to_string(f.tip.size()), "3", "100", "0.029703", "100", "*", "*",
               "remove", "cov<ratio*(sibling+1)"});
    expectRow(pick(rows, "bubble"), "2 bubble",
              {"graph", "21", "1", "bubble", "*", std::to_string(f.bubbleWeak.size()), "5", "95", "0.0526316", "100",
               "1", "1", "remove", "loser<=cap"});
    expectRow(pick(rows, "ec"), "2 ec",
              {"graph", "21", "1", "ec", "*", std::to_string(f.connector.size()), "3", "100", "0.03", "100", "1", "1",
               "remove", "cov<bound"});
    expectRow(pick(rows, "isolated"), "2 isolated",
              {"graph", "21", "1", "isolated", "*", "60", "2", ".", ".", "100", "0", "0", "remove",
               "isolated&cov<bound&len<=tip_len"});
    expectRow(pick(rows, "local_weak"), "2 local_weak",
              {"graph", "21", "1", "local_weak", "*", std::to_string(f.weak.size()), "2", "100", "0.02", "100", "2",
               "2", "remove", "cov<frac*local_median&cov<floor"});
    expect(rows.size() == 5, "2: five removals, five rows, got " + std::to_string(rows.size()));
    for (const Row& r : rows) expect(r[TYPE] == "graph" && r[DECISION] == "remove", "2: only removals are written by the release rules");
    expect(pick(rows, "tip_multitrunk").empty() && pick(rows, "spades_bulge").empty() && pick(rows, "ec_order").empty() &&
               pick(rows, "isolated_final").empty(),
           "2: flags off, no row of a SPAdes-port rule");
    testenv::clearTesseractEnv();
}

void setPorts() {
    setenv("TESSERACT_SPADES_EC_ORDER", "1", 1);
    setenv("TESSERACT_SPADES_BULGE_RATIO", "0.5", 1);
    setenv("TESSERACT_SPADES_TIP_TOPOLOGY", "1", 1);
    setenv("TESSERACT_SPADES_TIP_REQUEUE", "1", 1);
    setenv("TESSERACT_SPADES_SCHEDULE", "1", 1);
    setenv("TESSERACT_SPADES_ISOLATED_FINAL", "1", 1);
    setenv("TESSERACT_SPADES_CLEANUP", "1", 1);
    setenv("TESSERACT_SPADES_UNITS", "1", 1);
}

void portRules(const fs::path& root) {
    testenv::clearTesseractEnv();
    setPorts();
    const Outcome off = runEverything();
    Ledger L(root / "ports");
    setPorts();   // Ledger's setenv only adds TESSERACT_LEDGER; the ports stay on
    const Outcome on = runEverything();
    const std::vector<Row> rows = L.done();
    expect(off.valid && on.valid && off.post.ran, "3: valid with every port on");
    expect(on.graph == off.graph, "4: ports on, the same unitigs with the ledger on as with it off");
    const Everything f;
    expectRow(pick(rows, "tip"), "3 tip",
              {"graph", "21", "1", "tip", "*", std::to_string(f.tip.size()), "3", "100", "0.029703", "100", "*", "*",
               "remove", "cov<ratio*(sibling+1)"});
    expectRow(pick(rows, "tip_multitrunk"), "3 tip_multitrunk",
              {"graph", "21", "1", "tip_multitrunk", "*", std::to_string(f.tip2.size()), "12", "100", "0.118812", "100",
               "2", "0", "remove", "cov<ratio*(sibling+1)"});
    // Both bubbles go by the relative rule in iteration 1: 5 <= 0.5 x 95 and 40 <= 0.5 x 160.
    const std::vector<Row> bulges = pick(rows, "spades_bulge", "remove");
    expect(bulges.size() == 2, "3: two bulges removed, got " + std::to_string(bulges.size()));
    bool sawCapped = false;
    for (const Row& r : bulges) {
        if (r[COV] == "40") {
            sawCapped = true;
            expect(r[COMP] == "160" && r[RATIO] == "0.25" && r[ROUND] == "1" && r[DEPTH] == "100" && r[INDEG] == "2" &&
                       r[OUTDEG] == "2" && r[REASON] == "cov<=ratio*alt",
                   "3 spades_bulge: got " + show(r));
        }
    }
    expect(sawCapped, "3: the 40x side (above the release cap of 35) has its row");
    // The connection bound is 12 x i/10: 3x goes at iteration 3.
    expectRow(pick(rows, "ec_order"), "3 ec_order",
              {"graph", "21", "3", "ec_order", "*", std::to_string(f.connector.size()), "3", "100", "0.03", "100", "1",
               "1", "remove", "cov<=bound"});
    expectRow(pick(rows, "local_weak"), "3 local_weak",
              {"graph", "21", "1", "local_weak", "*", std::to_string(f.weak.size()), "2", "100", "0.02", "100", "2", "2",
               "remove", "cov<frac*local_median&cov<floor"});
    // graph-1: the 2x island is error-level (below max(3, 0.1 x depth)), so it goes inside the rounds
    // under its own rule name; ISOLATED_FINAL keeps only plausible depth for after gap closing.
    expect(pick(rows, "isolated").empty(), "3: no per-round release isolated removal under ISOLATED_FINAL");
    const std::vector<Row> iso = pick(rows, "isolated_error", "remove");
    expect(iso.size() == 1 && iso[0][LEN] == "60" && iso[0][COV] == "2",
           "3: the error-level island is removed in the rounds, got " + std::to_string(iso.size()));
    expect(pick(rows, "isolated_final").empty(), "3: nothing is left for isolated_final");
    expect(pick(rows, "bubble").empty() && pick(rows, "ec").empty(), "3: the replaced release rules wrote nothing");
    testenv::clearTesseractEnv();
}

void cleanupMark(const fs::path& root) {
    testenv::clearTesseractEnv();
    setenv("TESSERACT_SPADES_CLEANUP", "1", 1);
    sgf::Builder b(kK, 117);
    const std::string X = b.rnd(800);
    b.add(X, 40);
    b.add(b.tail(X) + "A" + b.rnd(900), 40);
    b.add(b.tail(X) + "C" + b.rnd(29), 3);
    b.linkAll();
    Ledger L(root / "cleanup");
    const PostGapCloseStats post = b.g.simplifyAfterGapClose(40.0, 100, false);
    const std::vector<Row> rows = L.done();
    expect(post.ran && post.tipsRemoved == 1, "3: the cleanup pass clips the tip");
    expectRow(pick(rows, "tip"), "3 cleanup tip",
              {"graph", "21", "1", "tip", "2", "50", "3", "40", "0.0731707", "40", "1", "0", "remove",
               "cleanup:cov<ratio*(sibling+1)"});
    expect(rows.size() == 1, "3: one row");
    testenv::clearTesseractEnv();
}

void ledgerOff(const fs::path& root) {
    testenv::clearTesseractEnv();
    fs::create_directories(root / "off");
    expect(!ledger::open((root / "off").string()), "5: TESSERACT_LEDGER unset: the ledger does not open");
    sgf::Builder b(kK, 115);
    b.add(b.rnd(3000), 40);
    b.add(b.rnd(120), 77);
    expect(b.g.removeIsolatedFinal(100) == 1, "5: the rule works without the ledger");
    expect(ledger::rows() == 0 && !fs::exists(root / "off" / "decisions.tsv"), "5: no rows, no file");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    const fs::path root = fs::temp_directory_path() / ("test_spades_ledger_" + std::to_string(::getpid()));
    fs::remove_all(root);
    fs::create_directories(root);
    newRulesDirect(root);
    releaseRules(root);
    portRules(root);
    cleanupMark(root);
    ledgerOff(root);
    ledger::close();
    fs::remove_all(root);
    return sgf::finish("test_spades_ledger");
}
