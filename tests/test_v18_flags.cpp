// v1.8 scaffold (WP0): the 37 flags of src/v18_flags.h.
//
// What this pins, for every flag:
//   1. it is in the registry (src/envflags.cpp) with the kind and range the plan gives it;
//   2. unset, its reader returns OFF (false, ratio 0, empty text) -- no v1.8 rule is a default;
//   3. set, exactly its own field of GraphRules / ResolverRules / Hooks changes, and the value
//      read is the value set (no caching: a second value is seen by the next read);
//   4. a value outside its kind or range makes the reader exit 2 and name the flag;
//   5. explicitly OFF is the same run as unset: a hand-built graph (real k-1 overlaps, checked
//      with validate()) simplifies to the same unitigs with every v1.8 flag set to its off
//      value as with a clean environment.
//
// Point 5 stays true when a package implements a rule: "=0" must always be the 1.7.0 path. What
// a rule does when it is ON is tested by the package that implements it.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "envflags.h"
#include "graph.h"
#include "v18_flags.h"
#include "env_reject.h"
#include "test_env.h"

using namespace ts;

namespace {

int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("  FAIL  %s\n", what.c_str()); }
}

enum class Type { Binary, Ratio, Text };
struct Flag { const char* name; Type type; double hi; };

// The plan's list, in the order of v18::effective().
const std::vector<Flag> kFlags = {
    {"TESSERACT_SPADES_EC_ORDER", Type::Binary, 0},
    {"TESSERACT_SPADES_BULGE_RATIO", Type::Ratio, 2.0},
    {"TESSERACT_SPADES_TIP_TOPOLOGY", Type::Binary, 0},
    {"TESSERACT_SPADES_TIP_REQUEUE", Type::Binary, 0},
    {"TESSERACT_SPADES_SCHEDULE", Type::Binary, 0},
    {"TESSERACT_SPADES_ISOLATED_FINAL", Type::Binary, 0},
    {"TESSERACT_SPADES_CLEANUP", Type::Binary, 0},
    {"TESSERACT_SPADES_UNITS", Type::Binary, 0},
    {"TESSERACT_SPADES_EC_BOUND", Type::Binary, 0},
    {"TESSERACT_SPADES_EARLY_GAPCLOSE", Type::Binary, 0},
    {"TESSERACT_SPADES_BULGE_PATHS", Type::Binary, 0},
    {"TESSERACT_SPADES_BULGE_PROJECT", Type::Binary, 0},
    {"TESSERACT_SPADES_TIP_RCTC", Type::Ratio, 10.0},
    {"TESSERACT_PATH_BULGE", Type::Ratio, 1.0},
    {"TESSERACT_EC_ALL_LINKS", Type::Binary, 0},
    {"TESSERACT_SIMPLIFY_CONVERGE", Type::Binary, 0},
    {"TESSERACT_LOCAL_WEAK_GUARD", Type::Binary, 0},
    {"TESSERACT_GC_FIT_CONVERGE", Type::Binary, 0},
    {"TESSERACT_COLLAPSED_CORE", Type::Binary, 0},
    {"TESSERACT_LONE_EVIDENCE", Type::Binary, 0},
    {"TESSERACT_THREAD_SUPPORT", Type::Binary, 0},
    {"TESSERACT_SCAF_RUNNERUP", Type::Binary, 0},
    {"TESSERACT_GAPFILL_LOCAL_FLOOR", Type::Binary, 0},
    {"TESSERACT_LOCAL_UNIQUE", Type::Binary, 0},
    {"TESSERACT_DROPOUT_LOCAL", Type::Binary, 0},
    {"TESSERACT_PAIR_BAR_LOCAL", Type::Binary, 0},
    {"TESSERACT_SPADES_RR_AMBIGUOUS_ALL", Type::Binary, 0},
    {"TESSERACT_SPADES_RR_REACH_ALL", Type::Binary, 0},
    {"TESSERACT_SPADES_RR_TRIVIAL_SUFFIX", Type::Binary, 0},
    {"TESSERACT_SPADES_RR_WEIGHT", Type::Binary, 0},
    {"TESSERACT_SPADES_SCAF_MUST_OVERLAP", Type::Binary, 0},
    {"TESSERACT_SPADES_RR_SUPPORT_RATIO", Type::Ratio, 1.0},
    {"TESSERACT_LEDGER", Type::Binary, 0},
    {"TESSERACT_EVALUATE", Type::Binary, 0},
    {"TESSERACT_EVAL_MAPPER", Type::Text, 0},
    {"TESSERACT_GRAPH_FIGURE_CMD", Type::Text, 0},
    {"TESSERACT_BUBBLE_GUARDS", Type::Binary, 0},   // WP-G (appended last; integrator merges)
};

const char* offValue(const Flag& f) { return f.type == Type::Text ? "" : "0"; }

using Rows = std::vector<std::pair<std::string, std::string>>;

// Reads every flag (and so exits 2 on a malformed value: the forked checks rely on it).
Rows readAll() {
    (void)v18::graphRules();
    (void)v18::resolverRules();
    (void)v18::hooks();
    return v18::effective();
}

// ---- 1. registry ----------------------------------------------------------------------------

void registry() {
    check(static_cast<int>(kFlags.size()) == v18::kFlagCount, "37 flags listed");
    for (const Flag& f : kFlags) {
        const env::Spec* s = env::find(f.name);
        check(s != nullptr, std::string(f.name) + " is registered");
        if (!s) continue;
        switch (f.type) {
            case Type::Binary:
                check(s->kind == env::Kind::Binary, std::string(f.name) + " is a 0/1 flag");
                break;
            case Type::Ratio:
                check(s->kind == env::Kind::Real, std::string(f.name) + " is a real flag");
                check(s->rlo == 0.0 && s->rhi == f.hi,
                      std::string(f.name) + " accepts [0, " + std::to_string(f.hi) + "]");
                break;
            case Type::Text:
                check(s->kind == env::Kind::Text, std::string(f.name) + " is a text flag");
                break;
        }
    }
}

// ---- 2. unset = off ---------------------------------------------------------------------------

void defaultsOff() {
    testenv::clearTesseractEnv();
    const v18::GraphRules g = v18::graphRules();
    const v18::ResolverRules r = v18::resolverRules();
    const v18::Hooks h = v18::hooks();
    check(!g.any(), "unset: no graph rule is on");
    check(g.spadesBulgeRatio == 0.0 && g.spadesTipRctc == 0.0 && g.pathBulge == 0.0, "unset: graph ratios are 0");
    check(!r.any() && r.spadesRrSupportRatio == 0.0, "unset: no resolver rule is on");
    check(!h.any() && !h.ledger && !h.evaluate && h.evalMapper.empty() && h.graphFigureCmd.empty(),
          "unset: ledger, evaluation and figure are off");
    const Rows rows = v18::effective();
    check(rows.size() == kFlags.size(), "effective() has one row per flag");
    for (size_t i = 0; i < rows.size() && i < kFlags.size(); ++i) {
        check(rows[i].first == kFlags[i].name, std::string("effective() row order: ") + kFlags[i].name);
        check(rows[i].second == offValue(kFlags[i]), std::string("unset reads as off: ") + kFlags[i].name);
    }
}

// ---- 3. each flag moves exactly its own field -------------------------------------------------

void oneAtATime() {
    testenv::clearTesseractEnv();
    const Rows base = v18::effective();
    for (size_t i = 0; i < kFlags.size(); ++i) {
        const Flag& f = kFlags[i];
        std::vector<std::string> values;
        if (f.type == Type::Binary) values = {"1"};
        else if (f.type == Type::Ratio) values = {"0.2", "0.5", "1"};
        else values = {"/opt/tools/bin/minimap2", "plastr draw --min-length 1000"};
        for (const std::string& v : values) {
            setenv(f.name, v.c_str(), 1);
            const Rows rows = v18::effective();
            bool onlyOwn = rows.size() == base.size();
            for (size_t j = 0; onlyOwn && j < rows.size(); ++j) {
                if (j == i) onlyOwn = rows[j].second == v;
                else onlyOwn = rows[j].second == base[j].second;
            }
            check(onlyOwn, std::string(f.name) + "=" + v + " changes its own field only, to that value");
            const bool anyGraph = v18::graphRules().any(), anyRes = v18::resolverRules().any(),
                       anyHook = v18::hooks().any();
            // groups by name: the WP-G flag is last in the table but belongs to the graph group
            const bool isGuards = std::string(f.name) == "TESSERACT_BUBBLE_GUARDS";
            const bool inGraph = i < 17 || isGuards, inHook = i >= 32 && !isGuards;
            check(anyGraph == inGraph && anyRes == (!inGraph && !inHook) && anyHook == inHook,
                  std::string(f.name) + "=" + v + " is seen by any() of its own group only");
        }
        // explicitly off, then a second value in the same process: no caching anywhere
        setenv(f.name, offValue(f), 1);
        check(v18::effective() == base, std::string(f.name) + " set to its off value reads as unset");
        unsetenv(f.name);
    }
    // the exact doubles
    setenv("TESSERACT_SPADES_BULGE_RATIO", "0.5", 1);
    setenv("TESSERACT_PATH_BULGE", "0.2", 1);
    setenv("TESSERACT_SPADES_TIP_RCTC", "2.0", 1);
    setenv("TESSERACT_SPADES_RR_SUPPORT_RATIO", "0.3", 1);
    const v18::GraphRules g = v18::graphRules();
    check(g.spadesBulgeRatio == 0.5 && g.pathBulge == 0.2 && g.spadesTipRctc == 2.0,
          "ratios are read as the doubles strtod gives");
    check(v18::resolverRules().spadesRrSupportRatio == 0.3, "resolver ratio read exactly");
    setenv("TESSERACT_PATH_BULGE", "0.35", 1);
    check(v18::graphRules().pathBulge == 0.35, "a changed value is seen by the next read");
    // range edges are accepted
    setenv("TESSERACT_SPADES_BULGE_RATIO", "2", 1);
    setenv("TESSERACT_SPADES_TIP_RCTC", "10", 1);
    setenv("TESSERACT_PATH_BULGE", "1", 1);
    setenv("TESSERACT_SPADES_RR_SUPPORT_RATIO", "1", 1);
    const v18::GraphRules e = v18::graphRules();
    check(e.spadesBulgeRatio == 2.0 && e.spadesTipRctc == 10.0 && e.pathBulge == 1.0 &&
              v18::resolverRules().spadesRrSupportRatio == 1.0,
          "upper range edges are accepted");
    testenv::clearTesseractEnv();
}

// ---- 4. malformed values exit 2 ---------------------------------------------------------------

void rejections() {
    testenv::clearTesseractEnv();
    for (const Flag& f : kFlags) {
        std::vector<std::string> bad;
        if (f.type == Type::Binary) bad = {"2", "true", "on", "", "-1", "01", "1.0"};
        else if (f.type == Type::Ratio) {
            char over[32];
            std::snprintf(over, sizeof over, "%g", f.hi + 0.01);
            bad = {"-0.1", over, "abc", "", "nan", "inf", " 0.2", "0.2x"};
        }
        for (const std::string& v : bad) {
            const bool rejected = exitsWithEnvError(f.name, [&] {
                setenv(f.name, v.c_str(), 1);
                (void)readAll();
            });
            check(rejected, std::string(f.name) + "='" + v + "' exits 2 and names the flag");
        }
    }
    // validateEnvironment, as main() runs it before any work: [config] lines for set flags.
    setenv("TESSERACT_PATH_BULGE", "0.2", 1);
    setenv("TESSERACT_LEDGER", "1", 1);
    setenv("TESSERACT_GRAPH_FIGURE_CMD", "plastr draw", 1);
    std::FILE* log = std::tmpfile();
    const int rc = env::validateEnvironment(log);
    std::rewind(log);
    std::string out;
    char buf[1024];
    size_t n = 0;
    while ((n = std::fread(buf, 1, sizeof buf, log)) > 0) out.append(buf, n);
    std::fclose(log);
    check(rc == 0 && out == "[config] TESSERACT_GRAPH_FIGURE_CMD=plastr draw\n"
                            "[config] TESSERACT_LEDGER=1 (on)\n"
                            "[config] TESSERACT_PATH_BULGE=0.2\n",
          "validateEnvironment records the v1.8 flags that are set:\n" + out);
    setenv("TESSERACT_SPADES_BULGE_RATIO", "2.5", 1);
    log = std::tmpfile();
    check(env::validateEnvironment(log) == 2, "an out-of-range ratio fails startup validation");
    std::fclose(log);
    testenv::clearTesseractEnv();
}

// ---- 5. explicit off == unset, on a hand-built graph ------------------------------------------

void link(UnitigGraph& g, uint32_t u, int ue, uint32_t v, int ve) {
    g.nodes[u].ends[ue].push_back({v, static_cast<uint8_t>(ve)});
    g.nodes[v].ends[ve].push_back({u, static_cast<uint8_t>(ue)});
}

// k=21. A trunk X forks into Y (40x) and a short weak tip T (5x); Y runs into a single-base
// bubble with a strong arm B1 (40x) and a weak arm B2 (6x) that rejoin into Z; Z forks into
// two strong exits. Every link is a real (k-1)-overlap, so validate() holds before and after.
struct Outcome {
    bool validBefore = false, validAfter = false;
    size_t live = 0, rounds = 0;
    std::vector<std::pair<std::string, double>> unitigs;   // sorted (sequence, coverage)
    bool operator==(const Outcome& o) const {
        return validBefore == o.validBefore && validAfter == o.validAfter && live == o.live &&
               rounds == o.rounds && unitigs == o.unitigs;
    }
};

Outcome simplifyFixture() {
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
    // A single-base bubble as a de Bruijn graph spells it: each arm is 2k-1 bases, the last
    // k-1 of Y, the differing base, the first k-1 of Z, so every k-mer of an arm holds that base.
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
    Outcome o;
    o.validBefore = g.validate().empty();
    if (!o.validBefore) return o;
    std::vector<SimplifyRoundStats> rounds;
    g.simplify(40.0, 100, false, 0.35, 12, &rounds, 0.0);
    o.validAfter = g.validate().empty();
    o.rounds = rounds.size();
    for (const Unitig& u : g.nodes) {
        if (u.deleted) continue;
        ++o.live;
        o.unitigs.emplace_back(u.seq, u.coverage);
    }
    std::sort(o.unitigs.begin(), o.unitigs.end());
    return o;
}

void explicitOffIsUnset() {
    testenv::clearTesseractEnv();
    const Outcome unset = simplifyFixture();
    check(unset.validBefore, "fixture: the hand-built graph is a valid de Bruijn unitig graph");
    check(unset.validAfter, "fixture: still valid after simplify()");
    check(unset.live < 8, "fixture: simplify() does remove something (the tip, the weak arm), " +
                              std::to_string(unset.live) + " unitigs left");

    for (const Flag& f : kFlags) setenv(f.name, offValue(f), 1);
    const Outcome allOff = simplifyFixture();
    check(allOff == unset, "every v1.8 flag set to its off value: the same graph as a clean environment");
    testenv::clearTesseractEnv();

    for (const Flag& f : kFlags) {
        setenv(f.name, offValue(f), 1);
        check(simplifyFixture() == unset, std::string(f.name) + " set to its off value alone: same graph");
        unsetenv(f.name);
    }
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    registry();
    defaultsOff();
    oneAtATime();
    rejections();
    explicitOffIsUnset();
    std::printf("test_v18_flags: %s (%d checks, %d failure%s)\n", failures ? "FAILED" : "ALL PASSED",
                checks, failures, failures == 1 ? "" : "s");
    return failures ? 1 : 0;
}
