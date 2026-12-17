// v1.8 WP-DM: the decision-matrix engine, src/decision_matrix.{h,cpp}.
//
//   1. Clopper-Pearson: closed forms (bad = 0), the bounds quoted in DECISION_MATRIX.md 4.4 / 5.3,
//      monotone in n and bad, 1 for n = 0 or bad = n.
//   2. The parser: header tokens, comments, CRLF, spacing, every error names the line, a failed
//      load leaves the matrix untouched.
//   3. Predicates: strict and inclusive bounds, a NaN feature never satisfies a clause, named
//      bounds, named constants, feature-to-feature clauses.
//   4. Precedence: priority order, file order on equal priority, guard before act, veto before
//      accept, class default when nothing matches.
//   5. Demotion: status audit, n < min_n, upper > tau (tau_remove vs tau_join), fixed rows and
//      protect / defer / label rows are never demoted.
//   6. The compiled-in table: every class has a default, cell ids are unique, it round-trips
//      through toTsv(), and the documented cases give the documented cells (CON.2, CON.3, the
//      JOIN.0 veto on NODE_140 / 151 / 181 / 160).
//   7. The engine: mode 0 does nothing (I1: no evaluation, no count, no ledger row, no file read),
//      audit never acts (I2), act acts only for the classes in the mask, every evaluation writes
//      one ledger row with the cell id (I4) in full mode, sampling, thread safety, the flags.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unistd.h>
#include <vector>

#include "decision_matrix.h"
#include "envflags.h"
#include "env_reject.h"
#include "ledger.h"
#include "test_env.h"
#include "v18_flags.h"

using namespace ts;
using namespace ts::dm;
namespace fs = std::filesystem;

namespace {

int checks = 0, failures = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failures; std::printf("  FAIL  %s\n", what.c_str()); }
}
bool near(double a, double b, double tol) { return std::fabs(a - b) <= tol; }

const double NaN = std::numeric_limits<double>::quiet_NaN();

std::vector<std::string> lines(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    std::vector<std::string> out;
    std::string l;
    while (std::getline(in, l)) out.push_back(l);
    return out;
}

// A one-class matrix from rows "cell prio label status predicate n bad".
std::string table(const std::string& cls, const std::vector<std::string>& rows, const std::string& head = "") {
    std::string t = head;
    for (const std::string& r : rows) {
        std::string line = cls + '\t';
        for (char c : r) line += (c == ' ' ? '\t' : c);   // a space separates columns; predicates have none
        t += line + '\n';
    }
    return t;
}

Matrix mustParse(const std::string& text) {
    Matrix m;
    std::string err;
    if (!m.parse(text, "t", err)) { std::printf("  parse error: %s\n", err.c_str()); ++failures; }
    return m;
}

std::string parseError(const std::string& text) {
    Matrix m;
    std::string err;
    return m.parse(text, "t", err) ? std::string() : err;
}

// ------------------------------------------------------------------ 1. Clopper-Pearson

void clopper() {
    for (long long n : {1LL, 5LL, 20LL, 196LL, 5000LL})
        check(near(clopperPearsonUpper(n, 0), 1.0 - std::pow(0.05, 1.0 / n), 1e-9),
              "CP bad=0 closed form n=" + std::to_string(n));
    // DECISION_MATRIX.md: CON.2 3/196 = 0.039, BR.1 1/109 = 0.043, CON.3 8/139 = 0.101, CON.4 14/142 = 0.150.
    check(near(clopperPearsonUpper(196, 3), 0.039, 0.0015), "CP 3/196 = 0.039 (got " + std::to_string(clopperPearsonUpper(196, 3)) + ")");
    check(near(clopperPearsonUpper(109, 1), 0.043, 0.0015), "CP 1/109 = 0.043");
    check(near(clopperPearsonUpper(139, 8), 0.101, 0.0015), "CP 8/139 = 0.101");
    check(near(clopperPearsonUpper(142, 14), 0.150, 0.0015), "CP 14/142 = 0.150");
    check(clopperPearsonUpper(0, 0) == 1.0, "CP n=0 -> 1");
    check(clopperPearsonUpper(10, 10) == 1.0, "CP bad=n -> 1");
    check(clopperPearsonUpper(100, 2) < clopperPearsonUpper(100, 3), "CP increases with bad");
    check(clopperPearsonUpper(200, 3) < clopperPearsonUpper(100, 3), "CP decreases with n");
    check(clopperPearsonUpper(100, 3, 0.99) > clopperPearsonUpper(100, 3, 0.95), "CP increases with confidence");
    // The bound really is the 95th percentile: P(X <= bad | n, p_u) = 0.05.
    const long long n = 50, bad = 4;
    const double p = clopperPearsonUpper(n, bad);
    double cdf = 0, term = std::pow(1 - p, n);
    for (long long x = 0; x <= bad; ++x) {
        cdf += term;
        term *= static_cast<double>(n - x) / (x + 1) * p / (1 - p);
    }
    check(near(cdf, 0.05, 1e-6), "CP: binomial cdf at the bound is 0.05");
}

// ------------------------------------------------------------------ 2. parser

void parser() {
    const std::string good =
        "#dm_version=2\n#tau_remove=0.04  #tau_join=0.02  #min_n=30\n"
        "# a comment line with no key\n\n"
        "class\tcell\tprio\tverdict\tstatus\tpredicate\tn\tbad\tupper\tsource\n"
        "TIP\tT.1\t20\tREMOVE\tact\t len_k <= L_tip_s ; r < 1.0 \t100\t2\t.\tsrc a\n"
        "TIP\tT.2\t10\tKEEP\tact\tn_sib==0\n"
        "TIP\tT.9\t90\tKEEP\tact\t\n";
    Matrix m = mustParse(good);
    check(m.version == 2 && near(m.tauRemove, 0.04, 1e-12) && near(m.tauJoin, 0.02, 1e-12) && m.minN == 30,
          "header tokens #dm_version #tau_remove #tau_join #min_n (several on one line)");
    check(m.rows().size() == 3, "3 rows, comments, blank line and column header skipped");
    const std::vector<const Row*> tips = m.rowsOf(Class::TIP);
    check(tips.size() == 3 && tips[0]->cell == "T.2" && tips[1]->cell == "T.1" && tips[2]->cell == "T.9",
          "rows come back in priority order");
    const Row* t1 = m.find("T.1");
    check(t1 && t1->predicate == "len_k<=L_tip_s;r<1.0" && t1->clauses.size() == 2, "spaces inside a predicate are normalised");
    check(t1 && t1->n == 100 && t1->bad == 2 && near(t1->upper, clopperPearsonUpper(100, 2), 1e-9),
          "upper '.' is computed from n and bad");
    check(t1 && t1->source == "src a", "source column kept");
    const Row* t2 = m.find("T.2");
    check(t2 && t2->predicate == "n_sib=0" && t2->n == 0 && t2->upper < 0, "'==' is read as '=', short rows allowed, n=0 has no upper");
    const Row* t9 = m.find("T.9");
    check(t9 && t9->clauses.empty(), "an empty predicate is the empty conjunction");
    check(m.find("nope") == nullptr, "find() of an unknown cell is null");

    // CRLF files
    Matrix c = mustParse("TIP\tA\t1\tKEEP\tact\tlen_k>3\r\nTIP\tB\t2\tREMOVE\tact\t\r\n");
    check(c.rows().size() == 2 && c.find("A")->predicate == "len_k>3", "CRLF line ends");

    // explicit upper is trusted
    Matrix e = mustParse("CON\tX\t1\tREMOVE\tact\tr_lo<0.1\t500\t1\t0.04\n");
    check(near(e.find("X")->upper, 0.04, 1e-12), "an explicit upper is kept as written");

    // errors, each naming the line
    struct Bad { const char* text; const char* needle; };
    const Bad bads[] = {
        {"NOPE\tA\t1\tKEEP\tact\t\n", "unknown class"},
        {"TIP\tA\t1\tFLY\tact\t\n", "unknown verdict"},
        {"TIP\tA\t1\tACCEPT\tact\t\n", "not allowed in class TIP"},
        {"JOIN\tA\t1\tREMOVE\tact\t\n", "not allowed in class JOIN"},
        {"CON\tA\t1\tUNIQUE\tact\t\n", "not allowed in class CON"},
        {"TIP\tA\tx\tKEEP\tact\t\n", "bad priority"},
        {"TIP\tA\t1\tKEEP\tmaybe\t\n", "status must be"},
        {"TIP\tA\t1\tKEEP\tact\n", "at least 6"},
        {"TIP\tA\t1\tKEEP\tact\tbogus<3\n", "unknown feature 'bogus'"},
        {"TIP\tA\t1\tKEEP\tact\tlen_k\n", "no operator"},
        {"TIP\tA\t1\tKEEP\tact\tlen_k<\n", "no value"},
        {"TIP\tA\t1\tKEEP\tact\tlen_k<nonsense\n", "unknown value 'nonsense'"},
        {"TIP\tA\t1\tKEEP\tact\t\t10\t11\n", "must be 0..n"},
        {"TIP\tA\t1\tKEEP\tact\t\tten\n", "bad n"},
        {"TIP\tA\t1\tKEEP\tact\t\t10\t1\t1.5\n", "bad upper"},
        {"TIP\tA\t1\tKEEP\tact\t\nTIP\tA\t2\tKEEP\tact\t\n", "duplicate cell id"},
        {"#tau_remove=2\n", "#tau_remove"},
        {"#min_n=abc\n", "#min_n"},
        {"TIP\t\t1\tKEEP\tact\t\n", "empty cell id"},
    };
    for (const Bad& b : bads) {
        const std::string err = parseError(b.text);
        check(!err.empty() && err.find(b.needle) != std::string::npos && err.find("t:") == 0,
              std::string("error '") + b.needle + "' names the file and line (got: " + err + ")");
    }
    check(parseError(std::string("TIP\tA\t1\tKEEP\tact\t\n\nTIP\tB\t1\tFLY\tact\t\n")).find("t:3:") == 0, "the line number is the file's");

    // a failed parse leaves the matrix as it was
    Matrix keep = mustParse("TIP\tA\t1\tKEEP\tact\t\n");
    std::string err;
    check(!keep.parse("TIP\tA\t1\tFLY\tact\t\n", "t", err) && keep.rows().size() == 1 && keep.find("A"), "a failed parse leaves the matrix unchanged");
    check(!keep.load("/nonexistent/dm.tsv", err) && err.find("cannot open") != std::string::npos, "load: a missing file is an error");

    // load from a file
    const fs::path f = fs::temp_directory_path() / ("dm_load_" + std::to_string(::getpid()) + ".tsv");
    { std::ofstream o(f); o << good; }
    Matrix l;
    check(l.load(f.string(), err) && l.rows().size() == 3, "load: reads a file");
    fs::remove(f);

    // every feature and bound name is usable as written in a predicate
    for (const std::string& n : featureNames()) {
        const std::string e2 = parseError("TIP\tA\t1\tKEEP\tact\t" + n + ">=0\n");
        check(e2.empty(), "feature name accepted: " + n);
    }
    for (const std::string& n : boundNames()) {
        const std::vector<std::string> fnames = featureNames();
        if (std::find(fnames.begin(), fnames.end(), n) != fnames.end()) {
            // a name that is both a bound and a feature (r) is ambiguous on the right-hand side: an error, not a silent shadow
            check(!parseError("TIP\tA\t1\tKEEP\tact\tlen_k<=" + n + "\n").empty(), "ambiguous bound/feature name refused on the RHS: " + n);
            continue;
        }
        const std::string e2 = parseError("TIP\tA\t1\tKEEP\tact\tlen_k<=" + n + "\n");
        check(e2.empty(), "bound name accepted: " + n);
    }
}

// ------------------------------------------------------------------ 3. predicates

void predicates() {
    Bounds b = Bounds::spades(301, 127);
    Features f;
    // strict and inclusive
    Matrix m = mustParse(table("TIP", {"lt 10 REMOVE fixed r<0.5 0 0", "le 20 REMOVE fixed r<=0.5 0 0", "ge 30 REMOVE fixed r>=0.5 0 0", "gt 40 REMOVE fixed r>0.5 0 0"}));
    f.r = 0.5;
    check(m.evaluate(Class::TIP, f, b).cell == "le", "r=0.5: '<' fails, '<=' fires");
    f.r = 0.4999;
    check(m.evaluate(Class::TIP, f, b).cell == "lt", "r=0.4999: '<' fires");
    f.r = 0.5001;
    check(m.evaluate(Class::TIP, f, b).cell == "ge", "r=0.5001: '<' and '<=' fail, '>=' fires before '>'");
    Matrix m2 = mustParse(table("TIP", {"gt 10 REMOVE fixed r>0.5 0 0", "eq 20 REMOVE fixed r=0.5 0 0", "ne 30 REMOVE fixed r!=0.5 0 0"}));
    f.r = 0.5;
    check(m2.evaluate(Class::TIP, f, b).cell == "eq", "'=' fires on equality");
    f.r = 0.7;
    check(m2.evaluate(Class::TIP, f, b).cell == "gt", "'>' before '!='");
    f.r = 0.1;
    check(m2.evaluate(Class::TIP, f, b).cell == "ne", "'!=' fires");

    // a NaN feature never satisfies a clause; a conjunction needs every clause
    Matrix m3 = mustParse(table("CON", {"a 10 REMOVE fixed r_lo<0.1;d_rel<0.25 0 0"}));
    Features g;
    g.r_lo = 0.05;
    check(!m3.evaluate(Class::CON, g, b).matched, "d_rel unknown: the row does not match");
    g.d_rel = 0.2;
    check(m3.evaluate(Class::CON, g, b).matched, "both known and true: matches");
    g.d_rel = 0.25;
    check(!m3.evaluate(Class::CON, g, b).matched, "d_rel=0.25 fails '<0.25'");
    Matrix m4 = mustParse(table("CON", {"ne 10 REMOVE fixed d_rel!=0.5 0 0"}));
    check(!m4.evaluate(Class::CON, Features(), b).matched, "NaN != 0.5 is false, not true");

    // named bounds: SPAdes grid at RL 301, k 127 (DECISION_MATRIX.md 4.1)
    check(b.L_tip_s == 441 && b.L_tip_l == 1260 && b.L_ec == 1259 && b.L_bulge == 378, "Bounds::spades(301, 127) = 441 / 1260 / 1259 / 378");
    check(b.L_iso == 301, "L_iso = max(RL, 150)");
    Bounds t = Bounds::tesseract(301, 127);
    check(t.L_tip_s + 126 == 444 && t.L_tip_l + 126 == 1270 && t.L_ec + 126 == 1269 && t.L_bulge + 126 == 602,
          "Bounds::tesseract(301, 127) in bp = 444 / 1270 / 1269 / 602");
    Matrix m5 = mustParse(table("TIP", {"short 10 REMOVE fixed len_k<=L_tip_s 0 0", "long 20 REMOVE fixed len_k<=L_tip_l 0 0"}));
    Features h;
    h.len_k = 441;
    check(m5.evaluate(Class::TIP, h, b).cell == "short", "len_k=441 <= L_tip_s");
    h.len_k = 442;
    check(m5.evaluate(Class::TIP, h, b).cell == "long", "len_k=442 > L_tip_s");
    h.len_k = 1261;
    check(!m5.evaluate(Class::TIP, h, b).matched, "len_k=1261 beyond both");
    b.L_tip_s = 500;
    h.len_k = 442;
    check(m5.evaluate(Class::TIP, h, b).cell == "short", "the bound is read at evaluation time (changed Bounds)");

    // constants
    Matrix m6 = mustParse(table("CON", {"br 10 DEFER act topo=t_branch;s_model<=sm_nb 0 0", "cn 20 DEFER act topo=t_connector 0 0"}));
    Features k;
    k.topo = topo::kBranch;
    k.s_model = 3;
    check(m6.evaluate(Class::CON, k, b).cell != "br", "s_model=peak (3) fails '<= sm_nb'");
    k.s_model = 2;
    check(m6.evaluate(Class::CON, k, b).cell == "br", "topo=t_branch and s_model=nb");
    k.topo = topo::kConnector;
    check(m6.evaluate(Class::CON, k, b).cell == "cn", "t_connector");

    // feature to feature, derived features
    Matrix m7 = mustParse(table("JOIN", {"v 10 REFUSE act PP<=pp_veto_bound;pa_ap_min>=3 0 0"}));
    Features j;
    j.PP = 2; j.PA = 11; j.AP = 13;
    check(m7.evaluate(Class::JOIN, j, b).cell == "v", "PP <= pp_veto_bound (feature to feature)");
    Features d = j;
    d.derive();
    check(near(d.pp_veto_bound, 2.88, 1e-9) && d.pa_ap_sum == 24 && d.pa_ap_min == 11 && d.pa_ap_max == 13 && d.pp_rival3 == 39,
          "derive(): veto bound, sums, rival x3");
    Features z;
    z.PA = 0; z.AP = 0;
    z.derive();
    check(z.pp_veto_bound == 1.0, "derive(): the veto bound floors at 1");
    Features s;
    s.best = 3; s.second = 0;
    s.derive();
    check(std::isinf(s.best_over_second), "derive(): best/0 = +inf");
    s = Features();
    s.best = 3; s.second = 2;
    s.derive();
    check(near(s.best_over_second, 1.5, 1e-12), "derive(): best/second");
    s = Features();
    s.depth = 12; s.s_exp = 48;
    s.derive();
    check(near(s.d_rel, 0.25, 1e-12), "derive(): d_rel = depth / s");
    s = Features();
    s.depth = 12; s.s_exp = 48; s.d_rel = 0.9;
    s.derive();
    check(s.d_rel == 0.9, "derive() keeps a value the caller set");
    s = Features();
    s.depth = 12; s.s_exp = 0;
    s.derive();
    check(std::isnan(s.d_rel), "derive(): no d_rel when s is 0");
}

// ------------------------------------------------------------------ 4. precedence

void precedence() {
    const Bounds b = Bounds::spades(301, 127);
    Features f;
    f.r = 0.05; f.d_rel = 0.1; f.dead_end_delta = 0;

    Matrix m = mustParse(table("CON", {
        "late 50 REMOVE fixed r<0.1 0 0",
        "early 10 DEFER act r<0.1 0 0",
        "mid 30 KEEP act r<0.1 0 0"}));
    check(m.evaluate(Class::CON, f, b).cell == "early", "lowest priority number is tried first");
    check(m.rowsOf(Class::CON)[0]->cell == "early" && m.rowsOf(Class::CON)[2]->cell == "late", "rowsOf() is in evaluation order");

    Matrix t = mustParse(table("CON", {"second 10 KEEP act r<0.1 0 0", "first 10 REMOVE fixed r<0.1 0 0"}));
    t = mustParse(table("CON", {"first 10 REMOVE fixed r<0.1 0 0", "second 10 KEEP act r<0.1 0 0"}));
    check(t.evaluate(Class::CON, f, b).cell == "first", "equal priority: file order decides");

    // rows of another class are never consulted
    Matrix mix = mustParse(table("TIP", {"tip 10 KEEP act r<0.1 0 0"}) + table("CON", {"con 10 DEFER act r<0.1 0 0"}));
    check(mix.evaluate(Class::CON, f, b).cell == "con" && mix.evaluate(Class::TIP, f, b).cell == "tip", "evaluation is per class");
    check(mix.rowsOf(Class::JOIN).empty(), "rowsOf() of an empty class");

    // no match: class defaults
    Matrix none = mustParse(table("CON", {"never 10 REMOVE fixed r>5 0 0"}));
    Decision d = none.evaluate(Class::CON, f, b);
    check(!d.matched && d.cell == "CON.none" && d.effective == Verdict::Protect && d.label == "KEEP" && d.row == nullptr, "no row: CON defaults to KEEP");
    d = none.evaluate(Class::TIP, f, b);
    check(d.label == "KEEP" && d.effective == Verdict::Protect, "TIP default KEEP");
    d = none.evaluate(Class::JOIN, f, b);
    check(d.label == "DEFER" && d.effective == Verdict::Defer && d.cell == "JOIN.none", "JOIN default DEFER");
    d = none.evaluate(Class::GAP, f, b);
    check(d.label == "DEFER", "GAP default DEFER");
    d = none.evaluate(Class::REP, f, b);
    check(d.label == "UNSURE" && d.effective == Verdict::Defer, "REP default UNSURE");
    check(!d.acted && !d.binding, "evaluate() never sets acted or binding");

    // the matrix, not the caller, holds the order: the default table's guard beats its act rows
    const Matrix dm = Matrix::defaults();
    Features c;
    c.len_k = 300; c.r_lo = 0.05; c.r_hi = 0.08; c.d_rel = 0.1; c.dead_end_delta = 0;
    d = dm.evaluate(Class::CON, c, b);
    check(d.cell == "CON.1", "default CON: r_hi<0.1 is CON.1 (present rule), got " + d.cell);
    c.dead_end_delta = 1;
    d = dm.evaluate(Class::CON, c, b);
    check(d.cell == "CON.0b" && d.label == "KEEP", "default CON: dead_end_delta>0 guard beats the REMOVE rows");
    c.dead_end_delta = 0; c.len_k = 2000;
    check(dm.evaluate(Class::CON, c, b).cell == "CON.0a", "default CON: longer than L_ec is kept");
    c.len_k = 300; c.d_rel = 0.8;
    check(dm.evaluate(Class::CON, c, b).cell == "CON.0c", "default CON: d_rel>=0.75 is kept");
}

// ------------------------------------------------------------------ 5. demotion

void demotion() {
    const Bounds b = Bounds::spades(301, 127);
    Features f;
    f.r = 0.05;
    const std::string head = "#tau_remove=0.05  #tau_join=0.01  #min_n=50\n";
    auto one = [&](const std::string& cls, const std::string& label, const std::string& status, const std::string& n, const std::string& bad) {
        return mustParse(table(cls, {"x 10 " + label + " " + status + " r<0.1 " + n + " " + bad}, head));
    };
    // fully calibrated: 0 of 200 -> upper 0.0149 <= 0.05
    Decision d = one("CON", "REMOVE", "act", "200", "0").evaluate(Class::CON, f, b);
    check(d.matched && !d.demoted && d.effective == Verdict::Act && d.label == "REMOVE", "n=200, 0 bad: REMOVE stands");
    d = one("CON", "REMOVE", "act", "49", "0").evaluate(Class::CON, f, b);
    check(d.demoted && d.why == "n<min_n" && d.effective == Verdict::Defer && d.label == "DEFER" && d.nominalLabel == "REMOVE" && d.nominal == Verdict::Act,
          "n=49 < min_n 50: demoted to DEFER, nominal kept");
    d = one("CON", "REMOVE", "act", "50", "0").evaluate(Class::CON, f, b);
    check(d.demoted && d.why == "upper>tau", "0/50 reaches min_n but its upper 0.0582 > tau_remove");
    d = one("CON", "REMOVE", "act", "400", "8").evaluate(Class::CON, f, b);
    check(!d.demoted && d.effective == Verdict::Act, "8/400: upper 0.036 <= tau_remove, stands");
    d = one("CON", "REMOVE", "act", "139", "8").evaluate(Class::CON, f, b);
    check(d.demoted && d.why == "upper>tau", "8/139 (CON.3): upper 0.101 > 0.05 demoted");
    d = one("CON", "REMOVE", "act", "0", "0").evaluate(Class::CON, f, b);
    check(d.demoted && d.why == "n<min_n", "n=0: demoted");
    d = one("CON", "REMOVE", "audit", "100000", "0").evaluate(Class::CON, f, b);
    check(d.demoted && d.why == "status=audit", "status audit is demoted whatever its counts");
    d = one("CON", "REMOVE", "fixed", "0", "0").evaluate(Class::CON, f, b);
    check(!d.demoted && d.effective == Verdict::Act, "status fixed (the present rule) is never demoted");
    d = one("CON", "REMOVE", "fixed", "10", "9").evaluate(Class::CON, f, b);
    check(!d.demoted, "status fixed ignores even bad counts");
    // tau_join for JOIN and GAP
    Features j;
    j.PP = 5; j.PA = 0; j.AP = 0;
    Matrix jm = mustParse(table("JOIN", {"a 10 ACCEPT act PP>=3 300 2", "c 5 ACCEPT act PP>=100 300 0"}, head));
    jm = mustParse(table("JOIN", {"a 10 ACCEPT act PP>=3 300 2"}, head));
    d = jm.evaluate(Class::JOIN, j, b);
    check(d.demoted && d.why == "upper>tau", "JOIN 2/300: upper 0.0198 > tau_join 0.01");
    jm = mustParse(table("JOIN", {"a 10 ACCEPT act PP>=3 3000 2"}, head));
    d = jm.evaluate(Class::JOIN, j, b);
    check(!d.demoted, "JOIN 2/3000: upper 0.0019 <= tau_join");
    Matrix gm = mustParse(table("GAP", {"a 10 ACCEPT act PP>=3 300 2"}, head));
    check(gm.evaluate(Class::GAP, j, b).demoted, "GAP uses tau_join too");
    Matrix cm = mustParse(table("CON", {"a 10 REMOVE act r<0.1 300 2"}, head));
    check(!cm.evaluate(Class::CON, f, b).demoted, "the same 2/300 passes tau_remove 0.05 for a graph class");
    // header taus and min_n apply
    Matrix strict = mustParse(table("CON", {"a 10 REMOVE act r<0.1 300 2"}, "#tau_remove=0.01  #min_n=500\n"));
    d = strict.evaluate(Class::CON, f, b);
    check(d.demoted && d.why == "n<min_n", "#min_n=500 demotes n=300");
    // protect, defer and label rows are not demoted
    Matrix pm = mustParse(table("CON", {"k 10 KEEP act r<0.1 0 0"}, head));
    d = pm.evaluate(Class::CON, f, b);
    check(!d.demoted && d.effective == Verdict::Protect, "a KEEP row with n=0 is not demoted");
    pm = mustParse(table("CON", {"k 10 DEFER act r<0.1 0 0"}, head));
    check(!pm.evaluate(Class::CON, f, b).demoted, "a DEFER row is not demoted");
    pm = mustParse(table("REP", {"u 10 UNIQUE act r<0.1 0 0"}, head));
    d = pm.evaluate(Class::REP, f, b);
    check(!d.demoted && d.effective == Verdict::Act && d.label == "UNIQUE", "a UNIQUE label is not a removal: no calibration");
    pm = mustParse(table("REP", {"u 10 UNIQUE audit r<0.1 0 0"}, head));
    d = pm.evaluate(Class::REP, f, b);
    check(d.demoted && d.why == "status=audit" && d.effective == Verdict::Defer && d.label == "UNSURE",
          "dm_ledger-9: a UNIQUE row with status audit is demoted to UNSURE");
    pm = mustParse(table("JOIN", {"r 10 REFUSE act PP>=0 0 0"}, head));
    j.PP = 1;
    check(pm.evaluate(Class::JOIN, j, b).effective == Verdict::Protect, "a REFUSE row is honoured with n=0");
    // review finding 1: a demoted act row must not shadow a later matching `fixed` row
    {
        Matrix sm = mustParse(table("TIP", {"a 10 REMOVE act r<0.5 0 0", "f 20 REMOVE fixed r<0.5 0 0"}, head));
        Features tf;
        tf.r = 0.1;
        Decision sd = sm.evaluate(Class::TIP, tf, b);
        check(sd.cell == "f" && !sd.demoted && sd.effective == Verdict::Act && sd.shadowed == "a",
              "a demoted act row falls through to the fixed row (1.7 behaviour kept), shadowed recorded");
        sm = mustParse(table("TIP", {"a 10 REMOVE act r<0.5 0 0", "g 20 REMOVE act r<0.5 0 0"}, head));
        sd = sm.evaluate(Class::TIP, tf, b);
        check(sd.cell == "a" && sd.demoted && sd.effective == Verdict::Defer, "without a fixed row the demoted DEFER stands");
        // finding 3: a protect row skipped for a NaN feature is recorded
        sm = mustParse(table("JOIN", {"v 10 REFUSE act pa_ap_min>=3 0 0"}, head));
        Features jf;
        jf.PP = 1;
        sd = sm.evaluate(Class::JOIN, jf, b);
        check(sd.unknown == "v:pa_ap_min", "a REFUSE row skipped for a NaN feature is recorded in unknown, got " + sd.unknown);
    }
    // demotion() on its own
    const Matrix dm = Matrix::defaults();
    check(dm.demotion(*dm.find("CON.2")).empty(), "default CON.2 (3/196) stands");
    check(dm.demotion(*dm.find("CON.3")) == "upper>tau", "default CON.3 (8/139) is a candidate only");
    check(dm.demotion(*dm.find("BR.1")).empty(), "default BR.1 (1/109) stands");
    check(dm.demotion(*dm.find("BUL.1")).empty(), "default BUL.1 stands");
    check(dm.demotion(*dm.find("TIP.3")) == "n<min_n", "default TIP.3 has no counts: DEFER until labelled");
    check(dm.demotion(*dm.find("TIP.1")).empty() && dm.demotion(*dm.find("CON.1")).empty(), "default present rules are fixed");
    check(dm.demotion(*dm.find("JOIN.2")) == "n<min_n", "default JOIN.2 awaits its ledger label");
}

// ------------------------------------------------------------------ 6. the compiled-in table

void defaultsTable() {
    const Matrix dm = Matrix::defaults();
    Bounds b = Bounds::spades(301, 127);
    std::set<std::string> ids;
    for (const Row& r : dm.rows()) {
        check(ids.insert(r.cell).second, "unique cell id " + r.cell);
        check(!r.source.empty(), "row has a source: " + r.cell);
        check(r.n >= r.bad, "n >= bad: " + r.cell);
        if (r.n > 0) check(near(r.upper, clopperPearsonUpper(r.n, r.bad), 1e-9), "upper = CP(n, bad): " + r.cell);
    }
    for (int c = 0; c < kClassCount; ++c) {
        const std::vector<const Row*> rs = dm.rowsOf(static_cast<Class>(c));
        check(!rs.empty(), std::string("class has rows: ") + className(static_cast<Class>(c)));
        check(!rs.empty() && rs.back()->clauses.empty() && rs.back()->prio >= 90,
              std::string("class ends in a catch-all default: ") + className(static_cast<Class>(c)));
    }
    // the cells of section 4 are all present
    for (const char* id : {"TIP.0", "TIP.1", "TIP.2", "TIP.3", "TIP.L", "BUL.0", "BUL.1", "BUL.2a", "BUL.3", "BUL.L", "BUL.9",
                           "CON.0a", "CON.0b", "CON.0c", "CON.1", "CON.L", "CON.2", "CON.3", "CON.4", "CON.5", "CON.6", "BR.1", "BR.2", "CON.9",
                           "ISO.0a", "ISO.1", "ISO.2", "WEAK.1", "WEAK.2", "REP.0a", "REP.1", "REP.2", "REP.3", "REP.4",
                           "JOIN.0", "JOIN.1", "JOIN.2", "JOIN.3", "JOIN.4a", "JOIN.4b", "JOIN.5", "JOIN.6", "JOIN.7", "JOIN.8", "JOIN.9a", "JOIN.10a", "JOIN.11a",
                           "GAP.0", "GAP.1", "GAP.2", "GAP.3", "GAP.4"})
        check(dm.find(id) != nullptr, std::string("default cell present: ") + id);
    check(near(dm.find("CON.2")->upper, 0.039, 0.0015) && dm.find("CON.2")->n == 196 && dm.find("CON.2")->bad == 3, "CON.2 carries 196 / 3 / 0.039");
    check(dm.find("CON.2")->predicate == "len_k<=L_ec;dead_end_delta<=0;r_lo<0.1;d_rel<0.25", "CON.2 predicate as in section 2.2");
    check(near(dm.tauRemove, 0.05, 1e-12) && near(dm.tauJoin, 0.01, 1e-12) && dm.minN == 50, "default taus and min_n");

    // round trip: defaults -> TSV -> parse -> TSV is a fixed point, rows equal field by field
    const std::string t1 = dm.toTsv();
    Matrix back;
    std::string err;
    check(back.parse(t1, "rt", err), "round trip: the table's own TSV parses (" + err + ")");
    check(back.toTsv() == t1, "round trip: toTsv(parse(toTsv(defaults))) is identical");
    check(back.rows().size() == dm.rows().size(), "round trip: row count");
    for (size_t i = 0; i < dm.rows().size() && i < back.rows().size(); ++i) {
        const Row &x = dm.rows()[i], &y = back.rows()[i];
        check(x.cls == y.cls && x.cell == y.cell && x.prio == y.prio && x.label == y.label && x.status == y.status &&
                  x.predicate == y.predicate && x.n == y.n && x.bad == y.bad && near(x.upper, y.upper, 1e-5) && x.source == y.source,
              "round trip: row " + x.cell);
    }
    // evaluation is the same on the round-tripped matrix over a sweep
    int diffs = 0;
    for (double r : {0.02, 0.07, 0.15, 0.25, 0.6})
        for (double dr : {0.05, 0.2, 0.4, 0.6, 1.0})
            for (double len : {100.0, 600.0, 1500.0})
                for (double de : {0.0, 1.0}) {
                    Features f;
                    f.len_k = len; f.r = r; f.r_lo = r; f.r_hi = r * 1.2; f.d_rel = dr; f.r_b = r; f.dead_end_delta = de;
                    f.ctx = 1.0; f.edits = 1; f.s_model = 1; f.depth_ro = 30; f.n_sib = 1; f.topo = topo::kConnector;
                    for (Class c : {Class::TIP, Class::BULGE, Class::CON, Class::ISO}) {
                        const Decision a = dm.evaluate(c, f, b), z = back.evaluate(c, f, b);
                        if (a.cell != z.cell || a.effective != z.effective) ++diffs;
                    }
                }
    check(diffs == 0, "round trip: identical decisions over a 300-point sweep");

    // documented cases -> documented cells
    Features c2;
    c2.len_k = 300; c2.dead_end_delta = 0; c2.r_lo = 0.07; c2.r_hi = 0.15; c2.d_rel = 0.2;
    Decision d = dm.evaluate(Class::CON, c2, b);
    check(d.cell == "CON.2" && d.effective == Verdict::Act && !d.demoted, "CON.2 example: REMOVE stands");
    Features c3 = c2;
    c3.r_lo = 0.15; c3.r_hi = 0.18;
    d = dm.evaluate(Class::CON, c3, b);
    check(d.cell == "CON.3" && d.nominal == Verdict::Act && d.demoted && d.effective == Verdict::Defer, "CON.3: REMOVE as a candidate, executed as DEFER (bound 0.101 > 0.05)");
    Features c4 = c2;
    c4.r_lo = 0.15; c4.r_hi = 0.18; c4.d_rel = 0.4;
    d = dm.evaluate(Class::CON, c4, b);
    check(d.cell == "CON.4" && d.label == "DEFER", "CON.4: ratio < 0.2 at depth 0.25-0.5 is DEFER");
    Features c6 = c2;
    c6.r_lo = 0.4; c6.r_hi = 0.5; c6.d_rel = 0.2;
    check(dm.evaluate(Class::CON, c6, b).cell == "CON.6", "CON.6: strong ratio at low depth is DEFER");
    Features br;
    br.len_k = 300; br.dead_end_delta = 0; br.topo = topo::kBranch; br.r = 0.1; br.d_rel = 0.2; br.subtree_ok = 1;
    d = dm.evaluate(Class::CON, br, b);
    check(d.cell == "BR.1" && !d.demoted, "BR.1: a weak branch whose subtree is removable goes");
    br.subtree_ok = 0;
    d = dm.evaluate(Class::CON, br, b);
    check(d.cell == "CON.9" && d.label == "KEEP", "BR.1 without the subtree condition: KEEP (r_lo is NaN for a branch)");
    br.subtree_ok = 1; br.d_rel = 0.3;
    check(dm.evaluate(Class::CON, br, b).cell == "BR.2", "BR.2: depth 0.25-0.5 is DEFER");

    // the JOIN.0 veto on the four documented cases: PP / PA / AP
    struct Case { const char* name; double pp, pa, ap; };
    for (const Case& k : {Case{"NODE_140", 2, 11, 13}, Case{"NODE_151", 2, 86, 177}, Case{"NODE_181", 5, 105, 157}, Case{"NODE_160", 1, 11, 11}}) {
        Features j;
        j.PP = k.pp; j.PA = k.pa; j.AP = k.ap; j.core = 1; j.L = 200; j.pair_exp = 0.9;
        d = dm.evaluate(Class::JOIN, j, b);
        check(d.cell == "JOIN.0" && d.effective == Verdict::Protect && d.label == "REFUSE", std::string("JOIN.0 vetoes ") + k.name);
    }
    // a supported crossing is not vetoed: PP 12, PA 1, AP 0
    {
        Features j;
        j.PP = 12; j.PA = 1; j.AP = 0; j.core = 1; j.L = 200; j.pair_exp = 0.9;
        d = dm.evaluate(Class::JOIN, j, b);
        check(d.cell == "JOIN.2" && d.nominal == Verdict::Act, "supported core crossing -> JOIN.2 (ACCEPT)");
        check(d.demoted && d.effective == Verdict::Defer, "... executed as DEFER until JOIN.2 has a ledger label");
        // the veto needs both rivals: PP 0 with only an entry rival is not JOIN.0
        Features v = j;
        v.PP = 0; v.PA = 20; v.AP = 0;
        check(dm.evaluate(Class::JOIN, v, b).cell != "JOIN.0", "JOIN.0 needs min(PA, AP) >= 3");
        // JOIN.3: upper insert tail only
        Features u;
        u.PP = 2; u.PA = 0; u.AP = 0; u.core = 1; u.L = b.i50 + 50; u.pair_exp = 0.8;
        check(dm.evaluate(Class::JOIN, u, b).cell == "JOIN.3", "JOIN.3: upper tail, no rivals");
        u.AP = 1;
        check(dm.evaluate(Class::JOIN, u, b).cell != "JOIN.3", "JOIN.3 refuses any rival");
        // JOIN.4: beyond i95 - 62 defer unless chained
        Features w;
        w.PP = 5; w.core = 1; w.L = b.i95_62 + 10; w.pair_exp = 0.8; w.PA = 0; w.AP = 0;
        check(dm.evaluate(Class::JOIN, w, b).cell == "JOIN.4b", "JOIN.4b: too long to span, DEFER");
        w.chain_ok = 1;
        check(dm.evaluate(Class::JOIN, w, b).cell == "JOIN.4a", "JOIN.4a: a chain of distinguishing sites");
        // JOIN.6: pair_exp collapse refuses before a core accept
        Features q = j;
        q.pair_exp = 0.03; q.pair_expect = 20;
        check(dm.evaluate(Class::JOIN, q, b).cell == "JOIN.6", "JOIN.6: pair_exp <= 0.10 with expectation >= 11 refuses");
        q.pair_expect = 5;
        check(dm.evaluate(Class::JOIN, q, b).cell != "JOIN.6", "JOIN.6 needs an expectation >= 11");
        // JOIN.5: a point junction, present bar
        Features p;
        b.tie = 1.3; b.link_bar = 3;   // the caller's run values (they default to NaN)
        p.core = 0; p.pair_exp = 0.6; p.best = 30; p.second = 5; p.support = 12; p.PA = 0; p.AP = 0; p.PP = 12;
        d = dm.evaluate(Class::JOIN, p, b);
        check(d.cell == "JOIN.5" && d.effective == Verdict::Act && !d.demoted, "JOIN.5: point junction accepted (fixed row)");
        p.second = 29;
        check(dm.evaluate(Class::JOIN, p, b).cell != "JOIN.5", "JOIN.5: a tie is not accepted");
        p.second = 5; p.pair_exp = 0.2;
        check(dm.evaluate(Class::JOIN, p, b).cell == "JOIN.7", "JOIN.7: 0.10 < pair_exp < 0.35 is DEFER");
    }
    // other classes
    Features t;
    t.len_k = 200; t.r = 0.5; t.n_sib = 1; t.d_rel = 0.8; t.depth_ro = 40;
    check(dm.evaluate(Class::TIP, t, b).cell == "TIP.1", "TIP.1: r < 1.0 short tip");
    t.n_sib = 0;
    check(dm.evaluate(Class::TIP, t, b).cell == "TIP.0", "TIP.0: no sibling is a contig end");
    t.n_sib = 1; t.r = 1.5; t.d_rel = 0.3;
    check(dm.evaluate(Class::TIP, t, b).cell == "TIP.2", "TIP.2: 1.0 <= r < 2.0 DEFER");
    t.len_k = 800; t.r = 0.1; t.d_rel = 0.2;
    check(dm.evaluate(Class::TIP, t, b).cell == "TIP.3", "TIP.3: long tip r < 0.2 d_rel < 0.25");
    Features bu;
    bu.len_k = 300; bu.r_b = 0.1; bu.dead_end_delta = 0; bu.ctx = 1.0; bu.d_rel = 0.2;
    check(dm.evaluate(Class::BULGE, bu, b).cell == "BUL.1", "BUL.1: weak arm < 0.2");
    bu.ctx = 1.5; bu.r_b = 0.35;
    check(dm.evaluate(Class::BULGE, bu, b).cell == "BUL.0", "BUL.0: a difference between repeat copies is kept");
    bu.ctx = 1.0; bu.r_b = 0.25; bu.d_rel = 0.4; bu.edits = 1; bu.s_model = 1;
    check(dm.evaluate(Class::BULGE, bu, b).cell == "BUL.2a", "BUL.2a: 0.2-0.3 with few edits");
    bu.edits = 5; bu.homopolymer = 1;
    check(dm.evaluate(Class::BULGE, bu, b).cell == "BUL.2b", "BUL.2b: a homopolymer indel");
    bu.homopolymer = 0;
    check(dm.evaluate(Class::BULGE, bu, b).cell == "BUL.3", "BUL.3: otherwise DEFER");
    bu.s_model = 3; bu.edits = 1;
    check(dm.evaluate(Class::BULGE, bu, b).cell == "BUL.3", "BUL.2a needs a GC or neighbourhood s(u), not the peak");
    Features is;
    is.topo = topo::kIsolated; is.len_k = 200; is.d_rel = 0.1; is.circular = 0;
    check(dm.evaluate(Class::ISO, is, b).cell == "ISO.1", "ISO.1: short thin isolated unitig");
    is.circular = 1;
    check(dm.evaluate(Class::ISO, is, b).cell == "ISO.0a", "ISO.0: a circular unitig is a plasmid");
    Features wk;
    wk.topo = topo::kWeak; wk.nb_ratio = 0.05; wk.d_rel = 0.2; wk.len_k = 500; wk.dead_end_delta = 0; wk.circular = 0;
    check(dm.evaluate(Class::ISO, wk, b).cell == "WEAK.1", "WEAK.1: thin against its neighbourhood");
    wk.dead_end_delta = 1;
    check(dm.evaluate(Class::ISO, wk, b).cell == "WEAK.2", "WEAK.2: would create a dead end -> DEFER");
    Features rp;
    rp.s_model = 3; rp.peak_ratio = 1.0; rp.len_bp = 1000;
    check(dm.evaluate(Class::REP, rp, b).cell == "REP.0a" && dm.evaluate(Class::REP, rp, b).label == "UNIQUE", "REP.0a: unconverged fit, depth near peak");
    rp.peak_ratio = 2.0;
    check(dm.evaluate(Class::REP, rp, b).label == "UNSURE", "REP.0b: unconverged fit, depth far from peak is UNSURE");
    Features co;
    co.n_entries = 2; co.n_exits = 2; co.entry_min_frac = 0.4; co.arm_sum_ratio = 1.0; co.d_rel = 1.0; co.s_model = 1;
    check(dm.evaluate(Class::REP, co, b).cell == "REP.1" && dm.evaluate(Class::REP, co, b).label == "CORE", "REP.1: arm-sum core");
    Features rr;
    rr.d_rel = 2.0; rr.s_model = 1; rr.len_bp = 5000;
    check(dm.evaluate(Class::REP, rr, b).cell == "REP.3" && dm.evaluate(Class::REP, rr, b).label == "REPEAT", "REP.3: d_rel > 1.6");
    rr.d_rel = 1.0;
    check(dm.evaluate(Class::REP, rr, b).cell == "REP.4", "REP.4: long and not over-covered is UNIQUE");
    Features g;
    g.gap_kind = 1; g.votes = 3; g.comp_ratio = 0.0; g.end_repeat = 0;
    check(dm.evaluate(Class::GAP, g, b).cell == "GAP.1", "GAP.1: overlap close, no competitor");
    g.comp_ratio = 0.5;
    check(dm.evaluate(Class::GAP, g, b).cell == "GAP.2", "GAP.2: a competitor is DEFER");
    g.end_repeat = 1;
    check(dm.evaluate(Class::GAP, g, b).cell == "GAP.0", "GAP.0: never close onto a repeat end");
    Features gf;
    gf.gap_kind = 2; gf.fill_depth = 6; gf.fill_depth_rel = 0.3; gf.alt_ratio = 0.0; gf.len_ok = 1; gf.end_repeat = 0;
    check(dm.evaluate(Class::GAP, gf, b).cell == "GAP.3", "GAP.3: gap fill");
    gf.fill_depth = 1;
    check(dm.evaluate(Class::GAP, gf, b).cell == "GAP.9", "GAP.3 needs depth >= 2");
}

// ------------------------------------------------------------------ 8. review fixes (area dm_ledger)

// The compiled-in table with n / bad set on the named cells (so they act).
Matrix calibrated(const std::vector<std::string>& cells, long long n) {
    std::istringstream in(Matrix::defaults().toTsv());
    std::string line, out;
    while (std::getline(in, line)) {
        std::vector<std::string> col;
        std::string cur;
        for (char ch : line) { if (ch == '\t') { col.push_back(cur); cur.clear(); } else cur += ch; }
        col.push_back(cur);
        if (col.size() == 10 && std::find(cells.begin(), cells.end(), col[1]) != cells.end()) {
            col[6] = std::to_string(n); col[7] = "0"; col[8] = ".";
            line.clear();
            for (size_t i = 0; i < col.size(); ++i) line += (i ? "\t" : "") + col[i];
        }
        out += line + "\n";
    }
    return mustParse(out);
}

void reviewFixes(const fs::path& dir) {
    Bounds b = Bounds::tesseract(301, 127, 400, 600, 3.0, 2.4, 6.0);
    const Matrix dm = Matrix::defaults();
    // dm_ledger-1: the arm-sum core test outranks an unconverged-fit UNIQUE
    {
        Features f;
        f.s_model = 3; f.peak_ratio = 1.1; f.len_bp = 1200;
        f.n_entries = 2; f.n_exits = 2; f.entry_min_frac = 0.45; f.arm_sum_ratio = 1.0;
        Decision d = dm.evaluate(Class::REP, f, b);
        check(d.cell == "REP.1" && d.label == "CORE", "dm_ledger-1: s_model=peak, 2x2 arm-sum core is CORE, not UNIQUE");
        f.n_entries = 1; f.n_exits = 1;
        check(dm.evaluate(Class::REP, f, b).cell == "REP.0a", "dm_ledger-1: a non-core near the peak is still UNIQUE");
    }
    // dm_ledger-2: tie / link_bar / scaf_bar are the caller's; NaN until set
    {
        const Bounds raw = Bounds::tesseract(301, 127);
        check(std::isnan(raw.tie) && std::isnan(raw.link_bar) && std::isnan(raw.scaf_bar), "dm_ledger-2: tie, link_bar, scaf_bar default to NaN");
        Features p;
        p.core = 0; p.pair_exp = 0.6; p.best = 13; p.second = 10; p.support = 13; p.PA = 0; p.AP = 0; p.PP = 13;
        check(dm.evaluate(Class::JOIN, p, raw).cell != "JOIN.5", "dm_ledger-2: no JOIN.5 without the run's bars");
        check(dm.evaluate(Class::JOIN, p, b).cell != "JOIN.5", "dm_ledger-2: best 13 vs second 10 is a tie at tie=3");
        p.best = 31;
        check(dm.evaluate(Class::JOIN, p, b).cell == "JOIN.5", "dm_ledger-2: best 31 vs second 10 clears tie=3");
        Features s;
        s.src = 4; s.support = 4; s.mutual = 1; s.pair_exp = 0.4; s.best = 40; s.second = 1; s.PA = 0; s.AP = 0; s.PP = 4;
        check(dm.evaluate(Class::JOIN, s, b).cell != "JOIN.11a", "dm_ledger-2: a 4-pair scaffold join is under the scaffold bar 6");
        s.support = 7;
        check(dm.evaluate(Class::JOIN, s, b).cell == "JOIN.11a", "dm_ledger-2: 7 pairs clear the scaffold bar");
    }
    // dm_ledger-5: JOIN.7 and JOIN.8 ahead of the calibrated ACCEPT rows
    {
        const Matrix cal = calibrated({"JOIN.9a", "JOIN.2", "JOIN.4a", "JOIN.10a"}, 400);
        Features f;
        f.same_dest = 1; f.PP = 5; f.PA = 1; f.AP = 1; f.pair_exp = 0.2;
        check(cal.evaluate(Class::JOIN, f, b).label != "ACCEPT", "dm_ledger-5: JOIN.9a does not accept in the 0.10-0.35 band");
        Features t;
        t.trunc = 1; t.pair_exp = 0.2; t.core = 1; t.L = 300; t.PP = 4; t.PA = 0; t.AP = 0;
        check(cal.evaluate(Class::JOIN, t, b).cell == "JOIN.8", "dm_ledger-5: a truncated lone candidate is DEFER before JOIN.2");
        Features g;
        g.core = 1; g.L = 300; g.PP = 6; g.PA = 0; g.AP = 0; g.pair_exp = 0.8; g.trunc = 0;
        check(cal.evaluate(Class::JOIN, g, b).cell == "JOIN.2", "dm_ledger-5: JOIN.2 still accepts a well-supported core join");
    }
    // dm_ledger-6: upper insert band, one-sided contradiction
    {
        Features f;
        f.core = 1; f.L = 450; f.PP = 1; f.PA = 3; f.AP = 0; f.pair_exp = 0.2;
        Decision d = dm.evaluate(Class::JOIN, f, b);
        check(d.cell == "JOIN.0b" && d.label == "REFUSE", "dm_ledger-6: core, L in (i50, i95-62], PP<=1, PA+AP>=3 refuses");
        f.PP = 2;
        check(dm.evaluate(Class::JOIN, f, b).cell != "JOIN.0b", "dm_ledger-6: PP=2 is not vetoed by JOIN.0b");
    }
    // dm_ledger-7: a guard that cannot be judged fails closed
    {
        Features c;
        c.d_rel = 0.05; c.r_hi = 0.5;   // len_k and dead_end_delta missing
        Decision d = dm.evaluate(Class::CON, c, b);
        check(d.demoted && d.label == "DEFER" && !d.guardUnknown.empty(), "dm_ledger-7: CON.L does not remove with len_k / dead_end_delta unknown");
        c.len_k = 100; c.dead_end_delta = 0;
        check(dm.evaluate(Class::CON, c, b).label == "REMOVE", "dm_ledger-7: with the guards known CON.L removes");
        Features t;
        t.len_k = 50; t.r = 0.5; t.d_rel = 0.1;   // n_sib missing
        d = dm.evaluate(Class::TIP, t, b);
        check(d.demoted && d.label == "DEFER", "dm_ledger-7: a TIP with n_sib unknown is not clipped");
        t.n_sib = 1;
        check(dm.evaluate(Class::TIP, t, b).label == "REMOVE", "dm_ledger-7: with n_sib known the tip is clipped");
    }
    // dm_ledger-8: BUL.L keeps I3 and the length cap
    {
        Features f;
        f.r_b = 0.9; f.d_rel = 0.3; f.identity = 0.95; f.dead_end_delta = 3; f.len_k = 50000; f.ctx = 1.0;
        check(dm.evaluate(Class::BULGE, f, b).label != "REMOVE", "dm_ledger-8: BUL.L does not remove a long bubble that creates a dead end");
        f.dead_end_delta = 0; f.len_k = 100;
        check(dm.evaluate(Class::BULGE, f, b).cell == "BUL.L", "dm_ledger-8: BUL.L still fires inside its bounds");
    }
    // dm_ledger-11 / 12: parser strictness
    {
        Matrix m;
        std::string err;
        check(!m.parse("# tau_join=0.001\nJOIN\tA\t1\tACCEPT\tact\t\t10\t0\t.\tx\n", "t", err) && err.find("space after") != std::string::npos,
              "dm_ledger-12: '# key=value' with a space is an error");
        check(!m.parse("#tau_jion=0.001\n", "t", err), "dm_ledger-12: an unknown #key is an error");
        check(!m.parse("#min_n=1e10\n", "t", err), "dm_ledger-12: #min_n out of int range is an error");
        check(!m.parse("TIP\tA\t4294967306\tKEEP\tact\t\n", "t", err), "dm_ledger-12: a priority out of range is an error");
        check(!m.parse("CON\tA\t1\tREMOVE\tact\tr_lo<0.1\t60\t20\t0.001\tx\n", "t", err), "dm_ledger-12: an explicit upper below Clopper-Pearson is an error");
        check(m.parse("CON\tA\t1\tREMOVE\tact\tr_lo<0.1\t60\t0\t0.0487\tx\n", "t", err), "dm_ledger-12: a consistent explicit upper is accepted");
        check(!m.parse("TIP\tA\t1\tKEEP\tact\t\t0\t0\t.\ts\textra\n", "t", err), "dm_ledger-12: an 11th column is an error");
        check(!m.parse("TIP\tA;B\t1\tKEEP\tact\t\n", "t", err), "dm_ledger-12: ';' in a cell id is an error");
        // dm_ledger-11: a table file with no rows
        const fs::path tf = dir / "empty.tsv";
        { std::ofstream o(tf); o << "# nothing\n"; }
        Config cfg;
        cfg.mode = Mode::Act; cfg.classMask = (1u << kClassCount) - 1; cfg.tablePath = tf.string();
        Engine e;
        check(!e.init(cfg, err) && err.find("no rows") != std::string::npos, "dm_ledger-11: an empty table file is refused");
        { std::ofstream o(tf); o << "CON\tZ.1\t1\tREMOVE\tact\tr_lo<0.2\t10\t1\t.\tc\n"; }
        check(!e.init(cfg, err) && err.find("acting class") != std::string::npos, "dm_ledger-11: a table without rows for an acting class is refused");
        cfg.classMask = 1u << static_cast<int>(Class::CON);
        check(e.init(cfg, err), "dm_ledger-11: the same table is fine when only CON acts");
    }
    // dm_ledger-10 / 4 / 13: ledger rows, identity, sampling
    {
        testenv::clearTesseractEnv();
        setenv("TESSERACT_LEDGER", "1", 1);
        const fs::path ld = dir / "rf_ledger";
        fs::create_directories(ld);
        Config cfg;
        cfg.mode = Mode::Audit; cfg.classMask = (1u << kClassCount) - 1; cfg.ledger = LedgerMode::Sample;
        Engine e;
        check(e.init(cfg, dm), "review: engine init");
        check(ledger::open(ld.string()), "review: ledger open");
        const std::size_t before = ledger::rows();
        Features c; c.len_k = 100; c.dead_end_delta = 0; c.r_lo = 0.5; c.r_hi = 0.6; c.d_rel = 0.9;   // CON.0c KEEP, trivially certain
        Context ctx;
        for (int i = 0; i < 100; ++i) e.decide(Class::CON, c, b, ctx);
        check(ledger::rows() == before, "dm_ledger-13: sample mode writes no trivially certain row when objKey is unset");
        ctx.objKey = 200;
        e.decide(Class::CON, c, b, ctx);
        check(ledger::rows() == before + 1, "dm_ledger-13: a key divisible by 100 is sampled in");
        Features p;
        p.core = 0; p.pair_exp = 0.6; p.best = 31; p.second = 10; p.support = 13; p.PA = 0; p.AP = 0; p.PP = 13;
        Context jc; jc.k = 77; jc.obj = 11; jc.other = 22; jc.fromEnd = 1; jc.toEnd = 0; jc.objKey = 7;
        e.decide(Class::JOIN, p, b, jc);
        const std::vector<ledger::JoinRecord> recs = ledger::joinRecords();
        bool found = false;
        for (const ledger::JoinRecord& r : recs)
            if (r.kind == "dm_join") {
                found = true;
                check(r.fromEnd == 1 && r.toEnd == 0, "dm_ledger-4: the join row carries the real ends");
                check(r.decision == "would_accept", "dm_ledger-10: an audit-mode accept is 'would_accept', not 'accept'");
                check(r.reason.find(";class=JOIN") != std::string::npos && r.reason.find(";obj_key=7") != std::string::npos &&
                      r.reason.find(";from_end=1;to_end=0") != std::string::npos, "dm_ledger-4: class, obj_key and ends in the reason");
            }
        check(found, "dm_ledger-4: the dm_join record exists");
        ledger::close();
        unsetenv("TESSERACT_LEDGER");
    }
    // dm_ledger-14: mode 0 is 'legacy'
    {
        Engine off;
        check(off.decide(Class::TIP, Features(), b).legacy(), "dm_ledger-14: a mode-0 Decision is legacy()");
    }
}

// ------------------------------------------------------------------ 7. the engine

void engine(const fs::path& dir) {
    const Bounds b = Bounds::spades(301, 127);
    Features f;
    f.len_k = 300; f.dead_end_delta = 0; f.r_lo = 0.07; f.r_hi = 0.15; f.d_rel = 0.2;

    // ---- I1: mode 0 does nothing
    testenv::clearTesseractEnv();
    setenv("TESSERACT_LEDGER", "1", 1);
    setenv("TESSERACT_DM_LEDGER", "full", 1);
    setenv("TESSERACT_DM_TABLE", "/nonexistent/never/read.tsv", 1);
    setenv("TESSERACT_DM_CLASSES", "not a class", 1);
    {
        const Config cfg = Config::fromEnv();
        check(cfg.mode == Mode::Off && cfg.tablePath.empty() && cfg.ledger == LedgerMode::Off && cfg.classMask == 0,
              "TESSERACT_DM unset: Config is off and reads nothing else (an invalid class list or table is ignored)");
        Engine e;
        std::string err;
        check(e.init(cfg, err) && !e.enabled() && e.matrix().rows().empty(), "mode 0: init() loads no table");
        check(ledger::open(dir.string()), "ledger open");
        const std::size_t before = ledger::rows();
        const Decision d = e.decide(Class::CON, f, b);
        check(!d.ran && !d.matched && !d.acted && !d.binding && d.row == nullptr && d.cell.empty(), "mode 0: decide() returns the empty Decision");
        check(ledger::rows() == before, "mode 0: no ledger row");
        check(e.counts().empty(), "mode 0: no count");
        Engine def;
        check(!def.decide(Class::TIP, f, b).ran && !def.enabled(), "a default-constructed Engine is mode 0");
        ledger::close();
    }
    {
        testenv::clearTesseractEnv();
        setenv("TESSERACT_DM", "0", 1);
        check(Config::fromEnv().mode == Mode::Off, "TESSERACT_DM=0 is off");
    }

    // ---- audit
    {
        testenv::clearTesseractEnv();
        setenv("TESSERACT_LEDGER", "1", 1);
        setenv("TESSERACT_DM", "audit", 1);
        setenv("TESSERACT_DM_LEDGER", "full", 1);
        const Config cfg = Config::fromEnv();
        check(cfg.mode == Mode::Audit && cfg.ledger == LedgerMode::Full && cfg.classMask == (1u << kClassCount) - 1, "audit config: all classes, full ledger");
        Engine e;
        std::string err;
        check(e.init(cfg, err) && e.enabled() && !e.matrix().rows().empty(), "audit: default table loaded");
        check(ledger::open(dir.string()), "ledger open (audit)");
        const std::size_t before = ledger::rows();
        const Decision d = e.decide(Class::CON, f, b);
        check(d.ran && d.cell == "CON.2" && d.effective == Verdict::Act && !d.acted && !d.binding, "audit: CON.2 evaluated, never acted, not binding");
        check(ledger::rows() == before + 1, "audit: exactly one ledger row per decision (I4)");
        e.decide(Class::JOIN, Features(), b);
        check(ledger::rows() == before + 2, "audit: JOIN row too");
        check(e.counts().at("CON.2").fired == 1 && e.counts().at("CON.2").acted == 0, "audit: counted, not acted");
        ledger::close();
        const std::vector<std::string> ls = lines(dir / "decisions.tsv");
        bool conRow = false, joinRow = false;
        for (const std::string& l : ls) {
            if (l.find("dm:CON.2") != std::string::npos && l.find("acted=0") != std::string::npos && l.find("mode=audit") != std::string::npos &&
                l.find("r_lo=0.07") != std::string::npos && l.find("\twould_remove\t") != std::string::npos) conRow = true;
            if (l.find("dm:JOIN.99") != std::string::npos && l.find("\tdm_join\t") != std::string::npos) joinRow = true;
        }
        check(conRow, "ledger row carries cell id, mode, acted flag, features, decision");
        check(joinRow, "JOIN rows are join rows with the cell id");
        for (const std::string& l : ls) {
            if (l.rfind("seq", 0) == 0) continue;
            size_t tabs = std::count(l.begin(), l.end(), '\t');
            if (tabs != 26) { check(false, "every ledger row has 27 columns"); break; }
        }
    }

    // ---- act, with a class mask
    {
        testenv::clearTesseractEnv();
        setenv("TESSERACT_DM", "act", 1);
        setenv("TESSERACT_DM_CLASSES", "con, JOIN", 1);
        const Config cfg = Config::fromEnv();
        check(cfg.mode == Mode::Act && cfg.classActs(Class::CON) && cfg.classActs(Class::JOIN) && !cfg.classActs(Class::TIP) && !cfg.classActs(Class::GAP),
              "TESSERACT_DM_CLASSES=con, JOIN: a case-insensitive list with spaces");
        Engine e;
        std::string err;
        check(e.init(cfg, err), "act init");
        Decision d = e.decide(Class::CON, f, b);
        check(d.acted && d.binding && d.cell == "CON.2", "act: CON.2 acts for a class in the mask");
        Features t;
        t.len_k = 200; t.r = 0.5; t.n_sib = 1; t.d_rel = 0.8;
        d = e.decide(Class::TIP, t, b);
        check(d.cell == "TIP.1" && d.effective == Verdict::Act && !d.acted && !d.binding, "act: TIP is outside the mask: audited, not acted");
        Features c3 = f;
        c3.r_lo = 0.15;
        d = e.decide(Class::CON, c3, b);
        check(d.cell == "CON.3" && d.demoted && !d.acted && d.binding, "act: demoted CON.3 does not act but its DEFER binds");
        Features veto;
        veto.PP = 2; veto.PA = 11; veto.AP = 13;
        d = e.decide(Class::JOIN, veto, b);
        check(d.cell == "JOIN.0" && d.binding && !d.acted && d.effective == Verdict::Protect, "act: a REFUSE binds");
        const auto cnt = e.counts();
        check(cnt.at("CON.2").acted == 1 && cnt.at("CON.3").demoted == 1 && cnt.at("TIP.1").acted == 0, "act: counters");
        const std::string sum = e.summaryTsv();
        check(sum.find("cell\tfired\tacted\tdemoted\n") == 0 && sum.find("CON.3\t1\t0\t1\n") != std::string::npos, "summaryTsv()");
        unsigned mask = 0;
        std::string perr;
        check(Config::parseClasses("", mask, perr) && mask == (1u << kClassCount) - 1, "parseClasses: empty is all");
        check(!Config::parseClasses("tip,wings", mask, perr) && perr.find("wings") != std::string::npos, "parseClasses: unknown word");
        check(Config::parseClasses("gap", mask, perr) && mask == (1u << static_cast<int>(Class::GAP)), "parseClasses: one class");
        check(Config::parseClasses("tip,bulge,con,iso,rep,join,gap", mask, perr) && mask == (1u << kClassCount) - 1, "parseClasses: all seven");
    }

    // ---- a table file, TESSERACT_DM_TABLE
    {
        const fs::path tf = dir / "custom.tsv";
        {
            std::ofstream o(tf);
            o << "#tau_remove=0.5  #min_n=1\nCON\tZ.1\t1\tREMOVE\tact\tr_lo<0.2\t10\t1\t.\tcustom\n";
        }
        testenv::clearTesseractEnv();
        setenv("TESSERACT_DM", "act", 1);
        setenv("TESSERACT_DM_CLASSES", "con", 1);
        setenv("TESSERACT_DM_TABLE", tf.string().c_str(), 1);
        Engine e;
        std::string err;
        check(e.init(Config::fromEnv(), err), "custom table loads");
        const Decision d = e.decide(Class::CON, f, b);
        check(d.cell == "Z.1" && d.acted && e.matrix().rows().size() == 1, "TESSERACT_DM_TABLE replaces the compiled-in table");
        Engine bad;
        Config c;
        c.mode = Mode::Audit;
        c.tablePath = (dir / "missing.tsv").string();
        check(!bad.init(c, err) && err.find("cannot open") != std::string::npos, "audit: a missing table is an error from init()");
    }

    // ---- ledger sampling
    {
        testenv::clearTesseractEnv();
        setenv("TESSERACT_LEDGER", "1", 1);
        Config cfg;
        cfg.mode = Mode::Audit;
        cfg.classMask = (1u << kClassCount) - 1;
        cfg.ledger = LedgerMode::Sample;
        Engine e;
        e.init(cfg, Matrix::defaults());
        check(ledger::open(dir.string()), "ledger open (sample)");
        Features keep;     // CON.9 KEEP: trivially certain, sampled 1% by key
        keep.len_k = 300; keep.d_rel = 0.9; keep.dead_end_delta = 0; keep.r_lo = 0.9; keep.r_hi = 0.95;
        Context c1, c2;
        c1.objKey = 12345; c2.objKey = 12300;
        std::size_t r0 = ledger::rows();
        e.decide(Class::CON, keep, b, c1);
        check(ledger::rows() == r0, "sample: a KEEP off the 1% key writes no row");
        e.decide(Class::CON, keep, b, c2);
        check(ledger::rows() == r0 + 1, "sample: a KEEP on the 1% key writes a row");
        c1.finalRung = true;
        e.decide(Class::CON, keep, b, c1);
        check(ledger::rows() == r0 + 2, "sample: every final-rung decision");
        c1.finalRung = false;
        e.decide(Class::CON, f, b, c1);
        check(ledger::rows() == r0 + 2, "sample: an act off the 1% key writes no row, whatever its ratio (CON.2 at r_lo 0.07)");
        e.decide(Class::CON, f, b, c2);
        check(ledger::rows() == r0 + 3, "sample: an act on the 1% key writes a row");
        Features weak = f;
        weak.r_lo = 0.01; weak.r_hi = 0.15;
        e.decide(Class::CON, weak, b, c1);
        check(ledger::rows() == r0 + 3, "sample: an act with ratio < 0.05 is only counted");
        Features dfr = f;
        dfr.r_lo = 0.15; dfr.d_rel = 0.4;
        e.decide(Class::CON, dfr, b, c1);
        check(ledger::rows() == r0 + 4, "sample: every DEFER");
        e.decide(Class::JOIN, Features(), b, c1);
        e.decide(Class::GAP, Features(), b, c1);
        e.decide(Class::REP, Features(), b, c1);
        check(ledger::rows() == r0 + 7, "sample: every JOIN, GAP and REP decision");
        check(e.counts().at("CON.2").fired == 3, "sample: skipped rows are still counted");
        ledger::close();

        // ledger off: no rows even in full mode
        Config off = cfg;
        off.ledger = LedgerMode::Off;
        Engine e2;
        e2.init(off, Matrix::defaults());
        testenv::clearTesseractEnv();
        setenv("TESSERACT_LEDGER", "1", 1);
        ledger::open(dir.string());
        e2.decide(Class::CON, f, b);
        check(ledger::rows() == 0 && e2.counts().at("CON.2").fired == 1, "TESSERACT_DM_LEDGER=0: counted, no row");
        ledger::close();
        // TESSERACT_LEDGER off: DM_LEDGER=full writes nothing
        testenv::clearTesseractEnv();
        Config full = cfg;
        full.ledger = LedgerMode::Full;
        Engine e3;
        e3.init(full, Matrix::defaults());
        check(!ledger::open(dir.string()), "TESSERACT_LEDGER unset: ledger stays off");
        e3.decide(Class::CON, f, b);
        check(ledger::rows() == 0, "ledger off: a full-mode engine writes nothing");
    }

    // ---- thread safety: 8 threads x 500 decisions
    {
        testenv::clearTesseractEnv();
        setenv("TESSERACT_LEDGER", "1", 1);
        Config cfg;
        cfg.mode = Mode::Act;
        cfg.classMask = (1u << kClassCount) - 1;
        cfg.ledger = LedgerMode::Full;
        Engine e;
        e.init(cfg, Matrix::defaults());
        ledger::open(dir.string());
        std::vector<std::thread> th;
        for (int t = 0; t < 8; ++t)
            th.emplace_back([&] {
                for (int i = 0; i < 500; ++i) e.decide(Class::CON, f, b);
            });
        for (auto& t : th) t.join();
        check(e.counts().at("CON.2").fired == 4000 && e.counts().at("CON.2").acted == 4000, "8 threads: counters exact");
        check(ledger::rows() == 4000, "8 threads: 4000 whole ledger rows");
        ledger::close();
    }
    testenv::clearTesseractEnv();
}

// ------------------------------------------------------------------ flags

void flags() {
    testenv::clearTesseractEnv();
    for (const char* n : {"TESSERACT_DM", "TESSERACT_DM_CLASSES", "TESSERACT_DM_TABLE", "TESSERACT_DM_LEDGER"})
        check(env::find(n) != nullptr, std::string("registered: ") + n);
    check(env::find("TESSERACT_DM")->kind == env::Kind::Choice && env::find("TESSERACT_DM_LEDGER")->kind == env::Kind::Choice &&
              env::find("TESSERACT_DM_CLASSES")->kind == env::Kind::Text && env::find("TESSERACT_DM_TABLE")->kind == env::Kind::Text,
          "kinds: two choices, two texts");
    const v18::DmFlags u = v18::dmFlags();
    check(u.mode == "0" && u.classes.empty() && u.table.empty() && u.ledger == "0" && !u.any(), "unset: everything off");
    setenv("TESSERACT_DM", "audit", 1);
    setenv("TESSERACT_DM_CLASSES", "tip,con", 1);
    setenv("TESSERACT_DM_TABLE", "/x/y.tsv", 1);
    setenv("TESSERACT_DM_LEDGER", "sample", 1);
    const v18::DmFlags s = v18::dmFlags();
    check(s.mode == "audit" && s.classes == "tip,con" && s.table == "/x/y.tsv" && s.ledger == "sample" && s.any(), "set: read as written, per call");
    setenv("TESSERACT_DM", "act", 1);
    check(v18::dmFlags().mode == "act", "no caching");
    for (const char* bad : {"yes", "1", "ACT", "on", ""}) {
        setenv("TESSERACT_DM", bad, 1);
        check(exitsWithEnvError("TESSERACT_DM", [] { (void)v18::dmFlags(); }), std::string("TESSERACT_DM='") + bad + "' is rejected with exit 2");
    }
    unsetenv("TESSERACT_DM");
    for (const char* bad : {"2", "all", "full "}) {
        setenv("TESSERACT_DM_LEDGER", bad, 1);
        check(exitsWithEnvError("TESSERACT_DM_LEDGER", [] { (void)v18::dmFlags(); }), std::string("TESSERACT_DM_LEDGER='") + bad + "' is rejected");
    }
    unsetenv("TESSERACT_DM_LEDGER");
    setenv("TESSERACT_DM", "audit", 1);
    setenv("TESSERACT_DM_CLASSES", "tip,wings", 1);
    check(exitsWithEnvError("TESSERACT_DM_CLASSES", [] { (void)Config::fromEnv(); }), "an unknown class in TESSERACT_DM_CLASSES exits 2 naming the flag");
    testenv::clearTesseractEnv();
}

}  // namespace

// The shipped copy of the compiled-in table (scripts/dm_default.tsv, the --base of scripts/dm_fit.py)
// must be what the engine compiles in. Regenerate with:  build/test_decision_matrix --dump scripts/dm_default.tsv
void shippedTable() {
    std::ifstream in("scripts/dm_default.tsv", std::ios::binary);
    if (!in) { std::printf("  note  scripts/dm_default.tsv not found from this directory: shipped-table check skipped\n"); return; }
    std::stringstream ss;
    ss << in.rdbuf();
    check(ss.str() == Matrix::defaults().toTsv(), "scripts/dm_default.tsv equals Matrix::defaults().toTsv()");
}

// scripts/dm_fit.py: its own tests, run from the repository root.
void fitScript() {
    if (!fs::exists("tests/test_dm_fit.py") || !fs::exists("scripts/dm_fit.py")) {
        std::printf("  note  tests/test_dm_fit.py not found from this directory: skipped\n");
        return;
    }
    if (std::system("python3 --version > /dev/null 2>&1") != 0) { std::printf("  note  python3 not available: dm_fit test skipped\n"); return; }
    // no bytecode: an import from the test must not leave scripts/__pycache__ in the tree
    check(std::system("PYTHONDONTWRITEBYTECODE=1 python3 tests/test_dm_fit.py > /dev/null") == 0, "tests/test_dm_fit.py passes (scripts/dm_fit.py)");
}

int main(int argc, char** argv) {
    if (argc == 3 && std::string(argv[1]) == "--dump") {
        std::ofstream o(argv[2], std::ios::binary);
        o << Matrix::defaults().toTsv();
        return o ? 0 : 1;
    }
    testenv::clearTesseractEnv();
    char tmpl[] = "/tmp/dm_test_XXXXXX";
    const char* made = mkdtemp(tmpl);
    if (!made) { std::printf("mkdtemp failed\n"); return 1; }
    const fs::path dir = made;
    clopper();
    parser();
    predicates();
    precedence();
    demotion();
    defaultsTable();
    reviewFixes(dir);
    engine(dir);
    flags();
    shippedTable();
    fitScript();
    std::error_code ec;
    fs::remove_all(dir, ec);
    std::printf("%s: %d checks, %d failures\n", failures ? "FAIL" : "ok", checks, failures);
    return failures ? 1 : 0;
}
