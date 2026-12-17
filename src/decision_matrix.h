// The decision-matrix rule engine (v1.8, review/v18/patterns/DECISION_MATRIX.md sections 2-5).
//
// One engine, seven decision classes (TIP, BULGE, CON, ISO, REP, JOIN, GAP). A decision is
//     feature vector -> first matching row of the class matrix (priority order) -> verdict
// with three verdicts: Act (REMOVE / ACCEPT / UNIQUE), Protect (KEEP / REFUSE / REPEAT / CORE)
// and Defer (DEFER / UNSURE: leave the object alone, decide later with more evidence).
//
// The matrix is data: a TSV of axis-aligned cells, loaded the way AdmitTable::load loads the
// Organism Model 2.0 admit table (om2_ledger.cpp), with a compiled-in default holding the
// initial cells of DECISION_MATRIX.md section 4. A row is
//     class cell prio verdict status predicate n bad upper source
// predicate = ';'-separated conjunction of `feature op value`, op in < <= >= > = !=, value a
// number, a named bound (Bounds), a named constant (t_*, sm_*, src_*, gap_*) or another feature.
// No OR (write two rows), no arithmetic (derived features exist for the few that need it:
// pa_ap_sum, pa_ap_min, pa_ap_max, pp_veto_bound, pp_rival3, best_over_second, d_rel).
//
// Calibration (section 5.3): `upper` is the one-sided 95% Clopper-Pearson upper bound of the
// bad share bad/n (computed when the file leaves it "."). In act mode a row that would REMOVE
// or ACCEPT is executed as DEFER when its status is `audit`, when n < min_n, or when upper >
// tau (tau_remove for graph classes, tau_join for JOIN and GAP). Status `fixed` is the present
// 1.7 rule and is never demoted; protect, defer and label rows are never demoted.
//
// A feature that is not known is NaN. A clause on a NaN feature is false, so a row whose
// predicate needs it does not match. A guard (protect / refuse) row that cannot be judged for that
// reason blocks the graph REMOVE rows after it (the decision becomes DEFER, `guardUnknown` says
// which), so a missing guard feature fails closed.
//
// Modes (TESSERACT_DM): 0 (default): decide() returns at once, evaluates nothing, writes
// nothing (I1). audit: evaluates and ledgers, never executes (I2). act: executes the Act
// decisions of the classes in TESSERACT_DM_CLASSES (all when unset); the other classes audit.
// Ledger rows (I4) go through src/ledger.h, so they need TESSERACT_LEDGER=1 as well as
// TESSERACT_DM_LEDGER=sample|full.
//
// This unit has no dependency on the graph or the resolver; hooks come after integration.
#pragma once

#include <atomic>
#include <cstdint>
#include <iosfwd>
#include <limits>
#include <map>
#include <mutex>
#include <string>
#include <vector>

namespace ts {
namespace dm {

enum class Class { TIP, BULGE, CON, ISO, REP, JOIN, GAP };
constexpr int kClassCount = 7;
const char* className(Class c);                       // "TIP", "BULGE", ...
bool parseClass(const std::string& s, Class& out);    // upper-case table name, "BULGE" / "BUL" not accepted
bool parseClassFlag(const std::string& s, Class& out);// lower-case flag name: tip, bulge, con, iso, rep, join, gap

enum class Verdict { Act, Protect, Defer };
const char* verdictName(Verdict v);

constexpr double kNA = std::numeric_limits<double>::quiet_NaN();

// Named constants usable as values in a predicate.
//   t_tip=1 t_deadend=2 t_bulge=3 t_superbubble=4 t_connector=5 t_branch=6 t_through=7
//   t_isolated=8 t_core=9 t_weak=10
//   sm_gc=1 sm_nb=2 sm_peak=3          (s_model: GC fit converged / neighbourhood median / peak)
//   src_pair=1 src_thread=2 src_lone=3 src_scaffold=4       (join nomination)
//   gap_overlap=1 gap_fill=2 gap_bridge=3                   (gap kind)
namespace topo {
constexpr double kTip = 1, kDeadend = 2, kBulge = 3, kSuperbubble = 4, kConnector = 5, kBranch = 6,
                 kThrough = 7, kIsolated = 8, kCore = 9, kWeak = 10;
}

// The feature vector of one decision. Every field is NaN until the caller fills it. Lengths in
// k-mers unless the name says bp. Ratios are depth(object) / depth(strongest sibling).
struct Features {
    // ---- shared (DECISION_MATRIX.md 3.1)
    double len_k = kNA, len_bp = kNA;
    double topo = kNA;               // t_* code
    double n_sib = kNA;              // siblings at the attached junction(s); TIP.0 guard
    double r = kNA;                  // the class's single ratio (tips: worst junction)
    double r_lo = kNA, r_hi = kNA;   // smaller / larger of the two end ratios over all links;
                                     // NaN for a BRANCH (no sibling at the other junction): `r` carries it
    double rl_lo = kNA, rl_hi = kNA; // the same on link support
    double r_b = kNA;                // bubble: weaker path bottleneck / stronger
    double ctx = kNA;                // bubble: depth of the region / depth of its flanks
    double depth = kNA, depth_ro = kNA, sibling_depth = kNA, s_exp = kNA, d_rel = kNA;
    double s_model = kNA;            // sm_* code
    double dead_end_delta = kNA;     // dead ends created by deleting the object (I3)
    double edits = kNA, identity = kNA, homopolymer = kNA;
    double nb_ratio = kNA;           // depth / neighbourhood median (WEAK)
    double circular = kNA, final_rung = kNA;
    double in_deg = kNA, out_deg = kNA;
    double strand_bal = kNA, thr = kNA;   // second-look features
    // The strand evidence of the self-calibration stage (src/selfcal.h Call), when the rung has a
    // fitted model: strand_bal = the arm's pooled minor-strand share, strand_n the reads that stand
    // for it, strand_bf the Bayes factor real : error (large = real), strand_kept the minor share of
    // the path it was compared with (NaN = none).
    double strand_n = kNA, strand_bf = kNA, strand_kept = kNA;
    double subtree_ok = kNA;         // BR.1: every child the branch forks into is removal-eligible
    // ---- REPEAT
    double peak_ratio = kNA;         // depth / peak when the fit did not converge
    double n_entries = kNA, n_exits = kNA, entry_min_frac = kNA, arm_sum_ratio = kNA;
    double both_branch = kNA, len_le_reach = kNA;
    // ---- JOIN
    double src = kNA;                // src_* code
    double core = kNA, from_core = kNA;
    double L = kNA;                  // shared stretch, bp
    double PP = kNA, PA = kNA, AP = kNA;
    double pair_exp = kNA, pair_expect = kNA;   // observed / expected pairs; the expectation itself
    double support = kNA, best = kNA, second = kNA, n_cand = kNA, trunc = kNA, reach_ratio = kNA;
    double same_dest = kNA, direct_repeat = kNA, chain_ok = kNA, mutual = kNA, route_unique = kNA;
    // ---- GAP
    double gap_kind = kNA, end_repeat = kNA, votes = kNA, comp_ratio = kNA;
    double fill_depth = kNA, fill_depth_rel = kNA, alt_ratio = kNA, len_ok = kNA;
    double flank_d_min = kNA, flank_d_max = kNA, accept_ok = kNA;
    // ---- derived by derive()
    double pa_ap_sum = kNA, pa_ap_min = kNA, pa_ap_max = kNA;
    double pp_veto_bound = kNA;      // max(1, 0.12 x (PA + AP))           (JOIN.0)
    double pp_rival3 = kNA;          // 3 x max(PA, AP)                    (JOIN.2, JOIN.9)
    double best_over_second = kNA;   // best / second, +inf when second is 0 and best > 0

    // Fills the derived fields from the raw ones; an already-set derived field is kept.
    void derive();
};

// Named bounds usable as values in a predicate (DECISION_MATRIX.md 4.1). Lengths in k-mers
// except where the name says bp.
struct Bounds {
    double L_tip_s = 441, L_tip_l = 1260, L_ec = 1259, L_bulge = 378, L_iso = 150;
    double r = 301;          // read length
    double i50 = 400, i95 = 600;
    double i95_62 = 538;     // i95 - 62 (the quantile less the read pair's two ends)
    double r_62 = 239;       // r - 62
    double two_k = 254;      // 2k in bp
    double two_K = 252;      // 2(k-1) in bp
    // The run's own values, set by the caller (Bounds::tesseract takes them). NaN until set, so a
    // row that uses them cannot fire on a made-up default: the resolver's tie ratio is
    // tieRatio_ (default 3.0, profiles 1.3 / 1.4 / 1.05), its graph link bar is
    // max(minLinkSupport, min(6, median x perX)) and the scaffold bar is min(10, max(3, 0.06 x median)).
    double tie = kNA;        // tie ratio of the resolver (best >= tie x second)
    double link_bar = kNA;   // the resolver's link-support floor of the evaluation
    double scaf_bar = kNA;   // the scaffold-join pair bar
    double identity_min = 0.9;

    // SPAdes' length grid (4.1) for read length rl and k, in k-mers.
    static Bounds spades(int readLength, int k);
    // TesserACT's present grid (graph.cpp: tip max(2k, RL), ec 2 max(5 min(k, RL/2), RL) - 1,
    // bulge max(3k, 2RL), isolated = tip), bp bounds converted to k-mers.
    // tie, link_bar and scaf_bar are the run's values (NaN = unknown: the rows that use them do not fire).
    static Bounds tesseract(int readLength, int k, int i50 = 400, int i95 = 600, double tie = kNA,
                            double linkBar = kNA, double scafBar = kNA);
};

// One predicate clause.
enum class Op { Lt, Le, Ge, Gt, Eq, Ne };
struct Clause {
    int feature = -1;          // index into the feature table
    Op op = Op::Lt;
    enum class Rhs { Number, Bound, Feature } rhsKind = Rhs::Number;
    double number = 0.0;
    int rhsIndex = -1;         // bound or feature index
    std::string text;          // as written, for the round trip
};

struct Row {
    Class cls = Class::TIP;
    std::string cell;          // unique id, e.g. "CON.2"
    int prio = 0;              // lower is tried first
    Verdict verdict = Verdict::Defer;
    std::string label;         // REMOVE KEEP DEFER ACCEPT REFUSE UNIQUE REPEAT CORE UNSURE
    std::string status;        // act | audit | fixed
    std::vector<Clause> clauses;
    std::string predicate;     // canonical text ("" = always true)
    long long n = 0, bad = 0;
    double upper = -1.0;       // one-sided 95% bound of bad/n; -1 = unknown (n == 0)
    std::string source;
    int order = 0;             // position in the file, the tie-break of equal prio

    // True when the row is a REMOVE or ACCEPT subject to calibration.
    bool calibrated() const { return verdict == Verdict::Act && status == "act" && (label == "REMOVE" || label == "ACCEPT"); }
};

// The result of one evaluation.
struct Decision {
    bool ran = false;          // false in mode 0: nothing was evaluated
    bool matched = false;      // a row fired (false = class default)
    const Row* row = nullptr;  // null when !matched
    std::string cell;          // row id, or "<CLASS>.none"
    Verdict nominal = Verdict::Defer;   // what the row says
    Verdict effective = Verdict::Defer; // after calibration demotion
    std::string nominalLabel, label;    // label = nominalLabel unless demoted ("DEFER")
    bool demoted = false;
    std::string shadowed;      // a demoted act row that a later `fixed` row overrode
    std::string unknown;       // protect/refuse rows skipped for a missing (NaN) feature, "cell:feature,..."
    std::string why;           // "status=audit", "n<min_n", "upper>tau" or ""
    bool binding = false;      // takes effect: mode act and the class acts (a REFUSE / DEFER is honoured)
    bool acted = false;        // binding and the effective verdict is Act
    // Hooks must branch on `binding` / `acted` only. In mode 0 `effective` is the neutral Defer of a
    // default Decision, so reading it there would change the 1.7 behaviour (I1).
    bool legacy() const { return !binding; }   // true: run the present 1.7 code path
    std::string guardUnknown;  // a graph REMOVE blocked because a guard row could not be judged (NaN feature)
};

// The matrix.
class Matrix {
public:
    double tauRemove = 0.05, tauJoin = 0.01;
    int minN = 50;
    int version = 1;

    // The compiled-in table (DECISION_MATRIX.md section 4).
    static Matrix defaults();
    // Parses text / a file. False with `err` set (naming the line) on any malformed line;
    // *this is unchanged then.
    bool parse(const std::string& text, const std::string& name, std::string& err);
    bool load(const std::string& path, std::string& err);
    // The TSV form; parse(toTsv()) yields the same matrix.
    std::string toTsv() const;

    const std::vector<Row>& rows() const { return rows_; }
    std::vector<const Row*> rowsOf(Class c) const;   // in evaluation order
    const Row* find(const std::string& cell) const;
    double tauFor(Class c) const { return (c == Class::JOIN || c == Class::GAP) ? tauJoin : tauRemove; }

    // First matching row in priority order, then calibration demotion. Pure: no mode, no ledger.
    Decision evaluate(Class c, const Features& f, const Bounds& b) const;
    // Why `row` would be demoted in act mode ("" = it would run as written).
    std::string demotion(const Row& row) const;

private:
    std::vector<Row> rows_;   // sorted by (class, prio, order)
    void sortRows();
};

// Clopper-Pearson: the p such that P(X <= bad | n, p) = 1 - confidence (default one-sided 95%).
// 1 when n == 0 or bad >= n.
double clopperPearsonUpper(long long n, long long bad, double confidence = 0.95);

// Names (for tests and tools).
std::vector<std::string> featureNames();
std::vector<std::string> boundNames();

// ---- the run-time engine

enum class Mode { Off, Audit, Act };
enum class LedgerMode { Off, Sample, Full };

struct Config {
    Mode mode = Mode::Off;
    unsigned classMask = 0;          // bit per Class that acts in act mode
    std::string tablePath;           // "" = compiled-in
    LedgerMode ledger = LedgerMode::Off;

    bool classActs(Class c) const { return (classMask >> static_cast<int>(c)) & 1u; }
    // Reads the TESSERACT_DM* flags (v18::dmFlags); an unknown word in TESSERACT_DM_CLASSES
    // prints "error: ..." and exits with status 2, as every malformed flag does.
    static Config fromEnv();
    // "tip,con" -> mask. False with `err` on an unknown word. "" gives the all-classes mask.
    static bool parseClasses(const std::string& text, unsigned& mask, std::string& err);
};

// Where a decision was taken, for the ledger.
struct Context {
    int k = -1, round = 0;
    long long obj = -1, other = -1, lenBp = -1;
    int fromEnd = -1, toEnd = -1;   // join: the ends of obj / other (-1 = unknown)
    // Stable hash of the object (class, identity, ends), 0 = not computed. It is the 1% sample key
    // and the identity dm_fit dedupes on; node ids are renumbered at every compaction, so it must
    // not be built from them alone.
    std::uint64_t objKey = 0;
    bool finalRung = false;
    // What the engine's caller did with the object ("tip:remove", "join/pair:accept"), written into the
    // reason as `actual=` so an audit row can be set against the 1.7 rule that decided.
    std::string actual;
};

class Engine {
public:
    Engine() = default;                              // mode Off
    // Builds the matrix from cfg (the table file when named). False with `err` when it fails.
    bool init(const Config& cfg, std::string& err);
    bool init(const Config& cfg, Matrix m);

    const Config& config() const { return cfg_; }
    const Matrix& matrix() const { return m_; }
    bool enabled() const { return cfg_.mode != Mode::Off; }

    // Mode Off: returns a default Decision (ran == false) after one comparison; nothing is
    // evaluated, counted or written. Otherwise evaluates, counts, writes the ledger row, and
    // sets `acted` (only in act mode, for a class in the mask, when the effective verdict is
    // Act). The Decision tells the caller what to do; the engine changes no graph.
    Decision decide(Class c, Features f, const Bounds& b, const Context& ctx = Context()) const;

    // Fires per cell and verdict since init (a copy; thread safe).
    struct CellCount { long long fired = 0, acted = 0, demoted = 0; };
    std::map<std::string, CellCount> counts() const;
    // One line per cell: "cell\tfired\tacted\tdemoted" (for decisions.summary.tsv).
    std::string summaryTsv() const;

    // True when decide() writes a ledger row for this evaluated decision (the sampling policy of
    // TESSERACT_DM_LEDGER). Pure: a caller that wants to attach something to the written rows (the
    // object sequences of dm_audit) asks the same question decide() asked.
    bool wantRow(Class c, const Decision& d, const Features& f, const Context& ctx) const;

private:
    Config cfg_;
    Matrix m_;
    mutable std::mutex mu_;
    mutable std::map<std::string, CellCount> counts_;
};

}  // namespace dm
}  // namespace ts
