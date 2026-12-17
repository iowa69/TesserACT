// TesserACT v1.8 flags: one reader per package, one field per flag.
//
// Every flag here is registered in the table of src/envflags.cpp and is DEFAULT OFF. Unset, or
// set to its off value (0 for a switch, 0 for a ratio), a run is the 1.7.0 path byte for byte.
// The readers parse through the strict envflags readers, per call, and cache nothing: read the
// struct ONCE at the top of the function that uses it (once per simplify() or per resolve()),
// never per node. A malformed value exits with status 2 and names the flag, as for every other
// flag.
//
// Rule ids are those of review/v18/understand/PLAN.md (G1-G3, S1, D1, R1, R4-R6, M1-M11);
// "PORT 5.n" is the section of review/v18/spades/PORT_SPEC.md that specifies a SPAdes port.
// A package that implements a rule reads its field here; it does not add a second reader of
// the same variable and does not edit src/envflags.cpp.
//
//   field                 flag                                  kind, off   rule
//   --- graph (src/graph.cpp, package WP-G) ------------------------------------------------
//   spadesEcOrder         TESSERACT_SPADES_EC_ORDER             0/1         PORT 5.1
//   spadesBulgeRatio      TESSERACT_SPADES_BULGE_RATIO          [0,2], 0    PORT 5.2
//   spadesTipTopology     TESSERACT_SPADES_TIP_TOPOLOGY         0/1         PORT 5.3
//   spadesTipRequeue      TESSERACT_SPADES_TIP_REQUEUE          0/1         PORT 5.4
//   spadesSchedule        TESSERACT_SPADES_SCHEDULE             0/1         PORT 5.5
//   spadesIsolatedFinal   TESSERACT_SPADES_ISOLATED_FINAL       0/1         PORT 5.6
//   spadesCleanup         TESSERACT_SPADES_CLEANUP              0/1         PORT 5.7
//   spadesUnits           TESSERACT_SPADES_UNITS                0/1         PORT 5.8
//   spadesEcBound         TESSERACT_SPADES_EC_BOUND             0/1         PORT 5.9
//   spadesEarlyGapclose   TESSERACT_SPADES_EARLY_GAPCLOSE       0/1         PORT 5.11
//   spadesBulgePaths      TESSERACT_SPADES_BULGE_PATHS          0/1         PORT 5.12
//   spadesBulgeProject    TESSERACT_SPADES_BULGE_PROJECT        0/1         PORT 5.13
//   spadesTipRctc         TESSERACT_SPADES_TIP_RCTC             [0,10], 0   PORT 5.10
//   pathBulge             TESSERACT_PATH_BULGE                  [0,1], 0    G1
//   ecAllLinks            TESSERACT_EC_ALL_LINKS                0/1         G3
//   simplifyConverge      TESSERACT_SIMPLIFY_CONVERGE           0/1         S1
//   localWeakGuard        TESSERACT_LOCAL_WEAK_GUARD            0/1         M9
//   bubbleGuards          TESSERACT_BUBBLE_GUARDS               0/1         F7, R7 (WP-G; last row of effective())
//   --- resolver and joins (src/resolve.cpp, dropout_bridge.cpp, gapfill.cpp, package WP-R) --
//   gcFitConverge         TESSERACT_GC_FIT_CONVERGE             0/1         R1
//   collapsedCore         TESSERACT_COLLAPSED_CORE              0/1         M2
//   loneEvidence          TESSERACT_LONE_EVIDENCE               0/1         M3
//   threadSupport         TESSERACT_THREAD_SUPPORT              0/1         M4
//   scafRunnerUp          TESSERACT_SCAF_RUNNERUP               0/1         M5
//   gapfillLocalFloor     TESSERACT_GAPFILL_LOCAL_FLOOR         0/1         D1
//   localUnique           TESSERACT_LOCAL_UNIQUE                0/1         R4
//   dropoutLocal          TESSERACT_DROPOUT_LOCAL               0/1         R5
//   pairBarLocal          TESSERACT_PAIR_BAR_LOCAL              0/1         R6
//   spadesRrAmbiguousAll  TESSERACT_SPADES_RR_AMBIGUOUS_ALL     0/1         PORT 5.14
//   spadesRrReachAll      TESSERACT_SPADES_RR_REACH_ALL         0/1         PORT 5.14
//   spadesRrTrivialSuffix TESSERACT_SPADES_RR_TRIVIAL_SUFFIX    0/1         PORT 5.14
//   spadesRrWeight        TESSERACT_SPADES_RR_WEIGHT            0/1         PORT 5.14
//   spadesScafMustOverlap TESSERACT_SPADES_SCAF_MUST_OVERLAP    0/1         PORT 5.14
//   spadesRrSupportRatio  TESSERACT_SPADES_RR_SUPPORT_RATIO     [0,1], 0    PORT 5.14
//   --- ledger, evaluation, figure (ledger.cpp, evaluate.cpp, report_graph.cpp) -------------
//   ledger                TESSERACT_LEDGER                      0/1         M10, "matrix rules"
//   evaluate              TESSERACT_EVALUATE                    0/1         PLAN section 3
//   evalMapper            TESSERACT_EVAL_MAPPER                 text, ""    PLAN section 3, layer R
//   (read in evaluate.cpp) TESSERACT_EVAL_DEPTH                 real, 125   PLAN section 3: the depth layer R samples to
//   graphFigureCmd        TESSERACT_GRAPH_FIGURE_CMD            text, ""    PLAN section 4
//
//   --- decision matrix (src/decision_matrix.{h,cpp}, package WP-DM) ---------------------
//   see the block "v1.8 WP-DM flags" at the end of this header
//
// The two bulge ratios are parameters on purpose: PORT_SPEC proposes the SPAdes isolate value
// 0.5, PLAN's simulation says a plain ratio above 0.2 removes real sequence on sample 64. The
// validation arms decide the value; neither is a default here.
#pragma once

#include <string>
#include <utility>
#include <vector>

namespace ts {
namespace v18 {

struct GraphRules {
    bool spadesEcOrder = false;
    double spadesBulgeRatio = 0.0;
    bool spadesTipTopology = false;
    bool spadesTipRequeue = false;
    bool spadesSchedule = false;
    bool spadesIsolatedFinal = false;
    bool spadesCleanup = false;
    bool spadesUnits = false;
    bool spadesEcBound = false;
    bool spadesEarlyGapclose = false;
    bool spadesBulgePaths = false;
    bool spadesBulgeProject = false;
    double spadesTipRctc = 0.0;
    double pathBulge = 0.0;
    bool ecAllLinks = false;
    bool simplifyConverge = false;
    bool localWeakGuard = false;
    // ---- v1.8 WP-G fields ----
    bool bubbleGuards = false;   // TESSERACT_BUBBLE_GUARDS: F7 + R7 on every bubble rule
    // ---- end v1.8 WP-G fields ----

    // True when at least one graph rule is on (a ratio counts when it is positive).
    bool any() const;
};

struct ResolverRules {
    bool gcFitConverge = false;
    bool collapsedCore = false;
    bool loneEvidence = false;
    bool threadSupport = false;
    bool scafRunnerUp = false;
    bool gapfillLocalFloor = false;
    bool localUnique = false;
    bool dropoutLocal = false;
    bool pairBarLocal = false;
    bool spadesRrAmbiguousAll = false;
    bool spadesRrReachAll = false;
    bool spadesRrTrivialSuffix = false;
    bool spadesRrWeight = false;
    bool spadesScafMustOverlap = false;
    double spadesRrSupportRatio = 0.0;

    bool any() const;
};

struct Hooks {
    bool ledger = false;
    bool evaluate = false;
    std::string evalMapper;       // "" = no mapper named
    std::string graphFigureCmd;   // "" = no figure

    bool any() const { return ledger || evaluate || !evalMapper.empty() || !graphFigureCmd.empty(); }
};

// The effective values of this process's environment. Each call re-reads the environment.
GraphRules graphRules();
ResolverRules resolverRules();
Hooks hooks();

// Every v1.8 flag as (variable name, effective value written the way the flag is set: "0",
// "1", a shortest-round-trip number, or the text), in the order of the table above. The
// decision ledger records these as its first note rows, so a decisions.tsv says which rules
// produced it.
std::vector<std::pair<std::string, std::string>> effective();

// Number of v1.8 flags (rows of effective()).
constexpr int kFlagCount = 37;   // WP-G adds TESSERACT_BUBBLE_GUARDS (appended as the last row of effective(); the integrator recomputes the count)

}  // namespace v18

// ---- v1.8 WP-DM flags ----
// DECISION_MATRIX.md section 2.2. Not part of effective() / kFlagCount (the 36 flags of WP0);
// the integrator appends them there. Raw text: decision_matrix.cpp validates the class list.
//   TESSERACT_DM          0|audit|act   off (default) | evaluate and ledger only | execute acting cells
//   TESSERACT_DM_CLASSES  text          comma list of tip,bulge,con,iso,rep,join,gap that act (unset = all, in act mode)
//   TESSERACT_DM_TABLE    text          path of a matrix TSV; unset = the compiled-in table
//   TESSERACT_DM_LEDGER   0|sample|full ledger rows of the engine (also needs TESSERACT_LEDGER=1)
namespace v18 {
struct DmFlags {
    std::string mode = "0";      // "0", "audit" or "act"
    std::string classes;         // "" = unset
    std::string table;           // "" = compiled-in
    std::string ledger = "0";    // "0", "sample" or "full"
    bool any() const { return mode != "0"; }
};
DmFlags dmFlags();
}  // namespace v18
// ---- end v1.8 WP-DM flags ----


// ---- v1.8 SC flags ----
// Self-calibration stage v1 (src/selfcal.{h,cpp}). Not part of effective() / kFlagCount.
//   TESSERACT_SELFCAL         0/1   1 = the three switches below
//   TESSERACT_STRAND_BUBBLES  0/1   bubble arms: popBubbles, removeBulgesSpades, removePathBulges
//   TESSERACT_STRAND_TIPS     0/1   tips
//   TESSERACT_STRAND_EC       0/1   erroneous connections
//   TESSERACT_STRAND_ABS_VETO 0/1   a balanced arm is kept against the absolute-cap pop too
//   TESSERACT_STRAND_MODE     additive|veto  additive (default): the base decision stands, the strand rule only ADDS removals of ERROR-class objects;
//                                            veto: veto semantics (a REAL call also keeps what the base removes) on the round-4 gate, not round 3 (experiments only)
//   TESSERACT_SELFCAL_DUMP    dir   DEBUG ONLY: dump the gate sample, error-band branches and every decision (no effect on the output)
//   TESSERACT_STRAND_CAP      int   query-set cap (k-mers per rung), default 4,000,000
//   TESSERACT_STRAND_FLOOR / _ERR_RATIO / _UND_RATIO / _TIP_CAP / _EC_CAP   ratios, defaults 0.05 / 0.5 / 0.2 / 0.5 / 0.3
namespace v18 {
struct SelfcalFlags {
    bool selfcal = false;
    bool bubbles = false;       // effective: STRAND_BUBBLES or SELFCAL
    bool tips = false;          // effective: STRAND_TIPS or SELFCAL
    bool ec = false;            // effective: STRAND_EC or SELFCAL
    bool absVeto = false;
    bool additive = true;       // TESSERACT_STRAND_MODE (default additive); false = veto
    long long cap = 4000000;
    double floorRatio = 0.05;
    double errRatio = 0.5;
    double undRatio = 0.2;
    double tipCap = 0.5;
    double ecCap = 0.3;
    std::string dumpDir;        // TESSERACT_SELFCAL_DUMP (debug only)
    bool any() const { return bubbles || tips || ec; }
};
SelfcalFlags selfcalFlags();
}  // namespace v18
// ---- end v1.8 SC flags ----


// ---- v1.8 SC ledger flags ----
//   TESSERACT_LEDGER_GZIP_BYTES  int   decisions.tsv -> decisions.tsv.gz at close when larger than this (0 = never)
//   TESSERACT_DM_OBJECTS         0/1   dm_objects.tsv: the sequence of every object the audit decided (src/dm_audit.h)
namespace v18 {
struct LedgerFlags {
    long long gzipBytes = 0;
    bool dmObjects = false;
};
LedgerFlags ledgerFlags();
}  // namespace v18
// ---- end v1.8 SC ledger flags ----

}  // namespace ts

// ---- v1.8 WP-R part C: join guards (REGRESSION.md section 5 F1-F5; misassembly_patterns.md R1-R9) ----
//   weakCoreGuard         TESSERACT_WEAK_CORE_GUARD             0/1         F1
//   anchorNonCore         TESSERACT_ANCHOR_NONCORE              0/1         F2
//   loopDominance         TESSERACT_LOOP_DOMINANCE              0/1         F4
//   coreLookthrough       TESSERACT_CORE_LOOKTHROUGH            0/1         F5
//   armCore               TESSERACT_ARM_CORE                    0/1         R1
//   linkageVeto           TESSERACT_LINKAGE_VETO                0/1         R2
//   routeLinked           TESSERACT_ROUTE_LINKED                0/1         R3
//   threadReach           TESSERACT_THREAD_REACH                0/1         R5
//   directRepeatGuard     TESSERACT_DIRECT_REPEAT_GUARD         0/1         R8
//   repeatEndMark         TESSERACT_REPEAT_END_MARK             0/1         R9
// These are kept apart from ResolverRules/effective()/kFlagCount (36) so the WP0 scaffold tests
// stay as they are; the integrator folds the block in. joinGuardEffective() lists them for the
// ledger's note rows (the assembler writes the rows whose value is not "0").
namespace ts {
namespace v18 {

struct JoinGuardRules {
    bool weakCoreGuard = false;
    bool anchorNonCore = false;
    bool loopDominance = false;
    bool coreLookthrough = false;
    bool armCore = false;
    bool linkageVeto = false;
    bool routeLinked = false;
    bool threadReach = false;
    bool directRepeatGuard = false;
    bool repeatEndMark = false;

    // Rules that need the entry-to-exit linkage counter (one pass over the reads).
    bool needsLinkage() const { return linkageVeto || routeLinked; }
    bool any() const;
};

JoinGuardRules joinGuardRules();
std::vector<std::pair<std::string, std::string>> joinGuardEffective();
constexpr int kJoinGuardFlagCount = 10;

}  // namespace v18
}  // namespace ts
// ---- end v1.8 WP-R part C ----

// ---- v1.8 evaluation-completion flags (Opus review evaluation-4 ... evaluation-9) ----
//   linkAll         TESSERACT_EVAL_LINK_ALL         0/1   evaluation-4  linkage pass on all reads, unscaled floors
//   parityUnknown   TESSERACT_EVAL_PARITY_UNKNOWN   0/1   evaluation-4  "parity unknown" when a step is unmeasured
//   r10             TESSERACT_EVAL_R10              0/1   evaluation-4  census R10: REFUTED (break) against FLAGGED
//   arms            TESSERACT_EVAL_ARMS             0/1   evaluation-5  bubble-arm composite junction test, reconciled rows
//   composite       TESSERACT_EVAL_COMPOSITE        0/1   evaluation-6  composite core rows; pair span must dominate
//   events          TESSERACT_EVAL_EVENTS           0/1   evaluation-7  rows merged into events
//   graphNa         TESSERACT_EVAL_GRAPH_NA         0/1   evaluation-8  no refuted number without a graph
//   gcFitLong       TESSERACT_EVAL_GC_FIT_LONG      0/1   evaluation-9  GC fit on contigs of at least 20 kb
//   (master)        TESSERACT_EVAL_COMPLETE         0/1   all eight on; a flag set to 0 explicitly stays off only if the master is 0
// Kept apart from effective()/kFlagCount like the join guards. evalEffective() lists the eight,
// for the ledger's note rows (written only when on). All of it is report-only: it changes
// evaluation*.tsv, report.json "evaluation" and the evaluation section of report.html, nothing else.
namespace ts {
namespace v18 {

struct EvalRules {
    bool linkAll = false;
    bool parityUnknown = false;
    bool r10 = false;
    bool arms = false;
    bool composite = false;
    bool events = false;
    bool graphNa = false;
    bool gcFitLong = false;
    bool any() const;
};

EvalRules evalRules();
std::vector<std::pair<std::string, std::string>> evalEffective();
constexpr int kEvalFlagCount = 8;

}  // namespace v18
}  // namespace ts
// ---- end v1.8 evaluation-completion flags ----
