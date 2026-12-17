#include "v18_flags.h"

#include <cstdio>
#include <cstdlib>

#include "envflags.h"

namespace ts {
namespace v18 {

namespace {

std::string onOff(bool v) { return v ? "1" : "0"; }

// Shortest decimal that reads back to the same double (the form the [config] line prints).
std::string number(double x) {
    char buf[64];
    for (int p = 1; p <= 17; ++p) {
        std::snprintf(buf, sizeof buf, "%.*g", p, x);
        if (std::strtod(buf, nullptr) == x) break;
    }
    return buf;
}

std::string textOf(const char* v) { return v ? std::string(v) : std::string(); }

}  // namespace

GraphRules graphRules() {
    GraphRules g;
    g.spadesEcOrder = env::on("TESSERACT_SPADES_EC_ORDER", false);
    g.spadesBulgeRatio = env::real("TESSERACT_SPADES_BULGE_RATIO", 0.0);
    g.spadesTipTopology = env::on("TESSERACT_SPADES_TIP_TOPOLOGY", false);
    g.spadesTipRequeue = env::on("TESSERACT_SPADES_TIP_REQUEUE", false);
    g.spadesSchedule = env::on("TESSERACT_SPADES_SCHEDULE", false);
    g.spadesIsolatedFinal = env::on("TESSERACT_SPADES_ISOLATED_FINAL", false);
    g.spadesCleanup = env::on("TESSERACT_SPADES_CLEANUP", false);
    g.spadesUnits = env::on("TESSERACT_SPADES_UNITS", false);
    g.spadesEcBound = env::on("TESSERACT_SPADES_EC_BOUND", false);
    g.spadesEarlyGapclose = env::on("TESSERACT_SPADES_EARLY_GAPCLOSE", false);
    g.spadesBulgePaths = env::on("TESSERACT_SPADES_BULGE_PATHS", false);
    g.spadesBulgeProject = env::on("TESSERACT_SPADES_BULGE_PROJECT", false);
    g.spadesTipRctc = env::real("TESSERACT_SPADES_TIP_RCTC", 0.0);
    g.pathBulge = env::real("TESSERACT_PATH_BULGE", 0.0);
    g.ecAllLinks = env::on("TESSERACT_EC_ALL_LINKS", false);
    g.simplifyConverge = env::on("TESSERACT_SIMPLIFY_CONVERGE", false);
    g.localWeakGuard = env::on("TESSERACT_LOCAL_WEAK_GUARD", false);
    // ---- v1.8 WP-G flags ----
    g.bubbleGuards = env::on("TESSERACT_BUBBLE_GUARDS", false);
    // ---- end v1.8 WP-G flags ----
    return g;
}

bool GraphRules::any() const {
    return spadesEcOrder || spadesBulgeRatio > 0.0 || spadesTipTopology || spadesTipRequeue ||
           spadesSchedule || spadesIsolatedFinal || spadesCleanup || spadesUnits || spadesEcBound ||
           spadesEarlyGapclose || spadesBulgePaths || spadesBulgeProject || spadesTipRctc > 0.0 ||
           pathBulge > 0.0 || ecAllLinks || simplifyConverge || localWeakGuard || bubbleGuards;
}

ResolverRules resolverRules() {
    ResolverRules r;
    r.gcFitConverge = env::on("TESSERACT_GC_FIT_CONVERGE", false);
    r.collapsedCore = env::on("TESSERACT_COLLAPSED_CORE", false);
    r.loneEvidence = env::on("TESSERACT_LONE_EVIDENCE", false);
    r.threadSupport = env::on("TESSERACT_THREAD_SUPPORT", false);
    r.scafRunnerUp = env::on("TESSERACT_SCAF_RUNNERUP", false);
    r.gapfillLocalFloor = env::on("TESSERACT_GAPFILL_LOCAL_FLOOR", false);
    r.localUnique = env::on("TESSERACT_LOCAL_UNIQUE", false);
    r.dropoutLocal = env::on("TESSERACT_DROPOUT_LOCAL", false);
    r.pairBarLocal = env::on("TESSERACT_PAIR_BAR_LOCAL", false);
    r.spadesRrAmbiguousAll = env::on("TESSERACT_SPADES_RR_AMBIGUOUS_ALL", false);
    r.spadesRrReachAll = env::on("TESSERACT_SPADES_RR_REACH_ALL", false);
    r.spadesRrTrivialSuffix = env::on("TESSERACT_SPADES_RR_TRIVIAL_SUFFIX", false);
    r.spadesRrWeight = env::on("TESSERACT_SPADES_RR_WEIGHT", false);
    r.spadesScafMustOverlap = env::on("TESSERACT_SPADES_SCAF_MUST_OVERLAP", false);
    r.spadesRrSupportRatio = env::real("TESSERACT_SPADES_RR_SUPPORT_RATIO", 0.0);
    return r;
}

bool ResolverRules::any() const {
    return gcFitConverge || collapsedCore || loneEvidence || threadSupport || scafRunnerUp ||
           gapfillLocalFloor || localUnique || dropoutLocal || pairBarLocal || spadesRrAmbiguousAll ||
           spadesRrReachAll || spadesRrTrivialSuffix || spadesRrWeight || spadesScafMustOverlap ||
           spadesRrSupportRatio > 0.0;
}

Hooks hooks() {
    Hooks h;
    h.ledger = env::on("TESSERACT_LEDGER", false);
    h.evaluate = env::on("TESSERACT_EVALUATE", false);
    h.evalMapper = textOf(env::text("TESSERACT_EVAL_MAPPER"));
    h.graphFigureCmd = textOf(env::text("TESSERACT_GRAPH_FIGURE_CMD"));
    return h;
}

std::vector<std::pair<std::string, std::string>> effective() {
    const GraphRules g = graphRules();
    const ResolverRules r = resolverRules();
    const Hooks h = hooks();
    std::vector<std::pair<std::string, std::string>> v = {
        {"TESSERACT_SPADES_EC_ORDER", onOff(g.spadesEcOrder)},
        {"TESSERACT_SPADES_BULGE_RATIO", number(g.spadesBulgeRatio)},
        {"TESSERACT_SPADES_TIP_TOPOLOGY", onOff(g.spadesTipTopology)},
        {"TESSERACT_SPADES_TIP_REQUEUE", onOff(g.spadesTipRequeue)},
        {"TESSERACT_SPADES_SCHEDULE", onOff(g.spadesSchedule)},
        {"TESSERACT_SPADES_ISOLATED_FINAL", onOff(g.spadesIsolatedFinal)},
        {"TESSERACT_SPADES_CLEANUP", onOff(g.spadesCleanup)},
        {"TESSERACT_SPADES_UNITS", onOff(g.spadesUnits)},
        {"TESSERACT_SPADES_EC_BOUND", onOff(g.spadesEcBound)},
        {"TESSERACT_SPADES_EARLY_GAPCLOSE", onOff(g.spadesEarlyGapclose)},
        {"TESSERACT_SPADES_BULGE_PATHS", onOff(g.spadesBulgePaths)},
        {"TESSERACT_SPADES_BULGE_PROJECT", onOff(g.spadesBulgeProject)},
        {"TESSERACT_SPADES_TIP_RCTC", number(g.spadesTipRctc)},
        {"TESSERACT_PATH_BULGE", number(g.pathBulge)},
        {"TESSERACT_EC_ALL_LINKS", onOff(g.ecAllLinks)},
        {"TESSERACT_SIMPLIFY_CONVERGE", onOff(g.simplifyConverge)},
        {"TESSERACT_LOCAL_WEAK_GUARD", onOff(g.localWeakGuard)},
        {"TESSERACT_GC_FIT_CONVERGE", onOff(r.gcFitConverge)},
        {"TESSERACT_COLLAPSED_CORE", onOff(r.collapsedCore)},
        {"TESSERACT_LONE_EVIDENCE", onOff(r.loneEvidence)},
        {"TESSERACT_THREAD_SUPPORT", onOff(r.threadSupport)},
        {"TESSERACT_SCAF_RUNNERUP", onOff(r.scafRunnerUp)},
        {"TESSERACT_GAPFILL_LOCAL_FLOOR", onOff(r.gapfillLocalFloor)},
        {"TESSERACT_LOCAL_UNIQUE", onOff(r.localUnique)},
        {"TESSERACT_DROPOUT_LOCAL", onOff(r.dropoutLocal)},
        {"TESSERACT_PAIR_BAR_LOCAL", onOff(r.pairBarLocal)},
        {"TESSERACT_SPADES_RR_AMBIGUOUS_ALL", onOff(r.spadesRrAmbiguousAll)},
        {"TESSERACT_SPADES_RR_REACH_ALL", onOff(r.spadesRrReachAll)},
        {"TESSERACT_SPADES_RR_TRIVIAL_SUFFIX", onOff(r.spadesRrTrivialSuffix)},
        {"TESSERACT_SPADES_RR_WEIGHT", onOff(r.spadesRrWeight)},
        {"TESSERACT_SPADES_SCAF_MUST_OVERLAP", onOff(r.spadesScafMustOverlap)},
        {"TESSERACT_SPADES_RR_SUPPORT_RATIO", number(r.spadesRrSupportRatio)},
        {"TESSERACT_LEDGER", onOff(h.ledger)},
        {"TESSERACT_EVALUATE", onOff(h.evaluate)},
        {"TESSERACT_EVAL_MAPPER", h.evalMapper},
        {"TESSERACT_GRAPH_FIGURE_CMD", h.graphFigureCmd},
        // ---- v1.8 WP-G flags ----
        {"TESSERACT_BUBBLE_GUARDS", onOff(g.bubbleGuards)},
        // ---- end v1.8 WP-G flags ----
    };
    return v;
}


// ---- v1.8 WP-DM flags ----
DmFlags dmFlags() {
    DmFlags f;
    if (const char* v = env::text("TESSERACT_DM")) f.mode = v;
    f.classes = textOf(env::text("TESSERACT_DM_CLASSES"));
    f.table = textOf(env::text("TESSERACT_DM_TABLE"));
    if (const char* v = env::text("TESSERACT_DM_LEDGER")) f.ledger = v;
    return f;
}
// ---- end v1.8 WP-DM flags ----

// ---- v1.8 SC flags ----
SelfcalFlags selfcalFlags() {
    SelfcalFlags f;
    f.selfcal = env::on("TESSERACT_SELFCAL", false);
    f.bubbles = f.selfcal || env::on("TESSERACT_STRAND_BUBBLES", false);
    f.tips = f.selfcal || env::on("TESSERACT_STRAND_TIPS", false);
    f.ec = f.selfcal || env::on("TESSERACT_STRAND_EC", false);
    f.absVeto = env::on("TESSERACT_STRAND_ABS_VETO", false);
    if (const char* m = env::text("TESSERACT_STRAND_MODE")) f.additive = std::string(m) != "veto";
    if (const char* d = env::text("TESSERACT_SELFCAL_DUMP")) f.dumpDir = d;
    if (f.any()) {   // the tunables are read only when a switch is on
        f.cap = env::integer("TESSERACT_STRAND_CAP", f.cap);
        f.floorRatio = env::real("TESSERACT_STRAND_FLOOR", f.floorRatio);
        f.errRatio = env::real("TESSERACT_STRAND_ERR_RATIO", f.errRatio);
        f.undRatio = env::real("TESSERACT_STRAND_UND_RATIO", f.undRatio);
        f.tipCap = env::real("TESSERACT_STRAND_TIP_CAP", f.tipCap);
        f.ecCap = env::real("TESSERACT_STRAND_EC_CAP", f.ecCap);
    }
    return f;
}
// ---- end v1.8 SC flags ----

// ---- v1.8 SC ledger flags ----
LedgerFlags ledgerFlags() {
    LedgerFlags f;
    f.gzipBytes = env::integer("TESSERACT_LEDGER_GZIP_BYTES", 0);
    f.dmObjects = env::on("TESSERACT_DM_OBJECTS", false);
    return f;
}
// ---- end v1.8 SC ledger flags ----

}  // namespace v18
}  // namespace ts

// ---- v1.8 WP-R part C: join guards ----
namespace ts {
namespace v18 {

JoinGuardRules joinGuardRules() {
    JoinGuardRules j;
    j.weakCoreGuard = env::on("TESSERACT_WEAK_CORE_GUARD", false);
    j.anchorNonCore = env::on("TESSERACT_ANCHOR_NONCORE", false);
    j.loopDominance = env::on("TESSERACT_LOOP_DOMINANCE", false);
    j.coreLookthrough = env::on("TESSERACT_CORE_LOOKTHROUGH", false);
    j.armCore = env::on("TESSERACT_ARM_CORE", false);
    j.linkageVeto = env::on("TESSERACT_LINKAGE_VETO", false);
    j.routeLinked = env::on("TESSERACT_ROUTE_LINKED", false);
    j.threadReach = env::on("TESSERACT_THREAD_REACH", false);
    j.directRepeatGuard = env::on("TESSERACT_DIRECT_REPEAT_GUARD", false);
    j.repeatEndMark = env::on("TESSERACT_REPEAT_END_MARK", false);
    return j;
}

bool JoinGuardRules::any() const {
    return weakCoreGuard || anchorNonCore || loopDominance || coreLookthrough || armCore || linkageVeto ||
           routeLinked || threadReach || directRepeatGuard || repeatEndMark;
}

std::vector<std::pair<std::string, std::string>> joinGuardEffective() {
    const JoinGuardRules j = joinGuardRules();
    return {
        {"TESSERACT_WEAK_CORE_GUARD", onOff(j.weakCoreGuard)},
        {"TESSERACT_ANCHOR_NONCORE", onOff(j.anchorNonCore)},
        {"TESSERACT_LOOP_DOMINANCE", onOff(j.loopDominance)},
        {"TESSERACT_CORE_LOOKTHROUGH", onOff(j.coreLookthrough)},
        {"TESSERACT_ARM_CORE", onOff(j.armCore)},
        {"TESSERACT_LINKAGE_VETO", onOff(j.linkageVeto)},
        {"TESSERACT_ROUTE_LINKED", onOff(j.routeLinked)},
        {"TESSERACT_THREAD_REACH", onOff(j.threadReach)},
        {"TESSERACT_DIRECT_REPEAT_GUARD", onOff(j.directRepeatGuard)},
        {"TESSERACT_REPEAT_END_MARK", onOff(j.repeatEndMark)},
    };
}

}  // namespace v18
}  // namespace ts
// ---- end v1.8 WP-R part C ----

// ---- v1.8 evaluation-completion flags ----
namespace ts {
namespace v18 {

EvalRules evalRules() {
    EvalRules e;
    const bool all = env::on("TESSERACT_EVAL_COMPLETE", false);
    e.linkAll = env::on("TESSERACT_EVAL_LINK_ALL", false) || all;
    e.parityUnknown = env::on("TESSERACT_EVAL_PARITY_UNKNOWN", false) || all;
    e.r10 = env::on("TESSERACT_EVAL_R10", false) || all;
    e.arms = env::on("TESSERACT_EVAL_ARMS", false) || all;
    e.composite = env::on("TESSERACT_EVAL_COMPOSITE", false) || all;
    e.events = env::on("TESSERACT_EVAL_EVENTS", false) || all;
    e.graphNa = env::on("TESSERACT_EVAL_GRAPH_NA", false) || all;
    e.gcFitLong = env::on("TESSERACT_EVAL_GC_FIT_LONG", false) || all;
    return e;
}

bool EvalRules::any() const {
    return linkAll || parityUnknown || r10 || arms || composite || events || graphNa || gcFitLong;
}

std::vector<std::pair<std::string, std::string>> evalEffective() {
    const EvalRules e = evalRules();
    return {
        {"TESSERACT_EVAL_LINK_ALL", onOff(e.linkAll)},
        {"TESSERACT_EVAL_PARITY_UNKNOWN", onOff(e.parityUnknown)},
        {"TESSERACT_EVAL_R10", onOff(e.r10)},
        {"TESSERACT_EVAL_ARMS", onOff(e.arms)},
        {"TESSERACT_EVAL_COMPOSITE", onOff(e.composite)},
        {"TESSERACT_EVAL_EVENTS", onOff(e.events)},
        {"TESSERACT_EVAL_GRAPH_NA", onOff(e.graphNa)},
        {"TESSERACT_EVAL_GC_FIT_LONG", onOff(e.gcFitLong)},
    };
}

}  // namespace v18
}  // namespace ts
// ---- end v1.8 evaluation-completion flags ----
