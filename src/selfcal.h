// Self-calibration stage v1 (v1.8, package SC): the assembler finds the strand formula of the
// library it is processing, and the graph rules use it.
//
// THE FORMULA. Real sequence is read from both strands; a systematic sequencing error is read from
// one (src/strand_evidence.h). How strongly a library respects that, and from how many reads it
// can be told, is a property of THIS library, so nothing here is a profile: at every round of
// every rung the model is fitted from the library's own clear cases:
//
//   real   long unitigs (>= 600 bp) at single-copy depth (within 0.7 - 1.3 x the long-unitig
//          median), cut into chunks of 300 k-mers. Their minor-strand share is the library's
//          strand-skew prior: a symmetric Beta(kappa/2, kappa/2) on the forward share of a read,
//          kappa from the variance of the chunk shares around 1/2 (a skewed library has a small
//          kappa, a clean one a large kappa).
//   error  branches far below a sibling at their junction (ratio <= band; 0.02 where the library
//          has 200 or more such branches with reads, else 0.05, else 0.1). Their strand-pure
//          members give the leak rate eps of the one-strand model; their one-strand fraction is
//          reported next to what the real model alone would give (errHit / errExp).
//
// THE CLASSIFIER. An arm with n reads (the median read count over its sampled k-mers) of which m
// are on its minor strand has Bayes factor  BF = P(m | n, real) / P(m | n, error)  with
//     P(. | real)  = the beta-binomial of the library's own prior (kappa), folded to the minor strand
//     P(. | error) = binomial(n, eps), eps the mean minor share of the error-band branches
// BF >= 10 is REAL, but only if the arm's minor share is also at least the library's own real
// floor (the q05 of the minor share of short real unitigs, at most 0.3): an arm that leaks 10 to
// 25 % of its reads to the minor strand fits neither model and is UNDECIDED. BF <= 0.02 is ERROR,
// anything else, or n < 3, is UNDECIDED. ERROR also needs the
// KEPT path (what the arm is compared with) to be balanced itself (n >= 8, minor share >= 0.2):
// an arm is an error because it is one-sided where its sibling is not. The thresholds are in
// units of reads, so the same arm shape is a firmer verdict at 100 reads than at 10: the
// classifier is read-count dependent by construction (tests/test_selfcal.cpp).
//
// THE GATE (one-sided, LADDER O.4). The gate is the library's, measured where the decisions are
// taken: the q05 of the minor share of SHORT (<= 700 bp), single-copy, non-weak unitigs with 8 or
// more reads (locus skew shows at arm size and averages away over long chunks), leaving out every
// unitig below errRatio x a sibling at one of its junctions: those are the classifier's own candidates
// (on a GC-biased library a one-strand error beside a 4x-deep path sits at single-copy depth). When it fails,
// the ERROR calls and every pop beyond the release rule are off (the rule is the release rule),
// but a REAL call still protects an arm from a relative cut. Fails: fewer than 30 chunks or 2 long
// unitigs or 20 short ones (no model at all: nothing acts), single-copy depth under 16 reads, a
// short-unitig q05 under 0.2 (strand-skewed or single-strand), an error leak eps at its cap, a prior check that fails on the
// arm-scale prior (kappa fitted on the short sample's bulk, binomial noise removed; tolerance = 5 / 10 % + the sample's own
// measured one-strand load + 3 sigma), fewer arm windows than a zero-hit Wilson bound needs (about 160), or a
// MEASURED false-error rate: the fraction of ARM-SIZED WINDOWS (100 k-mers) of the long single-copy unitigs the classifier
// calls ERROR (BF only, own read count, the model's eps), as a one-sided 90 % Wilson upper bound, above 1 %. Windows of long
// unitigs are real sequence whatever their strand; the short-unitig sample is not (on E. coli library 2 it holds 1 to 4 % deep one-strand
// systematic-error unitigs that no graph partner marks), so the short sample feeds the q05 and the prior check only, after
// leaving out every short unitig with a Hamming-1/2 sibling, a parallel bubble arm, a tip, or under errRatio x a sibling.
// The model's own alpha (reported as
// model_alpha) cannot exceed 0.02 whatever the sample holds and is a diagnostic only. A q05
// of 0.2 to 0.3 is borderline: the flat fallback (O.5.5), the error cap is the undecided cap
// (0.2). The same fallback is taken at run time when more than 1 % of the error-class pops (at
// least 100) had a kept-path minor share under 0.3.
// SCOPE. Only paired reads are counted (merged and single-end reads read an R2-derived error as
// balanced); a library with no paired reads builds no table. Relative pops beyond the release
// exist only where the release has a relative rule (BUBBLE_RELATIVE, PATH_BULGE, EC_RELATIVE).
//
// THE DECISIONS (decideArm; one function for popBubbles, removeBulgesSpades and removePathBulges):
//   ratio <= floor (0.05)                          pop, whatever the class
//   absolute-cap pop (popBubbles' loser cap)       unchanged (kept against a REAL arm only with ABS_VETO)
//   ERROR     and ratio <= 0.5                     pop; may bypass the collapsed-core veto if the
//                                                  core keeps both ends branching without the arm
//   UNDECIDED and ratio <= 0.2                     pop (not a collapsed-core exit)
//   REAL                                           never popped by a relative rule
// Tips (decideTip) and connectors (decideConnector): a REAL one is not cut by the RELATIVE coverage
// rule above the floor; an ERROR one may be cut above the release ratio up to a cap (tip 0.5,
// connector 0.3); undecided and every absolute-bound (chimera) cut are the release behaviour. The
// kept evidence is the sibling's k-mers within one read length of the junction.
#pragma once

#include <algorithm>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "strand_evidence.h"
#include "v18_flags.h"

namespace ts {

class UnitigGraph;
class SequenceStore;

namespace selfcal {

using Config = v18::SelfcalFlags;

enum class Cls { Undecided, Real, Error };

// What one arm looked like.
struct Call {
    Cls cls = Cls::Undecided;
    uint32_t n = 0;          // reads that stand for the arm (median read count of its sampled k-mers)
    uint32_t m = 0;          // of which on its minor strand
    uint32_t sampled = 0;    // sampled k-mers behind it
    double minor = 0.5;      // pooled minor-strand share
    double logBF = 0.0;      // ln BF(real : error); 0 when n < 3
    bool haveKept = false;
    uint32_t keptN = 0;
    double keptMinor = -1.0;
    bool evaluated = false;  // the reads were looked at (an arm at or under the floor is not)
    const char* why = "";    // "", "n<3", "kept_unbalanced", "leaky"
    std::string note() const;   // "strand n=..;minor=..;kept_minor=..;bf=.."
};

struct Model {
    bool fitted = false;
    bool gate = false;            // the ERROR calls and the pops beyond the release rule are on for this library here
    bool protect = false;         // the model has data: a REAL call protects an arm even when the gate is closed
    bool borderline = false;      // gate open with a short-unitig q05 of 0.2 .. 0.3: flat fallback (error cap = undecided cap)
    std::string gateWhy = "not_fitted";
    double depth = 0;             // median read count of the real chunks
    double kappa = 1e4;           // concentration of the real forward-share prior
    double eps = 0.05;            // minor-strand leak of the one-strand (error) model
    size_t longUnitigs = 0;
    size_t realChunks = 0;
    double realQ05 = 0;           // 5th percentile of the long real chunks' minor share (reported; not the gate)
    size_t shortUnitigs = 0;      // short single-copy unitigs with 8 or more reads (the gate's sample)
    double shortQ05 = 0;          // their 5th percentile of the minor share: the gate's statistic
    double realFloorShare = 0;    // upper bound of the REAL floor, as a share: min(shortQ05, 0.3); the floor itself is realFloorM(n)
    double errRealFrac = 0;       // fraction of the error-band branches the classifier calls REAL (model check)
    double modelAlpha = 0;        // DIAGNOSTIC: the model's own type-I error at arm size, pErrorUnderPrior(nTest) on the arm-scale prior. By the
                                  // likelihood-ratio inequality it is at most bfError whatever the library holds: it is NOT a false-error rate
    double falseErr = 0;          // THE GATE'S MEASUREMENT: fraction of the arm windows of long single-copy unitigs the classifier calls ERROR (BF only, own n)
    double falseErrUb = 0;        // its one-sided Wilson upper bound (z = kWilsonZ); the gate needs it at or under 1 %
    size_t falseErrHits = 0;
    size_t partnerExcluded = 0;   // short unitigs left out of the sample for a Hamming-1/2 partner, a parallel arm or a tip
    double kappaArm = 0;          // strand prior fitted on the arm scale (short sample bulk, binomial noise removed); used by the prior check
    std::vector<std::pair<uint32_t, uint32_t>> gateObs;   // the false-error sample: (n reads, m minor-strand reads) per arm window of a long single-copy unitig
    double realFpEmp = 0;         // diagnostic only: mean pErrorGivenShare over the sample (counts the sample's own contamination)
    double oneStrandLoad = 0;     // diagnostic: share of the sample with minor share < 0.1 (the library's systematic-error load)
    double pit05 = 0, pit10 = 0;  // share of the sample below the prior's own 5 / 10 % quantile (contamination-robust prior check)
    size_t sampleEligible = 0;    // short single-copy unitigs eligible for the sample before the cap
    double errBand = 0;
    size_t errCands = 0;          // error-band branches with reads
    double errHit = 0;            // fraction of them called ERROR (BF only, kept path ignored)
    double errExp = 0;            // the fraction the real model alone would give them
    double bfReal = 10.0;
    double bfError = 0.02;

    // ln BF(real : error) for an arm of n reads with m on the minor strand (m <= n/2).
    double logBF(uint32_t n, uint32_t m) const;
    // P(call = error | arm drawn from real with forward-share f) at n reads; for fp and errExp.
    double pErrorGivenShare(uint32_t n, double f) const;
    // kap <= 0: the model's own kappa.
    double pErrorUnderPrior(uint32_t n, double kap = -1.0) const;
    // The smallest window sample whose zero-hit Wilson bound is under the 1 % bar.
    static size_t minGateSample();
    static double wilsonUpper(size_t hits, size_t n);
    // Probability integral transform of an arm (n reads, m on the minor strand) under the fitted prior, mid-p:
    // uniform on (0, 1) for an arm drawn from the real model.
    double pitReal(uint32_t n, uint32_t m) const;
    // SC-4: the REAL floor in READS. An arm of n reads is REAL only with at least this many on its minor
    // strand: the smallest count whose lower-tail probability under the library's real prior is at least
    // kFloorTail, but never above the library's own share floor (realFloorShare) of n. It follows n.
    uint32_t realFloorM(uint32_t n) const;
    // The gate from the fitted numbers (depth, shortQ05, the prior check, the model-predicted false-error rate). Called
    // by the fit and again when the round's error leak is replaced by the richest round's.
    void finalizeGate();
    Call classify(const strand::ArmEvidence& arm, const strand::ArmEvidence* kept) const;
};

// Fits the model from the graph as it stands and the table's counts.
Model fitModel(const UnitigGraph& g, const strand::Table& t, const Config& cfg);

struct Verdict {
    bool pop = false;
    bool coreBypass = false;      // an ERROR pop: may override the collapsed-core veto (if the core stays branching)
    const char* reason = "";
};
// The shared bubble-arm decision. `absJustified`: the release rule pops this arm on an absolute cap.
// strictUnd: the UNDECIDED tier pops only arms whose evidence is ambiguous (Bayes factor between the bounds), not arms
// that carry no measurement (why "n<3") or that fit neither model ("leaky"); used by the superbubble pass (R4-3).
Verdict decideArm(const Config& c, const Call& call, double ratio, bool absJustified, bool strictUnd = false);
// Additive mode (TESSERACT_STRAND_MODE=additive): the base decision stands; the strand rule only ADDS the removal of an
// ERROR-class arm above the base rule, up to c.errRatio (and anything at or under the floor).
Verdict decideArmAdditive(const Config& c, const Call& call, double ratio, bool absJustified, bool basePop);

enum class Act { Defer, Clip, Keep };
// relativeClip: the release coverage rule (relative to the sibling) says clip.
Act decideTip(const Config& c, const Call& call, double ratio, bool relativeClip, const char** why);
// releaseCut: the release cuts it (relative or absolute); belowAbsoluteBound: the absolute (chimera) bound
// is among the reasons. Only a purely relative cut is vetoed by a REAL class.
Act decideConnector(const Config& c, const Call& call, double ratio, bool releaseCut, bool belowAbsoluteBound,
                    const char** why);

struct SiteCounts {
    uint64_t eval = 0, error = 0, real = 0, undecided = 0;
    uint64_t popFloor = 0, popError = 0, popUndecided = 0, popAbs = 0, popRelease = 0;   // popRelease: closed gate, the release rule's own pop
    uint64_t keepReal = 0, keepUndecided = 0, keepErrorAbove = 0;
    uint64_t absPopOfReal = 0;      // absolute-cap pops of a REAL-class arm (left alone unless ABS_VETO)
    uint64_t absCutOfReal = 0;      // absolute-bound connector cuts of a REAL-class connector (left alone)
    uint64_t errPops = 0, errPopsLowKept = 0;   // ERROR pops, and those with a kept-path minor share under 0.3
    uint64_t coreBypass = 0, coreVeto = 0;
    uint64_t strandClip = 0, strandKeep = 0;   // tips and connectors
};

// One rung's state: the evidence table, the model, the counters. Owned by the assembler, pointed to
// by the graph (UnitigGraph::setSelfcal) from the start of the rung's simplification to the end of
// its post-gap-closing cleanup.
class Rung {
public:
    explicit Rung(const Config& c) : cfg_(c), table_(new strand::Table()) {}
    // Builds the query set from the graph, counts the reads in one pass. False: not built.
    bool build(const UnitigGraph& g, const SequenceStore& reads, int threads, bool verbose);
    // Builds from an existing table (tests).
    void adopt(std::unique_ptr<strand::Table> t) { table_ = std::move(t); built_ = true; }
    // Fits the model on the graph as it is now; call at the start of every round.
    void refit(const UnitigGraph& g, int round, bool verbose);
    // active: the model has data (a REAL call protects). errorsOn: the gate is open (ERROR calls and the
    // pops beyond the release rule).
    bool active() const { return built_ && (model_.gate || model_.protect); }
    bool errorsOn() const { return built_ && model_.gate; }
    bool alarm() const { return alarm_; }
    void setAlarm(bool a) { alarm_ = a; }
    bool flat() const { return model_.borderline || alarm_; }   // O.5.5 fallback
    // The ratio caps in force now: 0 when the gate is closed; the undecided cap under the flat fallback.
    double errCapNow() const { return !errorsOn() ? 0.0 : flat() ? std::min(cfg_.errRatio, cfg_.undRatio) : cfg_.errRatio; }
    double undCapNow() const { return errorsOn() ? cfg_.undRatio : 0.0; }
    double tipCapNow() const { return !errorsOn() ? 0.0 : flat() ? std::min(cfg_.tipCap, cfg_.undRatio) : cfg_.tipCap; }
    double ecCapNow() const { return !errorsOn() ? 0.0 : flat() ? std::min(cfg_.ecCap, cfg_.undRatio) : cfg_.ecCap; }
    bool bubbles() const { return cfg_.bubbles && active(); }
    bool tips() const { return cfg_.tips && active(); }
    bool ec() const { return cfg_.ec && active(); }
    const Config& cfg() const { return cfg_; }
    Config& cfg() { return cfg_; }
    const Model& model() const { return model_; }
    Model& model() { return model_; }
    const strand::Table& table() const { return *table_; }

    // Evidence of a path: unitigs with the end each is entered through (0 = traversed forward).
    strand::ArmEvidence evidenceOf(const UnitigGraph& g, const std::vector<std::pair<uint32_t, int>>& steps) const;
    // keptWindowBp > 0: the first kept step is cut to its first keptWindowBp bases from the end it is
    // entered through (the sibling's k-mers at the junction, not the whole unitig).
    Call call(const UnitigGraph& g, const std::vector<std::pair<uint32_t, int>>& arm,
              const std::vector<std::pair<uint32_t, int>>* kept, size_t keptWindowBp = 0) const;
    // Debug only (TESSERACT_SELFCAL_DUMP): the pass the next decisions belong to.
    void setPass(const char* p) { pass_ = p; }
    // Debug only (TESSERACT_SELFCAL_DUMP): one row per tip or connector the graph removed, whoever decided
    // (the base rule or the strand rule), with the removed sequence when it is at most 1 kb (SC-9).
    void dumpRemoval(const char* site, const std::string& seq, double cov, double ratio, const char* reason) const;
    bool dumping() const { return !cfg_.dumpDir.empty(); }
    size_t keptWindow() const { return readLen_ + static_cast<size_t>(k); }
    void setReadLength(size_t l) { readLen_ = l; }

    // The shared decisions, with the counters of the rung. `absJustified`: the release rule pops the
    // arm on an absolute cap. `releasePop`: the release rule (relative or absolute) pops it too; it is
    // what a closed gate falls back to.
    // fullRule: the pass has no base rule of its own (the superbubble pass), so the full strand rule applies (ERROR up to
    // the error cap, UNDECIDED up to the undecided cap, REAL never) even in additive mode.
    Verdict bubbleVerdict(const Call& call, double ratio, bool absJustified, bool releasePop = true, bool strandPops = true, bool fullRule = false);
    // Per-round gate states of this rung ("round:state"), and the superbubble pass's UNDECIDED pops by why-class.
    const std::vector<std::string>& gateHistory() const { return history_; }
    uint64_t undPopNoEvidence = 0, undPopLeaky = 0, undPopAmbiguous = 0, undKeptNoEvidence = 0, undKeptLeaky = 0;
    Act tipAct(const Call& call, double ratio, bool relativeClip, const char** why);
    Act connectorAct(const Call& call, double ratio, bool releaseCut, bool belowAbsoluteBound, const char** why);

    SiteCounts bubble, tip, ec_;
    int k = 0;
    double buildSeconds = 0;
    int roundsFitted = 0;

    // One "[selfcal]" line per rung (stderr) plus a ledger note row; records the rung for the report.
    void finish(const UnitigGraph& g, bool verbose);

private:
    Config cfg_;
    std::unique_ptr<strand::Table> table_;
    Model model_;
    Model lastGood_;    // the latest fit of this rung that had data
    Model richest_;     // the fit that saw the most error-band branches
    bool built_ = false;
    bool alarm_ = false;        // O.5.5: > 1 % of the ERROR pops of the current round had a kept share under 0.3 (cumulative over the rung, re-evaluated at every ERROR pop, not latched)
    std::vector<std::string> history_;
    size_t readLen_ = 150;
    // debug dump (TESSERACT_SELFCAL_DUMP); never read by a decision
    const char* pass_ = "";
    mutable std::string dumpArm_;
    void dumpDecision(const char* site, const Call& call, double ratio, int base, const char* strand, const char* reason);
};

// ---- the run's report block (report.json "selfcal", a section of report.html) ----
struct RungSummary {
    int k = 0;
    bool built = false;
    uint64_t tableEntries = 0;
    int shift = 0;
    size_t tableBytes = 0;
    uint64_t readsScanned = 0;
    double seconds = 0;
    Model model;
    SiteCounts bubble, tip, ec;
    bool alarm = false;
    std::vector<std::string> gateHistory;
    uint64_t undPopNoEvidence = 0, undPopLeaky = 0, undPopAmbiguous = 0, undKeptNoEvidence = 0, undKeptLeaky = 0;
};
struct Ladder {
    bool ran = false;
    int k = 0;
    std::vector<double> ratios;
    std::vector<size_t> n50Strand, n50Blind, removedStrand, removedBlind;
    size_t n50Start = 0;
};
struct Report {
    Config cfg;
    bool enabled = false;
    std::string bases;     // "corrected" | "original"
    std::vector<RungSummary> rungs;
    Ladder ladder;
};
Report& report();
void resetReport();
std::string reportJson();
std::string reportHtml();

// The ladder curve on a copy of the final rung's graph (graph N50 after cumulative ratio steps).
void runLadder(const UnitigGraph& finalGraph, Rung& rung, int readLength, double meanCoverage);

}  // namespace selfcal
}  // namespace ts
