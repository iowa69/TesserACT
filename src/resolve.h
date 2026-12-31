// Paired-end repeat resolution.
//
// The compacted graph stops wherever a repeat creates a branch, even when the
// correct way through is unambiguous given the read pairs. This stage anchors
// reads onto unitigs, learns the fragment-length distribution, and then walks
// paths through the graph choosing branches by paired-end support -- turning a
// graph of unitigs into a much smaller set of resolved contigs.
#pragma once

#include <limits>
#include <string_view>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <mutex>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include "gap_note.h"
#include "arm_denied.h"
#include "graph.h"
#include "p2_libguard.h"
#include "seqio.h"
#include "resolve_route_density.h"
#include "rival_cert.h"
#include "word_tables.h"

namespace ts {

// Where a read sits on a unitig. `pos` is always the start of the read's
// footprint in the unitig's forward frame; `orient` says which way the read
// runs along it.
struct Anchor {
    uint32_t unitig = UINT32_MAX;
    // Signed, because a read overlapping a junction legitimately hangs off
    // either end of the unitig -- and those are exactly the informative reads.
    int32_t pos = 0;
    uint8_t orient = 0;   // 0 = read runs along the unitig's forward strand
    bool mapped() const { return unitig != UINT32_MAX; }
};

struct InsertModel {
    double mean = 0;
    double stddev = 0;
    int minPlausible = 0;
    int maxPlausible = 0;
    size_t observations = 0;
    bool usable = false;
};

// One output contig expressed as a walk over oriented unitigs, so the GFA and
// the report can show which graph nodes each contig actually traverses.
struct ResolvedPath {
    std::vector<uint64_t> oriented;   // (unitig << 1) | orientation
    std::vector<int> gaps;            // gaps[i] = N-gap inserted before element i
};

struct ResolveStats {
    size_t readsMapped = 0;
    size_t pairsLinking = 0;
    size_t distinctLinks = 0;
    size_t pathsBuilt = 0;
    size_t unitigsJoined = 0;
    size_t scaffoldJoins = 0;
    size_t gapBases = 0;       // N of these joins as the scaffolds are to hold them; later steps can change them
    InsertModel insert;
    // fix 35: the single-copy depth every repeat decision is taken against, the repeat
    // threshold derived from it, and how it was estimated. `legacyMedian` is the unweighted
    // median over live nodes >= 2k (UnitigGraph::medianCoverage, which is what report.json
    // iterations[].median_coverage shows); `thetaPopulation` counts the nodes the chosen
    // estimator weighed. Filled by the constructor; not yet written to report.json.
    double theta = 0;
    double repeatThreshold = 0;
    double legacyMedian = 0;
    const char* thetaEstimator = "unweighted";
    size_t thetaPopulation = 0;
    // EVAL_PLAN_P2 R2 (TESSERACT_P2_LIBGUARD, default off): the library orientation and
    // insert-model guard, measured in buildSupport(). All zero when the flag is off.
    LibGuardStats libGuard;
};

// fix 3 (TESSERACT_FIX_GAP_FLANK): how one scaffold gap must look if it is still OPEN after
// gap filling. The resolver writes the release layout (`nWritten` Ns standing in for the
// first k-1 bases of the unitig after the gap), which is what the gap filler needs: its
// target k-mer then lies in full-depth sequence, and a gap it closes gets those bases back
// from the reads. A gap it leaves open gets them back from here: the N-run becomes `nOpen`
// (the estimated true gap; 1 for a verified overlap; kUnknownGapN for an unknown length)
// followed by `restore`. `left` / `right` are the flank bases around the N-run (in the
// orientation the resolver wrote it) that identify the gap after gap filling.
struct GapFlankRecord {
    std::string left, right;
    int nWritten = 0;
    int nOpen = 0;
    std::string restore;
    GapNote note;              // of the `nOpen` N, but for their place
};

// Applies the records to the scaffolds after gap filling: an N-run of exactly `nWritten`
// between `left` and `right` (either orientation) becomes `nOpen` Ns plus `restore`.
// A gap the filler closed, or one whose flanks changed, is left alone. Prints
// `[gapflank-restore]` on every call, zeros included. `notes`: what is known of every gap that is left, by sequence; Unrecorded where no record fits.
void restoreGapFlanks(std::vector<std::string>& seqs, const std::vector<GapFlankRecord>& records, std::vector<GapNotes>* notes = nullptr);

// The repeat that parts two contigs: the shortest way through the graph out of oriented unitig `from` and into `to` that has `least` to `most` letters
// between them. Of the unitigs on it that are entered from more than one side and left to more than one, and that are deep enough for two copies
// (depth over the mean of `from` and `to`, rounded), the longest. unitig -1: there is no such way, or no such unitig on it.
struct RepeatBetween { int unitig = -1; double copies = 0; };
RepeatBetween repeatBetween(const UnitigGraph& g, uint64_t from, uint64_t to, double least, double most);

// Prints every always-on resolver counter line ([resolver], [resolveflags], [enumtrunc],
// [revisit], [scafcycle], [gapest], [gapflank], [cov_contrib], [routeorder], [mirrorroute])
// with run=0 and
// zero counts. For runs in which the paired resolver is not constructed (single-end input,
// --no-resolve), so that each line appears on every run (OBJECTIVE amendment A2).
void printResolverCountersNotRun();

// Effective state of fix 3 (the 1.4 defect list): TESSERACT_FIX_GAP_FLANK, else its package alias
// TESSERACT_GAP_KEEP_FLANK, else the umbrella TESSERACT_FIXES. The resolver reads the same rule.
bool gapFlankFixEnabled();

// N9 (the 1.4 defect list; RELEASE_PLAN 1.4.0 step 2). fix 3 restores the k-1 bases after each
// open N-gap and writes the estimated gap length; fix 2 (TESSERACT_FIX_POLISH_SKIP_N) keeps the
// polisher from overwriting those N-runs. fix 3 with fix 2 off is a combination nobody measured
// (the polisher may turn an asserted-only join into contiguous sequence), so it is refused:
// prints one error line to `log` and returns 2; returns 0 for every other combination.
// main() calls it right after validateEnvironment().
int checkFixCoupling(std::FILE* log);

// v1.8 (R5, TESSERACT_DROPOUT_LOCAL): expectedSingleCopyDepths() of a resolver built quietly on
// `graph` as it is now, for stages that run before the resolver (the dropout bridge). Costs one
// pass over the graph (the GC fit); prints nothing. `gcModelApplied`, when given, receives
// whether the GC model set the values.
std::vector<double> expectedSingleCopyDepths(const UnitigGraph& graph, const SequenceStore& reads,
                                             bool* gcModelApplied = nullptr);

class PairedResolver {
public:
    // Markers the organism model says occur only on panel plasmids (1) or only on panel
    // chromosomes (2), keyed by canonical k-mer. Optional; when absent every decision
    // below behaves exactly as before.
    //
    // isRepeat() below is depth-only, and cannot tell a two-copy repeat from a plasmid at
    // two copies per cell -- the resolve.cpp comment on repeatThreshold says so, and puts
    // the cost at 4.8% of one assembly. Measured on 119 reference plasmids across 93
    // S. aureus isolates, the cost is concentrated exactly where that ambiguity bites:
    // below 1.6x chromosome depth TesserACT recovers 37% of plasmids whole against
    // SPAdes' 33%, and at or above 8x it recovers 7% against SPAdes' 60%. The model
    // carries the signal depth does not.
    void setExclusiveMarkers(const std::unordered_map<uint64_t, uint8_t>* m, uint32_t denom) {
        exclusiveMarkers_ = m;
        markerDenom_ = denom ? denom : 1;
    }
    // `quiet` (v1.8, R5): build theta and the repeat thresholds without printing the
    // [resolver], [gc-repeat] and [gc-fit] lines. For a caller that only wants
    // expectedSingleCopyDepths(); the runner reads the FIRST gc_bias of a log, which must stay
    // the one the real resolver prints.
    PairedResolver(const UnitigGraph& graph, const SequenceStore& reads, int threads,
                   int minLinkSupport, double tieRatio, double linkSupportPerX = 0.10,
                   int minScaffoldSupport = 0, bool quiet = false);

    // Anchors reads and accumulates the oriented link support table.
    void buildSupport();

    // Fragment-length distribution, learned from pairs landing on one unitig.
    const InsertModel& insertModel() const { return insert_; }

    // Walks paths through the graph, resolving branches with paired support.
    // Returns the resolved contig sequences and their mean coverages.
    void resolve(std::vector<std::string>& contigs, std::vector<double>& covs);

    // When enabled, contig ends with paired support but no path through the
    // graph are joined across a gap of Ns sized from the fragment model.
    void setScaffolding(bool on) { scaffolding_ = on; }

    // Supply the plausible-length window from an outside measurement rather than fitting
    // it here. buildSupport() still learns the mean and spread from anchored pairs -- both
    // are reported and remain useful -- but these BOUNDS override the fitted ones.
    //
    // The bounds are the part worth replacing. Fitted here they are mean +/- 4 sd against
    // an sd taken from a sample whose tails survive only a 1% trim, which on a typical
    // library in this cohort works out to about [0, 3.3x mean]: every candidate distance
    // falls inside, and the plausibility term in scoreCandidate stops discriminating at
    // all. Percentiles of a histogram built on the raw reads cannot degenerate that way,
    // and they are measured without reference to the graph they are used to improve.
    void setInsertBounds(int minPlausible, int maxPlausible) {
        forcedMin_ = minPlausible;
        forcedMax_ = maxPlausible;
        haveForcedBounds_ = maxPlausible > minPlausible;
    }

    // Pairs masked whole by DEEP_NORM before the graph was built (deep_norm.h): they cannot be
    // anchored, and the library guard must not count them against the library.
    // `mode` = TESSERACT_DEEP_VISIBLE. Unset, the guard divides by every input pair.
    void setThinnedPairs(size_t n, int mode) { thinnedPairs_ = n; deepVisible_ = mode; }

    // TESSERACT_ROUTE_SOLVER (route_knots.h): walks from one long single-copy unitig to another, each step an oriented
    // unitig, that are settled before resolve() starts. They are laid into its first chains and stay as they are.
    void setWalks(std::vector<std::vector<uint64_t>> walks) { walks_ = std::move(walks); }

    // TESSERACT_ARM_DENIED (arm_denied.h): 1 = only the log, 2 = act. The fragments are those as sequenced; `reading`: bytes that going through them takes.
    void setArmDenied(int mode, ownfrag::Fragments fragments, double reading) { armDenied_ = mode; armFragments_ = std::move(fragments); armReading_ = reading; }

    const ResolveStats& stats() const { return stats_; }

    // How each emitted contig walks the graph, in output order.
    const std::vector<ResolvedPath>& paths() const { return paths_; }

    // fix 3: one record per scaffold gap written by resolve() (empty unless
    // TESSERACT_FIX_GAP_FLANK is on). To be applied by restoreGapFlanks() after gap filling.
    const std::vector<GapFlankRecord>& gapFlankRecords() const { return gapFlank_; }

    // Fragment-length histogram observed from same-unitig pairs.
    const std::vector<uint64_t>& insertHistogram() const { return insertHistogram_; }

    // v1.8 (R5): per unitig, the single-copy depth the repeat test expects for it: the repeat
    // threshold over the repeat multiplier, i.e. theta, or theta x the GC model's expectation
    // where TESSERACT_GC_AWARE_REPEAT applies. Empty when theta is not positive.
    std::vector<double> expectedSingleCopyDepths() const;
    // Whether the GC model moved any threshold (the library was judged biased and the flag is on).
    bool gcModelApplied() const { return gcModelApplied_; }

private:
    const std::unordered_map<uint64_t, uint8_t>* exclusiveMarkers_ = nullptr;
    uint32_t markerDenom_ = 1;

    // Oriented unitig identity, packed as (unitig << 1 | orientation).
    static uint64_t orientedId(uint32_t u, int d) {
        return (static_cast<uint64_t>(u) << 1) | static_cast<uint64_t>(d & 1);
    }
    static uint32_t unitigOf(uint64_t oid) { return static_cast<uint32_t>(oid >> 1); }
    static int orientOf(uint64_t oid) { return static_cast<int>(oid & 1); }

    void buildIndex();
    Anchor anchorRead(size_t read) const;

    // Paired support for continuing from `from` along a candidate path whose
    // intermediate nodes add `interLen` bases. A pair only counts when the
    // fragment length it implies for *this* path is plausible, which is what
    // separates a real continuation from a coincidental link.
    double scoreCandidate(uint64_t from, uint64_t terminal, int interLen) const;

    const UnitigGraph& g_;
    const SequenceStore& reads_;
    std::vector<std::vector<uint64_t>> walks_;   // setWalks
    int armDenied_ = 0;                          // setArmDenied
    ownfrag::Fragments armFragments_;
    double armReading_ = 0;
    int threads_;
    int k_;
    // Anchoring uses a shorter k than the graph: at k=63 a single sequencing
    // error invalidates nearly every k-mer in a 150 bp read, so most reads --
    // including the ones spanning junctions -- would fail to anchor at all.
    int kMap_;

    // v1.8 F2 (TESSERACT_ANCHOR_NONCORE): per unitig, 1 when it is a topological core (both ends
    // branch, short). Filled by buildSupport() only when the rule is on; empty otherwise.
    std::vector<char> anchorCoreHint_;

    // Anchor k-mer -> (unitig, position, strand flag). A k-mer occurring in more than one place
    // cannot identify a location and is not found.
    UniqueWords index_;

    // orientedUnitig -> orientedUnitig -> the fragment span each supporting
    // pair implies, excluding whatever sequence lies between the two unitigs.
    using SpanList = std::vector<int32_t>;
    std::unordered_map<uint64_t, std::unordered_map<uint64_t, SpanList>> support_;

    // R2 (TESSERACT_LOOP_RIVAL, TESSERACT_CHAIN_RIVAL; src/rival_cert.h): per unitig, its
    // same-unitig forward/reverse fragments, sorted. buildSupport() sees these pairs and, in the
    // release, keeps only their length for the insert model. Filled only when one of the two
    // rules is on; empty otherwise.
    std::vector<std::vector<rival::SameFragment>> sameFrags_;
    std::vector<uint32_t> sameCount_;   // how many per unitig; filled only for the deep pass (TESSERACT_DEEP_PASS)

    InsertModel insert_;
public:
    // v1.8 SC (src/resolve_dm.cpp): what a join decision knows beyond its ledger row, when it knows it
    // (the entry-to-exit linkage of the weakest core the join crosses, TESSERACT_LINKAGE_VETO).
    struct JoinAuditExtra {
        double PP = std::numeric_limits<double>::quiet_NaN();
        double PA = std::numeric_limits<double>::quiet_NaN();
        double AP = std::numeric_limits<double>::quiet_NaN();
        double L = std::numeric_limits<double>::quiet_NaN();
    };
private:
    // TESSERACT_SCAFFOLD_ODDS (src/resolve_odds.cpp, src/join_odds.h): the joins between chain ends (port =
    // 2 * chain + end) that the release's scaffold rule left open and the calibrated odds accept.
    // `shared` (per unitig; TESSERACT_DEEP_PASS): copies of it lie in other contigs too. A chain that ends
    // in one is not joined there, and its depth is not taken for that of a single copy.
    struct OddsJoin { uint32_t a = 0, b = 0; int gap = 0; int links = 0; double odds = 0; int overlap = 0; };
    std::vector<OddsJoin> scaffoldOdds(const std::vector<std::vector<uint64_t>>& chains,
                                       const std::vector<uint32_t>& joinTo, const std::vector<char>& shared) const;
    // One join decision: the ledger row (with its obj_key) and, under TESSERACT_DM=audit, the matrix
    // verdict next to it. Replaces ledger::join(k_, ...) at every resolver site; reads only.
    void ledgerJoin(std::string_view kind, long long fromNode, int fromEnd, long long toNode, int toEnd,
                    double pairsFrom, double pairsTo, long long bestRival, double rivalPairs,
                    long long threadReads, std::string_view perSourceSplit, std::string_view decision,
                    std::string_view reason, const JoinAuditExtra* extra = nullptr) const;
    // v1.8 SC (src/resolve_dm.cpp): the REPEAT-class audit of one unitig. `repeat` is what isRepeat() said.
    void auditRepeat(uint32_t u, bool repeat) const;
    // option package: every read's anchor, kept by buildSupport() only when
    // TESSERACT_PAIR_ANCHORED_PREFIX is set (12 bytes per read); empty otherwise.
    std::vector<Anchor> readAnchors_;
    std::vector<ResolvedPath> paths_;
    std::vector<GapFlankRecord> gapFlank_;
    std::vector<uint64_t> insertHistogram_;
    // Default-off: conditional route lengths only; endpoint count scores stay intact.
    bool routeDistance_ = false;
    detail::RouteInsertDensity routeDensity_;
    ResolveStats stats_;
    double medianCoverage_ = 0;
    // Per unitig: the depth above which it counts as a collapsed repeat. kRepeatMultiplier x
    // theta for every unitig, unless TESSERACT_GC_AWARE_REPEAT fits a GC-dependent
    // single-copy depth (fitGcAwareRepeatThresholds) on a library with GC coverage bias.
    std::vector<double> repeatThr_;
    bool gcModelApplied_ = false;
    bool quiet_ = false;
    void fitGcAwareRepeatThresholds();
    double repeatThresholdOf(uint32_t u) const;
    int minLinkSupport_;
    double tieRatio_;
    double linkSupportPerX_;
    int minScaffoldSupport_ = 0;   // 0 = scale with observed depth
    bool scaffolding_ = false;
    int forcedMin_ = 0, forcedMax_ = 0;
    bool haveForcedBounds_ = false;
    // R2 (p2_libguard.h): set by buildSupport() when the guard fires; the pair support table
    // is then empty, scaffolding is off and no fragment counts as already paired.
    size_t thinnedPairs_ = 0;    // setThinnedPairs
    int deepVisible_ = 0;
    bool libGuardFired_ = false;
    bool ownLoop_ = false;       // TESSERACT_OWN_LOOP, set by buildSupport(): a unitig that is followed by its own next copy counts as such
    mutable std::mutex ownLoopLock_;
    mutable std::set<uint32_t> ownLoopHeard_;   // for the log: each once
    // (unitig, letters between its copies): are the molecules that lead there strays? Set by resolve() while it runs, empty before it knows.
    std::function<bool(uint32_t, int)> ownLoopStray_;
};

}  // namespace ts
