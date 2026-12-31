#include "resolve.h"
#include "program.h"
#include "util.h"
#include "worker_pool.h"
#include "deep_norm.h"
#include "flow_cert.h"
#include "defaults.h"
#include "emit_fixflags.h"
#include "envflags.h"
#include "graph_coverage.h"
#include "dm_audit.h"
#include "ledger.h"
#include "resolve_evidence.h"
#include "read_thread_evidence.h"
#include "linkage.h"
#include "resolve_core.h"
#include "tandem_cert.h"
#include "repeat_joint.h"
#include "route_knots.h"
#include "v18_flags.h"

#include "organism.h"   // forEachMarkerKmer, for the plasmid vouch below
#include "rule_count.h"
#include "steady_sort.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <set>
#include <mutex>
#include <numeric>
#include <cstdlib>
#include <thread>
#include <tuple>

namespace ts {

namespace {

// ---- 1.4-dev resolver fixes ----------------------------------------------------------
// Every output-changing fix below is read per resolve() call, never cached in a
// function-local static, so a driver that runs several configurations in one process sees
// each one. Resolution: TESSERACT_FIX_<NAME>=1 on, =0 off; unset follows the umbrella
// TESSERACT_FIXES (=1 on, =0 off), which is ON when unset since 1.4.0 (src/defaults.h).
// TESSERACT_FIXES=0 with no TESSERACT_FIX_* set is release 1.3.0 behaviour.
// Any other value is an error (exit status 2), never a silent default: a flag that is set
// but mis-typed must not look like an arm that ran.
// 1.4-dev: the values are read through the envflags table (fix 16), whose Binary kind is
// exactly this contract. An earlier option package's TESSERACT_GAP_KEEP_FLANK (now
// an alias) fixed the same k-1 deletion as fix 3 with a render-whole design; 1.4-dev keeps ONE
// implementation, fix 3's record-and-restore, and the package flag is its alias. Precedence:
// the fix's own variable, then the package alias, then the umbrella.
bool fixEnabled(const char* name) {
    if (env::isSet(name)) return env::on(name, false);
    if (std::strcmp(name, "TESSERACT_FIX_GAP_FLANK") == 0 && env::isSet("TESSERACT_GAP_KEEP_FLANK"))
        return env::on("TESSERACT_GAP_KEEP_FLANK", false);
    return defaults::fixesUmbrella();
}

// The resolver's repeat test: a unitig deeper than this multiple of the single-copy depth
// (theta) is treated as a collapsed repeat. One constant, so the value reported in the
// [resolver] line cannot drift from the value used.
constexpr double kRepeatMultiplier = 1.6;

// fix 3: the shortest exact suffix/prefix overlap between the two flanks of a scaffold gap
// that is taken as a real overlap and dropped once. A chance match of l bases has
// probability ~(3/4)4^-l; measured on 59 reference-placed K2 gaps (its own test case,
// gapflank_rows.tsv), true overlaps had L = 1..108 (18/20 at L >= 4) and every chance
// match at D >= 0 had L <= 3 (one L=45 row is a misplaced join).
constexpr size_t kMinFlankOverlap = 4;
// fix 20: a join whose flanks the estimate says overlap, but which share no verified
// overlap, has no measurable length. It is written as kUnknownGapN Ns (gap_note.h).
// fix 3: bases of flank context on each side of an N-run that identify a gap record when
// restoreGapFlanks() runs after gap filling (both flanks are at least k+1 >= 32 bases).
constexpr size_t kGapFlankContext = 32;

// The always-printed resolver counter lines (OBJECTIVE amendment A2: every flag prints
// its counter on every run, zeros included). One struct and one printer, so a run in
// which the resolver never runs prints exactly the same lines with run=0. Decision
// counts from bestContinuation() are EVALUATIONS: every chain end is re-evaluated each
// round (up to 24), so a side refused in three rounds counts three times.
struct ResolverCounters {
    int run = 0;
    // [resolveflags] -- release flags in force (the values actually used) and outcomes (fix 14).
    int requireSupportSingle = 0, excludeSharedRepeat = 0, sharedAudit = 0, noUnspannedFallback = 0;
    size_t minFallbackDest = 0;
    double linkBar = 0, tieRatio = 0;
    long long evals = 0, ok = 0, noCand = 0, noPick = 0, tie = 0, midChain = 0, byCoverage = 0;
    long long matched = 0, shortDest = 0, unspanned = 0, loneRepeat = 0;
    long long sharedExcludedAll = 0, esrsChanged = 0;
    // [enumtrunc] (fix 21)
    int truncGuard = 0;
    long long trSides = 0, trBudget = 0, trMaxNodes = 0, trCap = 0, trLone = 0, trLoneBelowBar = 0, trRefused = 0;
    // [revisit] (fix 7)
    int revisitGuard = 0;
    long long rvPrunedSides = 0, rvPicked = 0, rvRefused = 0;
    // [scafcycle] (fix 13)
    int cycleBreak = 0;
    size_t scCycles = 0, scChains = 0, scJoins = 0, scDropped = 0, scBases = 0, scBroken = 0;
    // [gapest] (fix 20)
    int gapEstimate = 0;
    size_t geJoins = 0, geEstimated = 0, geChanged = 0, geFloor1 = 0, geOverlapEst = 0, geSkippedNoMean = 0;
    int geMedianShift = 0;
    // [gapflank] (fix 3)
    int gapFlank = 0;
    size_t gfGaps = 0, gfKept = 0, gfOverlapGaps = 0, gfOverlapBases = 0, gfOverlapRejected = 0;
    size_t gfFloor1 = 0, gfUnknown = 0;
    // [cov_contrib] (fix 24)
    int covContrib = 0;
    size_t cvPaths = 0, cvOff10 = 0;
    // [routeorder] (fix 31)
    int routeOrder = 0;
    long long roDecisions = 0, roSorted = 0;
    // [mirrorroute] (R6, housekeeping)
    int mirrorRoute = 0;
    long long mrDisagree = 0, mrChoseBack = 0;
};

void printResolverCounters(const ResolverCounters& c) {
    std::fprintf(stderr,
        "[resolveflags] run=%d requireSupportSingle=%d minFallbackDest=%zu excludeSharedRepeat=%d "
        "sharedAudit=%d noUnspannedFallback=%d linkBar=%.3f tieRatio=%.3f evals=%lld ok=%lld noCand=%lld "
        "noPick=%lld tie=%lld midChain=%lld byCoverage=%lld matched=%lld shortDest=%lld unspanned=%lld "
        "loneRepeat=%lld sharedExcludedAll=%lld esrsChanged=%lld\n",
        c.run, c.requireSupportSingle, c.minFallbackDest, c.excludeSharedRepeat, c.sharedAudit,
        c.noUnspannedFallback, c.linkBar, c.tieRatio, c.evals, c.ok, c.noCand, c.noPick, c.tie, c.midChain,
        c.byCoverage, c.matched, c.shortDest, c.unspanned, c.loneRepeat, c.sharedExcludedAll, c.esrsChanged);
    std::fprintf(stderr,
        "[enumtrunc] run=%d guard=%d sides=%lld budget=%lld maxNodes=%lld cap64=%lld lone=%lld "
        "loneBelowBar=%lld refused=%lld\n",
        c.run, c.truncGuard, c.trSides, c.trBudget, c.trMaxNodes, c.trCap, c.trLone, c.trLoneBelowBar,
        c.trRefused);
    std::fprintf(stderr, "[revisit] run=%d guard=%d prunedSides=%lld pickedSkipped=%lld refused=%lld\n",
        c.run, c.revisitGuard, c.rvPrunedSides, c.rvPicked, c.rvRefused);
    std::fprintf(stderr,
        "[scafcycle] run=%d enabled=%d cycles=%zu chains=%zu joinsInCycles=%zu joinsDropped=%zu "
        "cycleBases=%zu broken=%zu\n",
        c.run, c.cycleBreak, c.scCycles, c.scChains, c.scJoins, c.scDropped, c.scBases, c.scBroken);
    std::fprintf(stderr,
        "[gapest] run=%d enabled=%d joins=%zu estimated=%zu changed=%zu floor1=%zu overlapEst=%zu "
        "skippedNoMean=%zu medianShift=%d\n",
        c.run, c.gapEstimate, c.geJoins, c.geEstimated, c.geChanged, c.geFloor1, c.geOverlapEst,
        c.geSkippedNoMean, c.geMedianShift);
    std::fprintf(stderr,
        "[gapflank] run=%d enabled=%d gaps=%zu restorableBases=%zu overlapGaps=%zu overlapBases=%zu "
        "pLineOverspell=%zu overlapRejected=%zu floor1=%zu unknownLen=%zu\n",
        c.run, c.gapFlank, c.gfGaps, c.gfKept, c.gfOverlapGaps, c.gfOverlapBases, c.gfOverlapBases,
        c.gfOverlapRejected, c.gfFloor1, c.gfUnknown);
    std::fprintf(stderr, "[cov_contrib] run=%d enabled=%d paths=%zu full_vs_contributed_off10=%zu\n",
        c.run, c.covContrib, c.cvPaths, c.cvOff10);
    std::fprintf(stderr, "[routeorder] run=%d enabled=%d decisions=%lld sorted=%lld\n",
        c.run, c.routeOrder, c.roDecisions, c.roSorted);
    std::fprintf(stderr, "[mirrorroute] run=%d enabled=%d disagreements=%lld choseBack=%lld\n",
        c.run, c.mirrorRoute, c.mrDisagree, c.mrChoseBack);
}

// The distance enumeration may search when it is only establishing which
// continuations exist. Repeats in an enterobacterial genome run to a few
// kilobases (IS elements ~0.8-2.5 kb, rRNA operons ~5 kb); this covers them
// without letting the search wander across the chromosome.
constexpr double kTopologyReach = 6000.0;

// Coverage-continuity fallback, used only where the paired reads gave nothing.
// A candidate counts as on-depth within kDepthMatch of the chain's own depth,
// and the decision is only taken when every rival is at least kDepthSeparation
// away -- a 2x repeat sits at 1.0, so the bar clears real alternatives while
// refusing anything that merely looks different.
constexpr double kDepthMatch = 0.25;
constexpr double kDepthSeparation = 0.60;
constexpr double kDepthWindow = 20000.0;   // how much of the chain end to average

// Repeat resolution by paired matching: only for repeats short enough that no
// pair can span them (which is why they are unresolved), and the intended
// assignment must beat the crossed one by this factor.
// A vouched group must total at least this much sequence. At a sampling of one k-mer in
// 512 this is about three sampled k-mers, which is the least that can carry two marker
// hits; it is also the length below which replicon.cpp declines to classify a contig.
constexpr size_t kMinVouchLen = 1500;
// How many plasmid-exclusive markers a group must carry before its depth is excused.
constexpr uint32_t kMinPlasmidVouch = 2;

constexpr size_t kMaxMatchedRepeat = 3000;
constexpr double kMatchDominance = 3.0;

// v1.8 F2/F5: the longest unitig that counts as a core by topology alone (both ends branch) before
// the insert model is known. A longer one is its own anchor.
constexpr size_t kAnchorCoreMaxLen = 1000;

constexpr int kMaxProbes = 12;        // k-mer lookups per read before deciding
constexpr int kMinVotes = 2;
constexpr int kAnchorK = 31;

// A place of UniqueWords. The strand flag records whether the unitig's forward k-mer is the canonical one, so a read hit
// can be resolved to an orientation.
inline uint32_t idxUnitig(uint64_t v) { return static_cast<uint32_t>(v >> 33); }
inline uint32_t idxPos(uint64_t v) { return static_cast<uint32_t>((v >> 1) & 0xFFFFFFFFULL); }
inline int idxStrand(uint64_t v) { return static_cast<int>(v & 1); }

// option package (default OFF). TESSERACT_PAIR_ANCHORED_PREFIX=<m>|bar: a terminal walk is kept only as far
// as >= m read pairs vouch for it (-1 = the resolver's own linkBar). 1.4-dev: read per call
// through the envflags table (an integer in [0, INT_MAX] or "bar"; anything else exits 2).
long pairAnchoredPrefixSetting() {
    const char* e = env::text("TESSERACT_PAIR_ANCHORED_PREFIX");
    if (!e) return 0L;
    if (std::string(e) == "bar") return -1L;
    return std::strtol(e, nullptr, 10);
}

}  // namespace

bool gapFlankFixEnabled() { return fixEnabled("TESSERACT_FIX_GAP_FLANK"); }

int checkFixCoupling(std::FILE* log) {
    if (gapFlankFixEnabled() && !emitfix::enabled(emitfix::kPolishSkipN)) {
        std::fprintf(log, "error: TESSERACT_FIX_GAP_FLANK needs TESSERACT_FIX_POLISH_SKIP_N "
                          "(they are one repair in two parts)\n");
        return 2;
    }
    return 0;
}

PairedResolver::PairedResolver(const UnitigGraph& graph, const SequenceStore& reads, int threads,
                               int minLinkSupport, double tieRatio, double linkSupportPerX,
                               int minScaffoldSupport, bool quiet)
    : g_(graph), reads_(reads), threads_(threads > 0 ? threads : 1), k_(graph.k()),
      kMap_(std::min(kAnchorK, graph.k())),
      quiet_(quiet),
      minLinkSupport_(minLinkSupport), tieRatio_(tieRatio),
      linkSupportPerX_(linkSupportPerX >= 0 ? linkSupportPerX : 0.10),
      minScaffoldSupport_(minScaffoldSupport) {
    medianCoverage_ = graph.medianCoverage();
    const double legacyMedian = medianCoverage_;
    const char* estimator = "unweighted";
    const bool useEligibleCoverage = env::on("TESSERACT_WEIGHTED_ELIGIBLE_COVERAGE", false);
    // Explicit precedence: eligible-only calibration wins if both experiments
    // are enabled. They are alternative estimators, never cumulative weights.
    // Length-weighted by default since 1.3.0. The unweighted node median lets a cloud of
    // short carry-floor fragments set the single-copy baseline: on one S. enterica genome
    // 327/980 eligible unitigs sit at ~4x and carry 2% of the length, the median reads 5.73x
    // for a genome sequenced at 35x, every unitig above 9.2x becomes a "repeat" and the
    // resolver joins almost nothing. 146 isolates: NGA50 tie -> WIN, genome-fraction losses
    // 21 -> 15. TESSERACT_WEIGHTED_RESOLVER_COVERAGE=0 restores the unweighted median.
    const bool useWeightedCoverage = env::on("TESSERACT_WEIGHTED_RESOLVER_COVERAGE", true);
    if (useEligibleCoverage || useWeightedCoverage) {
        const double calibrated = useEligibleCoverage
            ? graphEligibleLengthWeightedMedianCoverage(graph)
            : graphLengthWeightedMedianCoverage(graph);
        if (calibrated > 0.0) medianCoverage_ = calibrated;
        estimator = calibrated > 0.0 ? (useEligibleCoverage ? "eligible_weighted" : "weighted")
                                     : "unweighted_fallback";
    }

    // fix 35: theta (the single-copy depth every repeat decision is taken against) and the
    // repeat threshold were never reported; report.json's median_coverage is the legacy
    // unweighted node median, which on 17/248 K2 isolates is >25% away from theta.
    // Output-neutral: stats and one stderr line, printed on every construction.
    // Population = the nodes the chosen estimator actually weighed.
    const std::string est(estimator);
    const bool massWeighted = est == "weighted" || est == "eligible_weighted";
    const size_t minLen = static_cast<size_t>(std::max(graph.k(), 0)) * (est == "weighted" ? 1 : 2);
    size_t population = 0;
    for (const Unitig& u : graph.nodes) {
        if (u.deleted || u.seq.size() < minLen) continue;
        if (massWeighted && (!std::isfinite(u.coverage) || u.coverage <= 0.0)) continue;
        ++population;
    }
    stats_.theta = medianCoverage_;
    stats_.repeatThreshold = medianCoverage_ * kRepeatMultiplier;
    stats_.legacyMedian = legacyMedian;
    stats_.thetaEstimator = estimator;
    stats_.thetaPopulation = population;
    if (!quiet_) std::fprintf(stderr,
        "[resolver] run=1 theta=%.4f repeatThreshold=%.4f estimator=%s legacyMedian=%.4f population=%zu\n",
        stats_.theta, stats_.repeatThreshold, estimator, legacyMedian, population);
    fitGcAwareRepeatThresholds();
}

double PairedResolver::repeatThresholdOf(uint32_t u) const {
    return u < repeatThr_.size() ? repeatThr_[u] : medianCoverage_ * kRepeatMultiplier;
}

std::vector<double> PairedResolver::expectedSingleCopyDepths() const {
    std::vector<double> single;
    if (!(medianCoverage_ > 0)) return single;
    single.resize(g_.nodes.size());
    for (uint32_t u = 0; u < single.size(); ++u) single[u] = repeatThresholdOf(u) / kRepeatMultiplier;
    return single;
}

std::vector<double> expectedSingleCopyDepths(const UnitigGraph& graph, const SequenceStore& reads,
                                             bool* gcModelApplied) {
    const PairedResolver quiet(graph, reads, 1, 2, 2.0, 0.10, 0, /*quiet=*/true);
    if (gcModelApplied) *gcModelApplied = quiet.gcModelApplied();
    return quiet.expectedSingleCopyDepths();
}

// GC-aware repeat test (gc-aware-repeat; TESSERACT_GC_AWARE_REPEAT, default off).
//
// The repeat test compares a unitig's depth with ONE single-copy depth, theta. That assumes
// depth does not depend on sequence composition. On a library with GC coverage bias it does:
// on the NextSeq 2x300 STEC isolates E. coli libraries 1/2 read depth rises ~10x from 34% to 62% GC,
// so 91-98% of the sequence above 54% GC sits over 1.6 x theta, is called a collapsed
// repeat, cannot seed, end or be traversed, and walls off both neighbours.
//
// Model. Depth is theta x f(GC of the sequenced fragment) x copy number. A unitig's depth is
// the MEAN over its length, and f is strongly convex (x10 over 28 GC points), so it must not be
// compared with f(mean GC): a 60 kb unique unitig at 50% GC whose windows include 21% at
// >= 56% GC has a mean depth of 1.8 x theta, and f(50%) would call it a repeat (Jensen). The
// expected single-copy depth of unitig u is therefore theta x E(u), E(u) the mean of f over
// u's kGcWindow-base windows (about one fragment). A unitig shorter than one window is one
// window, widened by up to kGcContext bases of each neighbour.
//
// Fit. f starts flat at 1 and is refined kFitRounds times: every unitig's residual
// r = (depth / theta) / E(u) is credited to the GC bins of its windows, weighted by window
// length, and each bin's f is multiplied by the weighted median residual of its bin (pooled
// with up to +-kMaxPool neighbours until it holds kMinBinMass bases; bins with no estimate
// take the nearest). Medians keep the minority of true repeats from pulling f up.
//
// Measured on the k=127 graph of E. coli library 1 against chromosome copy number in the closed
// relative (>= 99% identity, >= 300 bp unitigs): single-copy unitigs called repeat
// 101 / 648 kb (release) -> 49 / 296 kb; multi-copy unitigs called unique 74 / 38 kb -> 61 /
// 31 kb. (Fitting f on whole-unitig GC instead gave 60 / 569 kb and 72 / 37 kb.)
//
// Nothing changes on an unbiased library: when the fitted f varies by less than kMinSpread
// across the bins that hold real mass, every threshold stays kRepeatMultiplier x theta.
void PairedResolver::fitGcAwareRepeatThresholds() {
    const size_t n = g_.nodes.size();
    const double flat = medianCoverage_ * kRepeatMultiplier;
    repeatThr_.assign(n, flat);
    // The fit runs on every run (milliseconds) so that its gc_bias score is in every log: the
    // tesseract runner's postflight reads it to decide whether the library needs the GC-robust
    // profile. The thresholds are applied only when the flag is on.
    const bool enabled = env::on("TESSERACT_GC_AWARE_REPEAT", false);
    if (!(medianCoverage_ > 0)) {
        if (!quiet_) std::fprintf(stderr, "[gc-repeat] enabled=%d applied=0 reason=no_theta\n", enabled ? 1 : 0);
        return;
    }
    constexpr size_t kGcWindow = 400;      // about one sequenced fragment
    constexpr size_t kGcContext = 200;     // bases taken from each neighbour of a short unitig
    constexpr int kBins = 101;             // 0..100 % GC, 1 % wide
    constexpr double kMinBinMass = 20000;  // bases a bin needs for its own estimate
    constexpr int kMaxPool = 4;            // pool up to +-4 bins to reach that mass
    constexpr int kFitRounds = 8;
    constexpr double kMinFactor = 0.3, kMaxFactor = 12.0;
    constexpr double kMinSpread = 1.3;     // max/min fitted factor below this: no bias, no change

    auto countGc = [](const std::string& s, size_t from, size_t len, size_t& gc, size_t& acgt) {
        const size_t end = std::min(s.size(), from + len);
        for (size_t i = from; i < end; ++i) {
            const char c = s[i];
            if (c == 'G' || c == 'C' || c == 'g' || c == 'c') { ++gc; ++acgt; }
            else if (c == 'A' || c == 'T' || c == 'a' || c == 't') ++acgt;
        }
    };
    auto binOf = [](size_t gc, size_t acgt) {
        return static_cast<int>(std::lround(100.0 * static_cast<double>(gc) / static_cast<double>(acgt)));
    };

    // Windows of every live unitig: (GC bin, bases), flattened with per-unitig offsets.
    struct Win { int bin; double bases; };
    std::vector<Win> wins;
    std::vector<size_t> wBegin(n + 1, 0);
    for (uint32_t u = 0; u < n; ++u) {
        wBegin[u] = wins.size();
        const Unitig& U = g_.nodes[u];
        if (U.deleted || U.seq.empty() || !std::isfinite(U.coverage) || U.coverage <= 0) continue;
        const size_t len = U.seq.size();
        if (len < kGcWindow) {
            size_t gc = 0, acgt = 0;
            countGc(U.seq, 0, len, gc, acgt);
            for (int e = 0; e < 2; ++e) {
                for (const Link& l : U.ends[e]) {
                    if (l.to >= n || g_.nodes[l.to].deleted) continue;
                    const std::string& V = g_.nodes[l.to].seq;
                    const size_t take = std::min(kGcContext, V.size());
                    // toEnd 0: we enter V at its 5' start; toEnd 1: at its 3' end.
                    countGc(V, l.toEnd == 0 ? 0 : V.size() - take, take, gc, acgt);
                }
            }
            if (acgt) wins.push_back({binOf(gc, acgt), static_cast<double>(len)});
        } else {
            const size_t nw = len / kGcWindow;
            for (size_t i = 0; i < nw; ++i) {
                const size_t a = i * len / nw, b = (i + 1) * len / nw;
                size_t gc = 0, acgt = 0;
                countGc(U.seq, a, b - a, gc, acgt);
                if (acgt) wins.push_back({binOf(gc, acgt), static_cast<double>(b - a)});
            }
        }
    }
    wBegin[n] = wins.size();

    auto wmedian = [](std::vector<std::pair<double, double>>& v) {
        ::steady::sort(v.begin(), v.end());
        double tot = 0;
        for (const auto& x : v) tot += x.second;
        double acc = 0;
        for (const auto& x : v) {
            acc += x.second;
            if (acc >= tot / 2) return x.first;
        }
        return 0.0;
    };
    std::vector<double> f(kBins, 1.0);
    auto expected = [&](uint32_t u) {
        double num = 0, den = 0;
        for (size_t i = wBegin[u]; i < wBegin[u + 1]; ++i) { num += f[wins[i].bin] * wins[i].bases; den += wins[i].bases; }
        return den > 0 ? num / den : 0.0;
    };
    std::vector<double> mass(kBins, 0.0);
    for (const Win& w : wins) mass[w.bin] += w.bases;
    std::vector<char> ownMass(kBins, 0);
    for (int b = 0; b < kBins; ++b) ownMass[b] = mass[b] >= kMinBinMass;

    // R1 (TESSERACT_GC_FIT_CONVERGE, v1.8, default off). The release fit below is eight
    // undamped multiplicative rounds, and it is not a fixed point: on an unbiased library the
    // per-bin medians feed back on each other and the curve keeps spreading (K. pneumoniae
    // K. pneumoniae library 1, gc_bias 0.78: spread 1.14 -> 2.53 over the eight rounds, 7.9 after sixty), so
    // the spread gate below calls the library biased and moves its repeat calls. With the flag:
    //   - each round moves log f by kFitDamping x log(median residual), then smooths log f over
    //     the neighbouring GC bins (detail::smoothGcCurve); without the smoothing the iteration
    //     has no fixed point on the unbiased panel libraries (measured, rule R1);
    //   - it stops when no bin holding real mass moved by more than kFitTolerance (in log f),
    //     or after kFitMaxRounds;
    //   - "biased" is decided from gc_bias (single-copy depth at the genome's p95 GC over that
    //     at its median GC) >= kGcBiasBar, the same bar the runner's --gc-robust auto uses,
    //     not from the spread; below the bar every threshold stays kRepeatMultiplier x theta.
    const bool fitConverge = v18::resolverRules().gcFitConverge;
    constexpr double kFitDamping = 0.5;
    constexpr double kFitTolerance = 0.002;
    constexpr int kFitMaxRounds = 200;
    constexpr double kGcBiasBar = 1.8;
    std::vector<double> spreadByRound;
    bool fitConverged = false;
    auto ownSpread = [&]() {
        double a = 1e300, z = 0;
        for (int b = 0; b < kBins; ++b) {
            if (!ownMass[b]) continue;
            a = std::min(a, f[b]);
            z = std::max(z, f[b]);
        }
        return z > 0 ? z / a : 1.0;
    };

    const int fitRounds = fitConverge ? kFitMaxRounds : kFitRounds;
    for (int round = 0; round < fitRounds; ++round) {
        std::vector<std::vector<std::pair<double, double>>> resid(kBins);
        for (uint32_t u = 0; u < n; ++u) {
            if (wBegin[u] == wBegin[u + 1]) continue;
            const double e = expected(u);
            if (!(e > 0)) continue;
            const double r = (g_.nodes[u].coverage / medianCoverage_) / e;
            for (size_t i = wBegin[u]; i < wBegin[u + 1]; ++i) resid[wins[i].bin].push_back({r, wins[i].bases});
        }
        std::vector<double> upd(kBins, 0.0);
        for (int b = 0; b < kBins; ++b) {
            double m = mass[b];
            int w = 0;
            while (m < kMinBinMass && w < kMaxPool) {
                ++w;
                if (b - w >= 0) m += mass[b - w];
                if (b + w < kBins) m += mass[b + w];
            }
            if (m < kMinBinMass) continue;
            std::vector<std::pair<double, double>> pool;
            for (int j = std::max(0, b - w); j <= std::min(kBins - 1, b + w); ++j)
                pool.insert(pool.end(), resid[j].begin(), resid[j].end());
            if (!pool.empty()) upd[b] = wmedian(pool);
        }
        // Bins without an estimate take the nearest bin that has one (flat extrapolation).
        for (int b = 0; b < kBins; ++b) {
            if (upd[b] > 0) continue;
            for (int d = 1; d < kBins; ++d) {
                if (b - d >= 0 && upd[b - d] > 0) { upd[b] = upd[b - d]; break; }
                if (b + d < kBins && upd[b + d] > 0) { upd[b] = upd[b + d]; break; }
            }
            if (!(upd[b] > 0)) upd[b] = 1.0;
        }
        if (!fitConverge) {
            for (int b = 0; b < kBins; ++b) f[b] = std::min(kMaxFactor, std::max(kMinFactor, f[b] * upd[b]));
            continue;
        }
        std::vector<double> logF(kBins);
        for (int b = 0; b < kBins; ++b) logF[b] = std::log(f[b]) + kFitDamping * std::log(upd[b]);
        detail::smoothGcCurve(logF, mass, kMinBinMass);
        double moved = 0;
        for (int b = 0; b < kBins; ++b) {
            const double next = std::min(kMaxFactor, std::max(kMinFactor, std::exp(logF[b])));
            if (ownMass[b]) moved = std::max(moved, std::fabs(std::log(next / f[b])));
            f[b] = next;
        }
        spreadByRound.push_back(ownSpread());
        if (moved < kFitTolerance) { fitConverged = true; break; }
    }

    double lo = 1e300, hi = 0;
    for (int b = 0; b < kBins; ++b) {
        if (!ownMass[b]) continue;
        lo = std::min(lo, f[b]);
        hi = std::max(hi, f[b]);
    }
    const double spread = hi > 0 ? hi / lo : 1.0;
    // gc_bias: single-copy depth at the genome's 95th-percentile window GC over that at its
    // median window GC. Anchored to the genome's own composition, so a 33% GC genome is judged
    // on its own GC-rich tail. Measured on default runs: 5.22 and 4.87 on the GC-biased
    // E. coli libraries 1 / 2 (NextSeq 2x300); 1.05 and 1.37 on two unbiased Salmonella libraries.
    // On the forced-on graph, four more unbiased libraries scored 0.78-1.22.
    double gcBias = 1.0;
    int p50 = -1, p95 = -1;
    {
        double tot = 0, acc = 0;
        for (int b = 0; b < kBins; ++b) tot += mass[b];
        for (int b = 0; b < kBins && tot > 0; ++b) {
            acc += mass[b];
            if (p50 < 0 && acc >= 0.50 * tot) p50 = b;
            if (p95 < 0 && acc >= 0.95 * tot) p95 = b;
        }
        if (p50 >= 0 && p95 >= 0 && f[p50] > 0) gcBias = f[p95] / f[p50];
    }
    const bool biased = fitConverge ? (hi > 0 && gcBias >= kGcBiasBar) : (hi > 0 && spread >= kMinSpread);
    const bool apply = enabled && biased;
    size_t freed = 0, freedBp = 0, added = 0, addedBp = 0;
    if (biased) {
        for (uint32_t u = 0; u < n; ++u) {
            if (wBegin[u] == wBegin[u + 1]) continue;
            const double e = expected(u);
            if (!(e > 0)) continue;
            const double thr = flat * e;
            const double cov = g_.nodes[u].coverage;
            const bool wasRepeat = cov > flat, isRep = cov > thr;
            if (wasRepeat && !isRep) { ++freed; freedBp += g_.nodes[u].seq.size(); }
            if (!wasRepeat && isRep) { ++added; addedBp += g_.nodes[u].seq.size(); }
            if (apply) repeatThr_[u] = thr;   // flag off: counted ("would"), not applied
        }
    }
    gcModelApplied_ = apply;
    if (quiet_) return;
    std::string curve;
    for (int b = 30; b <= 70; b += 2) {
        char buf[32];
        std::snprintf(buf, sizeof buf, "%s%d:%.2f", curve.empty() ? "" : ",", b, f[b]);
        curve += buf;
    }
    util::sayAndKeep(
        "[gc-repeat] enabled=%d model=windowed applied=%d gc_bias=%.2f gc_p50=%d gc_p95=%d spread=%.2f "
        "windows=%zu freed=%zu freed_bp=%zu added=%zu added_bp=%zu curve=%s\n", enabled ? 1 : 0,
        apply ? 1 : 0, gcBias, p50, p95, spread, wins.size(), freed, freedBp, added, addedBp,
        curve.c_str());
    if (fitConverge) {
        // One line per construction, only with the flag: the spread after every round, so a
        // fit that does not settle is visible. (No "gc_bias" key here: the runner's postflight
        // reads the first one in the log, which is the [gc-repeat] line above.)
        std::string trace;
        for (size_t i = 0; i < spreadByRound.size(); ++i) {
            char buf[32];
            std::snprintf(buf, sizeof buf, "%s%zu:%.2f", i ? "," : "", i + 1, spreadByRound[i]);
            trace += buf;
        }
        std::fprintf(stderr,
            "[gc-fit] converge=1 rounds=%zu converged=%d tolerance=%.4f damping=%.2f bias_bar=%.2f "
            "biased=%d spread_by_round=%s\n", spreadByRound.size(), fitConverged ? 1 : 0, kFitTolerance,
            kFitDamping, kGcBiasBar, biased ? 1 : 0, trace.c_str());
    }
}

void PairedResolver::buildIndex() { index_ = UniqueWords(g_, kMap_, threads_); }

Anchor PairedResolver::anchorRead(size_t read) const {
    Anchor best;
    const int len = static_cast<int>(reads_.length(read));
    if (len < kMap_) return best;

    const int span = len - kMap_;
    const int probes = std::min(kMaxProbes, span + 1);

    struct Vote { uint32_t unitig; int32_t pos; uint8_t orient; int count; };
    Vote votes[kMaxProbes];
    int distinct = 0;

    // Probes are spread across the read because a sequencing error invalidates
    // every k-mer overlapping it; one error must not veto the whole anchor.
    for (int t = 0; t < probes; ++t) {
        const int rp = probes == 1 ? 0 : span * t / (probes - 1);
        uint64_t fwd = 0, rcv = 0;
        bool ok = true;
        for (int j = 0; j < kMap_; ++j) {
            int c = reads_.baseAt(read, static_cast<uint32_t>(rp + j));
            if (c < 0) { ok = false; break; }
            fwd = (fwd << 2) | static_cast<uint64_t>(c);
            rcv |= static_cast<uint64_t>(3 - c) << (2 * j);
        }
        if (!ok) continue;

        const uint64_t canon = std::min(fwd, rcv);
        const uint64_t place = index_.find(canon);
        if (place == UniqueWords::kNone) continue;   // nowhere, or at several places: cannot locate a read

        const uint32_t u = idxUnitig(place);
        const int up = static_cast<int>(idxPos(place));
        const int sflag = idxStrand(place);
        const int rflag = (fwd == canon) ? 0 : 1;
        const int orient = rflag ^ sflag;

        // A read spanning a junction legitimately hangs off the unitig, so the
        // position is deliberately allowed to fall outside [0, unitigLen).
        const int32_t startPos = (orient == 0)
                                     ? static_cast<int32_t>(up - rp)
                                     : static_cast<int32_t>(up - (len - rp - kMap_));

        int found = -1;
        for (int q = 0; q < distinct; ++q) {
            if (votes[q].unitig == u && votes[q].pos == startPos &&
                votes[q].orient == static_cast<uint8_t>(orient)) { found = q; break; }
        }
        if (found >= 0) ++votes[found].count;
        else if (distinct < kMaxProbes) {
            votes[distinct++] = {u, startPos, static_cast<uint8_t>(orient), 1};
        }
    }

    int bestIdx = -1, bestVotes = 0;
    for (int q = 0; q < distinct; ++q) {
        if (votes[q].count > bestVotes) { bestVotes = votes[q].count; bestIdx = q; }
    }
    if (bestIdx < 0 || bestVotes < kMinVotes) return best;
    // F2 (TESSERACT_ANCHOR_NONCORE): a read whose probes hit a core and a non-core unitig is
    // anchored on the non-core one (the more specific anchor), when that placement has the
    // votes of an anchor of its own.
    if (!anchorCoreHint_.empty() && anchorCoreHint_[votes[bestIdx].unitig]) {
        int alt = -1, altVotes = 0;
        for (int q = 0; q < distinct; ++q) {
            if (anchorCoreHint_[votes[q].unitig]) continue;
            if (votes[q].count > altVotes) { altVotes = votes[q].count; alt = q; }
        }
        if (alt >= 0 && altVotes >= kMinVotes) bestIdx = alt;
    }

    best.unitig = votes[bestIdx].unitig;
    best.pos = votes[bestIdx].pos;
    best.orient = votes[bestIdx].orient;
    return best;
}

void PairedResolver::buildSupport() {
    buildIndex();
    if (v18::joinGuardRules().anchorNonCore) {
        anchorCoreHint_.assign(g_.nodes.size(), 0);
        size_t cores = 0;
        for (uint32_t u = 0; u < g_.nodes.size(); ++u) {
            if (g_.nodes[u].deleted || g_.nodes[u].seq.size() > kAnchorCoreMaxLen) continue;
            if (detail::liveLinks(g_, u, 0) < 2 || detail::liveLinks(g_, u, 1) < 2) continue;
            anchorCoreHint_[u] = 1;
            ++cores;
        }
        if (!quiet_) std::fprintf(stderr, "[anchor-noncore] enabled=1 cores=%zu maxLen=%zu\n", cores, kAnchorCoreMaxLen);
    }
    if (!reads_.paired()) return;

    routeDistance_ = env::on("TESSERACT_ROUTE_DISTANCE", false);
    routeDensity_ = {};
    const size_t pairs = reads_.pairCount();
    std::vector<std::vector<detail::RouteTrainingInterval>> routeIntervals(routeDistance_ ? g_.nodes.size() : 0);
    std::vector<detail::RouteTrainingSequence> routePopulation;
    size_t routeTrainingNodes = 0;
    if (routeDistance_) {
        std::vector<std::vector<uint8_t>> uniqueStarts(g_.nodes.size());
        for (size_t u = 0; u < g_.nodes.size(); ++u) {
            const auto& node = g_.nodes[u];
            if (!node.deleted && node.seq.size() >= size_t(2 * k_) &&
                std::isfinite(node.coverage) && node.coverage > 0 &&
                node.coverage <= repeatThresholdOf(static_cast<uint32_t>(u)))
                uniqueStarts[u].resize(node.seq.size() - size_t(kMap_) + 1, 0);
        }
        // Reuse the actual ambiguity-aware anchoring index. Nominal low depth
        // alone does not imply a mappable training opportunity.
        index_.eachPlace([&](uint64_t place) {
            const uint32_t u = idxUnitig(place), pos = idxPos(place);
            if (pos < uniqueStarts[u].size()) uniqueStarts[u][pos] = 1;
        });
        for (size_t u = 0; u < g_.nodes.size(); ++u) {
            routeIntervals[u] = detail::uniqueSeedIntervals(uniqueStarts[u], size_t(kMap_));
            if (!routeIntervals[u].empty()) ++routeTrainingNodes;
            for (const auto& interval : routeIntervals[u])
                routePopulation.push_back({interval.end - interval.begin, g_.nodes[u].coverage});
        }
    }
    std::vector<std::vector<int>> routeSamples(static_cast<size_t>(threads_));
    std::vector<std::vector<int>> insertSamples(static_cast<size_t>(threads_));
    std::vector<std::unordered_map<uint64_t, std::unordered_map<uint64_t, std::vector<int32_t>>>>
        localSupport(static_cast<size_t>(threads_));
    std::atomic<size_t> mappedCount{0}, linkCount{0};
    const bool keepAnchors = pairAnchoredPrefixSetting() != 0 || env::integer("TESSERACT_SCAFFOLD_ODDS", 0) != 0;
    if (keepAnchors) readAnchors_.assign(reads_.size(), Anchor{});
    // R2 (EVAL_PLAN_P2, p2_libguard.h): orientation classes of the same-unitig pairs, counted
    // only when TESSERACT_P2_LIBGUARD is on. Counting changes nothing the resolver decides.
    const bool libGuard = env::on("TESSERACT_P2_LIBGUARD", false);
    std::atomic<size_t> lgSame{0}, lgInward{0}, lgOutward{0}, lgDovetail{0}, lgSameStrand{0};
    // R2 (TESSERACT_LOOP_RIVAL, TESSERACT_CHAIN_RIVAL; src/rival_cert.h): the same-unitig
    // forward/reverse fragments are kept (start and apparent length), not only their length.
    // Nothing the release decides reads them.
    const bool keepSame = env::integer("TESSERACT_LOOP_RIVAL", 0) != 0 || env::integer("TESSERACT_CHAIN_RIVAL", 0) != 0;
    ownLoop_ = keepSame && env::on("TESSERACT_OWN_LOOP", false);
    // The deep pass needs only how many there are.
    const bool countSame = env::integer("TESSERACT_DEEP_PASS", 0) != 0;
    std::vector<std::atomic<uint32_t>> sameCount(countSame ? g_.nodes.size() : 0);
    sameCount_.clear();
    std::vector<std::vector<std::pair<uint32_t, rival::SameFragment>>> localSame(keepSame ? static_cast<size_t>(threads_) : 0);
    sameFrags_.clear();

    auto worker = [&](int tid) {
        auto& samples = insertSamples[static_cast<size_t>(tid)];
        auto& sup = localSupport[static_cast<size_t>(tid)];
        size_t localMapped = 0, localLinks = 0;
        size_t lSame = 0, lIn = 0, lOut = 0, lDove = 0, lStrand = 0;

        for (size_t p = static_cast<size_t>(tid); p < pairs; p += static_cast<size_t>(threads_)) {
            const size_t i1 = p * 2, i2 = p * 2 + 1;
            const Anchor a1 = anchorRead(i1), a2 = anchorRead(i2);
            if (keepAnchors) { readAnchors_[i1] = a1; readAnchors_[i2] = a2; }
            localMapped += static_cast<size_t>(a1.mapped()) + static_cast<size_t>(a2.mapped());   // reads, not pairs: a mate without a place takes nothing from the other
            if (!a1.mapped() || !a2.mapped()) continue;

            const int len1 = static_cast<int>(reads_.length(i1));
            const int len2 = static_cast<int>(reads_.length(i2));

            if (a1.unitig == a2.unitig) {
                if (countSame && a1.orient != a2.orient) sameCount[a1.unitig].fetch_add(1, std::memory_order_relaxed);
                if (keepSame && a1.orient != a2.orient) {
                    const bool firstFwd = a1.orient == 0;
                    rival::SameFragment sf;
                    sf.pos = firstFwd ? a1.pos : a2.pos;
                    sf.apparent = firstFwd ? a2.pos + len2 - a1.pos : a1.pos + len1 - a2.pos;
                    sf.lenF = static_cast<uint16_t>(std::min(firstFwd ? len1 : len2, 65535));
                    sf.lenR = static_cast<uint16_t>(std::min(firstFwd ? len2 : len1, 65535));
                    localSame[static_cast<size_t>(tid)].push_back({a1.unitig, sf});
                }
                if (libGuard) {
                    ++lSame;
                    if (a1.orient == a2.orient) {
                        ++lStrand;
                    } else {
                        const bool firstFwd = a1.orient == 0;
                        const int cls = libguard::classifyOpposite(
                            firstFwd ? a1.pos : a2.pos, firstFwd ? len1 : len2,
                            firstFwd ? a2.pos : a1.pos, firstFwd ? len2 : len1);
                        if (cls == 0) ++lIn; else if (cls == 1) ++lOut; else ++lDove;
                    }
                }
                // Same unitig: a properly oriented pair measures the fragment
                // length directly, which is how the insert model is learned.
                if (a1.orient == 0 && a2.orient == 1 && a2.pos + len2 > a1.pos) {
                    samples.push_back(a2.pos + len2 - a1.pos);
                } else if (a2.orient == 0 && a1.orient == 1 && a1.pos + len1 > a2.pos) {
                    samples.push_back(a1.pos + len1 - a2.pos);
                }
                if (routeDistance_ && !routeIntervals[a1.unitig].empty()) {
                    const int nodeLength = int(g_.nodes[a1.unitig].seq.size());
                    // Both entire read footprints must belong to this unitig;
                    // overhanging anchors cannot measure contained opportunity.
                    if (a1.pos >= 0 && a2.pos >= 0 && a1.pos + len1 <= nodeLength &&
                        a2.pos + len2 <= nodeLength) {
                        int begin = -1, end = -1;
                        if (a1.orient == 0 && a2.orient == 1 && a2.pos >= a1.pos && a1.pos + len1 <= a2.pos + len2) {
                            begin = a1.pos; end = a2.pos + len2;
                        } else if (a2.orient == 0 && a1.orient == 1 && a1.pos >= a2.pos && a2.pos + len2 <= a1.pos + len1) {
                            begin = a2.pos; end = a1.pos + len1;
                        }
                        if (begin >= 0 && end - begin >= kMap_ + 1 &&
                            detail::containedTrainingFragment(routeIntervals[a1.unitig], size_t(begin), size_t(end)))
                            routeSamples[size_t(tid)].push_back(end - begin);
                    }
                }
                continue;
            }

            const int eu = (a1.orient == 0) ? 1 : 0;
            const int ev = (a2.orient == 1) ? 0 : 1;
            // Orientation of each unitig as traversed by the fragment.
            const int dU = (eu == 1) ? 0 : 1;
            const int dV = (ev == 0) ? 0 : 1;

            const int lenU = static_cast<int>(g_.nodes[a1.unitig].seq.size());
            const int lenV = static_cast<int>(g_.nodes[a2.unitig].seq.size());
            // Bases of the fragment that fall inside each unitig, measured from
            // the read's 5' end to the boundary the fragment crosses.
            const int consumedU = (a1.orient == 0) ? (lenU - a1.pos) : (a1.pos + len1);
            const int consumedV = (dV == 0) ? (a2.pos + len2) : (lenV - a2.pos);
            // Concatenating two unitigs merges their shared (k-1) overlap.
            const int32_t span = static_cast<int32_t>(consumedU + consumedV - (k_ - 1));

            sup[orientedId(a1.unitig, dU)][orientedId(a2.unitig, dV)].push_back(span);
            // The mirrored traversal must be recorded too, so a path arriving
            // from the other side sees the same evidence.
            sup[orientedId(a2.unitig, 1 - dV)][orientedId(a1.unitig, 1 - dU)].push_back(span);
            ++localLinks;
        }
        mappedCount += localMapped;
        linkCount += localLinks;
        if (libGuard) {
            lgSame += lSame; lgInward += lIn; lgOutward += lOut; lgDovetail += lDove;
            lgSameStrand += lStrand;
        }
    };

    WorkerPool pool;
    for (int t = 0; t < threads_; ++t) pool.emplace_back(worker, t);
    for (auto& th : pool) th.join();

    sameCount_.assign(sameCount.begin(), sameCount.end());
    if (keepSame) {
        // Sorted per unitig: the counts made on them do not depend on the thread count.
        sameFrags_.assign(g_.nodes.size(), {});
        for (auto& v : localSame) {
            for (const auto& kv : v) sameFrags_[kv.first].push_back(kv.second);
            std::vector<std::pair<uint32_t, rival::SameFragment>>().swap(v);
        }
        for (auto& v : sameFrags_) ::steady::sort(v.begin(), v.end());
    }

    for (auto& sup : localSupport) {
        for (auto& kv : sup) {
            auto& dst = support_[kv.first];
            for (auto& kv2 : kv.second) {
                auto& v = dst[kv2.first];
                v.insert(v.end(), kv2.second.begin(), kv2.second.end());
            }
        }
    }

    std::vector<int> all;
    for (auto& s : insertSamples) all.insert(all.end(), s.begin(), s.end());
    for (int v : all) {
        if (v < 0) continue;
        const size_t bin = static_cast<size_t>(v);
        if (bin >= insertHistogram_.size()) insertHistogram_.resize(bin + 1, 0);
        ++insertHistogram_[bin];
    }
    if (all.size() >= 1000) {
        ::steady::sort(all.begin(), all.end());
        // Trim the tails before fitting: chimeric pairs and mismapped reads sit
        // far out and would inflate the standard deviation badly.
        const size_t lo = all.size() / 100;
        const size_t hi = all.size() - all.size() / 100;
        double sum = 0;
        for (size_t i = lo; i < hi; ++i) sum += all[i];
        const double n = static_cast<double>(hi - lo);
        insert_.mean = sum / n;
        double var = 0;
        for (size_t i = lo; i < hi; ++i) {
            const double d = all[i] - insert_.mean;
            var += d * d;
        }
        insert_.stddev = std::sqrt(var / n);
        insert_.observations = all.size();
        insert_.minPlausible = std::max(0, static_cast<int>(insert_.mean - 4 * insert_.stddev));
        insert_.maxPlausible = static_cast<int>(insert_.mean + 4 * insert_.stddev);
        insert_.usable = true;
    }
    // An externally measured window wins over the fitted one, and -- unlike the fit --
    // does not need 1000 same-unitig pairs to exist before it can be used. On a badly
    // fragmented graph those pairs are scarce precisely when the resolver needs the
    // constraint most, so this also rescues the case where no model could be fitted here
    // at all.
    if (haveForcedBounds_) {
        insert_.minPlausible = forcedMin_;
        insert_.maxPlausible = forcedMax_;
        insert_.usable = true;
    }

    if (routeDistance_ && insert_.usable) {
        std::vector<uint64_t> histogram;
        for (const auto& samples : routeSamples) for (int length : samples) {
            if (length < insert_.minPlausible || length > insert_.maxPlausible) continue;
            if (size_t(length) >= histogram.size()) histogram.resize(size_t(length) + 1, 0);
            ++histogram[size_t(length)];
        }
        const size_t trainingIntervals = routePopulation.size();
        routeDensity_ = detail::fitRouteInsertDensity(histogram, std::move(routePopulation),
                                                      std::max(insert_.minPlausible, kMap_ + 1), insert_.maxPlausible);
        std::fprintf(stderr,
            "[routedensity] nodes=%zu intervals=%zu pairs=%llu effective=%.1f bandwidth=%d usable=%d bounds=%d:%d\n",
            routeTrainingNodes, trainingIntervals, static_cast<unsigned long long>(routeDensity_.observations),
            routeDensity_.effectiveObservations, routeDensity_.bandwidth, routeDensity_.usable ? 1 : 0,
            std::max(insert_.minPlausible, kMap_ + 1), insert_.maxPlausible);
    }

    size_t distinct = 0;
    for (auto& kv : support_) distinct += kv.second.size();
    stats_.readsMapped = mappedCount.load();
    stats_.pairsLinking = linkCount.load();
    stats_.distinctLinks = distinct;
    stats_.insert = insert_;

    // R2: decide on the counts above. When the guard fires the library's pairs say nothing
    // this resolver can use: the pair support goes (repeats are then crossed only where the
    // graph topology or a single read thread decides), so does the pair-anchored prefix
    // evidence, and no scaffold join is made. The insert model is reported as fitted.
    LibGuardStats lg;
    lg.enabled = libGuard;
    if (libGuard) {
        lg.pairs = pairs;
        lg.sameUnitig = lgSame.load();
        lg.inward = lgInward.load();
        lg.outward = lgOutward.load();
        lg.dovetail = lgDovetail.load();
        lg.sameStrand = lgSameStrand.load();
        lg.frObservations = insert_.observations;
        if (deepVisible_ > 0) {
            const GuardPairs gp = deepNormGuardPairs(pairs, thinnedPairs_, lg.frObservations, libguard::kMinFrFit);
            if (!quiet_) {
                std::fprintf(stderr, "[deep-visible] mode=%d pairs=%zu thinned=%zu visible=%zu fits=%zu share_all=%.4f "
                             "share_visible=%.4f tail=%.3g proven=%d\n", deepVisible_, pairs, thinnedPairs_, gp.visible,
                             lg.frObservations, pairs ? double(lg.frObservations) / double(pairs) : 0.0,
                             gp.visible ? double(lg.frObservations) / double(gp.visible) : 0.0, gp.tail, gp.proven ? 1 : 0);
            }
            if (deepVisible_ == 1) lg.pairs = gp.denominator;
            lg.deepVisible = deepVisible_;
            lg.inputPairs = pairs;
            lg.thinnedPairs = std::min(thinnedPairs_, pairs);
            lg.visibleTail = gp.tail;
        }
        libguard::decide(lg);
    }
    libGuardFired_ = lg.fired;
    if (libGuardFired_) {
        support_.clear();
        sameFrags_.clear();
        sameCount_.clear();
        readAnchors_.clear();
        scaffolding_ = false;
    }
    stats_.libGuard = lg;
}


double PairedResolver::scoreCandidate(uint64_t from, uint64_t terminal, int interLen) const {
    // A pair from one copy of a unitig to the next lies on one unitig and is not in the support table.
    if (ownLoop_ && from == terminal && insert_.usable && sameFrags_.size() == g_.nodes.size()) {
        const uint32_t u = unitigOf(from);
        const int wraps = rival::wrapCount(sameFrags_[u], static_cast<int>(g_.nodes[u].seq.size()) - (k_ - 1) + interLen, insert_.minPlausible, insert_.maxPlausible);
        if (wraps && ownLoopStray_ && ownLoopStray_(u, interLen)) return 0;
        if (wraps) {
            const std::lock_guard<std::mutex> hold(ownLoopLock_);
            if (ownLoopHeard_.insert(u).second) fired::add(fired::OwnLoop, 1, "unitig=" + std::to_string(u) + " length=" + std::to_string(g_.nodes[u].seq.size()) + " pairs_as_votes=" + std::to_string(wraps));
        }
        return wraps;
    }
    auto it = support_.find(from);
    if (it == support_.end()) return 0;
    auto jt = it->second.find(terminal);
    if (jt == it->second.end()) return 0;
    if (!insert_.usable) return static_cast<double>(jt->second.size());

    // A pair supports this particular path only if the fragment length it
    // implies once the path's intermediate sequence is inserted is one the
    // library could actually have produced.
    double score = 0;
    for (int32_t span : jt->second) {
        const int implied = span + interLen;
        if (implied >= insert_.minPlausible && implied <= insert_.maxPlausible) score += 1;
    }
    return score;
}

void PairedResolver::resolve(std::vector<std::string>& contigs, std::vector<double>& covs) {
    const size_t n = g_.nodes.size();
    const size_t ov = static_cast<size_t>(k_ - 1);

    // 1.4-dev resolver fixes: all default off (see fixEnabled). Each prints its counter
    // line at the end of this function on every run, zero included.
    const bool fixGapFlank = fixEnabled("TESSERACT_FIX_GAP_FLANK");            // fix 3
    const bool fixRevisitGuard = fixEnabled("TESSERACT_FIX_REVISIT_GUARD");    // fix 7 refuse
    const bool fixCycleBreak = fixEnabled("TESSERACT_FIX_SCAFFOLD_CYCLE");     // fix 13
    const bool fixGapEstimate = fixEnabled("TESSERACT_FIX_GAP_ESTIMATE");      // fix 20
    const bool fixTruncGuard = fixEnabled("TESSERACT_FIX_TRUNC_GUARD");        // fix 21
    const bool fixCovContrib = fixEnabled("TESSERACT_FIX_COV_CONTRIB");        // fix 24
    const bool fixRouteOrder = fixEnabled("TESSERACT_FIX_ROUTE_ORDER");        // fix 31
    const bool fixMirrorRoute = fixEnabled("TESSERACT_FIX_MIRROR_ROUTE");      // R6 (housekeeping)
    gapFlank_.clear();

    // A collapsed repeat may be traversed more than once and carries no unique
    // paired evidence, so it cannot seed a chain, terminate a path, or be
    // traversed -- it is emitted verbatim and walls off both neighbours.
    //
    // Depth alone does not identify one. A plasmid at two copies per cell sits
    // at the same ~2x median as a two-copy repeat while its k-mers are
    // perfectly unique, and a bacterial isolate usually carries several
    // plasmids; on one panel isolate 4.8% of the assembly was excluded this
    // way, including a 68 kb unitig at 1.78x median that was the whole of that
    // assembly's NGA50. Raising the depth cutoff only trades that error for the
    // opposite one, and stops two-copy repeats resolving.
    //
    // Two refinements were tried and measured on the closed-reference panel,
    // and both were rejected. Raising the multiplier to 2.4 frees the plasmids
    // but stops genuine two-copy repeats resolving. Additionally requiring a
    // branching end -- on the theory that distinct copies of a repeat are
    // flanked by different sequence -- left contig NGA50 unchanged to the base
    // pair on both datasets tested while adding misassemblies (3 -> 5 and
    // 2 -> 3), because a collapsed tandem array has a single link at each end
    // and was then traversed once instead of many times.
    //
    // So this stays depth-only. The plasmid cost is real but is the cheaper
    // error, and the contiguity it was meant to buy came from the scaffolding
    // and tie-break changes instead.
    // Vouching is done over a CONNECTED GROUP of high-depth unitigs, not one unitig at a
    // time, because the marker sampling will not support the per-unitig question. The
    // model samples one canonical k-mer in `markerDenom_` -- 512 for the shipped S. aureus
    // model -- so a 1,000 bp unitig contributes about two sampled k-mers in total, and
    // asking it for two plasmid-exclusive markers asks for near enough all of them. The
    // first version of this rule did exactly that and vouched nothing on either isolate
    // tested.
    //
    // A multi-copy plasmid is anyway not one deep unitig: it is a group of them, joined to
    // each other and cut off from the chromosome by the same depth test. Summing markers
    // over the group both matches that structure and gives the sampling enough sequence to
    // work with -- a 20 kb plasmid contributes about 40 sampled k-mers however many pieces
    // it is in.
    std::vector<char> plasmidVouched(n, 0);
    size_t vouchedCount = 0, vouchedGroups = 0;
    if (exclusiveMarkers_ && !exclusiveMarkers_->empty() && medianCoverage_ > 0) {
        std::vector<char> deep(n, 0);
        for (uint32_t u = 0; u < n; ++u) {
            if (!g_.nodes[u].deleted && g_.nodes[u].coverage > repeatThresholdOf(u)) deep[u] = 1;
        }
        // Connected groups among the deep unitigs only. Union-find would do; the graph is
        // small enough here that a flood fill is clearer.
        std::vector<uint32_t> group(n, UINT32_MAX);
        std::vector<std::vector<uint32_t>> groups;
        std::vector<uint32_t> stack;
        for (uint32_t seed = 0; seed < n; ++seed) {
            if (!deep[seed] || group[seed] != UINT32_MAX) continue;
            const uint32_t gid = static_cast<uint32_t>(groups.size());
            groups.emplace_back();
            stack.assign(1, seed);
            group[seed] = gid;
            while (!stack.empty()) {
                const uint32_t u = stack.back(); stack.pop_back();
                groups[gid].push_back(u);
                for (int o = 0; o < 2; ++o) {
                    for (const Link& l : g_.exits(u, o)) {
                        if (g_.nodes[l.to].deleted || !deep[l.to]) continue;
                        if (group[l.to] != UINT32_MAX) continue;
                        group[l.to] = gid;
                        stack.push_back(l.to);
                    }
                }
            }
        }
        for (const std::vector<uint32_t>& grp : groups) {
            size_t len = 0;
            uint32_t pls = 0, chr = 0;
            for (uint32_t u : grp) {
                len += g_.nodes[u].seq.size();
                forEachMarkerKmer(g_.nodes[u].seq, [&](uint64_t km, uint32_t, int) {
                    auto it = exclusiveMarkers_->find(km);
                    if (it == exclusiveMarkers_->end()) return;
                    if (it->second == 1) ++pls; else ++chr;
                }, markerDenom_);
            }
            // One-sided on purpose. A wrong exemption lets a real repeat be traversed, so a
            // single chromosome-exclusive marker anywhere in the group vetoes the whole
            // group, and a repeat family shared between chromosome and plasmid -- which
            // contributes no exclusive markers either way -- is never exempted.
            if (chr != 0 || pls < kMinPlasmidVouch || len < kMinVouchLen) continue;
            ++vouchedGroups;
            for (uint32_t u : grp) { plasmidVouched[u] = 1; ++vouchedCount; }
        }
    }
    if (env::present("TESSERACT_DEBUG_RESOLVE") && exclusiveMarkers_) {
        size_t hi = 0, hiLen = 0, hiMax = 0;
        for (uint32_t u = 0; u < n; ++u) {
            if (g_.nodes[u].deleted || medianCoverage_ <= 0) continue;
            if (g_.nodes[u].coverage <= repeatThresholdOf(u)) continue;
            ++hi; hiLen += g_.nodes[u].seq.size();
            hiMax = std::max(hiMax, g_.nodes[u].seq.size());
        }
        std::fprintf(stderr,
            "      [debug] high-depth unitigs=%zu (mean len %zu, max %zu); vouched %zu in "
            "%zu group(s) (denom %u, exclusive markers %zu)\n",
            hi, hi ? hiLen / hi : 0, hiMax, vouchedCount, vouchedGroups, markerDenom_,
            exclusiveMarkers_->size());
    }

    const bool noPlasmidVouch = env::present("TESSERACT_NO_PLASMID_VOUCH");

    // v1.8 resolver rules (src/v18_flags.h): read once per resolve(), all default off.
    const v18::ResolverRules rules = v18::resolverRules();
    // WP-R part C join guards (src/v18_flags.h), all default off.
    const v18::JoinGuardRules jg = v18::joinGuardRules();
    // M10: the join ledger. Report-only: nothing below reads a value that exists only when it
    // is on, so the contigs are the same with TESSERACT_LEDGER=1 and without.
    bool ledgerOn = ledger::enabled();   // cleared only while the deep pass runs in audit mode

    // WP-R part B (the port specification 5.14, PLAN R4/R6): the expectation model the SPAdes resolver ports
    // read. Everything below is inert unless a flag asks for it.
    const bool rrVoterRules = rules.spadesRrAmbiguousAll || rules.spadesRrReachAll ||
                              rules.spadesRrTrivialSuffix || rules.spadesRrWeight ||
                              rules.spadesRrSupportRatio > 0;
    const bool needPairModel = rrVoterRules || rules.pairBarLocal;
    detail::InsertWindow insertWindow;
    double pairModelReadLen = 0;
    if (needPairModel) {
        insertWindow = detail::centralInsertWindow(insertHistogram_);
        pairModelReadLen = reads_.size() > 0
            ? static_cast<double>(reads_.totalBases()) / static_cast<double>(reads_.size()) : 0.0;
        std::fprintf(stderr, "[pair-model] usable=%d window=%d-%d mass=%.3f readLen=%.1f histogramPairs=%llu\n",
                     insertWindow.usable() ? 1 : 0, insertWindow.lo, insertWindow.hi, insertWindow.mass,
                     pairModelReadLen,
                     static_cast<unsigned long long>(std::accumulate(insertHistogram_.begin(), insertHistogram_.end(), uint64_t{0})));
        if (rules.spadesRrAmbiguousAll != (rules.spadesRrSupportRatio > 0))
            std::fprintf(stderr, "[rr-rules] warning: TESSERACT_SPADES_RR_AMBIGUOUS_ALL and TESSERACT_SPADES_RR_SUPPORT_RATIO "
                                 "are meant to ship together (one stray pair would silence a good voter otherwise)\n");
    }
    const bool pairModelOn = needPairModel && insertWindow.usable() && pairModelReadLen > 0;
    // Pairs expected from `from` to `to` at the distance `interLen`, at k-mer depth `coverage`.
    auto expectedBetween = [&](uint32_t from, uint32_t to, int interLen, double coverage) {
        return detail::expectedPairs(insertWindow, static_cast<double>(g_.nodes[from].seq.size()),
                                     static_cast<double>(g_.nodes[to].seq.size()), static_cast<double>(interLen),
                                     k_, pairModelReadLen, coverage);
    };

    // M2 (TESSERACT_COLLAPSED_CORE, default off). The depth test misses a short repeat that is
    // collapsed at well under two copies' depth: E. coli library 2 NODE_140's 607 bp core sits at ~1.5x
    // its expected single-copy depth, so it passes as unique sequence, becomes a chain member,
    // and its pairs -- half from each copy -- then vote for both copies' exits. M1
    // (TESSERACT_CROSS_SOURCE_EXCLUSION) only withdraws those votes; the unitig still seeds and
    // ends chains and is traversed as if it had one copy. Here the same predicate makes it a
    // repeat for every purpose: both ends branch (two ways in and two ways out is the topology
    // of a collapsed repeat), the depth is above kCollapsedCoreOverSingle x the single-copy
    // depth expected for this unitig (theta, or theta x the GC model's expectation), and it is
    // short enough for a fragment to span (longer two-copy repeats sit near 2x, where the depth
    // test already catches them, and long unique unitigs with variant bubbles at both ends must
    // keep their status). See detail::isCollapsedCore (src/resolve_evidence.h).
    std::vector<char> collapsedCore(n, 0);
    size_t collapsedCores = 0, collapsedCoreBp = 0;
    if (rules.collapsedCore && medianCoverage_ > 0) {
        const double coreReach = insert_.usable ? insert_.maxPlausible : 1000.0;
        for (uint32_t u = 0; u < n; ++u) {
            const Unitig& U = g_.nodes[u];
            if (U.deleted) continue;
            size_t live[2] = {0, 0};
            for (int o = 0; o < 2; ++o)
                for (const Link& l : g_.exits(u, o)) if (!g_.nodes[l.to].deleted) ++live[o];
            if (!detail::isCollapsedCore(U.seq.size(), U.coverage, repeatThresholdOf(u), kRepeatMultiplier,
                                         live[0], live[1], coreReach)) continue;
            collapsedCore[u] = 1;
            ++collapsedCores;
            collapsedCoreBp += U.seq.size();
        }
        std::fprintf(stderr, "[collapsed-core] enabled=1 cores=%zu bp=%zu over_single=%.2f reach=%.0f\n",
                     collapsedCores, collapsedCoreBp, detail::kCollapsedCoreOverSingle, coreReach);
    }
    // R1 (TESSERACT_ARM_CORE, default off): a collapsed core defined by its own arms, so a change
    // of the single-copy estimator cannot reclassify it. Marks the same flag M2 does, so the
    // unitig is a repeat for every purpose (seeds no chain, casts no vote).
    size_t armCores = 0, armCoresNew = 0;
    if (jg.armCore && medianCoverage_ > 0) {
        const double armReach = insert_.usable ? insert_.maxPlausible : 1000.0;
        for (uint32_t u = 0; u < n; ++u) {
            if (g_.nodes[u].deleted || !detail::isArmCore(g_, u, armReach)) continue;
            ++armCores;
            if (!collapsedCore[u]) {
                collapsedCore[u] = 1;
                ++armCoresNew;
                if (ledgerOn)
                    ledger::graph(k_, 0, "arm_core", u, static_cast<long long>(g_.nodes[u].seq.size()), g_.nodes[u].coverage,
                                  ledger::kNA, ledger::kNA, repeatThresholdOf(u) / kRepeatMultiplier,
                                  static_cast<int>(g_.exits(u, 0).size()), static_cast<int>(g_.exits(u, 1).size()),
                                  "repeat", "arms_sum_to_core_depth");
            }
        }
        std::fprintf(stderr, "[arm-core] enabled=1 cores=%zu newlyMarked=%zu reach=%.0f\n", armCores, armCoresNew, armReach);
    }
    // F5 (TESSERACT_CORE_LOOKTHROUGH, default off): a topological core that is shorter than the
    // anchoring word, at least 1.3 x as deep as its strongest neighbour, or has a loop-back is
    // not anchorable: the resolver looks through it and compares the pairs that span it.
    std::vector<char> lookthrough(n, 0);
    size_t lookthroughCounts[3] = {0, 0, 0};
    if (jg.coreLookthrough) {
        const double ltReach = insert_.usable ? insert_.maxPlausible : 1000.0;
        for (uint32_t u = 0; u < n; ++u) {
            if (g_.nodes[u].deleted) continue;
            const char* why = detail::lookthroughReason(g_, u, k_, ltReach);
            if (!*why) continue;
            lookthrough[u] = 1;
            ++lookthroughCounts[why[0] == 's' ? 0 : why[0] == 'd' ? 1 : 2];
            if (ledgerOn)
                ledger::graph(k_, 0, "core_lookthrough", u, static_cast<long long>(g_.nodes[u].seq.size()), g_.nodes[u].coverage,
                              ledger::kNA, ledger::kNA, ledger::kNA, static_cast<int>(g_.exits(u, 0).size()),
                              static_cast<int>(g_.exits(u, 1).size()), "not_anchorable", why);
        }
        std::fprintf(stderr, "[core-lookthrough] enabled=1 short=%zu deep=%zu loop=%zu reach=%.0f\n",
                     lookthroughCounts[0], lookthroughCounts[1], lookthroughCounts[2], ltReach);
    }
    // R4 (TESSERACT_LOCAL_UNIQUE, default off): a unitig the depth test calls a repeat whose
    // neighbourhood says otherwise -- see detail::localUniqueness. Counted per verdict; one
    // ledger row per unitig the rule changes.
    std::vector<char> localUnique(n, 0);
    if (rules.localUnique && medianCoverage_ > 0) {
        const double coreReachLU = insert_.usable ? insert_.maxPlausible : 1000.0;
        // Non-weak neighbours of unitig `u` leaving through orientation `o`; with `ratioOut`
        // set, the depth of the first non-weak neighbour over `depth`.
        auto nonWeak = [&](uint32_t u, int o, double depth, double* ratioOut, uint32_t* who) {
            size_t count = 0;
            for (const Link& l : g_.exits(u, o)) {
                const Unitig& V = g_.nodes[l.to];
                if (V.deleted || !(V.coverage > detail::kLocalWeak * depth)) continue;
                if (count == 0) {
                    if (ratioOut) *ratioOut = depth > 0 ? V.coverage / depth : 0.0;
                    if (who) *who = l.to;
                }
                ++count;
            }
            return count;
        };
        // Resolver-2: depth continuity between neighbours proves nothing when the unary chain u
        // sits on is the interior of a two-copy repeat (X-U-Y at 2x): walk the chain outward from
        // side `o` of `u` and report true when a node on it has, on either side, two or more
        // non-weak arms whose depths add up to its own (the R1 arm test). Such a chain is
        // one copy-pair's interior; its ends pick partners independently, so it must not anchor.
        auto chainIsRepeat = [&](uint32_t u, int o) {
            uint32_t cur = u;
            for (int step = 0; step < 16; ++step) {
                const double d = g_.nodes[cur].coverage;
                size_t farCount = 0;
                uint32_t nextTo = UINT32_MAX;
                int nextOrient = 0;
                for (int side = 0; side < 2; ++side) {
                    std::vector<double> arms;
                    const int so = side == 0 ? o : 1 - o;
                    for (const Link& l : g_.exits(cur, so)) {
                        const Unitig& V = g_.nodes[l.to];
                        if (V.deleted || !(V.coverage > detail::kLocalWeak * d)) continue;
                        arms.push_back(V.coverage);
                        if (side == 0 && farCount++ == 0) { nextTo = l.to; nextOrient = UnitigGraph::enterOrient(l); }
                    }
                    if (cur != u && arms.size() >= 2 && linkage::armSideIsCore(arms, d)) return true;
                }
                if (farCount != 1 || nextTo == u) return false;
                cur = nextTo;
                o = nextOrient;
            }
            return false;
        };
        size_t verdicts[6] = {0, 0, 0, 0, 0, 0}, unlockedBp = 0;
        for (uint32_t u = 0; u < n; ++u) {
            const Unitig& U = g_.nodes[u];
            if (U.deleted || U.coverage <= repeatThresholdOf(u)) continue;   // not a depth repeat
            size_t nw[2] = {0, 0};
            double ratio[2] = {0, 0};
            bool core[2] = {false, false};
            uint32_t nb[2] = {UINT32_MAX, UINT32_MAX};
            for (int s2 = 0; s2 < 2; ++s2) {
                nw[s2] = nonWeak(u, s2, U.coverage, &ratio[s2], &nb[s2]);
                if (nw[s2] != 1) continue;
                const uint32_t v = nb[s2];
                // The neighbour's own two ends, in the frame it is entered from.
                int enter = 0;
                for (const Link& l : g_.exits(u, s2)) if (l.to == v) { enter = UnitigGraph::enterOrient(l); break; }
                const Unitig& V = g_.nodes[v];
                const size_t farNw = nonWeak(v, enter, V.coverage, nullptr, nullptr);
                const size_t nearNw = nonWeak(v, 1 - enter, V.coverage, nullptr, nullptr);
                core[s2] = detail::isCollapsedCore(V.seq.size(), V.coverage, repeatThresholdOf(v), kRepeatMultiplier,
                                                   nearNw, farNw, coreReachLU);
            }
            detail::LocalUnique verdict = detail::localUniqueness(U.seq.size(), k_, nw, ratio, core);
            if (verdict == detail::LocalUnique::Unique && (chainIsRepeat(u, 0) || chainIsRepeat(u, 1)))
                verdict = detail::LocalUnique::Chain;
            ++verdicts[static_cast<int>(verdict)];
            if (verdict != detail::LocalUnique::Unique) continue;
            localUnique[u] = 1;
            unlockedBp += U.seq.size();
            if (ledgerOn)
                ledger::graph(k_, 0, "local_unique", u, static_cast<long long>(U.seq.size()), U.coverage,
                              repeatThresholdOf(u) / kRepeatMultiplier, ratio[0] < ratio[1] ? ratio[0] : ratio[1],
                              repeatThresholdOf(u) / kRepeatMultiplier,
                              static_cast<int>(g_.exits(u, 0).size()), static_cast<int>(g_.exits(u, 1).size()),
                              "keep", detail::localUniqueReason(verdict));
        }
        std::fprintf(stderr,
            "[local-unique] enabled=1 anchorable=%zu bp=%zu tooShort=%zu neighbours=%zu depth=%zu collapsedCore=%zu chain=%zu\n",
            verdicts[0], unlockedBp, verdicts[1], verdicts[2], verdicts[3], verdicts[4], verdicts[5]);
    }
    // Deep pass (TESSERACT_DEEP_PASS, src/flow_cert.h): the unitigs that anchor in the second pass although
    // the depth test calls them repeats. All zero during the first pass and again when the second is over.
    std::vector<char> deepAnchor(n, 0);
    auto isRepeat = [&](uint32_t u) {
        if (medianCoverage_ <= 0) return false;
        if (deepAnchor[u]) return false;
        if (g_.nodes[u].coverage <= repeatThresholdOf(u) && !collapsedCore[u]) return false;
        if (localUnique[u] && !collapsedCore[u]) return false;
        if (plasmidVouched[u] && !noPlasmidVouch) return false;
        return true;
    };

    // Reads only anchor uniquely inside a unitig long enough to own k-mers its
    // neighbours do not share across the (k-1) junction overlaps. Shorter
    // unitigs carry no paired evidence, so extension has to look *through* them
    // to the next unitig that does.
    const size_t anchorableLen = static_cast<size_t>(2 * k_);
    auto anchorable = [&](uint32_t u) {
        return !g_.nodes[u].deleted && g_.nodes[u].seq.size() >= anchorableLen && !isRepeat(u) && !lookthrough[u];
    };

    // v1.8 SC: the REPEAT class of the decision matrix, audit only (TESSERACT_DM=audit).
    if (dmaudit::on() && ledgerOn)
        for (uint32_t u = 0; u < n; ++u)
            if (!g_.nodes[u].deleted) auditRepeat(u, isRepeat(u));

    const double reach = insert_.usable ? insert_.maxPlausible : 1000.0;
    constexpr size_t kMaxNodes = 10;
    constexpr double kForcedReachFactor = 1.5;
    constexpr size_t kMaxCandidates = 64;

    // How far enumeration may look when it is only asking *what continuations
    // exist*, as opposed to asking the read pairs to choose between them.
    //
    // Tying the search itself to fragment reach conflates the two. On libraries
    // whose mates overlap -- most of the closed-reference panel, where the
    // fragment is ~230 bp against ~190 bp reads -- reach is a few hundred bases,
    // so any repeat longer than that ends the search before a single candidate
    // is generated: on one isolate 2,620 of 3,288 chain ends returned no
    // candidate at all, against 269 successful joins. The paired evidence never
    // got the chance to be insufficient; it was never consulted.
    //
    // Searching further does not weaken any decision. A candidate beyond
    // fragment reach collects no paired support and so cannot win a contested
    // choice -- it can only be taken when it is the sole way through, which is
    // a statement about the graph's topology that needs no reads to back it.
    const double searchBudget = std::max(reach, kTopologyReach);

    // How much paired support a contested join needs. A flat count cannot mean
    // the same thing at every depth: the number of pairs crossing a junction
    // scales with coverage, so a fixed 2 is a real bar on a 40x library and
    // almost none on a 100x one. That showed up as soon as the trimming stopped
    // discarding a fifth of the bases -- contig NGA50 rose sharply and so did
    // long-range chimeric joins, which is what a threshold too weak for the
    // depth looks like. Scaling keeps the bar constant in the units that
    // matter, with the configured value as the floor so a shallow library is
    // never asked for less than it was before.
    const double linkBar = std::max(static_cast<double>(minLinkSupport_),
                                    std::min(6.0, medianCoverage_ * linkSupportPerX_));

    const double linkBarGlobal = linkBar;   // R6 shadows linkBar inside bestContinuation

    // ON by default since 1.3.0. Paired against the 1.3.0 resolver on 146 isolates: NGA50
    // 27 better / 1 worse, contigs 65 / 4, genome fraction 39 / 10, size accuracy 37 / 15;
    // misassemblies 1 better / 4 worse (+5 events net). TESSERACT_EXACT_READ_THREADS=0 disables.
    const bool exactReadThreads = reads_.paired() && env::on("TESSERACT_EXACT_READ_THREADS", true);
    ReadThreadEvidence threadEvidence;
    // Preserve observed routes even if all their molecules already supplied
    // paired evidence: contrary exact observations must remain visible vetoes.
    std::vector<size_t> freshThreadSupport;
    std::unordered_map<uint64_t, std::vector<std::pair<size_t, bool>>> threadPorts;
    size_t threadPairedExcluded = 0, threadFreshFragments = 0;
    size_t threadNominations = 0, threadConflictingPorts = 0, threadJoins = 0;
    // F4b: single-read counts of each step (oriented node -> oriented successor) over every exact
    // thread route; F4b's evidence for a loop-back against the exit that leaves it.
    std::map<std::pair<uint64_t, uint64_t>, size_t> stepReads;
    const auto ownRoute = [&](const ReadThreadRoute& r) { return ownLoop_ && r.oriented.front() == r.oriented.back(); };
    const auto betweenEnds = [&](const ReadThreadPath& p) {
        int len = 0;
        for (size_t q = 1; q + 1 < p.size(); ++q) len += static_cast<int>(g_.nodes[unitigOf(p[q])].seq.size()) - (k_ - 1);
        return len;
    };
    auto collectThreads = [&](bool sameReads = false) {   // the deep pass calls it again, with its own anchors; sameReads: the routes are known, some may be strays
        threadPorts.clear();
        stepReads.clear();
        threadPairedExcluded = threadFreshFragments = 0;
        std::vector<uint8_t> eligible(n, 0);
        for (uint32_t u = 0; u < n; ++u) eligible[u] = anchorable(u);
        ReadThreadLimits threadLimits;
        threadLimits.ownCopy = ownLoop_;
        if (!sameReads) threadEvidence = collectReadThreadEvidence(g_, reads_, eligible, threadLimits, threads_, index_.empty() ? nullptr : &index_);
        freshThreadSupport.assign(threadEvidence.routes.size(), 0);
        for (size_t i = 0; i < threadEvidence.routes.size(); ++i) {
            const auto& route = threadEvidence.routes[i];
            if (ownRoute(route)) {
                const uint32_t u = unitigOf(route.oriented.front());
                if (ownLoopStray_ && ownLoopStray_(u, betweenEnds(route.oriented))) continue;
                if (ownLoopStray_) fired::add(fired::OwnLoop, 1, "unitig=" + std::to_string(u) + " reads_to_its_own_copy=" + std::to_string(route.fragments.size()));
            }
            for (size_t fragment : route.fragments) {
                bool alreadyPaired = false;
                if (!libGuardFired_ && fragment < reads_.pairCount()) {
                    const Anchor first = anchorRead(fragment * 2);
                    const Anchor second = anchorRead(fragment * 2 + 1);
                    if (first.mapped() && second.mapped() && first.unitig != second.unitig) {
                        const uint64_t from = orientedId(first.unitig, first.orient);
                        const uint64_t to = orientedId(second.unitig, 1 - second.orient);
                        alreadyPaired = (from == route.oriented.front() && to == route.oriented.back()) ||
                            ((from ^ 1) == route.oriented.back() && (to ^ 1) == route.oriented.front());
                    }
                }
                if (alreadyPaired) ++threadPairedExcluded;
                else { ++freshThreadSupport[i]; ++threadFreshFragments; }
            }
            threadPorts[route.oriented.front()].push_back({i, false});
            threadPorts[route.oriented.back() ^ 1].push_back({i, true});
            if (jg.loopDominance)   // F4b: single-read counts of every step, both directions
                for (size_t q = 0; q + 1 < route.oriented.size(); ++q) {
                    const uint64_t a = route.oriented[q], b = route.oriented[q + 1];
                    stepReads[{a, b}] += route.fragments.size();
                    stepReads[{b ^ 1, a ^ 1}] += route.fragments.size();
                }
        }
        if (sameReads) return;
        const auto& stats = threadEvidence.stats;
        std::fprintf(stderr,
            "[readthread] reads=%zu acceptedReads=%zu molecules=%zu fresh=%zu pairedExcluded=%zu "
            "routes=%zu unknown=%zu noFlanks=%zu noExact=%zu ambiguous=%zu searchLimited=%zu "
            "mateDuplicates=%zu conflictingMates=%zu\n",
            stats.readsExamined, stats.readsAccepted, stats.fragmentsAccepted, threadFreshFragments,
            threadPairedExcluded, threadEvidence.routes.size(), stats.readsUnknown, stats.readsNoFlanks,
            stats.readsNoExactPath, stats.readsAmbiguous, stats.readsSearchLimited,
            stats.matesDeduplicated, stats.fragmentsConflicting);
    };
    if (exactReadThreads) collectThreads();

    // F1 (TESSERACT_TANDEM_CERT, default 1; src/tandem_cert.h): the tandem copy-number
    // certificate. 1 = decide, 2 = audit only (every locus is counted, decided and logged, and
    // nothing below reads the table). The table is built once, from the reads and the graph the
    // resolver holds; a locus without a certificate keeps the release behaviour (the fix 7 guard,
    // the tie ratio).
    const int tandemMode = static_cast<int>(env::integer("TESSERACT_TANDEM_CERT", 1));
    tandem::Table tandemTable;
    long long tcGuardLifted = 0, tcGuardKept = 0, tcTieResolved = 0, tcRedirected = 0, tcRefutedKept = 0;
    long long tcJoins = 0;   // joins made on a side that a certificate spelled or picked
    if (tandemMode != 0) {
        tandem::Params tandemParams;
        tandemParams.alpha = env::real("TESSERACT_TANDEM_CERT_ALPHA", tandem::kAlpha);
        // Copy numbers above one are certified only on request: they were never checked against a
        // known array (src/tandem_cert.h, kMaxCertified).
        tandemParams.maxCertified = static_cast<int>(env::integer("TESSERACT_TANDEM_CERT_MAX_COPIES", tandem::kMaxCertified));
        // CT (TESSERACT_TANDEM_CONTRARY, default 0; src/tandem_cert.h): 1 = the contrary-read allowance is the
        // exact noise tail, 2 = audit (the release allowance decides; one [tandem-contrary] line per locus
        // with a contrary fragment says what 1 would have done).
        tandemParams.contrary = static_cast<int>(env::integer("TESSERACT_TANDEM_CONTRARY", 0));
        // TC (TESSERACT_TANDEM_COUNT, default 0; src/tandem_cert.h, PairSpan): 1 = the lengths of the pairs that
        // hold the array take part in the decision, 2 = audit (one [tandem-count] line per locus, no effect).
        tandemParams.count = static_cast<int>(env::integer("TESSERACT_TANDEM_COUNT", 0));
        // Calibration windows come from the unitigs the resolver anchors on, near theta; the same
        // unitigs are the only flanks a certified locus may have.
        std::vector<uint8_t> singleCopy(n, 0);
        if (medianCoverage_ > 0)
            for (uint32_t u = 0; u < n; ++u)
                singleCopy[u] = anchorable(u) && g_.nodes[u].coverage >= 0.5 * medianCoverage_ &&
                                g_.nodes[u].coverage <= 1.5 * medianCoverage_;
        const auto tandemStart = std::chrono::steady_clock::now();
        tandemTable = tandem::build(g_, reads_, singleCopy, medianCoverage_, threads_, tandemParams);
        const double tandemSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tandemStart).count();
        size_t certified = 0;
        for (const tandem::LocusResult& lr : tandemTable.loci) {
            const tandem::Locus& l = lr.locus;
            const tandem::Evidence& e = lr.evidence;
            const tandem::Verdict& v = lr.verdict;
            const size_t lenR = g_.nodes[unitigOf(l.R)].seq.size(), lenB = g_.nodes[unitigOf(l.B)].seq.size();
            if (v.copies >= 0) ++certified;
            char verdict[32];
            if (v.copies >= 0) std::snprintf(verdict, sizeof verdict, "n%d", v.copies);
            else std::snprintf(verdict, sizeof verdict, "undecided");
            // Every number the decision used is on the line: threads (counts, lambda at the locus,
            // rateShape, noise), flanks, the depth ratio with its one-copy centre and spread, the
            // variant census, and the fit checks.
            std::fprintf(stderr,
                "[tandem] R=%u lenR=%zu B=%u lenB=%zu period=%zu A=%u E=%u ARB=%.0f BRE=%.0f BRB=%.0f ARE=%.0f "
                "other=%.0f lambda=%.2f rateShape=%.2f windows=%d scale=%.3f noise=%.5f flanksSingleCopy=%d "
                "bodyDepth=%.2f repeatDepth=%.2f ratio=%.4f ratioOneCopy=%.4f ratioSd=%.4f ratioWindows=%zu ratioP=%.4f "
                "exact=%.0f near=%.0f nearRate=%.4f nearLimit=%.2f nearP=%.4f nearWindows=%d totalP=%.4f balanceP=%.4f fitP=%.4f "
                "best=%d posterior=%.5f threadsOnly=%.5f runnerUp=%d:%.5f verdict=%s reason=%s\n",
                unitigOf(l.R), lenR, unitigOf(l.B), lenB, lenR + lenB - 2 * ov, unitigOf(l.A), unitigOf(l.E),
                e.ab, e.be, e.bb, e.ae, e.other, e.lambda * e.scale, e.rateShape, e.threadWindows, e.scale,
                e.noise, e.flanksSingleCopy ? 1 : 0, e.bodyDepth, e.repeatDepth, e.ratio,
                e.haveRatio ? std::exp(e.ratioCenter) : 0.0, e.ratioSd, e.ratioDev.size(), v.ratioP,
                e.exactReads, e.nearReads, e.nearRate, v.nearLimit, e.nearP, e.haveNear ? e.nearWindows : 0, v.totalP,
                v.balanceP, v.fitP,
                v.best, v.pBest, v.pThreads, v.runnerUp, v.pRunnerUp, verdict, v.reason);
            if (tandemParams.count != 0) {
                const tandem::PairSpan& s = e.pairs;
                const std::vector<double> lp = tandem::pairLogLikelihood(s, 3);
                const int copies = tandemParams.count == 2 ? v.countedCopies : v.copies;
                std::fprintf(stderr,
                    "[tandem-count] R=%u mode=%d period=%d array1=%d calibrated=%d pairs=%zu expected=%.1f shape=%.2f joins=%d weight=%.3f "
                    "shift=%d maxA=%d maxE=%d loglik=%.1f,%.1f,%.1f,%.1f best=%d margin=%.2f settled=%d lengthsP=%.4f misfitP=%.4f copies=%d reason=%s\n",
                    unitigOf(l.R), tandemParams.count, s.period, s.repeat + s.period, s.have ? 1 : 0, s.ae.size(), s.mean, s.shape, s.joins,
                    s.weight, s.shift, s.maxA, s.maxE, lp[0], lp[1], lp[2], lp[3], v.pairBest, v.pairMargin, v.byPairs ? 1 : 0, v.pairFitP, v.pairMisfitP, copies,
                    tandemParams.count == 2 ? v.countedReason : v.reason);
            }
            if (tandemParams.contrary != 0 && v.contrary > 0) {
                // CT: every number of the allowance. `would` is what mode 1 decides (in mode 1 the verdict itself).
                const bool audit = tandemParams.contrary == 2;
                char would[32];
                const int wc = audit ? v.contraryCopies : v.copies;
                if (wc >= 0) std::snprintf(would, sizeof would, "n%d", wc);
                else std::snprintf(would, sizeof would, "undecided");
                const char* wr = audit ? v.contraryReason : v.reason;
                std::fprintf(stderr,
                    "[tandem-contrary] R=%u mode=%d contrary=%.0f fragments=%.0f noise=%.5f stray=%.0f carried=%.0f "
                    "expected=%.4f tail=%.5f alpha=%g calibrated=%d releaseAllowance=%.0f max=%d would=%s wouldReason=%s\n",
                    unitigOf(l.R), tandemParams.contrary, v.contrary, e.ab + e.be + e.bb + e.ae, e.noise, e.noiseStray,
                    e.noiseCarried, e.noise * (e.ab + e.be + e.bb + e.ae), v.contraryP, tandemParams.alpha,
                    v.contraryCalibrated ? 1 : 0,
                    std::min(static_cast<double>(tandem::kMaxContrary), std::floor(e.noise * (e.ab + e.be + e.bb + e.ae))),
                    tandem::kMaxContrary, would, (wr && wr[0]) ? wr : "release_allowance_not_exceeded");
            }
        }
        std::fprintf(stderr, "[tandem-loci] mode=%d loci=%zu certified=%zu undecided=%zu alpha=%g maxCopies=%d flank=%d seconds=%.2f\n",
                     tandemMode, tandemTable.loci.size(), certified, tandemTable.loci.size() - certified,
                     tandemParams.alpha, tandemParams.maxCertified, tandem::kFlank, tandemSeconds);
    }
    const bool tandemDecide = tandemMode == 1;
    // A repeat whose own loop is in the graph stands in the genome at least twice, whatever its depth says. Joined as a unique unitig it is
    // written once and a period is lost: it is looked through, and the loop guard and the certificate decide.
    if (ownLoop_ && tandemDecide)
        for (const tandem::LocusResult& lr : tandemTable.loci) {
            char& through = lookthrough[unitigOf(lr.locus.R)];
            if (!through) fired::add(fired::OwnLoop, 1, "repeat=" + std::to_string(unitigOf(lr.locus.R)) + " length=" + std::to_string(g_.nodes[unitigOf(lr.locus.R)].seq.size()) + " looked_through=1");
            through = 1;
        }

    auto flip = [](uint64_t oid) { return orientedId(unitigOf(oid), 1 - orientOf(oid)); };
    auto addedLen = [&](uint64_t oid) { return g_.nodes[unitigOf(oid)].seq.size() - ov; };

    // Depth of a chain, weighted by how much sequence each unitig contributes,
    // and only over the part near the end being extended -- a 400 kb chain's
    // far end says nothing about the coverage where it is about to continue.
    auto chainDepth = [&](const std::vector<uint64_t>& tailFirst) {
        double num = 0, den = 0, acc = 0;
        for (size_t i = tailFirst.size(); i-- > 0;) {
            const uint32_t u = unitigOf(tailFirst[i]);
            const double len = static_cast<double>(addedLen(tailFirst[i]));
            num += g_.nodes[u].coverage * len;
            den += len;
            acc += len;
            if (acc > kDepthWindow) break;
        }
        return den > 0 ? num / den : 0.0;
    };

    // True when every candidate ends on the same oriented unitig, so the only
    // thing in doubt is which way through the repeat, not where it comes out.
    auto allSameDestination = [](const std::vector<std::vector<uint64_t>>& cands) {
        if (cands.empty()) return false;
        const uint64_t t = cands.front().back();
        for (const auto& c : cands) {
            if (c.back() != t) return false;
        }
        return true;
    };

    // Among routes to the same destination, the one whose weakest interior
    // unitig is best covered -- a route through sequence the reads support all
    // the way is likelier than one that dips through a thinly covered branch.
    auto pickByInterior = [&](const std::vector<std::vector<uint64_t>>& cands) {
        int pickIdx = 0;
        double bestInterior = -1.0;
        for (size_t i = 0; i < cands.size(); ++i) {
            double minCov = std::numeric_limits<double>::max();
            for (size_t j = 0; j + 1 < cands[i].size(); ++j) {
                minCov = std::min(minCov, g_.nodes[unitigOf(cands[i][j])].coverage);
            }
            // A path with no interior is the most direct route.
            if (minCov > bestInterior) { bestInterior = minCov; pickIdx = static_cast<int>(i); }
        }
        return pickIdx;
    };

    // The candidate whose terminal unitig runs at the chain's own depth, when
    // exactly one does and the rest are clearly off it. Returns -1 when the
    // answer is not clean enough to act on -- which is most of the time, and
    // deliberately so: this fires only where the paired reads had nothing to
    // say, so it has no second opinion to check itself against.
    auto pickByCoverage = [&](const std::vector<uint64_t>& tailFirst,
                              const std::vector<std::vector<uint64_t>>& cands) -> int {
        const double depth = chainDepth(tailFirst);
        if (depth <= 0) return -1;
        int match = -1;
        double worstOther = 1e9;
        for (size_t i = 0; i < cands.size(); ++i) {
            const double cov = g_.nodes[unitigOf(cands[i].back())].coverage;
            const double rel = std::fabs(cov - depth) / depth;
            if (rel <= kDepthMatch) {
                if (match >= 0) return -1;      // two candidates fit; no answer
                match = static_cast<int>(i);
            } else {
                worstOther = std::min(worstOther, rel);
            }
        }
        if (match < 0) return -1;
        // The runner-up has to be properly off-depth, not just outside the
        // matching band, or this is a tie dressed up as a decision.
        if (cands.size() > 1 && worstOther < kDepthSeparation) return -1;
        return match;
    };

    // What enumerate() discarded without completing (fix 21). A discarded frame is a
    // route whose destination was never learned, not proof that none exists; the
    // "sole way through" argument above holds only when nothing was discarded.
    // Dead ends and revisits are not truncation.
    struct EnumTrunc {
        size_t budget = 0, maxNodes = 0, cap = 0;
        bool any() const { return budget || maxNodes || cap; }
    };
    // Revisits enumerate() pruned (fix 7): the frame reached `prefix.back()` again,
    // i.e. the graph offers a cycle through it that no enumerated route traverses
    // more than once.
    struct EnumLoops {
        std::vector<std::vector<uint64_t>> prefix;
        // WP-R part C (F4b): per pruned revisit, the first node of the loop body, i.e. the
        // successor of prefix.back() that leads around the loop.
        std::vector<uint64_t> bodyFirst;
    };

    // Every way out of `from` that terminates on an anchorable unitig within
    // fragment reach; intermediate nodes are unanchorable repeats.
    auto enumerate = [&](uint64_t from, std::vector<std::vector<uint64_t>>& out,
                         EnumTrunc* trunc = nullptr, EnumLoops* loops = nullptr) {
        // `forced` marks a path that has never had an alternative. Paired reads
        // cannot vouch for anything beyond one fragment length, but where the
        // graph offers no other way through, length is irrelevant -- so a forced
        // path may run past `reach` and cross repeats no pair could span.
        struct Frame { std::vector<uint64_t> nodes; size_t len; bool forced; };
        std::vector<Frame> work;
        const auto& firstExits = g_.exits(unitigOf(from), orientOf(from));
        for (const Link& l : firstExits) {
            if (g_.nodes[l.to].deleted) continue;
            work.push_back({{orientedId(l.to, UnitigGraph::enterOrient(l))},
                            g_.nodes[l.to].seq.size() - ov, firstExits.size() == 1});
        }
        while (!work.empty() && out.size() < kMaxCandidates) {
            Frame f = std::move(work.back());
            work.pop_back();
            const uint64_t tail = f.nodes.back();
            const uint32_t tu = unitigOf(tail);
            if (anchorable(tu)) { out.push_back(std::move(f.nodes)); continue; }
            if (f.nodes.size() >= kMaxNodes) { if (trunc) ++trunc->maxNodes; continue; }
            // A forced path (one the graph offered no alternative to) may run a
            // little past what a fragment can span, but not far: measured on the
            // benchmark panel, letting it run unbounded bought only a lower
            // contig count and cost a misassembly on K. pneumoniae.
            const double budget = f.forced ? searchBudget * kForcedReachFactor : searchBudget;
            if (static_cast<double>(f.len) > budget) { if (trunc) ++trunc->budget; continue; }
            const auto& exits = g_.exits(tu, orientOf(tail));
            for (const Link& l : exits) {
                if (g_.nodes[l.to].deleted) continue;
                const uint64_t nxt = orientedId(l.to, UnitigGraph::enterOrient(l));
                size_t seenAt = SIZE_MAX;
                for (size_t q = 0; q < f.nodes.size(); ++q) if (f.nodes[q] == nxt) { seenAt = q; break; }
                if (seenAt != SIZE_MAX) {
                    if (loops) {
                        loops->prefix.emplace_back(f.nodes.begin(), f.nodes.begin() + static_cast<std::ptrdiff_t>(seenAt) + 1);
                        loops->bodyFirst.push_back(seenAt + 1 < f.nodes.size() ? f.nodes[seenAt + 1] : nxt);
                    }
                    continue;
                }
                Frame g2 = f;
                g2.nodes.push_back(nxt);
                g2.len += g_.nodes[l.to].seq.size() - ov;
                g2.forced = f.forced && exits.size() == 1;
                work.push_back(std::move(g2));
            }
        }
        if (trunc && out.size() >= kMaxCandidates) trunc->cap += work.size();
    };

    // Where SPAdes was ahead, the junction is a short branch node -- 219 to
    // 398 bp, in-degree 2 and out-degree 2, confirmed from the emitted GFA --
    // sitting between two long chains. No single read pair can span it: with a
    // 355 +/- 119 fragment and ~200 bp reads, crossing a 308 bp node needs
    // read + node + read, about 708 bp, three standard deviations out. Each
    // junction therefore collects one to three supporting pairs against a bar
    // of four and is refused, and the sequence leaves in the output as a
    // contig of its own.
    //
    // The bar is not wrong; the evidence being weighed is incomplete. Two ways
    // in and two ways out means both traversals of the node are used, which
    // turns four independent guesses into a choice between two perfect
    // matchings: if our tail pairs with terminal S, the node's *other*
    // predecessor must pair with the other successor. Scoring both assignments
    // and requiring the intended one to dominate is much stronger than asking
    // a single join to clear a threshold alone, because a wrong pairing has to
    // beat the right one twice over.
    //
    // Measured against the depth-scaled bar on ten isolates: mean NGA50
    // +6,924 and genome fraction +0.02 pp for one extra misassembly, which is
    // roughly 69,000 bases of contiguity per misassembly spent. Simply
    // lowering the bar buys about 2,900. The rule is kept for that ratio, not
    // for the size of the gain, which is modest.
    //
    // Returns true when the matching is decisive. `interLen` is the sequence
    // the connector adds, as scoreCandidate counts it.
    // Sequence a connector adds ahead of its terminal, counted as
    // scoreCandidate expects.
    auto interLenOf = [&](const std::vector<uint64_t>& cand) {
        int len = 0;
        for (size_t j = 0; j + 1 < cand.size(); ++j) {
            len += static_cast<int>(g_.nodes[unitigOf(cand[j])].seq.size()) - (k_ - 1);
        }
        return len;
    };

    const double dom = env::real("TESSERACT_MATCH_DOMINANCE", kMatchDominance);
    auto matchingAgrees = [&](uint64_t from, const std::vector<uint64_t>& connector,
                              uint64_t terminal, int interLen) {
        if (connector.size() != 2) return false;      // one repeat between, then the terminal
        const uint64_t rep = connector.front();
        const uint32_t ru = unitigOf(rep);
        if (!isRepeat(ru)) return false;
        if (g_.nodes[ru].seq.size() > kMaxMatchedRepeat) return false;

        // The repeat's two ways in and two ways out, in the frame it is
        // traversed. Anything other than exactly two of each is a different
        // problem and is left alone.
        const auto& outs = g_.exits(ru, orientOf(rep));
        const auto& ins = g_.exits(ru, 1 - orientOf(rep));
        if (outs.size() != 2 || ins.size() != 2) return false;

        uint64_t succ[2], pred[2];
        for (int i = 0; i < 2; ++i) {
            succ[i] = orientedId(outs[i].to, UnitigGraph::enterOrient(outs[i]));
            pred[i] = flip(orientedId(ins[i].to, UnitigGraph::enterOrient(ins[i])));
        }
        // Identify which way in is ours and which way out we are proposing.
        int mine = -1, want = -1;
        for (int i = 0; i < 2; ++i) {
            if (pred[i] == from) mine = i;
            if (succ[i] == terminal) want = i;
        }
        if (mine < 0 || want < 0) return false;
        const uint64_t other = pred[1 - mine];
        const uint64_t alt = succ[1 - want];
        if (other == from || alt == terminal) return false;

        const double matched = scoreCandidate(from, terminal, interLen) +
                               scoreCandidate(other, alt, interLen);
        const double crossed = scoreCandidate(from, alt, interLen) +
                               scoreCandidate(other, terminal, interLen);
        return matched >= 1.0 && matched >= dom * crossed;
    };

    // Complete terminal repeats across a single-substitution bubble only when
    // explicitly requested. This extends sequence; it does not relax the anchor
    // join chooser or make a choice between distinct flanking destinations.
    const bool completePrefixBubbles = env::on("TESSERACT_PREFIX_SNP_BUBBLES", false);

    // Start with every anchorable unitig as a chain of one, then repeatedly
    // join chains whose paired evidence mutually prefers each other. Growing
    // chains lets support accumulate over a whole contig tail rather than just
    // the last unitig, which is what carries a walk past a repeat.
    std::vector<std::vector<uint64_t>> chains;
    for (uint32_t u = 0; u < n; ++u) {
        if (anchorable(u)) chains.push_back({orientedId(u, 0)});
    }
    // RS (TESSERACT_ROUTE_SOLVER, route_knots.h): the walks settled before this function are the inside of a chain from
    // the start. Everything below joins free chain ends; the one step that opens chains again is told (settledPorts).
    std::vector<uint64_t> settledPorts;
    if (!walks_.empty()) {
        std::vector<char> seed(n, 0);
        for (uint32_t u = 0; u < n; ++u) seed[u] = anchorable(u);
        knots::Installed laid = knots::install(walks_, seed, chains);
        settledPorts.swap(laid.fixed);
        for (size_t i = 0; i < walks_.size(); ++i)
            std::fprintf(stderr, "[route-solver-walk] from=%u%c to=%u%c unitigs=%zu %s\n", unitigOf(walks_[i].front()), orientOf(walks_[i].front()) ? '-' : '+',
                         unitigOf(walks_[i].back()), orientOf(walks_[i].back()) ? '-' : '+', walks_[i].size(), laid.what[i].c_str());
        std::fprintf(stderr, "[route-solver-laid] walks=%zu laid=%zu fixed_ports=%zu\n", walks_.size(), laid.laid, settledPorts.size());
    }

    std::vector<uint32_t> ownerChain(n, UINT32_MAX);
    std::vector<uint32_t> ownerPos(n, 0);
    auto reindex = [&]() {
        std::fill(ownerChain.begin(), ownerChain.end(), UINT32_MAX);
        for (uint32_t c = 0; c < chains.size(); ++c) {
            for (uint32_t j = 0; j < chains[c].size(); ++j) {
                const uint32_t u = unitigOf(chains[c][j]);
                ownerChain[u] = c;
                ownerPos[u] = j;
            }
        }
    };

    // M10 (TESSERACT_LEDGER): what one evaluation of a chain end saw. Filled only when the
    // ledger is on, and read only by the ledger rows; no decision reads it.
    struct SideAudit {
        bool has = false;                 // the pair evaluation had at least one candidate
        const char* kind = "pair";        // pair | lone | fallback (what would nominate)
        const char* reason = "";          // why the pair evaluation refused ("" when it nominated)
        uint64_t to = 0;                  // the picked terminal (oriented)
        double pairs = ledger::kNA;       // pairs for the pick, as scored
        bool hasRival = false;
        uint64_t rival = 0;               // strongest competing destination (oriented)
        double rivalPairs = ledger::kNA;
        std::string split;                // per-source votes, "source:join/rival[:shared];..."
        // the exact-read-thread fallback at the same end
        const char* threadReason = "";    // why it did not nominate ("" = it did, or was not asked)
        bool hasThreadTo = false;
        uint64_t threadTo = 0;
        long long threadReads = -1;       // molecules threading the port's route
        double threadPairs = ledger::kNA; // this end's pairs for the thread's target
        bool threadHasRival = false;
        uint64_t threadRival = 0;
        double threadRivalPairs = ledger::kNA;
        std::string threadSplit;
    };
    struct Cont {
        uint32_t chainB = UINT32_MAX;
        int endB = 0;
        SideAudit audit;
        std::vector<uint64_t> connector;
        std::vector<uint64_t> legacyConnector;
        bool distanceChanged = false;
        bool exactThread = false;
        double score = 0;
        bool ok = false;
        // TESSERACT_ONE_SIDED_TIE (default off): `weak` marks a nomination made from
        // inside the tie zone, which may only join a `decisive` partner (a lone
        // candidate with best >= linkBar, or several candidates and no rival support).
        bool weak = false;
        bool decisive = false;
        bool r3Decided = false;   // R3 chose the interior (linkage or depth), mirror arbitration keeps it
        // F1 (TESSERACT_TANDEM_CERT=1): the certificate that spelled or picked this side's route
        // (0 = none; 1 = guard, the array spelled; 2 = tie resolved; 3 = redirected) and its locus.
        int tandemHook = 0;
        uint32_t tandemR = UINT32_MAX;
        // R2 (TESSERACT_LOOP_RIVAL=1, TESSERACT_CHAIN_RIVAL=1): the row of the rival certificate
        // that took a rival out of this side's tie (-1 = none).
        int loopRow = -1;
        int chainRow = -1;
    };

    // Best continuation off one end of a chain, scored with every member of
    // that chain that still lies within fragment reach of the boundary.
    long long dbgNoCand = 0, dbgLowSupport = 0, dbgTie = 0, dbgMidChain = 0, dbgOk = 0;
    long long dbgCoverage = 0, dbgMatched = 0, dbgShortDest = 0, dbgUnspanned = 0;
    long long dbgLoneRepeat = 0;
    // fix 14 (always printed): what the shared-repeat exclusion did to the decisions.
    long long dbgEsrsAllExcluded = 0, dbgEsrsChanged = 0, dbgEvals = 0;
    // fix 21 (always printed): evaluations whose enumeration discarded frames.
    long long trSides = 0, trBudget = 0, trMaxNodes = 0, trCap = 0, trLone = 0;
    long long trLoneBelowBar = 0, trRefused = 0;
    // fix 7 (always printed): evaluations with a pruned revisit, picks that pass a pruned
    // loop, and refusals.
    long long rvPrunedSides = 0, rvPicked = 0, rvRefused = 0;
    // fix 31 (always printed): route-distance decisions whose spans were put in canonical order.
    long long roDecisions = 0, roSorted = 0;
    // R6 housekeeping (always printed): mutual legacy joins whose two ends chose different
    // interior routes.
    long long mrDisagree = 0, mrChoseBack = 0;
    const bool requireSupportSingle_ = defaults::requireSupportSingle();   // 1.4.0 default on
    const bool joinTrace_ = env::on("TESSERACT_JOIN_TRACE", false);
    const bool noUnspannedFallback_ = env::on("TESSERACT_NO_UNSPANNED_FALLBACK", false);
    long long dbgTieBest = 0, dbgTieSecond = 0;

    // Withdraw the fallbacks when the continuation they would take lands on a unitig
    // shorter than this. 0 disables (the 1.3.0 default); 1.4.0 defaults to 1000000000, which
    // withdraws all three (src/defaults.h).
    const size_t minFallbackDest_ = defaults::minFallbackDest();

    const bool excludeSharedRepeatSupport = defaults::excludeSharedRepeatSupport();   // 1.4.0 default on
    const bool auditSharedRepeatSupport = env::on("TESSERACT_SHARED_SUPPORT_AUDIT", false);
    // gc-aware-repeat (TESSERACT_CROSS_SOURCE_EXCLUSION, default off): the shared-support rule
    // above only sees sources the depth test calls repeats. A collapsed two-copy unitig at
    // 1.2-1.6 theta escapes it, and its pairs -- half from each copy -- then vote for both copies'
    // exits; the nearer exit fits more fragment lengths and wins (E. coli library 2 NODE_140: 14 pairs to
    // the wrong, adjacent exit against 5 to the right one 185 bp further, while the chain's
    // unique member voted 0 / 2). A unitig whose BOTH ends branch is a collapsed repeat by
    // topology, whatever its depth; treat it as a repeat source here, and judge "supports every
    // destination" over the destinations any source supports. Scoring only: anchoring, chains
    // and the repeat test are untouched.
    const bool crossSourceExclusion = env::on("TESSERACT_CROSS_SOURCE_EXCLUSION", false);
    auto liveExits = [&](uint32_t u, int o) {
        size_t n = 0;
        for (const Link& l : g_.exits(u, o)) if (!g_.nodes[l.to].deleted) ++n;
        return n;
    };
    // Both ends branch AND the depth is above 1.3x the single-copy depth expected for this unitig
    // (repeatThresholdOf / kRepeatMultiplier: theta, or theta x the GC model's expectation when
    // TESSERACT_GC_AWARE_REPEAT applies). Topology alone also flags long unique unitigs whose ends
    // carry variant bubbles (h123w_66: 29 anchorable cross nodes at unique depth, four of them
    // 35-65 kb); a two-copy core sits near 2x, NODE_140's at ~1.5x.
    constexpr double kCollapseOverSingle = 1.3;
    // Only cores a fragment can span: the bias needs the source's pairs to reach both copies'
    // exits, and a longer two-copy repeat sits near 2x, where isRepeat already catches it.
    // (Without this bound, GC-rich unique unitigs the GC model under-fits -- 30-34 kb at 1.4x
    // expectation in h123w_66 -- would lose their own votes at their ends.)
    auto crossNode = [&](uint32_t u) {
        if (static_cast<double>(g_.nodes[u].seq.size()) > reach) return false;
        if (liveExits(u, 0) < 2 || liveExits(u, 1) < 2) return false;
        return g_.nodes[u].coverage > kCollapseOverSingle / kRepeatMultiplier * repeatThresholdOf(u);
    };
    long long dbgCrossSources = 0, dbgCrossThreadRefused = 0;

    // ---- WP-R part C: topology, linkage and reach helpers (all inert with their flags off) ----
    // F1: a core by topology alone (crossNode without its depth term).
    auto topoCore = [&](uint32_t u) { return detail::isTopoCore(g_, u, reach); };
    // R2: the cores a join is not allowed to cross without linkage.
    auto linkCore = [&](uint32_t u) { return crossNode(u) || collapsedCore[u] || detail::isArmCore(g_, u, reach); };
    long long linkLoopSkipped = 0;
    long long linkEvals = 0, linkVetoed = 0, linkUnconfirmed = 0, linkTooLong = 0, linkLinked = 0, linkNoData = 0;
    long long routeLinkedEvals = 0, routeLinkedByLinkage = 0, routeLinkedByDepth = 0, routeUnphased = 0;
    long long weakCoreRefused = 0, loopRefused = 0, loopDominated = 0, threadReachRefused = 0, directRepeatRefused = 0;
    long long dominanceAccepted = 0, dominanceRefused = 0;
    // Entry-to-exit linkage (R2, R3): one k-mer window per unitig end that faces a branching
    // node, counted in one pass over the reads. `linkKey(u, end)` is the label of the window of
    // unitig u at its end `end` (0 = start, 1 = end); UINT32_MAX when there is none.
    LinkageCounter linkCounter;
    std::unordered_map<uint64_t, uint32_t> linkLabel;
    bool linkReady = false;
    constexpr size_t kLinkWindow = 250;
    auto linkKey = [&](uint32_t u, int end) -> uint32_t {
        const auto it = linkLabel.find((static_cast<uint64_t>(u) << 1) | static_cast<uint64_t>(end & 1));
        if (it == linkLabel.end()) return UINT32_MAX;
        // Resolver-9: a window that lost its k-mers (memory bound, or all shared with another
        // label) reads 0 pairs for every partner; that is no evidence, so it is no window.
        if (linkCounter.counted() && !linkCounter.usable(it->second)) return UINT32_MAX;
        return it->second;
    };
    auto buildLinkage = [&]() {
        if (!jg.needsLinkage()) return;
        if (!insert_.usable || !reads_.paired()) {
            std::fprintf(stderr, "[linkage] WARNING: unpaired reads or no usable insert model; the linkage rules R2/R3 are inactive\n");
            return;
        }
        const size_t km1 = static_cast<size_t>(k_ - 1);
        auto addEnd = [&](uint32_t v, int end) {
            const uint64_t key = (static_cast<uint64_t>(v) << 1) | static_cast<uint64_t>(end & 1);
            if (linkLabel.count(key)) return;
            const std::string& seq = g_.nodes[v].seq;
            if (seq.size() < 2 * km1 + LinkageCounter::kWord) return;
            const size_t lo = km1, hi = seq.size() - km1;   // own bases: not in either overlap
            // At most half of the own bases per end, so the windows of one unitig's two ends
            // never share a k-mer (a shared k-mer would be dropped as ambiguous).
            const size_t win = std::min(kLinkWindow, (hi - lo) / 2);
            size_t from = lo, to = hi;
            if (end == 1) from = hi - win;
            else to = lo + win;
            if (to < from + static_cast<size_t>(LinkageCounter::kWord)) return;
            const uint32_t id = static_cast<uint32_t>(linkLabel.size());
            linkLabel.emplace(key, id);
            linkCounter.addWindow(seq.substr(from, to - from), id);
        };
        // Cores first (R2), every other branching node afterwards (R3), so that the memory
        // bound drops the least important windows.
        for (int pass = 0; pass < 2; ++pass) {
            if (pass == 1 && !jg.routeLinked) break;
            for (uint32_t w = 0; w < n; ++w) {
                if (g_.nodes[w].deleted) continue;
                const bool coreLike = linkCore(w);
                if (pass == 0 && !coreLike) continue;
                if (pass == 1 && coreLike) continue;
                for (int o = 0; o < 2; ++o) {
                    if (detail::liveLinks(g_, w, o) < 2) continue;
                    addEnd(w, o == 0 ? 1 : 0);   // the branching unitig itself (a chain port that is the fork)
                    for (const Link& l : g_.exits(w, o))
                        if (!g_.nodes[l.to].deleted) addEnd(l.to, l.toEnd);
                }
            }
        }
        linkCounter.count(reads_, threads_);
        linkReady = linkCounter.kmers() > 0;
        if (!linkReady)
            std::fprintf(stderr, "[linkage] WARNING: no usable windows (truncated=%d); the linkage rules R2/R3 are inactive\n",
                         linkCounter.truncated() ? 1 : 0);
        std::fprintf(stderr, "[linkage] enabled=1 windows=%zu kmers=%zu truncated=%d templates=%zu\n",
                     linkLabel.size(), linkCounter.kmers(), linkCounter.truncated() ? 1 : 0, linkCounter.templatesSeen());
    };
    linkage::Library linkLib;
    if (insert_.usable) {
        linkLib.readLen = reads_.size() > 0 ? static_cast<double>(reads_.totalBases()) / static_cast<double>(reads_.size()) : 0.0;
        linkLib.i50 = insert_.mean;
        linkLib.i95 = insert_.mean + 1.645 * insert_.stddev;
    }
    // R5: sorted lengths of a sample of the reads (every read when there are few).
    std::vector<uint32_t> readLenSample;
    if (jg.threadReach) {
        const size_t stride = std::max<size_t>(1, reads_.size() / 200000);
        for (size_t i = 0; i < reads_.size(); i += stride) readLenSample.push_back(reads_.length(i));
        ::steady::sort(readLenSample.begin(), readLenSample.end());
    }

    // R3 (TESSERACT_ROUTE_LINKED, default off): among `subset` (indices into `cands`, routes that
    // end on the same unitig) the route whose distinguishing arm is linked to the chain's entry
    // arm (>= 3 templates and >= 3 x the rival), else the one whose depth agrees with the entry's
    // (the rival 3 x further off). -1 when neither decides: the interior is then unphased and the
    // caller keeps the legacy pick but says so.
    auto linkedRoutePick = [&](const std::vector<uint64_t>& tailFirst, const std::vector<std::vector<uint64_t>>& cands,
                               const std::vector<size_t>& subset, bool* byLinkage) -> int {
        if (byLinkage) *byLinkage = false;
        if (!linkReady || subset.size() < 2 || tailFirst.empty()) return -1;
        const uint64_t entryO = tailFirst.back();
        const uint32_t entryKey = linkKey(unitigOf(entryO), orientOf(entryO) == 0 ? 1 : 0);
        // Resolver-4: a missing window (a short arm, a bubble arm of 2k-1 bp) takes away the linkage
        // step only; depth agreement needs no window. With a window missing anywhere the linkage
        // counts are not comparable between arms, so they are all set to 0 and depth decides.
        bool haveWindows = entryKey != UINT32_MAX;
        std::vector<uint64_t> common;
        for (size_t j = 0; j + 1 < cands[subset[0]].size(); ++j) common.push_back(cands[subset[0]][j]);
        for (size_t q = 1; q < subset.size(); ++q) {
            std::vector<uint64_t> keep;
            for (const uint64_t x : common)
                for (size_t j = 0; j + 1 < cands[subset[q]].size(); ++j)
                    if (cands[subset[q]][j] == x) { keep.push_back(x); break; }
            common.swap(keep);
        }
        std::vector<uint32_t> linked;
        std::vector<double> armDepth;
        for (const size_t i : subset) {
            uint64_t arm = 0;
            bool have = false;
            for (size_t j = 0; j + 1 < cands[i].size() && !have; ++j)
                if (std::find(common.begin(), common.end(), cands[i][j]) == common.end()) { arm = cands[i][j]; have = true; }
            if (!have) return -1;
            const uint32_t armKey = linkKey(unitigOf(arm), orientOf(arm) == 0 ? 0 : 1);
            if (armKey == UINT32_MAX) haveWindows = false;
            linked.push_back(haveWindows ? linkCounter.together(entryKey, armKey) : 0);
            armDepth.push_back(g_.nodes[unitigOf(arm)].coverage);
        }
        if (!haveWindows) std::fill(linked.begin(), linked.end(), 0u);
        const int chosen = linkage::chooseLinkedRoute(linked, armDepth, g_.nodes[unitigOf(entryO)].coverage, byLinkage);
        return chosen < 0 ? -1 : static_cast<int>(subset[static_cast<size_t>(chosen)]);
    };

    // R3(c): an interior no linkage or depth could phase keeps the endpoint join (the unitig the
    // routes all end on is not in doubt), unless an interior node of a rival route is a collapsed
    // core, where the arm taken decides which copy is joined. True means: refuse.
    auto unphasedAtCore = [&](const std::vector<std::vector<uint64_t>>& cands, const std::vector<size_t>& subset) {
        for (const size_t i : subset)
            for (size_t j = 0; j + 1 < cands[i].size(); ++j)
                if (linkCore(unitigOf(cands[i][j]))) return true;
        return false;
    };

    // v1.8 rule counters (printed only with the rule on; evaluations, like the counters above).
    long long loneEvidenceRefused = 0;                                    // M3
    // WP-R part B counters (evaluations; printed only with a rule on).
    long long rrEvals = 0, rrSilenced = 0, rrOutOfReach = 0, rrShared = 0;           // voter rules
    long long rrWeightEvals = 0, rrWeightRefused = 0, rrWeightAccepted = 0;          // RR_WEIGHT
    long long pbEvals = 0, pbRaised = 0, pbLowered = 0;                              // R6
    long long threadBelowExpected = 0, threadContradicted = 0, threadPartnerBelowBar = 0;   // M4

    // Default-off experiment (option package, L4): a near-tied pick is nominated
    // "weak" instead of refused, and joins only when the reverse nomination had no
    // rival; long-long joins at a branching chain end stay refused.  Measured on
    // reference-labelled traces, the tie-zone ratio carries no error signal while
    // the partner's lack of a rival does (one-sided ~1.3% wrong, two-sided ~25%).
    const bool oneSidedTie = env::on("TESSERACT_ONE_SIDED_TIE", false);
    const size_t oneSidedLongBp = static_cast<size_t>(env::integer("TESSERACT_ONE_SIDED_TIE_LONG", 2000));
    // Default-off experiment (FB-M): of the three fallbacks keep only the perfect
    // matching (matchingAgrees); withdraw same-destination and coverage picks.
    // Default-off experiment (XO1, option package L6): a near-tied pick at a chain
    // end whose unitig has ONE live exit nominates normally.  The candidates then
    // diverge downstream of a connector, so every chain member's pairs are specific
    // to one terminal; at a branching end the end's own pairs reach every terminal.
    const bool tieSingleExit = env::on("TESSERACT_TIE_SINGLE_EXIT", false);
    // Length gate for XO1 (default: none).  L7 = XO1 only when the shorter of the
    // two chains is below this, weak nominations only below ONE_SIDED_TIE_LONG.
    const long long tieSingleExitLongSet = env::integer("TESSERACT_TIE_SINGLE_EXIT_LONG", -1);   // -1: unset
    const size_t tieSingleExitLong = tieSingleExitLongSet < 0 ? std::numeric_limits<size_t>::max()
                                                              : static_cast<size_t>(tieSingleExitLongSet);
    long long dbgSingleExit = 0, dbgSingleExitLong = 0;
    const bool fallbackMatchingOnly = env::on("TESSERACT_FALLBACK_MATCHING_ONLY", false);
    long long dbgWeakNom = 0, dbgWeakLongBranch = 0, dbgWeakTwoSided = 0, dbgWeakPartner = 0;
    long long dbgWeakJoin = 0, dbgWeakThread = 0, dbgFbmKept = 0, dbgFbmRefused = 0;
    long long dbgJtExt = 0, dbgFbTraced = 0, dbgFbTracedRefused = 0;   // JOIN_TRACE extensions

    // ---- R2 (TESSERACT_LOOP_RIVAL, TESSERACT_CHAIN_RIVAL; default 0; src/rival_cert.h) -----------
    // 1 = decide, 2 = audit only (every trigger is counted, decided and logged; no score changes).
    // A near-tied rival that is the nominating end's own unitig by a direct loop (LR), or an
    // interior member of the pick's partner chain at the distance that chain predicts (CR), is
    // scored with pairs the pick's own route explains. Each rule measures the one observation
    // its rival would additionally need and takes the rival out of the tie only at a posterior
    // of 1 - alpha; otherwise the tie ratio decides as in the release.
    const int loopMode = static_cast<int>(env::integer("TESSERACT_LOOP_RIVAL", 0));
    const int chainMode = static_cast<int>(env::integer("TESSERACT_CHAIN_RIVAL", 0));
    std::vector<uint8_t> rivalSingleCopy;   // the control unitigs: anchorable and within 0.5-1.5 of theta (F1's flank test)
    double rivalSingleBp = 0;               // their total length
    double rivalChimDensity = 0;            // fragments per bp^2 between two of them that no route explains
    // CR exposure. The resolver anchors a read on the unitig that owns most of its unique
    // anchor words, and a unitig little longer than the (k-1)-base overlaps it shares with its
    // neighbours owns few or none: reads that lie on it are anchored next door or not at all.
    // The pairs such a unitig can show are bounded by the reads anchored on it, so a count of
    // zero there is silence, not detachment. rivalAnchored[u] = reads anchored on u that have a
    // mapped mate; rivalReadDensity = the same per base on the single-copy control unitigs.
    std::vector<double> rivalAnchored;
    double rivalReadDensity = 0;
    const bool rivalReady = (loopMode != 0 || chainMode != 0) && insert_.usable && medianCoverage_ > 0 &&
                            sameFrags_.size() == n;
    if (loopMode != 0 || chainMode != 0) {
        rivalSingleCopy.assign(n, 0);
        double sumSq = 0;
        size_t singles = 0, sameTotal = 0;
        if (medianCoverage_ > 0)
            for (uint32_t u = 0; u < n; ++u) {
                rivalSingleCopy[u] = anchorable(u) && g_.nodes[u].coverage >= 0.5 * medianCoverage_ &&
                                     g_.nodes[u].coverage <= 1.5 * medianCoverage_;
                if (!rivalSingleCopy[u]) continue;
                const double len = static_cast<double>(g_.nodes[u].seq.size());
                rivalSingleBp += len;
                sumSq += len * len;
                ++singles;
            }
        for (const auto& v : sameFrags_) sameTotal += v.size();
        double farPairs = 0;
        if (rivalReady) {
            // A pair between two single-copy unitigs whose span already exceeds the longest
            // plausible fragment fits no route between them: chimeric. Each fragment is stored
            // under both of its unitigs; it is counted where the first key is the smaller one.
            for (const auto& kv : support_) {
                const uint32_t u = unitigOf(kv.first);
                if (!rivalSingleCopy[u]) continue;
                for (const auto& kv2 : kv.second) {
                    const uint32_t v = unitigOf(kv2.first);
                    if (v <= u || !rivalSingleCopy[v]) continue;
                    for (const int32_t span : kv2.second)
                        if (span > insert_.maxPlausible) farPairs += 1;
                }
            }
            const double area = (rivalSingleBp * rivalSingleBp - sumSq) / 2.0;
            rivalChimDensity = area > 0 ? (farPairs + 0.5) / area : 0.0;
            // Each fragment between two unitigs is stored once under each of them.
            rivalAnchored.assign(n, 0.0);
            for (const auto& kv : support_) {
                double here = 0;
                for (const auto& kv2 : kv.second) here += static_cast<double>(kv2.second.size());
                rivalAnchored[unitigOf(kv.first)] += here;
            }
            double onSingles = 0;
            for (uint32_t u = 0; u < n; ++u) {
                rivalAnchored[u] += 2.0 * static_cast<double>(sameFrags_[u].size());
                if (rivalSingleCopy[u]) onSingles += rivalAnchored[u];
            }
            rivalReadDensity = rivalSingleBp > 0 ? onSingles / rivalSingleBp : 0.0;
        }
        std::fprintf(stderr, "[rival-cal] loop=%d chain=%d ready=%d singleCopy=%zu singleCopyBp=%.0f sameUnitigFragments=%zu "
                     "chimericPairs=%.0f chimericDensity=%.4g anchoredReadsPerBp=%.4f alpha=%g minControls=%d slots=%zu\n",
                     loopMode, chainMode, rivalReady ? 1 : 0, singles, rivalSingleBp, sameTotal, farPairs, rivalChimDensity,
                     rivalReadDensity, rival::kAlpha, rival::kMinControls, rival::kControlSlots);
    }
    auto rivalNorm = [&](uint32_t u) {
        const double x = medianCoverage_ > 0 ? g_.nodes[u].coverage / medianCoverage_ : 1.0;
        return x > 0 ? x : 1.0;
    };
    auto rivalScale = [&](double coverage) { return medianCoverage_ > 0 ? std::min(1.0, coverage / medianCoverage_) : 1.0; };
    // The share of the reads lying on unitig u that the resolver anchored on it: reads anchored
    // on u over what the same number of bases shows on the single-copy controls, per copy of u.
    // At most 1; 0 for a unitig that holds no anchor. Both rules thin their expectations by it:
    // a pair can only be counted where both of its reads were anchored.
    auto anchorExposure = [&](uint32_t u) {
        const double bases = static_cast<double>(addedLen(orientedId(u, 0)));
        const double expected = rivalReadDensity * bases * std::max(1.0, rivalNorm(u));
        if (!(expected > 0) || u >= rivalAnchored.size()) return 0.0;
        return std::min(1.0, rivalAnchored[u] / expected);
    };

    // LR. One row per (nominating end, loop distance): the statistic does not change between rounds.
    struct LoopRow {
        uint64_t from = 0;
        int interLen = 0, period = 0;
        rival::LoopEvidence e;
        rival::LoopVerdict v;
    };
    std::vector<LoopRow> loopRows;
    std::map<std::pair<uint64_t, int>, int> loopIndex;
    long long lrEvals = 0, lrRemoved = 0, lrPickIsLoop = 0, lrJoins = 0;
    auto loopRivalRow = [&](uint64_t from, int interLen, uint64_t pickTerm, double pickPairs, double rivalPairs) -> int {
        const auto key = std::make_pair(from, interLen);
        const auto known = loopIndex.find(key);
        if (known != loopIndex.end()) return known->second;
        LoopRow row;
        row.from = from;
        row.interLen = interLen;
        const uint32_t U = unitigOf(from);
        const int lenU = static_cast<int>(g_.nodes[U].seq.size());
        row.period = lenU - (k_ - 1) + interLen;
        if (rivalReady && row.period > 0) {
            const int lo = insert_.minPlausible, hi = insert_.maxPlausible;
            row.e.wrap = rival::wrapCount(sameFrags_[U], row.period, lo, hi);
            std::vector<double> vals;
            for (const auto& slot : tandem::controlSlots(g_, rivalSingleCopy, static_cast<size_t>(row.period) + static_cast<size_t>(lenU),
                                                         rival::kControlSlots))
                vals.push_back(rival::virtualWrapCount(sameFrags_[slot.first], static_cast<int>(slot.second), lenU, row.period, lo, hi) /
                               rivalNorm(slot.first));
            rival::controlMoments(vals, row.e.lambda, row.e.shape);
            row.e.controls = static_cast<int>(vals.size());
            double noise = 0;
            for (uint32_t u = 0; u < n; ++u)
                if (rivalSingleCopy[u]) noise += rival::wrapNoiseCount(sameFrags_[u], lenU, row.period, lo, hi);
            row.e.nu = rivalSingleBp > 0 ? (noise + 0.5) * static_cast<double>(lenU) / rivalSingleBp : rival::kNoiseFloor;
            row.e.scale = rivalScale(g_.nodes[U].coverage);
            // The controls are single-copy unitigs, where every read anchors; U may anchor fewer.
            row.e.exposure = anchorExposure(U);
        }
        row.v = rival::decideLoop(row.e);
        const char* verdict = row.v.refuted ? "refuted" : "kept";
        std::fprintf(stderr,
            "[loop-rival] from=%u.%d U=%u lenU=%d interLen=%d P=%d pick=%u pickPairs=%.0f rivalPairs=%.0f wrap=%d lambda=%.2f "
            "shape=%.2f scale=%.3f exposure=%.3f nu=%.4f controls=%d posterior=%.5f verdict=%s reason=%s mode=%s\n",
            U, orientOf(from) == 0 ? 1 : 0, U, lenU, interLen, row.period, unitigOf(pickTerm), pickPairs, rivalPairs,
            row.e.wrap, row.e.lambda, row.e.shape, row.e.scale, row.e.exposure, row.e.nu, row.e.controls, row.v.posterior, verdict,
            row.v.reason, loopMode == 1 ? "decide" : "audit");
        if (ledgerOn) {
            char why[256], split[192];
            std::snprintf(why, sizeof why, "loop_rival:%s;mode=%s;U=%u;P=%d;posterior=%.5f", row.v.reason,
                          loopMode == 1 ? "decide" : "audit", U, row.period, row.v.posterior);
            std::snprintf(split, sizeof split, "wrap=%d;lambda=%.2f;shape=%.2f;scale=%.3f;exposure=%.3f;nu=%.4f;controls=%d",
                          row.e.wrap, row.e.lambda, row.e.shape, row.e.scale, row.e.exposure, row.e.nu, row.e.controls);
            ledgerJoin("loop_rival", U, orientOf(from) == 0 ? 1 : 0, unitigOf(pickTerm), orientOf(pickTerm) == 0 ? 0 : 1,
                       pickPairs, ledger::kNA, U, rivalPairs, row.e.wrap, split, row.v.refuted ? "refute" : "keep", why);
        }
        loopRows.push_back(row);
        loopIndex.emplace(key, static_cast<int>(loopRows.size()) - 1);
        return static_cast<int>(loopRows.size()) - 1;
    };

    // OL (TESSERACT_OWN_LOOP; rival_cert.h). What leads from a unitig to its own next copy is heard unless no copy is there.
    std::map<std::pair<uint32_t, int>, bool> ownCopies;
    double strayShare = 0, depthShape = 0;                    // of the molecules that thread out of single-copy unitigs, those that go another way than most
    const struct Forget { std::function<bool(uint32_t, int)>& f; ~Forget() { f = nullptr; } } forget{ownLoopStray_};
    if (ownLoop_ && rivalReady) {
        std::vector<double> depths;
        for (uint32_t u = 0; u < n; ++u) if (anchorable(u) && repeatThresholdOf(u) > 0) depths.push_back(g_.nodes[u].coverage * kRepeatMultiplier / repeatThresholdOf(u));
        depthShape = rival::relativeShape(depths);
        double all = 0, other = 0;
        for (const auto& port : threadPorts) {
            if (!rivalSingleCopy[unitigOf(port.first)] ||      // nor where a way leads back: that is the question
                std::any_of(port.second.begin(), port.second.end(), [&](const auto& e) { return ownRoute(threadEvidence.routes[e.first]); })) continue;
            std::vector<ReadThreadPath> ways;
            size_t most = 0;
            for (const auto& e : port.second) {
                ways.push_back(e.second ? reverseReadThreadPath(threadEvidence.routes[e.first].oriented) : threadEvidence.routes[e.first].oriented);
                if (threadEvidence.routes[e.first].fragments.size() > threadEvidence.routes[port.second[most].first].fragments.size()) most = ways.size() - 1;
            }
            for (size_t i = 0; i < ways.size(); ++i) {        // a way that only ends sooner is the same one
                const double m = static_cast<double>(threadEvidence.routes[port.second[i].first].fragments.size());
                all += m;
                if (!std::equal(ways[i].begin(), ways[i].begin() + static_cast<long>(std::min(ways[i].size(), ways[most].size())), ways[most].begin())) other += m;
            }
        }
        strayShare = (other + 0.5) / (all + 1);
        ownLoopStray_ = [&](uint32_t U, int interLen) {
            const std::lock_guard<std::mutex> hold(ownLoopLock_);
            const auto known = ownCopies.find({U, interLen});
            if (known != ownCopies.end()) return known->second;
            const int lenU = static_cast<int>(g_.nodes[U].seq.size()), period = lenU - (k_ - 1) + interLen, lo = insert_.minPlausible, hi = insert_.maxPlausible;
            rival::OwnCopyEvidence e;
            double leave = 0;                                 // molecules that thread out of U, to anywhere
            for (const auto& r : threadEvidence.routes) {
                const bool own = ownRoute(r) && unitigOf(r.oriented.front()) == U;
                if (own && betweenEnds(r.oriented) == interLen) e.reads.seen += static_cast<double>(r.fragments.size());
                if (unitigOf(r.oriented.front()) == U || unitigOf(r.oriented.back()) == U) leave += static_cast<double>(r.fragments.size());
            }
            std::vector<double> wraps, threads;
            for (const auto& slot : tandem::controlSlots(g_, rivalSingleCopy, static_cast<size_t>(period) + static_cast<size_t>(lenU), rival::kControlSlots)) {
                const auto& f = sameFrags_[slot.first];
                const int y = static_cast<int>(slot.second);
                wraps.push_back(rival::virtualWrapCount(f, y, lenU, period, lo, hi) / rivalNorm(slot.first));
                threads.push_back(rival::virtualThreadCount(f, y, lenU, k_ - 1, period, std::min(31, k_), lo, hi) / rivalNorm(slot.first));
            }
            rival::controlMoments(wraps, e.pairs.lambda, e.pairs.shape);
            rival::controlMoments(threads, e.reads.lambda, e.reads.shape);
            e.controls = static_cast<int>(wraps.size());
            e.pairs.seen = rival::insideWrapCount(sameFrags_[U], lenU, period, lo, hi);
            e.pairs.lambda *= anchorExposure(U);
            double noise = 0;
            for (uint32_t u = 0; u < n; ++u) if (rivalSingleCopy[u]) noise += rival::wrapNoiseCount(sameFrags_[u], lenU, period, lo, hi);
            e.pairs.nu = (noise + 0.5) * static_cast<double>(lenU) / rivalSingleBp;
            e.reads.nu = strayShare * leave;
            e.depth = g_.nodes[U].coverage * kRepeatMultiplier / repeatThresholdOf(U);
            e.depthShape = depthShape;
            e.rate = rivalNorm(U);
            const rival::OwnCopyVerdict v = rival::decideOwnCopy(e);
            std::fprintf(stderr, "[own-copy] unitig=%u length=%d period=%d depth=%.2f/%.2f shape=%.2f pairs=%.0f expected=%.2f/%.2f strays=%.3g reads=%.0f expected=%.2f/%.2f strays=%.3g leave=%.0f share=%.3g controls=%d "
                         "none=%.4f verdict=%s\n", U, lenU, period, e.depth, e.rate, e.depthShape, e.pairs.seen, e.pairs.lambda, e.pairs.shape, e.pairs.nu, e.reads.seen, e.reads.lambda, e.reads.shape, e.reads.nu,
                         leave, strayShare, e.controls, v.posterior, v.none ? "strays" : "heard");
            return ownCopies[{U, interLen}] = v.none;
        };
        collectThreads(true);
    }

    // CR. One row per (nominating end, pick, rival, the two route distances, the arm): two routes
    // of equal length to the same terminal have arms of their own, and each needs its own verdict;
    // the arm also changes when the chains do.
    struct ChainRow {
        uint64_t from = 0, pick = 0, rival = 0;
        int interPick = 0, interRival = 0;
        uint32_t chain = UINT32_MAX;
        long offset = 0, offsetDiff = 0;
        std::string arm;
        double exposureFrom = 0, exposureRival = 0;   // the arm's anchor exposure in (c) and in (d)
        double expSource = 0, expPick = 0, expRivalEnd = 0;   // anchor exposure of `from`, tP and tQ
        rival::ChainEvidence e;
        rival::ChainVerdict v;
    };
    std::vector<ChainRow> chainRows;
    std::map<std::tuple<uint64_t, uint64_t, uint64_t, int, int, std::string>, int> chainIndex;
    long long crEvals = 0, crRemoved = 0, crJoins = 0;
    // Fragments with one read on each of two unitigs, in any orientation and at any span.
    auto pairsBetween = [&](uint32_t u, uint32_t v) {
        double pairs = 0;
        for (int ou = 0; ou < 2; ++ou) {
            const auto it = support_.find(orientedId(u, ou));
            if (it == support_.end()) continue;
            for (int ovr = 0; ovr < 2; ++ovr) {
                const auto jt = it->second.find(orientedId(v, ovr));
                if (jt != it->second.end()) pairs += static_cast<double>(jt->second.size());
            }
        }
        return pairs;
    };
    // The control count of two segment sets (read midpoints, relative to the end of `from`'s
    // territory) on the single-copy slots, and the noise two detached windows of that size show.
    // `armLeft` / `armRight` (one entry per interval of that side, or null) are the anchor
    // exposures of an arm's unitigs: the control mean each interval contributes is thinned by
    // its unitig's exposure, and the thinned share of the whole is returned (1 with no arm side).
    // The gamma shape is the control slots' own: thinning does not change how the local rate varies.
    auto pairControl = [&](const std::vector<rival::Interval>& left, const std::vector<rival::Interval>& right,
                           rival::PairEvidence& pe, const std::vector<double>* armLeft = nullptr,
                           const std::vector<double>* armRight = nullptr) -> double {
        int lo = std::numeric_limits<int>::max(), hi = std::numeric_limits<int>::min();
        double areaL = 0, areaR = 0;
        for (const rival::Interval& i : left) { lo = std::min(lo, i.lo); hi = std::max(hi, i.hi); areaL += i.hi - i.lo; }
        for (const rival::Interval& i : right) { lo = std::min(lo, i.lo); hi = std::max(hi, i.hi); areaR += i.hi - i.lo; }
        pe.nu = std::max(rival::kNoiseFloor, rivalChimDensity * areaL * areaR);
        if (left.empty() || right.empty() || hi <= lo) return 0.0;
        const std::vector<rival::Interval>& armSide = armLeft ? left : right;
        const std::vector<double>* armExp = armLeft ? armLeft : armRight;
        std::vector<double> vals, perArm(armExp ? armSide.size() : 0, 0.0);
        for (const auto& slot : tandem::controlSlots(g_, rivalSingleCopy, static_cast<size_t>(hi - lo), rival::kControlSlots)) {
            const double norm = rivalNorm(slot.first);
            const int origin = static_cast<int>(slot.second) - lo;
            if (!armExp) {
                vals.push_back(rival::virtualPairCount(sameFrags_[slot.first], origin, left, right, insert_.minPlausible,
                                                       insert_.maxPlausible) / norm);
                continue;
            }
            double total = 0;
            for (size_t a = 0; a < armSide.size(); ++a) {
                const std::vector<rival::Interval> one = {armSide[a]};
                const double c = rival::virtualPairCount(sameFrags_[slot.first], origin, armLeft ? one : left, armLeft ? right : one,
                                                         insert_.minPlausible, insert_.maxPlausible) / norm;
                perArm[a] += c;
                total += c;
            }
            vals.push_back(total);
        }
        rival::controlMoments(vals, pe.lambda, pe.shape);
        pe.controls = static_cast<int>(vals.size());
        if (!armExp) return 1.0;
        double all = 0, seen = 0;
        for (size_t a = 0; a < perArm.size(); ++a) {
            all += perArm[a];
            seen += perArm[a] * (a < armExp->size() ? (*armExp)[a] : 0.0);
        }
        return all > 0 ? seen / all : 0.0;
    };
    // -1 when the rival is not a chain rival of the pick (the trigger): the pick's terminal must
    // be the end of its chain that faces `from`, the rival's terminal another member of that
    // chain met in the same direction of travel, and the rival's route distance the pick's plus
    // the chain's own offset between the two.
    auto chainRivalRow = [&](uint32_t c, uint64_t from, const std::vector<uint64_t>& routeP,
                             const std::vector<uint64_t>& routeQ, double pickPairs, double rivalPairs) -> int {
        const uint64_t tP = routeP.back(), tQ = routeQ.back();
        const uint32_t uP = unitigOf(tP), uQ = unitigOf(tQ), uF = unitigOf(from);
        const uint32_t cb = ownerChain[uP];
        if (cb == UINT32_MAX || cb == c || uQ == uP || ownerChain[uQ] != cb) return -1;
        const std::vector<uint64_t>& other = chains[cb];
        const size_t jp = ownerPos[uP], jq = ownerPos[uQ];
        const int dir = rival::chainTrigger(c, cb, ownerChain[uQ], other, jp, jq, tP, tQ);
        if (dir == 0) return -1;   // not a chain rival (rival_cert.h)
        const int interP = interLenOf(routeP), interQ = interLenOf(routeQ);
        long offset = 0;
        std::vector<uint32_t> onChain;   // the unitigs of the chain from tP to tQ, both included
        for (size_t j = jp; j != jq; j = dir == 1 ? j + 1 : j - 1) {
            offset += static_cast<long>(addedLen(other[j]));
            onChain.push_back(unitigOf(other[j]));
            if (offset > static_cast<long>(interQ) + static_cast<long>(reach) + 1000) return -1;   // far past any identity
        }
        onChain.push_back(uQ);
        long diff = 0;
        if (!rival::offsetIdentity(interQ, interP, offset, &diff)) return -1;
        ChainRow row;
        row.from = from; row.pick = tP; row.rival = tQ;
        row.interPick = interP; row.interRival = interQ;
        row.chain = cb; row.offset = offset; row.offsetDiff = diff;
        // The alternative arm: the unitigs of the rival's route that are neither on the pick's
        // route nor in the chain, as midpoint intervals behind the end of `from`.
        std::vector<rival::Interval> arm;
        std::vector<double> armExposure;     // per interval of `arm`: anchorExposure() of its unitig
        std::vector<uint32_t> armUnitigs;
        double armReads = 0;
        int at = 0;
        for (size_t j = 0; j + 1 < routeQ.size(); ++j) {
            const uint32_t u = unitigOf(routeQ[j]);
            const int len = static_cast<int>(addedLen(routeQ[j]));
            bool shared = u == uF || u == uP || ownerChain[u] == cb ||
                          std::find(onChain.begin(), onChain.end(), u) != onChain.end();
            for (size_t q = 0; q + 1 < routeP.size() && !shared; ++q) shared = unitigOf(routeP[q]) == u;
            if (!shared) {
                arm.push_back({at, at + len});
                armExposure.push_back(rivalReady ? anchorExposure(u) : 0.0);
                if (std::find(armUnitigs.begin(), armUnitigs.end(), u) == armUnitigs.end()) {
                    armUnitigs.push_back(u);
                    if (u < rivalAnchored.size()) armReads += rivalAnchored[u];
                    row.arm += (row.arm.empty() ? "" : ",") + std::to_string(u);
                }
            }
            at += len;
        }
        // The arm is part of the key: a parallel route of the same length is another row.
        const auto key = std::make_tuple(from, tP, tQ, interP, interQ, row.arm);
        const auto known = chainIndex.find(key);
        if (known != chainIndex.end()) return known->second;
        rival::ChainEvidence& e = row.e;
        e.pickSingleCopy = uP < rivalSingleCopy.size() && rivalSingleCopy[uP];
        e.hasArm = !arm.empty();
        if (rivalReady) {
            const int reachI = static_cast<int>(reach);
            const std::vector<rival::Interval> fromTail = {{-std::min(static_cast<int>(addedLen(from)), reachI), 0}};
            e.pick.n = scoreCandidate(from, tP, interP);
            pairControl(fromTail, {{interP, interP + std::min(static_cast<int>(addedLen(tP)), reachI)}}, e.pick);
            // Every count is thinned by the anchor exposure of each unitig it rests on, the
            // two ends as well as the arm.
            row.expSource = anchorExposure(uF);
            row.expPick = anchorExposure(uP);
            row.expRivalEnd = anchorExposure(uQ);
            e.pick.scale = rivalScale(std::min(g_.nodes[uF].coverage, g_.nodes[uP].coverage)) * row.expSource * row.expPick;
            if (e.hasArm) {
                for (const uint32_t u : armUnitigs) {
                    e.armFrom.n += pairsBetween(uF, u);
                    e.armRival.n += pairsBetween(u, uQ);
                }
                // The expectation under "adjacent" is what the arm's anchored reads could show.
                row.exposureFrom = pairControl(fromTail, arm, e.armFrom, nullptr, &armExposure);
                e.armFrom.scale = rivalScale(g_.nodes[uF].coverage) * row.exposureFrom * row.expSource;
                row.exposureRival = pairControl(arm, {{interQ, interQ + std::min(static_cast<int>(addedLen(tQ)), reachI)}},
                                                e.armRival, &armExposure, nullptr);
                e.armRival.scale = rivalScale(g_.nodes[uQ].coverage) * row.exposureRival * row.expRivalEnd;
            }
        }
        row.v = rival::decideChain(e);
        const char* verdict = row.v.subsumed ? "subsumed" : "kept";
        std::fprintf(stderr,
            "[chain-rival] from=%u.%d pick=%u rival=%u chain=%u interPick=%d interRival=%d offset=%ld offsetDiff=%ld arm=%s "
            "pickSingleCopy=%d pickPairs=%.0f rivalPairs=%.0f nP=%.0f lambdaP=%.2f shapeP=%.2f scaleP=%.3f pAdjacent=%.5f "
            "armReads=%.0f nAlt=%.0f lambdaAlt=%.2f shapeAlt=%.2f exposureAlt=%.3f scaleAlt=%.3f nuAlt=%.4f pDetached=%.5f "
            "nAltRival=%.0f lambdaAltRival=%.2f shapeAltRival=%.2f exposureAltRival=%.3f scaleAltRival=%.3f nuAltRival=%.4f "
            "pDetachedRival=%.5f exposureSource=%.3f exposurePick=%.3f exposureRivalEnd=%.3f pJoint=%.5f controls=%d "
            "verdict=%s reason=%s mode=%s\n",
            uF, orientOf(from) == 0 ? 1 : 0, uP, uQ, cb, interP, interQ, offset, diff, row.arm.empty() ? "-" : row.arm.c_str(),
            e.pickSingleCopy ? 1 : 0, pickPairs, rivalPairs, e.pick.n, e.pick.lambda, e.pick.shape, e.pick.scale, row.v.pPick,
            armReads, e.armFrom.n, e.armFrom.lambda, e.armFrom.shape, row.exposureFrom, e.armFrom.scale, e.armFrom.nu,
            row.v.pArmFrom, e.armRival.n, e.armRival.lambda, e.armRival.shape, row.exposureRival, e.armRival.scale,
            e.armRival.nu, row.v.pArmRival, row.expSource, row.expPick, row.expRivalEnd, row.v.pJoint,
            std::min(e.pick.controls, std::min(e.armFrom.controls, e.armRival.controls)), verdict, row.v.reason,
            chainMode == 1 ? "decide" : "audit");
        if (ledgerOn) {
            char why[288], split[256];
            std::snprintf(why, sizeof why, "chain_rival:%s;mode=%s;chain_offset=%ld;offset_diff=%ld;p_adjacent=%.5f;"
                          "p_detached=%.5f;p_detached_rival=%.5f;p_joint=%.5f", row.v.reason, chainMode == 1 ? "decide" : "audit",
                          offset, diff, row.v.pPick, row.v.pArmFrom, row.v.pArmRival, row.v.pJoint);
            std::snprintf(split, sizeof split, "arm=%s;nP=%.0f/%.2f;nAlt=%.0f/%.2f;nAltRival=%.0f/%.2f;single_copy=%d",
                          row.arm.empty() ? "-" : row.arm.c_str(), e.pick.n, e.pick.lambda * e.pick.scale, e.armFrom.n,
                          e.armFrom.lambda * e.armFrom.scale, e.armRival.n, e.armRival.lambda * e.armRival.scale,
                          e.pickSingleCopy ? 1 : 0);
            ledgerJoin("chain_rival", uF, orientOf(from) == 0 ? 1 : 0, uP, orientOf(tP) == 0 ? 0 : 1, pickPairs, ledger::kNA,
                       uQ, rivalPairs, -1, split, row.v.subsumed ? "subsume" : "keep", why);
        }
        chainRows.push_back(row);
        chainIndex.emplace(key, static_cast<int>(chainRows.size()) - 1);
        return static_cast<int>(chainRows.size()) - 1;
    };
    // ---- end R2 setup ------------------------------------------------------------------------

    auto bestContinuation = [&](uint32_t c, int end) {
        Cont result;
        const std::vector<uint64_t>& ch = chains[c];
        if (ch.empty()) return result;

        // Orient the chain so the end under consideration is the tail.
        std::vector<uint64_t> tailFirst;
        if (end == 1) tailFirst.assign(ch.begin(), ch.end());
        else {
            tailFirst.reserve(ch.size());
            for (size_t i = ch.size(); i-- > 0;) tailFirst.push_back(flip(ch[i]));
        }

        // Distance from the far edge of each member to the chain boundary.
        std::vector<size_t> distToEnd(tailFirst.size(), 0);
        size_t acc = 0;
        for (size_t i = tailFirst.size(); i-- > 0;) {
            distToEnd[i] = acc;
            acc += addedLen(tailFirst[i]);
        }

        std::vector<std::vector<uint64_t>> cands;
        EnumTrunc trunc;
        EnumLoops loops;
        enumerate(tailFirst.back(), cands, &trunc, &loops);
        ++dbgEvals;
        if (trunc.any()) {
            ++trSides;
            if (trunc.budget) ++trBudget;
            if (trunc.maxNodes) ++trMaxNodes;
            if (trunc.cap) ++trCap;
            if (cands.size() == 1) ++trLone;
        }
        if (!loops.prefix.empty()) ++rvPrunedSides;
        if (cands.empty()) { ++dbgNoCand; return result; }

        double best = -1, second = -1;
        size_t pick = 0;
        std::vector<double> scores(cands.size(), 0.0);
        for (size_t i = 0; i < cands.size(); ++i) {
            int interLen = 0;
            for (size_t j = 0; j + 1 < cands[i].size(); ++j) {
                interLen += static_cast<int>(g_.nodes[unitigOf(cands[i][j])].seq.size()) - (k_ - 1);
            }
            const uint64_t terminal = cands[i].back();
            double sc = 0;
            for (size_t m = tailFirst.size(); m-- > 0;) {
                if (static_cast<double>(distToEnd[m]) > reach) break;
                sc += scoreCandidate(tailFirst[m], terminal,
                                     interLen + static_cast<int>(distToEnd[m]));
            }
            scores[i] = sc;
            if (sc > best) { second = best; best = sc; pick = i; }
            else if (sc > second) second = sc;
        }

        // The per-source rows are needed by the shared-repeat rule and, report-only, by the
        // join ledger (M10); the ledger alone never changes a score or a counter.
        const bool scoreBySource = excludeSharedRepeatSupport || auditSharedRepeatSupport || rrVoterRules;
        std::vector<uint64_t> destinations;
        std::vector<detail::BranchEvidence> evidence;
        std::vector<bool> sharedSource;
        detail::VoterOutcome voter;
        bool haveVoter = false;
        std::vector<detail::Voter> voterState;   // WP-R part B: per evidence row, why it does not vote
        if (scoreBySource || ledgerOn) {
            for (const auto& candidate : cands) destinations.push_back(candidate.back());
            // WP-R part B. Minimum depth over the chain members from m to the chain end, and over
            // each route's interior and destination: the "path-minimum local coverage" the
            // expectation is taken at (SPAdes' uneven-depth variant).
            std::vector<double> chainMinCov;
            std::vector<double> routeMinCov;
            std::vector<char> silentMember;
            if (rrVoterRules && pairModelOn) {
                chainMinCov.assign(tailFirst.size(), std::numeric_limits<double>::max());
                double run = std::numeric_limits<double>::max();
                for (size_t m = tailFirst.size(); m-- > 0;) {
                    run = std::min(run, g_.nodes[unitigOf(tailFirst[m])].coverage);
                    chainMinCov[m] = run;
                }
                routeMinCov.assign(cands.size(), std::numeric_limits<double>::max());
                for (size_t i = 0; i < cands.size(); ++i)
                    for (const uint64_t o : cands[i]) routeMinCov[i] = std::min(routeMinCov[i], g_.nodes[unitigOf(o)].coverage);
            }
            if (rules.spadesRrTrivialSuffix) {
                // Junction ahead of each member: how many unitigs enter it, and whether they are
                // the parallel arms of one bubble. Only the in-reach members are looked at.
                auto exitSet = [&](uint64_t o) {
                    std::vector<uint64_t> out;
                    for (const Link& l : g_.exits(unitigOf(o), orientOf(o)))
                        if (!g_.nodes[l.to].deleted) out.push_back(orientedId(l.to, UnitigGraph::enterOrient(l)));
                    ::steady::sort(out.begin(), out.end());
                    return out;
                };
                auto predSet = [&](uint64_t o) {   // the unitigs that enter oriented node o
                    std::vector<uint64_t> out;
                    for (const Link& l : g_.exits(unitigOf(o), 1 - orientOf(o)))
                        if (!g_.nodes[l.to].deleted) out.push_back(flip(orientedId(l.to, UnitigGraph::enterOrient(l))));
                    ::steady::sort(out.begin(), out.end());
                    return out;
                };
                std::vector<int> entering(tailFirst.size(), 2);
                std::vector<char> simple(tailFirst.size(), 0);
                for (size_t m = tailFirst.size(); m-- > 0;) {
                    if (static_cast<double>(distToEnd[m]) > reach) break;
                    const std::vector<uint64_t> ahead = exitSet(tailFirst[m]);
                    std::vector<uint64_t> enter;
                    for (const uint64_t x : ahead) {
                        const std::vector<uint64_t> p = predSet(x);
                        enter.insert(enter.end(), p.begin(), p.end());
                    }
                    ::steady::sort(enter.begin(), enter.end());
                    enter.erase(std::unique(enter.begin(), enter.end()), enter.end());
                    entering[m] = static_cast<int>(enter.size());
                    if (enter.size() > 1) {
                        const std::vector<uint64_t> mine = predSet(tailFirst[m]);
                        bool parallel = true;
                        for (const uint64_t q : enter)
                            if (predSet(q) != mine || exitSet(q) != ahead) { parallel = false; break; }
                        simple[m] = parallel ? 1 : 0;
                    }
                }
                silentMember = detail::trivialSuffix(entering, simple);
                // Every in-reach member silenced would leave the end with no voter at all: the
                // release evidence then stays as it is rather than falling to the fallbacks.
                bool anyVoice = false;
                for (size_t m = tailFirst.size(); m-- > 0;) {
                    if (static_cast<double>(distToEnd[m]) > reach) break;
                    if (!(m < silentMember.size() && silentMember[m])) { anyVoice = true; break; }
                }
                if (!anyVoice) std::fill(silentMember.begin(), silentMember.end(), static_cast<char>(0));
            }
            for (size_t m = tailFirst.size(); m-- > 0;) {
                if (static_cast<double>(distToEnd[m]) > reach) break;
                detail::BranchEvidence row;
                row.source = tailFirst[m];
                if (m < silentMember.size() && silentMember[m]) row.silent = true;
                row.repeat = isRepeat(unitigOf(tailFirst[m]));
                if (crossSourceExclusion && !row.repeat && crossNode(unitigOf(tailFirst[m]))) {
                    row.repeat = true;
                    if (scoreBySource) ++dbgCrossSources;
                }
                for (size_t i = 0; i < cands.size(); ++i) {
                    row.scores.push_back(scoreCandidate(tailFirst[m], destinations[i],
                        interLenOf(cands[i]) + static_cast<int>(distToEnd[m])));
                    if (rrVoterRules && pairModelOn) {
                        const double cov = std::min(chainMinCov[m], routeMinCov[i]);
                        row.expected.push_back(expectedBetween(unitigOf(tailFirst[m]), unitigOf(destinations[i]),
                            interLenOf(cands[i]) + static_cast<int>(distToEnd[m]), cov));
                    }
                }
                evidence.push_back(std::move(row));
            }
            if (rrVoterRules) {
                // the port specification 5.14 rules 22-25: which sources vote, and what "supports" means.
                detail::VoterRules vr;
                vr.excludeShared = excludeSharedRepeatSupport;
                vr.liveOnly = crossSourceExclusion;
                vr.ambiguousAll = rules.spadesRrAmbiguousAll;
                vr.reachAll = rules.spadesRrReachAll;
                vr.supportRatio = rules.spadesRrSupportRatio;
                voter = detail::applyVoterRules(destinations, evidence, vr);
                haveVoter = true;
                voterState = voter.state;
                if (voter.distinctDestinations >= 2) {
                    ++rrEvals;
                    for (const detail::Voter st : voter.state) {
                        if (st == detail::Voter::TrivialSuffix) ++rrSilenced;
                        else if (st == detail::Voter::OutOfReach) ++rrOutOfReach;
                        else if (st == detail::Voter::Shared) ++rrShared;
                    }
                }
            }
            if (ledgerOn && (excludeSharedRepeatSupport || haveVoter)) {
                if (haveVoter) {
                    sharedSource.assign(evidence.size(), false);
                    for (size_t m = 0; m < evidence.size(); ++m) sharedSource[m] = voter.state[m] == detail::Voter::Shared;
                } else {
                    sharedSource = detail::sharedRepeatSources(destinations, evidence, crossSourceExclusion);
                }
            }
        }
        if (scoreBySource) {
            // Compare a source's support across distinct destinations before
            // summing it into a branch score. This follows SPAdes' exclusion
            // of common history evidence, restricted here to collapsed repeats
            // so distinctive low-depth anchor support remains unchanged.
            const std::vector<double> adjusted = haveVoter
                ? voter.scores
                : detail::distinctiveBranchScores(destinations, evidence, crossSourceExclusion);
            if (auditSharedRepeatSupport || joinTrace_) {
                const auto shared = detail::sharedRepeatSources(destinations, evidence, crossSourceExclusion);
                for (size_t m = 0; m < evidence.size(); ++m) {
                    if (!shared[m]) continue;
                    std::fprintf(stderr,
                        "[sharedsupport] chain=%u end=%d source=%llu active=%d destinations=",
                        c, end, static_cast<unsigned long long>(evidence[m].source),
                        excludeSharedRepeatSupport ? 1 : 0);
                    for (size_t i = 0; i < cands.size(); ++i)
                        std::fprintf(stderr, "%s%llu:%.1f:%.1f", i ? "," : "",
                            static_cast<unsigned long long>(destinations[i]),
                            evidence[m].scores[i], adjusted[i]);
                    std::fprintf(stderr, "\n");
                }
            }
            if (excludeSharedRepeatSupport || haveVoter) {
                const double rawBest = best;
                const size_t rawPick = pick;
                scores = adjusted;
                best = second = -1.0;
                pick = 0;
                for (size_t i = 0; i < scores.size(); ++i) {
                    const double sc = scores[i];
                    if (sc > best) { second = best; best = sc; pick = i; }
                    else if (sc > second) second = sc;
                }
                // fix 14 counters only; no decision reads them.
                if (rawBest > 0 && best <= 0) ++dbgEsrsAllExcluded;
                if (pick != rawPick || ((rawBest >= linkBar) != (best >= linkBar))) ++dbgEsrsChanged;
            }
        }

        // R6 (TESSERACT_PAIR_BAR_LOCAL, default off). The bar of this chain end is the configured
        // floor, or a fraction of the pairs the picked continuation is expected to collect at the
        // local depth of its thinner flank and at its distance, whichever is larger; the
        // genome-wide term of the release bar is gone, so the bar only rises where the expectation
        // is high. Shadows the genome-wide linkBar for the rest of this evaluation.
        const double linkBar = [&]() {
            if (!rules.pairBarLocal || !pairModelOn) return linkBarGlobal;
            const uint32_t fromU = unitigOf(tailFirst.back());
            const uint32_t toU = unitigOf(cands[pick].back());
            const double cov = std::min(g_.nodes[fromU].coverage, g_.nodes[toU].coverage);
            const double expectedHere = expectedBetween(fromU, toU, interLenOf(cands[pick]), cov);
            const double local = detail::localPairBar(linkBarGlobal, expectedHere);
            ++pbEvals;
            if (local > linkBarGlobal) ++pbRaised;
            else if (local < linkBarGlobal) ++pbLowered;
            return local;
        }();

        // Gating this bar on whether the route passes through a repeat was
        // tried and does not work. The reasoning was sound -- every misassembly
        // the bar was introduced to stop was a relocation through a repeat, and
        // a continuation that reaches its destination through unique sequence
        // has no other copy to be confused with, so charging it the same bar
        // should buy nothing. Measured across eight isolates it bought a mean
        // +15,153 of NGA50 and four extra misassemblies, which is no better
        // than simply lowering the factor and is worse than leaving it alone.
        //
        // The reason is the proxy, not the idea: isRepeat is depth-only
        // (coverage > 1.6x median), and the unitigs that actually carry a
        // chimeric join through are frequently not flagged by it -- a long
        // repeat's unitig coverage is diluted, and a two-copy repeat with one
        // copy in a thin region never reaches the threshold. Identifying the
        // risky joins needs a structural signal rather than a depth one.

        // Retained, default-off negative experiment: require paired support
        // for a lone candidate routed through a repeat. The historical trace
        // counted 381 PROPOSALS, not accepted joins: its print preceded tie,
        // terminal, and mutual-choice checks. The claim that 25 unsupported
        // proposals caused accepted misjoins was therefore unwarranted; this
        // guard's measured output was unchanged. Actual arbitration now emits
        // [acceptedjoin], and terminal-repeat additions emit [prefixtrace].
        //
        // fix 21 (TESSERACT_FIX_TRUNC_GUARD, default off): a lone candidate is "the sole
        // way through" only when enumerate() discarded nothing. With a discarded rival
        // the side is contested by a route whose destination is unknown; counted, that
        // rival scores 0 (a budget-dropped route is longer than any fragment), so the
        // side needs the paired bar a contested side needs, and the fallbacks cannot
        // weigh a rival they never saw.
        // M10: record what this evaluation saw. `reason` is why it refused ("" when it
        // nominates). Reads the pick as it stands when called; ledger-only.
        auto audit = [&](const char* kind, const char* reason) {
            if (!ledgerOn) return;
            SideAudit& a = result.audit;
            a.has = true;
            a.kind = kind;
            a.reason = reason;
            a.to = cands[pick].back();
            a.pairs = scores[pick];
            a.hasRival = false;
            a.rivalPairs = ledger::kNA;
            size_t rivalIdx = cands.size();
            for (size_t i = 0; i < cands.size(); ++i) {
                if (cands[i].back() == a.to) continue;
                if (rivalIdx == cands.size() || scores[i] > scores[rivalIdx] ||
                    (scores[i] == scores[rivalIdx] && cands[i].back() < cands[rivalIdx].back())) rivalIdx = i;
            }
            if (rivalIdx != cands.size()) {
                a.hasRival = true;
                a.rival = cands[rivalIdx].back();
                a.rivalPairs = scores[rivalIdx];
            }
            a.split.clear();
            for (size_t m = 0; m < evidence.size(); ++m) {
                // Routes sharing a destination are one alternative: take the best-scored route.
                double forJoin = 0, forRival = 0;
                for (size_t i = 0; i < cands.size(); ++i) {
                    if (destinations[i] == a.to) forJoin = std::max(forJoin, evidence[m].scores[i]);
                    else if (a.hasRival && destinations[i] == a.rival) forRival = std::max(forRival, evidence[m].scores[i]);
                }
                if (!(forJoin > 0) && !(forRival > 0)) continue;
                char buf[112];
                const detail::Voter vs = m < voterState.size() ? voterState[m] : detail::Voter::Votes;
                std::snprintf(buf, sizeof buf, "%s%u%s:%.0f/%.0f%s%s", a.split.empty() ? "" : ";",
                              unitigOf(evidence[m].source), evidence[m].repeat ? "r" : "", forJoin, forRival,
                              m < sharedSource.size() && sharedSource[m] ? ":shared" : "",
                              vs == detail::Voter::TrivialSuffix ? ":silent" : vs == detail::Voter::OutOfReach ? ":unreach" : "");
                a.split += buf;
            }
        };
        const char* const sideKind = cands.size() == 1 ? "lone" : "pair";

        if (cands.size() == 1 && trunc.any() && best < linkBar) {
            ++trLoneBelowBar;
            if (fixTruncGuard) { ++trRefused; audit("lone", "lone_enumeration_truncated_below_link_bar"); return result; }
        }
        if (requireSupportSingle_ && cands.size() == 1 && best <= 0.0) {
            bool throughRepeat = false;
            for (size_t j = 0; j + 1 < cands[0].size(); ++j) {
                if (isRepeat(unitigOf(cands[0][j]))) { throughRepeat = true; break; }
            }
            if (throughRepeat) {
                ++dbgLoneRepeat;
                // (H33 housekeeping: the inline lambda that summed interLen here was
                // indented as if the for loop guarded its return; interLenOf computes the
                // same value.)
                if (joinTrace_)
                    std::fprintf(stderr, "[refused] from=%u dest=%u interLen=%d\n",
                                 unitigOf(tailFirst.back()), unitigOf(cands[0].back()),
                                 interLenOf(cands[0]));
                audit("lone", "lone_through_repeat_no_pairs");
                return result;
            }
        }
        // M3 (TESSERACT_LONE_EVIDENCE, default off). The release takes a lone candidate on any
        // support, zero pairs included: "the only way through" is a fact about the graph, and
        // after tip and bubble removal a missing rival is as often a removed one. With the rule
        // a lone candidate needs linkBar pairs, like a contested one; the side is then left to
        // the exact-read-thread fallback, so a join needs pairs or a thread on BOTH sides.
        if (rules.loneEvidence && cands.size() == 1 && !detail::loneCandidateSupported(best, linkBar)) {
            ++loneEvidenceRefused;
            audit("lone", "lone_below_link_bar");
            return result;
        }

        // Output-neutral JOIN_TRACE extension (option package): the chain and end a candidate
        // terminal would attach to, mirroring the terminal check below (-1 = no chain / mid-chain).
        auto termPort = [&](uint64_t term, long long& chainB, int& endB) {
            chainB = -1;
            endB = -1;
            const uint32_t tu2 = unitigOf(term);
            if (ownerChain[tu2] == UINT32_MAX) return;
            chainB = ownerChain[tu2];
            if (ownerChain[tu2] == c) return;
            const std::vector<uint64_t>& oth = chains[ownerChain[tu2]];
            const uint32_t jx = ownerPos[tu2];
            if (orientOf(oth[jx]) == orientOf(term) && jx == 0) endB = 0;
            else if (orientOf(oth[jx]) != orientOf(term) && jx + 1 == oth.size()) endB = 1;
        };
        // One [fallbackproposal] line per fallback decision, refused ones included: a refused
        // fallback returns before [jointrace] and would otherwise leave no record.
        auto fbTrace = [&](const char* type, int chosen, const char* outcome) {
            if (!joinTrace_) return;
            ++dbgFbTraced;
            if (outcome[0] == 'r') ++dbgFbTracedRefused;   // "refused_*"
            long long chainB = -1;
            int endB = -1;
            if (chosen < 0) {
                std::fprintf(stderr,
                    "[fallbackproposal] chain=%u end=%d from=%u cands=%zu best=%.1f second=%.1f "
                    "linkBar=%.2f type=%s dest=-1 destOrient=-1 destLen=0 destCov=0.0 interLen=-1 "
                    "destChain=-1 destEnd=-1 outcome=%s\n",
                    c, end, unitigOf(tailFirst.back()), cands.size(), best, second, linkBar,
                    type, outcome);
                return;
            }
            const uint64_t term = cands[static_cast<size_t>(chosen)].back();
            termPort(term, chainB, endB);
            std::fprintf(stderr,
                "[fallbackproposal] chain=%u end=%d from=%u cands=%zu best=%.1f second=%.1f "
                "linkBar=%.2f type=%s dest=%u destOrient=%d destLen=%zu destCov=%.1f interLen=%d "
                "destChain=%lld destEnd=%d outcome=%s\n",
                c, end, unitigOf(tailFirst.back()), cands.size(), best, second, linkBar, type,
                unitigOf(term), orientOf(term), g_.nodes[unitigOf(term)].seq.size(),
                g_.nodes[unitigOf(term)].coverage, interLenOf(cands[static_cast<size_t>(chosen)]),
                chainB, endB, outcome);
        };

        // TESSERACT_SPADES_RR_WEIGHT (the port specification rule 26, default off). On a contested end the
        // expectation-weighted share of the voting sources that support each destination
        // decides: the heaviest destination is taken iff its weight reaches kRrWeightThreshold
        // and no other reaches best / kRrPriorityCoeff. It replaces the pair bar, the fallbacks
        // and the tie ratio on this end; a refusal leaves the end open. With no expectation
        // (no insert window, or no voter that can reach) the release rules apply unchanged.
        bool rrDecided = false;
        if (rules.spadesRrWeight && haveVoter && pairModelOn && voter.distinctDestinations >= 2) {
            const detail::RrWeights w = detail::rrWeights(destinations, evidence, voter.state, rules.spadesRrSupportRatio);
            double ideal = 0;
            for (const double x : w.ideal) ideal += x;
            if (ideal > 0) {
                ++rrWeightEvals;
                if (!w.accepted) {
                    ++rrWeightRefused;
                    audit("pair", w.refusal);
                    return result;
                }
                const uint64_t winner = w.destination[static_cast<size_t>(w.best)];
                size_t chosen = cands.size();
                double chosenInterior = -1;
                for (size_t i = 0; i < cands.size(); ++i) {
                    if (destinations[i] != winner) continue;
                    double interior = std::numeric_limits<double>::max();   // no interior: the direct route
                    for (size_t j = 0; j + 1 < cands[i].size(); ++j)
                        interior = std::min(interior, g_.nodes[unitigOf(cands[i][j])].coverage);
                    if (chosen == cands.size() || scores[i] > scores[chosen] ||
                        (scores[i] == scores[chosen] && interior > chosenInterior)) {
                        chosen = i;
                        chosenInterior = interior;
                    }
                }
                // Resolver-10: among same-destination routes with equal pair scores the interior must
                // not be picked by coverage when R3 is on; linkage/depth decides, else it is unphased.
                if (chosen < cands.size() && jg.routeLinked && linkReady) {
                    std::vector<size_t> subset;
                    for (size_t i = 0; i < cands.size(); ++i)
                        if (destinations[i] == winner && scores[i] == scores[chosen]) subset.push_back(i);
                    if (subset.size() > 1) {
                        ++routeLinkedEvals;
                        bool byLinkage = false;
                        const int pickedByR3 = linkedRoutePick(tailFirst, cands, subset, &byLinkage);
                        if (pickedByR3 >= 0) {
                            chosen = static_cast<size_t>(pickedByR3);
                            result.r3Decided = true;
                            ++(byLinkage ? routeLinkedByLinkage : routeLinkedByDepth);
                        } else {
                            ++routeUnphased;
                            if (unphasedAtCore(cands, subset)) {
                                audit("pair", "route_unphased");
                                return result;
                            }
                        }
                    }
                }
                if (chosen < cands.size() && scores[chosen] < linkBar) {
                    // a single stray pair must not nominate: the release pair bar still applies
                    ++rrWeightRefused;
                    audit("pair", "rr_weight_below_link_bar");
                    return result;
                }
                if (chosen < cands.size()) {
                    pick = chosen;
                    best = scores[pick];
                    second = -1;
                    for (size_t i = 0; i < cands.size(); ++i)
                        if (destinations[i] != winner && scores[i] > second) second = scores[i];
                    rrDecided = true;
                    ++rrWeightAccepted;
                }
            }
        }

        // Whether the paired reads decided this, or coverage had to.
        bool byCoverage = false;
        if (cands.size() > 1 && best < linkBar && !rrDecided) {
            // No paired evidence to choose with -- which on a library whose
            // mates overlap is the normal case, not the exception. With a
            // ~230 bp fragment against ~190 bp reads only about 0.3% of pairs
            // land on two different unitigs, and once the permissive cutoff
            // connected the graph this became the single largest reason a chain
            // stops: on one panel isolate 616 chain ends had candidates and no
            // support, against 239 successful joins.
            //
            // Two things can still settle it. First, and much the commoner:
            // every candidate may end on the same unitig in the same
            // orientation, differing only in the route taken through the repeat
            // between. Then the destination is not in question at all and the
            // absent paired evidence was never needed -- only the arm is
            // uncertain, and interior coverage picks that. This is the same
            // reasoning the tie branch below already applies; it simply has to
            // apply before support is consulted, not only after.
            //
            // Failing that, coverage continuity: a chain running at 45x
            // continues into sequence at 45x, while a repeat it merely passes
            // through sits at a multiple of that.
            int chosen = -1;
            const char* fbType = "coverage";
            if (matchingAgrees(tailFirst.back(), cands[pick], cands[pick].back(),
                               interLenOf(cands[pick]))) {
                chosen = static_cast<int>(pick);
                fbType = "matching";
                ++dbgMatched;
                if (fallbackMatchingOnly) ++dbgFbmKept;
            } else if (fallbackMatchingOnly) {
                ++dbgFbmRefused;
                ++dbgLowSupport;
                if (joinTrace_) {   // what the withdrawn fallback would have picked (pure helpers)
                    const bool sd = allSameDestination(cands);
                    fbTrace(sd ? "samedest" : "coverage",
                            sd ? pickByInterior(cands) : pickByCoverage(tailFirst, cands),
                            "refused_matchingonly");
                }
                audit("pair", "below_link_bar_fallback_matching_only");
                return result;
            } else if (allSameDestination(cands)) {
                chosen = pickByInterior(cands);
                fbType = "samedest";
                if (jg.routeLinked && linkReady && cands.size() > 1) {
                    std::vector<size_t> all(cands.size());
                    std::iota(all.begin(), all.end(), size_t{0});
                    ++routeLinkedEvals;
                    bool byLinkage = false;
                    const int linked = linkedRoutePick(tailFirst, cands, all, &byLinkage);
                    if (linked >= 0) { chosen = linked; ++(byLinkage ? routeLinkedByLinkage : routeLinkedByDepth); }
                    else ++routeUnphased;
                }
            } else {
                chosen = pickByCoverage(tailFirst, cands);
            }
            if (chosen < 0) {
                fbTrace(fbType, chosen, "refused_nopick");
                ++dbgLowSupport;
                audit("pair", "below_link_bar_no_fallback_pick");
                return result;
            }
            // A short destination reached on fallback evidence is where our
            // misassemblies actually come from. Measured over 177 *S. aureus*
            // isolates, splitting every extensive misassembly by the length of
            // the SHORTER alignment block flanking its breakpoint:
            //
            //   shorter flank    model   base   SPAdes   excess     p
            //   < 2 kb             192    185      100      +92   1.9e-04
            //   2 - 20 kb          137    120      140       -3   0.74
            //   >= 20 kb            71     59       40      +31   3.3e-04
            //
            // The short class is identical in `base` and `model` (192 v 185,
            // 5/7, p=0.50), so it is not the organism model, and it is
            // significant even in the 29 isolates where SPAdes is the MORE
            // contiguous assembler (+11, 2/10, p=0.031), so it is not bought
            // contiguity either. 81% of those short blocks sit at a contig
            // terminus, their lengths cluster at IS-element scale, and the
            // sequence they belong to is a median 209 kb away -- a short
            // dispersed repeat appended from the wrong copy.
            //
            // Paired support that clears `linkBar` is not affected: this only
            // withdraws the three fallbacks when what they would append is both
            // short and unvouched. The cost in contiguity should be near zero,
            // because a sub-2 kb tail is not contiguity.
            if (minFallbackDest_ > 0) {
                const uint32_t destU = unitigOf(cands[static_cast<size_t>(chosen)].back());
                if (g_.nodes[destU].seq.size() < minFallbackDest_) {
                    fbTrace(fbType, chosen, "refused_shortdest");
                    ++dbgShortDest;
                    audit("pair", "below_link_bar_fallback_withdrawn");
                    return result;
                }
            }
            // Refuse a fallback whose route no read pair could have spanned.
            //
            // Measured: the <2 kb blocks flanking our excess misassemblies are dispersed
            // repeats with 5-7 copies in the reference, sitting at 6-10x median depth --
            // far ABOVE the 1.6x repeat guard, so they are not escaping it by dilution.
            // They sit in the INTERIOR of the route, between two unique flanks. On
            // one genome the interior is 1,063 bp against an insert window of 204+/-140,
            // so maxPlausible is 764: no pair can reach across it. Every candidate therefore
            // scores zero, `best < linkBar` holds, and the decision falls to the fallbacks --
            // which choose by coverage, with nothing to check themselves against.
            //
            // This is why the three threshold sweeps all came back empty. Raising `linkBar`
            // pushes MORE joins into the fallback path rather than fewer; `tieRatio` never
            // applies there at all; and the first version of this guard tested the
            // DESTINATION unitig's length, which is long unique sequence -- the repeat is
            // interior -- so it withdrew 2 joins out of 166.
            //
            // The test is structural, not depth-based, so the dilution that defeats
            // `isRepeat` does not defeat it: if the sequence between here and the
            // destination is longer than the library's longest plausible fragment, then no
            // paired evidence about this junction exists, and picking anyway is a guess.
            if (noUnspannedFallback_ && insert_.usable) {
                int interLenChosen = 0;
                const std::vector<uint64_t>& route = cands[static_cast<size_t>(chosen)];
                for (size_t j = 0; j + 1 < route.size(); ++j) {
                    interLenChosen += static_cast<int>(g_.nodes[unitigOf(route[j])].seq.size())
                                    - (k_ - 1);
                }
                if (interLenChosen > insert_.maxPlausible) {
                    fbTrace(fbType, chosen, "refused_unspanned");
                    ++dbgUnspanned;
                    audit("pair", "below_link_bar_fallback_unspanned");
                    return result;
                }
            }
            fbTrace(fbType, chosen, "proposed");
            pick = static_cast<size_t>(chosen);
            byCoverage = true;
            ++dbgCoverage;
        }

        // Candidate diagnostic only: the tie, terminal-end, and mutual-choice
        // checks below can still reject this proposal. Actual accepted joins are
        // recorded separately as [acceptedjoin] after arbitration.
        if (joinTrace_) {
            const uint32_t fromU = unitigOf(tailFirst.back());
            const uint32_t destU = unitigOf(cands[pick].back());
            int interLen = 0;
            for (size_t j = 0; j + 1 < cands[pick].size(); ++j)
                interLen += static_cast<int>(g_.nodes[unitigOf(cands[pick][j])].seq.size()) - (k_ - 1);
            double interDepth = 0; size_t interN = 0;
            for (size_t j = 0; j + 1 < cands[pick].size(); ++j) {
                interDepth += g_.nodes[unitigOf(cands[pick][j])].coverage; ++interN;
            }
            // Trailing fields (option package): chain, end, pick index and, per candidate,
            // terminal unitig:orient:score:interLen:destChain:destEnd.
            std::string candScores;
            for (size_t i = 0; i < cands.size(); ++i) {
                long long chainB = -1;
                int endB = -1;
                termPort(cands[i].back(), chainB, endB);
                char buf[160];
                std::snprintf(buf, sizeof(buf), "%s%u:%d:%.1f:%d:%lld:%d", i ? "," : "",
                              unitigOf(cands[i].back()), orientOf(cands[i].back()), scores[i],
                              interLenOf(cands[i]), chainB, endB);
                candScores += buf;
            }
            ++dbgJtExt;
            std::fprintf(stderr,
                "[jointrace] from=%u fromLen=%zu fromCov=%.1f dest=%u destLen=%zu destCov=%.1f "
                "cands=%zu best=%.1f second=%.1f interLen=%d interN=%zu interCov=%.1f "
                "byCov=%d med=%.1f maxPl=%d chain=%u end=%d pick=%zu candScores=%s\n",
                fromU, g_.nodes[fromU].seq.size(), g_.nodes[fromU].coverage,
                destU, g_.nodes[destU].seq.size(), g_.nodes[destU].coverage,
                cands.size(), best, second, interLen, interN,
                interN ? interDepth / interN : 0.0, byCoverage ? 1 : 0,
                medianCoverage_, insert_.usable ? insert_.maxPlausible : -1,
                c, end, pick, candScores.c_str());
        }

        // F1 (TESSERACT_TANDEM_CERT=1), a body long enough to anchor. The body and the exit of a
        // tandem locus are then both candidates of the entry flank, and the release scores them as
        // rivals: a near tie leaves the end open, and a clear win of the exit joins the flanks with
        // the body left out. At a locus certified at one copy they are consecutive, not rivals: the
        // certificate rules out the exit after the entry flank and the body after the body. When the
        // pick is a ruled-out candidate, or ties with one, the choice is made among the others
        // under the unchanged bar and tie ratio; if that does not give a clear pick, nothing changes.
        bool tandemPicked = false;
        if (tandemDecide && cands.size() > 1 && !byCoverage && !rrDecided) {
            std::vector<char> ruledOut(cands.size(), 0);
            bool any = false;
            uint32_t ruledR = UINT32_MAX;   // the locus whose certificate rules a candidate out
            for (size_t i = 0; i < cands.size(); ++i) {
                uint64_t refuted = 0;
                if (cands[i].size() < 2 || !tandemTable.refutedSuccessor(tailFirst.back(), cands[i][0], refuted) ||
                    cands[i][1] != refuted) continue;
                // A body too short to anchor is never a candidate: its array is spelled at the
                // revisit guard below, not chosen here.
                const tandem::LocusResult* lr = tandemTable.at(unitigOf(cands[i][0]));
                if (!lr || !anchorable(unitigOf(lr->locus.B))) continue;
                ruledOut[i] = 1;
                any = true;
                if (ruledR == UINT32_MAX) ruledR = unitigOf(cands[i][0]);
            }
            if (any) {
                bool tied = false;
                if (second > 0 && best < tieRatio_ * second)
                    for (size_t i = 0; i < cands.size() && !tied; ++i)
                        tied = scores[i] * tieRatio_ >= best && cands[i].back() != cands[pick].back();
                if (ruledOut[pick] || tied) {
                    double best2 = -1, second2 = -1;
                    size_t pick2 = cands.size();
                    for (size_t i = 0; i < cands.size(); ++i) {
                        if (ruledOut[i]) continue;
                        if (scores[i] > best2) { second2 = best2; best2 = scores[i]; pick2 = i; }
                        else if (scores[i] > second2) second2 = scores[i];
                    }
                    if (pick2 < cands.size() && best2 >= linkBar && !(second2 > 0 && best2 < tieRatio_ * second2)) {
                        ++(tied ? tcTieResolved : tcRedirected);
                        if (joinTrace_)
                            std::fprintf(stderr, "[tandem-pick] chain=%u end=%d from=%u was=%u now=%u tied=%d\n", c, end,
                                         unitigOf(tailFirst.back()), unitigOf(cands[pick].back()),
                                         unitigOf(cands[pick2].back()), tied ? 1 : 0);
                        pick = pick2;
                        best = best2;
                        second = second2;
                        tandemPicked = true;
                        result.tandemHook = tied ? 2 : 3;
                        result.tandemR = ruledR;
                    } else if (ruledOut[pick]) {
                        // The certificate rules the pick out, but no other candidate clears the bar
                        // on its own: F1 adds no refusal and no unsupported pick. Counted, so a run
                        // shows how often the release decision stands against a certificate.
                        ++tcRefutedKept;
                    }
                }
            }
        }

        // R2 (TESSERACT_LOOP_RIVAL, TESSERACT_CHAIN_RIVAL): a near tie with a rival that the pick's
        // own route explains. The rival is evaluated only where the release is about to refuse
        // (a rival within the tie ratio that ends somewhere else); in decide mode a refuted loop
        // rival and a subsumed chain rival lose their score (the pick's is never raised), and the
        // unchanged tie test below runs on what is left. The link bar was passed above; the revisit guard,
        // the terminal check and the mutual choice come after, as for any pick.
        if ((loopMode != 0 || chainMode != 0) && cands.size() > 1 && !byCoverage && !rrDecided && !tandemPicked &&
            best >= linkBar && second > 0 && best < tieRatio_ * second) {
            const uint64_t fromO = tailFirst.back();
            const uint64_t pickTerm = cands[pick].back();
            const double best0 = best;
            if (loopMode != 0 && pickTerm == fromO) ++lrPickIsLoop;   // the loop itself leads: left to the release
            // Each near-tied rival route gets its own verdict (a chain rival's row is keyed on
            // its arm). rival::applyCertificates() then takes a terminal out only when every
            // near-tied route to it is certified, and never raises the pick's score.
            std::vector<uint8_t> certified(cands.size(), 0), removed;
            std::vector<int> rowOf(cands.size(), -1);
            std::vector<uint8_t> isLoop(cands.size(), 0);
            std::vector<uint64_t> terminals(cands.size());
            bool any = false;
            for (size_t i = 0; i < cands.size(); ++i) terminals[i] = cands[i].back();
            for (size_t i = 0; i < cands.size(); ++i) {
                if (i == pick || cands[i].back() == pickTerm) continue;
                if (!(scores[i] > 0) || scores[i] * tieRatio_ < best0) continue;   // not a near-tied rival
                if (rival::loopTrigger(fromO, cands[i].back())) {
                    if (loopMode == 0) continue;
                    ++lrEvals;
                    const int rowIdx = loopRivalRow(fromO, interLenOf(cands[i]), pickTerm, best0, scores[i]);
                    if (loopMode != 1 || !loopRows[static_cast<size_t>(rowIdx)].v.refuted) continue;
                    certified[i] = 1;
                    isLoop[i] = 1;
                    rowOf[i] = rowIdx;
                    any = true;
                } else if (chainMode != 0) {
                    const int rowIdx = chainRivalRow(c, fromO, cands[pick], cands[i], best0, scores[i]);
                    if (rowIdx < 0) continue;
                    ++crEvals;
                    if (chainMode != 1 || !chainRows[static_cast<size_t>(rowIdx)].v.subsumed) continue;
                    certified[i] = 1;
                    rowOf[i] = rowIdx;
                    any = true;
                }
            }
            if (any) {
                double second2 = -1;
                const size_t gone = rival::applyCertificates(scores, terminals, pick, certified, tieRatio_, removed, second2);
                if (gone > 0) {
                    // One removal per terminal: parallel routes to it carry the same pairs.
                    std::vector<uint64_t> counted;
                    for (size_t i = 0; i < cands.size(); ++i) {
                        if (!removed[i]) continue;
                        if (isLoop[i]) result.loopRow = rowOf[i];
                        else result.chainRow = rowOf[i];
                        if (std::find(counted.begin(), counted.end(), terminals[i]) != counted.end()) continue;
                        counted.push_back(terminals[i]);
                        if (isLoop[i]) ++lrRemoved;
                        else ++crRemoved;
                    }
                    best = scores[pick];
                    second = second2;
                    if (joinTrace_)
                        std::fprintf(stderr, "[rival-pick] chain=%u end=%d from=%u pick=%u best=%.1f second=%.1f loopRow=%d chainRow=%d\n",
                                     c, end, unitigOf(fromO), unitigOf(pickTerm), best, second, result.loopRow, result.chainRow);
                }
            }
        }

        if (cands.size() > 1 && !byCoverage && !rrDecided && !tandemPicked) {
            bool tieExempt = false;   // L4 weak or XO1 nomination: skip the same-destination re-pick
            // A near tie means the repeat is genuinely unresolved; guessing
            // would manufacture a misassembly.
            if (second > 0 && best < tieRatio_ * second) {
                // Unless every near-tied path ends on the same unitig in the
                // same orientation. Then the destination is not in doubt at
                // all. The broad-window pair COUNTS can tie even when insert
                // lengths distinguish the interiors. Preserve the established
                // endpoint join; legacy behavior settles the route by coverage.
                // The default-off distance model below can use that otherwise
                // discarded information without changing endpoint support.
                const uint64_t bestTerm = cands[pick].back();
                bool sameDestination = true;
                for (size_t i = 0; i < cands.size(); ++i) {
                    if (scores[i] * tieRatio_ < best) continue;   // not near-tied
                    if (cands[i].back() != bestTerm) { sameDestination = false; break; }
                }
                if (!sameDestination) {
                    ++dbgTie;
                    dbgTieBest += static_cast<long long>(best);
                    dbgTieSecond += static_cast<long long>(second);
                    if (!oneSidedTie && !tieSingleExit) { audit("pair", "rival_within_tie_ratio"); return result; }
                    const uint64_t tailOid = tailFirst.back();
                    size_t liveExits = 0;
                    for (const Link& l : g_.exits(unitigOf(tailOid), orientOf(tailOid)))
                        if (!g_.nodes[l.to].deleted) ++liveExits;
                    const size_t lenA = acc + ov;
                    size_t lenB = 0;
                    const uint32_t cbw = ownerChain[unitigOf(cands[pick].back())];
                    if (cbw != UINT32_MAX) {
                        for (uint64_t o : chains[cbw]) lenB += addedLen(o);
                        lenB += ov;
                    }
                    const size_t shorter = std::min(lenA, lenB);
                    if (tieSingleExit && liveExits == 1 && shorter < tieSingleExitLong) {
                        tieExempt = true;
                        ++dbgSingleExit;
                    } else {
                    if (tieSingleExit && liveExits == 1) ++dbgSingleExitLong;
                    if (!oneSidedTie) { audit("pair", "rival_within_tie_ratio"); return result; }
                    // Weak nomination.  Refused when the shorter chain is >= the gate, except
                    // (L4 alone, XO1 off) at a single-exit end, which L4 never gated.
                    const bool gateExempt = liveExits < 2 && !tieSingleExit;
                    if (shorter >= oneSidedLongBp && !gateExempt) {
                        ++dbgWeakLongBranch;
                        audit("pair", "rival_within_tie_ratio_long_branching");
                        return result;
                    }
                    result.weak = true;
                    tieExempt = true;
                    ++dbgWeakNom;
                    }
                }
                if (!tieExempt) {
                // R3 (TESSERACT_ROUTE_LINKED, default off): the routes here all end on one unitig;
                // choose the arm by linkage to the entry, then depth agreement, never by the
                // coverage of the interior. Undecided: the endpoint join is kept and the interior reported as
                // unphased; only an interior that crosses a collapsed core refuses the end (R3(c)).
                bool routeLinkedChosen = false;
                if (jg.routeLinked && linkReady) {
                    std::vector<size_t> subset;
                    for (size_t i = 0; i < cands.size(); ++i)
                        if (scores[i] * tieRatio_ >= best) subset.push_back(i);
                    if (subset.size() > 1) {
                        ++routeLinkedEvals;
                        bool byLinkage = false;
                        const int chosen = linkedRoutePick(tailFirst, cands, subset, &byLinkage);
                        if (chosen >= 0) {
                            pick = static_cast<size_t>(chosen);
                            routeLinkedChosen = true;
                            result.r3Decided = true;
                            ++(byLinkage ? routeLinkedByLinkage : routeLinkedByDepth);
                            if (ledgerOn)
                                ledgerJoin("route", unitigOf(tailFirst.back()), orientOf(tailFirst.back()) == 0 ? 1 : 0,
                                             unitigOf(cands[pick].back()), orientOf(cands[pick].back()) == 0 ? 0 : 1,
                                             ledger::kNA, ledger::kNA, -1, ledger::kNA, -1, "", "accept",
                                             byLinkage ? "route_by_linked_arm" : "route_by_depth_agreement");
                        } else {
                            ++routeUnphased;
                            if (joinTrace_)
                                std::fprintf(stderr, "[unphased] chain=%u end=%d from=%u routes=%zu\n", c, end,
                                             unitigOf(tailFirst.back()), subset.size());
                            // R3(c): the endpoint join stays and the interior is unphased (the legacy pick
                            // below fills it); only at a collapsed core, where the arm decides which copy
                            // is joined, is the end refused. The ledger row says what is done.
                            const bool refuseAtCore = unphasedAtCore(cands, subset);
                            if (ledgerOn)
                                ledgerJoin("route", unitigOf(tailFirst.back()), orientOf(tailFirst.back()) == 0 ? 1 : 0,
                                             unitigOf(cands[pick].back()), orientOf(cands[pick].back()) == 0 ? 0 : 1,
                                             ledger::kNA, ledger::kNA, -1, ledger::kNA, -1, "",
                                             refuseAtCore ? "refuse" : "keep",
                                             refuseAtCore ? "interior_unphased_at_core" : "interior_unphased");
                            if (refuseAtCore) {
                                audit("pair", "route_unphased");
                                return result;
                            }
                        }
                    }
                }
                if (!routeLinkedChosen) {
                double bestInterior = -1.0;
                for (size_t i = 0; i < cands.size(); ++i) {
                    if (scores[i] * tieRatio_ < best) continue;
                    double minCov = std::numeric_limits<double>::max();
                    for (size_t j = 0; j + 1 < cands[i].size(); ++j) {
                        minCov = std::min(minCov, g_.nodes[unitigOf(cands[i][j])].coverage);
                    }
                    // A path with no interior is the most direct route.
                    if (cands[i].size() < 2) minCov = std::numeric_limits<double>::max();
                    if (minCov > bestInterior) { bestInterior = minCov; pick = i; }
                }
                }
                if (routeDistance_ && routeDensity_.usable && !routeLinkedChosen) {
                    // Endpoint nomination and its count score are settled above.
                    // Only distinguish near-tied routes to that SAME endpoint.
                    // Same-length routes remain one hypothesis, so duplicating
                    // an enumerated path cannot manufacture paired evidence.
                    std::vector<int> lengths;
                    for (size_t i = 0; i < cands.size(); ++i) {
                        if (scores[i] * tieRatio_ >= best) lengths.push_back(interLenOf(cands[i]));
                    }
                    ::steady::sort(lengths.begin(), lengths.end());
                    lengths.erase(std::unique(lengths.begin(), lengths.end()), lengths.end());
                    if (lengths.size() > 1) {
                        std::vector<int> spans;
                        std::vector<uint64_t> seenSources;
                        for (size_t m = tailFirst.size(); m-- > 0;) {
                            if (double(distToEnd[m]) > reach) break;
                            if (isRepeat(unitigOf(tailFirst[m])) ||
                                std::find(seenSources.begin(), seenSources.end(), tailFirst[m]) != seenSources.end())
                                continue;
                            seenSources.push_back(tailFirst[m]);
                            const auto source = support_.find(tailFirst[m]);
                            if (source == support_.end()) continue;
                            const auto target = source->second.find(bestTerm);
                            if (target == source->second.end()) continue;
                            for (int span : target->second) {
                                const int64_t adjusted = int64_t(span) + int64_t(distToEnd[m]);
                                if (adjusted >= std::numeric_limits<int>::min() &&
                                    adjusted <= std::numeric_limits<int>::max()) spans.push_back(int(adjusted));
                            }
                        }
                        std::vector<double> contrast;
                        // fix 31 (TESSERACT_FIX_ROUTE_ORDER, default off): support_ lists are
                        // merged in thread order, so the SAME multiset of spans arrives in a
                        // -t dependent order and the floating-point totals below differ in the
                        // last bits with the thread count. A canonical order makes them exact.
                        ++roDecisions;
                        if (fixRouteOrder) { ::steady::sort(spans.begin(), spans.end()); ++roSorted; }
                        const auto allocated = detail::routeDistanceAllocation(routeDensity_, spans, lengths, &contrast, linkBar);
                        if (joinTrace_) {
                            // Exact bits (%a): the [routedistance] line's %.6f hides -t differences.
                            std::fprintf(stderr, "[routeorder-trace] chain=%u end=%d sorted=%d pairs=%zu totals=",
                                         c, end, fixRouteOrder ? 1 : 0, spans.size());
                            for (size_t i = 0; i < allocated.size(); ++i)
                                std::fprintf(stderr, "%s%a", i ? "," : "", allocated[i]);
                            std::fprintf(stderr, " contrasts=");
                            for (size_t i = 0; i < contrast.size(); ++i)
                                std::fprintf(stderr, "%s%a", i ? "," : "", contrast[i]);
                            std::fprintf(stderr, "\n");
                        }
                        // The existing bar applies to distinguishing route mass,
                        // not common/flat pairs. Fractions are never rounded up:
                        // two near-certain pairs may need a third to clear bar2.
                        const int winner = detail::supportedRouteLength(allocated, contrast, tieRatio_, linkBar);
                        if (winner >= 0) {
                            const size_t legacy = pick;
                            double interior = -1;
                            for (size_t i = 0; i < cands.size(); ++i) {
                                if (scores[i] * tieRatio_ < best || interLenOf(cands[i]) != lengths[size_t(winner)]) continue;
                                double minCov = std::numeric_limits<double>::max();
                                for (size_t j = 0; j + 1 < cands[i].size(); ++j)
                                    minCov = std::min(minCov, g_.nodes[unitigOf(cands[i][j])].coverage);
                                if (minCov > interior) { interior = minCov; pick = i; }
                            }
                            if (pick != legacy) {
                                result.legacyConnector.assign(cands[legacy].begin(), cands[legacy].end() - 1);
                                result.distanceChanged = true;
                            }
                            if (joinTrace_) {
                                std::fprintf(stderr,
                                    "[routedistance] chain=%u end=%d target=%llu pairs=%zu oldLen=%d newLen=%d changed=%d allocations=",
                                    c, end, static_cast<unsigned long long>(bestTerm), spans.size(),
                                    interLenOf(cands[legacy]), interLenOf(cands[pick]), legacy != pick ? 1 : 0);
                                for (size_t i = 0; i < lengths.size(); ++i)
                                    std::fprintf(stderr, "%s%d:%.6f", i ? "," : "", lengths[i], allocated[i]);
                                std::fprintf(stderr, " contrasts=");
                                for (size_t i = 0; i < lengths.size(); ++i)
                                    std::fprintf(stderr, "%s%d:%.6f", i ? "," : "", lengths[i], contrast[i]);
                                std::fprintf(stderr, "\n");
                            }
                        }
                    }
                }
                }   // !tieExempt
            }
        }

        // fix 7 (TESSERACT_FIX_REVISIT_GUARD, default off). enumerate() never extends a frame to
        // a node it already holds, so every route through a tandem R -> body -> R carries ONE
        // copy of the unit, whatever the genome has. When the pick passes a node that its own
        // history could have looped back to, its copy number is 1 by construction, not by
        // evidence: QUAST finds whole tandem units missing (21 K2 local misassemblies at +1/2/3x
        // the loop length) and shorter ones as indels. The guard refuses such a pick; the end
        // stays open. The exact read-thread fallback can still nominate the join, because a
        // read thread may repeat a node and so carries the real copy number. (Deciding the
        // copy number from paired distances was prototyped and dropped: the distance model
        // was 24-129 bp off on real libraries.)
        if (!loops.prefix.empty()) {
            const std::vector<uint64_t>& route = cands[pick];
            bool onRoute = false;   // a loop entered with the pick's own history
            std::vector<size_t> loopIdxs;   // every pruned loop the pick passes (F4b judges each)
            for (size_t li = 0; li < loops.prefix.size(); ++li) {
                const auto& pre = loops.prefix[li];
                if (pre.size() < route.size() && std::equal(pre.begin(), pre.end(), route.begin())) {
                    onRoute = true;
                    loopIdxs.push_back(li);
                    if (!jg.loopDominance) break;
                }
            }
            if (onRoute) {
                ++rvPicked;
                bool loopCleared = false;
                // F1 (TESSERACT_TANDEM_CERT=1): the guard refuses because the copy number of the
                // loop was never measured. Where every loop the pick passes is a certified tandem
                // locus, it has been: the route is rebuilt with each body spelled its certified
                // number of times (A R (B R)^n E) and goes on to the terminal and mutual-choice
                // checks like any other pick. One loop without a certificate keeps the release
                // behaviour: F4b where it is on, the guard where it is on, the collapsed route
                // where both are off. The certificate is asked BEFORE F4b: F4b compares single-read
                // counts of the exit and of the loop-back, which are equal at a one-copy array, so
                // it would refuse (or, clearing the loop, keep the collapsed route) exactly where
                // the copy number has been measured.
                if (tandemDecide) {
                    std::vector<int> copiesAt(route.size(), -1);   // per route position: n of the loop at that node
                    uint32_t firstR = UINT32_MAX;
                    bool all = true;
                    for (size_t li = 0; li < loops.prefix.size() && all; ++li) {
                        const auto& pre = loops.prefix[li];
                        if (!(pre.size() < route.size() && std::equal(pre.begin(), pre.end(), route.begin()))) continue;
                        const size_t at = pre.size() - 1;
                        const uint64_t entry = at == 0 ? tailFirst.back() : route[at - 1];
                        const int nCopies = tandemTable.copies(entry, route[at], loops.bodyFirst[li], route[at + 1]);
                        if (nCopies < 0 || (copiesAt[at] >= 0 && copiesAt[at] != nCopies)) all = false;
                        else { copiesAt[at] = nCopies; if (firstR == UINT32_MAX) firstR = unitigOf(route[at]); }
                    }
                    if (all) {
                        std::vector<uint64_t> spelled;
                        for (size_t q = 0; q < route.size(); ++q) {
                            spelled.push_back(route[q]);
                            if (copiesAt[q] <= 0) continue;
                            const tandem::LocusResult* lr = tandemTable.at(unitigOf(route[q]));
                            const uint64_t body = route[q] == lr->locus.R ? lr->locus.B : flip(lr->locus.B);
                            for (int rep = 0; rep < copiesAt[q]; ++rep) { spelled.push_back(body); spelled.push_back(route[q]); }
                        }
                        if (joinTrace_) {
                            std::fprintf(stderr, "[tandem-route] chain=%u end=%d from=%u route=", c, end, unitigOf(tailFirst.back()));
                            for (size_t q = 0; q < spelled.size(); ++q)
                                std::fprintf(stderr, "%s%u", q ? "," : "", unitigOf(spelled[q]));
                            std::fprintf(stderr, "\n");
                        }
                        cands[pick] = std::move(spelled);   // `route` aliases cands[pick]: not read again
                        loopCleared = true;
                        ++tcGuardLifted;
                        result.tandemHook = 1;
                        result.tandemR = firstR;
                    } else {
                        ++tcGuardKept;
                    }
                }
                // F4b (TESSERACT_LOOP_DOMINANCE, default off): the pruned loop-back is a rival.
                // The chosen exit must dominate the loop's own exit in single-read counts; the
                // copy number is never guessed, so without read evidence the end stays open.
                // Resolver-7: the guard is lifted only when EVERY loop the route passes passes the
                // test; one loop without evidence leaves its copy number at 1 by construction.
                if (jg.loopDominance && !loopCleared) {
                    loopCleared = true;
                    for (const size_t loopIdx : loopIdxs) {
                    const uint64_t at = loops.prefix[loopIdx].back();
                    const uint64_t out = route[loops.prefix[loopIdx].size()];
                    const uint64_t body = loops.bodyFirst[loopIdx];
                    if (out != body) {
                        const auto cx = stepReads.find({at, out});
                        const auto cl = stepReads.find({at, body});
                        const double reads = cx == stepReads.end() ? 0.0 : static_cast<double>(cx->second);
                        const double loopReads = cl == stepReads.end() ? 0.0 : static_cast<double>(cl->second);
                        // The exit needs absolute support (>= max(linkBar, 3) reads) and a measured
                        // loop-back count: loop reads of 0 mean the copy number was never observed
                        // (routes only span anchorable endpoints), so the guard stays in force.
                        const double exitBar = std::max(linkBarGlobal, 3.0);
                        if (!(reads >= exitBar && loopReads > 0 && reads >= tieRatio_ * loopReads)) {
                            ++loopRefused;
                            if (joinTrace_)
                                std::fprintf(stderr, "[loop-rival] chain=%u end=%d at=%llu exit=%llu exitReads=%.0f loopReads=%.0f\n",
                                             c, end, static_cast<unsigned long long>(at),
                                             static_cast<unsigned long long>(out), reads, loopReads);
                            audit(sideKind, "loop_rival_not_dominated");
                            return result;
                        }
                        ++loopDominated;   // read evidence replaces the absolute copy-number guard
                    } else {
                        loopCleared = false;   // the route runs into this loop's body: nothing observed
                    }
                    }
                }
                if (fixRevisitGuard && !loopCleared) { ++rvRefused; audit(sideKind, "revisit_guard_tandem_copy_number"); return result; }
            }
        }

        // R8 (TESSERACT_DIRECT_REPEAT_GUARD, default off): a direct join across a repeat R must
        // not skip a segment x that is attached to R at both of its ends and nowhere else, when x
        // is about as deep as the entry arm: the join would delete it (SPAdes NODE_12, 8.4 kb at
        // 145x). The end stays open.
        if (jg.directRepeatGuard) {
            std::vector<uint32_t> routeUnitigs;
            routeUnitigs.push_back(unitigOf(tailFirst.back()));
            for (const uint64_t o : cands[pick]) routeUnitigs.push_back(unitigOf(o));
            const double entryDepth = chainDepth(tailFirst);
            for (const uint32_t r : routeUnitigs) {
                if (r == unitigOf(cands[pick].back())) continue;
                if (!(isRepeat(r) || topoCore(r))) continue;
                const uint32_t x = detail::skippedLoopSegment(g_, r, 0.7 * entryDepth, routeUnitigs);
                if (x == UINT32_MAX) continue;
                ++directRepeatRefused;
                if (joinTrace_)
                    std::fprintf(stderr, "[direct-repeat] chain=%u end=%d repeat=%u skipped=%u len=%zu cov=%.1f entryDepth=%.1f\n",
                                 c, end, r, x, g_.nodes[x].seq.size(), g_.nodes[x].coverage, entryDepth);
                audit(sideKind, "direct_repeat_skips_segment");
                return result;
            }
        }

        // The terminal has to be an *end* of its chain; landing in the middle
        // would mean cutting an already-supported contig in half.
        const uint64_t terminal = cands[pick].back();
        const uint32_t tu = unitigOf(terminal);
        const uint32_t cb = ownerChain[tu];
        if (cb == UINT32_MAX || cb == c) {
            audit(sideKind, cb == c ? "terminal_in_own_chain" : "terminal_in_no_chain");
            return result;
        }
        const std::vector<uint64_t>& other = chains[cb];
        const uint32_t j = ownerPos[tu];
        const int storedOrient = orientOf(other[j]);

        if (storedOrient == orientOf(terminal) && j == 0) result.endB = 0;
        else if (storedOrient != orientOf(terminal) && j + 1 == other.size()) result.endB = 1;
        else { ++dbgMidChain; audit(sideKind, "terminal_mid_chain"); return result; }
        ++dbgOk;
        audit(byCoverage ? "fallback" : sideKind, "");

        result.chainB = cb;
        result.connector.assign(cands[pick].begin(), cands[pick].end() - 1);
        result.score = best;
        result.decisive = (cands.size() == 1 && best >= linkBar) ||
                          (cands.size() > 1 && !byCoverage && second <= 0);
        result.ok = true;
        return result;
    };

    // M4 / M10: the pairs one chain end holds for `target` (reached over `targetInterLen`
    // interior bases) against every other destination the graph offers from that end, in total
    // and over the chain's unique members only. A member is unique when it is neither a repeat
    // nor a collapsed core by topology (crossNode): only its pairs are known to come from this
    // copy. Routes sharing a destination are one alternative (best-scored route).
    struct PortVotes {
        double forTarget = 0, uniqueForTarget = 0;
        bool hasRival = false;
        uint64_t rival = 0;
        double rivalPairs = 0;
        bool hasUniqueRival = false;
        uint64_t uniqueRival = 0;
        double uniqueRivalPairs = 0;
        std::string split;
    };
    auto portVotes = [&](uint32_t c, int end, uint64_t target, int targetInterLen) {
        PortVotes v;
        const std::vector<uint64_t>& ch = chains[c];
        std::vector<uint64_t> tailFirst;
        if (end == 1) tailFirst.assign(ch.begin(), ch.end());
        else {
            tailFirst.reserve(ch.size());
            for (size_t i = ch.size(); i-- > 0;) tailFirst.push_back(flip(ch[i]));
        }
        std::vector<size_t> distToEnd(tailFirst.size(), 0);
        size_t acc = 0;
        for (size_t i = tailFirst.size(); i-- > 0;) {
            distToEnd[i] = acc;
            acc += addedLen(tailFirst[i]);
        }
        std::vector<std::vector<uint64_t>> cands;
        enumerate(tailFirst.back(), cands);
        std::vector<uint64_t> dests;
        std::vector<std::vector<int>> destLens;
        for (const auto& cand : cands) {
            if (cand.back() == target) continue;
            size_t d = 0;
            while (d < dests.size() && dests[d] != cand.back()) ++d;
            if (d == dests.size()) { dests.push_back(cand.back()); destLens.emplace_back(); }
            destLens[d].push_back(interLenOf(cand));
        }
        struct Row { uint32_t unitig; bool unique; double forTarget; std::vector<double> forDest; };
        std::vector<Row> rows;
        std::vector<double> total(dests.size(), 0.0), uniq(dests.size(), 0.0);
        for (size_t m = tailFirst.size(); m-- > 0;) {
            if (static_cast<double>(distToEnd[m]) > reach) break;
            Row row;
            row.unitig = unitigOf(tailFirst[m]);
            row.unique = !isRepeat(row.unitig) && !crossNode(row.unitig);
            row.forTarget = scoreCandidate(tailFirst[m], target, targetInterLen + static_cast<int>(distToEnd[m]));
            v.forTarget += row.forTarget;
            if (row.unique) v.uniqueForTarget += row.forTarget;
            row.forDest.assign(dests.size(), 0.0);
            for (size_t d = 0; d < dests.size(); ++d) {
                for (int len : destLens[d])
                    row.forDest[d] = std::max(row.forDest[d],
                        scoreCandidate(tailFirst[m], dests[d], len + static_cast<int>(distToEnd[m])));
                total[d] += row.forDest[d];
                if (row.unique) uniq[d] += row.forDest[d];
            }
            rows.push_back(std::move(row));
        }
        size_t rivalIdx = dests.size(), uniqIdx = dests.size();
        for (size_t d = 0; d < dests.size(); ++d) {
            if (rivalIdx == dests.size() || total[d] > total[rivalIdx] ||
                (total[d] == total[rivalIdx] && dests[d] < dests[rivalIdx])) rivalIdx = d;
            if (uniqIdx == dests.size() || uniq[d] > uniq[uniqIdx] ||
                (uniq[d] == uniq[uniqIdx] && dests[d] < dests[uniqIdx])) uniqIdx = d;
        }
        if (rivalIdx != dests.size()) {
            v.hasRival = true;
            v.rival = dests[rivalIdx];
            v.rivalPairs = total[rivalIdx];
        }
        if (uniqIdx != dests.size()) {
            v.hasUniqueRival = true;
            v.uniqueRival = dests[uniqIdx];
            v.uniqueRivalPairs = uniq[uniqIdx];
        }
        if (ledgerOn) {
            for (const Row& row : rows) {
                const double forRival = v.hasRival ? row.forDest[rivalIdx] : 0.0;
                if (!(row.forTarget > 0) && !(forRival > 0)) continue;
                char buf[96];
                std::snprintf(buf, sizeof buf, "%s%u%s:%.0f/%.0f", v.split.empty() ? "" : ";", row.unitig,
                              row.unique ? "" : "r", row.forTarget, forRival);
                v.split += buf;
            }
        }
        return v;
    };
    // M4: mean read length, for the reads expected to thread a junction.
    const double meanReadLen = reads_.size() > 0
        ? static_cast<double>(reads_.totalBases()) / static_cast<double>(reads_.size()) : 0.0;

    // A separate fallback preserves every accepted legacy nomination. This
    // first experiment uses routes beginning at the actual chain port, without
    // inferring upstream history or skipping other anchorable chain members.
    auto exactThreadContinuation = [&](uint32_t c, int end) {
        Cont result;
        if (chains[c].empty()) return result;
        // M10: why the thread did not nominate (ledger-only).
        auto refuse = [&](const char* why) { if (ledgerOn) result.audit.threadReason = why; };
        const uint64_t source = end == 1 ? chains[c].back() : flip(chains[c].front());
        // gc-aware-repeat (TESSERACT_CROSS_SOURCE_EXCLUSION): a port on a unitig whose both ends
        // branch is a collapsed repeat by topology. "One observed route" out of it then measures
        // which copy's exit is threadable by a read -- the adjacent one -- not which copy this
        // chain is (E. coli library 2 NODE_140: 20 molecules thread the adjacent wrong exit, the right
        // exit is 185 bp further and gets none). No thread nomination from such a port.
        if (crossSourceExclusion && crossNode(unitigOf(source))) {
            ++dbgCrossThreadRefused;
            refuse("thread_port_collapsed_core");
            return result;
        }
        const auto found = threadPorts.find(source);
        if (found == threadPorts.end()) { refuse("no_thread"); return result; }
        // No count dominance rule: even a single contrary observed full route
        // means the short reads do not give a mutually consistent continuation.
        size_t pickedEntry = 0;
        if (found->second.size() != 1) {
            // F4a (TESSERACT_LOOP_DOMINANCE, default off): the absolute "one observed route" veto
            // gives way to dominance. The best route must have at least tieRatio x the molecules of
            // every other route at this port, and the entry-by-exit table needs a dominant
            // diagonal: at the route's far port the same route must dominate too.
            bool dominant = false;
            if (jg.loopDominance) {
                auto bestOf = [&](const std::vector<std::pair<size_t, bool>>& list, std::vector<double>& counts) {
                    counts.clear();
                    size_t bi = 0;
                    for (size_t q = 0; q < list.size(); ++q) {
                        // Resolver-5: every molecule of the route counts, whether or not its mate
                        // already paired the endpoints (those "must remain visible vetoes");
                        // freshness is only the separate link-bar requirement below.
                        counts.push_back(static_cast<double>(threadEvidence.routes[list[q].first].fragments.size()));
                        if (counts[q] > counts[bi]) bi = q;
                    }
                    return bi;
                };
                std::vector<double> counts;
                const size_t bi = bestOf(found->second, counts);
                if (linkage::dominates(counts, bi, tieRatio_)) {
                    const auto& re = found->second[bi];
                    const auto& rr = threadEvidence.routes[re.first].oriented;
                    const uint64_t farPort = re.second ? rr.front() : (rr.back() ^ 1);
                    const auto far = threadPorts.find(farPort);
                    if (far != threadPorts.end()) {
                        std::vector<double> counts2;
                        const size_t bj = bestOf(far->second, counts2);
                        dominant = linkage::dominates(counts2, bj, tieRatio_) && far->second[bj].first == re.first;
                    }
                    if (dominant) pickedEntry = bi;
                }
                ++(dominant ? dominanceAccepted : dominanceRefused);
            }
            if (!dominant) { ++threadConflictingPorts; refuse("thread_conflicting_routes"); return result; }
        }
        const auto entry = found->second[pickedEntry];
        auto route = threadEvidence.routes[entry.first].oriented;
        if (entry.second) route = reverseReadThreadPath(route);
        const double molecules = static_cast<double>(threadEvidence.routes[entry.first].fragments.size());
        if (ledgerOn) {
            result.audit.hasThreadTo = true;
            result.audit.threadTo = route.back();
            result.audit.threadReads = static_cast<long long>(threadEvidence.routes[entry.first].fragments.size());
        }
        if (static_cast<double>(freshThreadSupport[entry.first]) < linkBar) { refuse("thread_below_link_bar"); return result; }
        for (size_t j = 1; j + 1 < route.size(); ++j)
            if (anchorable(unitigOf(route[j]))) { refuse("thread_interior_anchorable"); return result; }
        const uint64_t target = route.back();
        const uint32_t targetNode = unitigOf(target);
        // R5 (TESSERACT_THREAD_REACH, default off): a lone observed route counts as "the" route only
        // when every rival exit of this port is about as reachable by a read (within 2x the reads
        // long enough to get there). A rival exit further out than the reads reach has had no
        // chance to be observed: NODE_140's right exit was 185 bp past the wrong one, and 14 and
        // 20 molecules threading the adjacent exit said nothing about it.
        if (jg.threadReach && !readLenSample.empty()) {
            std::vector<std::vector<uint64_t>> rivals;
            enumerate(source, rivals);
            int observed = 0;
            for (size_t j = 1; j + 1 < route.size(); ++j)
                observed += static_cast<int>(g_.nodes[unitigOf(route[j])].seq.size()) - (k_ - 1);
            for (const auto& rv : rivals) {
                if (rv.back() == target) continue;
                if (!linkage::equallyReachable(readLenSample, observed, interLenOf(rv), k_)) {
                    ++threadReachRefused;
                    refuse("thread_rival_exit_not_equally_reachable");
                    return result;
                }
            }
        }
        const uint32_t otherChain = ownerChain[targetNode];
        if (otherChain == UINT32_MAX || otherChain == c) { refuse("thread_target_not_a_chain_end"); return result; }
        const auto& other = chains[otherChain];
        const size_t pos = ownerPos[targetNode];
        if (pos >= other.size()) { refuse("thread_target_not_a_chain_end"); return result; }
        if (other[pos] == target && pos == 0) result.endB = 0;
        else if (other[pos] == flip(target) && pos + 1 == other.size()) result.endB = 1;
        else { refuse("thread_target_not_a_chain_end"); return result; }
        // M4 (TESSERACT_THREAD_SUPPORT, default off). The release bar is linkBar fresh
        // molecules whatever the depth (E. coli library 2: joins on 2 molecules beside joins on 65),
        // and nothing asks the chain's own pairs. With the rule:
        //   (b) the molecules threading the route must reach max(3, a tenth of the reads
        //       expected to thread it at the local depth) -- detail::threadSupportBar;
        //   (e) the nomination is refused when the chain's unique members put their pairs on
        //       another destination -- detail::uniquePairsContradictThread;
        //   (c) at arbitration, below: the other side must be thread-nominated too or hold
        //       linkBar pairs.
        if (rules.threadSupport || ledgerOn) {
            int interLen = 0;
            for (size_t j = 1; j + 1 < route.size(); ++j)
                interLen += static_cast<int>(g_.nodes[unitigOf(route[j])].seq.size()) - (k_ - 1);
            if (rules.threadSupport) {
                const double localDepth = std::min(g_.nodes[unitigOf(source)].coverage, g_.nodes[targetNode].coverage);
                const double expected = detail::expectedThreadingReads(localDepth, meanReadLen, k_, interLen);
                if (molecules < detail::threadSupportBar(linkBar, expected)) {
                    ++threadBelowExpected;
                    refuse("thread_below_expected_fraction");
                    return result;
                }
            }
            const PortVotes votes = portVotes(c, end, target, interLen);
            if (ledgerOn) {
                result.audit.threadPairs = votes.forTarget;
                result.audit.threadHasRival = votes.hasRival;
                result.audit.threadRival = votes.rival;
                result.audit.threadRivalPairs = votes.hasRival ? votes.rivalPairs : ledger::kNA;
                result.audit.threadSplit = votes.split;
            }
            if (rules.threadSupport && votes.hasUniqueRival &&
                detail::uniquePairsContradictThread(votes.uniqueForTarget, votes.uniqueRivalPairs)) {
                ++threadContradicted;
                refuse("thread_unique_member_pairs_contradict");
                return result;
            }
        }
        result.chainB = otherChain;
        result.connector.assign(route.begin() + 1, route.end() - 1);
        result.score = static_cast<double>(freshThreadSupport[entry.first]);
        result.exactThread = true;
        result.ok = true;
        ++threadNominations;
        return result;
    };
    // M4 (c): does this side of a thread join stand on evidence of its own? Thread-nominated,
    // or linkBar pairs, or its own thread (asked here as a probe: every counter the evaluation
    // touches is restored, so the probe is not counted as a nomination) names `partner`.
    auto threadSideHolds = [&](const Cont& side, uint32_t sideChain, int sideEnd, uint32_t partnerChain, int partnerEnd) {
        if (side.exactThread || side.score >= linkBar) return true;
        const auto savedCross = dbgCrossThreadRefused;
        const auto savedConflict = threadConflictingPorts;
        const auto savedNominations = threadNominations;
        const auto savedBelow = threadBelowExpected;
        const auto savedContra = threadContradicted;
        const Cont probe = exactThreadContinuation(sideChain, sideEnd);
        dbgCrossThreadRefused = savedCross;
        threadConflictingPorts = savedConflict;
        threadNominations = savedNominations;
        threadBelowExpected = savedBelow;
        threadContradicted = savedContra;
        return probe.ok && probe.chainB == partnerChain && probe.endB == partnerEnd;
    };
    // M10: a thread evaluation replaces the pair evaluation's Cont; keep what the pair
    // evaluation saw beside it (ledger-only).
    auto withPairAudit = [&](Cont thread, const Cont& pair) {
        if (!ledgerOn) return thread;
        SideAudit a = pair.audit;
        a.threadReason = thread.audit.threadReason;
        a.hasThreadTo = thread.audit.hasThreadTo;
        a.threadTo = thread.audit.threadTo;
        a.threadReads = thread.audit.threadReads;
        a.threadPairs = thread.audit.threadPairs;
        a.threadHasRival = thread.audit.threadHasRival;
        a.threadRival = thread.audit.threadRival;
        a.threadRivalPairs = thread.audit.threadRivalPairs;
        a.threadSplit = thread.audit.threadSplit;
        thread.audit = std::move(a);
        return thread;
    };
    // The end of a unitig an oriented traversal leaves through / enters at (0 = start, 1 = end).
    auto leaveEnd = [](uint64_t oid) { return orientOf(oid) == 0 ? 1 : 0; };
    auto enterEnd = [](uint64_t oid) { return orientOf(oid) == 0 ? 0 : 1; };

    // R2 (TESSERACT_LINKAGE_VETO, default off): the entry-to-exit linkage of every collapsed core
    // a join crosses. The path is chain A's tail, the connector and chain B's head; a core at the
    // junction (as the chain's last member, in the connector, or as the partner's first member)
    // is crossed from its entry (the previous element) to its exit (the next). PP counts the
    // templates carrying a k-mer specific to that entry AND one specific to that exit, PA the
    // entry with any rival exit, AP any rival entry with that exit. A contradiction is a veto
    // whatever the pair score; without PP >= 3 (and >= 3 x the rival counts) the crossing is not
    // confirmed and the join is refused too. A crossing whose entry or exit has no window of its
    // own (too short, memory bound) is skipped.
    // Resolver-1: the key of the window a rival neighbour (link `l` out of a core) stands for: its
    // own end window, else that of the nearest windowed unitig down its unique continuation within
    // insert reach. UINT32_MAX when none can be found (a fork, a dead end, too far).
    auto rivalKey = [&](const Link& l) -> uint32_t {
        const size_t km1R = static_cast<size_t>(k_ - 1);
        uint32_t cur = l.to;
        int end = l.toEnd;
        double dist = 0;
        for (int step = 0; step < 12; ++step) {
            const uint32_t key = linkKey(cur, end);
            if (key != UINT32_MAX) return key;
            std::vector<const Link*> live;
            for (const Link& nx : g_.exits(cur, end == 0 ? 0 : 1))
                if (!g_.nodes[nx.to].deleted) live.push_back(&nx);
            if (live.size() != 1) return UINT32_MAX;
            dist += static_cast<double>(g_.nodes[cur].seq.size()) - static_cast<double>(km1R);
            if (dist > linkLib.i95) return UINT32_MAX;
            cur = live[0]->to;
            end = live[0]->toEnd;
        }
        return UINT32_MAX;
    };
    struct Crossing { bool refuse = false; const char* reason = ""; std::string note; JoinAuditExtra x; bool haveX = false; };
    auto crossingCheck = [&](const std::vector<uint64_t>& a, const std::vector<uint64_t>& connector,
                             const std::vector<uint64_t>& b) {
        Crossing out;
        if (!jg.linkageVeto || !linkReady || !insert_.usable) return out;
        constexpr size_t kTake = 5;
        std::vector<uint64_t> P(a.size() > kTake ? a.end() - static_cast<std::ptrdiff_t>(kTake) : a.begin(), a.end());
        const size_t nA = P.size();
        P.insert(P.end(), connector.begin(), connector.end());
        P.insert(P.end(), b.begin(), b.size() > kTake ? b.begin() + static_cast<std::ptrdiff_t>(kTake) : b.end());
        for (size_t i = 1; i + 1 < P.size(); ++i) {
            if (i + 1 < nA || i > nA + connector.size()) continue;   // not at this junction
            const uint32_t core = unitigOf(P[i]);
            if (!linkCore(core)) continue;
            const int o = orientOf(P[i]);
            // Resolver-3: a tandem-loop node (a self-loop, or a unitig that is both a predecessor
            // and a successor) is the F4 loop rules' business: the spacer's own spanning templates
            // and the path's own continuation after one loop pass would be counted as rival linkage.
            {
                bool loopNode = false;
                for (const Link& l : g_.exits(core, o)) {
                    if (g_.nodes[l.to].deleted) continue;
                    if (l.to == core) { loopNode = true; break; }
                    for (const Link& m : g_.exits(core, 1 - o))
                        if (!g_.nodes[m.to].deleted && m.to == l.to) { loopNode = true; break; }
                    if (loopNode) break;
                }
                for (const Link& m : g_.exits(core, 1 - o))
                    if (!g_.nodes[m.to].deleted && m.to == core) loopNode = true;
                if (loopNode) { ++linkLoopSkipped; continue; }
            }
            // The nearest unitig with a window on each side: a short flank (no window of its own)
            // is looked through, never a reason to wave the crossing past unchecked.
            uint32_t entryKey = UINT32_MAX, exitKey = UINT32_MAX;
            size_t entryAt = i, exitAt = i;
            for (size_t j = i; j-- > 0 && entryKey == UINT32_MAX;) {
                entryKey = linkKey(unitigOf(P[j]), orientOf(P[j]) == 0 ? 1 : 0);
                entryAt = j;
            }
            for (size_t j = i + 1; j < P.size() && exitKey == UINT32_MAX; ++j) {
                exitKey = linkKey(unitigOf(P[j]), orientOf(P[j]) == 0 ? 0 : 1);
                exitAt = j;
            }
            if (entryKey == UINT32_MAX || exitKey == UINT32_MAX) {
                // No evidence either way: a core is never crossed unconfirmed.
                ++linkNoData;
                ++linkUnconfirmed;
                out.refuse = true;
                if (!*out.reason) out.reason = "linkage_core_unconfirmed";
                out.note += std::string(out.note.empty() ? "" : ";") + "core=" + std::to_string(core) + ",no_window";
                continue;
            }
            const uint32_t PP = linkCounter.together(entryKey, exitKey);
            uint32_t PA = 0, AP = 0;
            // Resolver-1: a rival without a window of its own is looked through to the nearest
            // windowed unitig within insert reach, as the path side is. A rival that cannot be
            // measured is no evidence of absence, so the crossing is refused, never counted 0.
            bool rivalUnmeasured = false;
            std::set<uint32_t> seenExitRival, seenEntryRival;
            // The path's own neighbours are not rivals: a windowless own exit followed by a fork
            // must not read as an unmeasured rival (the path side looks through it along P).
            const Link ownExit{unitigOf(P[i + 1]), static_cast<uint8_t>(orientOf(P[i + 1]) == 0 ? 0 : 1)};
            const Link ownEntry{unitigOf(P[i - 1]), static_cast<uint8_t>(orientOf(P[i - 1]) == 0 ? 1 : 0)};
            for (const Link& l : g_.exits(core, o)) {
                if (g_.nodes[l.to].deleted || l.to == core || l == ownExit) continue;
                const uint32_t key = rivalKey(l);
                if (key == UINT32_MAX) { rivalUnmeasured = true; continue; }
                if (key == exitKey || !seenExitRival.insert(key).second) continue;
                PA += linkCounter.together(entryKey, key);
            }
            for (const Link& l : g_.exits(core, 1 - o)) {
                if (g_.nodes[l.to].deleted || l.to == core || l == ownEntry) continue;
                const uint32_t key = rivalKey(l);
                if (key == UINT32_MAX) { rivalUnmeasured = true; continue; }
                if (key == entryKey || !seenEntryRival.insert(key).second) continue;
                AP += linkCounter.together(key, exitKey);
            }
            if (rivalUnmeasured) {
                ++linkNoData;
                ++linkUnconfirmed;
                out.refuse = true;
                if (!*out.reason) out.reason = "linkage_core_unconfirmed";
                out.note += std::string(out.note.empty() ? "" : ";") + "core=" + std::to_string(core) + ",rival_no_window";
                continue;
            }
            const size_t km1L = static_cast<size_t>(k_ - 1);
            // Resolver-8: L is the stretch between the last entry-specific and the first
            // exit-specific k-mer, so every unitig the keys were looked through adds its own bases.
            double lookedThrough = 0;
            for (size_t j = entryAt + 1; j < i; ++j) lookedThrough += static_cast<double>(g_.nodes[unitigOf(P[j])].seq.size()) - static_cast<double>(km1L);
            for (size_t j = i + 1; j < exitAt; ++j) lookedThrough += static_cast<double>(g_.nodes[unitigOf(P[j])].seq.size()) - static_cast<double>(km1L);
            const double L = static_cast<double>(g_.nodes[core].seq.size()) + (LinkageCounter::kWord - 1) + lookedThrough;
            const linkage::Verdict v = linkage::verdict(L, PP, PA, AP, linkLib);
            ++linkEvals;
            if (!out.haveX || PP < out.x.PP) {   // the weakest core crossed is what the audit records
                out.x.PP = PP; out.x.PA = PA; out.x.AP = AP; out.x.L = L;
                out.haveX = true;
            }
            char buf[128];
            std::snprintf(buf, sizeof buf, "%score=%u:PP=%u,PA=%u,AP=%u,%s", out.note.empty() ? "" : ";", core, PP, PA, AP,
                          linkage::verdictName(v));
            out.note += buf;
            if (v == linkage::Verdict::Join) { ++linkLinked; continue; }
            out.refuse = true;
            if (v == linkage::Verdict::Veto) { ++linkVetoed; out.reason = "linkage_core_contradicted"; }
            else if (v == linkage::Verdict::TooLong) { ++linkTooLong; if (!*out.reason) out.reason = "linkage_core_too_long"; }
            else { ++linkUnconfirmed; if (!*out.reason) out.reason = "linkage_core_unconfirmed"; }
        }
        return out;
    };
    std::set<std::pair<uint64_t, uint64_t>> linkRowLogged;
    buildLinkage();

    // ---- deep pass (TESSERACT_DEEP_PASS, default 0; src/flow_cert.h) ------------------------------
    // The rounds below run once as in the release. When they have converged and the flag is set, every
    // chain is frozen and they run again with more anchors: unitigs the depth test calls repeats, kept
    // only while their own pairs and threads lead one majority of their copies in and out. A join of the
    // second pass touches such an anchor, passes every rule of the first pass, and is certified by the
    // flow shares of both ends (deepCertificate). With no anchor or no join the output is the release's.
    const int deepMode = static_cast<int>(env::integer("TESSERACT_DEEP_PASS", 0));   // 1 = act, 2 = audit only
    bool deepStage = false;
    flowcert::Calibration deepCal;
    std::vector<char> deepUsed(n, 0);                     // anchors of the second pass that stand
    std::vector<std::pair<double, double>> deepWhole;     // per chain: whole-path fraction at its front and back unitig
    std::map<std::string, size_t> deepRefused;
    size_t deepJoins = 0, deepStart = 0;
    const bool ledgerWasOn = ledgerOn;
    std::vector<std::vector<uint64_t>> deepSavedChains;
    std::vector<double> deepSeen;                         // reads anchored on a unitig over those its bases and depth should hold, at most 1
    detail::InsertWindow deepWindow;
    double deepPairRho = 1, deepThreadRho = 1;            // the two kinds of event on one scale before the joint calibration
    auto deepPort = [&](uint32_t c, int end) {
        return !chains[c].empty() && deepUsed[unitigOf(end == 1 ? chains[c].back() : chains[c].front())] != 0;
    };
    // Bases of a unitig whose anchor words are its own: the k-1 bases shared with a neighbour are split between the two.
    auto ownFrom = [&](uint64_t o) { return g_.exits(unitigOf(o), 1 - orientOf(o)).empty() ? 0.0 : static_cast<double>(ov) / 2; };
    auto ownTo = [&](uint64_t o) {
        return static_cast<double>(g_.nodes[unitigOf(o)].seq.size()) - (g_.exits(unitigOf(o), orientOf(o)).empty() ? 0.0 : static_cast<double>(ov) / 2);
    };
    // Pairs per unit of k-mer depth that start on `from` and end on `to`, `interLen` as for scoreCandidate().
    auto pairExposure = [&](uint64_t from, uint64_t to, int interLen) {
        const double lenFrom = static_cast<double>(g_.nodes[unitigOf(from)].seq.size());
        const double toStart = lenFrom + interLen - static_cast<double>(ov);
        const double starts = 2.0 * (meanReadLen - static_cast<double>(k_) + 1.0);
        if (!(starts > 0)) return 0.0;
        double sum = 0;
        for (const auto& bin : deepWindow.bins) {
            const double half = std::min(meanReadLen, bin.first) / 2;
            const double lo = std::max(ownFrom(from) - half, toStart + ownFrom(to) - bin.first + half);
            const double hi = std::min(ownTo(from) - half, toStart + ownTo(to) - bin.first + half);
            sum += bin.second * std::max(0.0, hi - lo);
        }
        return sum / starts * deepSeen[unitigOf(from)] * deepSeen[unitigOf(to)];
    };
    auto threadCount = [&](uint64_t port, uint64_t to) {
        double count = 0;
        const auto found = threadPorts.find(port);
        if (found == threadPorts.end()) return count;
        for (const auto& entry : found->second) {
            const auto& route = threadEvidence.routes[entry.first].oriented;
            if ((entry.second ? (route.front() ^ 1) : route.back()) == to) count += static_cast<double>(freshThreadSupport[entry.first]);
        }
        return count;
    };
    // Everything one end offers: the destinations with their events and exposure, exits that reach no
    // anchor (depth only), and pairs that lead where the graph does not.
    struct DeepArm { uint64_t to = 0; flowcert::Arm arm; std::vector<size_t> routes; };
    struct DeepFlows { uint64_t tail = 0; std::vector<DeepArm> arms; std::vector<std::vector<uint64_t>> routes; std::vector<double> dead; double stray = 0; };
    auto deepFlows = [&](const std::vector<uint64_t>& tailFirst) {
        DeepFlows out;
        const uint64_t tail = tailFirst.back();
        out.tail = tail;
        enumerate(tail, out.routes);
        std::vector<std::pair<uint64_t, int>> members;   // anchors within reach of the end, with their distance
        std::set<uint32_t> own;
        double dist = 0;
        for (size_t i = tailFirst.size(); i-- > 0;) {
            own.insert(unitigOf(tailFirst[i]));
            if (dist <= reach && anchorable(unitigOf(tailFirst[i]))) members.emplace_back(tailFirst[i], static_cast<int>(dist));
            dist += static_cast<double>(addedLen(tailFirst[i]));
        }
        std::set<uint64_t> onRoute;
        for (size_t i = 0; i < out.routes.size(); ++i) {
            const uint64_t to = out.routes[i].back();
            onRoute.insert(out.routes[i].begin(), out.routes[i].end());
            size_t a = 0;
            while (a < out.arms.size() && out.arms[a].to != to) ++a;
            if (a == out.arms.size()) { out.arms.push_back({}); out.arms[a].to = to; }
            DeepArm& arm = out.arms[a];
            arm.routes.push_back(i);
            double pairs = 0, exposure = 0;
            for (const auto& m : members) {
                if (unitigOf(m.first) == unitigOf(to)) continue;   // same-unitig pairs are not in the table: no evidence either way
                pairs += scoreCandidate(m.first, to, interLenOf(out.routes[i]) + m.second);
                exposure += deepPairRho * pairExposure(m.first, to, interLenOf(out.routes[i]) + m.second);
            }
            if (unitigOf(to) != unitigOf(tail)) exposure += deepThreadRho * detail::expectedThreadingReads(1.0, meanReadLen, k_, interLenOf(out.routes[i]));
            arm.arm.n = std::max(arm.arm.n, pairs + threadCount(tail, to));
            arm.arm.exposure = std::max(arm.arm.exposure, exposure);
        }
        // The thinnest piece only this destination uses bounds its flow.
        for (DeepArm& arm : out.arms) {
            double cap = 0;
            for (const size_t i : arm.routes) {
                double thin = g_.nodes[unitigOf(arm.to)].coverage;
                for (const uint64_t o : out.routes[i]) {
                    bool shared = false;
                    for (const DeepArm& other : out.arms) {
                        if (other.to == arm.to) continue;
                        for (const size_t j : other.routes)
                            shared = shared || std::find(out.routes[j].begin(), out.routes[j].end(), o) != out.routes[j].end();
                    }
                    if (!shared) thin = std::min(thin, g_.nodes[unitigOf(o)].coverage);
                }
                cap += thin;
            }
            arm.arm.cap = std::min(cap, g_.nodes[unitigOf(arm.to)].coverage);
        }
        // Exits no enumerated route takes: dead ends, and searches cut by the budget.
        std::set<uint64_t> deadSeen;
        auto exitsOf = [&](uint64_t o) {
            for (const Link& l : g_.exits(unitigOf(o), orientOf(o))) {
                const uint64_t x = orientedId(l.to, UnitigGraph::enterOrient(l));
                if (!g_.nodes[l.to].deleted && !onRoute.count(x) && deadSeen.insert(x).second) out.dead.push_back(g_.nodes[l.to].coverage);
            }
        };
        exitsOf(tail);
        for (const uint64_t o : onRoute) if (!anchorable(unitigOf(o))) exitsOf(o);
        // Pairs that leave through this end and land where no walk of a fragment's length arrives.
        std::map<uint64_t, double> walk{{tail, 0.0}};
        std::vector<uint64_t> work{tail};
        while (!work.empty()) {
            const uint64_t o = work.back();
            work.pop_back();
            const double at = walk[o];
            if (at > reach) continue;
            for (const Link& l : g_.exits(unitigOf(o), orientOf(o))) {
                if (g_.nodes[l.to].deleted) continue;
                const uint64_t x = orientedId(l.to, UnitigGraph::enterOrient(l));
                const double d = at + static_cast<double>(addedLen(x));
                const auto it = walk.find(x);
                if (it != walk.end() && it->second <= d) continue;
                walk[x] = d;
                work.push_back(x);
            }
        }
        for (const auto& m : members) {
            const auto it = support_.find(m.first);
            if (it == support_.end()) continue;
            for (const auto& kv : it->second) {
                if (walk.count(kv.first) || own.count(unitigOf(kv.first)) || !anchorable(unitigOf(kv.first))) continue;
                for (const int32_t span : kv.second)
                    if (span + m.second <= insert_.maxPlausible) out.stray += 1;
            }
        }
        return out;
    };
    // Shares of one end for destination `to`: `bound` counts everything unseen too, `visible` only what the graph
    // or a pair shows (what the whole-path fraction loses). `depth`: the picked arm's share of the arms' own depth. The
    // pick is taken at its thinnest private piece at most, a rival at the depth of the unitig it reaches: its thinnest
    // piece may be thin for the very dropout that hides it. Both shares limit what follows the pick.
    // Copies of an arm that are seen to come from another end (across a short repeat both share) are no copies of this
    // end: armDepthLeft() takes off the flow the pairs and threads show from there, with its uncertainty.
    auto armDepth = [&](uint64_t to, uint64_t tail) {
        std::vector<flowcert::Arm> elsewhere;
        for (const DeepArm& a : deepFlows({flip(to)}).arms) if (a.to != flip(tail)) elsewhere.push_back(a.arm);
        return flowcert::armDepthLeft(g_.nodes[unitigOf(to)].coverage, elsewhere, deepCal);
    };
    struct DeepShare { flowcert::Arm pick; double bound = 0, visible = 0, tail = 0, depth = 0; };
    auto deepShare = [&](const DeepFlows& f, uint64_t to, double depth) {
        DeepShare s;
        std::vector<flowcert::Arm> rivals;
        std::vector<flowcert::ArmDepth> depths;
        for (const double d : f.dead) depths.push_back(flowcert::armDepth(d, deepCal));
        for (const DeepArm& a : f.arms) {
            if (a.to == to) s.pick = a.arm;
            else { rivals.push_back(a.arm); depths.push_back(armDepth(a.to, f.tail)); }
        }
        for (const double d : f.dead) rivals.push_back({0, 0, d});
        flowcert::ArmDepth own = depths.empty() ? flowcert::armDepth(s.pick.cap, deepCal) : armDepth(to, f.tail);
        if (s.pick.cap < own.mean) {   // the same relative error
            own.var *= s.pick.cap * s.pick.cap / (own.mean * own.mean);
            own.mean = s.pick.cap;
        }
        s.depth = flowcert::armDepthShareLowerBound(own, depths, deepCal);
        if (f.stray > 0) rivals.push_back({f.stray, s.pick.exposure, -1});
        s.visible = std::min(s.depth, flowcert::shareLowerBound(s.pick, rivals, deepCal));
        if (!(f.stray > 0)) rivals.push_back({0, s.pick.exposure, -1});   // zero events is not a zero rate
        s.bound = flowcert::shareLowerBound(s.pick, rivals, deepCal);
        s.tail = flowcert::allCopiesTail(s.pick, depth, deepCal);
        return s;
    };
    auto deepTail = [&](uint32_t c, int end) {
        std::vector<uint64_t> t(chains[c]);
        if (end == 0) {
            std::reverse(t.begin(), t.end());
            for (uint64_t& o : t) o = flip(o);
        }
        return t;
    };
    struct DeepJoin { const char* refusal = nullptr; double farA = 1, farB = 1; std::string note; };
    auto deepCertificate = [&](uint32_t ca, int ea, uint32_t cb, int eb, const std::vector<uint64_t>& connector) {
        DeepJoin out;
        const std::vector<uint64_t> A = deepTail(ca, ea), B = deepTail(cb, eb);
        bool touches = false;
        for (const uint64_t o : A) touches = touches || deepUsed[unitigOf(o)];
        for (const uint64_t o : B) touches = touches || deepUsed[unitigOf(o)];
        if (!touches) { out.refusal = "deep_first_pass_is_frozen"; return out; }
        const uint32_t ua = unitigOf(A.back()), ub = unitigOf(B.back());
        const DeepFlows fa = deepFlows(A), fb = deepFlows(B);
        const DeepShare sa = deepShare(fa, flip(B.back()), g_.nodes[ua].coverage);
        const DeepShare sb = deepShare(fb, flip(A.back()), g_.nodes[ub].coverage);
        // The measured share on both sides: the depth test of the first pass lets a unitig be 1.6 x the genome's depth, so
        // a third of its copies may belong elsewhere.
        const double leakA = sa.visible, leakB = sb.visible;
        const double phiA = ea == 1 ? deepWhole[ca].second : deepWhole[ca].first, farA = ea == 1 ? deepWhole[ca].first : deepWhole[ca].second;
        const double phiB = eb == 1 ? deepWhole[cb].second : deepWhole[cb].first, farB = eb == 1 ? deepWhole[cb].first : deepWhole[cb].second;
        const double whole = flowcert::wholeAtJunction(phiA, leakA, phiB, leakB);
        out.farA = flowcert::wholeAtFarEnd(farA, phiA, leakA, whole);
        out.farB = flowcert::wholeAtFarEnd(farB, phiB, leakB, whole);
        // Which interior: the arm spelled must hold the majority of the parallel arms' depth.
        double interior = 1;
        for (const DeepArm& a : fa.arms) {
            if (a.to != flip(B.back()) || a.routes.size() < 2) continue;
            double picked = 0;
            std::vector<double> others;
            for (const size_t i : a.routes) {
                const std::vector<uint64_t>& r = fa.routes[i];
                double thin = std::numeric_limits<double>::max();
                for (size_t q = 0; q + 1 < r.size(); ++q) {
                    bool everywhere = true;
                    for (const size_t j : a.routes)
                        everywhere = everywhere && std::find(fa.routes[j].begin(), fa.routes[j].end(), r[q]) != fa.routes[j].end();
                    if (!everywhere) thin = std::min(thin, g_.nodes[unitigOf(r[q])].coverage);
                }
                if (thin == std::numeric_limits<double>::max()) thin = std::min(g_.nodes[ua].coverage, g_.nodes[ub].coverage);
                if (r.size() == connector.size() + 1 && std::equal(connector.begin(), connector.end(), r.begin())) picked = thin;
                else others.push_back(thin);
            }
            interior = flowcert::depthShareLowerBound(picked, others, deepCal);
        }
        char buf[400];
        std::snprintf(buf, sizeof buf, "from=%u:%d to=%u:%d len=%zu/%zu depth=%.1f/%.1f events=%.0f/%.0f expected=%.1f/%.1f share=%.3f/%.3f visible=%.3f/%.3f tail=%.4f/%.4f "
                      "whole=%.3f interior=%.3f rivals=%zu/%zu stray=%.0f/%.0f armDepth=%.3f/%.3f", ua, leaveEnd(A.back()), ub, leaveEnd(B.back()), g_.nodes[ua].seq.size(), g_.nodes[ub].seq.size(), g_.nodes[ua].coverage,
                      g_.nodes[ub].coverage, sa.pick.n, sb.pick.n, deepCal.rho * sa.pick.exposure * g_.nodes[ua].coverage,
                      deepCal.rho * sb.pick.exposure * g_.nodes[ub].coverage, sa.bound, sb.bound, leakA, leakB, sa.tail, sb.tail, whole, interior,
                      fa.arms.size() + fa.dead.size(), fb.arms.size() + fb.dead.size(), fa.stray, fb.stray, sa.depth, sb.depth);
        out.note = buf;
        // No bar on the number of events: the share bound against a destination nobody saw asks for six or more by itself.
        if (!(sa.bound >= flowcert::kMajority) || !(sb.bound >= flowcert::kMajority)) out.refusal = "deep_no_majority_flow";
        else if (!(sa.depth >= flowcert::kMajority) || !(sb.depth >= flowcert::kMajority)) out.refusal = "deep_arm_depth_not_majority";
        else if (sa.tail < flowcert::kAlpha || sb.tail < flowcert::kAlpha) out.refusal = "deep_flow_deficit";
        else if (!(whole >= flowcert::kMajority)) out.refusal = "deep_whole_path_not_majority";
        else if (!(interior >= flowcert::kMajority)) out.refusal = "deep_interior_not_majority";
        if (out.refusal)
            std::fprintf(stderr, "[deep-refuse] %s %s\n", out.refusal, buf);
        return out;
    };
    // Calibrates on the junctions of the first pass, picks the anchors, opens the second pass. False: nothing to do.
    auto deepBegin = [&]() {
        auto skip = [&](const char* why) { std::fprintf(stderr, "[deep-pass] mode=%d run=0 reason=%s\n", deepMode, why); return false; };
        if (libGuardFired_ || !insert_.usable || !(medianCoverage_ > 0) || sameCount_.size() != n) return skip("no_pair_model");
        deepWindow = detail::centralInsertWindow(insertHistogram_, 1000, 0.005, 0.995);
        if (!deepWindow.usable()) return skip("no_insert_window");
        std::vector<double> anchored(n, 0.0);
        for (const auto& kv : support_)
            for (const auto& kv2 : kv.second) anchored[unitigOf(kv.first)] += static_cast<double>(kv2.second.size());
        double seen = 0, mass = 0;
        auto ownMass = [&](uint32_t u) { return std::max(1.0, ownTo(orientedId(u, 0)) - ownFrom(orientedId(u, 0))) * g_.nodes[u].coverage; };
        for (uint32_t u = 0; u < n; ++u) {
            if (g_.nodes[u].deleted) continue;
            anchored[u] += 2.0 * static_cast<double>(sameCount_[u]);
            if (anchorable(u)) { seen += anchored[u]; mass += ownMass(u); }
        }
        if (!(seen > 0)) return skip("no_anchored_reads");
        deepSeen.assign(n, 0.0);
        for (uint32_t u = 0; u < n; ++u)
            if (!g_.nodes[u].deleted && ownMass(u) > 0) deepSeen[u] = std::min(1.0, anchored[u] / (ownMass(u) * seen / mass));
        // Neighbouring anchors of the first pass's chains: junctions that exist, at a known depth.
        struct Junction { double pairs, pairExpected, threads, threadExpected; };
        std::vector<Junction> junctions;
        std::vector<std::pair<double, double>> neighbours;
        for (const auto& ch : chains) {
            size_t last = SIZE_MAX;
            for (size_t j = 0; j < ch.size(); ++j) {
                if (!anchorable(unitigOf(ch[j]))) continue;
                if (last != SIZE_MAX) {
                    int inter = 0;
                    for (size_t q = last + 1; q < j; ++q) inter += static_cast<int>(addedLen(ch[q]));
                    const double depth = (g_.nodes[unitigOf(ch[last])].coverage + g_.nodes[unitigOf(ch[j])].coverage) / 2;
                    neighbours.emplace_back(g_.nodes[unitigOf(ch[last])].coverage, g_.nodes[unitigOf(ch[j])].coverage);
                    junctions.push_back({scoreCandidate(ch[last], ch[j], inter), depth * pairExposure(ch[last], ch[j], inter), threadCount(ch[last], ch[j]),
                                         detail::expectedThreadingReads(depth, meanReadLen, k_, inter)});
                }
                last = j;
            }
        }
        Junction sum{0, 0, 0, 0};
        for (const Junction& j : junctions) {
            sum.pairs += j.pairs; sum.pairExpected += j.pairExpected;
            sum.threads += j.threads; sum.threadExpected += j.threadExpected;
        }
        deepPairRho = sum.pairExpected > 0 ? sum.pairs / sum.pairExpected : 0;
        deepThreadRho = sum.threadExpected > 0 ? sum.threads / sum.threadExpected : 0;
        std::vector<flowcert::Control> controls;
        for (const Junction& j : junctions)
            controls.push_back({j.pairs + j.threads, deepPairRho * j.pairExpected + deepThreadRho * j.threadExpected});
        deepCal = flowcert::calibrate(controls);
        deepCal.depthShape = flowcert::depthShape(neighbours);
        std::fprintf(stderr, "[deep-cal] junctions=%zu controls=%d ready=%d pairRho=%.3f threadRho=%.3f rho=%.3f shape=%.2f depthShape=%.2f\n", junctions.size(),
                     deepCal.controls, deepCal.ready ? 1 : 0, deepPairRho, deepThreadRho, deepCal.rho, deepCal.shape, deepCal.depthShape);
        if (!deepCal.ready) return skip("too_few_control_junctions");

        size_t candidates = 0, anchors = 0, anchorBp = 0;
        for (uint32_t u = 0; u < n; ++u) {
            if (g_.nodes[u].deleted || anchorable(u) || collapsedCore[u] || lookthrough[u] || g_.nodes[u].seq.size() < anchorableLen) continue;
            deepAnchor[u] = 1;
            ++candidates;
        }
        if (candidates == 0) return skip("no_deep_unitig");
        // A unitig whose copies part on either side is a repeat after all, and is looked through again. Every
        // removal can only lengthen the routes of the others, so this ends.
        for (bool changed = true; changed;) {
            if (exactReadThreads) collectThreads();
            changed = false;
            for (bool again = true; again;) {
                std::vector<uint32_t> drop;
                for (uint32_t u = 0; u < n; ++u) {
                    if (!deepAnchor[u]) continue;
                    double share[2] = {1, 1};
                    for (int s = 0; s < 2; ++s) {
                        const DeepFlows f = deepFlows({orientedId(u, s)});
                        const DeepArm* best = nullptr;
                        size_t withEvents = 0;
                        for (const DeepArm& a : f.arms) {
                            if (!(a.arm.n > 0) || !(a.arm.exposure > 0)) continue;
                            ++withEvents;
                            if (!best || a.arm.n * best->arm.exposure > best->arm.n * a.arm.exposure) best = &a;
                        }
                        if (withEvents >= 2) share[s] = deepShare(f, best->to, g_.nodes[u].coverage).visible;
                    }
                    if (std::min(share[0], share[1]) < flowcert::kMajority ||
                        flowcert::wholeAtJunction(share[0], share[1], 1, 1) < flowcert::kMajority) drop.push_back(u);
                }
                for (const uint32_t u : drop) deepAnchor[u] = 0;
                again = !drop.empty();
                changed = changed || again;
            }
        }
        for (uint32_t u = 0; u < n; ++u) if (deepAnchor[u]) { ++anchors; anchorBp += g_.nodes[u].seq.size(); }
        std::fprintf(stderr, "[deep-pass] mode=%d run=%d candidates=%zu anchors=%zu bp=%zu\n", deepMode, anchors ? 1 : 0, candidates, anchors, anchorBp);
        if (anchors == 0) return false;
        deepStage = true;
        if (deepMode == 2) { deepSavedChains = chains; ledgerOn = false; }
        deepUsed = deepAnchor;
        deepStart = chains.size();
        for (uint32_t u = 0; u < n; ++u) if (deepAnchor[u]) chains.push_back({orientedId(u, 0)});
        deepWhole.assign(chains.size(), {1.0, 1.0});
        return true;
    };
    auto deepEnd = [&]() {
        std::fill(deepAnchor.begin(), deepAnchor.end(), 0);
        if (!deepStage) { std::fill(deepUsed.begin(), deepUsed.end(), 0); return; }
        deepStage = false;
        ledgerOn = ledgerWasOn;
        // A unitig is written once, in the contig of the majority of its copies. Where other neighbours remain, the
        // sequence belongs to them too, and their contigs stop at its border: named here, so that a thin replicon whose
        // shared part went into a deeper one's contig can be put together again.
        size_t shared = 0, sharedBp = 0;
        for (uint32_t c = 0; c < chains.size(); ++c) {
            const std::vector<uint64_t>& ch = chains[c];
            for (size_t j = 0; ch.size() > 1 && j < ch.size(); ++j) {
                const uint32_t u = unitigOf(ch[j]);
                if (!deepUsed[u]) continue;
                std::string others;
                auto side = [&](uint64_t o, uint64_t next, bool known) {
                    for (const Link& l : g_.exits(unitigOf(o), orientOf(o))) {
                        const uint64_t x = orientedId(l.to, UnitigGraph::enterOrient(l));
                        if (g_.nodes[l.to].deleted || !known || x == next) continue;
                        char one[64];
                        std::snprintf(one, sizeof one, "%s%u:%d(%.1f)", others.empty() ? "" : ",", l.to, enterEnd(x), g_.nodes[l.to].coverage);
                        others += one;
                    }
                };
                side(flip(ch[j]), j > 0 ? flip(ch[j - 1]) : 0, j > 0);
                side(ch[j], j + 1 < ch.size() ? ch[j + 1] : 0, j + 1 < ch.size());
                if (others.empty()) continue;
                ++shared;
                sharedBp += g_.nodes[u].seq.size();
                std::fprintf(stderr, "[deep-shared] mode=%d unitig=%u len=%zu depth=%.1f writtenIn=chain%u alsoNextTo=%s\n", deepMode, u, g_.nodes[u].seq.size(),
                             g_.nodes[u].coverage, c, others.c_str());
            }
        }
        if (deepMode == 2) {
            chains.swap(deepSavedChains);
            std::fill(deepUsed.begin(), deepUsed.end(), 0);
        }
        // An anchor that joined nothing is written as the release writes it.
        for (size_t c = deepStart; c < chains.size(); ++c)
            if (chains[c].size() == 1) { deepUsed[unitigOf(chains[c][0])] = 0; chains[c].clear(); }
        std::string why;
        for (const auto& kv : deepRefused) why += " " + kv.first + "=" + std::to_string(kv.second);
        std::fprintf(stderr, "[deep-result] mode=%d joins=%zu sharedUnitigs=%zu sharedBp=%zu refusedEvaluations:%s\n", deepMode, deepJoins, shared, sharedBp, why.empty() ? " none" : why.c_str());
    };
    // ---- end deep pass ---------------------------------------------------------------------------


    for (int round = 0; round < 24; ++round) {
        reindex();
        const size_t nc = chains.size();
        std::vector<Cont> cont(nc * 2);
        for (uint32_t c = 0; c < nc; ++c) {
            if (chains[c].empty()) continue;
            cont[c * 2 + 0] = bestContinuation(c, 0);
            cont[c * 2 + 1] = bestContinuation(c, 1);
        }

        if (routeDistance_) {
            // Both nominations retain their original endpoint. Unequal chain
            // histories can prefer different interiors; in that case restore
            // their legacy routes before arbitration rather than making the
            // chosen route depend on which chain happens to be visited first.
            // This does not reject a join or alter any endpoint/support score.
            for (uint32_t c = 0; c < nc; ++c) for (int e = 0; e < 2; ++e) {
                Cont& f = cont[c * 2 + e];
                if (!f.ok) continue;
                Cont& back = cont[f.chainB * 2 + f.endB];
                if (!back.ok || back.chainB != c || back.endB != e ||
                    (!f.distanceChanged && !back.distanceChanged)) continue;
                bool same = f.connector.size() == back.connector.size();
                for (size_t j = 0; same && j < f.connector.size(); ++j)
                    same = f.connector[j] == flip(back.connector[back.connector.size() - 1 - j]);
                if (same) continue;
                if (f.distanceChanged) f.connector = f.legacyConnector;
                if (back.distanceChanged) back.connector = back.legacyConnector;
                f.distanceChanged = back.distanceChanged = false;
                if (joinTrace_) std::fprintf(stderr,
                    "[routedistance-fallback] round=%d chainA=%u endA=%d chainB=%u endB=%d reason=mirror-route-disagreement\n",
                    round, c, e, f.chainB, f.endB);
            }
        }

        if (exactReadThreads) {
            for (uint32_t c = 0; c < nc; ++c) for (int e = 0; e < 2; ++e) {
                if (!cont[c * 2 + e].ok) cont[c * 2 + e] = withPairAudit(exactThreadContinuation(c, e), cont[c * 2 + e]);
                else if (cont[c * 2 + e].weak) {
                    // Exact read threads outrank a weak (near-tied) nomination.
                    Cont t = exactThreadContinuation(c, e);
                    if (t.ok) { cont[c * 2 + e] = withPairAudit(std::move(t), cont[c * 2 + e]); ++dbgWeakThread; }
                }
            }
        }

        std::vector<char> merged(nc, 0);
        size_t joins = 0;
        // M10: why a mutual nomination was not joined at arbitration (ledger-only).
        std::vector<const char*> arbitration(ledgerOn ? nc * 2 : 0, nullptr);
        auto arbitrated = [&](uint32_t portA, uint32_t portB, const char* why) {
            if (!ledgerOn) return;
            arbitration[portA] = why;
            arbitration[portB] = why;
        };
        // Existing reciprocal choices have first claim on chains each round.
        // New fallback joins cannot consume a chain before such a legacy join.
        for (int pass = 0; pass < (exactReadThreads ? 2 : 1); ++pass) {
            for (uint32_t c = 0; c < nc; ++c) {
                if (merged[c] || chains[c].empty()) continue;
                for (int e = 0; e < 2; ++e) {
                    const Cont& f = cont[c * 2 + e];
                    if (!f.ok || merged[f.chainB] || merged[c]) continue;
                    // Only join when both ends independently chose each other.
                    const Cont& back = cont[f.chainB * 2 + f.endB];
                    if (!back.ok || back.chainB != c || back.endB != e) continue;
                    if (f.weak || back.weak) {
                        // Only reachable with TESSERACT_ONE_SIDED_TIE.
                        if (f.weak && back.weak) {
                            ++dbgWeakTwoSided;
                            arbitrated(c * 2 + e, f.chainB * 2 + f.endB, "rival_within_tie_ratio_both_sides");
                            continue;
                        }
                        const Cont& strong = f.weak ? back : f;
                        if (!strong.decisive || strong.exactThread) {
                            ++dbgWeakPartner;
                            arbitrated(c * 2 + e, f.chainB * 2 + f.endB, "rival_within_tie_ratio_partner_not_decisive");
                            continue;
                        }
                        // F1 (TESSERACT_WEAK_CORE_GUARD, default off): every flank of a repeat
                        // nominates the repeat without a rival, so a partner's decisiveness says
                        // nothing about a port that is itself a core. Topology only: crossNode
                        // without its depth term (a core's depth is no signal where the
                        // neighbour is itself partly repeated).
                        if (jg.weakCoreGuard) {
                            const uint64_t portA = e == 1 ? chains[c].back() : flip(chains[c].front());
                            const uint64_t portB = f.endB == 0 ? chains[f.chainB].front() : flip(chains[f.chainB].back());
                            if (topoCore(unitigOf(portA)) || topoCore(unitigOf(portB))) {
                                ++weakCoreRefused;
                                arbitrated(c * 2 + e, f.chainB * 2 + f.endB, "weak_join_core_port");
                                continue;
                            }
                        }
                    }
                    const bool threadJoin = f.exactThread || back.exactThread;
                    if (exactReadThreads && threadJoin != (pass == 1)) continue;
                    if (threadJoin) {
                        bool same = f.connector.size() == back.connector.size();
                        for (size_t j = 0; same && j < f.connector.size(); ++j)
                            same = f.connector[j] == flip(back.connector[back.connector.size() - 1 - j]);
                        if (!same) {
                            arbitrated(c * 2 + e, f.chainB * 2 + f.endB, "thread_route_differs_between_sides");
                            continue;
                        }
                        // M4 (c): a thread on one side does not excuse the other (E. coli library 2: a
                        // thread join with 0 pairs on one side, 31 molecules on the other).
                        // Each side must be thread-nominated, or hold linkBar pairs of its
                        // own, or -- when it was pair-nominated below the bar, so its thread
                        // was never asked -- have a thread of its own that names this partner.
                        // The last clause makes the rule independent of the order in which
                        // pairs and threads are consulted (with M3 on, such a side is refused
                        // at pair level and thread-nominated anyway).
                        if (rules.threadSupport &&
                            (!threadSideHolds(f, c, e, f.chainB, f.endB) ||
                             !threadSideHolds(back, f.chainB, f.endB, c, e))) {
                            if (c * 2 + static_cast<uint32_t>(e) < f.chainB * 2 + static_cast<uint32_t>(f.endB))
                                ++threadPartnerBelowBar;   // once per mutual pair, not once per side
                            arbitrated(c * 2 + e, f.chainB * 2 + f.endB, "thread_partner_below_link_bar");
                            continue;
                        }
                    }

                    // R6 (TESSERACT_FIX_MIRROR_ROUTE, default off). A legacy join takes the
                    // interior route of whichever end is visited first (the lower chain index),
                    // so when the two ends chose different interiors to the same endpoints the
                    // emitted arm depends on chain numbering. Choose symmetrically instead: the
                    // route whose weakest interior unitig is better covered (the rule the tie
                    // branch uses), then the smaller orientation-independent SEQUENCE (node ids
                    // are numbering, so they cannot break the tie).
                    std::vector<uint64_t> connector = f.connector;
                    if (!threadJoin) {
                        std::vector<uint64_t> other;
                        for (size_t j = back.connector.size(); j-- > 0;) other.push_back(flip(back.connector[j]));
                        if (other != f.connector) {
                            ++mrDisagree;
                            if (fixMirrorRoute && f.r3Decided && back.r3Decided) {
                                // Resolver-10: both sides chose by R3 and chose differently; nothing
                                // arbitrates between two linkage/depth decisions, so the join waits.
                                arbitrated(c * 2 + e, f.chainB * 2 + f.endB, "route_r3_disagree");
                                continue;
                            } else if (fixMirrorRoute && (f.r3Decided || back.r3Decided)) {
                                if (back.r3Decided) connector = other;   // keep the R3-chosen connector
                            } else if (fixMirrorRoute) {
                                auto minCov = [&](const std::vector<uint64_t>& r) {
                                    double mc = std::numeric_limits<double>::max();
                                    for (uint64_t o : r) mc = std::min(mc, g_.nodes[unitigOf(o)].coverage);
                                    return mc;
                                };
                                auto canon = [&](const std::vector<uint64_t>& r) {
                                    std::string sp;
                                    for (uint64_t o : r) {
                                        const std::string piece = g_.oriented(unitigOf(o), orientOf(o));
                                        sp += sp.empty() ? piece : piece.substr(ov);
                                    }
                                    return std::min(sp, reverseComplement(sp));
                                };
                                const double cf = minCov(f.connector), cb = minCov(other);
                                const bool takeBack = cb > cf || (cb == cf && canon(other) < canon(f.connector));
                                if (takeBack) { connector = other; ++mrChoseBack; }
                            }
                        }
                    }

                    std::vector<uint64_t> a;
                    if (e == 1) a = chains[c];
                    else {
                        a.reserve(chains[c].size());
                        for (size_t i = chains[c].size(); i-- > 0;) a.push_back(flip(chains[c][i]));
                    }
                    std::vector<uint64_t> b;
                    if (f.endB == 0) b = chains[f.chainB];
                    else {
                        b.reserve(chains[f.chainB].size());
                        for (size_t i = chains[f.chainB].size(); i-- > 0;) {
                            b.push_back(flip(chains[f.chainB][i]));
                        }
                    }

                    DeepJoin deepJoin;
                    if (deepStage) {
                        deepJoin = deepCertificate(c, e, f.chainB, f.endB, connector);
                        if (deepJoin.refusal) {
                            ++deepRefused[deepJoin.refusal];
                            arbitrated(c * 2 + e, f.chainB * 2 + f.endB, deepJoin.refusal);
                            continue;
                        }
                    }

                    const Crossing crossing = crossingCheck(a, connector, b);
                    if (!crossing.note.empty() && ledgerOn) {
                        const std::pair<uint64_t, uint64_t> rowKey{a.back(), b.front()};
                        if (linkRowLogged.insert(rowKey).second)
                            ledgerJoin("linkage", unitigOf(a.back()), leaveEnd(a.back()), unitigOf(b.front()),
                                         enterEnd(b.front()), ledger::kNA, ledger::kNA, -1, ledger::kNA, -1,
                                         crossing.note, crossing.refuse ? "refuse" : "accept",
                                         crossing.refuse ? crossing.reason : "core_linked",
                                         crossing.haveX ? &crossing.x : nullptr);
                    }
                    if (crossing.refuse) {
                        arbitrated(c * 2 + e, f.chainB * 2 + f.endB, crossing.reason);
                        continue;
                    }

                    if (joinTrace_) {
                        bool sameRoute = f.connector.size() == back.connector.size();
                        if (sameRoute) {
                            for (size_t j = 0; j < f.connector.size(); ++j) {
                                if (f.connector[j] != flip(back.connector[back.connector.size() - 1 - j])) {
                                    sameRoute = false;
                                    break;
                                }
                            }
                        }
                        std::fprintf(stderr,
                            "[acceptedjoin] round=%d chainA=%u endA=%d chainB=%u endB=%d "
                            "score=%.1f backScore=%.1f sameRoute=%d route=%llu",
                            round, c, e, f.chainB, f.endB, f.score, back.score,
                            sameRoute ? 1 : 0, static_cast<unsigned long long>(a.back()));
                        for (uint64_t oid : f.connector)
                            std::fprintf(stderr, ",%llu", static_cast<unsigned long long>(oid));
                        std::fprintf(stderr, ",%llu\n", static_cast<unsigned long long>(b.front()));
                    }

                    if (ledgerOn) {
                        // M10: one row per accepted join. `from` is this chain's end, `to` the
                        // partner's. The split is "<from side> | <to side>"; the to side's
                        // strongest rival, when it has one, is in the reason.
                        const SideAudit& fa = f.audit;
                        const SideAudit& ba = back.audit;
                        const uint64_t fromO = a.back(), toO = b.front();
                        const char* fromKind = f.exactThread ? "thread" : fa.kind;
                        const char* toKind = back.exactThread ? "thread" : ba.kind;
                        const char* kind = threadJoin ? "thread"
                            : (!std::strcmp(fromKind, "fallback") || !std::strcmp(toKind, "fallback")) ? "fallback"
                            : (!std::strcmp(fromKind, "lone") && !std::strcmp(toKind, "lone")) ? "lone" : "pair";
                        const double pairsFrom = f.exactThread ? fa.threadPairs : f.score;
                        const double pairsTo = back.exactThread ? ba.threadPairs : back.score;
                        const bool hasRival = f.exactThread ? fa.threadHasRival : fa.hasRival;
                        const uint64_t rival = f.exactThread ? fa.threadRival : fa.rival;
                        const double rivalPairs = f.exactThread ? fa.threadRivalPairs : fa.rivalPairs;
                        const bool toHasRival = back.exactThread ? ba.threadHasRival : ba.hasRival;
                        const uint64_t toRival = back.exactThread ? ba.threadRival : ba.rival;
                        const double toRivalPairs = back.exactThread ? ba.threadRivalPairs : ba.rivalPairs;
                        long long threadReads = -1;
                        if (f.exactThread) threadReads = fa.threadReads;
                        if (back.exactThread) threadReads = threadReads < 0 ? ba.threadReads : std::min(threadReads, ba.threadReads);
                        std::string split = f.exactThread ? fa.threadSplit : fa.split;
                        const std::string& toSplit = back.exactThread ? ba.threadSplit : ba.split;
                        if (!toSplit.empty()) split += " | " + toSplit;
                        if (!crossing.note.empty()) split += " | link:" + crossing.note;
                        char reason[192];
                        int w = std::snprintf(reason, sizeof reason, "mutual_best:%s+%s%s", fromKind, toKind,
                                              (f.weak || back.weak) ? ":weak" : "");
                        if (toHasRival && w > 0 && static_cast<size_t>(w) < sizeof reason)
                            std::snprintf(reason + w, sizeof reason - static_cast<size_t>(w), ";to_rival=%u:%.0f",
                                          unitigOf(toRival), toRivalPairs);
                        ledgerJoin(kind, unitigOf(fromO), leaveEnd(fromO), unitigOf(toO), enterEnd(toO),
                                     pairsFrom, pairsTo, hasRival ? static_cast<long long>(unitigOf(rival)) : -1,
                                     rivalPairs, threadReads, split, "accept", reason,
                                     crossing.haveX ? &crossing.x : nullptr);
                    }
                    // F1: a join whose route a tandem certificate spelled (guard) or picked (tie,
                    // redirect) on either side. Counted, and with the ledger on it gets a row of
                    // its own after the accept row: kind tandem_cert, decision "certify", the hook
                    // and the locus with its counts and posterior. A thread join is the thread's.
                    if (!threadJoin && (f.tandemHook != 0 || back.tandemHook != 0)) {
                        ++tcJoins;
                        if (ledgerOn) {
                            const Cont& side = f.tandemHook != 0 ? f : back;
                            const tandem::LocusResult* lr = tandemTable.at(side.tandemR);
                            if (lr) {
                                const tandem::Evidence& te = lr->evidence;
                                const tandem::Verdict& tv = lr->verdict;
                                const char* hook = side.tandemHook == 1 ? "guard" : side.tandemHook == 2 ? "tie" : "redirect";
                                char why[256], split[192];
                                std::snprintf(why, sizeof why, "tandem_cert:%s;R=%u;B=%u;A=%u;E=%u;n=%d;posterior=%.5f;threads_only=%.5f",
                                              hook, unitigOf(lr->locus.R), unitigOf(lr->locus.B), unitigOf(lr->locus.A),
                                              unitigOf(lr->locus.E), tv.copies, tv.pBest, tv.pThreads);
                                std::snprintf(split, sizeof split, "ARB=%.0f;BRE=%.0f;BRB=%.0f;ARE=%.0f;ratio=%.4f;ratio_p=%.4f;near=%.0f/%.0f",
                                              te.ab, te.be, te.bb, te.ae, te.ratio, tv.ratioP, te.nearReads, te.exactReads);
                                ledgerJoin("tandem_cert", unitigOf(a.back()), leaveEnd(a.back()), unitigOf(b.front()), enterEnd(b.front()),
                                           f.score, back.score, -1, ledger::kNA,
                                           static_cast<long long>(tv.copies == 0 ? te.ae : te.ab + te.be), split, "certify", why);
                            }
                        }
                    }

                    // R2: a join whose side lost a rival to a loop or chain certificate. Counted, and
                    // with the ledger on it gets a row of its own after the accept row (decision
                    // "certify", as the tandem certificate's: not a second accepted join).
                    if (!threadJoin && (f.loopRow >= 0 || back.loopRow >= 0)) {
                        ++lrJoins;
                        if (ledgerOn) {
                            const LoopRow& lr = loopRows[static_cast<size_t>(f.loopRow >= 0 ? f.loopRow : back.loopRow)];
                            char why[192], split[160];
                            std::snprintf(why, sizeof why, "loop_rival:join;U=%u;P=%d;posterior=%.5f", unitigOf(lr.from), lr.period,
                                          lr.v.posterior);
                            std::snprintf(split, sizeof split, "wrap=%d;lambda=%.2f;shape=%.2f;scale=%.3f;exposure=%.3f;nu=%.4f",
                                          lr.e.wrap, lr.e.lambda, lr.e.shape, lr.e.scale, lr.e.exposure, lr.e.nu);
                            ledgerJoin("loop_rival", unitigOf(a.back()), leaveEnd(a.back()), unitigOf(b.front()), enterEnd(b.front()),
                                       f.score, back.score, unitigOf(lr.from), ledger::kNA, lr.e.wrap, split, "certify", why);
                        }
                    }
                    if (!threadJoin && (f.chainRow >= 0 || back.chainRow >= 0)) {
                        ++crJoins;
                        if (ledgerOn) {
                            const ChainRow& cr = chainRows[static_cast<size_t>(f.chainRow >= 0 ? f.chainRow : back.chainRow)];
                            char why[224], split[192];
                            std::snprintf(why, sizeof why, "chain_rival:join;rival=%u;chain_offset=%ld;p_adjacent=%.5f;p_detached=%.5f;"
                                          "p_detached_rival=%.5f", unitigOf(cr.rival), cr.offset, cr.v.pPick, cr.v.pArmFrom, cr.v.pArmRival);
                            std::snprintf(split, sizeof split, "arm=%s;nP=%.0f;nAlt=%.0f;nAltRival=%.0f", cr.arm.empty() ? "-" : cr.arm.c_str(),
                                          cr.e.pick.n, cr.e.armFrom.n, cr.e.armRival.n);
                            ledgerJoin("chain_rival", unitigOf(a.back()), leaveEnd(a.back()), unitigOf(b.front()), enterEnd(b.front()),
                                       f.score, back.score, unitigOf(cr.rival), ledger::kNA, -1, split, "certify", why);
                        }
                    }

                    a.insert(a.end(), connector.begin(), connector.end());
                    a.insert(a.end(), b.begin(), b.end());
                    if (deepStage) {
                        ++deepJoins;
                        std::fprintf(stderr, "[deep-join] mode=%d %s\n", deepMode, deepJoin.note.c_str());
                        deepWhole[c] = {deepJoin.farA, deepJoin.farB};
                    }
                    chains[c].swap(a);
                    chains[f.chainB].clear();
                    merged[c] = 1;
                    merged[f.chainB] = 1;
                    ++joins;
                    if (f.weak || back.weak) {
                        ++dbgWeakJoin;
                        if (joinTrace_) std::fprintf(stderr,
                            "[weakjoin] round=%d chainA=%u endA=%d chainB=%u endB=%d\n",
                            round, c, e, f.chainB, f.endB);
                    }
                    if (threadJoin) {
                        ++threadJoins;
                        if (joinTrace_) std::fprintf(stderr,
                            "[readthread-join] round=%d chainA=%u endA=%d chainB=%u endB=%d "
                            "molecules=%.0f backMolecules=%.0f\n",
                            round, c, e, f.chainB, f.endB, f.score, back.score);
                    }
                    break;
                }
            }
        }
        if (ledgerOn && (joins == 0 || round == 23)) {
            // M10: one row per chain end left open by the evaluation that stands (the round
            // that joined nothing, or the last one): every side that had a candidate or a
            // thread and was not joined, with the condition that refused it. Earlier rounds
            // re-evaluate the same ends and are not repeated here.
            for (uint32_t c = 0; c < nc; ++c) {
                if (merged[c] || chains[c].empty()) continue;
                for (int e = 0; e < 2; ++e) {
                    const Cont& f = cont[c * 2 + e];
                    const SideAudit& fa = f.audit;
                    const uint64_t fromO = e == 1 ? chains[c].back() : flip(chains[c].front());
                    const bool threadInformative = fa.threadReason[0] && std::strcmp(fa.threadReason, "no_thread") != 0;
                    std::string reason;
                    const char* kind = fa.kind;
                    bool useThread = false;
                    double pairsTo = ledger::kNA;
                    if (f.ok) {
                        useThread = f.exactThread;
                        if (useThread) kind = "thread";
                        const Cont& back = cont[f.chainB * 2 + f.endB];
                        if (merged[f.chainB]) reason = "partner_joined_elsewhere";
                        else if (!back.ok) {
                            reason = "not_mutual:partner_has_no_nomination";
                            if (back.audit.reason[0]) reason += std::string("(") + back.audit.reason + ")";
                        } else if (back.chainB != c || back.endB != e) reason = "not_mutual:partner_nominates_another";
                        else {
                            reason = arbitration[c * 2 + e] ? arbitration[c * 2 + e] : "mutual_not_joined";
                            pairsTo = back.exactThread ? back.audit.threadPairs : back.score;
                        }
                    } else if (fa.has) {
                        reason = fa.reason;
                    } else if (threadInformative) {
                        useThread = true;
                        kind = "thread";
                        reason = fa.threadReason;
                    } else continue;   // no candidate and no thread: nothing was decided
                    auto row = [&](bool thread, const char* rowKind, const std::string& why) {
                        const bool hasTo = thread ? fa.hasThreadTo : fa.has;
                        const uint64_t toO = thread ? fa.threadTo : fa.to;
                        const bool hasRival = thread ? fa.threadHasRival : fa.hasRival;
                        const uint64_t rival = thread ? fa.threadRival : fa.rival;
                        ledgerJoin(rowKind, unitigOf(fromO), leaveEnd(fromO),
                                     hasTo ? static_cast<long long>(unitigOf(toO)) : -1, hasTo ? enterEnd(toO) : -1,
                                     thread ? fa.threadPairs : fa.pairs, pairsTo,
                                     hasRival ? static_cast<long long>(unitigOf(rival)) : -1,
                                     thread ? fa.threadRivalPairs : fa.rivalPairs, thread ? fa.threadReads : -1,
                                     thread ? fa.threadSplit : fa.split, "refuse", why);
                    };
                    row(useThread, kind, reason);
                    // A side refused on its pairs whose thread was asked and refused too is two
                    // decisions: the thread gets its own row, towards the thread's own target.
                    if (!f.ok && fa.has && threadInformative) row(true, "thread", fa.threadReason);
                }
            }
        }
        if (joins == 0 || round == 23) {
            if (deepMode != 0 && !deepStage && deepBegin()) { round = -1; continue; }
            break;
        }
    }
    if (deepMode != 0) deepEnd();
    if (exactReadThreads) std::fprintf(stderr,
        "[readthread-result] nominations=%zu conflictingPorts=%zu joins=%zu\n",
        threadNominations, threadConflictingPorts, threadJoins);
    // F1: evaluations, like the counters above (a side evaluated in three rounds counts three times);
    // `joins` are joins: the accepted ones with a certificate on either side.
    if (tandemMode != 0)
        std::fprintf(stderr, "[tandem-result] mode=%d guardLifted=%lld guardKept=%lld tieResolved=%lld redirected=%lld "
                     "refutedKept=%lld joins=%lld\n", tandemMode, tcGuardLifted, tcGuardKept, tcTieResolved, tcRedirected,
                     tcRefutedKept, tcJoins);
    // R2: triggers are distinct loci (one row each), evaluations and removals are per round, joins are joins.
    if (loopMode != 0) {
        size_t refuted = 0;
        for (const LoopRow& r : loopRows) refuted += r.v.refuted ? 1 : 0;
        std::fprintf(stderr, "[loop-rival-result] mode=%d triggers=%zu refuted=%zu kept=%zu evaluations=%lld removed=%lld "
                     "pickIsLoop=%lld joins=%lld\n", loopMode, loopRows.size(), refuted, loopRows.size() - refuted, lrEvals,
                     lrRemoved, lrPickIsLoop, lrJoins);
    }
    if (chainMode != 0) {
        size_t subsumed = 0;
        for (const ChainRow& r : chainRows) subsumed += r.v.subsumed ? 1 : 0;
        std::fprintf(stderr, "[chain-rival-result] mode=%d candidates=%zu subsumed=%zu kept=%zu evaluations=%lld removed=%lld "
                     "joins=%lld\n", chainMode, chainRows.size(), subsumed, chainRows.size() - subsumed, crEvals, crRemoved, crJoins);
    }
    // v1.8 rule counters: one line per rule, only when the rule is on (evaluations, see
    // ResolverCounters: a side refused in three rounds counts three times).
    if (rules.loneEvidence)
        std::fprintf(stderr, "[lone-evidence] enabled=1 refused=%lld linkBar=%.3f\n", loneEvidenceRefused, linkBar);
    if (rrVoterRules)
        std::fprintf(stderr,
            "[rr-rules] enabled=1 ambiguousAll=%d reachAll=%d trivialSuffix=%d weight=%d supportRatio=%.3f "
            "contestedEvals=%lld silenced=%lld outOfReach=%lld shared=%lld weightEvals=%lld weightRefused=%lld "
            "weightAccepted=%lld pairModel=%d\n",
            rules.spadesRrAmbiguousAll ? 1 : 0, rules.spadesRrReachAll ? 1 : 0, rules.spadesRrTrivialSuffix ? 1 : 0,
            rules.spadesRrWeight ? 1 : 0, rules.spadesRrSupportRatio, rrEvals, rrSilenced, rrOutOfReach, rrShared,
            rrWeightEvals, rrWeightRefused, rrWeightAccepted, pairModelOn ? 1 : 0);
    if (jg.any())
        std::fprintf(stderr,
            "[join-guards] weakCore=%d anchorNonCore=%d loopDominance=%d coreLookthrough=%d armCore=%d linkageVeto=%d "
            "routeLinked=%d threadReach=%d directRepeat=%d | weakCoreRefused=%lld loopRefused=%lld loopDominated=%lld "
            "dominanceAccepted=%lld dominanceRefused=%lld threadReachRefused=%lld directRepeatRefused=%lld "
            "linkEvals=%lld linked=%lld vetoed=%lld unconfirmed=%lld tooLong=%lld noData=%lld "
            "routeLinkedEvals=%lld byLinkage=%lld byDepth=%lld unphased=%lld\n",
            jg.weakCoreGuard ? 1 : 0, jg.anchorNonCore ? 1 : 0, jg.loopDominance ? 1 : 0, jg.coreLookthrough ? 1 : 0,
            jg.armCore ? 1 : 0, jg.linkageVeto ? 1 : 0, jg.routeLinked ? 1 : 0, jg.threadReach ? 1 : 0,
            jg.directRepeatGuard ? 1 : 0, weakCoreRefused, loopRefused, loopDominated, dominanceAccepted,
            dominanceRefused, threadReachRefused, directRepeatRefused, linkEvals, linkLinked, linkVetoed,
            linkUnconfirmed, linkTooLong, linkNoData, routeLinkedEvals, routeLinkedByLinkage, routeLinkedByDepth,
            routeUnphased);
    if (rules.pairBarLocal)
        std::fprintf(stderr, "[pair-bar-local] enabled=1 evals=%lld raised=%lld lowered=%lld floor=%d fraction=%.2f globalBar=%.3f\n",
                     pbEvals, pbRaised, pbLowered, minLinkSupport_, detail::kPairBarLocalFraction, linkBarGlobal);
    if (rules.threadSupport)
        std::fprintf(stderr,
            "[thread-support] enabled=1 belowExpected=%lld contradicted=%lld partnerBelowBar=%lld "
            "fraction=%.2f floor=%.0f contraryPairs=%.0f meanReadLen=%.1f\n",
            threadBelowExpected, threadContradicted, threadPartnerBelowBar, detail::kThreadSupportFraction,
            detail::kThreadSupportFloor, detail::kThreadContraryPairs, meanReadLen);
    // 1.4-dev: the package counters are printed on every run, zeros included, with a trailing
    // enabled= field (OBJECTIVE A2); the leading fields are the package's own.
    std::fprintf(stderr,
        "[onesidedtie] weakNominations=%lld weakJoins=%lld refusedLongBranching=%lld "
        "refusedTwoSided=%lld refusedPartnerNotDecisive=%lld threadPreferred=%lld long=%zu enabled=%d\n",
        dbgWeakNom, dbgWeakJoin, dbgWeakLongBranch, dbgWeakTwoSided, dbgWeakPartner, dbgWeakThread,
        oneSidedLongBp, oneSidedTie ? 1 : 0);
    std::fprintf(stderr, "[tiesingleexit] exempted=%lld refusedLong=%lld long=%zu enabled=%d\n",
                 dbgSingleExit, dbgSingleExitLong,
                 tieSingleExitLong == std::numeric_limits<size_t>::max() ? size_t(0) : tieSingleExitLong,
                 tieSingleExit ? 1 : 0);
    std::fprintf(stderr, "[fallbackmatching] kept=%lld refused=%lld enabled=%d\n", dbgFbmKept, dbgFbmRefused,
                 fallbackMatchingOnly ? 1 : 0);
    if (joinTrace_) std::fprintf(stderr,
        "[jointrace-ext] jointraceWithCands=%lld fallbackProposals=%lld fallbackRefused=%lld\n",
        dbgJtExt, dbgFbTraced, dbgFbTracedRefused);

    if (env::present("TESSERACT_DEBUG_RESOLVE")) {
        std::fprintf(stderr,
                     "      [debug] continuation outcomes: ok=%lld no-candidate=%lld "
                     "low-support=%lld tie=%lld mid-chain=%lld by-coverage=%lld matched=%lld "
                     "short-dest=%lld unspanned=%lld lone-repeat=%lld  (tie mean best=%.1f second=%.1f)\n",
                     dbgOk, dbgNoCand, dbgLowSupport, dbgTie, dbgMidChain, dbgCoverage, dbgMatched,
                     dbgShortDest, dbgUnspanned, dbgLoneRepeat,
                     dbgTie ? static_cast<double>(dbgTieBest) / static_cast<double>(dbgTie) : 0.0,
                     dbgTie ? static_cast<double>(dbgTieSecond) / static_cast<double>(dbgTie) : 0.0);
    }

    // RJ (TESSERACT_REPEAT_JOINT, default 0; src/repeat_joint.h): all repeats solved together, on the chains
    // the rounds above built. The ports it returns were joined one way here and another way above: they
    // stay open, also for the scaffolder.
    std::set<uint64_t> jointOpen;
    if (const int jointMode = static_cast<int>(env::integer("TESSERACT_REPEAT_JOINT", 0)); jointMode != 0 && !libGuardFired_ && medianCoverage_ > 0) {
        rjoint::Input joint;
        joint.graph = &g_;
        joint.reads = &reads_;
        joint.threads = threads_;
        joint.mode = jointMode;
        joint.word = kMap_;
        joint.lookup = [&](const Kmer& canon, uint32_t& u, uint32_t& pos, int& strand) {
            const uint64_t place = index_.find(canon.w[0]);   // kMap_ <= 31: one word holds it
            if (place == UniqueWords::kNone) return false;
            u = idxUnitig(place); pos = idxPos(place); strand = idxStrand(place);
            return true;
        };
        joint.ahead = [&](const Kmer& canon, int stage) { index_.ahead(canon.w[0], stage); };
        joint.anchor.assign(n, 0);
        joint.seed.assign(n, 0);
        for (uint32_t u = 0; u < n; ++u) {
            joint.seed[u] = anchorable(u);
            joint.anchor[u] = joint.seed[u] && g_.nodes[u].seq.size() >= 2 * ov + rjoint::kAnchorOwn &&
                              g_.nodes[u].coverage < rjoint::kAnchorDepth / kRepeatMultiplier * repeatThresholdOf(u);
        }
        joint.fixed = settledPorts;
        // Nor does the joint table count a pair from a unitig to its own next copy. Where such pairs over a direct loop reach the bar, the unitig
        // stands more than once and is not joined as if it stood once.
        if (ownLoop_ && insert_.usable && sameFrags_.size() == n)
            for (uint32_t u = 0; u < n; ++u) {
                if (!joint.anchor[u]) continue;
                int wraps = 0;
                for (const Link& x : g_.exits(u, 0)) {
                    const uint64_t X = orientedId(x.to, UnitigGraph::enterOrient(x));
                    for (const Link& b : g_.exits(x.to, orientOf(X)))
                        if (x.to != u && b.to == u && UnitigGraph::enterOrient(b) == 0) {
                            const int w = rival::wrapCount(sameFrags_[u], static_cast<int>(addedLen(orientedId(u, 0)) + addedLen(X)),
                                                           insert_.minPlausible, insert_.maxPlausible);
                            if (w >= linkBarGlobal && !(ownLoopStray_ && ownLoopStray_(u, static_cast<int>(addedLen(X))))) wraps = std::max(wraps, w);
                        }
                }
                if (wraps >= linkBarGlobal) { fired::add(fired::OwnLoop, 1, "unitig=" + std::to_string(u) + " length=" + std::to_string(g_.nodes[u].seq.size()) + " pairs_to_its_own_copy=" + std::to_string(wraps)); joint.fixed.push_back(rjoint::port(u, 0)); joint.fixed.push_back(rjoint::port(u, 1)); }
            }
        for (const rjoint::Port p : rjoint::run(joint, chains)) jointOpen.insert(p);
        if (jointMode == 1) reindex();
    }

    // TESSERACT_ARM_DENIED (arm_denied.h): the joins over a shared piece that the arm's own fragments deny. Here every chain is finished, and nothing is scaffolded yet: an end that
    // is freed looks for its own partner there.
    armdenied::Bars armBars;
    if constexpr (kMeta) if (armDenied_ != 0 && insert_.usable && !libGuardFired_) {
        armdenied::Setting how;
        how.act = armDenied_ == 2;
        how.trace = joinTrace_;
        how.threads = threads_;
        how.reach = static_cast<size_t>(std::max(0, insert_.maxPlausible));
        how.prefix = defaults::commonPrefix();
        const double length = reads_.size() > 0 ? static_cast<double>(reads_.totalBases()) / static_cast<double>(reads_.size()) : 0;
        how.perDepth = length / std::max(1.0, length - k_ + 1);
        const armdenied::Stats said = armdenied::run(g_, chains, how, armFragments_, armBars, [&](double bytes) {
            const long long free = util::freeMemoryBytes();
            return free <= 0 || bytes + armReading_ < static_cast<double>(free);
        });
        armdenied::logStats(said, how.act);
        if (!said.room) util::leftOut("the joins that an arm's own fragments deny", "not enough memory");
        if (how.act) reindex();
    }

    // ---- scaffolding -----------------------------------------------------
    // Chain ends with strong paired support but no path through the graph are
    // joined across a gap of Ns whose length comes from the fragment model.
    // Each chain has two ports; a join consumes one port at each end, so the
    // accepted joins form simple paths that are then walked in order.
    const size_t nc = chains.size();
    std::vector<uint32_t> joinTo(nc * 2, UINT32_MAX);   // port -> port
    std::vector<int> joinGap(nc * 2, 0);
    // Per accepted join, both ports: the unfloored estimate behind joinGap (release frame:
    // true gap + k-1), its standard error, whether the fix 20 estimate says the flanks
    // overlap or abut (true gap <= 0), and its support (fix 13's cycle break).
    std::vector<int> joinEst(nc * 2, 0);
    std::vector<double> joinSigma(nc * 2, 0.0);
    std::vector<char> joinOverlapEst(nc * 2, 0);
    std::vector<double> joinScore(nc * 2, 0.0);
    std::vector<int> joinOverlap(nc * 2, -1);   // TESSERACT_SCAFFOLD_ODDS: the proven exact overlap, 0 = none; -1 = not judged
    // fix 20 counters (always printed).
    size_t geJoins = 0, geEstimated = 0, geChanged = 0, geFloor1 = 0, geOverlapEst = 0, geSkippedNoMean = 0;
    std::vector<int> geShift;

    // fix 20: forced insert bounds (TESSERACT_QC_INSERT) without a fitted model leave
    // insert_.mean at 0, so every gap would be -span-dist: skip scaffolding instead.
    const bool noFittedMean = haveForcedBounds_ && insert_.observations == 0;
    if (scaffolding_ && insert_.usable && fixGapEstimate && noFittedMean) geSkippedNoMean = 1;

    if (scaffolding_ && insert_.usable && !(fixGapEstimate && noFittedMean)) {
        reindex();
        struct End { uint64_t oriented; std::vector<uint64_t> members; std::vector<size_t> dist; };
        std::vector<End> ends(nc * 2);
        for (uint32_t c = 0; c < nc; ++c) {
            if (chains[c].empty()) continue;
            for (int e = 0; e < 2; ++e) {
                if (deepPort(c, e)) continue;   // no members: the port scaffolds with nothing
                std::vector<uint64_t> tailFirst;
                if (e == 1) tailFirst.assign(chains[c].begin(), chains[c].end());
                else {
                    for (size_t i = chains[c].size(); i-- > 0;) tailFirst.push_back(flip(chains[c][i]));
                }
                End& E = ends[c * 2 + e];
                E.oriented = tailFirst.back();
                if (!jointOpen.empty() && jointOpen.count(rjoint::port(unitigOf(E.oriented), orientOf(E.oriented) == 0 ? 1 : 0))) continue;
                size_t acc = 0;
                for (size_t i = tailFirst.size(); i-- > 0;) {
                    if (static_cast<double>(acc) > reach) break;
                    E.members.push_back(tailFirst[i]);
                    E.dist.push_back(acc);
                    acc += addedLen(tailFirst[i]);
                }
            }
        }

        // The port an oriented unitig represents when a fragment enters it.
        std::unordered_map<uint64_t, uint32_t> entryOf;
        for (uint32_t c = 0; c < nc; ++c) {
            if (chains[c].empty()) continue;
            if (!deepPort(c, 0)) entryOf[chains[c].front()] = c * 2 + 0;
            if (!deepPort(c, 1)) entryOf[flip(chains[c].back())] = c * 2 + 1;
        }

        struct Best { uint32_t partner = UINT32_MAX; double score = 0; int gap = 0; };
        std::vector<Best> best(ends.size());
        // M5 / M10: each port's second-best partner (the strongest partner other than `best`;
        // ties to the lowest port, as for the best). Filled only with the rule or the ledger on.
        struct RunnerUp { uint32_t partner = UINT32_MAX; double score = 0; };
        std::vector<RunnerUp> runnerUp(rules.scafRunnerUp || ledgerOn ? ends.size() : 0);
        for (size_t idx = 0; idx < ends.size(); ++idx) {
            const End& E = ends[idx];
            if (E.members.empty()) continue;
            // Anything reachable through the graph was already handled by chain
            // extension; scaffolding only spans true gaps.
            std::vector<std::vector<uint64_t>> reachable;
            enumerate(E.oriented, reachable);
            std::unordered_map<uint64_t, char> viaGraph;
            for (const auto& r : reachable) viaGraph[r.back()] = 1;

            std::unordered_map<uint32_t, std::vector<int>> gaps;
            for (size_t m = 0; m < E.members.size(); ++m) {
                auto it = support_.find(E.members[m]);
                if (it == support_.end()) continue;
                for (const auto& kv : it->second) {
                    if (viaGraph.count(kv.first)) continue;
                    auto pt = entryOf.find(kv.first);
                    if (pt == entryOf.end()) continue;
                    if (pt->second / 2 == idx / 2) continue;   // same chain
                    for (int32_t span : kv.second) {
                        const int gap = static_cast<int>(insert_.mean) - span -
                                        static_cast<int>(E.dist[m]);
                        if (gap < -static_cast<int>(ov) || gap > insert_.maxPlausible) continue;
                        gaps[pt->second].push_back(gap);
                    }
                }
            }
            // `gaps` is an unordered_map fed from support_, whose insertion
            // order depends on which thread saw a read pair first. A strict >
            // therefore let two partners tied on supporting-pair count be
            // settled by iteration order, changing both the partner and the
            // gap with the thread count. The port breaks the tie instead.
            for (auto& kv : gaps) {
                const double score = static_cast<double>(kv.second.size());
                if (score > best[idx].score ||
                    (score == best[idx].score && kv.first < best[idx].partner)) {
                    ::steady::sort(kv.second.begin(), kv.second.end());
                    best[idx].score = score;
                    best[idx].partner = kv.first;
                    best[idx].gap = kv.second[kv.second.size() / 2];
                }
            }
            if (!runnerUp.empty()) {
                for (const auto& kv : gaps) {
                    if (kv.first == best[idx].partner) continue;
                    const double score = static_cast<double>(kv.second.size());
                    if (score > runnerUp[idx].score ||
                        (score == runnerUp[idx].score && kv.first < runnerUp[idx].partner)) {
                        runnerUp[idx].score = score;
                        runnerUp[idx].partner = kv.first;
                    }
                }
            }
        }

        // How many spanning pairs a join needs. A fixed count cannot be right
        // at both ends of the depth range: the number of pairs crossing a
        // junction scales with coverage, so a flat 5 is nearly unreachable on a
        // 40x library and trivially met on a 200x one. On one panel isolate 153
        // of the 173 dead ends that found a partner were rejected on this
        // threshold alone -- the mutual-best rule turned away none of them.
        // Scaling with the observed depth keeps the evidence bar constant in
        // the units that matter, with a floor of 3 so a shallow library still
        // needs corroboration.
        const double scafOverride = env::real("TESSERACT_SCAF_SUPPORT", 0.0);
        const double minScaffoldSupport =
            scafOverride > 0 ? scafOverride
            : minScaffoldSupport_ > 0
                ? static_cast<double>(minScaffoldSupport_)
                : std::min(10.0, std::max(3.0, medianCoverage_ * 0.06));
        // M10: one row per scaffold decision of a port (ledger-only). The port's unitig is the
        // chain-end unitig facing the gap; the rival is the port's second-best partner.
        auto scaffoldRow = [&](uint32_t idx, const char* decision, const char* reason) {
            if (!ledgerOn) return;
            const Best& b = best[idx];
            const uint64_t fromO = ends[idx].oriented;
            const uint64_t toO = flip(ends[b.partner].oriented);
            const bool mutual = best[b.partner].partner == idx;
            const RunnerUp& r = runnerUp[idx];
            ledgerJoin("scaffold", unitigOf(fromO), leaveEnd(fromO), unitigOf(toO), enterEnd(toO),
                         b.score, mutual ? best[b.partner].score : ledger::kNA,
                         r.partner != UINT32_MAX ? static_cast<long long>(unitigOf(ends[r.partner].oriented)) : -1,
                         r.partner != UINT32_MAX ? r.score : ledger::kNA, -1, "", decision, reason);
        };
        long long scafRunnerUpRefused = 0, scafMustOverlapRefused = 0, scafMustOverlapKept = 0, scafMustOverlapVerified = 0;
        for (uint32_t idx = 0; idx < best.size(); ++idx) {
            const Best& b = best[idx];
            if (b.partner == UINT32_MAX) continue;
            if (b.score < minScaffoldSupport) { scaffoldRow(idx, "refuse", "below_scaffold_support"); continue; }
            if (best[b.partner].partner != idx) { scaffoldRow(idx, "refuse", "not_mutual_best"); continue; }      // must be mutual
            if (joinTo[idx] != UINT32_MAX || joinTo[b.partner] != UINT32_MAX) continue;
            // M5 (TESSERACT_SCAF_RUNNERUP, default off). Mutual best above a floor says nothing
            // about how close each port's second-best partner was: a port with 7 pairs to one
            // chain and 6 to another is joined as readily as one with 7 and 0. With the rule
            // the winner must beat the runner-up of BOTH ports by --tie-ratio, the ratio a
            // contested graph join needs. Refused once per join (from its lower port).
            if (rules.scafRunnerUp &&
                (!detail::scaffoldBeatsRunnerUp(b.score, runnerUp[idx].score, tieRatio_) ||
                 !detail::scaffoldBeatsRunnerUp(best[b.partner].score, runnerUp[b.partner].score, tieRatio_))) {
                if (idx < b.partner) {
                    ++scafRunnerUpRefused;
                    scaffoldRow(idx, "refuse", "runner_up_within_tie_ratio");
                    scaffoldRow(b.partner, "refuse", "runner_up_within_tie_ratio");
                }
                continue;
            }
            // TESSERACT_SPADES_SCAF_MUST_OVERLAP (the port specification 5.14, default off). A scaffold join is
            // written as Ns. When the pairs put the two ends more than 3 standard errors INTO each
            // other (true gap below -3 sigma) an N-run is the wrong claim: the join is kept only if
            // the flank sequences really share an overlap that the estimate does not contradict,
            // and refused otherwise (the pairs then cannot belong to one adjacency). Decided here,
            // at the join, on both ports' estimates (numbering independent), once per join.
            if (rules.spadesScafMustOverlap) {
                const uint32_t q = b.partner;
                const double sigma = 1.2533 * insert_.stddev / std::sqrt(std::max(1.0, std::max(b.score, best[q].score)));
                const double est = std::floor((static_cast<double>(b.gap) + static_cast<double>(best[q].gap)) / 2.0 + 0.5);
                const double trueGap = est - static_cast<double>(ov);   // estimates are in the release frame: true gap + k-1
                if (detail::scaffoldMustOverlap(trueGap, sigma)) {
                    const uint64_t leftO = ends[idx].oriented;
                    const uint64_t rightO = flip(ends[q].oriented);
                    const size_t overlap = detail::longestFlankOverlap(g_.oriented(unitigOf(leftO), orientOf(leftO)),
                                                                       g_.oriented(unitigOf(rightO), orientOf(rightO)), ov);
                    if (!detail::overlapVerifiesEstimate(overlap, trueGap, sigma)) {
                        if (idx < q) {
                            ++scafMustOverlapRefused;
                            scaffoldRow(idx, "refuse", "must_overlap_no_verified_overlap");
                            scaffoldRow(q, "refuse", "must_overlap_no_verified_overlap");
                        }
                        continue;
                    }
                    if (idx < q) ++scafMustOverlapVerified;
                } else if (idx < q) ++scafMustOverlapKept;
            }
            scaffoldRow(idx, "accept", "mutual_best");
            joinTo[idx] = b.partner;
            joinTo[b.partner] = idx;
            joinGap[idx] = std::max(1, b.gap);
            joinGap[b.partner] = joinGap[idx];
            joinEst[idx] = joinEst[b.partner] = b.gap;
            joinSigma[idx] = joinSigma[b.partner] =
                1.2533 * insert_.stddev / std::sqrt(std::max(1.0, b.score));
            joinScore[idx] = joinScore[b.partner] = std::min(b.score, best[b.partner].score);
            ++geJoins;
            if (b.gap < 1) ++geFloor1;
        }
        // TESSERACT_SCAFFOLD_ODDS (default 0; 1 = act, 2 = audit): ends the count above left open are joined
        // where the links are at least 100 times as likely between neighbours as by any other explanation.
        const long scaffoldOddsMode = env::integer("TESSERACT_SCAFFOLD_ODDS", 0);
        if (scaffoldOddsMode != 0)
            for (const OddsJoin& j : scaffoldOdds(chains, joinTo, deepUsed)) {
                const uint64_t fromO = ends[j.a].oriented, toO = flip(ends[j.b].oriented);
                if (ledgerOn)
                    ledgerJoin("scaffold", unitigOf(fromO), leaveEnd(fromO), unitigOf(toO), enterEnd(toO), j.links, j.links, -1,
                               ledger::kNA, -1, "", scaffoldOddsMode == 1 ? "accept" : "defer", "scaffold_odds");
                if (scaffoldOddsMode != 1) continue;
                // release frame: true gap + (k - 1)
                const int gap = j.gap + static_cast<int>(ov);
                joinTo[j.a] = j.b;
                joinTo[j.b] = j.a;
                for (const uint32_t p : {j.a, j.b}) {
                    best[p] = Best{p == j.a ? j.b : j.a, static_cast<double>(j.links), gap};
                    joinGap[p] = std::max(1, gap);
                    joinEst[p] = gap;
                    joinSigma[p] = 1.2533 * insert_.stddev / std::sqrt(static_cast<double>(std::max(1, j.links)));
                    joinScore[p] = j.links;
                    joinOverlap[p] = j.overlap;
                }
                ++geJoins;
                if (gap < 1) ++geFloor1;
            }
        if (rules.spadesScafMustOverlap)
            std::fprintf(stderr, "[scaf-must-overlap] enabled=1 refused=%lld keptNoOverlapClaimed=%lld keptVerifiedOverlap=%lld sigmas=%.1f\n",
                         scafMustOverlapRefused, scafMustOverlapKept, scafMustOverlapVerified, detail::kMustOverlapSigmas);
        if (rules.scafRunnerUp)
            std::fprintf(stderr, "[scaf-runnerup] enabled=1 refused=%lld tieRatio=%.3f\n", scafRunnerUpRefused, tieRatio_);

        // fix 20 (TESSERACT_FIX_GAP_ESTIMATE, default off). The release gap of a join is the
        // estimate of whichever port has the lower index -- the median over ITS members'
        // pairs to the partner's entry unitig -- so renumbering the nodes changes the N-run
        // (47/48 fixture replicates). Here both ports' estimates are averaged, which no
        // numbering can change; each is still the release estimate, so the release's
        // accuracy is kept. (The release estimate is also biased short where the insert
        // distribution is wide -- linking pairs are length-biased -- but that bias did not
        // follow any model on real libraries: MEASURED against the references, an analytic
        // spanning-conditioned correction moved one E. faecalis genome from -220 to +73 bp
        // but one A. baumannii genome from +3 to +336 bp, and a correction calibrated on
        // graph junctions does not transfer to scaffold gaps. Not corrected; see README.)
        // With fix 3, an estimate <= 0 without a verified flank overlap is written as an
        // unknown-length gap instead of a 1-N adjacency claim.
        if (fixGapEstimate) {
            for (uint32_t idx = 0; idx < joinTo.size(); ++idx) {
                const uint32_t q = joinTo[idx];
                if (q == UINT32_MAX || q < idx) continue;
                ++geEstimated;
                const double sum = static_cast<double>(best[idx].gap) + static_cast<double>(best[q].gap);
                const int est = static_cast<int>(std::floor(sum / 2.0 + 0.5));   // release frame
                if (est != joinEst[idx]) ++geChanged;
                geShift.push_back(est - joinEst[idx]);
                joinEst[idx] = joinEst[q] = est;
                joinGap[idx] = joinGap[q] = std::max(1, est);
                joinSigma[idx] = joinSigma[q] =
                    1.2533 * insert_.stddev / std::sqrt(std::max(1.0, std::max(best[idx].score, best[q].score)));
                const bool overlapEst = est - static_cast<int>(ov) <= 0;
                joinOverlapEst[idx] = joinOverlapEst[q] = overlapEst ? 1 : 0;
                if (overlapEst) ++geOverlapEst;
            }
        }
    }

    // ---- scaffold cycles (fix 13) ---------------------------------------------
    // Accepted joins give each port at most one partner and never pair a chain with
    // itself, so they form simple paths AND simple cycles (a circular element split at two
    // or more scaffold gaps). The emit walk below starts only at a free port, so a cycle
    // has no start, and the fallback after it renders the cycle's chains one by one: every
    // join in the cycle was accepted and is then silently dropped (no N-run, no
    // scaffoldJoins, no gap for the closer). Counted on every run (stderr only);
    // TESSERACT_FIX_SCAFFOLD_CYCLE=1 breaks each cycle once, at its weakest join (lowest
    // support; tie -> lowest port), so the rest is walked as one linear scaffold.
    size_t scCycles = 0, scChains = 0, scJoins = 0, scBases = 0, scBroken = 0;
    {
        std::vector<char> seenChain(nc, 0);
        for (uint32_t c = 0; c < nc; ++c) {
            if (seenChain[c] || chains[c].empty()) continue;
            if (joinTo[c * 2 + 0] == UINT32_MAX || joinTo[c * 2 + 1] == UINT32_MAX) continue;
            // Walk out of port 1; a cycle comes back to c through port 0. A walk that meets
            // a chain already seen, or a free port, is on a path (a cycle's chains are
            // reachable only from inside it, and the first visit walks all of it).
            std::vector<uint32_t> outPorts, members;
            uint32_t cur = c;
            int inPort = 0;
            bool isCycle = false;
            for (size_t steps = 0; steps <= nc; ++steps) {
                members.push_back(cur);
                seenChain[cur] = 1;
                const uint32_t out = cur * 2 + (inPort == 0 ? 1 : 0);
                const uint32_t partner = joinTo[out];
                if (partner == UINT32_MAX) break;
                outPorts.push_back(out);
                cur = partner / 2;
                inPort = static_cast<int>(partner % 2);
                if (cur == c) { isCycle = inPort == 0; break; }
                if (seenChain[cur]) break;
            }
            if (!isCycle) continue;
            ++scCycles;
            scChains += members.size();
            scJoins += outPorts.size();
            for (uint32_t m : members)
                for (size_t i = 0; i < chains[m].size(); ++i)
                    scBases += g_.nodes[unitigOf(chains[m][i])].seq.size() - (i ? ov : 0);
            if (joinTrace_) {
                std::fprintf(stderr, "[scafcycle-detail] cycle=%zu chains=", scCycles);
                for (size_t i = 0; i < members.size(); ++i)
                    std::fprintf(stderr, "%s%u:u%u", i ? "," : "", members[i], unitigOf(chains[members[i]].front()));
                std::fprintf(stderr, " joins=");
                for (size_t i = 0; i < outPorts.size(); ++i)
                    std::fprintf(stderr, "%s%u-%u:s%.0f:g%d", i ? "," : "", outPorts[i], joinTo[outPorts[i]],
                                 joinScore[outPorts[i]], joinGap[outPorts[i]]);
                std::fprintf(stderr, "\n");
            }
            // M10: an accepted scaffold join that is not written after all (ledger-only).
            auto cycleRow = [&](uint32_t port, const char* reason) {
                if (!ledgerOn) return;
                auto tail = [&](uint32_t pt) {
                    return pt % 2 == 1 ? chains[pt / 2].back() : flip(chains[pt / 2].front());
                };
                const uint64_t fromO = tail(port), toO = flip(tail(joinTo[port]));
                ledgerJoin("scaffold", unitigOf(fromO), leaveEnd(fromO), unitigOf(toO), enterEnd(toO),
                             joinScore[port], ledger::kNA, -1, ledger::kNA, -1, "", "refuse", reason);
            };
            if (!fixCycleBreak) {
                for (uint32_t p : outPorts) cycleRow(p, "scaffold_cycle_not_emitted");
                continue;
            }
            uint32_t weakest = outPorts.front();
            for (uint32_t p : outPorts) {
                const uint32_t lo = std::min(p, joinTo[p]);
                const uint32_t wlo = std::min(weakest, joinTo[weakest]);
                if (joinScore[p] < joinScore[weakest] || (joinScore[p] == joinScore[weakest] && lo < wlo))
                    weakest = p;
            }
            const uint32_t other = joinTo[weakest];
            cycleRow(weakest, "scaffold_cycle_broken_at_weakest_join");
            joinTo[weakest] = joinTo[other] = UINT32_MAX;
            joinGap[weakest] = joinGap[other] = 0;
            ++scBroken;
        }
    }

    // ---- emit ------------------------------------------------------------
    std::vector<char> placed(n, 0);
    std::vector<char> done(nc, 0);

    // fix 3 (TESSERACT_FIX_GAP_FLANK, default off). The first unitig after a scaffold N-gap
    // is not graph-adjacent to what precedes it -- the Ns are -- yet the release renders
    // it like a graph successor and drops its first k-1 bases, while joinGap estimates the
    // true gap PLUS k-1 (span = consumedU + consumedV - (k-1)), so the Ns stand in for
    // those real bases and the GFA P-line (gN + the WHOLE segment) spells k-1 more than
    // the FASTA. A gap the gap filler closes gets those bases back (it spells everything
    // between its seed and a target k-mer that lies wholly in full-depth sequence); a gap
    // it leaves open loses them. Rendering the unitig whole here instead moved the
    // filler's target onto the dropout tip and cost closures (MEASURED, one E. cloacae
    // genome: 15 -> 10 of 32 closed with emission's back-off on). So the resolver
    // keeps the release layout, which is what the filler sees, and records per gap what an
    // OPEN gap must look like; restoreGapFlanks() applies it after gap filling: the
    // unitig's first k-1 bases back, and the N-run = joinGap - (k-1), the estimated true
    // gap. Two flanks may genuinely overlap by fewer than k-1 bases (a dropout of a few
    // k-mers); an exact suffix/prefix overlap of L >= kMinFlankOverlap bases that the
    // estimate does not contradict is restored once and the gap is one N. An estimate
    // <= 0 without such an overlap is one N, or, with fix 20, an unknown-length gap of
    // kUnknownGapN Ns. curPath.gaps carries the open-gap count, so for an open gap FASTA,
    // AGP and the GFA P-line agree (an overlap-case trim of L bases cannot be expressed in
    // a GFA1 P-line; counted as pLineOverspell).
    int flankJoin = 0;            // > 0: the next piece follows the gap of port flankPort
    uint32_t flankPort = 0;
    int flankOpen = 0;            // Ns an open gap gets
    size_t flankNStart = 0;       // where the Ns of that gap begin in seq
    size_t gfGaps = 0, gfKept = 0, gfOverlapGaps = 0, gfOverlapBases = 0, gfFloor1 = 0;
    size_t gfUnknown = 0, gfOverlapRejected = 0;
    // fix 24 (TESSERACT_FIX_COV_CONTRIB, default off): shadow sums of both weightings.
    double cvRelW = 0, cvConW = 0;
    size_t cvRelL = 0, cvConL = 0, cvPaths = 0, cvOff10 = 0;
    auto notePathCov = [&]() {
        if (cvRelL && cvConL) {
            const double a = cvRelW / static_cast<double>(cvRelL), b = cvConW / static_cast<double>(cvConL);
            ++cvPaths;
            if (a > 0 && b > 0 && std::max(a / b, b / a) > 1.10) ++cvOff10;
        }
        cvRelW = cvConW = 0;
        cvRelL = cvConL = 0;
    };

    ResolvedPath curPath;
    // option package MERGE (GAP x ENDS), 1.4-dev: the overlap bases fix 3 (TESSERACT_FIX_GAP_FLANK, alias
    // TESSERACT_GAP_KEEP_FLANK) trims from the first unitig after a gap when restoreGapFlanks()
    // runs, by curPath index, so endBody() below measures the N-free bases finally emitted.
    std::vector<std::pair<size_t, size_t>> flankDrops;
    auto renderChain = [&](uint32_t c, bool flipped, std::string& seq,
                           double& covWeighted, size_t& covLen) {
        const size_t sz = chains[c].size();
        for (size_t i = 0; i < sz; ++i) {
            const uint64_t oid = flipped ? flip(chains[c][sz - 1 - i]) : chains[c][i];
            curPath.oriented.push_back(oid);
            curPath.gaps.push_back(0);
            const uint32_t u = unitigOf(oid);
            const std::string piece = g_.oriented(u, orientOf(oid));
            size_t added = 0;   // bases of this piece appended to seq (Ns excluded)
            if (seq.empty()) { seq = piece; added = piece.size(); }
            else if (flankJoin > 0) {
                // fix 3: the first piece after an N-gap (reached only with the fix on). The
                // A side is seq up to the Ns.
                size_t L = 0;
                const size_t lmax = std::min(ov, std::min(flankNStart, piece.size()));
                for (size_t l = lmax; l > 0; --l)
                    if (seq.compare(flankNStart - l, l, piece, 0, l) == 0) { L = l; break; }
                const long dEst = static_cast<long>(joinEst[flankPort]) - static_cast<long>(ov);
                bool trim = false;
                if (L >= kMinFlankOverlap) {
                    // An overlap the estimate does not contradict (3 standard errors, plus
                    // slack for the release estimator's short bias).
                    if (static_cast<double>(dEst + static_cast<long>(L)) <= 3.0 * joinSigma[flankPort] + 20.0)
                        trim = true;
                    else ++gfOverlapRejected;
                }
                if (joinOverlap[flankPort] >= 0) {   // judged with the links: shared bases go only where the overlap is proven
                    L = static_cast<size_t>(joinOverlap[flankPort]);
                    trim = L > 0 && L <= lmax && seq.compare(flankNStart - L, L, piece, 0, L) == 0;
                }
                int nN = 1;
                if (trim) {
                    ++gfOverlapGaps;
                    gfOverlapBases += L;
                    // option package MERGE GAP x ENDS: after restoreGapFlanks() this piece is emitted less
                    // its L overlap bases; endBody() below subtracts them (flankDrops).
                    flankDrops.emplace_back(curPath.oriented.size() - 1, L);
                }
                else if (dEst >= 1) nN = static_cast<int>(dEst);
                else if (fixGapEstimate) { nN = kUnknownGapN; ++gfUnknown; }
                else ++gfFloor1;
                const size_t from = trim ? L : 0;
                GapFlankRecord rec;
                const size_t lc = std::min(kGapFlankContext, flankNStart);
                rec.left = seq.substr(flankNStart - lc, lc);
                rec.nWritten = flankJoin;
                rec.nOpen = nN;
                stats_.gapBases += static_cast<size_t>(nN);   // what the scaffold keeps, not the Ns written below for the filler
                rec.restore = piece.substr(from, ov - from);
                GapNote& note = rec.note;
                note.kind = trim ? GapNote::Length::Overlap : dEst >= 1 ? GapNote::Length::Estimated : GapNote::Length::Unknown;
                note.measured = true;
                note.estimate = static_cast<int>(dEst);
                note.spread = joinSigma[flankPort];
                if (!trim) {
                    // As for an overlap above: 3 standard errors, and slack for the short bias of the estimate.
                    const double slack = 3.0 * note.spread + 20.0;
                    const RepeatBetween r = repeatBetween(g_, curPath.oriented[curPath.oriented.size() - 2], oid,
                                                          static_cast<double>(dEst) - slack, static_cast<double>(dEst) + slack);
                    note.repeat = r.unitig;
                    note.copies = r.copies;
                }
                gapFlank_.push_back(std::move(rec));   // `right` is filled once the chain is rendered
                // The release layout: the Ns already written stand for this piece's first k-1.
                seq += piece.substr(ov);
                added = piece.size() - ov;
                ++gfGaps;
                gfKept += ov - from;
                flankOpen = nN;
                flankJoin = 0;
            } else {
                seq += piece.substr(ov);
                added = piece.size() - ov;
            }
            const double cov = g_.nodes[u].coverage;
            cvRelW += cov * static_cast<double>(piece.size());
            cvRelL += piece.size();
            cvConW += cov * static_cast<double>(added);
            cvConL += added;
            // fix 24 (TESSERACT_FIX_COV_CONTRIB): weight by the bases the piece contributes
            // (whole first piece, piece-(k-1) after, whole after an N-gap under fix 3), as
            // extendByCommonPrefix already does. The release weights by the full length,
            // so a k-long connector that adds one base carries k bases of weight
            // (one N. meningitidis contig: 668x reported vs 62x contributed).
            const size_t w = fixCovContrib ? added : piece.size();
            covWeighted += cov * static_cast<double>(w);
            covLen += w;
            placed[u] = 1;
        }
        if (sz > 1) stats_.unitigsJoined += sz - 1;
    };

    // A contig that stops because its only exit enters a multi-entrance repeat
    // can absorb that repeat regardless of which copy it belongs to: every
    // continuation the graph offers begins with the same sequence, so appending
    // it decides nothing. This recovers the repeat copy at this locus -- which
    // would otherwise be represented once and counted as missing everywhere
    // else -- and lengthens the contig, without choosing between candidates.
    // On by default: measured over 37 closed-reference isolates this raises
    // genome fraction from 98.83% to 99.02% with the duplication ratio
    // unchanged at 1.000, because the sequence it adds is sequence every
    // candidate continuation agreed on. Set to 0 to disable. 1.3.0 walked up to 3000 bp;
    // 1.4.0 walks 250 bp, from chain ends whose body reaches the insert size (ENDS-A,
    // PREFIX_MIN_BODY=reach below; src/defaults.h).
    const double kPrefixBudget = defaults::commonPrefix();
    // A chain owns each eligible anchor exactly once. Terminal context must
    // not make another copy of that anchor after chain arbitration declined
    // to join it. The owner is computed before any sequence is rendered, so
    // this decision does not depend on output order. Default-off experiment.
    const bool ownedAnchorPrefix = env::on("TESSERACT_OWNED_ANCHOR_PREFIX", false);
    // ---- evidence-backed terminal extension (option package, 2026-09-24; default OFF except
    //      PREFIX_MIN_BODY, which is reach by default since 1.4.0) ----
    // TESSERACT_PREFIX_MIN_BODY=<bp>|reach  certified starting context: walk an end only when the
    //   N-free path segment it continues carries at least that many bases ('reach' = the insert
    //   model's maxPlausible, i.e. the context is long enough to anchor the fragments that would
    //   vouch for it). Measured on the 250-bp walk: 8 of the 11 Q-clean misassemblies it added
    //   sit in contigs <= 1.4 kb that the walk lengthened, not in walked sequence.
    // TESSERACT_CERTIFIED_PREFIX=1  a step into an anchorable unitig is never taken (entering an
    //   anchor is a join claim arbitration owns and declined), and a step out of a walked unitig
    //   needs depth(next) >= TESSERACT_CERTIFIED_PREFIX_FLOW (default 0.8) * depth(current): fewer
    //   copies leaving a repeat than entering it means the other copies' exits are not in the graph.
    // 1.4-dev: read per call through the envflags table (fix 16), never cached in a static.
    // 1.4.0: PREFIX_MIN_BODY defaults to reach (src/defaults.h); =0 turns it off (1.3.0).
    const long kPrefixMinBody = defaults::prefixMinBody();   // 0 = off, -1 = fragment reach
    const bool kCertifiedPrefix = env::on("TESSERACT_CERTIFIED_PREFIX", false);
    const double kCertifiedFlow = env::real("TESSERACT_CERTIFIED_PREFIX_FLOW", 0.8);
    // TESSERACT_PREFIX_NO_REVISIT=1: a walk never enters a unitig (either orientation) already on this
    //   contig's path -- re-entering emitted sequence is a hairpin/cycle claim, not a common prefix.
    const bool kPrefixNoRevisit = env::on("TESSERACT_PREFIX_NO_REVISIT", false);
    size_t noRevisitStops = 0;
    const size_t minBodyBp = kPrefixMinBody < 0 ? static_cast<size_t>(reach)
                                                : static_cast<size_t>(kPrefixMinBody);
    size_t ctpAnchorStops = 0, ctpFlowStops = 0, minBodySkips = 0, minBodyChecked = 0;
    // option package MERGE self-check, JOIN_TRACE + MIN_BODY only (stderr): endBody(tail) vs the N-free tail of seq.
    size_t ebTails = 0, ebExact = 0, ebReleaseGapCut = 0, ebOther = 0;
    size_t pathBeforeTailWalk = 0;
    // N-free bases of curPath adjacent to one end, before any walk was appended.
    // option package MERGE: the sum counts one element in full and the rest at addedLen. Behind a scaffold gap
    // that is the N-free length finally emitted when fix 3 (TESSERACT_FIX_GAP_FLANK, alias
    // TESSERACT_GAP_KEEP_FLANK) gives the first unitig after the gap its k-1 bases back
    // (restoreGapFlanks, after gap filling), less the verified overlap fix 3 trims there
    // (flankDrops). With the fix off the formula is unchanged, so it still counts the k-1 bases
    // release drops after a gap, and ENDS alone is byte-identical.
    auto endBody = [&](bool head) -> size_t {
        const std::vector<uint64_t>& P = curPath.oriented;
        const std::vector<int>& Gp = curPath.gaps;
        const size_t n = std::min(pathBeforeTailWalk, P.size());
        size_t bp = 0;
        if (n == 0) return 0;
        if (!head) {
            for (size_t i = n; i-- > 0;) {
                bp += bp == 0 ? g_.nodes[unitigOf(P[i])].seq.size() : addedLen(P[i]);
                if (Gp[i] > 0) {                          // an N-gap precedes element i
                    for (const auto& d : flankDrops) if (d.first == i) bp -= d.second;
                    break;
                }
            }
        } else {
            for (size_t i = 0; i < n; ++i) {
                if (i > 0 && Gp[i] > 0) break;
                bp += bp == 0 ? g_.nodes[unitigOf(P[i])].seq.size() : addedLen(P[i]);
            }
        }
        return bp;
    };
    auto bodyAllowsWalk = [&](bool head) {
        if (kPrefixMinBody == 0 || kPrefixBudget <= 0) return true;
        ++minBodyChecked;
        if (endBody(head) >= minBodyBp) return true;
        ++minBodySkips;
        return false;
    };
    // TESSERACT_PAIR_ANCHORED_PREFIX=<m>|bar : a walk is kept only as far as read pairs vouch for it. A pair
    //   vouches when one mate is anchored (buildSupport) on a non-repeat unitig of the N-free contig body within
    //   fragment reach of the end, runs outward, and its mate -- reverse-complemented onto the outward strand --
    //   matches the body+walk window exactly past the body end, with a plausible fragment length.
    //   TESSERACT_PAIR_ANCHORED_MODE=node (default): a walked unitig is kept whole iff >= m mates reach into its
    //   novel bases and every unitig before it was kept (a unitig does not branch inside). =pos: the walk is cut
    //   at the m-th largest mate end, possibly inside a unitig (that unitig is then left out of the GFA path).
    const long paSetting = pairAnchoredPrefixSetting();
    const int paM = paSetting < 0 ? std::max(1, static_cast<int>(std::lround(linkBar)))
                                  : static_cast<int>(paSetting);
    const bool paPosMode = [] {
        const char* e = env::text("TESSERACT_PAIR_ANCHORED_MODE");   // node (default) | pos
        return e && std::string(e) == "pos";
    }();
    std::vector<uint32_t> paStart, paReads;       // CSR: reads anchored on each unitig
    if (paSetting != 0 && !readAnchors_.empty()) {
        paStart.assign(n + 1, 0);
        for (const Anchor& a : readAnchors_) if (a.mapped() && a.unitig < n) ++paStart[a.unitig + 1];
        for (size_t u = 0; u < n; ++u) paStart[u + 1] += paStart[u];
        paReads.resize(paStart[n]);
        std::vector<uint32_t> fill(paStart.begin(), paStart.end() - 1);
        for (size_t r = 0; r < readAnchors_.size(); ++r) {
            const Anchor& a = readAnchors_[r];
            if (a.mapped() && a.unitig < n) paReads[fill[a.unitig]++] = static_cast<uint32_t>(r);
        }
    }
    size_t paEnds = 0, paCapped = 0, paZero = 0, paBpWalk = 0, paBpKept = 0, paMates = 0;
    // body: outward-oriented N-free body (the last bases are adjacent to the walk); elems: outward oriented
    // unitigs of that body with their start offset in `body`; novel: the walked bases; cum: cumulative novel
    // bases per walked unitig. Returns the number of novel bases to keep.
    auto paKeep = [&](const std::string& body, const std::vector<std::pair<uint64_t, long>>& elems,
                      const std::string& novel, const std::vector<size_t>& cum) -> size_t {
        ++paEnds;
        paBpWalk += novel.size();
        const long reachL = static_cast<long>(reach);
        const size_t bw = std::min(body.size(), static_cast<size_t>(reachL) + 200);
        const long shift = static_cast<long>(body.size() - bw);          // body offset -> window offset
        const std::string W = body.substr(body.size() - bw) + novel;
        std::unordered_map<Kmer, int32_t, KmerHasher> wk;
        {
            Kmer f = 0; int valid = 0;
            for (size_t p = 0; p < W.size(); ++p) {
                const int c = baseCode(W[p]);
                if (c < 0) { valid = 0; continue; }
                f = pushBack(f, c, kMap_);
                if (++valid < kMap_) continue;
                const int32_t start = static_cast<int32_t>(p + 1 - static_cast<size_t>(kMap_));
                auto it = wk.find(f);
                if (it == wk.end()) wk.emplace(f, start); else it->second = -1;
            }
        }
        std::vector<long> ends;
        std::string mate;
        for (const auto& el : elems) {
            const uint32_t u = unitigOf(el.first);
            if (isRepeat(u) || u + 1 >= paStart.size()) continue;
            const long uLen = static_cast<long>(g_.nodes[u].seq.size());
            const long elStartW = el.second - shift;
            if (elStartW + uLen < 0) continue;
            for (uint32_t x = paStart[u]; x < paStart[u + 1]; ++x) {
                const uint32_t r = paReads[x];
                if (r >= 2 * reads_.pairCount()) continue;
                const Anchor& a = readAnchors_[r];
                const int d = orientOf(el.first);
                if (static_cast<int>(a.orient) != d) continue;            // must run outward
                const long rl = static_cast<long>(reads_.length(r));
                const long posOut = d == 0 ? a.pos : uLen - (a.pos + rl);
                const long aStart = elStartW + posOut;
                if (aStart < 0 || aStart >= static_cast<long>(bw)) continue;
                reads_.decode(r ^ 1, mate);
                const std::string m = reverseComplement(mate);         // outward strand
                const int ml = static_cast<int>(m.size());
                if (ml < kMap_) continue;
                // diagonal vote over spread probes, then exact extension from the last agreeing probe
                const int span = ml - kMap_;
                const int probes = std::min(kMaxProbes, span + 1);
                long bestDiag = 0; int bestVotes = 0, lastProbe = -1;
                long diags[kMaxProbes]; int votes[kMaxProbes]; int lastp[kMaxProbes]; int nd = 0;
                for (int t = 0; t < probes; ++t) {
                    const int rp = probes == 1 ? 0 : span * t / (probes - 1);
                    Kmer f = 0; bool ok = true;
                    for (int j = 0; j < kMap_; ++j) {
                        const int c = baseCode(m[static_cast<size_t>(rp + j)]);
                        if (c < 0) { ok = false; break; }
                        f = pushBack(f, c, kMap_);
                    }
                    if (!ok) continue;
                    auto it = wk.find(f);
                    if (it == wk.end() || it->second < 0) continue;
                    const long dg = static_cast<long>(it->second) - rp;
                    int q = 0;
                    while (q < nd && diags[q] != dg) ++q;
                    if (q == nd) { diags[nd] = dg; votes[nd] = 0; lastp[nd] = rp; ++nd; }
                    ++votes[q]; lastp[q] = std::max(lastp[q], rp);
                    if (votes[q] > bestVotes) { bestVotes = votes[q]; bestDiag = dg; lastProbe = lastp[q]; }
                }
                if (bestVotes < kMinVotes) continue;
                const long frag = bestDiag + ml - aStart;
                if (insert_.usable && (frag < insert_.minPlausible || frag > insert_.maxPlausible)) continue;
                long i = lastProbe + kMap_;
                while (i < ml && bestDiag + i < static_cast<long>(W.size()) &&
                       m[static_cast<size_t>(i)] == W[static_cast<size_t>(bestDiag + i)]) ++i;
                const long bEnd = bestDiag + i;
                if (bEnd <= static_cast<long>(bw)) continue;
                ends.push_back(bEnd - static_cast<long>(bw));
                ++paMates;
            }
        }
        ::steady::sort(ends.begin(), ends.end(), std::greater<long>());
        size_t keep = 0;
        if (static_cast<int>(ends.size()) >= paM && paM > 0) {
            if (paPosMode) {
                keep = std::min(novel.size(), static_cast<size_t>(ends[static_cast<size_t>(paM - 1)]));
            } else {
                size_t acc = 0;
                for (size_t c : cum) {
                    size_t reachIn = 0;
                    for (long e : ends) { if (e > static_cast<long>(acc)) ++reachIn; else break; }
                    if (static_cast<int>(reachIn) < paM) break;
                    acc = c;
                }
                keep = acc;
            }
        }
        if (keep < novel.size()) ++paCapped;
        if (keep == 0) ++paZero;
        paBpKept += keep;
        return keep;
    };
    // Truncates a walk that extendByCommonPrefix appended: `ext` holds `novelBefore` bases before the walk,
    // curPath holds `pathBefore` elements before it.
    auto paApply = [&](bool head, std::string& ext, size_t novelBefore, size_t pathBefore,
                       double& covW, size_t& covL, const std::string& scaffold, size_t scaffoldEnd) {
        if (paSetting == 0 || readAnchors_.empty()) return;
        if (curPath.oriented.size() <= pathBefore) return;
        std::vector<uint64_t> walked(curPath.oriented.begin() + static_cast<std::ptrdiff_t>(pathBefore),
                                     curPath.oriented.end());
        std::vector<size_t> cum;
        size_t c = 0;
        for (uint64_t o : walked) { c += addedLen(o); cum.push_back(c); }
        const std::string novel = ext.substr(novelBefore);
        // outward N-free body and its outward-oriented elements with start offsets in it
        std::string body;
        std::vector<std::pair<uint64_t, long>> elems;
        const std::vector<uint64_t>& P = curPath.oriented;
        const std::vector<int>& Gp = curPath.gaps;
        if (!head) {
            size_t lastN = scaffold.find_last_of("Nn", scaffoldEnd ? scaffoldEnd - 1 : 0);
            const size_t from = (lastN == std::string::npos || scaffoldEnd == 0) ? 0 : lastN + 1;
            body = scaffold.substr(from, scaffoldEnd - from);
            long end = static_cast<long>(body.size());
            for (size_t i = pathBefore; i-- > 0;) {
                const long len = static_cast<long>(g_.nodes[unitigOf(P[i])].seq.size());
                elems.push_back({P[i], end - len});
                end -= len - static_cast<long>(ov);
                if (Gp[i] > 0 || end - static_cast<long>(ov) < 0) break;
            }
        } else {
            size_t firstN = scaffold.find_first_of("Nn");
            const size_t to = std::min(firstN == std::string::npos ? scaffold.size() : firstN, scaffoldEnd);
            body = reverseComplement(scaffold.substr(0, to));
            long startFwd = 0;
            for (size_t i = 0; i < pathBefore; ++i) {
                if (i > 0 && Gp[i] > 0) break;
                const long len = static_cast<long>(g_.nodes[unitigOf(P[i])].seq.size());
                if (startFwd + len > static_cast<long>(to)) break;
                elems.push_back({flip(P[i]), static_cast<long>(to) - (startFwd + len)});
                startFwd += len - static_cast<long>(ov);
            }
        }
        const size_t keep = paKeep(body, elems, novel, cum);
        if (keep >= novel.size()) return;
        // drop the walked unitigs (and their coverage) beyond `keep`; a partial unitig leaves the path
        size_t acc = 0, keepNodes = 0;
        for (size_t i = 0; i < walked.size(); ++i) {
            const size_t add = addedLen(walked[i]);
            if (acc + add <= keep) { acc += add; keepNodes = i + 1; continue; }
            const size_t removed = acc + add - std::max(acc, keep);
            covW -= g_.nodes[unitigOf(walked[i])].coverage * static_cast<double>(removed);
            covL -= removed;
            acc += add;
        }
        ext.resize(novelBefore + keep);
        curPath.oriented.resize(pathBefore + keepNodes);
        curPath.gaps.resize(pathBefore + keepNodes);
    };
    auto extendByCommonPrefix = [&](uint64_t tail, std::string& seq,
                                    double& covWeighted, size_t& covLen, bool head) {
        if (kPrefixBudget <= 0) return;
        size_t added = 0;
        uint64_t cur = tail;
        std::vector<uint64_t> visited{tail};
        // What the arm's own fragments deny (arm_denied.h) is not absorbed either. `came`: what stands before `cur`, if no gap lies between them.
        uint64_t came = UINT64_MAX;
        if (const size_t size = curPath.oriented.size(); !armBars.at.empty() && size > 1) {
            if (!head && curPath.gaps[size - 1] == 0) came = curPath.oriented[size - 2];
            if (head && curPath.gaps[1] == 0) came = flip(curPath.oriented[1]);
        }
        for (int step = 0; step < 8; ++step) {
            const auto& exits = g_.exits(unitigOf(cur), orientOf(cur));
            if (!armBars.at.empty() && ((came != UINT64_MAX && armBars.beyond(came, cur)) || (exits.size() == 1 && armBars.into(cur, orientedId(exits[0].to, UnitigGraph::enterOrient(exits[0])))))) break;
            std::vector<uint64_t> next;
            bool bubble = false;
            if (exits.size() == 1) {
                const Link& l = exits[0];
                if (g_.nodes[l.to].deleted) break;
                next.push_back(orientedId(l.to, UnitigGraph::enterOrient(l)));
            } else if (completePrefixBubbles && exits.size() == 2 && isRepeat(unitigOf(cur))) {
                // A substitution inside a collapsed repeat creates two arms of
                // length 2k-1 differing at one base, with the same destination.
                // Stopping here emits an arbitrary half-repeat. Completing the
                // allele bubble retains the repeat context without picking its
                // unique exit. The higher k-mer-depth allele is a consensus
                // choice, not a phased claim; evaluate mismatches separately.
                uint64_t arm[2], dest[2];
                std::string allele[2];
                bool valid = true;
                for (size_t i = 0; i < 2; ++i) {
                    const Link& l = exits[i];
                    if (g_.nodes[l.to].deleted || !isRepeat(l.to)) { valid = false; break; }
                    arm[i] = orientedId(l.to, UnitigGraph::enterOrient(l));
                    const auto& out = g_.exits(l.to, orientOf(arm[i]));
                    if (out.size() != 1 || g_.nodes[out[0].to].deleted ||
                        !isRepeat(out[0].to)) { valid = false; break; }
                    dest[i] = orientedId(out[0].to, UnitigGraph::enterOrient(out[0]));
                    allele[i] = g_.oriented(l.to, orientOf(arm[i]));
                    if (allele[i].size() != static_cast<size_t>(2 * k_ - 1)) {
                        valid = false;
                        break;
                    }
                }
                if (!valid || dest[0] != dest[1] || arm[0] == arm[1]) break;
                size_t differences = 0;
                for (size_t i = 0; i < allele[0].size(); ++i)
                    differences += allele[0][i] != allele[1][i];
                if (differences != 1) break;
                const double c0 = g_.nodes[unitigOf(arm[0])].coverage;
                const double c1 = g_.nodes[unitigOf(arm[1])].coverage;
                const size_t pick = c1 > c0 || (c1 == c0 && arm[1] < arm[0]) ? 1 : 0;
                next = {arm[pick], dest[pick]};
                bubble = true;
            } else break;

            if (kPrefixNoRevisit) {
                bool again = false;
                for (uint64_t x : next) {
                    const uint32_t xu = unitigOf(x);
                    for (uint64_t y : curPath.oriented) {
                        if (unitigOf(y) == xu) { again = true; break; }
                    }
                    if (again) break;
                }
                if (again) { ++noRevisitStops; break; }
            }
            if (kCertifiedPrefix) {
                bool certified = true;
                uint64_t pred = cur;
                for (size_t i = 0; i < next.size(); ++i) {
                    const uint32_t nu = unitigOf(next[i]);
                    if (anchorable(nu)) { ++ctpAnchorStops; certified = false; break; }
                    const bool predWalked = step > 0 || i > 0;
                    if (predWalked &&
                        g_.nodes[nu].coverage < kCertifiedFlow * g_.nodes[unitigOf(pred)].coverage) {
                        ++ctpFlowStops;
                        certified = false;
                        break;
                    }
                    pred = next[i];
                }
                if (!certified) break;
            }

            size_t extra = 0;
            bool valid = true;
            for (uint64_t nxt : next) {
                const size_t length = g_.nodes[unitigOf(nxt)].seq.size();
                if (length <= ov || unitigOf(nxt) == unitigOf(cur)) { valid = false; break; }
                if (ownedAnchorPrefix && anchorable(unitigOf(nxt)) &&
                    ownerChain[unitigOf(nxt)] != UINT32_MAX) {
                    valid = false;
                    break;
                }
                // Keep the baseline path unchanged when the experiment is off.
                if (completePrefixBubbles &&
                    std::find(visited.begin(), visited.end(), nxt) != visited.end()) {
                    valid = false;
                    break;
                }
                extra += length - ov;
            }
            if (!valid || added + extra > static_cast<size_t>(kPrefixBudget)) break;
            if (joinTrace_) {
                std::fprintf(stderr, "[prefixtrace] head=%d from=%llu addedBefore=%zu bubble=%d route=",
                    head ? 1 : 0, static_cast<unsigned long long>(cur), added, bubble ? 1 : 0);
                for (size_t i = 0; i < next.size(); ++i)
                    std::fprintf(stderr, "%s%llu", i ? "," : "",
                                 static_cast<unsigned long long>(next[i]));
                std::fprintf(stderr, " added=%zu\n", extra);
            }
            // Resolver-11: the terminal walk is a join decision too; one row per extension.
            if (ledgerOn)
                ledgerJoin("prefix", unitigOf(cur), orientOf(cur) == 0 ? 1 : 0, unitigOf(next.back()),
                             orientOf(next.back()) == 0 ? 0 : 1, ledger::kNA, ledger::kNA, -1, ledger::kNA, -1, "",
                             "accept", bubble ? "prefix_walk_bubble" : "prefix_walk");
            for (uint64_t nxt : next) {
                const std::string piece = g_.oriented(unitigOf(nxt), orientOf(nxt));
                seq += piece.substr(ov);
                covWeighted += g_.nodes[unitigOf(nxt)].coverage *
                               static_cast<double>(piece.size() - ov);
                covLen += piece.size() - ov;
                added += piece.size() - ov;
                curPath.oriented.push_back(nxt);
                curPath.gaps.push_back(0);
                visited.push_back(nxt);
                came = cur;
                cur = nxt;
            }
            if (!completePrefixBubbles && g_.exits(unitigOf(cur), orientOf(cur)).size() != 1) break;
        }
    };

    for (uint32_t c = 0; c < nc; ++c) {
        if (chains[c].empty() || done[c]) continue;
        // Start scaffolds at a free port so each path is walked from one end.
        if (joinTo[c * 2 + 0] != UINT32_MAX && joinTo[c * 2 + 1] != UINT32_MAX) continue;

        std::string seq;
        double covWeighted = 0;
        size_t covLen = 0;
        curPath = ResolvedPath();
        flankJoin = 0;
        cvRelW = cvConW = 0;
        cvRelL = cvConL = 0;
        flankDrops.clear();
        uint32_t cur = c;
        // Entering through the port that has no join leaves the other free to
        // continue; a chain joined only at port 1 is therefore used forward.
        int inPort = (joinTo[c * 2 + 0] == UINT32_MAX) ? 0 : 1;
        size_t steps = 0;

        int pendingGap = 0;
        while (true) {
            done[cur] = 1;
            const size_t before = curPath.oriented.size();
            renderChain(cur, inPort == 1, seq, covWeighted, covLen);
            if (fixGapFlank && pendingGap > 0) {
                // fix 3: the path describes the open-gap layout restoreGapFlanks() gives.
                pendingGap = flankOpen;
                const size_t rs = flankNStart + static_cast<size_t>(gapFlank_.back().nWritten);
                gapFlank_.back().right = seq.substr(rs, std::min(kGapFlankContext, seq.size() - rs));
            }
            if (pendingGap > 0 && before < curPath.gaps.size()) curPath.gaps[before] = pendingGap;
            pendingGap = 0;
            const uint32_t outPort = cur * 2 + (inPort == 0 ? 1 : 0);
            const uint32_t partner = joinTo[outPort];
            if (partner == UINT32_MAX || ++steps > nc) {
                pathBeforeTailWalk = curPath.oriented.size();
                if (joinTrace_ && kPrefixMinBody != 0 && !curPath.oriented.empty()) {
                    const size_t lastN = seq.find_last_of("Nn");
                    size_t actual = lastN == std::string::npos ? seq.size() : seq.size() - lastN - 1;
                    // fix 3 keeps the release layout here and restores the flank after gap filling:
                    // compare against the tail as restoreGapFlanks() will emit it.
                    if (fixGapFlank && lastN != std::string::npos && !gapFlank_.empty())
                        actual += gapFlank_.back().restore.size();
                    const size_t eb = endBody(false);
                    ++ebTails;
                    if (eb == actual) ++ebExact;
                    else if (eb == actual + ov) ++ebReleaseGapCut;   // fix 3 off, behind a gap
                    else ++ebOther;
                }
                if (!curPath.oriented.empty() && bodyAllowsWalk(false)) {
                    const size_t seqBefore = seq.size();
                    const std::string scaffoldCopy = paSetting != 0 ? seq : std::string();
                    extendByCommonPrefix(curPath.oriented.back(), seq, covWeighted, covLen, false);
                    paApply(false, seq, seqBefore, pathBeforeTailWalk, covWeighted, covLen,
                            scaffoldCopy, seqBefore);
                }
                break;
            }
            const uint32_t nextC = partner / 2;
            if (done[nextC] || chains[nextC].empty()) break;
            if (fixGapFlank) {
                // fix 3: the next chain's first piece records how this gap is restored.
                flankJoin = joinGap[outPort];
                flankPort = outPort;
                flankNStart = seq.size();
            }
            seq.append(static_cast<size_t>(joinGap[outPort]), 'N');
            if (!fixGapFlank) stats_.gapBases += static_cast<size_t>(joinGap[outPort]);   // else counted where the flank is recorded
            ++stats_.scaffoldJoins;
            pendingGap = joinGap[outPort];
            cur = nextC;
            inPort = static_cast<int>(partner % 2);
        }

        if (seq.empty()) continue;
        // Both ends of a contig stop for the same reason, so both deserve the
        // same treatment. The walk extends the tail as it finishes; the head is
        // reached by walking outward from its flipped first unitig and
        // prepending what comes back. On one plasmid, seventeen gaps -- every
        // base it was short -- were repeat copies sitting just off a contig end.
        if (!curPath.oriented.empty()) {
            std::string headExt;
            double hCov = 0;
            size_t hLen = 0;
            const size_t beforeHead = curPath.oriented.size();
            if (bodyAllowsWalk(true)) {
                extendByCommonPrefix(flip(curPath.oriented.front()), headExt, hCov, hLen, true);
                paApply(true, headExt, 0, beforeHead, hCov, hLen, seq, seq.size());
            }
            if (!headExt.empty()) {
                // extendByCommonPrefix already drops each piece's overlap as it
                // appends, so headExt is novel sequence only and is prepended
                // whole -- exactly as the tail case appends whole. Subtracting
                // the overlap a second time here would delete k-1 bases that are
                // really in the genome.
                seq.insert(0, reverseComplement(headExt));
                covWeighted += hCov;
                covLen += hLen;
            }
            // That walk ran outward from the front in the flipped frame, so the
            // unitigs it recorded landed at the end of the path facing the wrong
            // way. Move them to the front, reversed and flipped, or the GFA walk
            // describes a contig the FASTA does not contain.
            if (curPath.oriented.size() > beforeHead) {
                std::vector<uint64_t> head(curPath.oriented.begin() +
                                               static_cast<std::ptrdiff_t>(beforeHead),
                                           curPath.oriented.end());
                curPath.oriented.resize(beforeHead);
                curPath.gaps.resize(beforeHead);
                for (uint64_t& u : head) u = flip(u);
                std::reverse(head.begin(), head.end());
                curPath.oriented.insert(curPath.oriented.begin(), head.begin(), head.end());
                curPath.gaps.insert(curPath.gaps.begin(), head.size(), 0);
            }
        }
        contigs.push_back(std::move(seq));
        covs.push_back(covLen ? covWeighted / static_cast<double>(covLen) : 0);
        notePathCov();
        paths_.push_back(curPath);
        ++stats_.pathsBuilt;
    }

    // Chains inside a scaffold cycle have no free port. Release 1.3.0 renders them here
    // one by one, dropping every join of the cycle (fix 13; counted in [scafcycle], and
    // TESSERACT_FIX_SCAFFOLD_CYCLE breaks each cycle before the walk above instead).
    for (uint32_t c = 0; c < nc; ++c) {
        if (chains[c].empty() || done[c]) continue;
        std::string seq;
        double covWeighted = 0;
        size_t covLen = 0;
        done[c] = 1;
        curPath = ResolvedPath();
        flankJoin = 0;
        cvRelW = cvConW = 0;
        cvRelL = cvConL = 0;
        flankDrops.clear();
        renderChain(c, false, seq, covWeighted, covLen);
        if (seq.empty()) continue;
        contigs.push_back(std::move(seq));
        covs.push_back(covLen ? covWeighted / static_cast<double>(covLen) : 0);
        notePathCov();
        paths_.push_back(curPath);
        ++stats_.pathsBuilt;
    }

    // Anything no chain walked through would otherwise be lost.
    for (uint32_t u = 0; u < n; ++u) {
        if (g_.nodes[u].deleted || placed[u]) continue;
        contigs.push_back(g_.nodes[u].seq);
        covs.push_back(g_.nodes[u].coverage);
        ResolvedPath solo;
        solo.oriented.push_back(orientedId(u, 0));
        solo.gaps.push_back(0);
        paths_.push_back(solo);
    }

    ResolverCounters rc;
    rc.run = 1;
    rc.requireSupportSingle = requireSupportSingle_ ? 1 : 0;
    rc.minFallbackDest = minFallbackDest_;
    rc.excludeSharedRepeat = excludeSharedRepeatSupport ? 1 : 0;
    rc.sharedAudit = auditSharedRepeatSupport ? 1 : 0;
    rc.noUnspannedFallback = noUnspannedFallback_ ? 1 : 0;
    rc.linkBar = linkBar;
    rc.tieRatio = tieRatio_;
    rc.evals = dbgEvals; rc.ok = dbgOk; rc.noCand = dbgNoCand; rc.noPick = dbgLowSupport; rc.tie = dbgTie;
    rc.midChain = dbgMidChain; rc.byCoverage = dbgCoverage; rc.matched = dbgMatched;
    rc.shortDest = dbgShortDest; rc.unspanned = dbgUnspanned; rc.loneRepeat = dbgLoneRepeat;
    rc.sharedExcludedAll = dbgEsrsAllExcluded; rc.esrsChanged = dbgEsrsChanged;
    rc.truncGuard = fixTruncGuard ? 1 : 0;
    rc.trSides = trSides; rc.trBudget = trBudget; rc.trMaxNodes = trMaxNodes; rc.trCap = trCap;
    rc.trLone = trLone; rc.trLoneBelowBar = trLoneBelowBar; rc.trRefused = trRefused;
    rc.revisitGuard = fixRevisitGuard ? 1 : 0;
    rc.rvPrunedSides = rvPrunedSides; rc.rvPicked = rvPicked; rc.rvRefused = rvRefused;
    rc.cycleBreak = fixCycleBreak ? 1 : 0;
    rc.scCycles = scCycles; rc.scChains = scChains; rc.scJoins = scJoins;
    rc.scDropped = fixCycleBreak ? scBroken : scJoins; rc.scBases = scBases; rc.scBroken = scBroken;
    rc.gapEstimate = fixGapEstimate ? 1 : 0;
    rc.geJoins = geJoins; rc.geEstimated = geEstimated; rc.geChanged = geChanged; rc.geFloor1 = geFloor1;
    rc.geOverlapEst = geOverlapEst; rc.geSkippedNoMean = geSkippedNoMean;
    if (!geShift.empty()) {
        std::nth_element(geShift.begin(), geShift.begin() + static_cast<std::ptrdiff_t>(geShift.size() / 2), geShift.end());
        rc.geMedianShift = geShift[geShift.size() / 2];
    }
    rc.gapFlank = fixGapFlank ? 1 : 0;
    if (crossSourceExclusion)
        std::fprintf(stderr, "[cross-source] enabled=1 cross_sources=%lld thread_refused=%lld esrs_changed=%lld "
                     "all_excluded=%lld\n", dbgCrossSources, dbgCrossThreadRefused, dbgEsrsChanged, dbgEsrsAllExcluded);
    rc.gfGaps = gfGaps; rc.gfKept = gfKept; rc.gfOverlapGaps = gfOverlapGaps; rc.gfOverlapBases = gfOverlapBases;
    rc.gfOverlapRejected = gfOverlapRejected; rc.gfFloor1 = gfFloor1; rc.gfUnknown = gfUnknown;
    rc.covContrib = fixCovContrib ? 1 : 0;
    rc.cvPaths = cvPaths; rc.cvOff10 = cvOff10;
    rc.routeOrder = fixRouteOrder ? 1 : 0;
    rc.roDecisions = roDecisions; rc.roSorted = roSorted;
    rc.mirrorRoute = fixMirrorRoute ? 1 : 0;
    rc.mrDisagree = mrDisagree; rc.mrChoseBack = mrChoseBack;
    printResolverCounters(rc);
    // 1.4-dev: the ENDS counters are printed on every run, zeros included, with a trailing
    // enabled= field (OBJECTIVE A2); the leading fields are the package's own.
    std::fprintf(stderr,
        "[pairprefix] m=%d mode=%s anchors=%zu ends=%zu capped=%zu zero=%zu bp_walk=%zu bp_kept=%zu mates=%zu "
        "enabled=%d\n",
        paSetting != 0 ? paM : 0, paPosMode ? "pos" : "node", readAnchors_.size(), paEnds, paCapped, paZero,
        paBpWalk, paBpKept, paMates, paSetting != 0 ? 1 : 0);
    std::fprintf(stderr,
        "[endext] budget=%.0f min_body=%zu ends_checked=%zu ends_skipped_short_body=%zu "
        "certified=%d flow=%.2f anchor_stops=%zu flow_stops=%zu no_revisit=%d revisit_stops=%zu enabled=%d\n",
        kPrefixBudget, kPrefixMinBody != 0 ? minBodyBp : 0, minBodyChecked, minBodySkips,
        kCertifiedPrefix ? 1 : 0, kCertifiedFlow, ctpAnchorStops, ctpFlowStops,
        kPrefixNoRevisit ? 1 : 0, noRevisitStops, (kPrefixMinBody != 0 || kCertifiedPrefix || kPrefixNoRevisit) ? 1 : 0);
    if (joinTrace_ && kPrefixMinBody != 0) {
        std::fprintf(stderr, "[endbody-check] tails=%zu exact=%zu releaseGapCut=%zu other=%zu\n",
                     ebTails, ebExact, ebReleaseGapCut, ebOther);
    }
}

RepeatBetween repeatBetween(const UnitigGraph& g, uint64_t from, uint64_t to, double least, double most) {
    const auto unitig = [&](uint64_t o) -> const Unitig& { return g.nodes[static_cast<size_t>(o >> 1)]; };
    const long ov = g.k() - 1;
    // Letters between the end of `from` and the start of an oriented unitig; the unitig before it on the way.
    std::map<uint64_t, std::pair<long, uint64_t>> reached;
    std::set<std::pair<long, uint64_t>> next;
    RepeatBetween found;
    const auto leave = [&](uint64_t o, long at) {
        for (const Link& l : unitig(o).ends[(o & 1) ? 0 : 1]) {
            const uint64_t t = (static_cast<uint64_t>(l.to) << 1) | (l.toEnd ? 1u : 0u);
            if (unitig(t).deleted || static_cast<double>(at) > most) continue;
            const auto had = reached.find(t);
            if (had != reached.end() && had->second.first <= at) continue;
            if (had != reached.end()) next.erase({had->second.first, t});
            reached[t] = {at, o};
            next.insert({at, t});
        }
    };
    leave(from, -ov);
    while (!next.empty()) {
        const auto [at, o] = *next.begin();
        next.erase(next.begin());
        if (o == to) break;                                   // the nearest first: this is the shortest way
        leave(o, at + static_cast<long>(unitig(o).seq.size()) - ov);
    }
    const auto there = reached.find(to);
    if (there == reached.end() || static_cast<double>(there->second.first) < least) return found;
    const double beside = (unitig(from).coverage + unitig(to).coverage) / 2;
    size_t longest = 0;
    for (uint64_t o = there->second.second; o != from; o = reached.at(o).second) {
        const Unitig& u = unitig(o);
        if (u.degree(0) < 2 || u.degree(1) < 2 || beside <= 0 || std::lround(u.coverage / beside) < 2 || u.seq.size() <= longest) continue;
        longest = u.seq.size();
        found.unitig = static_cast<int>(o >> 1);
        found.copies = u.coverage / beside;
    }
    return found;
}

void restoreGapFlanks(std::vector<std::string>& seqs, const std::vector<GapFlankRecord>& records, std::vector<GapNotes>* notes) {
    // Key: left|right|nWritten in the resolver's orientation (forward) and the reverse
    // complement of the whole gap (reverse). A key two records share is ambiguous and
    // restores nothing.
    struct Hit { size_t rec; bool reverse; bool ambiguous; };
    std::unordered_map<std::string, Hit> index;
    auto add = [&](const std::string& key, size_t r, bool rev) {
        auto it = index.find(key);
        if (it == index.end()) index.emplace(key, Hit{r, rev, false});
        else if (it->second.rec != r || it->second.reverse != rev) it->second.ambiguous = true;
    };
    for (size_t r = 0; r < records.size(); ++r) {
        const GapFlankRecord& g = records[r];
        if (g.left.size() != kGapFlankContext || g.right.size() != kGapFlankContext) continue;
        const std::string n = std::to_string(g.nWritten);
        add(g.left + "|" + g.right + "|" + n, r, false);
        add(reverseComplement(g.right) + "|" + reverseComplement(g.left) + "|" + n, r, true);
    }
    size_t runs = 0, restored = 0, ambiguous = 0, bases = 0;
    long long nDelta = 0;
    std::vector<char> used(records.size(), 0);
    if (notes) notes->assign(seqs.size(), GapNotes());
    for (size_t i = 0; i < seqs.size(); ++i) {
        std::string& s = seqs[i];
        if (s.find('N') == std::string::npos) continue;
        std::string out;
        out.reserve(s.size() + 256);
        size_t pos = 0;
        while (pos < s.size()) {
            if (s[pos] != 'N') { out.push_back(s[pos++]); continue; }
            size_t e = pos;
            while (e < s.size() && s[e] == 'N') ++e;
            ++runs;
            bool done = false;
            GapNote note;
            note.at = out.size();
            note.length = e - pos;
            if (pos >= kGapFlankContext && e + kGapFlankContext <= s.size()) {
                const std::string key = s.substr(pos - kGapFlankContext, kGapFlankContext) + "|" +
                                        s.substr(e, kGapFlankContext) + "|" + std::to_string(e - pos);
                auto it = index.find(key);
                if (it != index.end() && it->second.ambiguous) ++ambiguous;
                else if (it != index.end()) {
                    const GapFlankRecord& g = records[it->second.rec];
                    note = g.note;
                    note.at = out.size() + (it->second.reverse ? g.restore.size() : 0);
                    note.length = static_cast<size_t>(g.nOpen);
                    if (it->second.reverse) {
                        out += reverseComplement(g.restore);
                        out.append(static_cast<size_t>(g.nOpen), 'N');
                    } else {
                        out.append(static_cast<size_t>(g.nOpen), 'N');
                        out += g.restore;
                    }
                    ++restored;
                    used[it->second.rec] = 1;
                    bases += g.restore.size();
                    nDelta += static_cast<long long>(g.nOpen) - static_cast<long long>(e - pos);
                    done = true;
                }
            }
            if (!done) out.append(s, pos, e - pos);
            if (notes) (*notes)[i].push_back(note);
            pos = e;
        }
        s.swap(out);
    }
    size_t unmatched = 0;
    for (char u : used) unmatched += u ? 0 : 1;
    std::fprintf(stderr,
        "[gapflank-restore] records=%zu nRuns=%zu restored=%zu restoredBases=%zu nDelta=%lld "
        "unmatchedRecords=%zu ambiguous=%zu\n",
        records.size(), runs, restored, bases, nDelta, unmatched, ambiguous);
}

void printResolverCountersNotRun() {
    // Same lines as a resolver run, run=0, zero counts; the flag values are the ones the
    // environment resolves to (release flags parsed as release parses them).
    ResolverCounters rc;
    rc.run = 0;
    rc.requireSupportSingle = defaults::requireSupportSingle() ? 1 : 0;
    rc.minFallbackDest = defaults::minFallbackDest();
    rc.excludeSharedRepeat = defaults::excludeSharedRepeatSupport() ? 1 : 0;
    rc.sharedAudit = env::on("TESSERACT_SHARED_SUPPORT_AUDIT", false) ? 1 : 0;
    rc.noUnspannedFallback = env::on("TESSERACT_NO_UNSPANNED_FALLBACK", false) ? 1 : 0;
    rc.truncGuard = fixEnabled("TESSERACT_FIX_TRUNC_GUARD") ? 1 : 0;
    rc.revisitGuard = fixEnabled("TESSERACT_FIX_REVISIT_GUARD") ? 1 : 0;
    rc.cycleBreak = fixEnabled("TESSERACT_FIX_SCAFFOLD_CYCLE") ? 1 : 0;
    rc.gapEstimate = fixEnabled("TESSERACT_FIX_GAP_ESTIMATE") ? 1 : 0;
    rc.gapFlank = fixEnabled("TESSERACT_FIX_GAP_FLANK") ? 1 : 0;
    rc.covContrib = fixEnabled("TESSERACT_FIX_COV_CONTRIB") ? 1 : 0;
    rc.routeOrder = fixEnabled("TESSERACT_FIX_ROUTE_ORDER") ? 1 : 0;
    rc.mirrorRoute = fixEnabled("TESSERACT_FIX_MIRROR_ROUTE") ? 1 : 0;
    std::fprintf(stderr,
        "[resolver] run=0 theta=0.0000 repeatThreshold=0.0000 estimator=none legacyMedian=0.0000 population=0\n");
    printResolverCounters(rc);
    // 1.4-dev: the package resolver counters, run=0 form (same lines, zeros, flag state).
    const long long oneSidedLong = env::integer("TESSERACT_ONE_SIDED_TIE_LONG", 2000);
    const long long singleExitLong = env::integer("TESSERACT_TIE_SINGLE_EXIT_LONG", 0);
    std::fprintf(stderr,
        "[onesidedtie] weakNominations=0 weakJoins=0 refusedLongBranching=0 refusedTwoSided=0 "
        "refusedPartnerNotDecisive=0 threadPreferred=0 long=%lld enabled=%d\n",
        oneSidedLong, env::on("TESSERACT_ONE_SIDED_TIE", false) ? 1 : 0);
    std::fprintf(stderr, "[tiesingleexit] exempted=0 refusedLong=0 long=%lld enabled=%d\n", singleExitLong,
                 env::on("TESSERACT_TIE_SINGLE_EXIT", false) ? 1 : 0);
    std::fprintf(stderr, "[fallbackmatching] kept=0 refused=0 enabled=%d\n",
                 env::on("TESSERACT_FALLBACK_MATCHING_ONLY", false) ? 1 : 0);
    const bool paOn = pairAnchoredPrefixSetting() != 0;
    const char* paMode = env::text("TESSERACT_PAIR_ANCHORED_MODE");
    std::fprintf(stderr,
        "[pairprefix] m=0 mode=%s anchors=0 ends=0 capped=0 zero=0 bp_walk=0 bp_kept=0 mates=0 enabled=%d\n",
        paMode && std::string(paMode) == "pos" ? "pos" : "node", paOn ? 1 : 0);
    const bool minBodyOn = defaults::prefixMinBody() != 0;
    const bool certified = env::on("TESSERACT_CERTIFIED_PREFIX", false);
    const bool noRevisit = env::on("TESSERACT_PREFIX_NO_REVISIT", false);
    std::fprintf(stderr,
        "[endext] budget=%.0f min_body=0 ends_checked=0 ends_skipped_short_body=0 certified=%d flow=%.2f "
        "anchor_stops=0 flow_stops=0 no_revisit=%d revisit_stops=0 enabled=%d\n",
        defaults::commonPrefix(), certified ? 1 : 0,
        env::real("TESSERACT_CERTIFIED_PREFIX_FLOW", 0.8), noRevisit ? 1 : 0,
        (minBodyOn || certified || noRevisit) ? 1 : 0);
}

}  // namespace ts
