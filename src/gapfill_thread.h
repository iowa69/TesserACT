// R2 thread-word gap filling (TESSERACT_GAPFILL_THREAD_WORD, TESSERACT_GAPFILL_DOMINANCE_CAL;
// both default 0).
//
// The scaffold gap filler walks a local de Bruijn graph of 31-mers between the two flanks of a
// gap and closes when one path, or one path that dominates the others by kDominanceRatio on its
// weakest 31-mer count, spans it. Where the flanks sit in a dispersed repeat, or a diverged copy
// of the gap's sequence lies next to another copy, that graph holds paths no read spells: extra
// laps of a cycle that exists at k = 31 only, or a chimera of two copies' 31-mers. The ladder
// then ends "ambiguous_paths" or is stopped by the budget, although the pool's reads thread
// exactly one of the paths.
//
// GT re-runs the same walk, at the same floor and budget, on such a gap with one more admission
// test: the trailing W-mer of (left flank + fill so far) must occur in at least f_W pool reads.
// W is the assembly k (an exact read thread; at most 2/3 of the read length). A solution is kept
// only when the W-mers that straddle the right junction pass too.
//
//   f_W   from the library's controls: virtual gaps cut into single-copy sequence, where the
//         true path is known. q = share of the false paths found there at floor 2 that have a
//         W-mer thread along their whole length. A path carried by c coincident reads of that
//         kind has probability q^c; f_W is the smallest c >= 2 with q^c <= alpha, q taken as its
//         posterior mean under Beta(1/2, 9/2), whose mean sqrt(alpha) makes f_W = 2 with no data.
//   prior f_W = 2, and it is the fallback with fewer than kMinControls usable controls.
//
// Decision, in two stages. decide(): the search at f_W finished with exactly one solution, and
// the search at f_W = 1 (run at the k-mer floor kSingleReadFloor, so that a thinly covered path
// is listed and not pruned by the ladder's depth-scaled floor) finished too and that solution's
// weakest W-mer count is at least kDominanceRatio times the weakest W-mer count of every other
// path found there. Both walks go on THROUGH the first k-mer of the right flank: where it
// recurs (a tandem), the fills with more units end at a later occurrence and are listed too.
//
// certify(): f_W is calibrated on false paths in single-copy sequence, which are k = 31
// artefacts. In a repeat the dangerous false path is another real copy, and it has real
// threads: a missing true path is then read as proof for the other copy. Two more terms, both
// from the same controls, are needed before a gap is closed:
//   pShared   the posterior that the flanks' reads come from more than one copy: the pool depth
//             of the flank k-mers (the largest of their median counts over the bases next to
//             the gap on either side, which every thread path must spell, and over both whole
//             flanks; depth as the exposure of a count) against
//             the same statistic of the control pools, log-normal by moments, the two-copy
//             hypothesis being the control distribution at twice the depth; prior 1/2. Above
//             alpha the flanks are not known to be this locus's alone, the thread path may be
//             any copy's, and the gap stays open (fragments that tie a variant word of the fill
//             to sequence unique to this scaffold would decide such a gap; not built).
//   pHidden   P(the true path's weakest W-mer count <= r | fill length), r the runner-up's
//             weakest W-mer count (0 when no other path was found: the true path is invisible):
//             the share of the virtual gaps of the nearest length not shorter than the fill
//             whose true path is that weak, posterior mean under Jeffreys' prior. A fill longer
//             than every virtual gap has no calibration (1) and is not closed.
//   risk      pHidden x P(another copy's path is present) <= alpha, the second factor being 1
//             when a runner-up with a thread was found and pShared otherwise. With a runner-up
//             this replaces the ratio by a posterior on the two counts: 3 reads against 1 is
//             common between two real paths, and only a library whose true paths are never as
//             weak as the runner-up may close.
// Without the calibration (fewer than kMinControls usable controls) there is no posterior and
// the ladder's refusal stands. Anything else leaves the ladder's refusal as it is too: a wrong
// fill costs a misassembly, a refusal one open gap.
//
// DC (audit only) logs, for every gap with two or more ladder solutions, what the dominance
// test would decide with library-calibrated numbers next to what the release decided:
//   r99   99th percentile of max/min of the weakest 31-mer count between two true paths,
//   n99   99th percentile of the weakest 31-mer count of a false path at floor 2,
// dominant iff (runner-up <= n99 and ratio >= 3.0) or ratio >= r99; 3.0 alone is the prior.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <set>
#include <unordered_map>
#include <vector>

#include "dropout_single.h"
#include "kmer.h"

namespace ts {

// What the gap filler needs from the assembly for GT and DC. Without it the prior decides.
struct GapFillThreadContext {
    int assemblyK = 0;                    // the graph's k: the thread word length
    // Windows of single-copy sequence (one per control slot) the virtual gaps are cut from; each
    // at least 2 x flank + gapthread::kMaxVirtualGap bases.
    std::vector<std::string> controls;
    // TESSERACT_GAPFILL_COPY (src/gapfill_copy.h): longer windows of the same kind, the library's
    // insert sizes, and where the closures' weak bases go (null = nowhere).
    std::vector<std::string> copyControls;
    double insertMean = 0, insertSd = 0;
    std::vector<dsingle::Junction>* copyJunctions = nullptr;
    const std::set<uint64_t>* spentFragments = nullptr;   // fragments that support a join of the graph (dropout_bridge.h); null = not kept
};

namespace gapthread {

constexpr double kAlpha = 0.01;
constexpr int kMinControls = 64;
constexpr size_t kControlSlots = 256;
constexpr uint16_t kPriorWordFloor = 2;
constexpr double kDominanceRatio = 3.0;       // the gap filler's own constant
constexpr double kPriorQ = 0.1;               // prior mean of q: sqrt(alpha)
constexpr double kPriorWeight = 5.0;          // its weight in pseudo-observations
// The lengths of the virtual gaps. A scaffold gap's length is an estimate from the fragment
// model (7 Ns stood for 64 bases, 23 for 313); these span the lengths seen.
constexpr int kVirtualGapLengths[4] = {7, 40, 114, 300};
constexpr int kMaxVirtualGap = 300;
constexpr uint16_t kSingleReadFloor = 2;      // the k-mer floor of the search at word floor 1

using Counts = std::unordered_map<Kmer, uint16_t, KmerHasher>;

// Count of the k-mer `km` (any strand) in `counts`, which holds canonical k-mers.
uint16_t countOf(const Counts& counts, const Kmer& km, int k);

// Adds the k-mers of `s` to `counts` (canonical; a non-ACGT base restarts the window). With
// `oncePerSequence` a k-mer that occurs twice in `s` counts once: reads containing it.
void addSequence(Counts& counts, const std::string& s, int k, bool oncePerSequence);

// The thread word length: the assembly k, lowered to the largest odd value <= 2/3 of the median
// read length, and at most kMaxK - 1. 0 when that is not longer than the walk's k.
int wordLength(int assemblyK, int medianReadLength, int k);

struct Solution {
    std::string fill;
    uint16_t weakest = 0;        // smallest k-mer count along the path
    uint16_t weakestWord = 0;    // smallest W-mer count along the path and across both junctions
};
struct Search {
    std::vector<Solution> solutions;
    int expansions = 0;
    bool truncated = false;      // stopped by the budget with work left
    bool capped = false;         // stopped at the solution cap
    bool complete() const { return !truncated && !capped; }
};

// The smallest W-mer count over every W-mer of left + fill + right that starts no earlier than
// W - 1 bases before the fill and no later than k bases into the right flank. 0 when there is
// no such W-mer or one of them holds a non-ACGT base.
uint16_t weakestWord(const Counts& words, int W, int k, const std::string& left, const std::string& fill,
                     const std::string& right);

// The gap filler's strongest-first walk from the last k bases of `left` to the first k bases of
// `right`, with the thread admission test at `wordFloor`. `maxLen`, `minCount`, the expansion
// budget and the solution cap are the ladder's.
Search threadWalk(const Counts& kmers, const Counts& words, int k, int W, const std::string& left,
                  const std::string& right, uint32_t maxLen, uint16_t minCount, uint16_t wordFloor,
                  int maxExpansions, size_t maxSolutions);

struct Verdict {
    enum Kind { None, Ambiguous, WouldClose };
    Kind kind = None;
    std::string fill;
    size_t solutions = 0;        // at the word floor
    size_t solutionsAtOne = 0;   // at word floor 1
    uint16_t weakest = 0;        // of the solution at the word floor: its weakest k-mer count
    uint16_t weakestWord = 0;    // ... and its weakest W-mer count
    uint16_t runnerUpWord = 0;   // the strongest other path at word floor 1
    double pShared = 1.0;        // certify(): posterior that the flanks are shared by more than one copy
    double pHidden = 1.0;        // certify(): P(true path's weakest W-mer count <= runner-up | fill length)
    double risk = 1.0;           // certify(): pHidden x P(another copy's path is present)
    const char* reason = "";
    const char* name() const { return kind == WouldClose ? "would_close" : kind == Ambiguous ? "ambiguous" : "none"; }
};
Verdict decide(const Search& atFloor, const Search& atOne, double ratio = kDominanceRatio);

// One virtual gap of the calibration.
struct ControlGap {
    bool usable = false;                    // a pool the gap filler would work on, anchors readable
    bool truePathFound = false;             // the floor-2 walk spelled the true fill
    uint16_t trueWeakest = 0;               // weakest k-mer count of the true path
    uint16_t trueWeakestWord = 0;           // weakest W-mer count of the true path
    std::vector<uint16_t> falseWeakest;     // per false path of the floor-2 walk
    std::vector<uint16_t> falseWeakestWord;
    int gapLen = 0;                         // the virtual gap's length
    double flankDepth = 0;                  // median pool count of the flank k-mers (0: not measurable)
};
struct Calibration {
    int controls = 0, usable = 0;
    int falsePaths = 0, falseThreaded = 0;  // false paths; those with a W-mer thread along their length
    double q = kPriorQ;                     // posterior mean of the false-path thread rate
    uint16_t wordFloor = kPriorWordFloor;
    bool prior = true;                      // fewer than the controls a calibration needs
    int trueThreadless = 0;                 // usable controls whose true path has no thread
    double trueWordMedian = 0;              // median weakest W-mer count of the true paths
    double r99 = kDominanceRatio;           // DC: see above
    double n99 = 0;
    // certify(). Per virtual gap length (ascending): the true paths' weakest W-mer counts, sorted;
    // a true path whose weakest k-mer is below kSingleReadFloor counts as 0 (no search lists it).
    std::vector<int> bucketLen;
    std::vector<std::vector<uint16_t>> bucketTrueWord;
    // The control pools' flank depth, natural log: mean, standard deviation, controls measured.
    double flankLogMean = 0, flankLogSd = 0;
    int flankControls = 0;
};
// The smallest c >= 2 with q^c <= alpha, q the posterior mean of the thread rate.
uint16_t wordFloorFor(int falsePaths, int falseThreaded, double alpha = kAlpha, double* q = nullptr);
Calibration calibrate(const std::vector<ControlGap>& controls, double alpha = kAlpha, int minControls = kMinControls);

// P(the true path's weakest W-mer count <= runnerUp | fill length), from the controls of the
// nearest virtual gap length that is not shorter than the fill: (hidden + 1/2) / (n + 1). 1 with
// no calibration, or for a fill longer than every virtual gap.
double pTrueHidden(const Calibration& cal, size_t fillLen, uint16_t runnerUp);
// The posterior that flanks of pool depth `flankDepth` are shared by more than one copy, prior
// 1/2: the control distribution (log-normal) against the same at twice the depth. The spread is
// never taken below what a single Poisson count of the control depth has. 1 with no calibration
// or a depth that could not be measured.
double pFlankShared(const Calibration& cal, double flankDepth);
// The second stage of the decision (see the top of this file): a WouldClose verdict becomes
// Ambiguous unless the calibration exists, pShared <= alpha and risk <= alpha. Fills pShared,
// pHidden and risk of `v` for any verdict that names a solution.
void certify(Verdict& v, const Calibration& cal, double flankDepth, double alpha = kAlpha);

// DC: what the calibrated dominance test decides for a best and a runner-up weakest count.
bool calibratedDominant(double best, double runnerUp, const Calibration& cal, double ratio = kDominanceRatio);

}  // namespace gapthread
}  // namespace ts
