// Joining two dead ends whose sequences already meet, on a posterior instead of a vote count
// (TESSERACT_GAP_POSTERIOR; default 0 = off, 1 = act, 2 = audit).
//
// The gap closer asks for two read pairs whatever the depth. In a coverage dropout there is often
// exactly one fragment to be had, so a right join is refused for lack of a second vote. Here every
// pair of dead ends gets the probability that they are neighbours at a stated distance:
//   links     n fragments given the depth of the two flanks and the insert sizes, under any amount
//             of local thinning, against the rates of single false links and of false places that
//             attract many (repeats, rearranged molecules), both measured on this library;
//   distance  every read that crosses states the gap, every pair states it up to the insert spread;
//   sequence  an exact overlap of the stated length, against the chance of finding one by accident
//             or through a repeat, also measured on this graph;
//   rivals    all other partners of both ends, and all other distances of the same pair;
//   away      the fragments of either end that lead somewhere else, at the library's rate of false links.
// Where the overlap repeats itself (an array), the two tips meet as well one or more units further apart, and
// where the written path agrees with itself at a shift across the junction a crossing read may lie one unit off:
// the first weighs all those distances alike, the second is left to the later stages (dropout_bridge.cpp, pinned()).
// A unitig is passed through, in by one end and out by the other, only where its depth excludes a collapsed
// repeat (copy_test.h). Only distances <= 0 are joined: every base written is already in the graph.
#pragma once

#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

#include "copy_test.h"

namespace ts {
class UnitigGraph;
class SequenceStore;
namespace dsingle { struct Junction; }

namespace gappost {

// One wrong join costs a hundred missed ones (the project's rule): join at odds of 100 to 1.
constexpr double kJoinOdds = 100.0;
// Prior chance that a base at a dead end is wrong, and that a read misstates a distance by an indel.
constexpr double kTipError = 0.01;
constexpr double kIndel = 0.01;

// Upper 95 % limit of a Poisson mean after `events` events (0 events: 3.0, never 0).
double poissonUpper95(double events);
// P(X >= n) for a Poisson mean.
double poissonTail(uint64_t n, double mean);
// P(n fragments | neighbours): Poisson(t * lambda) averaged over the thinning t in (0, 1), because a
// dropout is by definition a place with fewer fragments than its flanks.
double thinnedPoisson(uint64_t n, double lambda);
// Likelihood ratio of two sequences meeting with `match` equal and `mismatch` different bases:
// neighbours with tip errors, against accident (composition match probability q). For an exact
// overlap the accident probability is never taken below `floorNull`.
double overlapRatio(size_t match, size_t mismatch, double q, double floorNull);
// Lower bound of the probability that a and b are joined, over all matchings of the ends: `w` is the
// weight of the join, `rivalsA`/`rivalsB` the summed weights of every other partner of a and of b,
// `otherGaps` that of the same two ends at other distances.
double matchingLowerBound(double w, double rivalsA, double rivalsB, double otherGaps = 0);

// Occurrences of every word (9 bases or more) in the sequences, on both strands, in one pass.
constexpr size_t kFile = 9;
std::vector<size_t> countCopies(const std::vector<std::string>& sequences, const std::vector<std::string>& words, int threads = 1);

struct InsertModel {
    std::vector<double> pdf;                  // index = insert size
    double meanExcess(double x) const;        // E[max(0, insert - x)]; not for several threads at once
    mutable std::vector<double> excess;       // its values at whole x, filled when first asked for
    int reach() const { return static_cast<int>(pdf.size()) - 1; }
};
// Smoothed density up to the 99.9 % quantile. Empty when there are no observations.
InsertModel fitInserts(const std::vector<uint64_t>& histogram);

struct Link {                 // one fragment seen on both ends
    bool crossing = false;    // one read holds both ends: `value` is the gap it states
    int value = 0;            // otherwise bases from the two 5' starts to the two tips
};
struct PairInput {
    std::vector<Link> links;
    double lambdaPerBase = 0;     // fragments starting per base, the thinner flank
    double nullMean = 1;          // upper limit of the false links expected between these ends
    double structural = 1;        // upper limit of the chance of a false place that links these ends many times
    double prior = 0;             // prior odds of this partner
    double contrary = 1;          // P(links leading elsewhere as many as seen | neighbours)
    int k = 0;
    int anchor = 32;              // bases a read needs on each side to be placed
    std::string tail, head;       // sequence out of a, sequence into b
    double q = 0.25;              // chance that two tip bases agree
    std::vector<double> floorNull;// per overlap length: chance of an exact overlap (empty: 1)
};
struct PairWeight {
    double total = 0;             // all distances
    double best = 0;              // the best joinable distance (exact overlap)
    int overlap = -1;             // its length; -1 = none
};
PairWeight weighPair(const PairInput& in, const InsertModel& inserts);
// Shifts at which a word agrees with itself over so many bases that accident explains it at most once in
// kJoinOdds words (q: chance that two bases agree). Such a word is an array, or a piece of one.
std::vector<size_t> arrayShifts(const std::string& word, double q);

// The broken arm of a minority sequence, of any length: both unitigs leave a path that goes on without them from
// the one to the other, and that path is deeper all the way ("thin_arm"), or the arm is too short to tell
// ("arm_unknown"). Joined, the arm competes with a path that is whole. Otherwise "".
// (Unique sequence between two collapsed repeats also has deep neighbours, but no deep path from one to the other.)
// The path may be of any length, so in the tangles of a mixture one search can pass ten thousands of unitigs. None is made
// where no path can be: from an end without a link, or between unitigs that no chain of links connects.
class ThinArms {
public:
    // Fragments, and bases where a fragment has one place, of every unitig. All of it must outlive this object.
    ThinArms(const UnitigGraph& graph, const std::vector<double>& fragments, const std::vector<double>& placeBases,
             const std::vector<double>& fragmentPdf, const copytest::Spread& spread);
    // Ends as in closeGapsByPosterior(): unitig * 2 + side. For one thread at a time.
    const char* verdict(uint64_t a, uint64_t b);
private:
    const UnitigGraph& graph_;
    const std::vector<double>&fragments_, &placeBases_, &fragmentPdf_;
    const copytest::Spread& spread_;
    std::vector<uint32_t> group_;                 // unitigs that links connect have one number
    copytest::CopyLimits limits_;
};

struct Stats {
    size_t ends = 0, interior = 0, falseLinks = 0, linkedPairs = 0, around = 0, copies = 0, candidates = 0, joined = 0;
    size_t overlapsUnlinked = 0, falseClusters = 0;
    size_t arrays = 0;            // pairs left open because one unit more or less fits as well
    size_t away = 0;              // pairs left open only because other fragments lead elsewhere
    int reach = 0;
    size_t scales = 0;            // lengths at which the variation of depth could be measured
    double rho = 1, structural = 1, spread = 0, seconds = 0;
};
}  // namespace gappost

// Joins (mode 1) or only logs (mode 2) the end pairs that pass. Compacts the graph when it joined.
// `spent` (may be null) receives the pair ids of the fragments that support a join made here: they support no
// other one (dropout_bridge.h). `junctions` (may be null) receives one record per join: the tips the reads do
// not vouch for and the flank bases the crossing reads contradict, for markWeak() (dropout_single.h).
gappost::Stats closeGapsByPosterior(UnitigGraph& graph, const SequenceStore& reads, int threads, int mode,
                                    std::set<uint64_t>* spent = nullptr, std::vector<dsingle::Junction>* junctions = nullptr);
}  // namespace ts
