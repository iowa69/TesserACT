// Locus polishing (TESSERACT_POLISH_LOCUS): is this base the base of THIS copy?
//
// The majority polisher (polish.cpp) places a read by k-mers the contigs hold once. Where one copy
// of a repeat was written with the base of another, the two copies spell the same k-mers, so no read
// can be placed across the wrong base: the polisher has no votes exactly where a copy error sits.
// Here a read without a place of its own is placed by its mate, and only fragments tied to the locus
// vote: both mates on the contig, facing, at a distance the library produces, at least one of them
// placed by k-mers the contigs hold once. The bases are read as sequenced, because a base the
// corrector replaced is not evidence about a copy.
//
// A column is then a comparison of two statements about the molecule the contig stands for,
//     C: its base is the one written        A: its base is the best other one,
// each explaining the same fragments as (own copy) + (foreign copies placed here) + (read errors):
//   own copy    its depth is drawn from the depths this contig shows elsewhere, scaled by the share
//               of fragments that fit between the column and the contig ends. There is no genome
//               median: a contig at 1x expects one fragment, and one missing fragment says nothing.
//   foreign     another copy of any abundance (scale-free, 1/n), at the rate at which this
//               library, and this neighbourhood, shows columns with two real bases. Such a copy may
//               share most of the contig with the own one and fill its windows. But where the shared
//               stretch ends its reads leave the contig, and only the own copy's reads go on. So where
//               reads leave, C is also tried with the depth of the reads that cross; at a run of N,
//               which no read crosses, with that of the pairs that do.
//   errors      the library's own rate; a systematic error belongs to one read strand, so flipping
//               both strands needs two independent events. Its rate comes from the columns that are
//               mixed on one strand only; unlike copies, it does not depend on the neighbourhood.
// So C is refuted only when the own copy, had it carried the written base, would have been seen.
#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "seqio.h"

namespace ts {
namespace locus {

// Fragments of one column, by read strand on the contig (0 = forward), for two bases.
struct Counts {
    uint32_t cur[2] = {0, 0};
    uint32_t alt[2] = {0, 0};
    uint32_t curAll() const { return cur[0] + cur[1]; }
    uint32_t altAll() const { return alt[0] + alt[1]; }
};

// The own copy's expected fragment depth as a distribution: (depth, weight), weights sum to 1.
struct DepthPrior {
    std::vector<std::pair<double, double>> points;
    // Fragments that cross a place of this contig where others leave it, < 0 when none leave, and the
    // share of the fragments over a column that would be seen to cross; at the place that allows the
    // shallowest own copy.
    double crossing = -1, crossingShare = 1;
    bool usable() const { return !points.empty(); }
};

struct Rates {
    double error = 0;     // a read shows one particular wrong base
    double foreign = 1;   // a column carries a second real base (upper confidence bound)
    double systematic = 1; // a column misreads on one read strand, whatever the strength (upper bound)
    double wrong = 0;     // prior that a written base is wrong
};

struct Decision {
    double logCurrent = 0;    // log likelihood of C
    double logAlternate = 0;  // log likelihood of A
    double errorProbability = 0;  // posterior that the written base is wrong
    bool change = false;
};

// A wrong base costs as much as this many missed corrections (the project's rule for joins). A
// change needs posterior odds above it.
constexpr double kWrongCost = 100.0;

// One-sided 95% upper confidence bound of a Poisson mean after `events` events.
double poissonUpper(double events);

// P(own copy shows n fragments) under the depth prior, `share` of them able to cover the column.
double ownDepthProbability(const DepthPrior& prior, double share, uint32_t n);

// The contig's window depths, one library-wide pseudo-window, and the weight of a depth of zero
// that no observation excludes: 1 / (windows of the library + 1).
DepthPrior makeDepthPrior(const std::vector<double>& contigWindows, const std::vector<double>& libraryWindows);
// The same with the library's windows counted once for all contigs: twice the depth, rounded, and how many windows show it.
struct WindowCounts { std::vector<std::pair<long, size_t>> count; size_t all = 0; };
WindowCounts countWindows(const std::vector<double>& windows);
DepthPrior makeDepthPrior(const std::vector<double>& contigWindows, const WindowCounts& library);

// P(own copy shows n fragments), given the ones that cross where others leave. They are a count
// themselves: none seen does not mean a depth of zero, nor, where few would be seen, a large one. An
// upper bound over both readings, not a distribution.
double crossingDepthProbability(const DepthPrior& prior, double share, uint32_t n);

Decision decide(const Counts& n, const DepthPrior& prior, double share, const Rates& rates);

// Fragments expected to have a read on either side of a gap, per fragment over a column.
double gapShare(const std::vector<int>& inserts, int readLength, size_t gap);
// Share of a fragment's covering positions that remain possible for a column `left` bases from the
// contig start and `right` bases from its end; 1 in the interior.
double coverShare(const std::vector<int>& inserts, int readLength, size_t left, size_t right);

// The part [first, second) of a read, laid at `start` on the contig, that belongs there: its best
// stretch. What lies behind an indel or beyond the end of a shared stretch is left out.
std::pair<size_t, size_t> votingSpan(const std::vector<int8_t>& read, const std::string& contig, long long start);

struct Stats {
    int mode = 0;
    size_t pairsPlaced = 0, rescued = 0, columns = 0, mixed = 0, strandEvents = 0, exits = 0, examined = 0, changed = 0;
    int insertLow = 0, insertHigh = 0;
    double leastCrossed = -1;   // fewest fragments across a place where others leave, over all contigs
    double errorRate = 0, foreignRate = 0, systematicRate = 0, expectedWrong = 0;
    const char* idle = "";   // why nothing was examined, "" when it ran
};

// mode 0 = off, 1 = act, 2 = audit (log only).
int mode();
Stats run(std::vector<std::string>& contigs, const SequenceStore& reads, int threads, int mode);
void logStats(const Stats& s);

}  // namespace locus
}  // namespace ts
