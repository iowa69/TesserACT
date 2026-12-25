// Calibrated odds for a scaffold join (class JOIN of the decision matrix, rows JOIN.11a / JOIN.11b).
//
// The matrix and the release accept a scaffold join on a count: at least min(10, max(3, 0.06 x median
// depth)) pairs. A dropout is often crossed by one or two fragments, whatever the depth beside it, so the
// count refuses right joins and says nothing about how likely a wrong one is. Here the two explanations
// of the same links are compared:
//
//   adjacent, gap g   a read x bases before the end is mated t * f(x + y + g) of the time to the base y
//                     inside the partner. f = the library's fragment lengths, t = the share of fragments
//                     that survives the dropout, unknown, uniform on 0..1; g uniform on the possible gaps.
//   not adjacent      the pair is false (chimeric fragment, misplaced mate). The rate is measured on pairs
//                     that cannot be true: a read that points into its own chain, further from the chain's
//                     end than the longest fragment, with its mate on another place. It is proportional to
//                     the reads on both sides, so it scales with the LOCAL depth of both ends (0.3x or
//                     100x). It counts places: further links at one place cost only the measured pile-up share.
//
// All rival places of either end stay in the denominator. No genome-wide depth is used. Every rate is a
// one-sided 95 % upper bound, so no observed false pair is not a zero rate. Without a fragment model or
// decoys the answer is "no calibration" and the release count stands alone.
#pragma once

#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace ts {
namespace joinodds {

// One wrong join costs a hundred missed ones (the project's stated price), hence 100 : 1.
constexpr double kPrice = 100.0;

// Upper one-sided 95 % limit of a Poisson mean after n events (exact; 3.0 for n = 0).
double poissonUpper(double n);

struct Calibration {
    bool usable = false;
    double falseRate = 0;            // expected false links per (read here x read there), upper bound
    double pileUp = 1;               // P(another link at a false place), upper bound
    std::vector<double> pdf;         // pdf[f] = probability of fragment length f, sums to 1
    std::vector<double> tail;        // tail[f] = P(length >= f)
    int maxFragment = 0;             // longest fragment of the model; the window of an end
    long long falsePlaces = 0;       // places a false link opened
};

// histogram[f] = fragments of length f; lo..hi = the plausible range. falseLinks = independent links that
// cannot be true, crowdedLinks = those of them with company at the same pair of places, falsePlaces = the
// number of distinct pairs of places they lie at; readPairsDeep = number of (read, read) combinations in
// which such a link could have been seen.
Calibration calibrate(const std::vector<std::uint64_t>& histogram, int lo, int hi, long long falsePlaces,
                      long long falseLinks, long long crowdedLinks, double readPairsDeep);

// The evidence for one pair of ends.
struct Evidence {
    std::vector<int> spans;          // per independent fragment: bases up to end i + bases up to end j
    std::vector<int> reachI, reachJ; // per read that points out of the end: bases from its start to the end
    int minGap = 0;                  // most negative gap allowed: -(k - 1)
    int minAnchor = 1;               // bases a mate needs in the partner to be placed
};

// P(links | adjacent) / P(links | not adjacent); 0 without links or calibration.
double likelihoodRatio(const Evidence& e, const Calibration& c);

// Posterior odds of "i and j are neighbours" against every other explanation. `ratio` from
// likelihoodRatio; rivalsI, rivalsJ = the summed ratios of all other places i and j are linked to; ends =
// number of chain ends (each is the partner of an end with prior 1 / ends). Without the join, i and j choose
// their partners independently, so their rivals multiply. The result is a lower limit: two rivals that
// exclude each other are counted together.
double posteriorOdds(double ratio, double rivalsI, double rivalsJ, double ends);

// Given that the two are neighbours: the exact overlap that is more likely than all other places together, 0 when
// none is. Every gap gets the links as in likelihoodRatio, and a negative one the sequences, which must agree exactly there.
// tail = sequence into the end i, head = sequence out of the end j. `accident` from overlapRate. (The gap itself is
// not taken from here: one or two fragments leave it so open that its median is worse than the simple estimate.)
int provenOverlap(const Evidence& e, const Calibration& c, const std::string& tail, const std::string& head, double accident);

// Upper 95 % limit of the share of end pairs that overlap exactly without being neighbours: repeats and simple sequence
// make this far more common than 4^-length. Only lengths that chance alone would not give anywhere are counted. tails =
// the sequence into every end (empty = no end); pairs in `linked` (i < j) may be neighbours and are not counted.
double overlapRate(const std::vector<std::string>& tails, const std::set<std::pair<std::size_t, std::size_t>>& linked);

bool accept(double odds);

}  // namespace joinodds
}  // namespace ts
