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

#include <array>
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

// The same with a rate of false links of this place's own (ClassOdds::rate). oneRate, if given: what the line above returns.
double likelihoodRatio(const Evidence& e, const Calibration& c, double falseRate, double* oneRate);

// ---- the same by class (TESSERACT_SCAFFOLD_CLASSES) ----
//
// In a mixture false pairs are not spread evenly over the reads: chains at 1x are often what is left of a deeper
// relative or of one genome in many, and draw thirty times as many of them as chains at 10x. One rate for the sample
// promises 60 wrong links of 37,600 where 1,800 are. Two things are learned by the depth of the chains instead:
//
//   rate   links that cannot be true, per (read here x read there), for each two classes of depth. They are counted
//          deep inside chains, as before, and at the ends themselves: both reads near an end, but together longer than
//          any fragment. The larger of the two rates holds, and never less than the one rate of the sample.
//   fit    letters in which the two reads differ from the text they lie on. P(so many | the pair is at home) is taken
//          from pairs inside one chain, P(so many | false) from the impossible links; their ratio multiplies the odds.
//
// A class is a quarter of a doubling of depth. One that holds too few events is taken together with its neighbours; a
// sample that holds too few in all keeps the one rate.
constexpr int kDepthClasses = 64;        // from 0.25x to 16,000x
constexpr int kFits = 8;                 // 0, 1, 2, 3, 4-5, 6-9, 10-19, 20 letters and more
constexpr double kEnough = 20;           // events that give a rate to about a fifth of its size (1 / sqrt(20)); with 10 or 40 one join in ten more or less, as many wrong in a hundred

int depthClass(double depth);
double depthOfClass(int depthClass);     // where it begins
int fitClass(int letters);

// Events of two classes. An event of unlike classes stands half at (a, b) and half at (b, a), so that every square of
// the table holds events and chances in the same way.
struct ClassPairs {
    std::vector<double> at = std::vector<double>(static_cast<std::size_t>(kDepthClasses) * kDepthClasses, 0.0);
    void add(int a, int b, double n);
    double operator()(int a, int b) const { return at[static_cast<std::size_t>(a) * kDepthClasses + static_cast<std::size_t>(b)]; }
};
using FitCounts = std::vector<std::array<double, kFits>>;       // [class of depth][fit]

struct ClassCounts {
    ClassPairs deepPlaces, deepPairs;    // impossible links inside chains: places, and pairs of reads that could make one
    ClassPairs endPlaces, endPairs;      // the same at the ends: pairs of ends with a link that is too long for them
    FitCounts home = FitCounts(kDepthClasses, std::array<double, kFits>{});      // pairs that lie in one chain as they should
    FitCounts strange = FitCounts(kDepthClasses, std::array<double, kFits>{});   // impossible links, by the thinner of their two chains
};

// The chances for ClassCounts::endPairs: reads[class][x] = reads with x bases to their end. A pair is too long from `least` bases on.
void addEndPairs(ClassPairs& to, const std::vector<std::vector<double>>& reads, long least);

class ClassOdds {
public:
    ClassOdds() = default;
    ClassOdds(const ClassCounts& n, const Calibration& c);
    double rate(int a, int b) const { return rate_[static_cast<std::size_t>(a) * kDepthClasses + static_cast<std::size_t>(b)]; }
    double fit(int a, int b, int fitClass) const { return fit_[static_cast<std::size_t>(a < b ? a : b)][static_cast<std::size_t>(fitClass)]; }

private:
    std::vector<double> rate_;
    FitCounts fit_;                      // never rises with the letters that differ
};

// Posterior odds of "i and j are neighbours" against every other explanation. `ratio` from
// likelihoodRatio; rivalsI, rivalsJ = the summed ratios of all other places i and j are linked to; ends =
// number of chain ends (each is the partner of an end with prior 1 / ends). Without the join, i and j choose
// their partners independently, so their rivals multiply. The result is a lower limit: two rivals that
// exclude each other are counted together.
// The prior is the same for every pair of ends, also where both are dead, unlike in the evidence stage (evidence.h, KINDS). The rate learned there
// is stricter than 1 / ends: on a metagenome of 65,000 dead ends about a fifth of it, and most joins of this step would fall below the price,
// while 2,373 of them were right and 2 wrong. The two steps contradicted each other at no end.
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

bool accept(double odds, double price = kPrice);

}  // namespace joinodds
}  // namespace ts
