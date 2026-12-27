// Internal scoring experiment for branch selection; no reference information.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>
#include "steady_sort.h"

namespace ts {
namespace detail {

struct BranchEvidence {
    uint64_t source = 0;
    bool repeat = false;
    std::vector<double> scores;  // one entry per enumerated candidate route
    // v1.8 (WP-R part B), filled only when a rule that reads them is on:
    std::vector<double> expected;  // pairs expected per candidate route (empty = no expectation model)
    bool silent = false;           // TESSERACT_SPADES_RR_TRIVIAL_SUFFIX: after the last merge junction
};

// A collapsed-repeat source that supports every distinct destination carries no
// information about which copy's entry the current chain used. Its count
// imbalance can reflect copy number or sampling, so do not let it dominate
// distinctive source evidence. Routes sharing a destination are one alternative.
// Unique sources and repeat sources distinguishing alternatives retain all votes.
//
// liveOnly (TESSERACT_CROSS_SOURCE_EXCLUSION, gc-aware-repeat): judge "every destination" over
// the destinations at least one source supports. A destination no read pair reaches carries no
// evidence, so it should not let a collapsed source escape the rule -- which it otherwise does
// whenever the enumeration also lists an unsupported variant route (a SNP sibling of a real exit).
inline std::vector<bool> sharedRepeatSources(const std::vector<uint64_t>& destinations,
                                            const std::vector<BranchEvidence>& evidence,
                                            bool liveOnly = false) {
    std::vector<uint64_t> distinct;
    for (size_t i = 0; i < destinations.size(); ++i) {
        if (liveOnly) {
            bool live = false;
            for (const BranchEvidence& row : evidence)
                if (i < row.scores.size() && row.scores[i] > 0.0) { live = true; break; }
            if (!live) continue;
        }
        distinct.push_back(destinations[i]);
    }
    ::steady::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    std::vector<bool> shared(evidence.size(), false);
    if (distinct.size() < 2) return shared;
    for (size_t m = 0; m < evidence.size(); ++m) {
        if (!evidence[m].repeat) continue;
        bool everyDestination = true;
        for (uint64_t destination : distinct) {
            bool supported = false;
            for (size_t i = 0; i < destinations.size(); ++i) {
                if (destinations[i] == destination && evidence[m].scores[i] > 0.0) {
                    supported = true;
                    break;
                }
            }
            if (!supported) { everyDestination = false; break; }
        }
        shared[m] = everyDestination;
    }
    return shared;
}

inline std::vector<double> distinctiveBranchScores(const std::vector<uint64_t>& destinations,
                                                   const std::vector<BranchEvidence>& evidence,
                                                   bool liveOnly = false) {
    const std::vector<bool> shared = sharedRepeatSources(destinations, evidence, liveOnly);
    std::vector<double> scores(destinations.size(), 0.0);
    for (size_t m = 0; m < evidence.size(); ++m) {
        if (shared[m]) continue;
        for (size_t i = 0; i < scores.size(); ++i) scores[i] += evidence[m].scores[i];
    }
    return scores;
}

// ---- v1.8 resolver rules (WP-R): pure predicates, unit-tested in tests/test_v18_*.cpp ----

// R1 (TESSERACT_GC_FIT_CONVERGE). One smoothing pass of the GC-depth curve, in log space, over
// the neighbouring 1 % GC bins with a [1,2,1] kernel. A bin's say is its window mass capped at
// `massCap` (the mass at which a bin is trusted with its own estimate), so a thin bin is pulled
// towards its well-supported neighbours and never the reverse. Bins holding no window keep no
// information of their own and take the nearest bin that holds one.
inline void smoothGcCurve(std::vector<double>& logF, const std::vector<double>& mass, double massCap) {
    const int n = static_cast<int>(std::min(logF.size(), mass.size()));
    if (n == 0) return;
    const std::vector<double> in(logF);
    for (int b = 0; b < n; ++b) {
        if (!(mass[b] > 0)) continue;
        double num = 0, den = 0;
        for (int d = -1; d <= 1; ++d) {
            const int j = b + d;
            if (j < 0 || j >= n || !(mass[j] > 0)) continue;
            const double w = (d == 0 ? 2.0 : 1.0) * std::min(mass[j], massCap);
            num += w * in[j];
            den += w;
        }
        if (den > 0) logF[b] = num / den;
    }
    for (int b = 0; b < n; ++b) {
        if (mass[b] > 0) continue;
        for (int d = 1; d < n; ++d) {
            if (b - d >= 0 && mass[b - d] > 0) { logF[b] = logF[b - d]; break; }
            if (b + d < n && mass[b + d] > 0) { logF[b] = logF[b + d]; break; }
        }
    }
}

// M2 (TESSERACT_COLLAPSED_CORE) and M1's cross-node test share this predicate. A unitig is a
// collapsed core when both of its ends branch (live exits only), a fragment can span it, and its
// depth is above kCollapsedCoreOverSingle x the single-copy depth expected for it -- but not
// above the repeat threshold, where the depth test already calls it a repeat. `repeatThreshold`
// is the unitig's own threshold (repeatMultiplier x theta, or x theta x the GC expectation), so
// repeatThreshold / repeatMultiplier is its expected single-copy depth.
constexpr double kCollapsedCoreOverSingle = 1.3;
inline bool isCollapsedCore(size_t lengthBp, double coverage, double repeatThreshold,
                            double repeatMultiplier, size_t liveExitsStart, size_t liveExitsEnd,
                            double reachBp) {
    if (!(repeatThreshold > 0) || !(repeatMultiplier > 0)) return false;
    if (static_cast<double>(lengthBp) > reachBp) return false;
    if (liveExitsStart < 2 || liveExitsEnd < 2) return false;
    if (coverage > repeatThreshold) return false;   // a repeat by depth already
    return coverage > kCollapsedCoreOverSingle / repeatMultiplier * repeatThreshold;
}

// M3 (TESSERACT_LONE_EVIDENCE). A lone candidate is "the only way through the graph", which is
// a statement about topology, not about this chain: the release nominates it on zero pairs.
// With the rule a lone candidate needs the paired bar a contested one needs. (The exact-read-
// thread fallback is asked next and can still nominate the side.)
inline bool loneCandidateSupported(double pairs, double linkBar) { return pairs >= linkBar; }

// M4 (TESSERACT_THREAD_SUPPORT). Reads expected to thread a junction exactly, at the local
// k-mer depth: a read threads it when it covers the k-1 overlap at each end of the interior
// plus two bases of unique sequence beyond each (two unique anchors per flank), so the number
// of admissible read starts is readLen - k - 2 - interiorBp against readLen - k + 1 starts per
// unit of k-mer depth. `interiorBp` is the sequence the interior unitigs add (0 for a direct
// link). Returns 0 when the read cannot span the interior.
inline double expectedThreadingReads(double localKmerDepth, double readLen, int k, double interiorBp) {
    const double starts = readLen - static_cast<double>(k) + 1.0;
    if (!(localKmerDepth > 0) || !(starts > 0)) return 0.0;
    const double spanning = readLen - static_cast<double>(k) - 2.0 - interiorBp;
    return spanning > 0 ? localKmerDepth * spanning / starts : 0.0;
}
// The molecules a thread nomination needs: the paired bar, and at least kThreadSupportFloor or
// kThreadSupportFraction of the expectation above, whichever is larger. Relative on purpose: 2
// molecules are 5 % of the expectation at 40x and 1 % at 200x.
constexpr double kThreadSupportFloor = 3.0;
constexpr double kThreadSupportFraction = 0.10;
inline double threadSupportBar(double linkBar, double expectedThreading) {
    return std::max(linkBar, std::max(kThreadSupportFloor, kThreadSupportFraction * expectedThreading));
}
// A thread nomination is refused when the chain's unique members -- the ones whose pairs can
// only come from this copy -- put at least kThreadContraryPairs pairs on another destination
// and more than on the thread's own (E. coli library 2 NODE_140: unique member 0 pairs to the thread's
// target, 2 to the true continuation).
constexpr double kThreadContraryPairs = 2.0;
inline bool uniquePairsContradictThread(double uniquePairsForTarget, double uniquePairsForRival) {
    return uniquePairsForRival >= kThreadContraryPairs && uniquePairsForRival > uniquePairsForTarget;
}

// M5 (TESSERACT_SCAF_RUNNERUP). A scaffold join is the mutual best partner of two ports above a
// support floor; nothing asks how close the second-best partner of either port was. With the
// rule the winner must beat each port's runner-up by the same ratio a contested graph join
// needs (--tie-ratio). A port with no other partner passes.
inline bool scaffoldBeatsRunnerUp(double best, double runnerUp, double tieRatio) {
    return !(runnerUp > 0) || best >= tieRatio * runnerUp;
}


// =====================================================================================
// WP-R part B: the SPAdes resolver ports of the port specification 5.14 and PLAN rules R4, R5, R6.
// Pure functions; the resolver (src/resolve.cpp) and the dropout bridge call them, and
// tests/test_v18_*.cpp test them on hand-made numbers.
// =====================================================================================

// ---- expected read pairs between two unitigs (PORT 5.14 rule 25, rule 27 variant; R6) -------
//
// SPAdes calls a path edge a supporter of a candidate when its observed pair weight reaches a
// fraction of the IDEAL weight: what the library would put between the two edges at that
// distance. TesserACT counts read pairs (fragments), so the ideal is a fragment count:
//
//   expected = sum over fragment lengths L in the central window of the insert histogram
//                  share(L) x placements(L)
//              x  coverage / (2 x (readLen - k + 1))
//
// placements(L) is geometry: the fragment starts for which read 1 lies on the source unitig and
// read 2 on the destination (a read lies on the unitig that holds its midpoint). The last factor
// is the fragment-start density: a fragment gives two reads of readLen - k + 1 k-mers each, so a
// k-mer depth c is c / (2 (readLen - k + 1)) fragment starts per base. The window is the 10th to
// 90th percentile of the histogram and share(L) is NOT renormalised, so the expectation is the
// count the central 80 % of the fragments would give; a geometry only the tails can span has
// expectation 0, which is what "the source cannot reach this destination" means below.
struct InsertWindow {
    std::vector<std::pair<double, double>> bins;   // (fragment length, share of all fragments)
    int lo = 0, hi = 0;                            // the 10th and 90th percentile lengths
    double mass = 0;                               // sum of the shares (~0.8)
    bool usable() const { return !bins.empty(); }
};
// `histogram[L]` = same-unitig pairs observed with fragment length L. Unusable below
// `minObservations` pairs (the resolver's own insert fit needs 1000). Neighbouring lengths are
// pooled so that at most `maxBins` terms are summed per expectation.
inline InsertWindow centralInsertWindow(const std::vector<uint64_t>& histogram, uint64_t minObservations = 1000,
                                        double loQ = 0.10, double hiQ = 0.90, size_t maxBins = 64) {
    InsertWindow w;
    uint64_t total = 0;
    for (uint64_t c : histogram) total += c;
    if (total == 0 || total < minObservations || maxBins == 0) return w;
    int lo = -1, hi = -1;
    uint64_t acc = 0;
    for (size_t l = 0; l < histogram.size(); ++l) {
        acc += histogram[l];
        if (lo < 0 && static_cast<double>(acc) >= loQ * static_cast<double>(total)) lo = static_cast<int>(l);
        if (hi < 0 && static_cast<double>(acc) >= hiQ * static_cast<double>(total)) { hi = static_cast<int>(l); break; }
    }
    if (lo < 0 || hi < lo) return w;
    w.lo = lo;
    w.hi = hi;
    const size_t span = static_cast<size_t>(hi - lo + 1);
    const size_t width = (span + maxBins - 1) / maxBins;
    for (size_t from = static_cast<size_t>(lo); from <= static_cast<size_t>(hi); from += width) {
        double share = 0, moment = 0;
        for (size_t l = from; l < from + width && l <= static_cast<size_t>(hi); ++l) {
            const double s = static_cast<double>(histogram[l]) / static_cast<double>(total);
            share += s;
            moment += s * static_cast<double>(l);
        }
        if (!(share > 0)) continue;
        w.bins.emplace_back(moment / share, share);
        w.mass += share;
    }
    return w;
}
// Fragment starts for which a fragment of `fragLen` puts read 1 on the source and read 2 on the
// destination. The source occupies [0, lenFrom); the destination starts at
// lenFrom + interLen - (k - 1), `interLen` being what PairedResolver::scoreCandidate is given:
// the bases the route adds between the two (0 for a direct link) plus, for a chain member that
// is not the chain end, the bases from its far edge to the chain end.
inline double pairPlacements(double lenFrom, double lenTo, double interLen, int k, double fragLen, double readLen) {
    const double half = std::min(readLen, fragLen) / 2.0;
    const double destStart = lenFrom + interLen - static_cast<double>(k - 1);
    const double first = std::max(-half, destStart - fragLen + half);
    const double last = std::min(lenFrom - half, destStart + lenTo - fragLen + half);
    return std::max(0.0, last - first);
}
inline double expectedPairs(const InsertWindow& window, double lenFrom, double lenTo, double interLen, int k,
                            double readLen, double coverage) {
    const double kmersPerRead = readLen - static_cast<double>(k) + 1.0;
    if (!window.usable() || !(kmersPerRead > 0) || !(coverage > 0)) return 0.0;
    double geometric = 0;
    for (const auto& bin : window.bins) geometric += bin.second * pairPlacements(lenFrom, lenTo, interLen, k, bin.first, readLen);
    return geometric * coverage / (2.0 * kmersPerRead);
}

// ---- which sources vote (PORT 5.14 rules 22-25) ----------------------------------------------
//
// One function applies the voter rules to the evidence rows of a contested chain end (two or
// more distinct destinations; with one destination nothing is being chosen and every row votes):
//
//   rule 22  TESSERACT_SPADES_RR_TRIVIAL_SUFFIX  a row marked `silent` does not vote
//   rule 23  TESSERACT_SPADES_RR_REACH_ALL       a source votes only if it could have reached
//                                                 every destination (expected > 0 for each)
//   rule 24  TESSERACT_SPADES_RR_AMBIGUOUS_ALL   a source that supports every destination is
//                                                 dropped whatever its depth (the release drops
//                                                 only sources the depth test calls repeats)
//   rule 25  TESSERACT_SPADES_RR_SUPPORT_RATIO   "supports" = observed >= ratio x expected,
//                                                 instead of "at least one pair"
//
// Rules 24 and 25 belong together: with "at least one pair", one stray pair to a second
// destination silences an otherwise decisive source. The ratio is a parameter (the port specification: 0.3
// with the path-minimum local depth used here, 0.1 with a genome-wide depth).
struct VoterRules {
    bool excludeShared = false;   // the release's shared-repeat exclusion is in force
    bool liveOnly = false;        // TESSERACT_CROSS_SOURCE_EXCLUSION: destinations some source supports
    bool ambiguousAll = false;    // rule 24
    double supportRatio = 0.0;    // rule 25; 0 = "at least one pair"
    bool reachAll = false;        // rule 23
};
enum class Voter : uint8_t { Votes = 0, TrivialSuffix, OutOfReach, Shared };
struct VoterOutcome {
    std::vector<Voter> state;      // one per evidence row
    std::vector<double> scores;    // one per candidate route: pairs summed over the rows that vote
    size_t distinctDestinations = 0;
};
// Does `row` support candidate route `i`? With a ratio and an expectation: observed reaches the
// ratio of a positive expectation. Otherwise (no ratio, or no expectation model): one pair.
inline bool sourceSupports(const BranchEvidence& row, size_t i, double supportRatio) {
    if (i >= row.scores.size()) return false;
    if (supportRatio > 0 && i < row.expected.size())
        return row.expected[i] > 0 && row.scores[i] > 0 && row.scores[i] >= supportRatio * row.expected[i];
    return row.scores[i] > 0.0;
}
inline std::vector<uint64_t> distinctDestinationsOf(const std::vector<uint64_t>& destinations) {
    std::vector<uint64_t> distinct(destinations);
    ::steady::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    return distinct;
}
inline VoterOutcome applyVoterRules(const std::vector<uint64_t>& destinations,
                                    const std::vector<BranchEvidence>& evidence, const VoterRules& rules) {
    VoterOutcome out;
    out.state.assign(evidence.size(), Voter::Votes);
    out.scores.assign(destinations.size(), 0.0);
    const std::vector<uint64_t> distinct = distinctDestinationsOf(destinations);
    out.distinctDestinations = distinct.size();
    if (distinct.size() >= 2) {
        for (size_t m = 0; m < evidence.size(); ++m) {
            const BranchEvidence& row = evidence[m];
            if (row.silent) { out.state[m] = Voter::TrivialSuffix; continue; }
            if (!rules.reachAll || row.expected.size() < destinations.size()) continue;
            for (uint64_t destination : distinct) {
                double reach = 0;   // routes sharing a destination are one alternative
                for (size_t i = 0; i < destinations.size(); ++i)
                    if (destinations[i] == destination) reach = std::max(reach, row.expected[i]);
                if (!(reach > 0)) { out.state[m] = Voter::OutOfReach; break; }
            }
        }
        if (rules.excludeShared || rules.ambiguousAll) {
            // The destinations the exclusion is judged over: all of them, or (liveOnly) those at
            // least one voting source supports.
            std::vector<uint64_t> judged;
            for (uint64_t destination : distinct) {
                bool live = !rules.liveOnly;
                for (size_t m = 0; m < evidence.size() && !live; ++m) {
                    if (out.state[m] != Voter::Votes) continue;
                    for (size_t i = 0; i < destinations.size() && !live; ++i)
                        live = destinations[i] == destination && sourceSupports(evidence[m], i, rules.supportRatio);
                }
                if (live) judged.push_back(destination);
            }
            if (judged.size() >= 2) {
                for (size_t m = 0; m < evidence.size(); ++m) {
                    if (out.state[m] != Voter::Votes) continue;
                    if (!rules.ambiguousAll && !evidence[m].repeat) continue;
                    bool every = true;
                    for (uint64_t destination : judged) {
                        bool supported = false;
                        for (size_t i = 0; i < destinations.size() && !supported; ++i)
                            supported = destinations[i] == destination && sourceSupports(evidence[m], i, rules.supportRatio);
                        if (!supported) { every = false; break; }
                    }
                    if (every) out.state[m] = Voter::Shared;
                }
            }
        }
    }
    for (size_t m = 0; m < evidence.size(); ++m) {
        if (out.state[m] != Voter::Votes) continue;
        for (size_t i = 0; i < out.scores.size() && i < evidence[m].scores.size(); ++i) out.scores[i] += evidence[m].scores[i];
    }
    return out;
}

// TESSERACT_SPADES_RR_TRIVIAL_SUFFIX (rule 22). The chain is a walk, tail last. `entering[i]` is
// the number of unitigs that enter the junction walk[i] leaves through; `simpleBubble[i]` says
// that all of them also leave the junction walk[i] leaves from (parallel arms of one bubble).
// Walking back from the tail, a member whose exit junction nothing else enters does not vote:
// every genomic path that reaches the fork ahead came through it, so its pairs cannot tell the
// branches apart. The walk stops at the first junction something else enters (a merge), after
// stepping over simple bubbles -- a bubble arm keeps its vote, the walk continues behind it.
inline std::vector<char> trivialSuffix(const std::vector<int>& entering, const std::vector<char>& simpleBubble) {
    std::vector<char> silent(entering.size(), 0);
    for (size_t i = entering.size(); i-- > 0;) {
        if (entering[i] <= 1) { silent[i] = 1; continue; }
        if (i < simpleBubble.size() && simpleBubble[i]) continue;
        break;
    }
    return silent;
}

// TESSERACT_SPADES_RR_WEIGHT (rule 26). The weight of a destination is the expectation-weighted
// share of the sources that support it:
//
//   weight(d) = sum of expected(m, d) over voting sources m that support d
//             / sum of expected(m, d) over voting sources m with expected(m, d) > 0
//
// A destination is taken iff its weight reaches kRrWeightThreshold and no other destination's
// weight reaches best / kRrPriorityCoeff. SPAdes: weight_threshold 0.5 (0.6 with the local-depth
// expectation, which is the one used here), priority_coeff 1.5.
constexpr double kRrWeightThreshold = 0.6;
constexpr double kRrPriorityCoeff = 1.5;
struct RrWeights {
    std::vector<uint64_t> destination;   // distinct, ascending
    std::vector<double> weight;          // per distinct destination
    std::vector<double> ideal;           // the denominator: expected pairs over the voting sources
    int best = -1;                       // index of the heaviest destination (ties: the lowest id)
    double rival = 0;                    // the heaviest other weight
    bool accepted = false;
    const char* refusal = "";            // "" when accepted
};
inline RrWeights rrWeights(const std::vector<uint64_t>& destinations, const std::vector<BranchEvidence>& evidence,
                           const std::vector<Voter>& state, double supportRatio,
                           double threshold = kRrWeightThreshold, double priority = kRrPriorityCoeff) {
    RrWeights w;
    w.destination = distinctDestinationsOf(destinations);
    w.weight.assign(w.destination.size(), 0.0);
    w.ideal.assign(w.destination.size(), 0.0);
    for (size_t d = 0; d < w.destination.size(); ++d) {
        double supporting = 0;
        for (size_t m = 0; m < evidence.size(); ++m) {
            if (m < state.size() && state[m] != Voter::Votes) continue;
            const BranchEvidence& row = evidence[m];
            double ideal = 0;
            bool supports = false;
            for (size_t i = 0; i < destinations.size(); ++i) {
                if (destinations[i] != w.destination[d]) continue;
                if (i < row.expected.size()) ideal = std::max(ideal, row.expected[i]);
                supports = supports || sourceSupports(row, i, supportRatio);
            }
            if (!(ideal > 0)) continue;
            w.ideal[d] += ideal;
            if (supports) supporting += ideal;
        }
        w.weight[d] = w.ideal[d] > 0 ? supporting / w.ideal[d] : 0.0;
    }
    for (size_t d = 0; d < w.weight.size(); ++d)
        if (w.best < 0 || w.weight[d] > w.weight[static_cast<size_t>(w.best)]) w.best = static_cast<int>(d);
    for (size_t d = 0; d < w.weight.size(); ++d)
        if (static_cast<int>(d) != w.best) w.rival = std::max(w.rival, w.weight[d]);
    if (w.best < 0 || !(w.weight[static_cast<size_t>(w.best)] >= threshold)) w.refusal = "rr_weight_below_threshold";
    else if (w.rival > 0 && w.rival >= w.weight[static_cast<size_t>(w.best)] / priority) w.refusal = "rr_weight_rival_within_priority";
    else w.accepted = true;
    return w;
}

// TESSERACT_SPADES_SCAF_MUST_OVERLAP (rule 29). A scaffold join is written as a run of Ns. When
// the pairs say the two ends overlap -- the estimated gap is below -kMustOverlapSigmas standard
// errors -- an N-run is the wrong claim: either the ends share that overlap (then it can be
// verified on the sequences, and the join is kept) or the estimate comes from pairs that do not
// belong to one adjacency (then the join is refused). `trueGap` is the estimate in bases between
// the two flanks (negative = overlap), `sigma` its standard error.
constexpr double kMustOverlapSigmas = 3.0;
inline bool scaffoldMustOverlap(double trueGap, double sigma) {
    return trueGap < -kMustOverlapSigmas * std::max(0.0, sigma);
}
// An exact suffix/prefix overlap of `overlap` bases verifies an estimate of `trueGap` when it is
// at least kMinVerifiedOverlap bases (a chance match of l bases has probability ~4^-l) and the
// estimate does not contradict it: the release's tolerance for a flank overlap, 3 standard
// errors plus 20 bases for the estimator's short bias.
constexpr size_t kMinVerifiedOverlap = 4;
inline bool overlapVerifiesEstimate(size_t overlap, double trueGap, double sigma) {
    if (overlap < kMinVerifiedOverlap) return false;
    return std::fabs(trueGap + static_cast<double>(overlap)) <= kMustOverlapSigmas * std::max(0.0, sigma) + 20.0;
}
// Longest exact overlap, at most `maxOverlap` bases, between the end of `left` and the start of
// `right` (0 when none).
template <typename String>
size_t longestFlankOverlap(const String& left, const String& right, size_t maxOverlap) {
    const size_t top = std::min(maxOverlap, std::min(left.size(), right.size()));
    for (size_t l = top; l > 0; --l)
        if (left.compare(left.size() - l, l, right, 0, l) == 0) return l;
    return 0;
}

// R4 (TESSERACT_LOCAL_UNIQUE). The repeat test compares a unitig's depth with a genome-wide
// single-copy depth (theta, or theta x a GC expectation). Where a library over-covers a region
// the model does not explain, single-copy unitigs sit above the threshold, cannot anchor, and
// the contig ends there (E. coli library 1: 32 of the 35 junctions that end on a surviving error branch
// have a single-copy flank the depth test calls a repeat). Local uniqueness asks the
// neighbours instead: a unitig of at least 2k whose depth simply continues on both sides --
// exactly one neighbour that is not an error-like weak branch, at 0.75 to 1.6 x its own depth --
// is not the collapse of two copies, whose flanks would each carry about half its depth.
// `nonWeak[s]` is the number of neighbours of side s deeper than kLocalWeak x the unitig's own
// depth, `ratio[s]` the depth of that neighbour over the unitig's own (read only when
// nonWeak[s] == 1), `core[s]` whether that neighbour is a collapsed core (both of its ends
// branch into non-weak unitigs, a fragment spans it, and it is over 1.3 x its own expected
// single-copy depth): depth continuity with a two-copy unitig proves nothing.
constexpr double kLocalWeak = 0.2;
constexpr double kLocalUniqueLow = 0.75, kLocalUniqueHigh = 1.6;
enum class LocalUnique : uint8_t { Unique = 0, TooShort, Neighbours, Depth, Core, Chain };
inline LocalUnique localUniqueness(size_t lengthBp, int k, const size_t nonWeak[2], const double ratio[2],
                                   const bool core[2]) {
    if (lengthBp < static_cast<size_t>(2 * k)) return LocalUnique::TooShort;
    for (int s = 0; s < 2; ++s)
        if (nonWeak[s] != 1) return LocalUnique::Neighbours;
    for (int s = 0; s < 2; ++s)
        if (core[s]) return LocalUnique::Core;
    for (int s = 0; s < 2; ++s)
        if (!(ratio[s] >= kLocalUniqueLow && ratio[s] <= kLocalUniqueHigh)) return LocalUnique::Depth;
    return LocalUnique::Unique;
}
inline const char* localUniqueReason(LocalUnique v) {
    switch (v) {
        case LocalUnique::Unique: return "one_nonweak_neighbour_each_side_within_0.75-1.6x_own_depth";
        case LocalUnique::TooShort: return "shorter_than_2k";
        case LocalUnique::Neighbours: return "not_exactly_one_nonweak_neighbour_each_side";
        case LocalUnique::Depth: return "neighbour_depth_outside_0.75-1.6x_own_depth";
        case LocalUnique::Core: return "neighbour_is_collapsed_core";
        case LocalUnique::Chain: return "unary_chain_ends_at_collapsed_repeat_node";
    }
    return "";
}

// R5 (TESSERACT_DROPOUT_LOCAL). The dropout bridge takes a dead end only when its unitig sits
// at single-copy depth, and "single-copy" is 0.4 to 1.6 x the GLOBAL median depth: on a library
// with GC coverage bias no dead end passes (E. coli library 1: 36 dead ends, 0 eligible). With the rule
// the same band is taken around the single-copy depth expected for THIS unitig (the resolver's
// repeat threshold over its multiplier: theta, or theta x the GC model's expectation).
constexpr double kDropoutDepthLow = 0.4, kDropoutDepthHigh = 1.6;
inline bool dropoutDepthEligible(double coverage, double singleCopyDepth) {
    return coverage >= kDropoutDepthLow * singleCopyDepth && coverage <= kDropoutDepthHigh * singleCopyDepth;
}

// R6 (TESSERACT_PAIR_BAR_LOCAL). The pair bar is max(floor, min(6, factor x theta)): a floor
// and a cap in absolute pairs and one genome-wide depth, so it is 2 to 6 pairs at a junction
// where 30 are expected and at one where 300 are. With the rule the bar of a chain end is the
// floor, or kPairBarLocalFraction of the pairs expected for the picked continuation at the
// local depth of its thinner flank and at its distance, whichever is larger. The genome-wide
// term is gone, so nothing is raised globally: the bar rises only where the expectation is
// high (above floor / fraction pairs), and never falls below the configured floor.
// The fraction is the "accept" edge of pattern rule R4 (observed / expected >= 0.35; the
// 0.10-0.35 band needs linkage). The floor passed in is the RELEASE bar of the run, so the rule
// can only raise the bar, never lower it.
constexpr double kPairBarLocalFraction = 0.35;
inline double localPairBar(double floorPairs, double expectedPairsHere) {
    return std::max(floorPairs, kPairBarLocalFraction * std::max(0.0, expectedPairsHere));
}

}  // namespace detail
}  // namespace ts
