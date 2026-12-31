// Filling a scaffold gap from the fragments that belong to it (TESSERACT_GAPFILL_COPY; 0 = off,
// 1 = act, 2 = audit).
//
// The gap filler's pool holds every read that shares a word with the flanks. Next to a repeat most
// of them come from other copies, and the search ends with many paths, or with the path of the
// deepest copy. In a coverage dropout the pool holds one or two reads that overlap by less than the
// search's word, or two tips that overlap behind a wrong base, and the search ends with none.
//
// Here a gap is filled by its own fragments only: a fragment counts when one of its reads holds a
// word that occurs once in the whole assembly, on a flank of this gap and facing it. Its mate is
// then inside the gap or on the other side, whatever copy its words look like. From these fragments:
//   candidates  every way from the left flank to the right one through their words (31 bases, and
//               shorter words only where 31 give nothing). The walk starts inside both flanks, so
//               overlapping flanks and wrong flank tips are candidates like any other;
//   likelihood  each fragment is laid on each candidate: mismatches at the error rate, the distance
//               of its reads at the library's insert sizes, and never less than the rate of stray
//               fragments, so that no fragment decides alone more than it can know;
//   decision    the posterior of the best candidate against all others (other copy, other number of
//               laps, other length), against a second sequence shown by the contrary fragments, and
//               against a sequence nobody saw (every written base must be carried by fragments).
// A wrong fill costs a hundred open gaps: it is written at a risk of at most 1/101.
//
// Error rate, stray rate and the reach of a fill are learned from the library's control windows,
// where the sequence behind the "gap" is known. The same windows, with all their fragments and thinned
// to the number seen at a real gap, test the whole decision. Thin and well covered closures are judged
// apart, and those at repeats apart from those in single-copy sequence: a class where the rule errs
// stays open. Known gaps lie where the library has reads, so they say nothing by themselves about a
// stretch that nobody read; for this all reads over the gap are taken away, and it must stay open.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <set>
#include <string>
#include <vector>

#include "seqio.h"

namespace ts {
namespace gapcopy {

constexpr int kAnchor = 31;            // word length that ties a read to a flank
constexpr int kInside = 100;           // bases inside either flank where the walk starts and ends
constexpr size_t kFlankMax = 900;      // bases of either flank looked at
constexpr double kMaxRisk = 1.0 / 101; // one wrong fill costs 100 open gaps
constexpr int kMolecules = 2;          // one molecule can have lost the stretch between the flanks: it never closes a gap alone

// Both reads as sequenced; b empty = no mate. spent: it supports a join made elsewhere (dropout_bridge.h); it may still
// speak against a closure, but it does not count for one.
struct Fragment { std::string a, b; bool spent = false; };

struct Site;
// The fragments of a site, read when they are needed; empty = they lie in Site::fragments.
using Loader = std::function<std::vector<Fragment>(size_t site)>;
struct Insert {
    double mean = 0, sd = 0;
    std::vector<double> cost;                  // [d]: -log of the share of fragments of length d, relative to the commonest
    bool usable() const { return mean > 0 && sd > 0; }
    double at(double d) const;                 // from `cost`, or from the normal law without it
};
// The insert sizes as the known sequences show them: fragments with both reads on one of them, each weighted
// by the places it could have had there. Falls back to `prior` below 500 fragments.
Insert measureInsert(const std::vector<Site>& sites, size_t first, const std::vector<std::string>& known, size_t n, const Insert& prior,
                     const Loader& load = {}, int threads = 1);

struct Site {
    std::string left, right;                   // flanks, no N, the gap between them
    std::vector<uint8_t> leftOnce, rightOnce;  // [p]: the word at p occurs once in the assembly
    std::vector<Fragment> fragments;
    int expected = 0;                          // the scaffold's own estimate of the gap (log only)
};

struct Model {
    double error = 0.004;                      // chance that a read base differs from its molecule
    double stray = 0.02;                       // chance that a fragment does not belong where its anchor lies
    Insert insert;
};

struct Verdict {
    bool close = false;
    // The closure: the last `dropLeft` bases of the left flank and the first `dropRight` of the
    // right one go, `fill` is written between what remains.
    int dropLeft = 0, dropRight = 0;
    std::string fill;
    std::vector<uint8_t> weak;                 // per base of `fill`: held by one fragment only, or disputed
    int gap = 0;                               // length between the flanks as given; < 0 = overlap
    size_t locusFragments = 0, candidates = 0;
    int word = 0, floor = 0;
    int carried = 0;                           // fewest fragments that carry a written step
    int linked = 0;                            // fragments tied to both flanks: the two belong together
    int fresh = 0;                             // as `carried`, without the fragments spent elsewhere
    std::vector<uint32_t> support;             // the unspent fragments (index in Site::fragments) that carry the closure
    int across = 0;                            // fragments with one read over the whole place, both edges (log only)
    int contrary = 0;                          // most fragments that agree on another base at one place
    int rival = 0;                             // most unfit fragments that share a word
    double wrongBases = 0;                     // expected number of wrong bases if closed
    int unfit = 0, informative = 0;            // fragments that fit the fill nowhere, of those that should
    // The parts of the risk: another length, a second sequence behind the flanks, a step nobody but
    // strays carries, a way that rewrites the flanks.
    double other = 1, second = 1, unseen = 1, foreign = 1;
    double risk = 1;
    const char* why = "";
};

Verdict solve(const Site& site, const Model& model);
// Does the walk next to the gap use words the assembly holds more than once?
bool atRepeat(const Site& site);

// ---- the stage ------------------------------------------------------------------------------------

struct Place {                                 // one gap of the scaffolds
    uint32_t contig = 0, start = 0, len = 0;   // the Ns
    std::string knownLeft, knownRight;         // assembled bases the scaffold left out next to them
};
struct Outcome {
    Verdict v;
    // The closure in the coordinates of the scaffold: [repStart, repStart + repLen) becomes `bases`.
    uint32_t repStart = 0, repLen = 0;
    std::string bases;
    std::vector<uint8_t> weak;
};
struct Learned {
    Model model;
    int controls = 0, judged = 0, right = 0, wrong = 0;
    // The known gaps by class, [carried by at most `thin` fragments][at a repeat]: closed and wrong, a window
    // once per class; and whether the closures of the class are used.
    int thin = 0;
    int closed[2][2] = {}, erred[2][2] = {};
    bool pass[2][2] = {};
    int holes = 0, holesClosed = 0;            // known gaps whose reads were taken away; those closed wrongly all the same
    bool trusted = false;                      // some class is used
    bool uses(const Verdict& v, const Site& s) const { return pass[v.carried <= thin][atRepeat(s)]; }
    std::string line;                          // for the log
};
// `controls`: windows of single-copy sequence, each at least 2 * kFlankMax + kControlGap bases.
constexpr int kControlGap = 320;
constexpr size_t kControls = 256;
// Learns the model from `known` (the full sequence of the sites from `first` on, the first `plain` of them
// single-copy) and tests solve() on them. A class is not used when it errs too often or too few could be tried.
void learn(const std::vector<Site>& sites, size_t first, const std::vector<std::string>& known, size_t plain, const Insert& insert,
           int threads, Learned& learned, const Loader& load = {});
// `spent` (may be null): pair ids of the fragments that support a join made before. With it, one fragment supports one
// closure too: the gaps are taken in order, and what closed one is spent for the next.
std::vector<Outcome> run(const std::vector<std::string>& contigs, const SequenceStore& reads, const std::vector<Place>& places,
                         const std::vector<std::string>& controls, const Insert& insert, int threads, Learned& learned,
                         const std::set<uint64_t>* spent = nullptr);

}  // namespace gapcopy
}  // namespace ts
