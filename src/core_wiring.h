// TESSERACT_CORE_WIRING: which entry of a collapsed repeat goes with which exit, decided on the graph
// before the pair resolver, and applied by giving every certified entry-exit pair its own copy of
// the core.
//
// A core is a unitig with at least two live links on each side. Its sequence is shared by all the
// copies; what tells them apart are the bases before it (the entry) and after it (the exit). A
// template (read pair or single read) that holds a word found only on entry i and a word found
// only on exit j says "i goes with j". The words are taken from the arm itself, from its unbranched
// continuation, and from the 30 bases of core next to it, so an arm that is one variant base in
// a two-copy repeat (2k-1 bp, every one of them inside an overlap) still has its 31 words. The
// older windows of LinkageCounter took only bases outside both overlaps and had none there.
//
// The decision is the posterior probability, over every copy number and every pairing table, that
// the chosen pairs are exclusive (repeat_wiring.h). What it needs is measured in the library:
//   expected templates  a fragment model (joint histogram of read lengths and insert, from pairs
//                       placed inside long unitigs) integrated over the exact word positions of the
//                       cell, times the depth of the weaker of the two arms -- a local depth, so a
//                       plasmid is judged at its own abundance and no genome-wide median is used
//   rate, dispersion    observed over expected in pseudo-cores: pairs of windows with the real
//                       cells' geometry laid inside long unitigs, where the truth is known
//   noise               templates that link a pseudo-core's window to a different, distant one
// With fewer than 30 pseudo-cores nothing is decided and the graph is untouched.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "graph.h"
#include "repeat_wiring.h"
#include "seqio.h"

namespace ts {
namespace dsingle { struct Junction; }
namespace corewire {

// ---- pure part ---------------------------------------------------------------------------------

struct Calibration {
    wiring::Calibrated rate{1.0, 10.0, 0.0, 0.0, wiring::ShrinkDirection::Both, 1e-6, 1e6};   // observed / expected
    wiring::Calibrated rho{20.0, 10.0, 0.0, 0.0, wiring::ShrinkDirection::Both, 0.5, 20.0};   // gamma shape of the local rate
    wiring::Calibrated eta{0.02, 30.0, 0.0, 0.0, wiring::ShrinkDirection::UpOnly, 1e-6, 0.5}; // noise per carried template
    int windows = 0;
    double odd = 0;                            // share of the windows that say nothing about the rate, where that is asked
};
struct Control { double observed = 0, expected = 0, stray = 0; };
// Ratio estimate of the rate; moment estimate of the dispersion with the Poisson part of every
// window removed at that window's own expectation; noise as an upper 95 % bound.
// `oddWindows`: a square lets one window in a thousand (350 templates where 30 are due, or 4 where 128 are) halve the
// shape. Rate and shape are then fitted by likelihood, beside a learned share of windows that are not one piece.
Calibration calibrate(const std::vector<Control>& controls, bool oddWindows = false);

// One core. counts/expected are row-major entries x exits; expected is for one copy at the cell's
// local depth, before the library's rate. `strayEntry[i]`: templates of entry i that leave the core into a
// base no exit has; `strayExit[j]` the mirror. expectedStray*: what one such copy would give.
struct Evidence {
    int entries = 0, exits = 0;
    std::vector<double> counts, expected;
    std::vector<double> strayEntry, strayExit, expectedStrayEntry, expectedStrayExit;
};
struct Decision {
    std::vector<std::pair<int, int>> pairs;   // certified exclusive pairs, empty = leave the core alone
    double joint = 0;                          // posterior that all of them hold together
    const char* reason = "";
};
Decision decide(const Evidence& e, const Calibration& c);

// Templates that contradict a set of exclusive pairs: those in the row or the column of a pair, but not in it.
// A few are chimeric fragments and misread arms, more are a third path that the split would cut: a thin
// plasmid or a minority strain that enters with one pair and leaves with the other. The solver's noise
// (2 % of a copy at least) hides such a path in a deep core.
struct Contrary { double carried = 0, contrary = 0; };   // templates in the pairs, templates against them
Contrary contradictions(const Evidence& e, const std::vector<std::pair<int, int>>& pairs);
// Stray templates per carried one, in one cell: the upper 95 % limit over the library's other cores that would be split
// (`others`), never above the solver's own noise, which is also the answer while those cores are few.
double strayRate(const Contrary& others, const Calibration& c);
// True when one cell holds more than strays explain (Poisson, one-sided 5 %).
bool hidesThinPath(const Evidence& e, const std::vector<std::pair<int, int>>& pairs, double rate);

// The longest fragment of the library, from the pairs that lie on one unitig: facing[x] pairs point at each
// other over a length in bin x, parallel[x] pairs run the same way at that distance and are therefore false. Two of the four
// orientations are parallel and one faces, so false pairs face half as often as they run parallel. Returns
// the first bin beyond which the facing pairs are no more than that (upper 95 % limit).
size_t longestFragmentBin(const std::vector<uint64_t>& facing, const std::vector<uint64_t>& parallel);
// In a mixture of close genomes the graph shows a piece that one of them lacks, and every pair of the other that spans the place lies
// thousands of letters apart: a handful at one length, none that run parallel. Returns the first bin, from the commonest length on, where
// pairs are no denser than all the longer ones are on average: there the library ends and such places begin. Used with `lostArms`.
size_t lastFragmentBin(const std::vector<uint64_t>& facing);

// ---- on the graph ------------------------------------------------------------------------------

struct Stats {
    int rounds = 0;
    size_t cores = 0, loops = 0, evaluated = 0, split = 0, copies = 0, merged = 0;
    int windows = 0;
    double rate = 0, rho = 0, eta = 0;
    int maxInsert = 0;
    size_t thin = 0;                     // cores left whole for a thin path the split would cut, most in one round
    double contrary = 0, carried = 0;    // templates against and for the pairs, over the cores split
    size_t chains = 0, phased = 0;       // chains of two genomes, and cores split on what their whole chain says (strain_phase.h)
    size_t inRow = 0;                    // places not asked: a way out leads back into the core within one fragment
    size_t bare = 0, bareLeft = 0;       // TESSERACT_STRAIN_CHAIN: shared stretches of k - 1 letters, and those that stay open
    size_t oneGenome = 0, misread = 0;   // chains that are one genome with letters misread on one strand, and the arms taken away there (lost_arms.h)
    size_t bridges = 0, bridged = 0, blanks = 0;   // sure pairings across unsure places, the cores they split, letters left open
};
// `act` false: audit, every core is measured and logged once and the graph is not changed.
// `trace` logs one [core-wiring-cell] line per committed pair with the joined sequence.
// `phase`: cores the templates leave undecided are asked together with the rest of their chain, by templates and depth. Where the
// order of the pieces is sure and a letter between them is not, both genomes go on and the letter goes to `blanks` (written N).
// `lostArms`, with `phase`: letters that the long words have lost and a few reads show go back first (lost_arms.h), and the depth of an arm is
// counted from the templates. For samples of many genomes alone: in an isolate the thin genome it brings to light is another sample's.
// `letterError`: wrong letters per letter of the library as sequenced (weak_kmer.h), for the lost arms.
Stats run(UnitigGraph& graph, const SequenceStore& reads, int threads, bool act, bool trace, bool phase = false,
          std::vector<dsingle::Junction>* blanks = nullptr, double letterError = 0, bool lostArms = false);

// True when a way out of the core leads back into it within `reach` letters: copies in a row, or a small ring. One fragment can then hold the
// arm before the first copy and the arm after the last, so a template between two arms does not say that they meet at this copy.
// The chain step does not ask such a place.
bool comesBack(const UnitigGraph& graph, uint32_t core, size_t reach);

// How far apart two arms may lie for fragments over both to have left `seen` templates, by the 100:1 bar: from the share of each fragment
// length, the fragments that start at a base, and how unevenly they start. 0: no distance explains them, or there are none to explain.
size_t rowReach(const std::vector<std::pair<int, double>>& lengths, double starts, double seen, double rho);

// Gives each pair its own copy of core u: entry ends[0][i], exit ends[1][j]. The unitig u keeps the links left over,
// or is deleted when none are; the core's depth is shared out by the depths of the arms.
void splitCore(UnitigGraph& graph, uint32_t u, const std::vector<std::pair<int, int>>& pairs);

}  // namespace corewire
}  // namespace ts
