// Does a gap fill contradict sequence that was already there? (part of TESSERACT_WEAK_KMER)
//
// The gap filler rebuilds the gap from the reads its flanks recruit. When a deeper relative of
// this locus shares the flanks, that pool is mostly the relative's, and the filler may step back
// from this locus' own thin flank (the anchor is "below the floor") and write the relative's
// sequence, over bases the graph had assembled for this locus. Two kinds of such bases exist:
//   * the flank tip a moved anchor steps over, and
//   * the first k-1 bases of the unitig behind the gap, which the scaffold leaves out while the
//     gap is open and gives back afterwards (GapFlankRecord::restore).
// A fill that spells both as they were is not in question. One that changes them claims that the
// old bases are damage. That claim is testable: reads that differ from the fill by sequencing
// error are a known small share of the reads that show the fill's version. When the reads that
// show the old version are too many for that, two real sequences compete.
//
// Which of the two belongs here is a second question. A flank tip of few reads can itself be the
// foreign one (it ran into another copy, or into a damaged read end that repeats), and then the fill
// repairs it. The case this check is for leaves a mark: the new version comes from another replicon
// or a repeat, and is deeper than one replicon can be here. So a fill is withdrawn only when its
// words are also more than kOneRepliconRatio times as deep as the old ones, beyond chance. With
// both versions at a like depth the gap filler's own decision stands, as without this check.
//
// The gap then stays open, and a flank tip that the withdrawn fill spelled differently is as
// undecided as the gap: from its first disputed base on it is written as N (maskTips), on the side
// where the unitig ends there. Bases of a unitig that goes on behind the tip are kept.
//
// The rule can only withdraw a fill. It uses the two versions' own read counts, no depth of the
// genome and no floor, so it reads the same at any abundance. Errors that repeat at one place
// (not independent) make it withdraw more, never less. A relative less than about
// kOneRepliconRatio times as deep is not caught.
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "resolve.h"

namespace ts {
namespace fillcheck {

// Known sequence at each N-run, in the order the runs occur (contig by contig, left to right).
struct Known {
    std::string left, right;   // adjoining the run's left / right flank; empty = nothing known
};
std::vector<Known> locate(const std::vector<std::string>& seqs, const std::vector<GapFlankRecord>& records);

// Flank bases in dispute after a withdrawn fill: the last `bases` of `flank` (left of the gap) or the
// first ones (right of it). `flank` also carries unchanged sequence, to find the place again.
struct Tip { size_t contig = 0; bool left = true; std::string flank; size_t bases = 0; };

struct Context {
    int mode = 0;              // 1 withdraw, 2 log only
    double errorRate = 0;      // per base, from the uncorrected reads; <= 0 = unknown
    std::vector<Known> known;
    std::vector<Tip>* tips = nullptr;   // receives the disputed tips of withdrawn fills (mode 1)
};

// One word position where the old and the new sequence differ.
struct Word { std::string was, now; int differ = 0; };

// The words of length k over every difference between the sequence as it was and as the closure
// `fill` of [repStart, repStart + repLen) leaves it. [gapStart, gapStart + gapLen) are the Ns.
std::vector<Word> changedWords(const std::string& contig, size_t gapStart, size_t gapLen, size_t repStart,
                               size_t repLen, const std::string& fill, const Known& known, int k);

// The tips a withdrawn closure disputes (none where the unitig continues with known bases).
std::vector<Tip> disputedTips(const std::string& contig, size_t contigIndex, size_t gapStart, size_t gapLen, size_t repStart,
                              size_t repLen, const std::string& fill, const Known& known);
// Writes them as N, after restoreGapFlanks(). A tip whose flank does not adjoin exactly one N-run of
// its contig is left alone. Returns the bases written.
size_t maskTips(std::vector<std::string>& seqs, const std::vector<Tip>& tips);

// P(at least `was` of was + now fragments show the old word | they are damaged copies of the new
// one, each needing `differ` errors). 1 when nobody shows the old word; 0 for an unknown rate.
double damageTail(int was, int now, int differ, double errorRate);

// The depth ratio two parts of one replicon may show; the same limit the plasmid grouping uses.
constexpr double kOneRepliconRatio = 2.0;
// P(at least `now` of was + now fragments show the new word | its true depth is at most
// kOneRepliconRatio times that of the old one). 1 when nobody shows the new word.
double deeperTail(int was, int now);

}  // namespace fillcheck
}  // namespace ts
