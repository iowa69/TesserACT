// DEEP_FLOW: which deep sequence is a molecule of its own (a plasmid, a phage) and which is a repeat of the chromosome.
//
// Why. The graph's limits for side branches are multiples of the depth of the sample. A letter that the sequencer gets wrong in
// 1-10 % of the reads at one site makes, on a plasmid at 5-100 copies, a side branch as deep as the chromosome; it clears those
// limits and the plasmid falls to pieces. Thinning the plasmid's reads to the depth the limits were made for takes the branches
// away. The same thinning on a repeat of the chromosome (ribosomal operons, mobile elements) takes away the depth that counts its
// copies. So the question is not "how deep" but "whose".
//
// How it is told, from the words of the uncorrected reads at the largest k of the ladder (what is shared for less than that does not
// hold the graph together there either):
//   1. One copy. The negative binomial fitted to the counts says how often a word of one copy is read.
//   2. Deep words. Those that one copy does not explain at 100:1.
//   3. Pieces. Deep words that follow each other, also over a side path shorter than a read, are one piece.
//   4. Exits. A repeat of the chromosome has to be entered and left: some path goes from it into sequence of one copy and on for
//      longer than a read. An error cannot do that: its words come back to the true sequence or end within one read. A chimeric
//      read can, but not as often as one copy is read. A piece with no way out that one copy would explain (again 100:1) is a
//      molecule of its own.
//   5. Trouble. For such a molecule every side branch and its count is known. chooseKeep() asks which share of the reads leaves the
//      fewest places where the graph breaks: too many, and side branches clear its limits; too few, and words are missing. The
//      molecule is thinned only when this spares at least one break, never below the depth of one copy, and by one share
//      everywhere, so that an array inside it, or an element two such molecules hold, stays as many times deeper as it was.
//      Otherwise nothing is touched.
#pragma once

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "counter.h"

namespace ts {

class SequenceStore;

// How often a word that the genome holds once is read: a negative binomial fitted from the valley of the counts to 1.6 modes.
struct OneCopy {
    double mean = 0, spread = 0;
    double words = 0;                          // how many such words there are
    bool ok() const { return mean > 0; }
    double at(double c) const;                 // P(X = c)
    double atLeast(uint32_t c) const;          // P(X >= c)
};
OneCopy fitOneCopy(const std::vector<uint64_t>& histogram);
double negativeBinomial(double c, double mean, double spread);

// The limits of the graph at the k the pieces were found at (its largest): a side branch at or below them is removed.
struct GraphLimits {
    double readLength = 0;                     // mean
    double bubble = 0.35;                      // x depth of one copy: a side branch that comes back undisturbed (SimplifyOptions)
    double connector = 0.12, floor = 3.0;      // x depth, or this many reads: any other one (TESSERACT_CHIMERA_FACTOR, _FLOOR)
    double weak = 0.10, weakBelow = 0.25;      // or this many times its neighbours', when also below that x depth (TESSERACT_LOCAL_WEAK)
};

struct DeepMolecule {
    struct Branch { float count = 0; bool nested = false; };   // nested: another branch lies closer than k, the arms are never compared
    size_t words = 0;                          // deep words, both strands as one
    double depth = 0;                          // their median count
    double shallow = 0;                        // one word in 101 is read less often than this
    size_t exits = 0;                          // ways out that one copy explains; 0 = a molecule of its own
    double exitFlow = 0;                       // how many reads go that way, all exits together
    double weakExit = 0;                       // the deepest way out that one copy does not explain
    std::vector<Branch> branches;              // every side branch, one entry per side it is seen from (a letter: two)
    std::vector<std::pair<uint32_t, uint32_t>> counts;   // (count, words with it)
    double keep = 1;                           // share of its reads that stays; 1 = left alone
    double breaksNow = 0, breaksThen = 0;
    bool own() const { return exits == 0; }
};

struct DeepPieces {
    int k = 0;
    OneCopy one;
    uint32_t deepFrom = 0, exitFrom = 0;       // a word is deep from this count on; a way out counts from this one on
    KmerTable piece;                           // deep word -> 1 + index into `list`
    std::vector<DeepMolecule> list;
};

DeepPieces findDeepPieces(const KmerTable& words, const std::vector<uint64_t>& histogram, int k, uint32_t maxReadLength);

// Breaks expected in a molecule when `keep` of its reads stay, and the share with the fewest.
double expectedBreaks(const DeepMolecule& m, const OneCopy& one, const GraphLimits& g, int k, double keep);
void chooseKeep(DeepMolecule& m, const OneCopy& one, const GraphLimits& g, int k);

// Which reads come from a molecule that is thinned. Its reads are known by their short words, because a read with an error in the
// middle has no long one, and leaving those reads in would make the errors more frequent, not rarer. A read that also holds words
// of sequence outside the molecule that resembles it (a related gene of the chromosome) is not one of its reads.
class OwnReads {
public:
    static constexpr int kWord = 21;
    OwnReads(const DeepPieces& d, const KmerTable& longWords, const KmerTable& shortWords);
    bool any() const { return in_.size() > 0; }
    uint32_t of(const SequenceStore& reads, size_t r) const;   // 1 + index of the molecule, 0 = none
private:
    const KmerTable& short_;
    KmerTable in_, out_;                       // short words of the thinned molecules; of what resembles them elsewhere
};

struct DeepOwnStats { size_t pieces = 0, own = 0, thinned = 0, pairs = 0, left = 0; };
// Lists the reads to leave out (ascending). `taken[r]` = 1 for every read of a thinned molecule, left out or not.
DeepOwnStats deepOwnSelect(const SequenceStore& reads, const DeepPieces& d, const KmerTable& longWords, const KmerTable& shortWords,
                           int threads, std::vector<uint32_t>& leaveOut, std::vector<uint8_t>& taken);

// The whole step (TESSERACT_DEEP_FLOW), between the first count and the correction. The pieces are looked for at the largest k of
// `ladder` at which a word of one copy is still told from a missing one. `leaveOut` holds what DEEP_NORM listed; with `act` the reads
// of the molecules thinned here are taken off that list and their own share is added; `own` holds that share alone. One log line per
// molecule, and a summary.
void deepFlow(const SequenceStore& reads, bool act, const std::vector<int>& ladder, int shortK, const KmerTable& shortWords,
              const std::vector<uint64_t>& shortHistogram, const GraphLimits& g, int threads, long long maxMemoryBytes,
              std::vector<uint32_t>& leaveOut, std::vector<uint32_t>& own);

}  // namespace ts
