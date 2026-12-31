// K-mer spectrum read error correction.
//
// A sequencing error creates a run of k-mers that appear nowhere else in the
// data. Anchoring on a stretch of trusted k-mers and extending outward, each
// base that breaks the run is replaced with the one that restores it. Removing
// those errors before the larger-k iterations both shrinks the error cloud the
// counter has to hold and recovers sequence that would otherwise fall below the
// abundance cutoff.
#pragma once

#include <cstdint>

#include "counter.h"
#include "seqio.h"

namespace ts {

struct CorrectionStats {
    size_t readsExamined = 0;
    size_t readsCorrected = 0;
    size_t basesCorrected = 0;
    size_t readsUncorrectable = 0;   // no trusted k-mer to anchor on
    size_t basesMasked = 0;          // stretches correction could not vouch for
    // Default-off unique-best experiment. These count stopped extension walks,
    // and the bases masked by those stops, rather than successful substitutions.
    size_t ambiguousExtensions = 0;
    size_t ambiguityMaskedBases = 0;
};

// Rewrites `reads` in place. `solid` is the trusted k-mer set at `k`.
// `minMaskRun` is the shortest unvouchable stretch that is masked. Raising it masks
// less; a value above the read length masks nothing while still correcting. It is a
// parameter because masking and the abundance cutoff remove the SAME low-coverage
// bases, so separating them is the only way to measure either.
// TESSERACT_JUDGED_MASK: a stretch without trusted words is masked for what stands beside it, not for its length. Where the
// depth falls from n reads to less than the floor from one word to the next, either all the other reads end at this very word,
// or the base was read wrongly. A read ends at a given word once in its words, so a sudden fall from many reads is an error at
// any depth, a fall from two is the thin end of a genome, and one sample may hold both.
struct HiddenStretch;                 // last_witness.h
struct JudgedMask {
    bool on = false;
    double wrongBase = 0;     // rate at which this library's bases are wrong
    uint32_t floor = 2;       // fewest reads of a trusted word
    double lossRatio = 100;   // a true letter masked in a read that bridges two trusted stretches costs a join
    const struct LetterRates* letters = nullptr;   // letter_rates.h; learned here when not given
    std::vector<HiddenStretch>* hidden = nullptr;    // filled with the letters that were visible before (TESSERACT_LAST_WITNESS)
    double tailRatio = 3;     // in one that ends beyond the last trusted word, a few letters; a wrong tail kept hides a true overlap
    // a true base lost weighs as much as so many false ones kept: the graph clears a false end, nothing brings a lost base back
};
CorrectionStats correctReads(SequenceStore& reads, const KmerTable& solid, int k, int threads,
                             uint32_t minMaskRun = 8,
                             std::vector<uint32_t>* maskedReadIds = nullptr, const JudgedMask& judged = JudgedMask());

// Chance that so many of the n - 1 other reads over a word end within the next `reach` words that fewer than `floor` go on.
double coverageFalls(uint32_t n, uint32_t floor, double reach, double wordsPerRead);

}  // namespace ts
