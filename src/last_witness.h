#pragma once
// TESSERACT_LAST_WITNESS: a hidden letter goes back into the read that is the only one to go across.
//
// The corrector hides a letter that was probably misread, so that no word of the graph carries it. Where other reads
// show the place, nothing is lost: they carry the path. Where this read is the only one that goes across, hiding one
// letter cuts the genome in two, although the read itself proves that both sides belong together. Which letter stands
// there and whether the sides are neighbours are two questions; only the first one is open.
//
// Every hidden stretch is looked at beside the words that the reads still show (`seen`, those seen once included):
//   - another read shows the letter (a word that reaches it from the left or from the right): its letter is taken;
//   - nobody shows it: the read keeps its own, and the letter check of the finished records (base_certainty.h) writes N
//     where nothing proves it;
//   - the words already lead across, or go on differently from one of the two sides: the letters stay hidden.
// Of several reads that would cross from the same word, the one whose letters are least likely wrong is taken.
// There is no limit to set: a place is open or it is not.
#include <cstdint>
#include <functional>
#include <vector>

#include "counter.h"
#include "seqio.h"

namespace ts {

struct HiddenStretch { uint32_t read = 0, from = 0, to = 0; };   // letters [from, to) that were visible before

struct LastWitness {
    size_t stretches = 0;   // hidden stretches with visible words of the read on both sides, neighbours taken together
    size_t known = 0;       // the other reads lead across: nothing to do
    size_t elsewhere = 0;   // a side goes on differently in other reads
    size_t unread = 0;      // holds a letter that the machine did not read and nobody shows
    size_t taken = 0;       // another read crosses from the same word with better letters
    size_t given = 0;       // stretches given back
    size_t own = 0, shown = 0;   // letters in them: the read's own, and those that another read shows
    double seconds = 0;
};

// `seen`: the words of `reads` as they are now, with the letters hidden. `wrong(read, out)`: for every letter of the read the chance that it is misread.
LastWitness giveBackLastWitness(SequenceStore& reads, const std::vector<HiddenStretch>& hidden, const KmerTable& seen, int k,
                                int threads, const std::function<void(size_t, std::vector<double>&)>& wrong);

}  // namespace ts
