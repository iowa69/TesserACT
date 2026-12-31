// The words that only the whole molecule shows (TESSERACT_MATE_JOIN). A fragment that is shorter than its two reads together was read
// from end to end, but in two pieces: a word of k letters that contains the whole overlap and at least one letter of each side stands in
// neither read. mate_join.h finds the length of these fragments; here the missing words are given to the counter, for every k, as short texts.
// Each of them is shown by this one molecule and is counted once for it. No word that one of the reads shows is counted again, so depth,
// letters and pairs stay what they are: for every other step the two reads are two reads.
//
// Before that the two mates settle their letters. Reads lose certainty towards their end, and that is where mates overlap: in the
// metagenome this was tried on, 38 % of all wrong letters lay there. The corrector asks the other reads first (correct.h); what it leaves is
// a place where they are silent, and there the mate is the only other witness of the same letter:
//   a letter that was hidden in one mate and stands in the other is taken from there;
//   where the two contradict each other, the letter counts that was sequenced better, by the learned worth of the qualities. Neither was: both
//   stay as they are, and no text is made over them. A word needs all its letters, and none is invented.
// What is written in the end is judged by the reads as sequenced (base_certainty.h), so a letter settled here is still an open question there.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "mate_join.h"
#include "seqio.h"

namespace ts {
namespace save { struct Fields; }          // save_fields.h: writes the parts of a class to a save point and reads them back

class MateWords {
    friend struct save::Fields;
public:
    // Call it on the reads as loaded, before they are corrected.
    void find(const SequenceStore& reads, int threads);
    bool any() const { return joined_ > 0; }
    size_t joined() const { return joined_; }
    int lengthOf(size_t pair) const { return pair < length_.size() ? length_[pair] : 0; }
    const matejoin::Model& model() const { return model_; }

    // On the corrected reads. Only the overlaps of joined pairs are looked at.
    struct Settled { size_t givenBack = 0, changed = 0, open = 0; };
    Settled settle(SequenceStore& reads, int threads) const;

    // For every joined pair whose reads miss words of k letters: the stretch that holds these words and no other.
    SequenceStore texts(const SequenceStore& reads, int k, int threads) const;

    // The whole molecule of a joined pair whose reads miss words of k letters, with -1 for what is not known. The first read holds the letters
    // before `first`, the second one those from `second` on. False for every other pair.
    struct Whole { std::vector<int8_t> text; int first = 0, second = 0; };
    bool whole(const SequenceStore& reads, size_t pair, int k, Whole& out) const;

private:
    std::vector<uint16_t> length_;     // of the fragment, by pair; 0 = not joined
    size_t joined_ = 0;
    matejoin::Model model_;
};

}  // namespace ts
