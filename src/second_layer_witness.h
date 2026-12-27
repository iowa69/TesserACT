// The second layer's last question, asked of the reads once more: is a join that the solvers agree on proven letter for letter?
//
// The two ends and the text between them are laid out as one piece (the BENCH), and every molecule near the two ends is laid on it: a read
// by its place on one of the contigs, and a mate that lies nowhere else by its letters and the length of its molecule. Then:
//
//   letters     A letter of the text is as sure as the independent molecules behind it, by the errors that this sample's reads have at each
//               quality. A wrong one costs a hundred N (kLossRatio): a letter that is wrong with more than this risk is N. A molecule that
//               nothing but itself bears out behind the end can be a foreign one; how often that happens is counted at the joins of
//               this sample.
//   distance    From one contig to the other leads a chain of reads that overlap. Where the weakest overlap is a word that stands twice within a
//               molecule's length, letters are missing. How often a word of that length does so is counted in the contigs of this
//               sample, for every distance, and weighed with the lengths of the molecules that cross.
//               A text that repeats itself where the ends meet (a row of repeats) fits at several distances: the two sides of an overlap are
//               laid on each other at all of them. A read that reaches over the whole row fits at one only.
//               Reads that hang over an end and say something else than the join speak against it.
//   turned      A molecule that folds back on itself shows behind the end the other strand of what lies before it. It is no witness.
#pragma once

#include <string>
#include <vector>

#include "end_state.h"
#include "second_layer_join.h"

namespace ts {
namespace secondlayer {

struct Proof {
    std::string text;                    // the letters that are proven, else N
    std::vector<Lone> lone;              // those of them that a single molecule proves
    double wrong = 1;                    // probability that the distance is not the one of the join
    double weakest = 0;                  // letters of the weakest overlap on the way from contig to contig; 0: there is none
    int other = 0;                       // the likeliest other distance that the letters here allow, less this one; 0: none
    int molecules = 0;                   // that bear out some of the text
    int pairs = 0;                       // with a mate on either side of the weakest overlap
    int foreign = 0, hanging = 0;        // reads that hang over one of the ends and say something else there; all of them
    int turned = 0;                      // molecules that may have folded back
    int jumps = 0;                       // reads that show the letters between the two sides once more
    double row = 0, slip = 0;            // of the odds against the distance: a row of repeats goes on; a read has a letter too many or too few
    bool copy = false;                   // the letters that tie the two sides stand in the genome more than once, and no molecule knows both sides
    bool proven() const;
};

class Witnesses {
public:
    Witnesses(const endstate::State& s, int threads);
    ~Witnesses();
    Witnesses(const Witnesses&) = delete;
    Witnesses& operator=(const Witnesses&) = delete;
    // `links`: the neighbours whose distance is not known; they teach how far neighbours lie apart in this sample.
    std::vector<Proof> weigh(const std::vector<Join>& joins, const std::vector<Join>& links = {});
    std::string learned() const;         // a line for the log
private:
    struct Impl;
    Impl* impl_;
};

}  // namespace secondlayer
}  // namespace ts
