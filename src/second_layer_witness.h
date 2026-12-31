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
    struct Other { int more = 0, at = 0, reads = 0; double odds = 0; } length;   // the likeliest text of another length: so many letters more (< 0: fewer) before letter `at` of the join's text, the molecules that clearly show it, and its odds against the text as it is
    std::string said;                    // the text of the join, an open letter as most reads say
    int shown = 0;                       // Witnesses::crossing: reads at these ends that show the whole text, at its length, with letters on both sides
    bool copy = false;                   // the letters that tie the two sides stand in the genome more than once, and no molecule knows both sides
    bool proven() const;
};

// What the molecules say about the stretch that the two ends of a join share, or that lies between them (last_links.h): molecules with letters of both contigs
// beyond it in one read; reads that come from a, or from b, pass the stretch and say something else behind it; molecules that reach over it,
// and over windows as wide right beside it in a and in b.
struct Sides {
    int across = 0, leaveA = 0, leaveB = 0, over = 0, besideA = 0, besideB = 0;
    double apart = 1e300;                // odds that the same two stand at another distance: the shared letters are a word that stands twice, and the
                                         // molecules that reach over it are longer or shorter
    double turn = 0;                     // the same for one distance alone, a unit more in a text that turns there: a read goes from one contig into the other whatever the number of units
    double letters = 0;                  // that tie the two: those they share, or those of a read that goes across
};

// log4 odds that two texts of n letters, `other` of them different, are copies of each other, against chance: every share of changed letters is as likely as every other.
double sameText(int n, int other);

class Witnesses {
public:
    Witnesses(const endstate::State& s, int threads);
    ~Witnesses();
    Witnesses(const Witnesses&) = delete;
    Witnesses& operator=(const Witnesses&) = delete;
    // `links`: the neighbours whose distance is not known; they teach how far neighbours lie apart in this sample.
    std::vector<Proof> weigh(const std::vector<Join>& joins, const std::vector<Join>& links = {});
    // The same molecules, asked for the length of the text alone: `length`, `said`, `shown`, `slip`, `hanging`, `foreign` and `turned` are filled in. A join without a letter
    // between its ends is asked, too. `outside`: by join, reads that the state does not have at its ends.
    struct Outside { std::vector<uint8_t> letters; int at = 0; bool rev = false; };      // letters as in State::reads; at: where its first letter along the join stands, counted from the untrimmed end of a
    static int most();                   // so many letters more or fewer a text of another length can have
    std::vector<Proof> crossing(const std::vector<Join>& joins, const std::vector<std::vector<Outside>>& outside = {});
    std::vector<Sides> sides(const std::vector<Join>& joins) const;
    std::string learned() const;         // a line for the log
private:
    struct Impl;
    Impl* impl_;
};

}  // namespace secondlayer
}  // namespace ts
