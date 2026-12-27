// The second layer, solver "odds": all evidence of a place in one sum of odds.
//
// The first layer asks for coverage, words and votes. Where a genome is thin it stops although the reads, taken together, may know the answer.
// This layer looks at every end where the graph has no way on, and asks one question of all evidence at once: which other end is its
// neighbour, and at which distance? Every answer is a probability; what is written is what is worth its risk at the agreed price
// (kLossRatio: a wrong join costs a hundred open ends). No number in it depends on depth, organism or library: what it needs to know it
// learns from the sample (see below), and a line of the log tells it.
//
// HOW A PLACE IS WEIGHED
//   letters     The contig's last letters and all reads that hang over its end are one text, every letter with the probability of each of
//               its four values (by the quality of the reads, and how often that quality is wrong in this sample). Reads whose mate stands
//               before the end and that fit nowhere else are laid where letters and mate put them beyond doubt, onto the ends and onto
//               each other, until nothing moves any more.
//   distance    Then the two texts are held against each other at EVERY distance that the molecules allow. The weight of a distance is
//               the density of the lengths of all molecules that stand on both sides (the library's own histogram) times the likelihood
//               ratio of the letters. A shared stretch counts for as much as it is surprising in this genome (Language): a common word, or
//               one more unit of a tandem repeat, says little. The sum over all distances is the weight of the pair; the share of the best
//               one is the probability of that distance. Few reads count a long run of one letter badly: how often a read miscounts a run of each
//               length is measured where reads stand on contigs, and a gap whose length hangs on such a run is only proven when enough
//               molecules have counted it.
//   neighbours  against everything else that could make the same picture:
//               - strays: molecules whose mates do not belong together, at the rate measured inside long contigs, falling where reads start;
//               - copies: reads of another place that looks the same. A read near the end may fit its contig worse than its qualities allow;
//                 an end where a share of the reads does so, as a copy as deep as this genome would have it, has a copy (findCopies);
//               - letters alone (no molecule on both sides): as often as so long a word stands in a second place of this genome, and never
//                 where the text shows itself elsewhere, or a read near one of the ends has a second place;
//               - rivals: every other partner of either end, unless it can stand behind this one.
//   answer      A join when both the neighbour and the distance are sure; every letter between them that is not is N. When only the
//               neighbour is sure it is a link.
//   rounds      Joined contigs are one contig: molecules now reach over the small pieces that stood between them. Joins first, until no new
//               one is found, then links.
//
// WHAT IT LEARNS: the lengths of the molecules, their strays, how often each quality is wrong, how often a run of one letter is miscounted, the words of the genome and its tandem repeats, the
// depth, the share of ends with a copy and of spoilt reads, how many ends have a partner at all, how often words of each length repeat.
//
// The answer does not depend on the number of threads.
#pragma once

#include "end_state.h"
#include "second_layer_join.h"

namespace ts {
namespace secondlayer {
namespace odds {

Decided solve(const endstate::State& s, int threads);

}  // namespace odds
}  // namespace secondlayer
}  // namespace ts
