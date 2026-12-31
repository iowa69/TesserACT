// Has an end of a join a second neighbour that nobody has seen? (TESSERACT_LAYER_SECOND)
//
// Where the genome has a stretch twice, or where not every cell of the sample has it at the same place, an end goes on in two ways. With many
// molecules the solvers see both and leave the place open. With one or two they see one way only, and silence about the other is no proof.
//
// The contigs tell it all the same: another end goes on with the same letters. WAYS are all pairs of ends of which one begins with the last
// letters of the other, more of them than chance finds once in a hundred samples like this one. How many of them are neighbours is learned from
// the molecules at all of them together, for a neighbour can have any share of the molecules at its end. Then: n molecules lead from one end of
// the join to the other, and none along another way. That the other way is nevertheless the main one has the probability that n + 1 draws miss
// it: 1 in 2^(n + 1), times what was learned. A join or link of which that is truer than one in a hundred stays open.
#pragma once

#include <string>
#include <vector>

#include "end_state.h"
#include "second_layer_join.h"

namespace ts {
namespace secondlayer {

struct Second {
    int molecules = 0;                   // that lead from one end to the other
    int ways = 0;                        // other ends that go on with the same letters
    double p = 0;                        // probability that the main neighbour is one of those
};
// `learned`: a line for the log.
std::vector<Second> seconds(const endstate::State& s, const std::vector<Join>& joins, std::string* learned = nullptr);

}  // namespace secondlayer
}  // namespace ts
