// The last question to the known links (TESSERACT_LAST_LINKS): two contigs that stand beside each other in a scaffold, with a gap between them whose letters
// nobody knew. The ends have grown since they were asked (second_layer_grow.h), and the letters that are not sure are known: so each of these places is asked
// once more, on the texts as they are now: by the solvers of the second layer, and then for letters that both tips share though none of them need be right to
// the last one (link_tips.h). Ends that no scaffold ties are not asked: the known neighbour is what makes so little evidence enough.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "one_place.h"
#include "second_layer_apply.h"

namespace ts {
namespace lastlinks {

int mode();                              // 0 = off, 1 = act, 2 = log only

// The pairs of ends that a gap of a scaffold ties, by the numbers of the written pieces (second_layer_join.h: out of end a, into end b).
std::vector<std::pair<int, int>> tied(const oneplace::Records& r);

// `fresh`: the texts are not those that the second layer was asked about; else its solvers would only say the same again.
secondlayer::Books run(oneplace::Records& r, const std::vector<std::string>& pieces, const std::vector<certainty::Library>& libraries, int threads, int mode, oneplace::Applied& before, bool fresh);

std::string html(const secondlayer::Books& b);     // for report.html; empty unless the step acts

}  // namespace lastlinks
}  // namespace ts
