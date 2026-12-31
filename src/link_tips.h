// Two contig ends that are known to be neighbours and may lie on each other, though no overlap of theirs is without a fault: the outermost letters of a
// contig are the least sure ones. Both tips are solved together (last_links.h).
//
//   Which overlaps are asked   every one whose letters fit better than chance over all distances would have it. Letters in doubt count by the chance that
//                              they are wrong (base_certainty.h), those of a tip that no read near the end vouches for (p2_ends.h) by every share of wrong
//                              ones alike. Two sure letters that differ forbid the overlap.
//   What is written            of every letter the surer one; where neither is, N, for the judge of the letters behind this step.
//   Who judges                 the molecules: how many go from one contig into the other in one read, how many pass the shared stretch and say something
//                              else, how many reach over it at all, against windows as wide right beside it. What these numbers are worth is learned in
//                              the run: the contigs are cut open where a stretch stands twice. The two sides of one place belong together, those of
//                              two places do not.
//   The distance               is weighed apart (second_layer_witness.h, Sides): where the text turns, one unit more is as good an answer as this one
//                              until the lengths of the molecules speak against it.
// A join is made when it is wrong less than once in TESSERACT_LAYER_BAR times and one.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "one_place.h"
#include "second_layer_join.h"

namespace ts {
namespace tips {

// `pairs`: out of the first end, into the second (second_layer_join.h).
secondlayer::Decided solve(const oneplace::Written& now, const oneplace::Records& r, const std::vector<std::pair<int, int>>& pairs, const std::vector<certainty::Library>& libraries, int threads);

}  // namespace tips
}  // namespace ts
