// A join of the solver for contig ends, held against the reads that cross it (TESSERACT_CROSSED_JOINS).
//
// The solver lays the reads over the two ends without a letter too many or too few, and takes the distance at which their letters agree best in
// sum. Where the genome has a similar stretch elsewhere that is a letter shorter, the reads of that stretch can carry the sum: the text is
// then theirs, and no read of this place has it. So every join is asked once more, molecule by molecule: is the text likelier with some letters more
// or fewer at one place, when a read may also have lost or won a letter itself (counted in this sample)? The evidence bar decides:
//
//   the other length is as many times likelier as the bar    it is taken; its new letters are open ones, named by the reads that cross
//   the length that is written is so                          nothing changes
//   neither, and a read has seen the letters on both sides    nobody knows the length: a link, its place a gap in the scaffold
//
// Where no read says clearly that the length is another one nothing is said against it: the solver took it from the graph or from the lengths of
// the molecules, and it stays.
//
// The state knows of a read only the places that are about as good as its best one. Where a copy in another contig holds this place whole, letters
// on both sides with it, a read across lies there and at neither of these two ends: the solver sees the tips alone, a few letters behind each
// end. So for a text that no way through the graph has and no read at these ends shows, the reads are gone through once more for those that hold the
// words on both sides. If any shows the length that is written, it stands. If none does, those that show another one have their say.
//
// Only the length is decided here. What the letters are is judged on the joined text, as for every join (one_place.h).
#pragma once

#include <cstddef>
#include <functional>

#include "end_state.h"

namespace ts {
namespace crossed {

bool on();
struct Counts { size_t asked = 0, changed = 0, open = 0, copies = 0; };      // copies: joins that reads of a copy elsewhere had a say in
Counts decide(const endstate::State& s, endstate::Answer& a, double bar, const std::function<oneplace::PairSource()>& open, int threads);      // `open`: all pairs once more, as for makeState; may be empty

// The join with `more` letters before letter `at` of its text (more < 0: so many fewer from there on). `at` counts from the first letter that
// stands behind end a as it is cut; where the two ends overlap it can be negative. New letters are N. False: the ends are too short for it.
bool edit(const endstate::State& s, endstate::Decision& d, int more, int at);

}  // namespace crossed
}  // namespace ts
