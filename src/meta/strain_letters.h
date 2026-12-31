// TESSERACT_STRAIN_PHASE with TESSERACT_LOST_ARMS, after the chains are followed: letters of a shared piece that one of its genomes may not have.
//
// A piece that two genomes share is written twice, once for each. Where a few reads show another letter and do not prove it (lost_arms.h),
// both copies hold the letter of most reads, and in the copy of the thin genome that may be the letter of the deep one.
//
// The reads at such a place are asked once more, now that the copies are apart: most of them, or their mates, also hold letters that only one
// of the copies has, and so say to which genome they belong. A misread letter turns up among the reads of both genomes, a real one among those of
// one; and where the reads of one copy show both, two genomes still run through it. What this leaves open is not decided here: the letter goes on with its chance of being the wrong one, and is written by the rule for all letters.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "dropout_single.h"
#include "graph.h"
#include "lost_arms.h"
#include "seqio.h"

namespace ts {
namespace strainletters {

struct Heard { double own[2] = {0, 0}, other[2] = {0, 0}; };     // templates, by the strand of the read at the letter
// The chance that each of the copies has the other letter; and those that one genome has it (`one`) and that two genomes run through a copy, one with it (`two`).
struct Chances { std::vector<double> other; double one = 0, two = 0; };
// `through`: how often it is the latter, of the places where some genome has the other letter. `of[c]`: templates that belong to copy c by what else they hold; `loose`: those that hold
// nothing that tells; `share[c]`: the part of the templates that copy c gives; `spread`: squared relative spread of a depth between places.
Chances chances(const std::vector<Heard>& of, const Heard& loose, const std::vector<double>& share, double spread, const lostarms::Rates& r, double through);

struct Stats { size_t doubts = 0, copies = 0, settled = 0, changed = 0, open = 0; double through = 0.5, lost = 0; };     // `lost`: how often the letter of the other genome is lost at a place like these, learned from them
struct Change { uint32_t unitig = 0; size_t at = 0, was = 0, now = 0; };          // letters replaced in a unitig: where they began before any change in it, how many there were and are
// `settled`: letters of copies that stand at `bar` after all; `changed`: letters that became the other one, the more probable; `open`: those handed on in `out`.
Stats settle(UnitigGraph& g, const SequenceStore& reads, int threads, const std::vector<lostarms::Doubt>& doubts, const lostarms::Rates& r, double spread, double bar,
             std::vector<dsingle::Junction>& out, bool trace, std::vector<Change>* changes = nullptr);

}  // namespace strainletters
}  // namespace ts
