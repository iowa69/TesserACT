// The solver for contig ends (end_solver.h) as a stage of the assembler: TESSERACT_END_SOLVER, 0 = off (default), 1 = act, 2 = log only.
//
// It stands just before the last joining step (one_place.h) and asks about the same contigs: those that would be written now, with the
// bases in doubt as N. Finished circles and the spike-in have no open ends. With 1 the two steps work together:
//   - both are asked about the same contigs, and every claim of one_place is followed along the chain that the solver makes;
//   - what both say is written once; a claim that reaches past the chain gets the ends that the chain leaves open;
//   - where they contradict each other nothing is written, and the log says so;
//   - the joins go into the records together (oneplace::carry). In the joined contigs the letters of repeat copies are asked for once
//     more (copy_bases.h): a copy that hangs on its flank now has the sequence beside it that belongs to it alone. Then base certainty
//     judges the joined text. A letter that the solver leaves open stays N;
//   - a link becomes N between two contigs of one scaffold, never a join.
#pragma once

#include <string>
#include <vector>

#include "end_state.h"
#include "one_place.h"

namespace ts {
namespace endstage {

int mode();

// What the solver says about the records as they stand. `idle` says why nothing was asked.
struct Asked {
    endstate::Answer answer;
    oneplace::Written contigs;
    std::string idle;
    int reach = 0;                      // length of a molecule
    double seconds = 0;
};
Asked ask(const oneplace::Records& r, const std::vector<certainty::Library>& libraries, int threads);

// The joins and links of the solver in the words of one_place (y follows x). `letters`: the contigs without N, by number; `masked`: with.
std::vector<oneplace::Join> asJoins(const endstate::Answer& a, const std::vector<std::string>& letters, const std::vector<std::string>& masked);

// The solver's statements and the claims of one_place, one plan. Changes both: what is not to be written gets its reason in `open` and is
// no link any more; a claim that reaches past a chain of the solver starts where the chain ends. `overlap`: k - 1.
struct Settled { size_t same = 0, beyond = 0, against = 0, narrow = 0; };
Settled settle(std::vector<oneplace::Join>& ends, std::vector<oneplace::Join>& place, const std::vector<std::string>& letters, int overlap, int reach);

// Both steps. `onePlace`: the mode of one_place.
oneplace::Applied run(oneplace::Records& r, const std::vector<certainty::Library>& libraries, int threads, int mode, int onePlace);

}  // namespace endstage
}  // namespace ts
