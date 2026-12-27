// The second layer (TESSERACT_SECOND_LAYER): takes the finished contigs and the raw reads, looks only at contig ends that are still open,
// and says which of them are neighbours: joined, neighbours at an estimated distance, or left open.
//
// WHO SAYS SO. Three solvers that look at the same reads in different ways, and know nothing of each other:
//   odds    second_layer_odds.h    all evidence of a place in one sum of odds; needs the graph
//   trial   second_layer_trial.h   cuts the contigs open at known places and learns there what evidence is worth
//   local   second_layer_local.h   draws every end out by its own reads; needs the graph
// None of them is right often enough alone where copies are near. Their mistakes are not the same ones, so a join is made when `trial` and
// at least one of the others name the same two ends at the same distance. (The other two alone: at copies they err together.)
//
// WHAT IS DONE WITH IT. The caller writes the joins into the contigs, and joins and links into the scaffolds (second_layer_join.h).
#pragma once

#include <functional>
#include <string>
#include <vector>

#include "end_state.h"
#include "one_place.h"
#include "second_layer_join.h"
#include "second_layer_witness.h"

namespace ts {
namespace secondlayer {

int mode();                              // 0 = off, 1 = act, 2 = log only

enum Solver { Odds = 0, Trial = 1, Local = 2, kSolvers = 3 };
const char* solverName(int solver);
struct Named { Decided by[kSolvers]; };  // what each solver says

// What is asked beyond the agreement of the solvers. All of it, always; the parts can be left out to measure what each of them does.
struct Care {
    bool letters = true;                 // a letter needs molecules of its own, else it is N (second_layer_witness.h)
    bool thin = true;                    // the library is learned from the longest contigs there are, not from those of 20,000 letters on
};

// `contigs`: as they are about to be written, letters in doubt as N. `closed`: whole molecules (circles, the spike-in), without open ends.
// `open` starts the reading of all pairs from the beginning, as in end_state.h. Throws what `open` throws, and std::bad_alloc.
// The answer is the same in every order and on either strand of the contigs, in every order of the pairs, and with every number of threads.
// `named` (may be null) takes what the solvers said, with a line for every place that each of them looked at; `known`: it is there already,
// and the solvers are not asked again (development). `own`: only so many of `contigs` are contigs; behind them stand short pieces of the graph,
// and what leads through some of those is one record from contig to contig, proven once more as a whole.
Decided solve(const std::vector<std::string>& contigs, const std::vector<char>& closed, const oneplace::Graph& graph,
              const std::function<oneplace::PairSource()>& open, int threads, const Care& care = Care(), Named* named = nullptr, bool known = false, size_t own = static_cast<size_t>(-1));

// The steps, for the tests and the program.
endstate::Learning learning(const Care& care);
// The records between contigs, when `d` speaks of the first `contigs` of `texts` and of short pieces behind them. Done twice it changes nothing.
Decided throughPieces(const Decided& d, const std::vector<std::string>& texts, size_t contigs);
Named ask(const std::vector<std::string>& contigs, const std::vector<char>& closed, const endstate::State& s, const std::function<oneplace::PairSource()>& open, int threads, const Care& care = Care());
// `witnesses` may be null: then the reads are not asked about letters and distances, and agreement alone decides (tests).
Decided vote(const std::vector<std::string>& contigs, const Named& named, Witnesses* witnesses, const Care& care = Care());

}  // namespace secondlayer
}  // namespace ts
