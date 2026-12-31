// Contig ends behind which the graph has no way, although molecules stand on both sides of the hole. Two ends are bridged when the
// molecules held by each of them name the other one, the reads over the two tips laid on top of each other show one text, and none of
// several halves of the molecules says something else. Asked by end_solver.cpp for the ends that its own posterior leaves open.
#pragma once

#include <utility>

#include "end_state.h"

namespace ts {
namespace endbridge {

// One Decision per join, link and open end. Its joins and links say in `why` what they are: "bridge; ..." and "link; ..." are found
// without the graph; the other ones follow the graph and serve inside to keep repeats apart.
endstate::Answer solve(const endstate::State& state, int threads);
double needs(const endstate::State& state);           // bytes that it takes beside the state, with TESSERACT_LEAN
// What it learns of the reads: the share of those with many errors, and their errors per letter. For the tests.
std::pair<double, double> poorReads(const endstate::State& state);

}  // namespace endbridge
}  // namespace ts
