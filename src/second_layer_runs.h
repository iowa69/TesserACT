// What the contigs of a sample teach about its reads and its genome, for more than one step of the second layer.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "end_state.h"

namespace ts {
namespace secondlayer {

constexpr int kLongestWord = 64;                             // longer shared words are counted as this one: 64 letters by chance are 1 in 4^64
// By length of a word: how often it stands again at a given distance within reach.
std::array<double, kLongestWord + 1> repeatedWords(const endstate::State& s, int threads);
// How often a read of this sample shows a run of one letter longer or shorter than it is, by the length of the run.
std::vector<double> miscountedRuns(const endstate::State& s);
inline double miscounts(const std::vector<double>& by, int run) { return by.empty() ? 0 : by[run < static_cast<int>(by.size()) ? static_cast<size_t>(run) : by.size() - 1]; }
// The chance that all the molecules that show such a run from before it to behind it, and agree on its length, miscount it. Without any it rests on one.
inline double allMiscount(double once, size_t molecules) { return std::pow(once, static_cast<double>(std::max<size_t>(1, molecules))); }

}  // namespace secondlayer
}  // namespace ts
