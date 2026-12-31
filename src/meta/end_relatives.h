// Do the molecules that show a join come from its two contigs, or from a relative of one of them that the sample holds and the assembly
// does not?
//
// The solver for contig ends weighs the ways that the graph offers. Where two genomes begin a stretch with the same letters and only one of
// them is in the graph, a molecule of the other fits this way to its last letter and speaks for a neighbour that it has never seen. A few
// such molecules are enough for 0.999. The letters that they show beside the shared stretch tell them apart, and so does the other end: when
// its own molecules, which must come past here too, do not show the join.
//
// Three sources are weighed for every candidate of the sample at once: the two contigs as they stand; a relative alone, which leaves the
// text on one side of the seam; both together (the join holds, in a part of the sample). How often each occurs, how far relatives are away,
// and how often a join that 0, 1, 2 ... molecules of its weaker side show is one of a relative: learned from all of them.
#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace ts {
namespace endrelatives {

struct Letter { int x; uint8_t quality; uint8_t base; };      // a letter that is not the one of the text; x: outward from end a, its last base is -1
struct Read { int lo, hi; std::vector<Letter> other; std::vector<int> open; };   // it covers [lo, hi); open: places without a letter to compare
struct Witness { uint32_t molecule = 0; std::vector<Read> reads; };
struct Candidate {
    int gap = 0;                                              // bases between the two ends (negative: they overlap)
    bool heardA = false, heardB = false;                      // the end has molecules of its own, whatever they say
    std::vector<Witness> a, b;                                // those that fit the join, seen from a and from b; both in the coordinates of a
};
constexpr int kDistances = 5;
constexpr int kMost = 6;                                      // so many molecules of the weaker side and more are one class
struct Learned {
    std::array<double, kMost + 2> relative{};                 // by the molecules of the weaker side; the last: an end without any molecule
    std::array<double, kDistances> distance{};
    double mixed = 0;
    int candidates = 0;
};
// the letters of b's molecules turned into the coordinates of a
Witness turned(const Witness& w, int gap);
// for every candidate the chance that a relative alone is behind it, and that the text beside the seam is wrong for it in more than 2 of 200
// letters. The same in every order of the candidates.
std::vector<double> judge(const std::vector<Candidate>& all, Learned* learned = nullptr, int threads = 1);

}  // namespace endrelatives
}  // namespace ts
