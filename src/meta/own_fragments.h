// Do the molecules of an arm go on with the text that stands behind it? Asked of their own fragments (TESSERACT_ARM_DENIED, arm_denied.h).
//
// An arm of the graph ends where it shares k - 1 letters with others. Its last own letter before them is one that no other arm there has, so the fragments that hold
// this letter are its own. Both reads of them are laid on the text behind the arm, through the shared piece and beyond. A place where all of
// them that reach it show another letter is denied: no molecule of the arm goes on there with the text. Where one of them agrees, some do.
//
// The k - 1 letters themselves are not asked: with the own letter before them they are a word of the graph, which the reads have shown.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace ts {
namespace ownfrag {

constexpr int kWord = 31;               // the word that finds a read's place, as everywhere
constexpr size_t kReached = 16;         // classes of how many own fragments reach a letter: 1, 2 to 3, 4 to 7 and so on

// One arm with the text behind it, read away from the arm.
struct View {
    std::string text;
    uint32_t own = 0;                   // text[own - 1] is the arm's last own letter; what stands from there on is asked
};
// The place that most own fragments deny, all that reach it; of several the one whose other letter the most fragments of all show, then the nearest.
struct Answer {
    uint32_t fragments = 0;             // that hold the arm's last own letter
    uint32_t denied = 0;                // of them, at that place: 0 where no place is denied
    uint32_t other = 0;                 // fragments of the whole sample with the word around the other letter
    uint32_t at = 0;                    // the place, from text[own]
    char letter = 'N';                  // the other letter
    std::array<uint16_t, kReached> reached{};      // letters asked, by how many own fragments reach them: where one alone does, one misread letter denies
};
struct Stats { size_t fragments = 0, places = 0; double seconds = 0; };      // own fragments; places that were asked a second time

// Calls take(first, second, worker) for every fragment (single reads: the second is empty), on up to `threads` workers. Called twice, with the same ones.
using Take = std::function<void(const std::string&, const std::string&, int)>;
using Fragments = std::function<void(const Take&)>;

// Bytes that ask() takes for so many views, with so many letters behind the arms and so many own fragments in all.
double bytes(double views, double letters, double fragments);
// `skip`: letters behind the arm that are not asked. The answers do not depend on the number of threads nor on the order of the fragments.
std::vector<Answer> ask(const std::vector<View>& views, size_t skip, const Fragments& fragments, int threads, Stats* stats = nullptr);

}  // namespace ownfrag
}  // namespace ts
