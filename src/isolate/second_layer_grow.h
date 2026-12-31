// Letters behind an open contig end that a molecule shows whose other mate stands in the contig, and nowhere else.
// The two mates belong together, and the library knows how far apart they lie. What the second mate says behind the end is what the genome
// says there, unless the read broke off on its way and goes on with letters from elsewhere. How often reads do that is learned from the sample,
// by letter of the read, over all reads. Works on the state alone, so that others can ask it too.
#pragma once

#include <string>
#include <vector>

#include "end_state.h"
#include "second_layer_join.h"

namespace ts {
namespace secondlayer {

struct Breaks {
    double five = 0, three = 0;          // per letter: a read goes on with letters from elsewhere, towards its first and towards its last letter
    double folded = 0;                   // per read: it turns back and goes on with the other strand of what it has just read
    double rimFive = 0, rimThree = 0;    // of the letters at the very rim, which may differ in a read that counts as whole: so many are wrong
};
Breaks learnBreaks(const endstate::State& s);

struct Grown {
    std::string text;                    // read outwards, as State::leave, from the first letter behind the end on, up to the last one that is sure to 1 in 100
    std::vector<float> wrong;            // of each letter: the chance that it is wrong
    std::vector<uint16_t> molecules;     // that show it
    std::vector<Lone> counted;           // one letter of each row of the same letter whose length is less sure than its letters: the chance, and whether it stays open
};
std::vector<Grown> grow(const endstate::State& s, int threads);   // by end; closed contigs have none

}  // namespace secondlayer
}  // namespace ts
