// The second layer's record: what a solver returns, what the vote (second_layer.h) decides on, and what the applier writes. Nothing else
// goes from one to the other.
//
//   ENDS      as in end_state.h: 2 * contig = its left end, 2 * contig + 1 = its right end. `contig` counts the contigs as they were given
//             to the solvers (oneplace::Written::texts; the standalone program: the records of contigs.fasta in their order).
//   JOIN      walk out of end a, write `text`, walk into end b:
//               ... contig a without its last trimA letters | text | contig b without its first trimB letters ...
//             text.size() == gap + trimA + trimB, always. gap = letters between the two UNTRIMMED ends; negative: they overlap by so many.
//             Two ends that share 40 letters: gap = -40, trimB = 40, no text. b = a left end: that contig is read as stored; b = a right
//             end: it is turned. The text is on the strand of the walk.
//   LINK      exact == false: they are neighbours, but `gap` is an estimate with the standard deviation `spread`. No text, nothing is given
//             up. For scaffolds only, as a run of written() N.
//
// Every end stands in at most one record of an answer, and following the records never leads round in a ring.
#pragma once

#include <algorithm>
#include <string>
#include <vector>

namespace ts {
namespace secondlayer {

constexpr int kShortestRun = 10;     // a run of N that every program takes for a gap: an estimated distance is never written shorter

// A short piece of the graph that a way leads through, on its way from contig to contig.
struct Passed {
    int end = -1;                    // the way enters it here
    int gap = 0;                     // letters between the untrimmed end of the contig where the way begins, and its first letter
    int size = 0;                    // its letters
};

// A letter of the text that a single molecule bears out, and nothing contradicts: it is written, and listed in base_certainty.tsv.
struct Lone {
    int at = 0;                      // place in the text
    double wrong = 0;                // probability that it is wrong
};

struct Join {
    int a = -1, b = -1;              // out of end a, into end b
    int gap = 0;                     // letters between the untrimmed ends; negative: they overlap
    int trimA = 0, trimB = 0;        // letters given up at each end; `text` stands in their place
    std::string text;                // A C G T, and N for a letter that is not proven
    bool exact = false;              // the distance is proven: a join. Else a link
    double spread = 0;               // link: standard deviation of gap
    double p = 0;                    // probability that all of it is right: the neighbour, and for a join the distance
    std::string reason;              // who says so and why; of a record that is not written: why not
    std::vector<Passed> through;     // in the order of the way; their letters are in the text
    std::vector<Lone> lone;          // by their places

    int written() const { return exact ? static_cast<int>(text.size()) : std::max(kShortestRun, gap); }   // letters that come to stand between
};

// The same record read the other way: out of b, into a.
Join turned(const Join& j);

// What the vote decided. The applier writes `joins` into the contigs, `joins` and `links` into the scaffolds, and prints `log`.
struct Decided {
    std::vector<Join> joins;         // all exact, ordered by their smaller end
    std::vector<Join> links;         // none exact, at ends that no join has; they yield to nothing but `joins`
    std::vector<std::string> log;    // what was learned, one line for every place that a solver named, the sum
    std::string idle;                // why nothing was asked; empty = asked
    std::string quiet;               // asked, and no place was sure enough: why
    size_t through = 0, stopped = 0; // ways from contig to contig through short pieces; contig ends whose way stops in one
};

}  // namespace secondlayer
}  // namespace ts
