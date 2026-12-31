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

#include "gap_note.h"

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
    bool count = false;              // the letter itself is sure, but not how many of its kind stand in a row: written as an uncertain letter
};

struct Join {
    int a = -1, b = -1;              // out of end a, into end b
    int gap = 0;                     // letters between the untrimmed ends; negative: they overlap
    int trimA = 0, trimB = 0;        // letters given up at each end; `text` stands in their place
    std::string text;                // A C G T, and N for a letter that is not proven
    bool exact = false;              // the distance is proven: a join. Else a link
    double spread = 0;               // link: standard deviation of gap
    GapNote was;                     // link that takes the place of a gap of the scaffold: what is known of it (length 0: it takes no place)
    double p = 0;                    // probability that all of it is right: the neighbour, and for a join the distance
    double pGap = 1;                 // of a solver, for a join: probability of just this distance
    double sure = 0;                 // of a join of the vote: the least sure thing that it rests on
    std::string reason;              // who says so and why; of a record that is not written: why not
    std::vector<Passed> through;     // in the order of the way; their letters are in the text
    std::vector<Lone> lone;          // by their places
    bool grows = false;              // no neighbour: the end grows by the text, and `b` is a stub that holds its last letter (second_layer_apply.cpp)

    int written() const { return exact ? static_cast<int>(text.size()) : std::max(kShortestRun, gap); }   // letters that come to stand between
};

// The same record read the other way: out of b, into a.
Join turned(const Join& j);

// Letters behind an end that stays open: those that the mates show (second_layer_grow.h, TESSERACT_LAYER_GROW), and a short piece of the graph with
// the letters before it, when a proven join leads into it and none out of it (TESSERACT_LAYER_END_PIECES).
struct Growth {
    int end = -1;
    std::string text;                // outwards
    std::vector<Lone> lone;          // letters that a single molecule shows
    double wrong = 0;                // the least sure letter
    int trim = 0;                    // letters given up at the end; `text` stands in their place
    int known = 0;                   // so many letters of the text lead to the outer end of a piece: an open one among them does not end the text
    int last = -1;                   // the outer end of that piece, where nothing is known of what follows
};

// What the vote decided. The applier writes `joins` into the contigs, `joins` and `links` into the scaffolds, and prints `log`.
struct Decided {
    std::vector<Join> joins;         // all exact, ordered by their smaller end
    std::vector<Join> links;         // none exact, at ends that no join has; they yield to nothing but `joins`
    std::vector<std::string> log;    // what was learned, one line for every place that a solver named, the sum
    std::string idle;                // why nothing was asked; empty = asked
    std::string quiet;               // asked, and no place was sure enough: why
    size_t through = 0, stopped = 0; // ways from contig to contig through short pieces; contig ends whose way stops in one
    std::vector<Growth> grown;       // at ends that have no join; in front of a link they make its gap shorter
    std::vector<Join> leaning;       // exact, and not named: the distance is sure, the neighbour only more likely right than wrong. They can confirm what
                                     // another solver names, nothing else (TESSERACT_LAYER_CONFIRM)
    std::vector<Join> torn;          // of the trial: seen, likelier than chance at the price of a wrong join, and left open only because an end has a
                                     // second neighbour or the order behind it is not clear; without letters (TESSERACT_LAYER_OUTVOTED)
};

// What a wrong join costs, in open ends: a join is made when it is wrong less than once in so many times and one (TESSERACT_LAYER_BAR, 100 by default).
// It decides about neighbours and distances only. What is learned, and every letter, keeps the agreed price of a hundred.
double bar();
inline double barRisk() { return 1 / (1 + bar()); }
void readBar();                      // from the environment; before the solvers begin
// The highest price at which a join of the vote is made, in whole open ends.
long price(const Join& j);
// Begins the reason of an open end that takes a short piece of the graph along.
constexpr const char* kEndPiece = "a short piece of the graph behind an open end";
// Begins the reason of a join that the last question to the known links makes (last_links.h): by the solvers, or by the letters that both tips share.
constexpr const char* kLastLinks = "known neighbours asked once more";
constexpr const char* kLastTips = "the tips of known neighbours lie on each other";
// The rule that alone makes this record, as the log and p2_edits.tsv name it: ":rule=outvoted" (TESSERACT_LAYER_OUTVOTED), ":rule=end_piece" (letters
// behind an open end, TESSERACT_LAYER_END_PIECES), ":rule=last_links", ":rule=last_overlap" (TESSERACT_LAST_LINKS). Else empty.
const char* madeBy(const Join& j);

}  // namespace secondlayer
}  // namespace ts
