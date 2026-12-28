// The second layer, solver "trial": looks at the ends that are still open, and joins those whose neighbour this very sample proves. What is
// not proven is written N.
//
// WHAT IS SEEN AT AN OPEN PLACE. Pairs with a mate on either side, and the letters of the reads that hang over the two ends, laid on top
// of each other. Both are weighed as likelihoods, with the errors, lengths and false pairs of this library.
//
// WHAT IT IS WORTH is not assumed but taught by the sample itself. The contigs are cut open at some thousand known places, into pieces as
// long as the real ones, with gaps as wide as the real ones; molecules that cross are hidden, and the others thinned as they are at real
// open ends. In this TRIAL the same program joins the pieces, and every answer can be checked. It is asked twice:
//   - with all links but those between pieces that are neighbours. Whatever is joined now is wrong: this is the false evidence of this very
//     sample (false pairs, copies that differ in a few letters, chance words), and so often it comes. As long as a true neighbour is seen it
//     stays hidden, for then an end has two; where none is seen it would make a wrong join, and nothing at the place itself would tell.
//   - with all links. This shows what right joins look like, and the other way to go wrong: a piece that is skipped or in the wrong order.
// The sets teach the odds (Teacher): how much more often evidence that looks like this is false than right.
// KNOWN PLACES ARE EASIER THAN OPEN ONES: that is the danger of it. Open ends lie beside copies, and more of them have no neighbour that can
// be seen. Both can be counted at the open ends themselves: for ends that look like this one (copies, dirt, depth, length), how many have no
// neighbour in sight for each one that has, against the same count in the trial. By this factor false evidence weighs more here.
// A join is made when it is wrong with less than 1 : kLossRatio.
//
// Nothing here depends on the number of threads. No graph, no organism, no depth limit.
#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "end_state.h"
#include "one_place.h"
#include "second_layer_join.h"

namespace ts {
namespace secondlayer {
namespace trial {

// ---- what the library says about itself ----------------------------------------------------------------------------------------------
struct Law {
    std::array<double, 64> error{};      // of a letter, by its quality
    std::array<float, 64> good{}, bad{}; // log10: an agreeing, another letter against a random one
    std::vector<double> length;          // share of the pairs of each length
    std::vector<float> logLength;
    int reach = 0;                       // 995 of 1000 pairs are not longer
    int readLength = 0;                  // usual
    double perBase = 0;                  // pairs that begin at a base
    double falsePair = 0;                // false links per pair of places
    double depth = 0;                    // usual depth of a contig window
    double dirt = 0;                     // weight of the wrong letters that 99 of 100 reads in their right place do not exceed
    long strays = 0;
    bool usable = false;
};

// ---- what is seen at the ends ----------------------------------------------------------------------------------------------------------
// Ends as in end_state.h: 2 * contig = left, 2 * contig + 1 = right.
struct Link {                            // a molecule with one mate looking out of end a, the other out of end b
    int a = -1, b = -1;
    int u = 0, v = 0;                    // letters from the first base of each mate to the end it looks out of
    float p = 1;                         // no other known place fits
    float dirt = 0, twin = 0;            // the worse mate: weight of its wrong letters; weight of its second best place, 1 = as good
    uint32_t id = 0;
};
struct Beyond {                          // the letters of the reads that hang over an end, read outwards
    std::vector<std::array<float, 4>> p; // by position: probability of each letter
    std::vector<std::vector<uint8_t>> reads;   // each of them as in State::reads: quality << 2 | letter, 0 = unknown
    std::vector<std::vector<uint8_t>> mates;   // the same of reads that stand on no contig: laid here by their letters and their mate (TESSERACT_LAYER_GAP_MATES)
};
struct Region {                          // the last `reach` bases before an end
    float twin = 0, dirt = 0, depth = 1; // share of reads that fit elsewhere too; that do not quite belong here; depth, 1 = usual
    int reads = 0;
};
struct World {
    std::vector<std::string> seq;
    std::vector<char> closed;
    std::vector<Link> links;
    std::vector<std::vector<int>> at;    // by end: its links
    std::vector<Beyond> beyond;
    std::vector<std::vector<std::array<float, 4>>> tip;   // by end, inwards from it: log10 weight of each letter in the reads, on the strand that leads outwards
    std::vector<Region> region;
    std::vector<std::vector<float>> out; // by end: mates that look out of it, per 100 bases of distance
    int ends() const { return 2 * static_cast<int>(seq.size()); }
    int length(int e) const { return static_cast<int>(seq[e >> 1].size()); }
};

// A place that is known because the first layer wrote its sequence: the cuts of the trial.
struct Piece { int contig = 0, from = 0, to = 0; };   // of a contig of the first layer
struct Trial {
    std::vector<std::string> seq;
    std::vector<Piece> pieces;
    size_t cuts = 0;
};

// ---- a join -------------------------------------------------------------------------------------------------------------------------------
constexpr int kSigns = 10;
// What a join looks like; every sign is the larger, the worse. dirt, twin: of its best link; region_*, depth: the worse end; short: -log10
// of the shorter contig; misfit: the lengths of its pairs are unlike those of the library; indirect: no link joins these two contigs
// themselves, only ones further back; weak: -score; letters_only: no pair at all.
using Signs = std::array<double, kSigns>;
const char* signName(int i);

struct Pairing {
    int x = -1, y = -1;                  // ends of contigs: out of x, into y
    int gap = 0;                         // bases between them (negative: they overlap)
    double spread = 0;                   // standard deviation of the gap; 0: the letters fix it
    double sure = 0;                     // probability of just this gap
    int links = 0, against = 0;          // molecules for it; links that it leaves unexplained
    double letters = 0;                  // log10 odds of the hanging letters laid on top of each other
    double score = 0;                    // log10 odds against chance
    Signs signs{};
    double wrong = 1;                    // probability, as taught
    std::string text;                    // what is written between the ends, N = not proven; when gap < 0: empty
    int cut = 0, trim = 0;               // letters taken off y because the ends overlap; off x, when these differ and are written anew
    int least = 0;                       // the gap is surely not smaller
    std::string open;                    // why it is not made; empty = made
    bool torn = false;                   // only because an end has a second neighbour or the order behind it is not clear
};

// How much more often signs like these are found in the second set than in the first, learned from examples of both: a logistic curve on
// how rarely the first set shows a sign as strong (so no scale is assumed), drawn towards "says nothing" with the weight of one example
// per sign.
struct Teacher {
    std::vector<std::vector<double>> ranks;   // by sign: the values seen in the first set, sorted
    std::vector<double> weight;               // of each sign
    double base = 0;
    // `bothWays`: a weak sign may speak for the second set too; else signs speak for it only when they are strong.
    void learn(const std::vector<Signs>& a, const std::vector<Signs>& b, bool bothWays);
    double odds(const Signs& s) const;        // log odds second : first
};

struct Lesson {                          // what the trial taught, for the log
    size_t rounds = 0, pieces = 0, cuts = 0, hidden = 0, thinned = 0;
    size_t ends = 0, openEnds = 0, empty = 0, seen = 0;   // cut ends that were asked; ends that are open, those at which nothing is seen, joins that could be made
    size_t right = 0, wrong = 0;         // joins of the trial
    size_t falseOnes = 0, astray = 0;    // joins made where the true neighbour was hidden; the wrong ones that are not among these
    double expected = 0;                 // false ones to expect among these joins
    size_t widths = 0, widthsWrong = 0, letters = 0, lettersWrong = 0;   // of the trial's right joins: widths called sure, letters written
    double foreign = 0;                  // of the reads that hang over a joined end: say something else there than the other ones
    int medianGap = 0;                   // of the gaps, as learned from the joins that can be made
    std::vector<double> weight, order, place;   // of each sign: for false evidence; for a wrong order; for an open end at which nothing is seen
    std::string idle;                    // why nothing was learned
};

struct Answer {
    std::vector<Pairing> joins;             // made ones and those that were weighed and left open
    Law law;
    Lesson lesson;
    std::string idle;                    // why nothing was asked
};

// `open` starts the reading of all pairs from the beginning, as in end_state.h.
Decided solve(const std::vector<std::string>& contigs, const std::vector<char>& closed, const std::function<oneplace::PairSource()>& open, int threads, const endstate::Learning& way = endstate::Learning());
Answer ask(const std::vector<std::string>& contigs, const std::vector<char>& closed, const std::function<oneplace::PairSource()>& open, int threads, const endstate::Learning& way = endstate::Learning());

// The parts, for the tests.
Law learnLaw(const endstate::State& s);
World look(const endstate::State& s, const Law& law, const std::function<bool(const endstate::Fragment&)>& hidden = {});
Trial cutOpen(const std::vector<std::string>& contigs, const std::vector<char>& closed, const Law& law, const std::vector<double>& gaps, size_t cuts, uint64_t seed);

}  // namespace trial
}  // namespace secondlayer
}  // namespace ts
