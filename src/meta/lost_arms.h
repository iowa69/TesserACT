// TESSERACT_STRAIN_PHASE with TESSERACT_LOST_ARMS, before the chains are read: letters of a genome that the long words of the graph have lost.
//
// Two genomes that share a piece are told apart where their letters differ. The graph shows such a place as two arms only
// while every word of k letters of both arms is held by a read. In a thin genome one missing word breaks its arm, the
// rest is cut off as a dead end, and the letters of the deeper genome stand there as if both held them. The
// piece then looks shared from end to end and is copied to both genomes, with letters that one of them does not have.
//
// The reads themselves still show the place: a read that holds the unitig's own letters on either side, a whole anchoring word each,
// and something else in between; or an anchoring word on one side and beyond it, letter for letter, all but some. When such reads are more than the library's errors explain, the arm is put back into the graph.
// Which genome it belongs to is not decided here; that is what the chain is asked (strain_phase.h).
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "graph.h"
#include "seqio.h"

namespace ts {
namespace lostarms {

// A place of a unitig where reads show other letters: [from, to) of the unitig reads `letters` instead (either may be empty).
struct Place {
    uint32_t unitig = 0, from = 0, to = 0;
    std::string letters;
    uint32_t other[2] = {0, 0}, own[2] = {0, 0};   // templates that show the other letters, and the unitig's own, by the strand of the read
    double sure = 0;                        // that the other letters are real
    uint32_t both = 0, first = 0, second = 0;   // with the next proven place of the unitig: templates with the other letters at both, at this one and not the next, at the next and not this one
};
// What a letter of a unitig can be: right for every genome there (reads differ by single errors only), a spot that the machine misreads on one strand
// (any share of the reads of that strand), or a letter where a genome is hidden (any share of all reads). `error` is measured in the library
// before its reads are corrected; how many letters are of the other two kinds is learned from the sample.
struct Rates { double error = 0.01, strand = 1e-5, real = 1e-4, together = 0.5, alone = 1e-3, between = 1e-4, held = 0.5, letters = 0; };
// `between`: letters in which two genomes differ, in the pieces of the graph that hold two. `real` is that of all letters, most of which one genome alone may have.
// `held`: the share of all letters that stand in such pieces; `letters`: how many letters the graph has.
// `together`: neighbouring places whose other letters are one genome's; `alone`: a read of such a genome that shows the other letters at one of the two only
// `letters`: for stretches where no read shows anything else, the templates at a letter and the number of letters.
Rates learn(const std::vector<Place>& places, const std::vector<std::pair<double, double>>& letters, double error);
double chanceReal(const uint32_t other[2], const uint32_t own[2], const Rates& r);
double chanceTogether(const Place& p, const Rates& r);     // of p and the place after it

struct Voice { uint32_t place = 0, who = 0; bool other = false, turned = false; };   // a template (its number) at a place, by the strand of its read

// Every place where a read shows other letters, sorted, with its counts and its chance; `both`, `first` and `second` between those proven at `bar`.
// `voices` (may be null): what every template says where, in a piece that holds two genomes, the other letters cannot be left aside at `bar`.
std::vector<Place> find(const UnitigGraph& g, const SequenceStore& reads, int threads, double error, double bar, Rates& rates, std::vector<Voice>* voices = nullptr);

// Letters that may be others in one of the genomes there, and no arm says so (strain_letters.h). Either may be empty: letters lost or won.
constexpr size_t kAround = 30;                               // letters of a text on either side
struct Doubt {
    std::string own, other;
    double sure = 0;                                         // that some genome has the other one
    std::vector<std::pair<std::string, size_t>> texts;       // as the graph writes what is around them, and where they begin in it: the unitig itself, and arms put back near by
    std::vector<Voice> said;
};

struct Stats {
    size_t seen = 0, real = 0, known = 0, put = 0, close = 0, edge = 0;   // `known`: the graph holds the letters elsewhere; `close`: neighbours whose letters no read ties; `edge`: too near the end of a unitig
    Rates rates;
    std::vector<std::string> arms;          // the arms put back, as they are written in the graph
    std::vector<Doubt> doubts;
};
// Finds the lost arms and puts back those proven at `bar`: the unitig is cut before and after each, its own letters become the other arm.
// `error`: wrong letters per letter in the library's reads as sequenced, 0 when nobody has measured it.
Stats putBack(UnitigGraph& g, const SequenceStore& reads, int threads, double error, double bar, bool trace);
// Takes away the arms that nothing was decided about, so that the graph is as it was there. Returns their number.
size_t takeAway(UnitigGraph& g, const std::vector<std::string>& arms);

// Two arms of the graph that differ in one letter, and the pieces they run along. A spot that the machine misreads on one strand makes such an arm too,
// and the depths of two of them fit one another as those of a genome would. One genome misread at some spots, or two genomes?
struct Arms { std::string left, right; char letter[2] = {0, 0}; uint32_t said[2][2] = {{0, 0}, {0, 0}}; };   // up to kAround letters on either side; templates, by arm and strand
struct Stretch {
    std::vector<Arms> arms;
    double letters = 0;                                      // of the pieces, where nothing else differs
    double second = 1;                                       // the chance that a second genome is there
};
// Counts the templates that hold a word of kAround + 1 letters over the letter; one that shows both letters is not counted.
void listen(std::vector<Stretch>& all, const SequenceStore& reads, int threads);
// Weighs every stretch: the strands of the thinner arm at each of its places, and how far apart they are against how often two genomes differ and how
// often one is misread. The misread spots found here count in `r.strand` afterwards.
void weigh(std::vector<Stretch>& all, Rates& r);

}  // namespace lostarms
}  // namespace ts
