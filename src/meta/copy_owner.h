// TESSERACT_COPY_OWNER: does the genome of an arm have the text of the copy that the wiring gave it?
//
// A piece that two genomes share is written twice, once for each (core_wiring.h). Pairs and depths say which arms belong together. That the
// thin genome has the letters of the piece, they do not say: where the graph has lost its words, only the deep one's are left, and the copy of
// the thin genome is a piece of the other. So after the last round every copy is asked, with the molecules that are its owner's:
//
//   tied      a molecule with words that stand nowhere in the graph but in the unitig of this copy, and in none that holds another copy of the
//             piece. Its reads are laid on the copy, and at each letter they agree or show something else: another letter, or an end of the likeness.
//   chained   where the owner is proven to have something else, the molecules that show it are its own, too, and are asked further on.
//
// At a letter: P(what they show | the owner has something else) / P(... | it has the letter of the copy). The second allows for misread letters, and for one
// strand misreading a letter in any share. How often two genomes differ is not one number: how the rates are spread is learned from
// all copies, how high this one is from its own letters. Three answers, for a stretch, not for the whole copy:
//   own       the owner has these letters: the chance of a difference, seen or not, stays under the bar
//   differs   from the first to the last place that is proven at the bar by two molecules or more
//   unknown   all else. Nothing follows from it.
// And two genomes may run through one arm, one of them with the text of the copy. The owner is then the one that gives most of the arm's molecules. What the
// tied ones show at the proven places says which that is, and how many of the untied ones show the same as they do: as many as the arm is
// deep, or few of them. How often an arm holds two genomes is learned, for the deepest of the arms of a piece and for the others, together with how often a
// read shows the letter of the other genome (corrected to it, or tied by a misread letter).
//
// 1: the answers go to the log. 2: a copy ends where its owner differs. The other copy keeps the text.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "dropout_single.h"
#include "graph.h"
#include "lost_arms.h"
#include "seqio.h"
#include "strain_letters.h"

namespace ts {
namespace copyowner {

// ---- one letter, one copy ----------------------------------------------------------------------
constexpr int kOthers = 5;                                   // three letters, the text ends to the right, the text ends to the left
struct Votes { double all[2] = {0, 0}, other[kOthers][2] = {}; };          // molecules at a letter by the strand of the read; those with something else, by what it is
struct Learned {
    double misread = 1e-3, leaves = 1e-4, strand = 1e-5;     // of a letter: another one is read; the likeness ends; one strand misreads it in any share
    double hidden = 1e-2;                                    // a molecule of an owner with another letter shows that of the copy
    double two[2] = {0.1, 0.1};                              // two genomes run through the arm, one of them with the text of the copy; [1]: of the deepest arm of a piece
    std::vector<double> rate, share;                         // differences per letter, and how the owners are spread over them
};
struct Letter { double odds = 1; int what = -1; double molecules = 0; bool most = true; };    // `what`: the likeliest other thing, seen in so many molecules; `most`: by more of them than show the copy's
Letter letter(const Votes& v, const Learned& l, double hidden, double two);
// The chances of the rates for an owner, from the odds of its letters: (logarithm of the odds, letters).
using Kinds = std::vector<std::pair<double, double>>;
std::vector<double> rates(const Kinds& letters, const Learned& l);
double real(double odds, const std::vector<double>& rates, const Learned& l);          // the chance that the owner has something else at a letter
void learnRates(const std::vector<Kinds>& owners, Learned& l);
// What molecules show at the proven places of a copy: those tied to the arm the copy's text or not; and of the `room` others that the depth of the arm leaves
// at a place, `loose` show the same as they.
struct Shown { double same = 0, other = 0, loose = 0, room = 0; bool deepest = false; };
struct Whose { double two = 0, less = 0; };                  // the chance of two genomes; and that the one which differs gives less than half of the arm
Whose whose(const Shown& s, const Learned& l, double hidden, double spread);
void learnShown(const std::vector<Shown>& shown, const lostarms::Rates& before, double spread, Learned& l);

// ---- on the graph ------------------------------------------------------------------------------
struct Shared { std::string text; int round = 0; const char* by = ""; double sure = 0; };      // a piece that the wiring wrote more than once
struct Copy { uint32_t unitig = 0; size_t from = 0, to = 0; uint32_t of = 0; bool reverse = false; };
struct Copies { std::vector<Copy> copies; std::vector<std::vector<uint32_t>> held; };     // `held`: for each piece, the unitigs that hold it, once for each time
// Where the pieces stand that are there twice or more; a copy inside a larger one is part of that.
Copies locate(const UnitigGraph& g, const std::vector<Shared>& shared, int threads);
void moved(Copies& c, const std::vector<strainletters::Change>& changes);

enum class Answer { Own, Differs, Unknown };
struct Row {
    Answer answer = Answer::Unknown;
    size_t own = 0, differs = 0, unknown = 0;                // letters
    size_t first = 0, last = 0, places = 0;                  // of the copy: the first and the last proven difference, and how many
    size_t alone = 0;                                        // proven places that are one letter with the owner's text on both sides: that letter could be written instead
    size_t tied = 0, chained = 0, agree = 0, differ = 0, odd = 0, both = 0, due = 0, away = 0;    // molecules
    size_t covered = 0;                                      // letters with a molecule of the owner
    double depth = 0, others = 0;                            // reads at a letter, of this unitig and of those with the other copies
    Shown shown;
    double chance = 0, most = 1, whole = 0;                  // that the best place is different; that the genome which differs gives most of the arm; that the owner has every letter
    char shows = '-';                                        // at the first place
};
struct Stats {
    size_t copies = 0, answers[3] = {0, 0, 0}, shared = 0;   // `shared`: places are proven, but they may be those of a second, rarer genome in the arm: counted as unknown
    size_t letters[3] = {0, 0, 0}, ended = 0, removed = 0, small = 0;
    double middle = 0;                                       // rate of differences, the middle of the owners
    Learned learned;
};
// `reach`: nearly no fragment is longer, `mean`: the middle one; `spread`: squared relative spread of a depth between places. `act`: the copies end
// where their owners differ, and what `open` holds of the letters that go, goes, too. The graph is then to be compacted.
// `trace` logs the text of every copy as it was judged: the steps behind this one still change letters.
Stats ask(UnitigGraph& g, const SequenceStore& reads, int threads, const std::vector<Shared>& shared, const Copies& where, const lostarms::Rates& r,
          size_t reach, double mean, double spread, double bar, bool act, std::vector<dsingle::Junction>* open = nullptr, std::vector<Row>* rows = nullptr, bool trace = false);

}  // namespace copyowner
}  // namespace ts
