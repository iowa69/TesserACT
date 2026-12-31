// Thin places (TESSERACT_THIN_PLACES): the flow for thin libraries (TESSERACT_DEPTH_FLOW) keeps words that one read shows. What is
// then written rests on single molecules, and a single molecule can be two pieces glued together (a chimera) or a read that has
// turned into noise. The finished records are therefore read against the library once more, before they are named:
//
//   joins   For every place of a record: do the read pairs around it say that both sides belong together? A read that points at the
//           place has its mate on the other side if they do, and somewhere else if they do not. Three explanations are weighed:
//             right      the sequence goes on as written; a mate elsewhere is a stray (rate of this library, counted where the
//                        record goes on further than any fragment reaches) or stands on the next record, when the place is near an end;
//             glued      the molecule that crosses is a chimera: every other molecule that also stands on both sides needs a chimera of its own;
//             shared     the first D bases behind the place stand in the genome more than once, and another copy lent them: molecules
//                        that reach no further than D say nothing. How often D bases of this assembly stand twice is counted in it.
//                        The same bases can stand twice behind a place that is right; only what reaches beyond them tells the two apart.
//           How often a place is wrong before the pairs are asked is learned from all places together (certainty::learnShare).
//           The place is cut when it is wrong with a probability over 1 / (1 + kWrongCost): a wrong join costs a hundred open ends;
//           and only when its own pairs say so by kWrongCost : 1, for the learned share is a guess where a sample has few such places.
//   copies  A record that ends in bases which one molecule alone shows, and which stand inside another record: the molecule was
//           glued together there, and what it says is written already. These bases go. Overlaps of two ends stay: they can still join.
//   tails   From each end inward, bases that are uncertain by the same rule (certainty::run, `wrong`) go as long as they outnumber the
//           certain ones: what is left of noise is not a sequence.
//   fills   A cut that lies in a gap which was filled: the letters of the filling rest on the molecule that the cut contradicts, and neither
//           side has them from the graph. They go on both sides, up to the first that a segment holds or another molecule shows. Only
//           where the caller hands over the segments (`graph`): in metagenomes (TESSERACT_CUT_FILLS).
//   alone   A record that one molecule made from end to end (`alone`) is not written: a foreign read or an adapter looks the same.
// Nothing here is a depth limit: in a library without thin places no pair speaks against a place that many molecules cross.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "base_certainty.h"

namespace ts {
namespace thinplaces {

struct Place {                    // a cut, or (audit) a place that would be cut
    size_t record = 0, at = 0;    // the first base behind the cut
    double wrong = 0;             // posterior
    double logOdds = 0;           // ln P(pairs | wrong) - ln P(pairs | right)
    size_t shared = 0;            // D of the best explanation, 0 = glued
    int across = 0;               // molecules on both sides
    int away = 0;                 // reads that point at the place and whose mate is elsewhere
};

struct Stats {
    int mode = 0;
    size_t reads = 0, placed = 0, chimeric = 0;      // chimeric: reads whose two parts have two places
    size_t pairsInside = 0, stray = 0;               // pairs of reads with room for the whole fragment, and those with a mate elsewhere
    int insertLow = 0, insertHigh = 0;
    double strayRate = 0, chimeraRate = 0, share = 0;   // share: of wrong places among all, learned
    size_t windows = 0, cuts = 0;
    size_t copyEnds = 0, copyBases = 0, tailEnds = 0, tailBases = 0;
    size_t aloneRecords = 0, aloneBases = 0;
    size_t fillEnds = 0, fillBases = 0;
    double seconds = 0;
    std::string idle;
};

struct Span { size_t from = 0, to = 0; };

int mode();                       // TESSERACT_THIN_PLACES: 0 off, 1 act, 2 log only

// What is left of every record, in order: one span for a record that stays, several for one that is cut, spans shorter than
// `minLength` left out (the longest one stays in any case). Tails that border on a gap (N) inside a record are reported in `blank`:
// they are to be written as N, so that no coordinate moves.
struct Result { std::vector<std::vector<Span>> keep; std::vector<std::vector<Span>> blank; std::vector<Place> places; std::vector<uint8_t> alone;
                size_t aloneCount() const { size_t n = 0; for (const uint8_t a : alone) n += a; return n; } };
Result run(const std::vector<std::string>& records, const std::vector<certainty::Library>& libraries, int threads, size_t minLength, Stats& stats,
           certainty::Judgement* judged = nullptr,        // of these records, with its `wrong`, if the caller has it; it is used up
           const std::vector<const std::string*>* graph = nullptr);   // the segments, in capital letters; nullptr: `fills` is left out
// `x` without the gaps and the blanked letters at its two ends: no record begins or ends with N.
Span outermost(const std::string& record, Span x, const std::vector<Span>& blank);
void log(const Stats& s, const Result& r);

// The later joining steps see two ends that fit, and the same one or two reads across. They may join a cut end to any other, but
// what the pairs contradict is not written again: remember() keeps the bases on both sides of every cut, contradicted() finds them in the
// text that a join would write (either strand; N fits every base). Nothing remembered: always false.
void remember(const std::vector<std::string>& records, const Result& r);
bool contradicted(const std::string& joined);
bool remembers();
void forget();

// ---- the parts, for the tests ----
// Distribution of fragment lengths: atLeast(x) = share of fragments of x bases or more.
struct Lengths {
    std::vector<double> tail;     // tail[x]
    int low = 0, high = 0;        // one in 2 * kWrongCost lies below and above
    double atLeast(double x) const { return x <= 0 ? 1.0 : x >= static_cast<double>(tail.size()) ? 0.0 : tail[static_cast<size_t>(x)]; }
};
Lengths lengthsOf(std::vector<int> inserts);

struct Away { double distance = 0, room = 0; bool before = true; };   // before: the read stands before the place, else behind it
// A read whose outer end is `distance` bases from the place it points at, its mate elsewhere. `room`: bases from the read's outer end to
// the end of the record it points to. Both against "right, and nothing behind the place stands twice", in ln: the place is wrong and D
// bases behind it are shared; it is right and D bases are shared.
struct Odds { double wrong = 0, rightShared = 0; };
Odds awayWeight(const Away& a, double shared, const Lengths& lengths, double stray);

// The place's explanation by `wrong` against "right": reach[] = how far each molecule across goes behind the place, crossing[] whether
// one of its reads runs through it; `twice(D)` = share of words of D bases that stand twice. Returns the ln odds over
// all D, and the D that adds most.
struct Verdict { double logOdds = 0; size_t shared = 0; };
struct Across { int reach = 0; bool read = false; int bases = 1 << 20; };      // `bases`: that it shows on the shorter side
Verdict weigh(const std::vector<Across>& across, const std::vector<Away>& away, const Lengths& lengths, double stray, double chimera,
              double chimeras, const std::vector<std::pair<int, double>>& twice);

}  // namespace thinplaces
}  // namespace ts
