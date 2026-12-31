// Does a strain of the sample walk the whole way, from the one arm through the shared piece into the other? (--meta, TESSERACT_WHOLE_WAY)
//
// The solver for contig ends (end_solver.h) asks each end by itself. Where two strains share a piece longer than their fragments, each end is sure of a partner and the two can still
// be the ends of different strains. Here a piece with two arms on each side is one question: which strains walk through it, two (one pairing of the arms or the other), three or four?
// Every such set says how deep the four arms must be and how many fragments must hold both arms of every way, the rival ways too. No limit is fixed: how far the depths of
// two arms of one strain differ, how often a fragment joins what does not belong together, how many fragments are lost, how common the sets are, all of it is learned from all such
// pieces of the sample. In the end the sample checks itself: where fragments reach from arm to arm they say how often the depths alone are right, and that is what the depths
// are worth where no fragment reaches. So 0.99 means 0.99.
//
// A way that is refused leaves the shared letters at its arms: no letter is lost. What the join wrote between the two contigs is written all the same, and the contig is opened again at the piece in doubt
// (Decision::open). Where the two contigs are shared pieces themselves and only a few letters stand between them, no way is refused: the
// letters may be those of the other strain, and that is all.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "end_state.h"
#include "own_fragments.h"

namespace ts {
namespace wholeway {

constexpr size_t kArms = 4, kWays = 4, kSets = 7;            // arms: in 0, in 1, out 0, out 1; ways: 0 0, 0 1, 1 0, 1 1

// ---- what the sample shows at one piece ---------------------------------------------------------
struct Seen {
    std::array<double, kArms> reads{}, places{};             // reads that hold letters of this arm alone; first letters that such a read can have
    std::array<double, kWays> fragments{}, expected{};       // that hold both arms of the way; as many of them a strain of depth 1 shows
    bool blind() const { for (const double p : places) if (p <= 0) return true; return false; }      // an arm whose depth nobody knows
};

// ---- which strains walk through it --------------------------------------------------------------
class Strains {
public:
    void learn(const std::vector<Seen>& pieces, double readLength, int threads = 1);
    std::array<double, kWays> chance(const Seen& s) const;   // that a strain walks the way, as the sample has shown it to be worth
    // What was learned.
    double count = 1, uneven = 0.01;                         // variance of an arm's depth: `count` times that of its reads alone, and this share of its square
    double stray = 0.01, yield = 1, spread = 4;              // pieces with a fragment on a way that nobody walks; fragments seen of those expected; how evenly they fall (the more the evener)
    std::array<double, 3> common{{0.6, 0.3, 0.1}};           // two, three, four strains
    std::vector<std::array<double, 3>> curve;                // depths alone: log odds as reckoned, chance as shown by the fragments, ways that showed it
    size_t pieces = 0, teachers = 0;

private:
    struct Fit {                                             // one piece before the fragments are asked
        std::array<double, kSets> depths{};                  // of the four arms, when these strains walk through it
        std::array<std::array<float, kWays>, kSets> deep{};  // of each strain
    };
    std::array<double, kArms> variance(const Seen& s) const;
    Fit fit(const Seen& s) const;
    std::array<double, kSets> odds(const Seen& s, const Fit& f, bool depths, bool fragments) const;    // of the sets, sum 1
    double shown(double logOdds) const;                      // the curve
    void noise(const std::vector<Seen>& pieces);
    void calibrate(const std::vector<Seen>& pieces, const std::vector<Fit>& fits);
    std::vector<double> rise_;                               // log of the weight of n fragments, as far as it hangs on `spread`
    void setSpread(double s, size_t most);
    double readLength_ = 150;
};

// ---- in the graph -------------------------------------------------------------------------------
struct Piece { int middle = -1; std::array<int, kArms> arm{{-1, -1, -1, -1}}; };       // oriented segments, all of them read as the middle runs (as it is stored)
std::vector<Piece> piecesOf(const endstate::State& s);       // two arms on each side, the four and the piece all different, by number

using Take = ownfrag::Take;
using Fragments = std::function<void(const Take&)>;
// Fragments expected on a way for a strain of depth 1: words of the one arm begin at letters in[0] to in[1], of the other at out[0] to out[1], all on one line.
double expected(const std::array<double, 2>& in, const std::array<double, 2>& out, double readLength, const std::vector<std::pair<double, double>>& inserts);
double bytesFor(const endstate::State& s, const std::vector<Piece>& pieces);
// Reads the fragments once.
std::vector<Seen> see(const endstate::State& s, const std::vector<Piece>& pieces, const Fragments& fragments, int threads, double* readLength = nullptr);

struct Setting {
    bool act = false, trace = false;
    int threads = 1;
    double bar = 0.99;                                       // a join stands from this chance on (TESSERACT_WHOLE_WAY_ODDS)
    double price = 0.98;                                     // the other pairing is written from this chance on (TESSERACT_EVIDENCE_PRICE)
    double claim = 0.99;                                     // a letter between two pieces is written as certain from this chance on; else it is small
    std::function<bool(double, const char*)> room;
};
struct Stats {
    size_t pieces = 0, joins = 0, asked = 0, blind = 0, refused = 0, instead = 0, parted = 0;      // joins of the solver; at a piece with two arms on each side; there with an arm whose depth nobody knows; given up; the other pairing written; given up, but their text stays with its two arms
    size_t lettered = 0, doubted = 0, exchanged = 0;                      // with letters between two pieces side by side; the other strain's are not ruled out: small; they are taken
    std::array<size_t, 6> at{};                              // joins by their chance: under 0.5, 0.8, 0.9, 0.95, 0.99, and from there on
    Strains strains;
    double bytes = 0, seconds = 0;
    bool room = true;
};
// Gives up the joins that no whole way carries, and lowers p of the others to what the whole way is worth. Where the arm is no contig's own but the letters between two shared pieces that lie side by side,
// the join stands whichever strain goes there: it gets the letters of the likelier way, open as before. Where a join is given up, the way of the one arm with the rival of the other is written if it is sure
// at the price that every new join has.
Stats check(const endstate::State& s, endstate::Answer& answer, const Fragments& fragments, const Setting& how);
void logStats(const Stats& s, bool act);

}  // namespace wholeway
}  // namespace ts
