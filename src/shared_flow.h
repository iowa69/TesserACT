// Shared pieces (TESSERACT_SHARED_FLOW; default 0 = off, 1 = the proven passes are handed on, 2 = log only).
//
// A piece of the graph that several molecules hold (two strains, a small ring and a large plasmid, a transposon in several
// places) is one unitig. This step asks, for every such piece, which molecules pass through it: in by which arm, out by
// which. It is a witness, no more: the graph stays as it is.
//
// Why it changes nothing. A proof holds for one stretch of text, arm + piece + arm. About the rest of the crossing it says
// nothing, and cannot: with 30 and 10 reads' worth coming in and 30 and 10 going out, one molecule at 30 beside one at 10
// gives the same sums as three molecules, two of which share an arm. An arm whose proven pass explains all it brings may
// still lead elsewhere. (The step once copied the piece for every proven pass and cut what was left over. In two strains of
// E. coli the arms left over belonged together at 42 of 116 pieces, and the ends without a way on rose from 27 to 476.)
// What a contig does with a pass is decided where contig ends are joined; there it has to be asked, too, whether the
// contig behind the arm is still the molecule of the arm.
//
// A pass is a way through the piece: in by one arm, out by one arm. The table of the flows of all passes is what is asked
// for. The reads show its sums (the flow of every arm, and of the piece), and they show what leaves the graph at the piece
// (templates that go on by a letter no arm has). From sums a table is not fixed, but every cell has a floor: of the passes
// of a piece, those that enter by i and those that leave by j overlap when together they are more than all. A pass is PROVEN
// when the best table with it explains the counts a hundred times better than the best table without it, whatever the other
// cells and the hidden owners do, and when among all such proofs of the sample no more than one in a hundred and one is
// expected from chance alone (sampleBar). Nothing is ever joined because nothing else is left.
//
// The counts are templates (a pair counts once) that hold a word of a window at the end of a unitig; a count divided by the
// number of places from which a template can hold a word of that window is a flow. How wide the counts scatter, how many
// places a window has, and how often a read shows a letter the graph has not are all learned from the sample: at the forks
// of the graph, where the flow of the parent is the sum of the arms, and inside long unitigs. The one number given is 100.
//
// The mathematics is written out in DESIGN.md of the notes folder that goes with the branch (shared_fable_notes, beside the
// working copy; it is not part of the repository).
#pragma once

#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "graph.h"
#include "seqio.h"

namespace ts {
namespace sharedflow {

constexpr double kOdds = 100;      // one wrong join costs as much as a hundred missed ones
constexpr size_t kEnough = 30;     // forks from which the noise can be learned; fewer, and nothing is decided

// Templates that hold a word of a window, and the places from which a template can hold one. seen / places is a flow.
struct Count { double seen = 0, places = 0; };

// Templates that leave the graph at a junction: they hold the letters the junction shares and go on by a letter no unitig
// there has. `letters`: how many such letters there are (none: there is no room for a hidden arm). `blind`: not counted,
// since one of the words is a word of the graph elsewhere; what is hidden there is then free.
struct Stray {
    double seen = 0, places = 0;
    int letters = 0;
    bool blind = true;
};

struct Piece {
    Count body, bodyFar;                       // the piece from its entry side; from its exit side where the first does not reach
    std::vector<Count> entry, exit;            // the arms, each from the end that meets the piece
    std::vector<int> back;                     // back[j]: the entry that is the same unitig as exit j (it leaves the piece and comes back), or -1
    std::vector<char> entryOpen, exitOpen;     // the arm has another way at this end: its flow is a ceiling
    std::vector<double> entryTies, exitTies;   // templates that hold the last word of the arm and the first of the piece
    std::vector<double> entryWords, exitWords; // length of the arms in words
    Stray strayIn, strayOut;                   // into / out of the piece by a letter no arm has (a hidden owner)
    Stray asideIn, asideOut;                   // out of the entry arms / into the exit arms past the piece
};

struct Noise {
    size_t forks = 0;
    double wide = 1;       // how much wider than Poisson the counts of this sample scatter (median of the forks)
    double stretch = 1;    // the same, and no less than the far tail of the forks asks for
    double bar = 0;        // twice the log likelihood ratio that proves
    double error = 0;      // share of the templates at a place that show one of three letters the graph has not
    double errorMost = 0;  // the most that share can be, at 100 to 1 (few places to learn it from: far above `error`)
    double word = 0;       // places of a single word
};

struct Pass {
    int entry = 0, exit = 0;
    double flow = 0;       // in the best table
    double proof = 0;      // twice the log likelihood ratio: the best table with the pass against the best without
};

struct Verdict {
    bool decided = false;                 // the noise is known and the piece was counted
    bool fits = false;                    // some table explains the counts
    double misfit = 0;                    // of the best table (a deviance)
    int laws = 0;                         // sums the counts have to obey
    std::vector<double> table;            // entries x exits: the best table (one of them where the sums leave room)
    double hidden = 0;                    // flow through the piece by arms the graph has not, in the best table
    std::vector<Pass> proven;
    int row = 0;                          // one molecule that holds the piece `row` times in a row fits too (0: it does not)
    double rowProof = 0;                  // twice the log likelihood ratio against the best such molecule (one arm comes back)
    std::vector<char> entryMore, exitMore;   // the arm brings flow that is no part of its proven passes
    std::string reading;
};

// The misfit of the best table (twice the log likelihood below a free fit); `laws` receives the sums it has to obey.
double misfit(const Piece& p, double error, int* laws = nullptr);
// From the misfits of the forks, where one law holds and nothing else is asked. The bar is that of one question: 100 to 1.
Noise learn(std::vector<double> forkMisfits, double error, double word);
Verdict solve(const Piece& p, const Noise& n);
// The bar of a whole sample. A sample asks many questions (`asked`: every cell of every piece), and among so many some
// counts stray far by chance: with ten thousand cells a dozen pass 100 to 1 with nothing behind them. `proofs` are the
// proofs that passed. Ranked from the best down, each stands where so many strays are expected per proof given; the bar is
// set where that is still one in a hundred and one. Never below the bar of one question; above every proof when none holds.
double sampleBar(std::vector<double> proofs, size_t asked, const Noise& n);

// A proven pass on the graph as it was asked: out of `from` by its end `fromEnd`, all through `piece`, into `to` by its end
// `toEnd`. The letters between the two arms are those of the piece without the k - 1 it shares with either.
struct Witness {
    uint32_t from = 0, piece = 0, to = 0;
    uint8_t fromEnd = 0, toEnd = 0;
    double logOdds = 0;        // natural logarithm: the best table with the pass against the best without
    double flow = 0;           // share of the piece's flow, in the best table
    bool alone = false;        // no other pass is proven at either of the two ends, and neither is proven to bring more
    bool ring = false;         // both arms are one unitig: a ring of that unitig and the piece
};

struct Stats {
    size_t pieces = 0, counted = 0, unfit = 0;      // shared pieces; with counts; whose counts no table explains
    size_t asked = 0, weak = 0;                     // cells asked; proofs beyond 100 to 1 that the bar of the sample turned down
    size_t withProof = 0, passes = 0;               // pieces with a proven pass; proven passes
    size_t rings = 0, inRow = 0, alone = 0;         // passes that close a ring; pieces one molecule may hold in a row (no pass is handed on); passes alone at both ends
    size_t words = 0;                               // words held for counting
    int window = 0;                                 // longest window, in words
    Noise noise;
    double seconds = 0;
};
struct Result { std::vector<Witness> passes; Stats stats; };   // passes: by piece, then as found
// `log`: one line per piece.
Result run(const UnitigGraph& g, const SequenceStore& reads, int threads, FILE* log);
std::string shown(const Stats& s);             // for the log

}  // namespace sharedflow
}  // namespace ts
