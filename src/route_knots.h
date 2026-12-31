// TESSERACT_ROUTE_SOLVER (default 0; 1 = act, 2 = log only): a solver (knot_solver.h) is asked which walk the
// genome takes through every knot of the final graph, and how many turns of a loop, BEFORE the resolver
// decides anything there.
//
// Why there. After the ladder, the bridges, the tips and the core wiring the graph changes no more: it is the graph
// that is written to assembly_graph.gfa, and all roads the reads know are still in it. The first step that chooses
// among them, and with it the length of a tandem or the number of turns of a loop, is the resolver's first round
// (connector routes, tandem certificates, loop rules); then the joint repeat solver replaces or cuts its joins. What
// those steps leave aside stays in the graph as an unused side road, and no later step can put it back.
//
// An answer counts when both ends of the join give the same walk with probability kSure or more, and no third exit of the
// knot leads into one of its ends with more than 1 - kSure: all exits saw the same pairs. Such walks are laid
// into the chains the resolver starts from (install). From then on they are the inside of a chain:
//   resolver rounds, deep pass, scaffolding   join only free chain ends, so they cannot undo it
//   joint repeat solver                        gets the ports of these walks as `fixed` and leaves them alone
//   gap filling, last joining step             work on gaps and contig ends only
//   polishing, base certainty                  change or mask letters, not the walk
//
// The ladder comes before all that. From one k to the next the graph hands over the text of its unitigs, not the way they
// follow each other: a road through a knot lives on only where the reads show its longer words as well. Two copies of a
// tandem whose border no read crosses with 99 bases are one copy at k = 99, although k = 77 saw the border well. The
// final graph then has the short version only, and no knot. TESSERACT_ROUTE_LADDER (default 0; 1 = act, 2 = log only)
// asks the same solver once, at the step kLadderStep; the text of an agreed walk goes into the word table of all later
// steps (counter addTrusted). That keeps a road, it takes none away; the choice is still made in the final graph.
// Why that step: of 20 length differences in ten libraries whose right road is not in the final graph (k = 99 or 127), 9
// have every word of 77 bases in two reads or more; at 87 two of them are left. The other 11 lack words of 77 as well.
// Not proven on real data: in the two libraries assembled with it the 26 and 52 roads added no word. Likely
// the knots that need it have more than kMaxPieces pieces at k = 77. It repairs a synthetic tandem.
//
// TESSERACT_THIN_CORES=1 cuts finished contigs and does not know these walks: it must be told before both are used.
// With the switches off nothing here is called.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "graph.h"
#include "knot_solver.h"
#include "seqio.h"

namespace ts {
namespace knots {

constexpr double kSure = 0.99;              // both ends must be at least this sure
constexpr size_t kEndLength = 1000;         // an end is at least this long ...
constexpr double kEndDepth = 1.6;           // ... and at most this many times as deep as the genome
constexpr size_t kBaseLength = 5000;        // the genome's depth is read from unitigs at least this long
constexpr double kSingleDepth = 0.6;        // the library is learned on ends at least this deep: no thin plasmids
constexpr int kMaxPieces = 20;              // larger knots are left to the resolver. This bounds the roads, not the work: that grows
                                            // with the cube of the bases inside, and a long unitig deeper than kEndDepth is inside.
                                            // The work is bounded by the solver (makeRouteSolver, kKnotLimit); see [route-solver-work]
constexpr size_t kMaxPairs = 120000;        // a knot with more pairs (a very deep plasmid) too
constexpr size_t kReach = 2100;             // no pair reaches further into an end
constexpr double kSample = 800000;          // pairs to learn from
constexpr int kLadderStep = 77;             // the ladder is asked once, at its largest k up to this one ...
constexpr int kLeastStep = 55;              // ... and not below this one: the knots are large there and the answers few

using Walk = std::vector<uint64_t>;         // oriented unitigs, (unitig << 1) | orientation

struct Place {                              // a knot and its unitigs
    Knot knot;                              // pairs and elsewhere are not filled in here
    std::vector<uint32_t> unitig;           // of every piece; the ends come first
    std::string skip;                       // why it is not asked ("" = it is)
    int inner() const;                      // pieces that are not ends
};
// All knots with two or more ends, the small ones first. base: the genome's depth, 0 when there is no long unitig.
std::vector<Place> findKnots(const UnitigGraph& g, double* base = nullptr);

struct Row {                                // one exit of one knot
    int knot = 0;
    Walk walk, second;                      // in unitigs; the walk begins with the exit itself
    uint64_t from = 0;
    Answer answer;
    std::string verdict;                    // agreed | contradicted (by a third exit) | one_side | open | not_asked
    std::string engine;                     // what the resolver did there (compare)
};
struct Result {
    std::vector<Place> places;              // without pairs
    std::vector<Row> rows;
    std::vector<Walk> walks;                // both ends agree: what may be laid into the chains
    std::string idle;                       // why nothing was asked
    std::string library;                    // the solver's report on the library
    size_t pairs = 0, sampled = 0;
    double base = 0, readSeconds = 0, learnSeconds = 0, solveSeconds = 0;
};

struct Input {
    const UnitigGraph* graph = nullptr;
    std::vector<ts::Library> libraries;     // the read files; single reads have no part in this
    double pairs = 0;                       // about how many pairs they hold; 0 = all are drawn
    int threads = 1;
    int maxPieces = kMaxPieces;
};
Result run(const Input& in, Solver& solver);

// Fills Result::engine: what the finished contigs do at every exit. A path: oriented unitigs, and gap[i] > 0 when Ns
// stand before unitig i.
struct Path { const Walk* unitigs; const std::vector<int>* gaps; };
void compare(Result& r, const UnitigGraph& g, const std::vector<Path>& paths);
void log(const Result& r, const UnitigGraph& g, int mode);        // mode as in the switch

// Lays walks into the chains. seed[u]: the resolver starts a chain at unitig u. A walk is laid when its two ends are
// free ends of two different chains; short seeds on its way are taken in.
struct Installed {
    std::vector<std::string> what;          // per walk: "laid", or why not
    std::vector<uint64_t> fixed;            // ports (unitig << 1 | end) inside laid walks: nobody may join them otherwise
    size_t laid = 0;
};
Installed install(const std::vector<Walk>& walks, const std::vector<char>& seed, std::vector<Walk>& chains);

// ---- the step from one k to the next ----
struct Road {                               // an agreed walk as text
    int k = 0;
    std::string from, to;                   // names of its ends in the graph of that step
    std::string text;                       // what lies between the ends, with up to `flank` bases of each
    double copies = 0;                      // depth of the thinner end over the genome's
    long length = 0;                        // bases between the ends
};
std::vector<Road> roads(const Result& r, const UnitigGraph& g, size_t flank);
// One line per road: do the sequences hold its text?
void logRoads(const std::vector<Road>& roads, const std::vector<std::string>& seqs);

}  // namespace knots
}  // namespace ts
