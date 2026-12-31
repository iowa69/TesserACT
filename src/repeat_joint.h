// RJ (TESSERACT_REPEAT_JOINT, default 0; 1 = act, 2 = log only): all repeats of the genome are solved
// together from the read pairs and the single reads that cross them.
//
// The resolver looks at one chain end at a time and asks for a fixed number of pairs. Here every
// repeat (a set of non-anchor unitigs between K entrances and K exits) becomes a table: for each
// entrance and exit, the fragments that connect them and the length each fragment would have if the
// two belong together. One model with numbers learned from this library alone (how many fragments a true
// connection gives, how many a false one, how lengths are spread, how often an exit is missing) is
// fitted to all tables at once, and an entrance is joined only at a probability above 100/101.
//
// The join is made AFTER the rounds of the resolver, on the chains it built: a pair of ends that is still
// open is joined, a join the resolver made differently is taken apart and left open (neither wins).
// Copies of a repeat can differ in a few bases, so there may be several ways from one end to the other.
// Reads that belong to this place (their mate or their other end lies on the entrance or the exit) choose;
// where they clearly speak against the way the resolver took between the same two ends, the way is replaced.
// With the switch off nothing here is called.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

#include "graph.h"
#include "kmer.h"
#include "seqio.h"

namespace ts {
namespace rjoint {

// ---- the solver: no graph, no reads ------------------------------------------------------------
struct Fragment { int entrance; int exit; int length; };   // length 0 = counts, but its length is unknown
struct Repeat { int K; int repeatLength; std::vector<Fragment> fragments; };
struct Connection { int exit; double probability; };       // exit -1 = leave open
// One answer per entrance of every repeat. `knownLengths` = fragment lengths measured inside long
// unique unitigs. The same input gives the same answer (fixed seed, one thread).
std::vector<std::vector<Connection>> resolveRepeats(const std::vector<Repeat>& repeats, const std::vector<int>& knownLengths);

// ---- the tables ----------------------------------------------------------------------------------
constexpr int kOwnBases = 25;        // bases a read must have in the part that belongs to an anchor alone
constexpr int kMaxEnds = 12;         // a repeat with more entrances than this stays with the resolver
constexpr int kCrossSlack = 5;       // a crossing read may be this many bases off the path length
constexpr int kRouteVotes = 3;       // reads that must prefer one way through the repeat to every other way
constexpr int kMaxReach = 3000;      // a mate further than this from the end of its anchor says nothing
constexpr size_t kLongAnchor = 5000; // fragment lengths are learned inside unitigs longer than this
constexpr double kAnchorDepth = 1.5; // an anchor is less deep than this many copies
constexpr size_t kAnchorOwn = 148;   // an anchor has at least this many bases beside its two (k-1) overlaps

// The repeat as the reads see it: the shortest path between two anchor ends (negative when the anchors
// overlap), the k-1 bases each anchor shares with its neighbour, and the own bases asked of both reads.
inline int seenLength(int shortestPath, int k) {
    const int v = shortestPath + 2 * (k - 1) + 2 * kOwnBases;
    return v > 0 ? v : 0;
}

// A port is one end of a unitig: (unitig << 1) | end, end 0 = start of the stored sequence, 1 = its end.
using Port = uint64_t;
inline Port port(uint32_t u, int end) { return (static_cast<uint64_t>(u) << 1) | static_cast<uint64_t>(end & 1); }
inline uint32_t portUnitig(Port p) { return static_cast<uint32_t>(p >> 1); }
inline int portEnd(Port p) { return static_cast<int>(p & 1); }

struct Site {
    std::vector<Port> left, right;             // entrances and exits
    std::vector<uint32_t> interior;            // non-anchor unitigs, sorted
    std::vector<std::vector<int>> path;        // shortest path, bases between the two ends; kNoPath = none
    int lo = 0, hi = 0;                        // over all pairs that have a path
    const char* skip = "";                     // why no table is made ("" = made)
};
constexpr int kNoPath = 1 << 30;
// Every repeat of the graph. `anchor[u]` = 1 for the unitigs a read can be placed on.
std::vector<Site> findSites(const UnitigGraph& g, const std::vector<char>& anchor);

// Where a word of the graph lies: the resolver's index (words that occur twice are not found).
using Lookup = std::function<bool(const Kmer& canonical, uint32_t& unitig, uint32_t& pos, int& strand)>;
// Fetches from memory what the lookup of a word will need: stage 0 for all words of a read, then stage 1.
using Ahead = std::function<void(const Kmer& canonical, int stage)>;

struct Input {
    const UnitigGraph* graph = nullptr;
    const SequenceStore* reads = nullptr;
    int threads = 1;
    int word = 31;                             // word length of `lookup`
    Lookup lookup;
    Ahead ahead;                               // may be empty
    std::vector<char> anchor;                  // per unitig: reads are placed on it, repeats end at it
    std::vector<char> seed;                    // per unitig: a chain of its own in the resolver
    std::vector<Port> fixed;                   // ports inside walks that are settled (route_knots.h): no join there is made, changed or cut
    int mode = 0;
};

// Solves all repeats and, in mode 1, changes `chains` (oriented unitigs, (unitig << 1) | orientation).
// Returns the ports that must stay open (contradicted joins); always empty in mode 2.
std::vector<Port> run(const Input& in, std::vector<std::vector<uint64_t>>& chains);

}  // namespace rjoint
}  // namespace ts
