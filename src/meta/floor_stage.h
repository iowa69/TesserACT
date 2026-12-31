// The depth floor (depth_floor.h) on the records, behind the steps that join contigs by reads and pairs and before the finished contigs are asked for two
// texts (mosaic.h). TESSERACT_DEPTH_FLOOR: 0 = off, 1 = log only, 2 = the contigs are joined. Asked with --meta alone.
//
// Why there. Where a read or a pair reaches across a shared piece, it knows more than any depth, so those steps go first. What they leave open are the shared
// pieces that are longer than a pair: for these there is nothing but the depth. (Asked before them, on the contigs of the resolver, the floor makes most of their
// joins, and takes from them the ends that they need for the others.)
//
// Pieces of the graph that no contig holds take part like contigs. Most are arms below the length floor of a contig; without them a safe way would end at the
// next of them. Those that a join takes become contigs.
//
// The records are texts, and polishing has changed letters of them. So every contig is laid on the graph again by the first and last words of its pieces; where
// a changed letter hides a piece, the walk goes on behind it. A join is written with the letters of the graph between the two contigs. It is not written
// when a contig goes on behind its last known piece with other letters than the way has.
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "base_certainty.h"
#include "depth_floor.h"
#include "graph.h"
#include "one_place.h"

namespace ts {
namespace depthfloor {

// A contig on the graph: its pieces, and the letter of the contig at which each of them begins. Before 0: the contig begins inside its first piece.
struct Laid { Walk walk; std::vector<long> starts; };
std::vector<Laid> lay(const UnitigGraph& g, const std::vector<std::string>& contigs, int threads);

// Pieces that no contig holds a word of, but those that several genomes run through: the ways go over these. `out` (may be short): not asked.
std::vector<uint32_t> looseOf(const UnitigGraph& g, const std::vector<std::string>& contigs, const std::vector<Laid>& laid, const std::vector<char>& out, int threads);

// A join in letters: contig a, read towards the seam, loses `lostA` letters at its end, b, read from the seam on, `lostB` at its start, and `text` stands between.
// both: of these, the letters that a and b share. They stand in `text` as a has them.
struct Seam { bool fits = false; size_t lostA = 0, lostB = 0, both = 0; std::string text; };
Seam seamOf(const UnitigGraph& g, const Join& j, const std::vector<std::string>& contigs, const std::vector<Laid>& laid);

// Letters [from, to) of a piece of the records that a floor holds together, and how sure it is, in bits.
struct Proven { size_t piece = 0, from = 0, to = 0; double bits = 0; };

struct Floored {
    int mode = 0;
    size_t joins = 0, unfit = 0, refused = 0, letters = 0;    // written; not, because the letters do not fit, or because of what the reads say of them there
    size_t loose = 0, taken = 0;                              // pieces of the graph that no contig held; those that stand in one now
    size_t stay = 0, stayLetters = 0;                         // records that were joined and stay for their other owners
    std::vector<Proven> proven;
    bool wrote() const { return joins > 0; }
};
// Is every piece of a record deeper than the arm (a piece of its own molecule alone) that it is joined to? Then somebody else has the whole record, too.
bool deeperThanArm(const Graph& g, const Noise& n, const std::vector<Piece>& record, Piece arm, double wrong);

// The whole step. price: right joins that one wrong join costs. readLetters: of a usual read. reach: length of a molecule. `before`: what the joining steps
// wrote; its rows of the edit table follow. out: segments of the graph that are not of the sample. When something goes wrong the records stay as they were.
Floored run(oneplace::Records& r, oneplace::Applied& before, const std::vector<certainty::Library>& libraries, const std::vector<char>& out, int threads, int mode, double price, double readLetters, int reach);

}  // namespace depthfloor
}  // namespace ts
