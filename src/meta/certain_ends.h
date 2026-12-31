// TESSERACT_CERTAIN_ENDS (0 = off, 1 = log only, 2 = act; --meta alone): every record goes on where the graph has one way only.
//
// A contig ends where a step had to choose, or where one did not come by. Often nothing is open there: the last piece of the graph has a single way on, into a
// stretch that several strains share. The graph writes that stretch once, own copies (own_copy.h) give it to the arms of one side, and only where it can be had
// whole. All other strains that run through it lose it, and their contigs are shorter than what is known. So here every end that stands at the end of a graph
// piece is asked, of contigs, of the records that own copies made, and of short arms that no record holds.
//
// What is written then is a conclusion from the graph. No read has to show that THIS strain has these letters: that no other way leads on is the argument. It
// fails where the strain has a text of its own that the graph has lost, for a thin strain leaves some of its words unread. So the way is asked as own copies ask
// theirs (own_reads.h, judge): at every place, whose reads go on with which letter, how deep the strain is, and how often strains of this sample differ, seen
// or not. The way ends before the first letter at which the chance that something was lost is above the price of a wrong join (1 / (1 + 50)). A piece that others
// come into and that is not as deep as with the strain in it counts against it. There is no lowest depth and no longest way.
//
// The strain's own molecules say more (class Witness). A fragment with a read in a piece of the contig that is its own reaches beyond the end, with the read or with its
// mate. Where it shows the letter of the way the strain has that letter; where it shows another one, and the strain is all that stands on the contig, it has the
// other one: that is written then, and the way goes on. Where the molecules show both, two strains stand there. If they have had everything in common so far the
// contig is as true for the one as for the other. If the contig showed two before, only the molecules that had its letter there may speak.
//
// How deep the strain is: a contig may run through shared pieces, and the molecules that hold all of it are no more than its thinnest piece has. So the
// depth is that of the thinnest piece near the end, as far as the counting tells which one that is (thinnest()).
//
// As many copies as owners, and no more. The contigs of both sides may lead into the same piece, and each of them is right to go on; but then every strain has the piece
// twice, once with the contig before it and once with the one behind. So a piece is written once for every arm that leads into it on the side that has more of them.
// The records that hold it count first. What is left goes to one side: the one whose records gain more by the mean stretch over all letters. The side with the smaller doubt
// would be the other choice. But both sides have passed the same bar, so a step of either is certain enough, and all that is still open is where the letters are worth more:
// at a long contig. (Practice sets f3, n1, p1, letters of the truth in stretches of 500 and more: 77.1, 81.5, 75.3 % by length and 76.5, 81.4, 75.0 % by doubt. New strict
// joins: 2,924 right to 7 wrong by length, 3,027 to 8 by doubt.) The other side ends at the piece, as before. Which contig before the piece belongs to which one behind it is
// not said here: that takes molecules that reach across.
//
// No step where the end itself is in doubt: inside a piece of the graph (another step cut there), behind an own copy that the reads or the depth had ended, at a
// circle or a plasmid, and where the graph leads back into the contig.
//
// A letter is a capital where two of the strain's own molecules show it and none another, as everywhere else. All others are small. own_copies.tsv lists every stretch.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "emit_post.h"
#include "graph.h"
#include "own_copy.h"

namespace ts {
namespace certainends {

int mode();

struct Record {
    std::string text;                    // as it is written, with the own copies it has
    bool asked[2] = {true, true};        // its front, its back: false where the end is in doubt
    uint32_t arm = UINT32_MAX;           // it is this unitig alone, and no record yet
};
struct Way {
    std::string text;                    // the letters behind the end, read outward; those of the strain's own reads where these differ from the graph
    std::vector<uint64_t> walk;          // the pieces, (unitig << 1) | orientation
    std::vector<float> doubt;            // at every letter the chance that the strain has something else there or before it
    size_t full = 0, changed = 0;        // letters of all these pieces; letters that are not the pieces' own
    double depth = 0;                    // of the strain
};
// What the strain's own molecules hold of a way: the fragments with a read in a piece of the contig that is its own. A read may reach beyond the end, and its mate stands there.
struct Told {
    std::vector<uint16_t> same, other;   // at every place that they reach: how many show the letter that is written, and the most frequent other one
    double strangers = 0;                // molecules that turned out to be of another strain on the same contig
};
struct Stats {
    size_t records = 0, arms = 0, ends = 0;
    // why an end does not begin to go on
    size_t doubted = 0, inside = 0, fork = 0, nothing = 0, ring = 0, unknown = 0;
    // of the ways: to the end of what the graph has; ended by the depth of a piece, by reads that leave, by what may have been lost; nothing left;
    // byCopies: of all these, shorter still because every owner of the piece has its copy
    size_t ways = 0, whole = 0, byDepth = 0, byReads = 0, byChance = 0, none = 0, byCopies = 0;
    size_t letters = 0, offered = 0, changed = 0, made = 0, held = 0, heldLetters = 0, more = 0;      // held: records that stand whole in one that went on; more: ... whose depth speaks for another owner, or does not say
    owncopy::Learned learned;
    size_t portions = 0;
    double rate = 0, strayed = 0, seconds = 0;      // strayed: the share of own molecules' letters that are misread or misplaced
};
struct Result {
    std::vector<Way> ways[2];            // by record: at its front, at its back; for `arms` behind the given ones
    std::vector<uint32_t> arms;          // unitigs that are records now, for with their ways they are long enough
    std::vector<double> armDepth;
    std::vector<Told> told[2];           // as `ways`, for measuring
    std::vector<char> held;              // by record: it stands whole in another one, and the strains of those are all that it has
    struct Place { size_t in = SIZE_MAX, at = 0; bool turned = false; };
    std::vector<Place> place;            // of a held one: the first record that holds it and stays, and where in it
    Stats stats;
};
// The depth of what runs through all of these: the median of the least, each known with an error of its own.
struct Piece { double depth = 0, noise = 0; };      // noise: the variance
double thinnest(const std::vector<Piece>& pieces);

// Calls take(a, b, worker) for every fragment, both reads as sequenced (b may be empty), on up to `threads` workers; the same ones each time it is called.
using Fragments = std::function<void(const std::function<void(const std::string&, const std::string&, int)>&)>;


// Memory for a step that takes `once` bytes and `all` more, which may be split into portions, none smaller than `largest`: returns what a portion may take. No letter depends on it.
using Share = std::function<double(double once, double all, double largest, const char* step)>;

// `records`: without N at their ends. `wrong`: the chance at which a way ends. Unitigs shorter than `least` that no record holds are asked too, but for the `foreign`.
Result run(const UnitigGraph& g, const std::vector<Record>& records, size_t least, double wrong, const Fragments& reads, int threads, const std::vector<char>& foreign = {}, const Share& share = {},
           double until = 0,       // for measuring: the ways are written up to this chance, whatever `wrong` is
           size_t atOnce = SIZE_MAX,             // for tests: letters of the ways that are asked in one go, whatever the room
           bool enough = true);      // for measuring: false leaves out the count of the copies
// As the last step of a run, behind own copies: the ways become part of their rows (owncopy::Row::concluded), so that every file that knows of a copy knows of them.
// Returns the pieces that stand whole in another record, by piece (leaveOut): in that of a piece, or, from pieces.size() on, in one of own.made. `ring` as in owncopy::toRecords. act = false: only counts.
std::vector<Result::Place> toRecords(const UnitigGraph& g, std::vector<EmitPiece>& pieces, owncopy::Result& own, const std::vector<char>& foreign, size_t least, double wrong, const Fragments& reads,
                            int threads, const std::vector<char>& ring, const Share& share, bool act, Stats& stats);
// Leaves the records of these pieces out (drop 4), but for those that would leave no letter to their scaffold. The scaffold stays, without the letters that the scaffold of
// another piece shows already (cutFrontSeq, cutBackSeq; giveUpHeldTwice takes them away): no letter of a record stands in two scaffolds. Returns how many went. Those that
// own copies left out before get their place, too (EmitPiece::heldIn). `scaffolds`: as they are now.
size_t leaveOut(std::vector<EmitPiece>& pieces, const std::vector<owncopy::Made>& made, const std::vector<std::string>& scaffolds, std::vector<Result::Place>& place);
void log(const Stats& s, int mode);

}  // namespace certainends
}  // namespace ts
