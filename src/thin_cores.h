// Two places that share a stretch, and a contig that runs through it (TESSERACT_THIN_CORES).
//
// Copies A and B of a repeat read  uA S vA  and  uB S vB.  When coverage is thin, single arms of the graph
// fall below the cutoff. If uB and vB are the ones that break off, the contig  uA S vB'  ... is right; if uB
// and vA break off, the graph is left with one way through S,  uA S vB,  and writes a sequence that exists
// nowhere. No rule that looks at the graph can tell the two apart: which arms a library loses is chance, so
// without further evidence the odds are even. The lost arms are still there as dead ends, and the last bases of a dead end are
// the first bases of S: that is how such a place is recognised.
//
// Only a molecule that stands on both sides of S knows the wiring. How many should stand there comes from
// the reads beside S and from the lengths of all placed molecules of this library; how often a molecule
// connects two places that do not belong together comes from its pairs inside long contigs. A contig keeps
// its way through S unless molecules speak for the other wiring: at least one has to tie a side to an arm of
// the other side, and all evidence together has to be against the contig. Then it is cut there: both halves are
// right with S on either of them. No molecule for either wiring is no evidence, and the way the engine chose
// for its own reasons stays; such a stretch is reported as open.
//
// Two lost arms far apart need not belong to one shared stretch. If they do, S holds the reads of both places,
// and the depth beside the arms says how many that should be: a stretch as deep as its own flanks speaks for a
// contig that passes two unrelated dead ends.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "seqio.h"

namespace ts {
namespace thinp {

// A dead end whose last bases recur inside a contig that goes on differently before them.
struct Arm {
    uint32_t record = 0;     // the contig that runs through
    uint32_t edge = 0;       // first base of the shared stretch (enters), or one behind its last base
    bool leaves = false;     // the arm joins at the right side of the shared stretch
    uint32_t from = 0;       // the contig that ends there
    bool fromEnd = false;    // at its last base (else at its first)
    uint32_t shared = 0;     // bases in common
    uint32_t pieceFrom = 0, pieceTo = 0;   // the piece of that contig, between gaps, whose end it is
};
std::vector<Arm> findArms(const std::vector<std::string>& records);

// A shared stretch with a lost arm on each side.
struct Core {
    uint32_t record = 0, from = 0, to = 0;       // [from, to) in the record
    std::vector<uint32_t> in, out;               // the contigs of the arms, sorted
    int across = 0;                              // molecules that stand on both sides
    int rival = 0;                               // molecules that tie one side to an arm of the other side
    double reads = 0, bases = 0;                 // reads that start beside the stretch, and on how many bases
    double expected = 0;                         // molecules across, if the contig is right
    uint32_t sharedIn = 0, sharedOut = 0;        // longest overlap of an arm with the stretch, per side
    double inside = 0, insideBases = 0;          // reads that start in the stretch where no arm covers it
    double armDepth = 0;                         // reads per base on the arms, the mean of both sides
    double unrelated = 0;                        // see unrelatedLogOdds
    double oneCopy = 0;                          // ln P(reads inside | one place) - ln P(... | both places)
    double logOdds = 0;                          // the contig's wiring against the other one
    // The copies need not be identical inside. Then the stretch as written belongs to one side only, and the
    // molecules from the other side do not fit it: bases compared and bases that differ, per side.
    double compared[2] = {0, 0}, differ[2] = {0, 0};
    // One contig is the only way in and the only way out: the sequence leaves the stretch, comes round and meets
    // it again. Both sides of the stretch then belong to one place under either wiring; only the number of rounds
    // is open, and that is not asked here.
    bool loop = false;
    bool open = false;                           // less than a hundred to one for the contig: not proven
    bool keep = false;
    uint32_t cutAt = 0;                          // one of the two ends: the stretch stays with the side it fits
};
// 0 or 1: the side whose molecules fit clearly better; -1: no difference that chance does not explain.
int fittingSide(const double compared[2], const double differ[2]);
std::vector<Core> coresOf(const std::vector<Arm>& arms, const std::vector<std::string>& records);

// ln P(evidence | the contig is right) - ln P(evidence | the arms are wired the other way).
// `across` molecules were seen; beside the stretch `reads` reads start on `bases` bases; one read start per base
// would put `perRead` molecules across; a share `stray` of the molecules connects what does not belong together.
// The local depth is not known better than those reads say (Gamma), so few reads give little weight.
double wiringLogOdds(int across, int rival, double reads, double bases, double perRead, double stray);

// ln of the odds that a stretch belongs to one place and not to two, from its reads: `inside` on `insideBases`,
// against `reads` on `bases` beside it and `armDepth` reads per base on the arms that would join it. `spread`:
// variance of ln(depth) between neighbouring windows beyond counting noise.
double oneCopyLogOdds(double inside, double insideBases, double reads, double bases, double armDepth, double spread);
// Both together: `unrelated` is ln of the odds, before the reads are asked, that the two arms have nothing to do
// with each other. If they have, either wiring is equally likely.
double keepLogOdds(double wiring, double oneCopy, double unrelated = 0);
// These odds for a pair of arms `length` bases apart, from the arms of this assembly: `ways` arms that lead in, the
// same density of unrelated arms everywhere, and the lengths of all pairs. Where pairs are no more frequent than
// chance makes them, nothing speaks for a shared stretch.
double unrelatedLogOdds(double length, const std::vector<double>& lengths, double ways, double assembly);

struct CoreStats {
    size_t arms = 0, placedReads = 0, pairs = 0, strayPairs = 0;
    int median = -1, longest = -1;
    double stray = 1;
    double spread = 0;       // see oneCopyLogOdds
};
std::vector<Core> judgeCores(const std::vector<std::string>& records, const SequenceStore& reads, int threads, CoreStats& stats);

// Cuts every core that is not kept; returns the number of cuts. `origin[i]`: the record the new record i comes from.
// Pieces shorter than `minLength` are left out, as any contig of that length is. `start[i]`: where the new record i began in that one.
size_t cutCores(std::vector<std::string>& records, const std::vector<Core>& cores, std::vector<size_t>& origin, size_t minLength = 0,
                std::vector<size_t>* start = nullptr);

int thinCoresMode();   // TESSERACT_THIN_CORES: 0 off, 1 act, 2 log only

}  // namespace thinp
}  // namespace ts
