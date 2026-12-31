// One molecule, one place (TESSERACT_ONE_PLACE, default 0; 1 = act, 2 = log only): the last joining step,
// on the contigs as they are about to be written.
//
// A sequenced molecule is one continuous piece of the genome. Whoever claims that contig end X is NOT followed
// by contig start Y must explain every molecule that lies in both as an accident of the library, and how often
// such accidents happen is counted in the library itself. The evidence is weighed base by base with the base
// qualities. It never needs a clean word of the length of the graph on both sides: eight good bases beyond the
// junction already are 1 in 65,000.
//
// All ways to join two ends are weighed together: a read that leaves one and enters the other, ends that
// overlap, every road through the final graph. Every end has one neighbour, so all pairings compete with each
// other, with "no neighbour found", and with "both are real" (repeat, inversion, mixed culture). The neighbour is
// one claim, the sequence and length in between another. A join is written when each has kLossRatio : 1; when
// only the neighbour is proven the place stays open and the log says so.
//
// Learned from this library, not set by hand: insert lengths, false reads and pairs, pile-up of false ones,
// coverage left at holes, holes per base, contrary ends, how often two unrelated places share a word.
// Input: contigs, final graph (segments, links, depth), read pairs with qualities. The inside of a contig is
// never changed.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <vector>

#include "base_certainty.h"
#include "emit_post.h"
#include "gfa.h"
#include "graph.h"
#include "p2_emit.h"

namespace ts {
namespace oneplace {

constexpr double kLossRatio = 100;   // a wrong join costs as much as this many open gaps

int mode();                          // 0 = off, 1 = act, 2 = log only

// ---- the question: which contig ends belong together? ------------------------------------------------------
// Contigs and segments are named with their orientation: 2 * number + (1 when read as the reverse complement).

struct Graph {
    std::vector<std::string> seq;
    std::vector<std::vector<int>> out;      // by oriented segment
    std::vector<double> depth;
    int overlap = 0;                        // k - 1
};
Graph fromUnitigs(const UnitigGraph& g);

struct Pair { std::string seq[2], qual[2]; };       // qualities with offset 33; empty = none
using PairSource = std::function<bool(Pair&)>;      // false at the end; never called by two threads at once
// The pairs of all libraries, one library after the other, as sequenced. Single reads have no part in this. Throws std::runtime_error
// when a file cannot be read. No pairs at all: an empty function.
PairSource readPairs(const std::vector<certainty::Library>& libraries);

// Where the sequence of a candidate comes from. The order breaks ties.
// Scrap: through a graph segment that also lies in a left-over contig. Ends: from the solver for contig ends (end_stage.h).
enum class Road : uint8_t { Graph, Scrap, Overlap, Read, Ends };
const char* roadName(Road r);

struct Proof {                              // of the text between two ends
    int words = 0, seen = 0, least = -1;    // words across that no contig holds; those a molecule spells; the least of times
    int rivals = 0;                         // versions with one copy more or less of a repeated word
    double copyOdds = 1e300;                // log10 against the best of them
    int shift = 0;                          // by how much that one is longer
    int fixed = 0;                          // molecules fixed beside the join
};

struct Join {
    int x = -1, y = -1;                     // y follows x
    int gap = 0;                            // bases between them; negative: they overlap by that much
    std::string junction;                   // the bases around the join; N where the reads do not settle a base
    std::string plain;                      // the same with the better guess instead of N
    std::vector<size_t> unknown;            // places of `plain` where no letter is known at all: an A holds the place, because records hold no N
    int cut = 0;                            // junction[cut, cut + bases()) stands between (or in place of) the two ends
    int lostX = -1, lostY = -1;             // bases of each end that it stands in place of; -1: their overlap
    Road road = Road::Read;
    int reads = 0, pairs = 0;               // molecules across: inside one read, or by their two mates
    int contrary = 0;                       // reads that leave an end and show something else
    int leftOnly = 0, rightOnly = 0;        // molecules that show the overlap from one side only
    int unsure = 0, spelled = 0;            // bases not settled; reads that spell the junction without a fault
    int differ = 0;                         // letters in which the two ends disagree over their overlap
    bool deadEnds = false;                  // two dead ends of the graph that overlap
    double expected = 0, expectedReads = 0;
    double shown = 0;                       // log10: reads against pairs, as this gap asks for
    double odds = 0, lengthOdds = 0;        // for the neighbour; for the sequence in between
    std::string open;                       // why it is not made; empty = made
    bool link = false;                      // not made, but the neighbour is proven and molecules cross
    bool first = false;                     // a link that goes before the gaps that the scaffolds have already
    bool bare = false;                      // TESSERACT_BARE_OVERLAP_OPEN: nothing but shared letters speaks for this text; it is not written and claims nothing
    int bridges = 0, distance = 0;          // pairs with a mate fixed on each side; how far apart the ends are by their lengths
    GapNote apart;                          // a link: what scaffolds.agp says of its gap; not `measured`: `distance` is all that is known
    Proof proof;
    double copyX = 1, copyY = 1;            // depth of the two contigs, in units of the usual
    double p = 0;                           // Road::Ends: how sure
    double way = -1, letter = -1;           // ... of the whole way through a shared piece, of the letters between two (endstate::Decision)
    std::vector<int> openAt;                // the contig is opened again before these of its bases() letters: which arm belongs to which is in doubt, their texts are not
    bool offReads = false;                  // ... and its open letters were read off reads at the ends (end_state.h): where none shows them in the joined text they are no letters
    bool made() const { return open.empty(); }
    int fromX() const { return lostX >= 0 ? lostX : gap < 0 ? -gap : 0; }
    int fromY() const { return lostY >= 0 ? lostY : gap < 0 ? -gap : 0; }
    int bases() const { return gap + fromX() + fromY(); }
};

struct Rates {                              // of this library
    long molecules = 0;
    long proper = 0;                        // pairs with both mates in one contig
    int medianInsert = 0, reach = 0, ends = 0, deadEnds = 0;
    double density = 0, depth = 0, readLength = 0;
    double falseRead = 0, falsePair = 0, pileUp = 0, contrary = 0;
    double seen = 0, twin = 0, twinShort = 0, twoWays = 0, shape = 4, thin = 1, holes = 0;
    int foreign = 0;                        // contigs too thin for any molecule of the culture
    long relatives = 0, relativesCrossed = 0;   // TESSERACT_RELATED_ENDS: dead ends that share letters and are not neighbours; those that a molecule crosses to
    long weaker = 0, weakerTwice = 0;       // ... ends that molecules cross to although another one has more; those with two or more
};

struct Answer {
    std::vector<Join> joins;                // every pair of ends with a candidate, made or not
    Rates rates;
    std::string idle;                       // why nothing was asked
};
// `finished` (may be empty): contigs that are whole molecules and are never joined. `depths` (may be empty): of the
// contigs, as the graph knows them; without them no contig counts as foreign.
Answer solve(const std::vector<std::string>& contigs, const std::vector<char>& finished, Graph graph,
             const PairSource& pairs, int threads, const std::vector<double>& depths = {});

// ---- the records -------------------------------------------------------------------------------------------

// What contigs.fasta, scaffolds.* and their side files are written from. All refer to each other by index.
struct Records {
    std::vector<EmitPiece>* pieces = nullptr;
    std::vector<std::string>* scaffolds = nullptr;
    std::vector<std::string>* tags = nullptr;           // replicon tag of every scaffold
    std::vector<double>* covs = nullptr;
    std::vector<GfaPath>* paths = nullptr;
    std::vector<size_t>* blocks = nullptr;              // file order: 0 chromosome, 1.. plasmid groups, then the rest
    std::vector<int>* phases = nullptr;                 // 0: keeps its place on the layout track, 1: ordered by length
    size_t groups = 0;                                  // number of plasmid groups
    p2::RecordStageResult* recordStage = nullptr;       // may be null
    std::vector<certainty::Site>* uncertain = nullptr;  // bases written as N, by scaffold
    std::vector<std::string>* judged = nullptr;         // the scaffolds those refer to
    const UnitigGraph* graph = nullptr;
    bool links = true;                      // false (--no-scaffold): no two contigs are tied with N, only joins are written
};

// The contigs as they would be written now, by their number; bases in doubt are N.
struct Written {
    std::vector<std::string> texts;
    std::vector<char> finished;             // whole molecules: a circle, the spike-in
    std::vector<double> depths;
};
Written written(const Records& r, int letters = certainty::kForSteps);      // letters: as certainty::applyMask() takes it
// The written pieces in the order of contigs.fasta: block by block as the scaffolds, the longest first; contigs laid out along a genome keep
// its order. A scaffold can hold a short contig before a long one, so this is not the order of the pieces. The rows of `stage` (may be null)
// are put into the same order. For the very end: every step before counts the contigs by their pieces.
std::vector<size_t> fileOrder(const std::vector<EmitPiece>& pieces, const std::vector<size_t>& blocks, const std::vector<int>& phases, p2::RecordStageResult* stage);
std::string withGroup(const std::string& tag, size_t group);   // "_plas_3..." with another number, any other tag as it is

struct Applied {
    size_t joins = 0, records = 0;          // joins written; contigs that hold them
    size_t closing = 0;                     // joins left out because they would close a circle
    size_t gapsClosed = 0, gapsCut = 0;     // scaffold gaps the joins fill; gaps they contradict
    size_t walks = 0;                       // joined contigs with a walk through the graph
    std::vector<std::string> editRows;      // for p2_edits.tsv, without the record name
    std::vector<size_t> editPieces;         // the piece each row belongs to
    size_t links = 0, linksLeft = 0;        // ends tied with N in a scaffold; those a scaffold or a join speaks for already
    struct Spot { size_t piece, at, length, join; bool weighed, turned; };   // weighed: Road::Ends, its text has a probability of its own; turned: written as its other strand
    std::vector<Spot> spots;                // where the bases of each join stand in its contig
    struct Letter { size_t piece, at; };
    std::vector<Letter> changed;            // letters written anew after joining
    std::vector<size_t> linked;             // the links that were written, by their number among the joins
    size_t renewed = 0, displaced = 0;      // Join::first: gaps between the same two contigs that got its length; gaps that gave way to one
    struct Moved { size_t piece = SIZE_MAX; int sign = 1; long shift = 0, from = 0, to = 0; };
    std::vector<Moved> moved;               // of every old piece: its base b, from <= b < to, is base sign * b + shift of the new piece
};
// Writes the made joins into the records, and the links as N between two contigs of one scaffold. `joins` count the written pieces (drop == 0) in order. Nothing is touched
// without a made join.
// A link takes ends that no join and no gap has. One with `first` yields to joins only: the gap that stood at its end gives way, and its
// length is reckoned from the end of the contig, over bases that the trim took from there and the scaffold still shows. It is left out
// where a piece that is not written stands behind the end: that piece would be lost.
Applied apply(const std::vector<Join>& joins, Records& r);
// The rows of the edit table that `before` holds ("feature, operation, start, end, bases" of a contig), where their letters stand now. `moved`:
// for every old piece the new ones that hold parts of it. A row none of whose letters are left goes.
void follow(Applied& before, const std::vector<std::vector<Applied::Moved>>& moved);
// These rows as p2_edits.tsv has them, behind the names of their records. For the very end, when the records have their names. A record that a later step
// left out (EmitPiece::drop: another one holds its letters) has none, and no row.
std::vector<std::string> editRows(const Applied& a, const std::vector<EmitPiece>& pieces);

// The bases near the joins, judged once more on the joined text by base_certainty: `fresh` replaces what was known
// within `near` of every join. Returns the joins whose own bases fail: one that no read covers, or two and more in doubt
// where the usual share of doubt near contig ends gives as many less than once in kLossRatio. Then nothing is changed.
// The solver for ends has weighed its text with the number of its molecules, and says itself which letters are open: against its joins
// count the letters alone that the reads contradict (Action::Mask) or that no read covers.
struct Review { int rounds = 0; size_t refused = 0, sites = 0, masked = 0; std::string idle; size_t asked = 0, open = 0, agreed = 0, kept = 0; };
// In the zones `fresh` replaces what was known of the bases. One that the reads across a join did not settle (best == 'N') stays open.
struct Zone { size_t from, to; };
using Zones = std::map<size_t, std::vector<Zone>>;            // by scaffold
// `ask` (TESSERACT_JOIN_LETTERS): such a letter is asked of all reads like every other one. A join has it from the two texts that lead through
// the gap, or from the few reads that cross it; on the joined text all reads of the place lie over it. It stays open where they leave it in
// doubt, or where none covers it (Review::open, of Review::asked). With small letters 2 a placeholder is asked in any case, and stays known as one:
// a letter that nobody read must not come to be shown because the record holds an A there.
bool joinLetters();
// TESSERACT_LAYER_AGREED: of the letters that a join leaves open, those on which two molecules or more agree are written, whatever letter it is (without
// it only one that the join had guessed right); one molecule alone does not close a place that no letter was known for. Writes them into the
// records and returns `fresh` without them.
bool agreedLetters();
std::vector<certainty::Site> answered(const Zones& zones, std::vector<certainty::Site> fresh, Records& r, Review& v);
void renew(const Zones& zones, const std::vector<certainty::Site>& fresh, std::vector<certainty::Site>& uncertain, Review& v, bool ask = false);
std::vector<size_t> review(const Applied& done, Records& r, const std::vector<certainty::Site>& fresh, int near, double usual, Review& v);
// The zones in which review() looks at `fresh`: nothing else of a judgement of all letters has to be kept. As certainty::run() takes them.
Zones around(const Applied& done, const Records& r, int near);
std::vector<certainty::Stretch> stretchesOf(const Zones& zones);

// The parts of the stage. ask: the pairs of `libraries` as sequenced, and what they say about the contigs. carry: writes the joins,
// and judges the joined text (review) until none is refused; a join that fails becomes a link. `reach`: length of a molecule. `edit` may
// change letters of the joined contigs before they are judged, and lists them in `changed`.
Answer ask(const Records& r, const Written& now, const std::vector<certainty::Library>& libraries, int threads);
Applied carry(std::vector<Join>& joins, Records& r, const std::vector<certainty::Library>& libraries, int threads, int reach, Review& v,
              const std::function<void(Applied&)>& edit = {});
std::vector<int> lengthsOf(const Written& now);
void log(const Answer& a, const std::vector<int>& lengths, const Applied& done, int mode, double seconds);

// The whole stage: asks, logs, and in mode 1 writes the joins.
Applied run(Records& r, const std::vector<certainty::Library>& libraries, int threads, int mode);

}  // namespace oneplace
}  // namespace ts
