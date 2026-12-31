// TESSERACT_DEPTH_FLOOR (0 = off, 1 = log only, 2 = act; --meta alone): the depth of one molecule, carried along a way.
//
// Several strains share a piece of the graph. Where three or more of them run through it, no pairing of all its arms exists, and the steps that ask
// for one leave it open. One way through it can be sure all the same. Of what comes in by our arm, only so much can leave by the other arms as they are
// deep; the rest goes on with us. So the depth of our arm, less all that leaves the way at its forks, is a floor: that much must run through
// the WHOLE way, whoever shares its pieces and however long they are. No read has to reach across. Read from the other end it is the depth of the
// last piece less all that joins the way. Both are the same number when nothing is lost (the "excess flow" of a path: a walk is in every way to read the
// depths as molecules exactly when it is above 0; Khan and others, RECOMB 2022). tests/test_depth_floor.cpp counts out small graphs.
//
// What it does not say. That ONE molecule runs through the way, not that every genome with the first piece does. A genome that holds a piece twice
// passes it twice; its two passes count like two strains, and the floor is above 0 only where one pass is deeper than all the others can fill. A piece whose
// arm out leads back in is not asked: how often the ring is run is no question of depths that a floor could answer.
//
// The depths are measured, so the floor has a doubt. Every depth is an unknown of its own; the sums are kept as sums, so that what is
// added and taken away again cancels, and the doubt is that of the whole expression. How uneven the depths of this sample are, and how often a fork does not
// add up (a molecule ends there, or its arm was lost), is learned at the forks where the answer is known: a piece whose arms lead from nowhere
// else is as deep as they are together. A lost arm makes one of the two readings too high and never the other, so where they
// differ by more than chance the lower one counts.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace ts {
class UnitigGraph;
namespace depthfloor {

using Piece = uint32_t;                    // unitig << 1, + 1 when it is read backwards

// One measured depth: reads at a letter, the letters (words) it was counted over, and how many words in a row one read gives.
struct Depth { double at = 0, words = 0; };

struct Graph {
    struct Step { Piece to = 0; uint32_t link = 0; };
    int shared = 0;                        // letters that neighbours share: k - 1
    double run = 52;                       // words that a read holds in a row
    std::vector<uint32_t> letters;         // of every unitig
    std::vector<uint64_t> first;           // ways out of piece x: steps[first[x]] .. steps[first[x + 1]]
    std::vector<Step> steps;
    std::vector<Depth> depth;              // two for a unitig, at its first and at its last letters
    std::vector<uint8_t> one;              // the two are one measurement: the unitig is short
    std::vector<Depth> across;             // by link: molecules that hold the words on both sides; words 0: not counted

    size_t ways(Piece x) const { return static_cast<size_t>(first[x + 1] - first[x]); }
    const Step* begin(Piece x) const { return steps.data() + first[x]; }
    const Step* end(Piece x) const { return steps.data() + first[x + 1]; }
    // Its link from x to y, or null.
    const Step* step(Piece x, Piece y) const;
    size_t bytes() const;
};
// From (from, to) pairs in any order, each link once or from both sides.
void linkUp(Graph& g, std::vector<std::pair<Piece, Piece>> links);

struct Noise {
    size_t forks = 0;                      // that it was learned from
    double scale = 1;                      // of the variance that counting alone gives
    double uneven = 0;                     // squared relative spread of the depth between neighbours
    double odd = 0.05;                     // forks that do not add up
};
constexpr size_t kEnough = 30;             // forks; with fewer nothing is asked
Noise learn(const Graph& g, int threads);

double variance(const Graph& g, const Depth& d, const Noise& n);

// The molecule of a contig at one of its pieces: how much of the depth there is not known to be its own.
struct Strangers { double at = 0, var = 0; };

struct Floor {
    double at = 0, sigma = 0;              // the best reading of both
    double leaving = 0, joining = 0;       // first piece less what leaves, last piece less what joins
    double wrong = 1;                      // chance that nothing runs through the whole way; before Odds: the tail of the measurement alone
    size_t forks = 0;                      // places where something leaves or joins
    std::vector<std::pair<float, float>> cases;            // (weight, floor in units of its doubt) of every case that is no matter of certainty
    double lost = 0;                       // weight of the cases without any floor
};
// `way`: pieces from one whose depth is ours but for the strangers to another.
Floor floorOf(const Graph& g, const Noise& n, const std::vector<Piece>& way, const Strangers& before = {}, const Strangers& behind = {});

// Where two strains of the same depth cross, the floor of the false pairing is exactly 0, and one in 160 of those is measured at 2.5 times its doubt or more.
// How many such ways there are in this sample, beside those that hold a molecule, their own floors tell: some of them lie around 0 as a bell does,
// the others anywhere above. (Empirical odds with a mass at 0 and unimodal rest; the idea is from Stephens, Biostatistics 2017.)
struct Odds {
    double none = 1;                       // share of ways without a molecule among all with a floor above 0
    std::vector<std::pair<double, double>> some;           // (share, up to): a true floor anywhere from 0 to so many times its doubt
    size_t ways = 0;                       // that it was learned from
    double nothing(double z) const;        // chance that a way measured at z holds no molecule
};
Odds learnOdds(std::vector<double> floors);
double wrongOf(const Floor& f, const Odds& o);

struct Walk {                              // a contig; where two neighbours have no link, other evidence has put them side by side
    std::vector<Piece> pieces;
    size_t letters = 0;
};

struct Join {
    uint32_t a = 0, b = 0;                 // contigs
    uint8_t aEnd = 1, bEnd = 0;            // which end of each: 0 = its first piece
    std::vector<Piece> between;            // read from a to b
    size_t held = 0;                       // pieces at the end of b that a holds already; `between` is empty then
    std::vector<Piece> way;                // the whole way that the floor was carried along, from the last piece that is a's alone to the first that is b's
    Floor floor;
};

// The chance that a floor stands on a branch that the graph has lost: see hole_law.h.
struct HoleLaw {
    bool learned = false;                  // false: not asked, wrong() is 0
    double size = 0;                       // no less than this in 19 of 20 samples; what is used
    double likely = 0, found = 0, silent = 0;              // the best guess; false ways found; ways without a pair
    size_t places = 0;
    double run = 52, branch = 99;
    double wrong(double floor, double sigma) const;
};
// A way over shared pieces from one piece to another, asked as if no contig were known. gap: letters from the start of a to the start of b.
struct Place { Piece a = 0, b = 0; size_t gap = 0; double floor = 0, sigma = 0; };
// The best way out of every end, where it is the best one of the other end as well. most: ends that are asked, spread over the graph; where there are more places than `keep`, so many of them.
std::vector<Place> placesToLearn(const Graph& g, const Noise& n, size_t most, size_t keep, int threads);

struct Settings {
    double wrong = 0.02;                   // the most: 1 / (1 + right joins that one wrong join costs)
    size_t farthest = 5000, pieces = 60, looks = 4000;     // letters and pieces of a way, ways looked at from one end
    HoleLaw holes;
    // What a contig has lost of its own strains along its way counts against the floor at its end. share: at a fork inside a contig, how much of what may have gone
    // on with us did so, from what surely did (0) to all (1); of the sample (hole_law.h). -1: at such forks all went on, and a rise of the depth counts from 2 sigma.
    double share = -1;
    int back = 1;                          // contigs on either side of a join that the floor has to hold through, too, when they were joined here. On drawn mixtures 80 of 1,279 contigs
                                           // between two joins were chimeras with 0, 1 of 431 with 1; through two such contigs in a row then none of 185
};

struct Stats {
    size_t ends = 0;                       // of contigs that are more than a short shared piece; every one of them is one of these:
    size_t met = 0, cut = 0, other = 0, loop = 0, far = 0, open = 0, noWay = 0;       // reached another end; too many ways; the contig there comes from elsewhere; a ring; nothing near; a fork without a floor; the graph ends
    size_t candidates = 0, weak = 0, taken = 0, chain = 0, joins = 0, forks = 0;      // ways from end to end, and why they were not taken: above the bar; the end has a deeper neighbour; not through the contigs beside it
    double bar = 0, seconds = 0;
    Noise noise;
    Odds odds;
};
std::vector<Join> joins(const Graph& g, const Noise& n, const std::vector<Walk>& contigs, const Settings& s, int threads, Stats& st);

// ---- floor_depths.cpp: the depths, from the reads alone ----
// The k-mer count of a graph piece holds the contigs that were carried from word length to word length, at a fixed weight, once or several times: two to six
// reads too many, another number at every piece (1 GB sample: 3 in the middle). A floor is a difference of depths and would be off by as much. So the words of
// the pieces that have a neighbour are counted again, near their ends, without them. A word that stands at two places of the graph is left out: whose reads
// those are, nobody knows.
Graph fromUnitigs(const UnitigGraph& g);
struct Counted { size_t windows = 0, words = 0, blind = 0, links = 0; double run = 0, seconds = 0; };     // run 0: the reads could not be read, or hold no word
// Calls take(read, worker) for every read, from up to `threads` workers; false when a file cannot be read.
using Reads = std::function<bool(const std::function<void(const std::string&, int)>& take)>;
// run: words of the graph's length that a usual read holds.
double roomFor(const UnitigGraph& g, double run);        // bytes that count() will take at most, beside what the reading takes
Counted count(Graph& f, const UnitigGraph& g, const Reads& reads, double run, int threads);

}  // namespace depthfloor
}  // namespace ts
