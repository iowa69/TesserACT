// All evidence at one place: one probability for "these two contig ends are neighbours at this distance".
//
// Asked wherever two ends (or two halves of a place inside a contig) are held together by one or two reads, by
// a read pair, or by nothing but a pair. The answer is the odds of "neighbours at gap g" against "not
// neighbours", from four kinds of evidence, and every rate in it is taken from the sample (Sample, State):
//
//   LETTERS  the two end texts share `shared` letters at this gap, `differ` of them differ. Not weighed against
//            chance alone: a repeat or a sister strain shares letters as well as a neighbour does. The
//            candidates are sorted into cells (length class from the sample's own quantiles x exact / differing
//            as reading errors do / differing more) and the share of true ones in each cell is the fixed point
//            of the model on this sample: the pairs teach the letters. A few letters that were only looked at
//            because a pair pointed there are weighed against decoys (how often so many letters meet between
//            ends that do not belong together).
//   PAIRS    a read x letters before end a whose mate stands y letters behind end b is one molecule of
//            x + y + g letters: f(x + y + g), f = the library's own lengths. Against it a false pair; how many
//            pairs of ends are joined by false pairs is counted on pairs that no molecule can make. A false
//            pair falls on two ends in proportion to the reads they have; further pairs at a false place cost
//            the pile-up share seen there.
//   AWAY     a read whose mate should stand in the partner (share beta of the fragment lengths) and stands
//            elsewhere or nowhere: 1 - beta * (1 - eps), eps = the share of such strays at the joins the model
//            believes. One stray pair is one such factor and never a veto; the same term says "the pairs should
//            cross and do not".
//   FIT      how the two reads of a linking pair lie on their contigs (cut, letters differing): how much more
//            often true pairs show this fit than the pairs no molecule can make.
//   STRETCH  a molecule proves the partner only as far as its letters reach. If the last r letters of a contig
//            stand at a second place as well, a molecule from there fits the contig on up to r letters, fits the
//            true partner of that place beyond the end, and has the length of a molecule: no letter and no
//            distance tells it from one of the contig's own. So the best-held molecule of a pair of ends is one
//            witness, limited by the odds that a stretch of so many letters is shared at an end, however exactly
//            everything fits. The reads show these odds without the truth: a read from the second place that
//            begins before the stretch is cut inside the contig where the stretch begins (Sample::stranger).
//   KINDS    of a pair of ends: behind both the graph has no way on (dead ends), behind one, behind none. Asked with Counts::deadEnd. A hole
//            leaves two dead ends, a fork none, so neighbours whose letters do not meet are not spread evenly over all pairs of ends: they
//            are counted for each kind, and so are false pairs. Both lean on all kinds together: more neighbours than an even spread foretells
//            count only as far as the price allows (the lower bound of the count, without the pair that is asked), and false pairs only where
//            they are more than the model states: a sample with two or three dead ends is judged as before.
//   RIVALS   every other partner and every other distance of either end stands in the denominator:
//            p = w / (w + S + (1 + Ra)(1 + Rb)).
//
// One number is given: a wrong join costs a hundred open ends, so a join is made at p >= 100 / 101.
// Letters are never invented: mergeOverlap() writes N wherever the two texts differ.
//
// No reference, no other assembler, no library beyond the standard one. Laboratory version and the numbers
// behind it: the design notes.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace ts {
namespace evidence {

// The one number that is given: what a wrong join costs, counted in ends left open. 100 is the price of the normal assembly, and the
// certainty every count learned from the sample is held to. The caller may state another price for the decision alone
// (Counts::price): a join or a link is made when it is right `price` times for each time it is wrong, as the model counts. A lower
// price is the bold mode: more joins, more wrong ones among them. The model, its learning and every p are the same at every price.
constexpr double kPrice = 100.0;
inline double sure(double price = kPrice) { return price / (1.0 + price); }
inline bool accept(double p, double price = kPrice) { return p >= sure(price); }

// Fit of a read on its contig: 0 = cut by an end of the contig (it hangs over) or by no more letters than a misreading explains,
// 6 = cut inside (its fitting letters stop where the contig goes on: a molecule of another place that shares only a part),
// 5 = it lies as well at another place, else 1 + min(differing letters, 3).
constexpr int kFits = 7;
constexpr int kKinds = 3;                              // kinds of a pair of ends: how many of the two are dead ends
int fitBucket(bool cut, int differing, bool severalPlaces = false, bool inside = false);

// Smallest m with P(Binomial(n, e) <= m) >= level.
int binomialLimit(int n, double e, double level);

// The smallest mean of a Poisson count that shows n or more events with a chance of 1 - level; 0 for n = 0. A count that is a sum of
// probabilities lies between two whole numbers, and so does its smallest mean.
double poissonLeast(double n, double level);

// What the sample says about itself, counted once (no truth in it).
struct Counts {
    double price = kPrice;                             // what a wrong join costs in open ends, for the decision (Sample::price)
    std::vector<std::uint64_t> fragments;              // fragment lengths where there was room for every length
    int readLength = 0;                                // the longest overlap two end texts can show
    int seed = 12;                                     // shortest overlap the caller's search finds without a pair
    std::size_t ends = 0;                              // contig ends in the sample (2 per contig)
    std::vector<int> outX;                             // every read within reach that looks out of an end: letters
                                                       // from its first letter to that end
    std::vector<double> readsOfEnd;                    // per end: such reads whose mate is not properly inside
    struct Link { int a, b, x, y, fitA, fitB; };       // a pair with one mate at end a (x before it) and one at b
    std::vector<Link> links;
    std::array<double, kFits> fitInside{};             // fit of the reads near ends whose mate is properly inside
    double deepReads = 0, deepStrays = 0;              // reads deep inside long contigs; of them: mate not proper
    double lettersCompared = 0, lettersDiffering = 0;  // in overlaps the search found and a pair confirms
    std::array<double, 4> composition{};               // A C G T at the ends
    std::vector<double> decoyHits;                     // [o] = decoy end pairs whose texts meet in exactly o letters
    double decoyTried = 0;
    std::vector<int> overlapLengths;                   // shared letters of every overlap the search found
    // Overlaps without a differing letter between two dead ends, by their letters L. exactPairs[L]: pairs of dead ends whose texts
    // meet in exactly L letters. exactFalse[L]: the false ones among them that the sample foretells: how often the tip of a dead
    // end stands inside another contig, behind the end text of one of its dead ends and within the reach of a molecule (a made-up
    // end whose true partner is known, the contig itself: chance and relatives together), times the dead ends.
    std::vector<double> exactPairs, exactFalse;
    std::vector<double> exactUnit;                     // [L]: false ones that one more made-up end with a tip in it would add
    // Reads that lie at one place and hang over an end that is asked. hangClean[u]: they fit the contig from their
    // first letter and hold u letters of it. hangCut[r]: they are cut inside the contig as well, r letters before
    // its end. `misread`: so few letters cut off or hanging over are not told from a misreading. lengths[n]: the
    // reads near the ends that have n letters.
    std::vector<double> hangClean, hangCut, lengths;
    int misread = 0;
    std::vector<char> deadEnd;                         // per end that `links` name: 1 = the graph has no way on behind it, 0 = it has, 2 = not
                                                       // asked. Empty = the ends are not told apart
};

struct Sample {
    double price = kPrice;                             // the caller's price, for accept(p, price) alone
    std::vector<double> pdf, logPdf, tail;             // fragment lengths; tail[f] = P(length >= f)
    int reach = 0;                                     // one fragment in 2 * price is longer
    int minGap = 0;                                    // -readLength
    int seed = 12;
    double ends = 0, readsSum = 0;
    std::vector<double> readsOfEnd;
    std::vector<double> falseSpan;                     // x + y of a false pair
    int impossible = 0;                                // x + y beyond this: no molecule, even at the largest overlap
    double falseEnds = 0.5;                            // pairs of ends joined by false pairs
    double impossibleEnds = 0;                         // of them seen
    double pileUp = 0.5;                               // one more pair at a false place
    double straysInside = 0;                           // floor of eps
    int anchor = 1;                                    // letters a mate needs in the partner
    double letterError = 0.01;                         // letters differing in true overlaps
    double chanceSame = 0.25;                          // two letters agree by chance
    std::vector<double> chance;                        // [o], o < seed: o letters meet between unrelated ends
    std::array<double, kFits> fit{};                   // log (true / false) per fit bucket
    std::vector<double> lengthEdges;                   // classes of the overlaps the search finds (its own quantiles)
    std::vector<double> exactOdds;                     // [L]: true : false among the overlaps of dead ends without a differing
                                                       // letter, as the sample counts them (Counts::exactPairs); 0 = not counted,
                                                       // or the graph sees overlaps of this length (exactSight and longer)
    int exactSight = 0;                                // the length from which on such overlaps are rare: every length from there on
                                                       // has fewer than every shorter one, which the order of the counts alone does
                                                       // not do by chance at the price. Two dead ends that share so many letters
                                                       // were parted by the graph, not by a thin place. 0 = no such length
    std::vector<double> stranger;                      // [u]: odds that a read holding u letters of an end comes from a
                                                       // second place that shares them; 0 beyond `strangerShown`
    int strangerShown = 0;                             // the longest shared stretch that a read can show so
    double strangerSeen = 0;                           // reads that showed one
    // KINDS; pairsOfKind is 0 everywhere where the ends are not told apart
    std::vector<char> deadEnd;                         // Counts::deadEnd
    std::array<double, kKinds> pairsOfKind{};          // pairs of ends
    std::array<double, kKinds> falseSeen{}, falseForetold{};      // pairs of ends with a pair that no molecule can make; what the reads at the ends foretell of them
    std::array<double, kKinds> falseOdds{{1, 1, 1}};   // false pairs of this kind against the forecast, as the model takes them
    bool byKind() const { return !deadEnd.empty(); }
    int kindOf(int a, int b) const;                    // 0 where the ends are not told apart
    double exactPrice() const { return byKind() ? price : kPrice; }          // odds from which exactOdds stand for themselves
    int cells() const { return 1 + 3 * (static_cast<int>(lengthEdges.size()) + 1); }
    double tailAt(long long f) const;                  // 1 for f <= 0
};

Sample learnSample(const Counts& c);

// fit = Sample::fit of both reads, added. holdX (holdY): the letters between the read's innermost fitting letter
// and the end, so many letters a stretch must have to hold this read; -1 = not known (the read is cut before the
// end, or the caller does not say). hangX (hangY): letters of the read beyond the end, fitting up to it.
struct Pair { int x = 0, y = 0; double fit = 0; int holdX = -1, holdY = -1, hangX = 0, hangY = 0; };

// One candidate geometry of one pair of ends. Several candidates may name the same two ends.
struct Candidate {
    int a = -1, b = -1;                                // ends as in the engine: 2 * contig + side; a < b or not, but
                                                       // the same order for every candidate of one pair
    bool gapKnown = false;                             // the letters meet: gap = -(letters that overlap)
    int gap = 0;                                       // letters between the untrimmed contig ends
    int shared = 0, differ = 0;                        // letters compared at this gap (N not counted), differing
    int beyond = 0;                                    // letters the reads show beyond both ends together (the texts
                                                       // that were compared are that much longer than the contigs)
    std::vector<Pair> pairs;                           // pairs with a mate at each end (the same list for every
                                                       // candidate of the two ends)
    std::vector<int> awayA, awayB;                     // x of the reads at a (b) whose mate is neither inside nor in
                                                       // the partner (elsewhere or nowhere)
    int lengthA = 0, lengthB = 0;                      // contig lengths: a molecule may pass over a short partner
    bool behind = false;                               // the ends see each other over a short contig between them,
                                                       // or the two contigs are twins: no rival, no join
    int array = -1;                                    // >= 0: candidates of the two ends whose distances a tandem
                                                       // array cannot tell apart share this number
    bool exact = false;                                // both ends dead, no differing and no unknown letter in the overlap
    int echo = 0;                                      // other distances that fit the letters as well: end texts in which the shared
                                                       // letters stand a second time, and overlaps longer than the end texts show
                                                       // (a unit of a tandem more). Each is a rival of the same weight
    bool little = false;                               // the shared letters lie over themselves when shifted (one letter many times,
                                                       // a short unit): they fit at another distance as well, and any other tail of
                                                       // their kind: no join, and as letters they do not speak for the partner
    int otherA = 0, otherB = 0;                        // third ends that show the same letters: other partners for a (the shared
                                                       // letters stand there as in b, or the end is a second copy of b's text cut
                                                       // short) and for b. Each is a rival with the weight of the letters alone: a
                                                       // pair across can still say which partner it is
    double misread = 0;                                // log odds of "one place, the differing letters are misreadings" against "two
                                                       // copies that differ there", from what the molecules show at each letter (few
                                                       // or poor molecules behind one of two differing letters: a misreading; several
                                                       // good ones behind both, or none that lies here alone: two copies). Counted
                                                       // where it is below 0: at a thin place every letter is poor, so poor letters
                                                       // are no proof of one place
    // answer
    double logOdds = 0;                                // against "not neighbours", rivals not yet counted
    double gapMean = 0, gapSd = 0;                     // for gapKnown == false: where the pairs put the distance
    double p = 0;                                      // neighbours at this distance, nothing else at either end
    double pPair = 0;                                  // neighbours at any of the candidate distances
    // for the fixed point
    int cell = 0; double letters = 0, strays = 0, should = 0;
};

// The part of the model that is the fixed point on this sample.
struct State {
    std::vector<double> T, F;                          // per cell of the letters: true, false (T[0]: neighbours
                                                       // whose letters do not meet)
    std::vector<double> Tq, Fq;                        // the same among the candidates without a verdict of their own
                                                       // (Candidate::misread below 0, little, otherA, otherB): what
                                                       // such a verdict takes away must not weigh on the others of
                                                       // the kind. Empty: T and F stand for all
    std::array<double, kKinds> near{};                 // with KINDS: T[0] for each kind
    std::vector<double> psi;                           // distances of the neighbours whose letters do not meet,
                                                       // index gap - minGap
    double eps = 0;                                    // strays at true joins
    double share = 0.3;                                // ends with a neighbour in sight
    double falseEnds = 0.5;
    double rho = 0;                                    // false overlaps that carry a pair
};

// Odds (stranger : own) of a molecule whose letters reach `hold` letters into a contig from its end; 0 = the reads
// cannot show a stretch of that length, the other evidence stands alone.
double strangerOdds(const Sample& s, int hold);

// Cell of the letters: 0 = not found by the search; else 1 + 3 * length class + (0 exact, 1 as errors, 2 more).
int letterCell(const Sample& s, int shared, int differ);

// log odds of the pairs and of the reads that should cross, at gap g. `relative`: a false partner would share
// letters with the true one (the two ends have an overlap that the search found).
double pairLogOdds(const Sample& s, const State& st, const Candidate& c, int g, bool relative,
                   double* strays = nullptr, double* should = nullptr);

// logOdds, gapMean, gapSd of every candidate (tandem arrays included), then p and pPair with all rivals.
// `verdicts`: with what is known about single candidates beyond their kind: the letters that differ (misread), the letters that lie over
// themselves (little), third ends with the same letters (otherA, otherB).
// The answers do not depend on `threads`.
void weigh(const Sample& s, const State& st, std::vector<Candidate>& c, bool verdicts = true, int threads = 1);
void posteriors(std::vector<Candidate>& c, bool verdicts = true);

// The fixed point, and the answers at it. The candidates of the whole sample go in at once.
State fit(const Sample& s, std::vector<Candidate>& c, int rounds = 12, int threads = 1);

// Two distances of one pair of ends that a tandem array cannot tell apart: the end text of a (read outwards,
// its last letter last) lies on itself when moved by the difference of the two overlaps.
bool sameArray(const Sample& s, const std::string& endText, int overlap1, int overlap2);

// Two contigs that are copies of each other (two branches of a variant, a repeat written twice): the end of b's
// contig that is NOT b reads outwards like a. A read that lies on one lies as well on the other, so a pair between
// them says nothing: the caller sets Candidate::behind (no join, no rival). Both texts read outwards, last letter last.
bool twins(const Sample& s, const std::string& outA, const std::string& outOtherEndOfB);

// The letters of an overlap, written once: a letter where both texts agree, N where they differ or one is N.
// `endA` read outwards (last letter last), `startB` read inwards (first letter first).
std::string mergeOverlap(const std::string& endA, const std::string& startB, int overlap);

}  // namespace evidence
}  // namespace ts
