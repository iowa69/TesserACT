// OV (TESSERACT_TIP_OVERLAP, default 0): two dead ends whose tips overlap but disagree.
//
// Where the reads thin out, the last bases of a dead end are spelled by the few reads that reach
// it, and those are the reads most likely to be wrong there. Two dead ends that face each other
// can then run past one another: the last L bases of one are the first L bases of the other,
// except at one to three positions where one of the two tips carries a read error. No closer
// takes them: the exact-overlap closer sheds at most three tip bases, and the dropout bridge
// drops every anchor that the graph holds twice, which is every anchor inside the overlap.
//
// This stage runs once, on the final-rung graph, after the dropout bridge and before the
// resolver, on dead ends that nothing has linked or scaffolded.
//
// Graph conditions (no read is looked at before all of them hold):
//   - both ends are dead ends of two different unitigs, each long enough to keep its far end;
//   - the tips overlap by kMinOverlap..2(k - 1) bases with 1..allowedDiff(overlap) differing
//     bases, at exactly one offset (a tandem motif offers several);
//   - each end is the other's only partner (any other end it overlaps within the same bar,
//     exactly or not, is a second candidate);
//   - no other place of the graph holds the overlap within the same bar (a near-identical
//     repeat copy), and the overlap is not low-complexity.
//
// Read evidence. H1: the two ends are one locus and each differing position has one true base;
// the other tip's base there is an error. H0: the overlap is a diverged repeat with two copies,
// the two tips being one copy each; then the reads support both versions, EACH WITH ITS OWN
// FLANK: a read that carries tip A's bases comes out of tip A's flank, and a read that carries
// tip B's bases runs into tip B's.
//   layout   kReach bases of tip A's unitig, the overlap, kReach bases of tip B's unitig (less
//            where a unitig is shorter). Reads are laid on it by exact anchor words, through the
//            corrector's mask as the dropout bridge reads: words of the two flanks that the graph
//            holds once, and words inside the overlap that it holds twice, once in each tip (the
//            words the dropout bridge drops; they place the reads that end inside the overlap).
//   pileup   every read so placed, per differing position: tip A's base, tip B's, another.
//   votes    fragments (both mates together) that hold a word of tip A's flank, of tip B's, or
//            of both, with at most kMaxReadMismatch mismatches over the overlap and one anchor
//            length beyond it, and what they show at each differing position (mates that
//            disagree cast no vote there). Two mates count as one fragment only when their span
//            is one the library shows. A read reaches a flank only when it agrees with the
//            layout over all of its placed length within the same bar: a read of another copy
//            that shares the first bases of a flank and then leaves it reaches no flank.
// What separates the hypotheses is whether the base depends on the flank. The votes of one
// position make two rows: the fragments that reach tip A's flank and those that reach tip B's
// (a fragment that reaches both is counted in the row where what it shows contradicts two
// copies).
//   H0       the row of tip A's flank shows tip A's base and the row of tip B's flank shows
//            tip B's, each row with an error rate of its own;
//   H1(x)    both rows show the one true base x, with one error rate.
// No error rate is assumed: each is unknown between the library's measured rate (mismatches per
// base of the fragments across the control windows) and 1/2, and is integrated out. So a
// position where one tip's base is a systematic error in a third of the reads, and a repeat whose
// second version is thin, are both weighed for what the counts say. Prior 1/2 on H0 and 1/4 on
// each base. Two copies show their pattern at every differing position, so one position that
// excludes them is enough; the bar is alpha / (number of positions), alpha = 1/101 (a wrong join
// weighs 100 missed joins). With nothing else seen, seven fragments that carry one tip's base
// into the other tip's flank exclude two copies; six do beside ten that show the same base with
// its own flank; every fragment that shows the flank's own tip base takes more than one back.
// The bases are a separate question, asked of more reads: at each differing position the joined
// sequence takes the base most of the fragments placed on it show (the pileup: every read an
// anchor places, two mates on one position counted once; not only the linked fragments). How
// sure that base is, with the position's error rate unknown between the library's and 1/2, is
// its posterior; a join writes the bases into the middle of a contig, so the chances of a wrong
// base, added over the positions, must be within alpha too. A tie, a third base as common as the
// commoner of the two or a thin majority leave the pair open, and so does a position where the
// fragments that exclude two copies show the base the pileup did not choose.
// Two versions in like numbers are two versions, whatever the flanks say (two copies of a repeat
// longer than the layout share both flanks): where the two bases of a position split as two
// copies of one abundance do (the test the depths of the two ends pass, Beta(shape, shape) at
// kFitP), the pair stays open. A repeat of that kind whose second version is rare beside the
// first cannot be told from one locus with a systematic error by any read within reach; it is
// then written once, with its commoner version, between flanks that both copies share: what the
// graph does with every bubble of a repeat, and no flank is joined to a foreign one.
//
// Two copies with the SAME base. An exact repeat with a read error in one tip shows the true base
// beside both flanks as well: the fragments of copy 1 reach tip A's flank, those of copy 2 tip B's,
// and none reaches both. Only a fragment that reaches both flanks speaks against that. Counted at
// the junction and, with the same overlap, at every control window: the fragments that reach both
// flanks (S), and the reads that lie in one flank, face the other and are close enough for a mate at
// the library's median fragment length to reach it, whose fragment does not (U).
//   H0'      two copies: a fragment reaches the foreign flank only as a chimera, at no more than the
//            library's rate (pairs whose mates lie on two control windows of different unitigs, an
//            upper bound over what the windows can show);
//   H1       one locus: S of S + U as at the control windows (beta-binomial, by moments).
// Refused unless P(H0') <= alpha at even odds, with at least kMinSpanning such fragments (chimeras
// that form inside a shared sequence are not in the library's rate), and refused when S is lower
// than kFitP of what the control windows would show.
//
// A second version in the flanks. A word of a flank that the graph holds once may still be shared
// by two copies in the genome (the other copy's flank is not assembled). The fragments of one
// copy then reach "the other tip's flank" through the shared part. Where the shared part goes on
// past the layout the join only writes what the graph already holds, one unitig for both copies.
// Where the other copy leaves inside the layout, it shows in the reads: every read an anchor
// places is piled up on its layout, and a column is a variant column when at least two reads
// differ from the layout there and a second copy of common abundance (its share Beta(shape,
// shape)) explains them better, by the odds 1 / alpha, than the library's errors. The number of
// variant columns of a junction is set against the control windows': a junction with more than
// the library shows kFitP of the time is refused.
//
// Library calibration, on up to kControlSlots windows that do not overlap, spread over every
// unitig long enough whatever its depth, each laid out like a junction:
//   error    mismatches per base, inside the stretch, of the fragments that cross a window;
//   columns  mismatches per base of every read placed on a window (the variant columns' null);
//   shape    the dispersion of the fragments across a window around what the window's own unitig
//            depth predicts (negative binomial, by moments);
//   span     the fragment lengths the library shows (kFitP on either side is cut), from every pair
//            placed on the first half of a window, whatever it crosses: a length measured only on
//            fragments that cross a whole window leaves the short ones out;
//   depth    the spread of the read counts of neighbouring windows of one unitig.
// Fewer than kMinControls windows, or no fragment across any: nothing is joined.
//
// Abundance. No depth band and no genome-wide depth decide eligibility: a dead end of a plasmid
// at 100 times the chromosome's depth and one at 0.3 times are candidates alike. The two ends must
// have one common abundance (the split of their own unitig depths, against Beta(shape, shape) and,
// where neighbouring windows calibrate it, against the depth spread at the unitigs' own lengths),
// and the evidence is counted at the junction itself. What the depth changes is the number of
// fragments: a junction read 0.3 times as deep as the rest rarely has the six to eight that
// exclude two copies and stays open; at 1, 10 and 100 times it is decided; two versions with
// their own flanks are refused at every depth. Mates that overlap each other and mates far apart
// vote alike: one read that holds a differing position and a flank word, or one mate across the
// position and the other in a flank.
#pragma once

#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

#include "dropout_single.h"

namespace ts {
class UnitigGraph;
class SequenceStore;

namespace tipov {

constexpr int kA = 31;                    // anchor word: one 64-bit word, as the dropout bridge's
constexpr int kMinOverlap = 60;           // the dropout bridge's terminal window: below it that stage applies
constexpr int kMaxDiff = 3;               // differing bases an overlap may have, at most
constexpr int kPerDiff = 40;              // ... and at most 1 + overlap / kPerDiff (the gap filler's overlap bar)
constexpr int kSeed = 12;                 // exact seed of the overlap and near-copy searches
constexpr int kMaxReadMismatch = 2;       // mismatches of a voting read over the overlap and its two anchors (dropout bridge)
constexpr int kMinSpanning = 2;           // fragments that reach both flanks, at least (the dropout bridge's floor)
constexpr int kReach = 1000;              // flank a layout carries: the resolver's reach when it has no insert model
constexpr double kAlpha = 1.0 / 101.0;    // loss ratio wrong join : missed join = 100
constexpr int kMinControls = 64;          // control windows a decision needs (the rival certificates')
constexpr size_t kControlSlots = 256;     // control windows asked for
constexpr double kMaxShape = 20.0;        // the local rate is never taken as known better than CV 22%
constexpr double kMinShape = 0.5;
constexpr double kFitP = 0.01;            // two ends whose depths split this rarely under one abundance are refused

// Differing bases an overlap of this length may have.
int allowedDiff(int overlap);

// How often two loci of one abundance, each with a gamma(shape) local rate, show depths split at
// least as unevenly as covA : covB (two-sided, Beta(shape, shape)).
double abundanceTail(double covA, double covB, double shape);

// One fragment: what it shows at each differing position. 0 = the base of tip A, 1 = the base of
// tip B, 2 = another base, -1 = no vote (not covered, or its mates disagree).
struct Vote {
    int8_t at[kMaxDiff] = {-1, -1, -1};
    uint8_t link = 3;                    // the flank the fragment reaches: 1 = tip A's, 2 = tip B's, 3 = both
};

// What decide() reads.
struct Evidence {
    int sites = 0;                       // differing positions (1..kMaxDiff)
    std::vector<Vote> votes;             // the fragments that reach a flank and show at least one differing position
    uint32_t pile[kMaxDiff][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};   // per position: every fragment placed on it, by what it shows (tip A's base, tip B's, another)
    double covA = 0, covB = 0;           // unitig depths of the two ends
    double lenA = 0, lenB = 0;           // unitig lengths of the two ends
    double fragsA = 0, fragsB = 0;       // reads they hold
    int spanning = 0;                    // S: fragments that reach both flanks
    int oneSided = 0;                    // U: fragments that should and do not
    double flankP = 1.0;                 // how often a control window shows at least as many columns with a second version as this junction
    // library calibration
    double errorRate = 0;                // mismatches per base of the fragments across the control windows
    double shape = kMaxShape;            // dispersion of the fragments across a control window
    int controls = 0;                    // control windows a fragment can cross
    double spanShare = 0;                // S / (S + U) at the control windows, for an overlap of this length (0 = none)
    double spanConc = 0;                 // ... and how firmly (alpha + beta of its spread between windows)
    double chimera = 1.0;                // pairs that join two places, upper bound of the library's rate
    double depthSd = -1;                 // spread of the log depth of a stretch of depthBases (-1 = not calibrated)
    double depthBases = 0;
};

struct Verdict {
    bool join = false;
    int best = -1;                       // the bases the reads chose: bit i set = tip B's base at position i (-1: a position is tied)
    double pBase = 0;                    // posterior that all of those bases are right, by the fragments placed on each position
    double pBest = 0;                    // posterior of one locus with the likelier base, at the position that says most
    double pH0 = 1.0;                    // posterior of two copies at that position
    double pApart = 1.0;                 // posterior of two copies with the same base
    double abundanceP = 1.0;
    int voters = 0;
    const char* reason = "";             // "join", or why not
};

// The decision. Pure: no graph, no reads.
Verdict decide(const Evidence& e, double alpha = kAlpha, int minControls = kMinControls);

// ---- TIPS (TESSERACT_TIPS, default 0) -----------------------------------------------------------
// The same stage with another decision (run(..., tips = true)). OV asks that the votes at a
// differing base exclude two copies, which takes seven votes at a place that is thin by nature. TIPS
// asks the fragments that reach both flanks, weighs every base by its quality, and names four
// alternatives to "one place" (H1):
//   apart     two copies of a short repeat, each with its own flanks: a fragment reaches both only as
//             a chimera formed inside the shared sequence. That rate is seen on the library's decoys:
//             repeats that lie in the interior of unitigs, the left flank of one copy put before the
//             right flank of the other; no true fragment reaches both. It differs much from repeat to
//             repeat (1 in 100 to 1 in 2 within one library), so every decoy speaks for itself: the
//             likelihood is the mean over the decoys and one more that may have any rate (weight
//             1 / (decoys + 1): what was not seen is not excluded), each at most 1/2. Under H1 the fragments that reach
//             both flanks are S of S + U at the control windows' share, thinned by an unknown factor
//             (0..1, flat). Prior odds: the pairs of tips that repeats alone would give this library,
//             at most, against the pairs it has; never better than even for the join.
//   tandem    more copies between the tips than the overlap shows. A single read from flank to flank
//             excludes it at the decoys' rate; pairs count by how much rarer the library shows
//             fragments longer by one overlap or more (by one period, where a shorter overlap fits
//             too). A read that holds both flanks at another distance refuses the pair. Where a
//             shorter overlap fits too (kSeed bases or more), the tips lie in an
//             array whose period is the difference, and only a single read from flank to flank tells
//             the copy number: without one the pair stays open. Prior: kTandemPlaces of kPlaces, or what the library's own
//             tandem arrays give, whichever is more.
//   versions  a repeat longer than the layout whose two copies share both flanks: the two bases of a
//             position come from two versions (share Beta(shape, shape)) and not from errors. Prior:
//             the share of dead ends that lie in a long repeat (dropout_single.h).
//   chance    another end that fits (findCandidates: the only partner, no copy elsewhere).
// A read reaches a flank when its bases there beat any other place of the graph by 1 / alpha, a base
// counting by its quality; it reaches neither side on which it turns into another sequence.
// The bases are not part of the join: the likelier one is written, and marked (lower case in
// contigs.fasta, a row in p2_edits.tsv) unless its chance to be wrong is within alpha and it does not
// rest on one strand against a sure base.
constexpr uint64_t kNoMolecule = UINT64_MAX;
struct SiteBase {
    int8_t shows = -1;                   // 0 = tip A's base, 1 = tip B's, 2 = another
    uint8_t strand = 0;
    float err = 0;                       // chance that the sequencer misread it
    uint64_t molecule = kNoMolecule;     // the pair it belongs to: one molecule shows one version at all positions
};
constexpr double kTandemPlaces = 8.0, kPlaces = 161.0;   // open places whose truth is a tandem array (finished genomes of the ten development libraries)
struct Decoy { double across = 0, stop = 0; };             // fragments that reach both flanks of a decoy; that should and do not
struct TipsEvidence {
    Evidence base;                       // as for decide(); votes and piles are used for the flank pattern only
    int direct = 0;                      // single reads that reach both flanks
    int otherDistance = 0;               // reads that hold both flanks at another distance
    int fragments = 0, leaving = 0;      // fragments on the layout; those that turn into another sequence
    double leavingRate = 1.0;            // ... at the control windows, upper bound
    std::vector<Decoy> decoys;           // false links inside shared sequences; none = not calibrated
    double priorApart = 1.0, priorTandem = 1.0;   // prior odds against H1
    int shorter = 0;                     // period by which a shorter overlap fits as well (0 = none)
    double sureError = 0.01;             // a base read with at most this chance of error counts as sure
    double longerOdds = 1.0;             // the pairs' lengths: fragments longer by an overlap or more against the lengths seen
    std::vector<SiteBase> site[kMaxDiff];
};
struct TipsVerdict {
    bool join = false;
    int best = 0;                        // bit i = tip B's base at position i
    int weak = 0;                        // bit i = position i is to be marked
    double wrongBase[kMaxDiff] = {0, 0, 0};
    double pApart = 1, pTandem = 1, pVersions = 1, pH0 = 1;   // the odds of each alternative against H1, and their posterior
    double abundanceP = 1, leavingP = 1;
    double objections = 1;               // LAST_JOINS: what the three tests carry together
    bool calibrated = false;             // the evidence could be weighed at all
    const char* reason = "";
};
TipsVerdict decideTips(const TipsEvidence& e, double alpha = kAlpha, int minControls = kMinControls);

// ---- LAST_JOINS (TESSERACT_LAST_JOINS, default 0; acts on the pairs TIPS judges) -------------------
// TIPS sets every pair against prior odds that are upper bounds multiplied with each other: every dead
// end that may lie in a short repeat is taken to MEET the facing end of its other copy, and a tandem is
// taken as common as among all open places, most of which have exactly equal tips. Then the prior, not
// the reads, decides. LAST_JOINS judges the same evidence, after TIPS has made its own joins, with these
// corrections:
//   prior     what this library's breaks can make of this genome's repeats. Two copies give a pair of
//             facing tips only when BOTH are broken, each at the edge that faces the other:
//                 false pairs = ends * P(a tip lies in a short repeat) * P(the other copy is broken there)
//             the first factor from the library's own tips that stand a second time in the graph, shrunk to
//             the panel's 10 of 782; the second from those same tips. A second copy that is broken on the
//             SAME side cannot be the other end of one place, so it shows how often both copies break (0 of n
//             counts as 1/2 of n + 1), plus the density of breaks in this graph, which takes over in a thin
//             library. Set against the OTHER pairs that enough fragments cross: a pair does not speak
//             for itself, and one that no reads link does not make false pairs rarer. Tandems: the arrays the
//             graph holds times the chance that a break falls on a unit boundary, and never less than what
//             0 of kPanelPairs says.
//             NOTE this prior carries much of the decision. It lies between 0.01 and 0.04 at full depth, the
//             bar at 1/101, and a pair with a handful of fragments across moves the odds by a factor of 2 to 10
//             only: what protects a library is that false pairs of this kind are rare, not that its reads
//             would show each one. The log gives prior and reads of every pair separately (pApart=odds=prior*reads).
//   tip       a pair with a differing base exists only BECAUSE some read carried the wrong base into one
//             tip. That read shows the wrong base beside that tip's own flank by construction. It is the
//             reason why the pair is looked at and no evidence for a second copy: the chance of the votes
//             under one place is taken given that it was there. Once for the pair: every further differing
//             position has to be explained by errors.
//   molecule  a molecule over two differing positions is one witness of a second version, not two.
//   vetoes    depths that differ, variant columns in the flanks and reads that leave are tests with a
//             tail probability p, each of which refused right pairs whatever the rest said. p carries at
//             most odds of -1 / (e p ln p) against the join (the largest Bayes factor any unimodal
//             alternative reaches) where TIPS refuses, p < kFitP, and nothing where TIPS lets it pass; these
//             odds multiply the others: a weak objection can be answered by strong evidence, a strong one not.
//   stops     fragments that stop at a break are what a break is; apartOdds() has weighed them already, so
//             they are not a second veto.
// kMinSpanning fragments must cross, as in TIPS: one alone moves the odds by a factor of about two and leaves the
// decision to the prior. Everything else (another copy number, a shorter overlap that fits, two versions in like numbers, more variant columns than any control
// window) refuses as in TIPS.
constexpr double kPanelPairs = 59.0;       // inexact tip pairs of the fifteen development libraries judged on finished genomes: 59 right, 0 false.
                                           // Mostly the same libraries at 10x and 20x: 281 right, 1 false (another copy number, which is refused). Nearly all of one genus.
struct LastPrior { double apart = 1.0, tandem = 1.0; };
// ends: dead ends; whole, broken: those with a second copy in the graph that is whole there / that ends on the same
// side; arrays: tandem arrays of a fitting period; breakP: chance that a given place of a repeat lies at a break.
struct Breaks { double ends = 0, whole = 0, broken = 0, arrays = 0, breakP = 0; };
// `pairs`: the inexact pairs the false ones are set against.
LastPrior learnPrior(const Breaks& b, double pairs);
// What one pair's reads say. apart: odds of two places by the reads alone; spanning: fragments across; judged: the
// evidence could be weighed.
struct PairSeen { double apart = 1.0; int spanning = 0; bool judged = false; };
// The prior for pair `self` from all others: learnPrior() against those that at least kMinSpanning fragments
// cross, and never below what the pairs themselves say: where many look like two copies, or none is linked, the
// rest is less sure.
LastPrior pairPrior(const Breaks& b, const std::vector<PairSeen>& pairs, size_t self);
// Odds that a tail probability can carry against the hypothesis it tests, at most (1 = none, and for p >= kFitP).
double vetoOdds(double p);
TipsVerdict decideLast(const TipsEvidence& e, const LastPrior& prior, double alpha = kAlpha, int minControls = kMinControls);
// Odds of two separate copies against one place, S fragments across and U that should be and are not.
double apartOdds(double S, double U, double share, const std::vector<Decoy>& decoys);
// Chance of one given sequence of S false links and U stops at a place the decoys stand for.
double decoyOdds(double S, double U, const std::vector<Decoy>& decoys);
// The base as sequenced, and the chance that it is wrong (from its quality; the dropout bridge's
// tolerance where the reads kept none).
int sequencedBase(const SequenceStore& reads, size_t r, uint32_t p);
double sequencedError(const SequenceStore& reads, size_t r, uint32_t p);

// ---- the distance between two tips that lie in an array or beside copies of one sequence ----------
// `path` is the sequence a join would write: unitig a up to its tip (path position `tipA`, the first
// base beyond it), the bases between, unitig b from `startB` on (startB < tipA: the tips overlap).
// Where the path agrees with itself at a shift across the junction, one unit more or less gives a path
// that reads of the array fit as well. selfShifts() finds these shifts: stretches that score above
// chance over all places looked at (odds 1 / alpha), copies differing at one base in ten.
// pinsDistance(): does ONE read, laid on the path with its first base at `from`, fit the path better by
// 1 / alpha than each path with a unit more or less, whichever of its two sides is held fast? Only a
// read that holds the whole array and leaves it on both sides does.
constexpr double kCopyDivergence = 0.1;
struct SelfShift { int by; int lo, hi; };   // path[x] and path[x + by] agree for x in [lo, hi)
std::vector<SelfShift> selfShifts(const std::string& path, int tipA, int startB, int maxShift, double alpha = kAlpha);
bool pinsDistance(const std::string& read, const std::vector<double>& err, int from, const std::string& path, int tipA, int startB,
                  const std::vector<SelfShift>& shifts, double alpha = kAlpha);
// The pairs of mates across a junction against its written distance. `sums`: per pair the bases from
// either mate's outer end to its tip; the fragment is the sum plus the distance. `lengths`: fragments per
// length in the library. Log odds of the distance that fits best (put into `best`) against `gap`, the
// room a pair of either length has taken out. Fewer than kMinControls lengths or no pair: 0.
double distanceOdds(const std::vector<int64_t>& sums, int gap, const std::vector<uint32_t>& lengths, int lowest, int& best);
// The same for many places of one library. The room a distance leaves is a sum over all lengths, and it is asked for at
// every distance up to twice the longest fragment: with fragments of 60 kb that is 0.15 s a place. It depends on the
// lengths alone, so every value is worked out once, when it is first asked for. For one thread at a time.
class PairDistances {
public:
    PairDistances(const std::vector<uint32_t>& lengths, int lowest);
    double odds(const std::vector<int64_t>& sums, int gap, int& best);
private:
    struct Room { double bases = -1, log = 0; };   // -1: not asked for yet
    double roomAt(int64_t taken) const;            // mean bases a pair can start on when `taken` of its length are fixed
    Room room(int64_t taken);
    int lowest_ = 0, reach_ = 0;
    bool known_ = false;                           // enough lengths to say anything
    std::vector<double> share_, logShare_;         // of the fragments, per bin of lengths
    double logNone_ = 0;                           // a length outside all bins
    std::vector<Room> rooms_;                      // from `lowest` on
};

// One pair of dead ends that passed the graph conditions, or was refused by one of them.
struct Candidate {
    uint32_t ua = 0, ub = 0;             // unitigs; end ea of ua runs out into end eb of ub
    uint8_t ea = 0, eb = 0;
    int overlap = 0;
    std::vector<int> sites;              // differing positions, from the first base of the overlap, in A's outward direction
    const char* refused = "";            // "" = eligible
    int shorter = 0;                     // smallest period by which a shorter overlap of kSeed bases or more fits too (0 = none)
};

// Every pair of dead ends whose tips overlap inexactly, eligible or refused (with the reason), in
// ascending order of (ua, ea, ub, eb). `maxOverlap` bounds the overlap searched (0 = 2(k - 1)).
std::vector<Candidate> findCandidates(const UnitigGraph& graph, int maxOverlap = 0, int threads = 1);

struct Stats {
    int mode = 0;
    int k = 0;
    size_t deadEnds = 0;
    size_t pairs = 0;                    // inexactly overlapping pairs found
    size_t eligible = 0;                 // ... that passed the graph conditions
    size_t voters = 0;                   // votes (fragments) over all eligible pairs
    size_t decided = 0;                  // pairs at which two copies were excluded
    size_t joined = 0;                   // mode 1: joins made
    size_t basesChanged = 0;             // tip bases rewritten by those joins
    size_t merged = 0;                   // unitigs merged by the compaction after the joins
    int controls = 0;
    double errorRate = 0;
    double columnError = 0;              // mismatches per base of every read placed on a control window
    double shape = kMaxShape;
    int reach = 0;                       // flank of a layout
    size_t anchors = 0;                  // anchor words kept, over all layouts
    size_t sharedAnchors = 0;            // ... of them inside an overlap, held by both tips (graph count 2)
    size_t spans = 0;                    // fragment lengths measured on the control windows
    int spanLo = 0, spanHi = 0;          // the range a voter's two mates may span (0, 0 = not calibrated: any)
    double chimera = 1.0;                // upper bound of the chimeric pairs' rate
    double depthSd = -1;                 // spread of the log depth of a control window (-1 = not calibrated)
    double seconds = 0;
    std::vector<dsingle::Junction> junctions;   // TIPS: joins that hold a base the reads do not settle
    std::string error;                   // non-empty only if the graph failed validate() afterwards
};

// The stage. mode 1 = decide and join, mode 2 = audit (everything is measured, decided and
// logged; the graph is not touched). Prints one "[tipov] ..." line per overlapping pair and one
// "[tipov-summary] ..." line. `arrays` (OV while TIPS acts): the array test of TIPS holds for OV's joins
// too; without it OV is as it was. `alpha` and `minControls` are arguments for the tests.
// `spent`: fragments that support a join already made (dropout_bridge.h); they are no evidence here, and the
// fragments across the joins of this call are added. Null: every fragment counts.
Stats run(UnitigGraph& graph, const SequenceStore& reads, int threads, int mode, double alpha = kAlpha,
          int minControls = kMinControls, bool tips = false, bool arrays = false, std::set<uint64_t>* spent = nullptr);

}  // namespace tipov
}  // namespace ts
