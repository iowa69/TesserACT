// OF (TESSERACT_DROPOUT_SINGLE, default 0): a dropout bridge that rests on ONE fragment.
//
// The dropout bridge (dropout_bridge.h) joins two facing dead ends when at least two independent
// fragments run from one terminal window into the other. Where the reads are thinnest exactly one
// fragment crosses, and the release rule refuses. This module decides those pairs.
//
// Two explanations of one crossing fragment between the dead ends a and b:
//   H1  a and b are adjacent, and the reads at the junction are so thin that one fragment crosses;
//   H0  a and b are not adjacent: the read is a chimera (lambda0), or one of the two ends lies in a
//       sequence that the genome holds twice and the fragment comes from the other copy (rho).
// NOT modelled: a read of another genome (contamination, index hopping) or of a rearranged minority
// strain. Such a read is a perfect fragment of a molecule that exists; where the windows hold their
// full depth the posterior refuses one fragment, where they are thin nothing here can tell.
// Nothing here uses a genome-wide depth. Depth enters in three local forms only:
//   win    the fragments anchored in the terminal window of each end (the reads at the junction
//          itself, whatever the abundance of the replicon is);
//   cov    the depths of the two flank unitigs, compared with EACH OTHER (one common abundance);
//   mass   the window fragments of all dead ends over all reads (where a random segment lands).
//
// H0, calibrated on the library. Every read is placed by sparse exact anchors that are unique in
// the graph and lie in unitig interiors, further from both unitig ends than the longest read, so
// that a read through one of them cannot reach another unitig. A read that carries two of them is
// exposed; it is chimeric when the two contradict the unitig:
//     distant   another unitig, or the same one further apart than the local bins reach;
//     same      the same unitig and strand, at least one anchor length off the diagonal (a
//               stretch skipped or repeated);
//     flip      the same unitig on the other strand (a fold-back: the read turns and runs back).
// The rates are per read, corrected for the chimeras the sparse anchors cannot show, and enter as
// upper confidence bounds (kUpperLevel; zero observed is not a zero rate). The expected number of
// false one-fragment nominations at the two ends is
//     distant   rate * fz * z * (win_a + win_b) * windowMass / (4 * (meanReadLen - 1) * reads)
//               a chimeric read anchored in one window (win), its junction in the admissible zone
//               (fz), its other segment starting inside the zone of ANY dead-end window (the
//               window fragments of all dead ends per read start, over all reads; z positions,
//               half of them admissible on average, half of the fragments in the entering
//               orientation, both directions). The control cuts measure the same thing directly:
//               fragments that pair two control ends which are not the two sides of one cut are
//               false nominations by construction. Their count, as an upper bound per unit of
//               window-fragment pair mass, times (win_a + win_b) * windowMass is a second value
//               of this term; the larger of the two is used;
//     local     upper(peakSame + peakFlip) / exposure * fz * (win_a + win_b) / 2
//               a local chimera lands at a fixed distance from its first segment, so the count
//               that matters is the one of a single zone-wide distance bin; the fullest bin is
//               taken, and no distance between a and b has to be assumed. peakSame is the fullest
//               bin of the same-strand jumps. peakFlip is the fullest bin of the fold-backs that
//               CAN join these two ends: a read that leaves a and turns back enters b only if b's
//               unitig lies reversed inside the loop (its anchors are unique, so it cannot lie on
//               a's own sequence), and by symmetry for a; the loop is then at least as long as the
//               shorter of the two unitigs. Fold-backs shorter than that (less the longest read
//               and the junction zone on either side) are left out; with a short flank all count.
//   z  = max(0, gapMax) + 1 + 2 * maxMismatches     positions a junction may take
//   fz = min(1, z / (meanReadLen - 2 * anchor))     share of junction positions inside the zone
//
// H1, calibrated on the library. Control cuts are virtual junctions in the same interiors: a left
// window, a gap of controlGap bases and a right window, scanned with the rule's own anchors,
// mismatch limit and gap test. Each gives m = (x + 1/2) / (theta(controlGap) * w + 1/2): crossing
// fragments x over what the thinner window w predicts; the set of m is the library's own record of
// how abruptly the reads thin out (its near-empty places). theta(g) is the share of the fragments
// anchored in a window that reach the other one, from the read lengths. For a candidate with
// w = min(win_a, win_b):
//     p1 = mean over the controls of Poisson(1; theta(gap) * w * m)
// Chimera, flat prior:  P(chimera) = lambda0 / (lambda0 + p1).
//
// The other copy of a repeat. An anchor that the GRAPH holds once can lie in a sequence the genome
// holds twice, the second copy not being assembled. A fragment of that copy then runs from the
// shared sequence into the second copy's neighbour. For each end, with the shared sequence reaching
// D bases up from the tip:
//   prior     kRepeatShort of the dead ends for D up to kShortRepeat, kRepeatLong beyond (up to
//             kLongestRepeat), log-uniform in D within each class; the counts of the library's own
//             dead ends (examined, and left near the tip by two or more agreeing fragments) are added;
//   entry     fragments that hold the terminal sequence and run into another one further up. Near the
//             tip one is enough to leave the pair open. Beyond, two or more that agree are compared
//             with what the other ends of the library show by chance: a place of a kind no other end
//             shows vetoes; else the step of D that holds it gains by 1 over the number of such
//             places its bases show by chance;
//   extent    the crossing fragment spells the end up to `extent` bases from the tip (its reads, and
//             a mate that lies on the path): a shorter D is excluded, that molecule holds this end;
//   depth     from D up to the tip the reads are those of 1 + x copies. Reads per base just below D
//             against those above it, with the library's own spread between blocks (depthSigma) and
//             the counting error; no depth but that of the same unitig is used. Where D exceeds the
//             unitig, the unitig's depth against its partner's. Within two fragment lengths of the
//             tip the reads thin out and could hide a second copy: there the depth can only accuse.
//             A stretch thinner than the one above it counts as equal, for the same reason;
//   support   other reads that leave the tip along the bridge, each long enough to tell the bridge
//             from chance: all of them, like the crossing one, would have to come from the other copy.
// x is the other copy's abundance over this one's: half the prior on x = 1, the rest over 1/4 .. 100.
// The posterior mass times the chance that a fragment is the other copy's is rho; and
//     P(H0) = 1 - (1 - P(chimera)) (1 - rho_a) (1 - rho_b).
// Joined only if P(H0) <= 1 / (1 + kLossRatio): a wrong join costs kLossRatio missed joins.
//
// What the abundance of the replicon does. The posterior reads the junction's own windows, so a
// thin junction (win of a few fragments) is decided the same way on a replicon at 0.3x, 1x, 10x or
// 100x of the chromosome; the flank depths enter only as their ratio. A junction whose windows are
// at the full depth of a deep replicon and which one fragment crosses is refused: p1 falls with
// theta * w (hundreds of fragments expected, one seen) and lambda0 rises with win.
//
// Before the posterior, all of these refuse:
//   - calibration: fewer than kMinControls control cuts, or cuts that a fragment crosses, or
//     depth-ratio pairs, or no exposed read (today's behaviour stands);
//   - exactly one fragment (two mates of one pair, or duplicates with the same start, are one);
//   - each end is the other's only partner: any read that nominates a second partner for either
//     end refuses both pairs;
//   - one common abundance: log(cov_a / cov_b) against the library's own spread of that ratio
//     between adjacent blocks of the shorter flank's size plus the sampling variance of both
//     flanks (two-sided p >= kFitP), inside the release band as outer bound
//     (ratio >= kBandLow / kBandHigh);
//   - the mate of the crossing read does not contradict the join;
//   - no other read that leaves either tip contradicts the bridge sequence: it is another sequence
//     rather than this one at the rule's tolerance, or it differs at more bases than the reads that
//     leave the library's own control cuts do (kFitP over the reads looked at); a read that only
//     kFitP of them would match neither contradicts nor supports;
//   - no second entry: no read that holds the end's terminal sequence and leaves the unitig further
//     up (one within kShortRepeat of the tip, two that agree beyond it);
//   - the release tests of the bridge: consensus, overlap, low complexity, not the same unitig;
//   - the junction is spelled by a read: the release rule's mismatch limit stands, but a crossing
//     read that differs from a flank within anchor - 1 bases of the junction leaves anchor-length
//     words across the junction that NO read holds (the unitig's base on one side of them, the
//     read's on the other). With two fragments the second one settles such a base; with one
//     nothing does, so the pair is refused unless a read of the fragment spells every one of those
//     words exactly.
//
// The inserted bases rest on one fragment. A base is weak unless a second read confirms it (the
// overlapping mate, or a read of another fragment that leaves the tip) or, when the reads kept
// their qualities, its quality is at least kWeakQ. Further from the junction than an anchor the
// crossing read may still differ from a flank (the scan tests a read only between its anchors);
// the bridge keeps the unitig's base there, and that base is marked too when no read of the
// fragment agrees with it: the only fragment across the junction contradicts it. markWeak()
// writes weak bases in lower case in contigs.fasta and rows into p2_edits.tsv, as the
// unsupported-tip rule does. ONLY contigs.fasta carries the case: the scaffolds and the GFA hold the
// same bases in upper case, and p2_edits.tsv is where to look them up.
//
// The rule needs the dropout bridge with its two-fragment floor: with TESSERACT_DROPOUT_BRIDGE=0 it
// does not run, and with TESSERACT_DROPOUT_BRIDGE_MIN_READS above 2 it is switched off (one fragment
// must not do what two may not). Both print a warning.
//
// The guarded rule (TESSERACT_SINGLE_GUARD, default 0; 1 = decide, 2 = audit). The same decision, whatever
// TESSERACT_DROPOUT_SINGLE says, with what the read PAIRS and the gap itself tell:
//   pairs away    fragments leave the tip and their mates lie where the bridge cannot put them, in ANY
//                 unitig, dead end or not: another sequence follows this end;
//   pairs enter   fragments lie in the end's stretch, point away from the tip, and their mates lie
//                 elsewhere: the stretch has a second entrance.
//                 Both refuse when that many are rarer than kFitP among as many pairs of the library's
//                 unitig interiors. The rate of stray pairs there enters as a LOWER bound: a veto is lifted
//                 only by strays the library has shown, never by ignorance. Where nothing could be measured
//                 the bound is 0 and one such pair leaves the end open;
//   pair lengths  the pairs that span the junction must have the lengths of the library's fragments, given
//                 which lengths can span it: the likelihood of the gap as bridged against that of any other
//                 distance. Refused below kFitP. Silent where no pair spans (fragments not longer than two
//                 reads and the hole): a chimera that skips a few hundred bases is then NOT seen;
//   length        a tandem (or a run of one base) across the junction has a length only the crossing read
//                 tells. The pair stays open unless a second fragment reads through it with the same one, or
//                 the library has shown that its reads get such tandems right: the reads that cross a tandem
//                 of this kind and at least this length in the unitig interiors and show another length, as an
//                 upper bound, are fewer than kFitP. A join that rests on the latter gets a row of its own in
//                 p2_edits.tsv (one_read_length);
//   gap           chimeras break at any place, or at a few shared bases: the library's own chimeric reads
//                 say how likely a chimera is to show this gap. It only raises lambda0;
//   pairs for     another fragment (no copy of the crossing one) with a read on either side and a length
//                 the library shows. It lowers
//                 the DISTANT part of lambda0 only: where a chimera skips a few hundred bases, ordinary
//                 fragments span the two ends anyway. It never speaks against a second copy.
// A copy of the crossing fragment (same start, same strand) confirms no base, and an unconfirmed base stays
// weak whatever its quality. The unsupported tips of the two ends, which the join makes interior,
// stay marked. With TESSERACT_DROPOUT_SINGLE=1 the audit (2) runs beside that rule, on a copy
// of the graph.
// Still open: a repeat whose other copy shows no read and no pair at its entrance. Nothing in the reads
// tells it from a dropout; only the rate of such ends in finished genomes (the repeat prior) counts.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "base_certainty.h"

namespace ts {
class SequenceStore;
namespace dsingle {

constexpr double kLossRatio = 100.0;      // wrong join : missed join
constexpr double kUpperLevel = 0.99;      // one-sided level of every upper bound (1 - alpha of the certificates)
constexpr int kMinControls = 64;          // control cuts / depth-ratio pairs a decision needs (rival::kMinControls)
constexpr size_t kControlCuts = 4096;     // control cuts asked for
constexpr double kBandLow = 0.4, kBandHigh = 1.6;   // the release depth band, here the outer bound of cov_a / cov_b
constexpr double kFitP = 0.01;            // tandem::kFitP
constexpr int kCalStride = 8;             // one interior anchor every kCalStride bases
constexpr int kWeakQ = 20;                // QualityTrim::meanQuality
constexpr int kDepthLevels = 5;           // block sizes blockBase * 4^level
// Dead ends whose terminal sequence the genome holds twice, counted offline on ten finished genomes:
// 11 of 782, ten of them within 160 bases of the tip and one beyond. A prior; the library's own ends
// are added to it.
// TIPS: a dead end that is no neighbour begins with 17 to 33 bases that also stand beyond another end, and no third
// place of the contigs shows them: 5 of 798 ends of the development libraries whose place in the finished genome is known.
// One library has too few ends to show a lower rate, so the upper bound of this count is the prior.
constexpr double kLoneElementEnds = 5.0, kLoneElementOf = 798.0;
constexpr double kPriorEnds = 782.0, kRepeatShort = 10.0, kRepeatLong = 1.5;   // (half a count added to the long class)
constexpr double kShortRepeat = 160.0, kLongestRepeat = 16384.0;

enum class Mate : uint8_t { None, Unplaced, Consistent, Unknown, Contradicts };
const char* mateName(Mate m);

// What the library says, counted by the bridge's read scan. Pure data.
struct Calibration {
    // geometry of the rule
    int anchor = 31, window = 60, maxMismatches = 2;
    int gapMax = 0;                    // largest gap a read can show (maxReadLen - 2 * window)
    int controlGap = 0;                // gap of the control cuts
    // reads
    double reads = 0;                  // reads long enough to hold an anchor
    double meanReadLen = 0;
    std::vector<double> lenHist;       // lenHist[L] = reads of length L
    // chimera rate
    double eligibleReads = 0;          // reads long enough to hold two anchors
    double exposedReads = 0;           // reads with two disjoint interior anchors
    double chimericDistant = 0;        // exposed reads whose anchors lie in two unitigs, or beyond the local bins
    double chimericSame = 0;           // ... in one unitig and strand, >= one anchor off the diagonal
    double chimericFlip = 0;           // ... in one unitig, on the other strand (fold-back)
    double indelReads = 0;             // ... less than one anchor off the diagonal (reported, not a chimera)
    int zone = 0;                      // bases of one distance bin (the positions a junction may take)
    int maxReadLen = 0;
    std::vector<double> sameJump;      // same-strand jumps per distance bin
    std::vector<double> flipJump;      // fold-backs per distance bin (distance between the two anchors)
    // dead ends
    int deadEnds = 0;
    double windowMass = 0;             // window fragments summed over all dead ends
    // control cuts: m of every cut
    std::vector<double> multipliers;
    int crossedControls = 0;           // control cuts that at least one fragment crosses
    // reads that leave a control cut along the true sequence: leaving[len][min(mm, kLeaveCap)]
    std::vector<std::vector<double>> leaving;
    // the library's own dead ends: examined for a second entry, and showing one
    // (near the tip: the short class), and how many places further up two or more fragments leave
    double endsExamined = 0, endsSecondEntry = 0;   // two agreeing fragments or more
    double endsOneRead = 0;                         // a single one: reported, no part of the prior
    double entryGroups = 0, entryStretch = 0;   // ... and the bases those were counted over
    double fragMedian = 0;             // median fragment length (0 = unknown)
    // null control: fragments that pair two control ends which are NOT the two sides of one cut,
    // and the pair mass they were counted over (sum over unordered pairs of control ends of the
    // product of their window fragments)
    double controlFalse = 0;
    double controlPairMass = 0;
    // depth ratio between adjacent blocks, per level
    double blockBase = 0;              // bases of a level-0 block
    double depthSigma[kDepthLevels] = {0, 0, 0, 0, 0};   // sd of log depth of one block around the common level
    double depthSigmaErr[kDepthLevels] = {0, 0, 0, 0, 0};   // the smallest spread the counts could have shown
    int depthPairs[kDepthLevels] = {0, 0, 0, 0, 0};
    int kmer = 0;                      // graph k (unitig depth is a k-mer depth)
    // ---- the guarded rule (TESSERACT_SINGLE_GUARD) ----
    bool guard = false;
    int gapMin = 0;                    // smallest gap (longest overlap) the rule accepts
    // breakOverlap[m + kMaxInsert]: chimeric reads of the library whose two segments share m bases at
    // the break (m < 0: -m bases of neither segment).
    std::vector<double> breakOverlap;
    double interiorPairs = 0;          // pairs with a read deep inside a unitig and a placed mate
    double interiorAway = 0;           // ... whose mate does not lie where a fragment ends
    // Reads across a tandem in a unitig interior, by the kind of its unit and the bases that repeat (its length
    // less one unit): all of them, and those that show another length.
    std::vector<std::vector<double>> tandemReads, tandemOther;
    double interiorAwayEnd = 0;        // ... and points out of a unitig end within a fragment's reach

    int controls() const { return static_cast<int>(multipliers.size()); }
    // Share of the chimeric reads the calibration can show: both segments in the anchored
    // interiors (exposed / eligible) and each holding a sampled anchor.
    double detection() const;
    bool usable() const;
    // Share of the reads that leave a control cut with about `len` bases and differ from the true
    // sequence at `mm` or more of them; at least `want` reads are pooled where the library has them.
    double leavingP(size_t len, size_t mm, double want) const;
};
constexpr size_t kLeaveCap = 63;
constexpr int kMaxInsert = 64;            // breakOverlap covers -kMaxInsert .. kMaxInsert

// Reads on either side of a possible repeat boundary that lies from..to bases up from the tip.
struct DepthStep {
    double from = 0, to = 0;
    double nearReads = 0, nearBases = 0;   // between the tip and `from`
    double farReads = 0, farBases = 0;     // beyond `to`
};

// A place where two or more agreeing fragments hold the terminal sequence and leave the unitig.
struct EntryPlace {
    double at = 0;                     // bases up from the tip
    double rate = 0;                   // such places per base on the OTHER ends' stretches, > 0
};

// What tells whether one end lies in a repeat whose other copy the graph does not hold.
struct RepeatSide {
    double extent = 0;                 // bases up from the tip that the crossing fragment spells
    int support = 0;                   // other reads that leave the tip along the bridge and could tell
    int secondEntry = 0;               // fragments that hold the terminal sequence and leave the unitig further up: near the tip, or at a
                                       // place of a kind no other end of the library shows; they veto
    std::vector<EntryPlace> entries;   // the other such places, with their rate by chance
    std::vector<DepthStep> steps;      // ascending
    // Guarded rule.
    int pairsAway = 0;                 // fragments that leave the tip and whose mate lies where the bridge cannot put it
    double pairsAwayP = 1;             // chance of that many (strayP)
    double strayUpper = 0;             // stray pairs to expect at this tip by chance (upper bound)
    int pairsIn = 0;                   // fragments that enter the terminal stretch from elsewhere
    double pairsInP = 1;               // chance of the least likely group of them
};

// One pair of dead ends that exactly one fragment nominates.
struct Candidate {
    int gap = 0;
    int fragments = 1;                 // distinct fragments that cross
    bool counted = false;              // TIPS: any number of fragments is judged; false = one fragment only
    bool guarded = true;               // false = SINGLE's tests are left out: several fragments cross, TIPS decides
    double pairOdds = 1.0;             // TIPS: chance that pairs of mates which link the same two ends do so by accident
    bool shortHold = false;            // TIPS: neither the crossing reads nor the mate hold an anchor's length of the end entered: a short element may be all they share
    int partnersA = 1, partnersB = 1;  // distinct ends any read pairs each end with
    bool deadA = true, deadB = true;
    double covA = 0, covB = 0;         // flank unitig depths
    double lenA = 0, lenB = 0;         // flank unitig lengths
    double winA = 0, winB = 0;         // fragments anchored in each terminal window (the crossing one included)
    int contrary = 0;                  // other reads leaving a tip that contradict the bridge
    int junctionMismatches = 0;        // flank bases within anchor - 1 of the junction that the best crossing read contradicts
    Mate mate = Mate::None;
    const char* failedTest = nullptr;  // release test that failed (consensus, overlap, lowcx, self), or nullptr
    RepeatSide sideA, sideB;
    int pairsFor = 0;                  // other fragments whose two reads lie on both sides of the junction, at a length the library shows
    double lengthP = 1;                // chance of the lengths of all fragments that span the junction, if the gap is right
    bool tandem = false;               // only the crossing fragment tells the length of a tandem across the junction
    bool control = false;              // a control cut: inside one unitig, no repeat term
};

struct Decision {
    bool join = false;
    const char* reason = "";
    double pH0 = 1.0;                  // posterior of H0: a chimera or the other copy of a repeat
    double pChimera = 1.0;             // lambda0 / (lambda0 + p1)
    double pElement = 0;               // TIPS: the end entered only shares a short element with the true neighbour
    double repeatA = 0, repeatB = 0;   // rho of each end
    double depthZA = 0, depthZB = 0;   // the largest excess of a terminal stretch over the rest of its unitig, in sd
    double bar = 1.0 / (1.0 + kLossRatio);
    double lambda0 = 0;                // expected false one-fragment nominations at these two ends (upper bound)
    double lambdaDistant = 0, lambdaLocal = 0;
    double lambdaModel = 0, lambdaControl = 0;   // the distant term from the chimera rate, and from the null control
    double rateDistant = 0, rateLocal = 0;   // per-read rates, upper bounds; local = one distance bin
    double peakSame = 0, peakFlip = 0;       // counts in the fullest bin: same strand; fold-backs that can join these ends
    int flipFromBin = 0;                     // first fold-back bin long enough for the shorter flank
    double pairOdds = 1;               // chance that a stray pair vouches for these ends; 1 without such a pair or the guard
    double gapOdds = 1;                // P(this gap | chimera) / P(this gap | dropout); 1 without the guard
    double p1 = 0;                     // P(exactly one fragment crosses | adjacent, these windows)
    double expected = 0;               // theta(gap) * min(win): crossing fragments an even junction would show
    double abundanceP = -1;            // two-sided p of one common abundance; -1 = not calibrated
    double abundanceSigma = 0;         // sd of log(cov_a / cov_b) it was tested against
    int abundanceLevel = -1;
};

// Upper bound, at `level`, of the mean of a Poisson count observed as `count`.
double poissonUpper(double count, double level = kUpperLevel);

// Share of the fragments anchored in a terminal window that also reach the other window across
// `gap` bases: sum over read lengths of max(0, L - 2 * anchor + 1 - gap) over max(0, L - 1).
double theta(const Calibration& cal, int gap);

// First distance bin of the fold-backs whose loop can hold a unitig of `shorter` bases.
int flipFromBin(const Calibration& cal, double shorter);

// Guarded rule. How much likelier a chimera is than a dropout to show exactly this gap: a chimera whose
// segments share m bases at the break can show a gap g at m + g + 1 places of the break.
double gapOdds(const Calibration& cal, int gap);

// Lower bound, at `level`, of the mean of a Poisson count observed as `count`; 0 for a zero count.
double poissonLower(double count, double level = kUpperLevel);

// Chance of `seen` or more stray pairs among `trials`, the library having shown `strays` among `pairs`
// (its rate as a lower bound: see "pairs away"). 1 when none is seen.
double strayP(double seen, double trials, double strays, double pairs);
// The same with the lower bound of the rate worked out once: it is needed for every pair of every end.
double strayRate(double strays, double pairs);
double strayP(double seen, double trials, double rate);

// For every entering pair {mate's unitig, its end, distance from the tip, origin at the mate}: how many enter within
// `reach` further in, from the same end of the same unitig, no more than `reach` from its own origin.
std::vector<uint32_t> groupSizes(const std::vector<std::array<int64_t, 4>>& pairs, double reach);

// The fragments that span a junction, against the library's fragment lengths.
struct SpanTest {
    double p = 1;                      // chance of these lengths if the gap is right (likelihood ratio, 1 d.f.)
    double shift = 0;                  // bases that would have to be added to the gap to explain them best
    double meanLength = 0;             // their mean length as bridged
    std::vector<uint8_t> likely;       // per pair: its own length is no rarer than kFitP
};
// lengthHist[L] = fragments of length L in the unitig interiors. spans: bases from each read's start to its
// own tip, (a, b). readsA[x], readsB[x]: reads that point out of the tip x bases from it. lenA, lenB: unitigs.
SpanTest spanTest(const std::vector<double>& lengthHist, double reach, int gap, const std::vector<std::pair<int, int>>& spans,
                  const std::vector<double>& readsA, const std::vector<double>& readsB, double lenA, double lenB, int anchor);

// Two or more copies of one unit; `same`: bases that repeat the ones a unit before (length less one unit).
struct Tandem { uint32_t from = 0, to = 0, unit = 0, same = 0; };
constexpr int kTandemKinds = 5;           // units of 1, 2, 3, 4-6 and more bases
constexpr uint32_t kTandemCap = 63;       // longest `same` counted apart
int tandemKind(uint32_t unit);
// The tandems of `s` with units up to `maxUnit` and `need` or more repeating bases, by place. A multiple of a
// unit that explains the same stretch is left out.
std::vector<Tandem> tandems(const std::string& s, uint32_t maxUnit, uint32_t need);
// Bases that must repeat before chance shows a tandem across a gap in fewer than kFitP of the junctions.
uint32_t tandemNeed(size_t length, int gap);
// The tandems of `joined` too long to be chance that lie across [tip, tip + gap) so that neither flank holds
// all of them.
std::vector<Tandem> tandemsAcross(const std::string& joined, size_t tip, int gap);
// Upper bound of the share of reads that show another length of such a tandem; 1 when nothing was counted.
double tandemErrorUpper(const Calibration& cal, const Tandem& t);

// m of one control cut: `cross` crossing fragments, `win` fragments in its thinner window.
double controlMultiplier(const Calibration& cal, double cross, double win);

// Two-sided p of "both flanks at one abundance". -1 when no level is calibrated.
double abundanceP(const Calibration& cal, const Candidate& c, double* sigma = nullptr, int* level = nullptr);

// rho: the chance that the end lies in a repeat AND the crossing fragment is the other copy's.
// `ownCov` and `partnerCov` are the two unitig depths, `covSd` the sd of their log ratio, `len` the
// length of the end's unitig.
double repeatRho(const Calibration& cal, const RepeatSide& side, double len, double ownCov, double partnerCov, double covSd,
                 double* depthZ = nullptr);

// Expected false one-fragment nominations of one dead end with `win` window fragments and a unitig
// of `len` bases (upper bound); summed over all ends and halved it is the library's.
double falseNominations(const Calibration& cal, double win, double len);

// The decision. Pure: no graph, no reads.
Decision decide(const Calibration& cal, const Candidate& c);

// The "[dropout-single-cal] ..." line (no newline).
std::string formatCalibration(const Calibration& cal, int mode);

// ---- weak bases -------------------------------------------------------------------------------

// One joined junction: `left` and `right` are the flank bases next to the inserted `gap` (upper
// case, as bridged); weak[i] marks gap base i; weakLeft[i] / weakRight[i] mark the flank bases the
// crossing fragment contradicts (empty = none).
constexpr size_t kMarkFlank = 60;      // bases on each side by which a junction is found again
constexpr size_t kTipStretch = 300;    // bases of an end whose depth its tip is judged against (p2::kEndsDepthWindow)

struct Junction {
    std::string left, gap, right;
    std::vector<uint8_t> weak;
    std::vector<uint8_t> weakLeft, weakRight;
    uint32_t a = 0, b = 0;             // unitigs, for the log
    std::string tell;                  // a word of the one record that is meant, where several hold the junction (empty: all of them),
    int64_t tellAt = 0;                // ... and where it begins, from the first letter of `gap` on
    // Guard: the unsupported tip each end had before the join (p2_ends.h, unsupported_tip_bp). The join makes it
    // interior, where no later step looks at it. `overlap`: bases at the end of `left` that both ends hold.
    // The bridge counts the reads as the assembler holds them, corrected; the emission counts the raw ones too,
    // as it does for contig tips (a correction can vouch for its own error), and the longer tip holds.
    size_t tipLeft = 0, tipRight = 0, overlap = 0;
    std::string outLeft, outRight;     // the last bases of each end up to its tip, as they were
    bool oneReadLength = false;        // guard: a tandem lies across it whose length one read tells
    const char* stage = "dropout_single";   // stage and name of its row in p2_edits.tsv
    const char* row = "one_read_bridge";
    bool blank = false;                // `gap` is one letter: two genomes pass and either may own it (genomeLetters)
    char other = 'N';                  // blank: the letter of the other genome (`gap` is one letter then),
    double wrong = 1;                  // ... how likely the two are the other way round,
    uint32_t reads = 0, otherReads = 0;    // ... and the independent reads behind either
};

constexpr double kChanged = 0.05;

struct MarkStats {
    size_t junctions = 0, located = 0, notLocated = 0;
    size_t ambiguous = 0;                      // located at more than one place; every one is marked
    size_t tolerated = 0;                      // located although some bases had changed or a flank was cut
    size_t insertedBases = 0, weakBases = 0;   // weakBases: inserted bases lower-cased
    size_t flankBases = 0;                     // flank bases lower-cased (the crossing read contradicts them)
    size_t tipBases = 0;                       // bases of the ends' unsupported tips lower-cased
};

// The unsupported tip (p2_ends.h) of both ends of junctions[from...], out of outLeft and outRight and the reads
// as held: the terminal bases whose 31-mers the reads do not vouch for, against the depth of that end's own
// stretch. Sets tipLeft and tipRight and prints one line under `tag`.
void measureTips(std::vector<Junction>& junctions, size_t from, const SequenceStore& reads, int threads, const char* tag);

// Finds each junction in `upper` (the records as assembled, upper case, either strand) and lowers the weak bases
// in `written`, the records as they will be written (same lengths; may already hold lower case). The flanks and
// `gap.size()` bases between them are looked up exactly; where that finds nothing, a later stage may have changed
// a base or cut the record, and a place counts where a whole flank and the gap lie in the record and at
// most kChanged of the bases there differ. A resolved repeat may hold the junction several times: every copy is marked.
// One row per place goes to `edits` in the p2_edits.tsv layout:
//   record  dropout_single  one_read_bridge  start  end  weak_bases
// (Junction::stage and Junction::row in the second and third column) with [start, end) the inserted bases (start = end for an overlap bridge), the same place again as
//   record  dropout_single  one_read_length  start  end  inserted_bases
// where a tandem lies across it whose copy number one read tells, and one row per flank
// base that the crossing read contradicts:
//   record  dropout_single  read_disagrees   pos    pos+1  1
// and one row per run of bases of an unsupported tip (a base both ends hold is one only if neither vouches for it):
//   record  dropout_single  weak_tip         start  end    bases
MarkStats markWeak(const std::vector<std::string>& upper, const std::vector<std::string>& names,
                   const std::vector<Junction>& junctions, std::vector<std::string>& written,
                   std::vector<std::string>& edits, int threads = 1, bool quiet = false);

// Where the letters of Junction::blank stand in `contigs` (upper case), and how sure they are there. They are written by the rule for all letters
// (certainty::addGenomeLetters), not by markWeak. A junction is found by the letters around it, and there the two genomes may be alike: then it speaks
// for the contig that shows its letter, and the other one has its own junction. Its chance holds for one contig with this letter: where a later step
// has changed the letter, or two contigs have it, nothing is known (1).
std::vector<certainty::GenomeLetter> genomeLetters(const std::vector<std::string>& contigs, const std::vector<Junction>& junctions, int threads = 1);

}  // namespace dsingle
}  // namespace ts
