// Weak k-mers: real sequence below the abundance cutoff (TESSERACT_WEAK_KMER, default 0).
//
// KmerCounter::chooseCutoff answers "is this k-mer real?" with one number for the whole
// library: a count below it (2 in practice) is an error. That is right for the k-mer that
// stands next to a deep one, because a sequencing error is always a damaged copy of something
// the other reads show. It is wrong where nothing competes: at a coverage dropout the only
// read that crosses is the only evidence there is, and the cutoff opens the graph there.
//
// The rule asks the neighbours instead of the count. A read segment is a WITNESS when
//   * it leaves a VACANT end: a solid k-mer u no solid k-mer continues (in the direction read),
//   * runs through k-mers that are all below the cutoff, and
//   * lands on a solid k-mer v that no solid k-mer precedes.
// Both ends are open, and one molecule says they are the same place. An ordinary error cannot
// look like this (its flanks are occupied by the true path); a chimeric read can, but only if
// both of its breakpoints fall on vacant ends by chance.
//
// The protection is in the hard rules: one partner, one sequence, no rival, clean flanks, sound
// witnesses, and a price on every base that a single fragment shows. A safety check stands behind
// them for libraries with very many chimeras: witnesses that leave a vacant end and land on an
// OCCUPIED k-mer are chimeras, damaged reads or foreign molecules. If all of them were chimeras
// landing on random solid k-mers, each had probability vacant / (2 * solid) of landing on a vacant
// one instead. The upper confidence bound of that expectation over the joins proposed (falseShare)
// must be below the loss ratio of a wrong join to a missed one. It is too high rather than too low,
// because most such landings are not chimeras, and on the libraries tried it has never refused a
// join. Later passes see reads corrected with the k-mers admitted before, so the share measured on
// the uncorrected reads is kept as a lower limit for them.
//
// What it does not do:
//   * No genome-wide depth enters, but a replicon with a DEEPER RELATIVE in the sample gains
//     nothing: the words they share keep its ends occupied or branched, and a read that leaves the
//     deeper version is refused as a minority read. It fails closed.
//   * The error model has substitutions only. An inserted or deleted base in the stretch that a
//     single fragment shows is not priced.
//   * The two quality classes (Q30) and the k flank steps are fixed, not estimated.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "kmer.h"
#include "seqio.h"

namespace ts {

class KmerCounter;
class MateWords;

namespace weakk {

// A wrong join is worth this many missed ones (the project's rule). The largest tolerable
// probability of being wrong follows: join when P(false) * loss < P(true).
constexpr double kWrongJoinLoss = 100.0;
constexpr double kConfidence = 0.95;       // of every upper bound below

inline double maxFalse(double loss = kWrongJoinLoss) { return 1.0 / (1.0 + loss); }

// Upper confidence bound of a Poisson mean after `n` events (zero events: 3.00 at 95 %).
double poissonUpper(double n, double confidence = kConfidence);

// Per-base error rate from the share of k-mer occurrences below the cutoff: an occurrence is
// undamaged with probability (1 - e)^k. Real weak k-mers are counted as errors, so it errs high.
double errorRate(const std::vector<uint64_t>& histogram, uint32_t cutoff, int k);

// Per-base error rates of the library, by quality class. `all` stands in where the reads carry no qualities;
// a class of which no base could be measured has rate 1: nothing vouches for its bases.
struct ErrorRates {
    double all = 0;
    double confident = 1, other = 1;   // upper bounds; used only when the reads carry qualities
    bool byQuality = false;
    double rawFalseShare = 0;          // falseShare() of the uncorrected reads, 0 = not measured
};

// Measured on the uncorrected reads where the truth is known: a base whose k-mers on both sides
// are solid is wrong when all k k-mers over it are below the cutoff and the solid k-mer before it
// has another solid continuation, and right when they are solid too.
ErrorRates measureErrorRates(const KmerCounter& counter, const SequenceStore& reads, int k, uint32_t cutoff,
                             int threads, double all);

struct Calibration {
    double solid = 0;        // solid k-mers of the rung
    double vacant = 0;       // vacant ends with an unbranched flank (each solid k-mer has two ends)
    double landOccupied = 0; // distinct witnesses from such an end onto an occupied k-mer
    double proposed = 0;     // distinct vacant-to-vacant joins
};

// Upper bound of the share of chance joins among the proposed ones; 1 without data.
double falseShare(const Calibration& c);

// One vacant end and what the reads say about it, reduced to numbers.
enum class Verdict { Admit, NoCalibration, FalseShare, SeveralPartners, Hairpin, SeveralSequences, WeakRival,
                     UnsureBases, MinorityRead };
const char* verdictName(Verdict v);

struct JoinEvidence {
    int partners = 1;        // distinct vacant ends reached, the larger of the two sides
    bool sameEnd = false;    // an end joined to itself
    int fragments = 1;       // fragments that spell the winning sequence
    int rivalFragments = 0;  // fragments that spell the runner-up between the same two ends
    int uncovered = 0;       // bases between the two flanks that no solid k-mer covers
    int weakRival = 0;       // largest count of a k-mer that disagrees with an uncovered base
    bool minorityRead = false;   // every witness, or every other holder of one of the ends (if any), leaves the majority
    double errorRate = 0;    // per base, over the uncovered bases (geometric mean of their survival)
    double flankRisk = 0;    // P(a flank base that only the witness's own fragment shows is wrong)
    bool rivalSameLength = true;   // the runner-up differs in letters only, not in length
};

// Probability that at least one uncovered base is wrong.
double wrongBaseProbability(const JoinEvidence& e);

// `lettersApart` (TESSERACT_LOCAL_FLOOR): whether two places are neighbours and which letters stand between them are two
// questions. Letters that the witnesses do not decide no longer refuse a join; the letter check of the finished records
// writes N there (base_certainty.h). A length they do not agree on, or a letter that others outvote, still refuses it.
Verdict decide(const JoinEvidence& e, double falseShare, bool lettersApart = false);

// TESSERACT_LOCAL_FLOOR=1: the floor of two reads is asked at each place (weak_kmer.cpp, credibleEnd).
bool localFloor();

struct Stats {
    int k = 0;
    uint32_t cutoff = 0;
    int mode = 0;
    size_t vacantEnds = 0, cleanEnds = 0;
    size_t witnesses = 0;    // reads from a clean vacant end to a clean vacant end
    size_t landTip = 0;      // to a vacant end whose own flank branches (not used)
    size_t landOccupied = 0; // distinct
    size_t joins = 0;        // distinct vacant-to-vacant joins
    size_t verdicts[9] = {};
    double falseShare = 1;   // the larger of this pass's and the uncorrected reads'
    size_t ownFlank = 0;     // admitted joins with a flank base only the witness's fragment shows
    size_t kmersAdmitted = 0;
    size_t chains = 0, chainsAdmitted = 0;   // TESSERACT_LOCAL_FLOOR: joins over lone words of several reads
    size_t adrift = 0;                       // admitted joins dropped again: islands that hang on nothing but islands
};

struct Admitted { Kmer key; uint32_t count; };

// Reads the counter's tables (after count(), before extractSolid()) and returns the k-mers to
// admit, each with its measured count. `molecules`: two mates that overlap are a witness as one text, too. mode 2 logs every join and the caller admits nothing.
std::vector<Admitted> findWitnessed(const KmerCounter& counter, const SequenceStore& reads, int k,
                                    uint32_t cutoff, int threads, int mode, Stats& stats, const MateWords* molecules = nullptr);

}  // namespace weakk
}  // namespace ts
