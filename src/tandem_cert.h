// F1 (TESSERACT_TANDEM_CERT, default 1 since 1.8.0b2; 0 = off): tandem copy-number certificate.
//
// A short tandem array is, in the unitig graph, a repeat node R with a loop body B:
//
//        A -> R -> E          entry A, exit E
//             R -> B -> R     B is attached to R at both of its ends and to nothing else
//
// so the genome reads A R (B R)^n E for some n >= 0. The resolver's enumeration never extends a
// route to a node it already holds: the only route it can offer is A R E (n = 0), and the
// fix 7 revisit guard refuses it because n was never measured. This module measures it.
//
// Evidence, per locus, from the resolver's own reads (corrected, mask-respecting):
//   threads  exact single reads that contain R plus kFlank bases on each side, classified by
//            which neighbour those bases belong to: A-R-B, B-R-E, B-R-B, A-R-E ("other" when a
//            flank matches no neighbour). Counted per FRAGMENT: two mates that show the same
//            pairing are one observation. Unlike the exact-read-thread fallback this needs no
//            anchorable endpoint: the array may be longer than a read.
//   ratio    the reads-only k-mer depth of B over that of R (occurrences of their k-mers in the
//            reads; the ladder's carry weight is in neither). R occurs n + 1 times and B n times
//            at ONE place of the genome, so the ratio is n / (n + 1) whatever the local coverage
//            is: nothing in it is scaled by the depth of the flanks.
//   variants fragments that contain R with 1..kNearMismatches substitutions: units of a
//            near-identical family, which exact counting cannot see.
// Calibration, per run, from the library itself (windows evenly spaced over single-copy unitigs):
//   lambda   fragments containing a window of the same length (|R| + 2 kFlank), each count divided
//            by its unitig's depth over the single-copy depth: the count a pairing that occurs once
//            is expected to show. Its dispersion (a gamma mixing shape, by moments) is fitted on
//            the same windows.
//   ratio    the same statistic on single-copy sequence laid out like a one-copy array: the depth
//            of a window with as many k-mers as B over the summed depths of the two windows with
//            as many k-mers as R on either side of it. Its median is what n = 1 looks like in
//            this library, and its spread is the spread the ratio has here.
//   noise    the share of the fragments through a control window (flank bases carried) whose flank
//            bases are not the genome's: how often a read shows a pairing that is not there.
//   variants the share of near matches among the fragments on the same control windows.
// Every calibration of a locus depends on that locus alone (the lengths of its R and B), never on
// which other loci the run has.
//
// Decision: a posterior over n in 0..kMaxCopies (flat prior), see decide(). n is certified only
// when its posterior reaches 1 - alpha, the reads alone already favour it, no exact read
// contradicts it, the flanks are single-copy, and the locus fits the model; otherwise the verdict
// is "undecided" and the caller keeps what it did before (the guard, the tie).
//
// alpha. Certifying a wrong n writes an indel of one unit (55-159 bp on the libraries this was
// built on) into a contig; it never joins the wrong neighbours. Refusing a right n leaves one
// contig end open. With loss L_w for the first and L_r for the second, certifying is the smaller
// expected loss when (1 - P) L_w < P L_r, i.e. P > L_w / (L_w + L_r). The default prices a written
// indel at 99 open ends (L_w = 99 L_r): alpha = 0.01.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>

namespace ts {
class UnitigGraph;
class SequenceStore;

namespace tandem {

constexpr int kFlank = 2;                     // bases of each neighbour a thread read carries beyond R
constexpr double kAlpha = 0.01;               // see above
constexpr double kNoise = 0.02;               // noise exposure where the library gave none (decide() on bare counts)
constexpr int kMaxCopies = 12;                // hypotheses n = 0..kMaxCopies; the bound itself is never certified
constexpr int kMaxCertified = 1;              // the largest n a certificate may carry: n >= 2 has never been checked
                                              // against a known array (TESSERACT_TANDEM_CERT_MAX_COPIES raises it)
constexpr int kMinWindows = 30;               // calibration windows a decision needs
constexpr size_t kThreadWindows = 256;        // control windows per thread-string length
constexpr size_t kRatioRegions = 256;         // control layouts for the depth ratio
constexpr size_t kRatioRegionKmers = 1024;    // k-mers per control layout: R, B, R laid out inside it
constexpr double kMaxRateShape = 20.0;        // the local rate is never taken as known better than CV 22%
constexpr double kMinRateShape = 0.5;
constexpr double kDepthOddsCap = 10.0;        // the depth ratio may move the odds between two n by at most this
constexpr double kThreadFloor = 0.90;         // the reads alone must already give the certified n this posterior
constexpr double kFitP = 0.01;                // a locus whose data the certified n would show this rarely is refused
constexpr int kMinAttach = 4;                 // fragments that must attach what the certified n says is present ...
constexpr int kMinAttachSide = 1;             // ... and at least this many on each side of the body
constexpr int kMaxContrary = 1;               // fragments on an excluded pairing that noise may ever explain
constexpr int kNearMismatches = 3;            // substitutions by which a variant unit may differ from R
constexpr int kMinNear = 2;                   // fewer variant fragments than this are never a family
constexpr int kMinNearSeed = 11;              // a census needs four exact seeds of at least this length in R

// One simple tandem loop, oriented so that R is traversed forward: A -> R -> E and R -> B -> R.
// Ids are (unitig << 1) | orientation, as in the resolver.
struct Locus {
    uint64_t R = 0, B = 0, A = 0, E = 0;
};

// TC (TESSERACT_TANDEM_COUNT): the lengths of the pairs that hold the array.
//
// A pair with one mate in the entry flank and the other in the exit flank measures the array: with a bases
// from its outer end to R and e bases from R's end to its other outer end, its fragment is
//     a + core(n) + e,   core(n) = |R| + n * period,
// and only an n that makes these lengths ones the library produces can be right. Given the local rate rho of
// fragments, the pairs are a Poisson process over (a, e) with density rho * f(a + core(n) + e), so
//     log L(n) = sum_i log f_i(n) - (r + C) log(r / mean + Z(n) / Z(1)),   Z(n) = sum over all (a, e) of f,
// where f is the library's own distribution of fragment lengths, C the number of pairs, and rho has been
// integrated out over the gamma distribution (mean, shape r) that hidden known joins of this library show:
// stretches of single-copy sequence treated exactly like the locus, core(1) bases hidden between two flanks.
// The second term is what the absent pairs say: a longer array lets fewer fragments across.
// The same hidden joins say how far this kind of evidence can be trusted here: `weight` is the factor that
// keeps a copy number off by one period from winning at more than alpha of them, and `fitP` how often a known
// join would leave its true length for a free one by as much as this locus leaves n.
// No fragment decides alone: every comparison is made without the fragment that speaks loudest for the winner, and
// the odds must hold when all fragments here are longer or shorter by `shift`, the most by which the mean length of a
// stretch of this genome leaves that of the library.
// What the lengths may do: certify a count of their own (Verdict::byPairs, "certified_by_pairs"), or refuse the one
// that the reads certify, when a second fragment confirms that it fits no hidden join or that another count is
// the right one. Whatever they leave undecided is decided by the reads as if there were no lengths.
struct PairSpan {
    bool have = false;                   // calibrated, and core(1) within reach of the library's fragments
    std::vector<std::array<int, 2>> ae;  // distinct pairs (a, e)
    int repeat = 0, period = 0;          // |R|; |R| + |B| - 2 (k - 1)
    int maxA = 0, maxE = 0;              // the largest a and e a pair could show at these flanks
    std::shared_ptr<const std::vector<double>> length;   // f, indexed by fragment length; > 0 everywhere
    double mean = 0, shape = 1;          // pairs across a hidden join of this layout at the locus' depth
    int joins = 0;                       // hidden joins used
    double weight = 1;
    int shift = 0;                       // bases, see above
    std::vector<double> freeGain;        // hidden joins: log L(best free length) - log L(true length), ascending
    std::vector<double> freeGainWithoutLoudest;   // the same without the fragment that favours the free length most
};

// log L(n), n = 0..maxCopies, unweighted.
std::vector<double> pairLogLikelihood(const PairSpan& s, int maxCopies);
// log L(best) - log L(n), n = 0..maxCopies, each with all pairs or without the one that favours `best` most, whichever
// is less; `shift`: fragments here are longer than the library's by this much.
std::vector<double> pairOddsWithoutLoudest(const PairSpan& s, int best, int maxCopies, int shift);
// log L(best free core length) - log L(core).
double pairFreeGain(const PairSpan& s, int core);
double pairFreeGainWithoutLoudest(const PairSpan& s, int core);   // 0 with fewer than two pairs

// What decide() reads. Counts are fragments (both mates, both strands; two mates count once).
struct Evidence {
    double ab = 0, be = 0, bb = 0, ae = 0;   // A-R-B, B-R-E, B-R-B, A-R-E
    double other = 0;                        // R with a flank that matches no neighbour
    // threads: the library's single-copy expectation for this thread-string length
    double lambda = 0;                       // mean fragments per control window (at single-copy depth)
    double rateShape = kMaxRateShape;        // gamma shape of the local rate around it
    int threadWindows = 0;
    double noise = 0;                        // calibrated noise exposure; 0 = none (Params::noise is used)
    // CT (TESSERACT_TANDEM_CONTRARY): the counts `noise` was estimated from, (stray + 1/2) / (carried + 1):
    // fragments through the control windows with their flank bases carried, and those of them whose
    // flank bases are not the genome's. Both 0 = the exposure is not known with its uncertainty.
    double noiseCarried = 0;
    double noiseStray = 0;
    // the flanks: both must be single-copy unitigs. `scale` is their depth over the single-copy depth.
    bool flanksSingleCopy = false;
    double scale = 1.0;
    // the depth ratio B / R and its calibration on one-copy layouts of single-copy sequence
    bool haveRatio = false;
    double bodyDepth = 0;                    // reads-only k-mer depth of B
    double repeatDepth = 0;                  // ... of R (all of its occurrences together)
    double ratio = 0;                        // B / R as compared with the calibration (same half-count smoothing)
    double ratioCenter = 0;                  // log of the ratio one copy shows in this library (about log 1/2)
    double ratioSd = 0;                      // spread of the log ratio around it
    std::vector<double> ratioDev;            // (log ratio - ratioCenter) of every control layout, ascending
    // variant units: fragments with R exactly and with R at 1..kNearMismatches substitutions; the
    // near matches per exact match that read errors alone produce in this library (pooled over the
    // single-copy control windows of the same length); and how often such a window shows at least
    // the locus' share of near matches
    bool haveNear = false;
    double exactReads = 0, nearReads = 0;
    double nearRate = 0;
    double nearP = 1.0;
    int nearWindows = 0;
    PairSpan pairs;                          // TC: empty unless Params::count != 0
};

struct Params {
    int count = 0;                       // TC: 1 = the pair lengths take part in the decision; 2 = audit: decided as 0,
                                         // what 1 would have decided is reported in Verdict::counted*
    double alpha = kAlpha;
    double noise = kNoise;
    int maxCopies = kMaxCopies;
    int minWindows = kMinWindows;
    int maxCertified = kMaxCertified;
    // CT (TESSERACT_TANDEM_CONTRARY, default 0): how many fragments on an excluded pairing noise may explain.
    // 0 = the release allowance min(kMaxContrary, floor(noise * fragments)); 1 = the exact tail
    // (contraryTail below) against alpha; 2 = audit: decided as 0, the tail and what 1 would have
    // decided are reported in the verdict.
    int contrary = 0;
};

struct Verdict {
    int copies = -1;              // the certified n; -1 = undecided
    int best = -1;                // posterior mode
    double pBest = 0;
    int runnerUp = -1;
    double pRunnerUp = 0;
    double pThreads = 0;          // the posterior of `best` from the thread counts alone
    // Fit of the locus under `best` (1 where a check does not apply):
    double ratioP = 1.0;          // best >= 1: how often a control layout lies as far from its centre as B/R lies
                                  // from what `best` predicts. best = 0: how often one copy shows a ratio this
                                  // low (the body must NOT look like a copy: this one has to be small)
    double totalP = 1.0;          // two-sided: the number of attaching fragments
    double balanceP = 1.0;        // two-sided: A-R-B against B-R-E (best >= 1)
    double fitP = 1.0;            // the checks together (Fisher's combination with the variant share's nearP;
                                  // without ratioP for best = 0)
    double nearLimit = 0;         // near-match fragments above this are better explained by one variant copy
                                  // of R than by read errors
    const char* reason = "";      // "certified", or why not
    std::vector<double> posterior;   // n = 0..maxCopies
    // CT (Params::contrary != 0; unchanged defaults otherwise):
    double contrary = 0;          // fragments on the pairings `best` excludes
    double contraryP = 1.0;       // P(X >= contrary) for noise alone (contraryTail)
    bool contraryCalibrated = false;   // the exposure came with its counts and enough control windows
    int contraryCopies = -1;      // audit (Params::contrary == 2): the copy number mode 1 would have certified
    const char* contraryReason = "";   // ... and its reason; "" when the release allowance was not exceeded
    // TC (Params::count):
    double pairMargin = 0;        // log odds of the best n over the best other n, without the loudest pair and at the worst local
                                  // shift: from the lengths alone over a larger n, from lengths and reads over a smaller one
    int pairBest = -1;            // the n that lengths and reads together prefer
    double pairFitP = 1.0;        // how often a hidden known join leaves its true length by as much
    double pairMisfitP = 1.0;     // the same without the loudest pair: a single odd fragment refutes nothing
    bool byPairs = false;         // the lengths settle pairBest
    int countedCopies = -1;       // audit (count == 2): what mode 1 would have certified ...
    const char* countedReason = "";   // ... and its reason
};

// CT. The probability that noise alone puts at least `contrary` fragments on the pairings a
// hypothesis excludes, when `fragments` fragments were classified at the locus:
//     X | eta ~ Poisson(eta * fragments),
// with the exposure eta known only through its calibration counts: eta ~ Gamma(stray + 1/2,
// carried + 1), whose mean is the estimate decide() uses. X is then negative binomial, and the
// tail is exact. The plug-in Poisson tail at the estimate is computed too and the SMALLER of the
// two is returned: for one fragment the uncertainty lowers the tail (Jensen), for more it raises
// it, and a thinly measured exposure must never widen the allowance.
// Depth: nothing here is scaled by a genome-wide depth. `fragments` is the locus' own count, so the
// allowance follows the local abundance of the replicon: at alpha = 0.01 and eta = 0.003 one
// fragment is explained from 4 classified fragments upward (0.3x of a 13-fragment locus) and at
// every higher depth; two never are (kMaxContrary).
double contraryTail(double contrary, double fragments, double noise, double stray, double carried);

// The decision. Pure: no graph, no reads.
//
// Threads. All four pairings at one locus share the same R, so the same local rate x (fragments
// per occurrence of a pairing). A pairing has exposure 1 per occurrence the hypothesis gives it and
// `noise` when it gives it none:
//     n = 0:   A-R-E 1;            A-R-B, B-R-E, B-R-B noise
//     n = 1:   A-R-B 1, B-R-E 1;   B-R-B, A-R-E noise
//     n >= 2:  A-R-B 1, B-R-E 1, B-R-B n-1;   A-R-E noise
// counts are Poisson(exposure * x), and x has the library's gamma distribution (shape rateShape,
// mean scale * lambda). x integrates out in closed form, so the locus' own attachment counts
// sharpen or flatten what an absent B-R-B means: at a locus that is thinly read, seeing no
// B-R-B read says little.
// Depth. log(B / R) is normal around ratioCenter + log(2n / (n + 1)) with the library's spread
// (n >= 1: R occurs n + 1 times and B n times; the calibration is the n = 1 layout). The copies
// lie side by side and share one coverage, so nothing averages out over them, and no flank depth
// enters. For n = 0 (the body is not on this path at all) the ratio is uninformative below what
// one copy shows. No likelihood ratio from depth may exceed kDepthOddsCap: depth confirms what the
// reads say, it does not carry a certificate.
// Certified only if all of:
//   - calibration: enough control windows for the threads, the ratio and the variant census;
//   - both flanks are single-copy unitigs (a pooled neighbourhood is several loci counted as one);
//   - posterior >= 1 - alpha;
//   - n <= maxCertified, and n below the bound;
//   - the threads alone give n at least kThreadFloor;
//   - the pairings n says are absent carry no more fragments than noise explains
//     (min(kMaxContrary, floor(noise * fragments)); with Params::contrary = 1 and a calibrated
//     exposure: at most kMaxContrary, and contraryTail() >= alpha);
//   - at least kMinAttach fragments attach what n says is present, kMinAttachSide of them on each
//     side of the body (and one B-R-B fragment for n >= 2);
//   - the locus fits the model. None of these is something n shows less often than kFitP, and
//     neither are they taken together (Fisher's combination): B/R is where n puts it (R really
//     occurs n + 1 times for n bodies); the number of attaching fragments; their split between the
//     two sides of the body; the share of near matches of R against single-copy windows.
//   - no variant unit: the near matches of R are not better explained by one variant copy of R
//     (as many fragments again as one exact copy shows) than by read errors at the library's rate.
//     A variant unit is what graph simplification folds into R: a copy the exact counts cannot see.
Verdict decide(const Evidence& e, const Params& p = Params{});

// Every simple tandem loop of the graph (live nodes only), in ascending order of R's unitig.
std::vector<Locus> findLoci(const UnitigGraph& graph);

struct LocusResult {
    Locus locus;
    Evidence evidence;
    Verdict verdict;
};

class Table {
public:
    std::vector<LocusResult> loci;

    void index();

    // The locus whose repeat node is unitig `r`, or nullptr.
    const LocusResult* at(uint32_t r) const;

    // The certified number of body copies for a route that enters oriented node `R` from
    // `entry`, leaves it to `exit`, and whose pruned loop starts with `body`. -1 when the four
    // nodes are not one certified locus (either orientation).
    int copies(uint64_t entry, uint64_t R, uint64_t body, uint64_t exit) const;

    // For a locus certified at exactly one copy: the successor of `R` that the certificate
    // rules out for a route arriving from `tail` (the exit when tail is the entry flank, the
    // body when tail is the body; either orientation). false when no certificate applies.
    bool refutedSuccessor(uint64_t tail, uint64_t R, uint64_t& refuted) const;

private:
    std::unordered_map<uint32_t, size_t> byRepeat_;
};

// Finds the loci, counts the evidence in one pass over the reads, calibrates and decides.
// `singleCopy[u]` marks the unitigs the calibration windows may be taken from (the resolver's
// anchorable, non-repeat unitigs near the single-copy depth), which are also the only unitigs a
// certified locus may have as flanks; `theta` is that depth.
Table build(const UnitigGraph& graph, const SequenceStore& reads, const std::vector<uint8_t>& singleCopy,
            double theta, int threads, const Params& params = Params{});

// The control slots of the calibration, for the other library-calibrated rules (R2: rival_cert.h,
// gapfill_thread.h): up to `want` distinct windows of `len` bases, evenly spaced over the
// unitigs marked in `ok`, as (unitig, offset). The same windows build() calibrates on.
std::vector<std::pair<uint32_t, uint32_t>> controlSlots(const UnitigGraph& graph, const std::vector<uint8_t>& ok,
                                                        size_t len, size_t want);

}  // namespace tandem
}  // namespace ts
