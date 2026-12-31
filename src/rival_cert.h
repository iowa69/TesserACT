// R2 rival certificates (TESSERACT_LOOP_RIVAL, TESSERACT_CHAIN_RIVAL; both default 0).
//
// The resolver's tie test refuses a pick whose best rival holds a third of its pairs or more
// (the tie ratio 3.0). Two kinds of rival are not a second destination at all, and the tie
// ratio cannot tell: their pairs are pairs the pick's own route already explains.
//
// LR, the loop rival. The rival's terminal is the nominating end's own unitig U, reached by a
// direct loop U -> ... -> U. It is scored with the pairs between OTHER members of the own chain
// and U (the chain's own adjacency), while the one observation that would show a second copy of
// U -- a fragment that starts in one copy and ends in the next -- is a same-unitig pair, which
// the support table never holds. That observation is counted here:
//   wrap     same-unitig forward/reverse fragments of U whose apparent length a (5' end of the
//            reverse mate minus 5' start of the forward mate) is impossible on one copy,
//            a < max(read lengths) - kWrapSlack, and for which P + a is a fragment length the
//            library produces, P = |U| - (k - 1) + interLen being the period of the loop.
//   lambda   the count the same geometry gives at a junction that exists: virtual junctions on
//            the library's single-copy control slots (forward read inside [y, y + |U|), reverse
//            mate inside [y + P, y + P + |U|)), each count divided by its unitig's depth over
//            the single-copy depth; mean and gamma shape by moments, as the tandem certificate
//            does for its threads.
//   nu       wrap-like fragments per window of |U| on single-copy sequence: what a locus without
//            a second copy shows.
// Posterior that no second copy follows, prior 1/2:
//     Poisson(w; nu) / (Poisson(w; nu) + [NegBin(scale * lambda, shape) + Poisson(nu)](w)),
// A second copy shows its own wrap fragments AND the noise every locus shows, so the
// alternative is the sum of the two counts (logSignalPlusNoise()), not the signal alone: with
// the signal alone a count of lambda + nu, just what a real copy shows, would be read as noise
// wherever nu is not small. scale = min(1, depth(U) / single-copy depth) x the anchor exposure
// of U (the share of the reads lying on U that the resolver anchored on it, as for the chain
// rival's arm; at most 1): both are exposures and can only lower the expected count. The
// noise rate is a genome-wide mean, and a locus may carry more of it; where it is not small
// against the expected count (nu > kMaxNoiseShare x scale x lambda) the two hypotheses are
// told apart by the noise model alone and the rule abstains. At 1 - alpha the rival is refuted
// and leaves the tie comparison.
//
// CR, the chain rival. The pick's terminal tP is the end of a partner chain C, the rival's
// terminal tQ is another member of C, and the rival's route distance is the pick's plus the
// distance C itself records from tP to tQ. Then the rival's pairs are the pairs the route
// "pick, then along C" predicts, unless the genome also holds the rival's own route: the arm
// (the unitigs of the rival's route that are neither on the pick's route nor in C) joined to
// `from` and to tQ. Three pair counts decide, each as detached (Poisson at the noise rate)
// against adjacent (negative binomial at what adjacent single-copy segments of the same
// geometry show on the control slots):
//   (b) from ~ tP    decisive for adjacent,
//   (c) arm ~ from   decisive for detached,
//   (d) arm ~ tQ     decisive for detached,
// and (a) tP is a single-copy unitig. The three posteriors are three ways the certificate can be
// wrong, so their product, not each of them, has to reach 1 - alpha. All four: the rival is
// subsumed, that is, it leaves the tie comparison. Its score is NOT given to the pick: a third
// candidate, about which nothing was tested, must still be beaten by the pick's own pairs
// (applyCertificates()).
// Exposure of the ends. `from`, tP and tQ are thinned the same way as the arm: each count's
// expectation is multiplied by the anchor exposure of every unitig it rests on.
// Exposure of (c) and (d). The resolver anchors a read on the unitig that owns most of its
// unique anchor words; an arm unitig little longer than the (k-1)-base overlaps with its
// neighbours owns few or none, and the reads on it are anchored next door. The control mean of
// each arm unitig is therefore thinned by the share of its reads the resolver did anchor on it
// (reads anchored there, over what the same number of bases shows on the single-copy controls,
// per copy; at most 1). An arm that holds no anchor has no expectation: its zero is silence, the
// posterior stays 1/2 and the rival is kept.
//
// Both rules only take a rival out of a tie. They never add a candidate, never lower a bar, and
// a posterior that is not decisive, or fewer than kMinControls control slots, leaves the tie
// ratio in force: the constant is the prior and the fallback.
//
// alpha. A wrong refutation joins across a real second copy (LR: one tandem unit missing) or
// through the wrong arm of a two-copy element (CR: a relocation); a wrong refusal leaves one
// contig end open. alpha = 0.01, as for the tandem certificate.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace ts {
namespace rival {

constexpr double kAlpha = 0.01;
constexpr int kMinControls = 64;          // control slots a decision needs
constexpr size_t kControlSlots = 256;     // control slots asked for
constexpr double kMaxShape = 20.0;        // the local rate is never taken as known better than CV 22%
constexpr double kMinShape = 0.5;
constexpr double kNoiseFloor = 1e-3;      // the noise rate is never taken below this
constexpr double kMaxNoiseShare = 0.25;   // a decision needs nu <= this share of the expected count
constexpr int kWrapSlack = 10;            // bases a fragment may be shorter than its longer read
constexpr int kOffsetTolBp = 10;          // CR offset identity: absolute tolerance ...
constexpr double kOffsetTolFraction = 0.05;   // ... and relative to the chain offset

// One same-unitig fragment in forward/reverse orientation, in the unitig's forward coordinates:
// the forward read covers [pos, pos + lenF), the reverse read ends (exclusive) at pos + apparent
// and covers [pos + apparent - lenR, pos + apparent).
struct SameFragment {
    int32_t pos = 0;
    int32_t apparent = 0;
    uint16_t lenF = 0, lenR = 0;
};
inline bool operator<(const SameFragment& a, const SameFragment& b) {
    if (a.pos != b.pos) return a.pos < b.pos;
    if (a.apparent != b.apparent) return a.apparent < b.apparent;
    if (a.lenF != b.lenF) return a.lenF < b.lenF;
    return a.lenR < b.lenR;
}

// ---- triggers -----------------------------------------------------------------------------------
// Oriented unitig ids as the resolver writes them: (unitig << 1) | orientation.

// LR: the rival's terminal is the nominating end's own unitig, entered in the orientation it is
// left in (a direct loop). The same unitig entered the other way round (an inverted loop) and
// any other unitig -- another member of the own chain included -- are not loop rivals.
inline bool loopTrigger(uint64_t from, uint64_t rivalTerminal) { return from == rivalTerminal; }

// CR: the pick's terminal tP is the end of its chain that faces the nominating end, and the
// rival's terminal tQ is another member of that same chain, met later in the same direction of
// travel and in the chain's own orientation. `chain` is the partner chain, jp and jq the
// positions of the two unitigs in it. Returns the direction of travel along `chain` (+1 from
// its front, -1 from its back), 0 when this is not a chain rival: a pick or rival outside a
// chain, the nominating end's own chain, different chains, a pick that is interior to its chain
// (the reversed arrangement), a rival entered against the chain's orientation.
int chainTrigger(uint32_t ownChain, uint32_t pickChain, uint32_t rivalChain, const std::vector<uint64_t>& chain,
                 size_t jp, size_t jq, uint64_t tP, uint64_t tQ);

// ---- LR ---------------------------------------------------------------------------------------

// A fragment whose apparent length is impossible on one copy and plausible across a loop of
// period P.
bool isWrap(const SameFragment& f, int period, int minPlausible, int maxPlausible);

// Wrap fragments among `frags` (the same-unitig fragments of U).
int wrapCount(const std::vector<SameFragment>& frags, int period, int minPlausible, int maxPlausible);

// The same count at a virtual junction: `frags` are the fragments of a single-copy unitig
// (sorted), the first copy is [y, y + lenU), the second [y + period, y + period + lenU). A
// fragment counts when its forward read lies inside the first, its reverse read inside the
// second, its true length is plausible and its apparent length across the junction
// (length - period) is impossible on one copy.
int virtualWrapCount(const std::vector<SameFragment>& frags, int y, int lenU, int period,
                     int minPlausible, int maxPlausible);

// Wrap-like fragments of a single-copy unitig: isWrap() and |apparent| < lenU (the noise count).
int wrapNoiseCount(const std::vector<SameFragment>& frags, int lenU, int period, int minPlausible,
                   int maxPlausible);

struct LoopEvidence {
    int wrap = 0;                 // w
    double lambda = 0;            // control mean, at single-copy depth
    double shape = kMaxShape;     // gamma shape of the local rate
    double scale = 1.0;           // min(1, depth(U) / single-copy depth)
    double exposure = 1.0;        // anchor exposure of U: reads anchored on it over what its bases should hold, at most 1
    double nu = kNoiseFloor;      // wrap-like fragments per window of |U| on single-copy sequence
    int controls = 0;             // control slots counted
};
struct LoopVerdict {
    bool refuted = false;         // no second copy follows, at 1 - alpha
    double posterior = 0.5;       // of "no second copy"
    const char* reason = "";      // "refuted", or why the rival is kept
};
// Refuted iff the posterior reaches 1 - alpha AND the noise is small against the expectation;
// a decisive-looking posterior under heavy noise is kept with reason "noise_not_small".
LoopVerdict decideLoop(const LoopEvidence& e, double alpha = kAlpha, int minControls = kMinControls);

// ---- OL ---------------------------------------------------------------------------------------

// TESSERACT_OWN_LOOP: does another copy of U follow U? Some molecules seem to lead from it to its own next copy: pairs that wrap, reads that run
// from U to U. A molecule that was put together wrongly does so too, and at a thin place it is one of few. What the two answers predict:
//   another copy  U holds two copies at least, so each has half of its depth, and at that depth the way from one to the next shows what the same
//                 way shows on single-copy sequence (control slots);
//   none          U is as deep as single unitigs are, and only strays lead back.
// Every number is learned from this library. The molecules are not heard when "none" is certain, 1 - alpha; a loop at normal depth has many.
struct OwnCopyEvidence {
    double depth = 0;             // of U, over what one copy has around it
    double depthShape = 0;        // gamma shape of that ratio (relativeShape()); 0: not known, the depth says nothing
    double rate = 0;              // of U, over the depth that the controls are given at
    struct Count { double seen = 0, lambda = 0, shape = kMaxShape, nu = kNoiseFloor; };   // as in LoopEvidence
    Count pairs, reads;
    int controls = 0;
};
struct OwnCopyVerdict {
    bool none = false;            // no other copy follows, at 1 - alpha
    double posterior = 0.5;       // of that
};
OwnCopyVerdict decideOwnCopy(const OwnCopyEvidence& e, double alpha = kAlpha, int minControls = kMinControls);

// Gamma shape of positive numbers around their mean, on the side of the wider spread by one standard error. 0 for fewer than two.
double relativeShape(const std::vector<double>& x);

// The wraps whose reads both lie inside U, as virtualWrapCount() counts them. A read that runs over an end of U shows by itself what follows:
// it is a thread, and one molecule is no two witnesses.
int insideWrapCount(const std::vector<SameFragment>& frags, int lenU, int period, int minPlausible, int maxPlausible);

// Molecules of a single-copy unitig that would thread from one copy of U to the next, if copies began at y and y + period: one of their reads
// begins in the first, ends in the second, and holds two words of `word` letters of either that are U's own (read_thread_evidence.h). U shares
// `shared` letters with its neighbours at each end.
int virtualThreadCount(const std::vector<SameFragment>& frags, int y, int lenU, int shared, int period, int word, int minPlausible, int maxPlausible);

// ---- CR ---------------------------------------------------------------------------------------

// |interRival - (interPick + chainOffset)| <= max(kOffsetTolBp, kOffsetTolFraction * chainOffset).
// `diff` receives interRival - (interPick + chainOffset).
bool offsetIdentity(long interRival, long interPick, long chainOffset, long* diff = nullptr);

// A half-open interval of read midpoints, relative to a junction origin.
struct Interval {
    int lo = 0, hi = 0;
};

// Fragments of a single-copy unitig (sorted) whose forward read's midpoint lies in one of
// `left` and whose reverse read's midpoint lies in one of `right`, both shifted by `origin`,
// with a plausible length: the pairs two adjacent segments of this geometry show.
int virtualPairCount(const std::vector<SameFragment>& frags, int origin, const std::vector<Interval>& left,
                     const std::vector<Interval>& right, int minPlausible, int maxPlausible);

struct PairEvidence {
    double n = 0;                 // pairs observed
    double lambda = 0;            // control mean for the same geometry, at single-copy depth
    double shape = kMaxShape;
    double scale = 1.0;           // exposure, at most 1
    double nu = kNoiseFloor;      // pairs two detached segments of this size show
    int controls = 0;
};
// Posterior of "adjacent" against "detached", prior 1/2. Adjacent segments show their own pairs
// and the noise (logSignalPlusNoise()). 0.5 when there is no expectation.
double posteriorAdjacent(const PairEvidence& e);
// The noise is small against the expected count of `e` (nu <= kMaxNoiseShare x scale x lambda).
bool noiseSmall(const PairEvidence& e);

struct ChainEvidence {
    bool pickSingleCopy = false;  // (a)
    bool hasArm = false;          // the rival's route has unitigs of its own
    PairEvidence pick;            // (b) from ~ tP
    PairEvidence armFrom;         // (c) arm ~ from
    PairEvidence armRival;        // (d) arm ~ tQ
};
struct ChainVerdict {
    bool subsumed = false;
    double pPick = 0.5;           // posterior of adjacent, from ~ tP
    double pArmFrom = 0.5;        // posterior of detached, arm ~ from
    double pArmRival = 0.5;       // posterior of detached, arm ~ tQ
    double pJoint = 0.125;        // the product of the three: all of them hold
    const char* reason = "";      // "subsumed", or why the rival is kept
};
ChainVerdict decideChain(const ChainEvidence& e, double alpha = kAlpha, int minControls = kMinControls);

// ---- the tie after the certificates -------------------------------------------------------------

// `scores` and `terminals` are the candidates of one side (terminal = the last oriented unitig
// of the route), `pick` the best one, `certified[i]` non-zero where a certificate took route i
// out (a refuted loop rival, a subsumed chain rival). A rival terminal leaves the comparison
// only when EVERY route to it that is near-tied with the pick (score > 0 and
// score x tieRatio >= the pick's score) is certified: parallel routes to one terminal carry the
// same pairs, so one arm that is not shown detached keeps the terminal a rival. Then those
// routes are set to 0. The pick's score is never raised: a removed rival's pairs are not added
// to it, so every other candidate still faces the tie ratio against the pick's own pairs.
// `removed[i]` is set for the routes taken out, `second` receives the best remaining score of
// a route other than the pick (-1 when there is none). Returns the number of terminals removed.
size_t applyCertificates(std::vector<double>& scores, const std::vector<uint64_t>& terminals, size_t pick,
                         const std::vector<uint8_t>& certified, double tieRatio, std::vector<uint8_t>& removed,
                         double& second);

// ---- shared -----------------------------------------------------------------------------------

// Mean and gamma shape (by moments, clamped to [kMinShape, kMaxShape]) of control counts. The mean
// is never below half a count over all the slots. Poisson or tighter spread: kMaxShape.
void controlMoments(const std::vector<double>& counts, double& mean, double& shape);

double logPoisson(double n, double mean);
// Negative binomial with gamma shape r and mean m.
double logNegBin(double n, double r, double m);
// log P(n) for n = signal + noise: signal negative binomial (shape r, mean m), noise Poisson(nu),
// independent. The exact convolution; n is rounded to a whole count.
double logSignalPlusNoise(double n, double r, double m, double nu);

}  // namespace rival
}  // namespace ts
