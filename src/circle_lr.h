// Circle against linear end, as a likelihood test (TESSERACT_CIRCLE_LR; default 0 = off, 1 = act, 2 = audit).
//
// The release's circle verifier aligns reads without gaps and counts a read clipped within 3 bases of the join
// as a read against the circle. A read whose polymerase slipped in a homopolymer at the join is such a read,
// although it runs straight through the join. This module asks the question directly.
//
// Read model. generate(R, s): a read starts at base s of the reference R and copies it; before each base it may
// skip (deletion) or insert, with probabilities that depend on the length of the homopolymer run the base is in.
// P(read | circle) sums over every alignment (forward algorithm). P(read | exit at b) is the same process stopped
// at boundary b, the rest of the read being unrelated sequence (each base 1/4). A read that never reaches b has
// the same probability under both, so it says nothing: no anchor length or clip length is needed.
//
// Direction. A read can lose phase behind a homopolymer: every base read after it is unreliable, the errors are the
// same in many reads, and the read looks as if it left the circle there. It cannot do that to what was read before.
// A molecule with foreign sequence beside the join is seen from both strands, so each side is judged only by the
// reads that would have started in the foreign sequence: forward reads for the record's first base, reverse reads
// for its last. What a read shows after it has crossed the join is no evidence of an exit.
//
// Evidence, one value per FRAGMENT (two overlapping mates are one molecule):
//   exits    a fragment through the join is an exit with probability q. Circle: q is drawn from the background
//            measured the same way on the interiors of the other contigs, or is any share of such a value: a place
//            may well show fewer exits than the others, and that is no evidence of an end. Linear end: q lies in [q0, 1], every
//            order of magnitude alike (density 1 / q, as for an array of unknown copy number), where q0 is what the
//            hardest false circle shows: a tandem array as deep as the candidate, flanked by sequence as shallow
//            as the shallowest of the library. Of n copies one shows each flank; if only one of the two flanks can
//            be seen the share over both sides is 1 / (2 n). An array has at least two copies.
//   through  the number of fragments through the join against the number through other places of the same circle.
//            Circle: the local expectation with the over-dispersion of the library. Linear end: a share f of it,
//            f uniform on [0, kMaxLinearShare].
//   pairs    fragments whose mates lie on both sides of the join against those whose mate lies on another record,
//            with their own background. A mate that is placed nowhere may lie in a flank that was not assembled, so
//            the same test is made a second time with those counted as elsewhere (background likewise); the pairs
//            add to the reads only what the less favourable of the two leaves.
// Decision: exits (reads and pairs together) and through must each favour the circle by kLoss : 1 (a wrong join
// costs 100 missed ones), and neither the reads nor the pairs may favour the linear end. All else stays open, with
// one exception: a circle the release's rule verifies, of the very sequence the reads chose, is taken back only by
// evidence of kLoss : 1 against it, not by silence (thin data = the release's behaviour).
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace ts {
namespace circlelr {

constexpr double kLoss = 100.0;            // price of a wrong circle in missed circles
constexpr double kMaxLinearShare = 0.3;    // the release's span / control floor: a linear end has less than this
constexpr int kMaxRun = 16;                // homopolymer lengths above this share one rate
constexpr int kSlipBand = 8;               // net indel a read may carry
constexpr int kEdge = 3;                   // bases around the two record ends where an exit may start
constexpr size_t kMinSites = 50;           // background sites below which there is no calibration
constexpr size_t kMinOwnSites = 4;         // sites on the candidate itself that give its expected count
constexpr double kPriorIndel = 1e-4;       // indel per run before any data
constexpr double kPriorWeight = 50.0;      // runs that prior is worth

// ---- read model --------------------------------------------------------------------------------
struct ErrorModel {
    double mismatch = 0.002;
    double extend = 0.1;                         // P(one more base | indel open)
    std::array<double, kMaxRun + 1> ins{}, del{};   // per run of length L (index), not per base
    ErrorModel() { ins.fill(kPriorIndel); del.fill(kPriorIndel); }
};
// Slip counts by run length: reads spanning a run of L that show L, fewer, more bases; indels of two or more.
struct SlipCounts {
    std::array<double, kMaxRun + 1> same{}, less{}, more{};
    double longer = 0;
    void add(const SlipCounts& o);
};
// Posterior means, each length borrowing kPriorWeight reads from the next shorter one; never falling with length.
void fitSlips(const SlipCounts& c, ErrorModel& m);

// A stretch of reference with its per-base indel probabilities.
struct Ref {
    std::string code;                  // 0..3, 4 = ambiguous
    std::vector<double> ins, del;      // before / of each base
    std::vector<char> inRun;           // run of >= 4: an inserted base repeats it
};
Ref makeRef(const std::string& bases, const ErrorModel& m);
Ref reversed(const Ref& r);

struct ReadProb { double through = 0, exit = 0; };   // natural logs
// Read (codes 0..3) starting at base x0 of r, give or take `band` (its net indel is at most kSlipBand); exit at one of the boundaries [bLo, bHi], each
// as likely (boundary b lies before base b). Only exits to the right; reverse both for the left.
ReadProb readProb(const std::vector<uint8_t>& read, const Ref& r, long x0, int band, long bLo, long bHi,
                  const ErrorModel& m);
// Where a molecule could leave the circle: to the right at the record's last base, to the left at its first. A
// record that closes on itself repeats its first k-1 bases at its end, so the two are k-1 bases apart.
struct ExitWindow { long rightLo = 0, rightHi = 0, leftLo = 0, leftHi = 0; };
ExitWindow exitWindow(long recordEnd);   // recordEnd = record length - circle length; 0 = the record's first base
struct ReadEvidence {
    double through = 0;           // log P(read | r)
    double right = 0, left = 0;   // log P(read | exit on that side) - log P(read | r)
    // Evidence for an exit: of the side the read would have started beyond.
    double exitLr(bool forward) const { return forward ? left : right; }
    // Against both: the smaller the surer the read crosses both places.
    double crossLr() const;
};
ReadEvidence readEvidence(const std::vector<uint8_t>& read, const Ref& r, const Ref& rrev, long x0, int band,
                          const ExitWindow& w, const ErrorModel& m);

// ---- background of the exit share ---------------------------------------------------------------
constexpr size_t kGrid = 400;
const std::array<double, kGrid>& qGrid();        // midpoints, log-spaced below 1/2 and mirrored above
const std::array<double, kGrid>& qWidth();
// log prod_i ((1-q) + q exp(lr_i)) on the grid.
std::vector<double> exitLikelihood(const std::vector<double>& lr);
std::vector<double> exitLikelihood(double through, double exits);
struct Background {
    size_t sites = 0;
    std::vector<double> density;       // posterior predictive density of q on the grid
    double mean = 0;
    bool ready() const { return sites >= kMinSites && !density.empty(); }
};
// Beta-binomial over sites, averaged over a flat grid of (mean, concentration): zero exits leave a rate above 0.
Background fitBackground(const std::vector<std::vector<double>>& siteLikelihoods, int threads = 1);

// ---- decision ------------------------------------------------------------------------------------
double exitShareFloor(double copies);             // q0 for an array of that many copies, at most 1/4
// Density of the exit share of a circle: with even odds that of the other places (q), or a cleaner one
// (u * q, u uniform on [0, 1]).
std::vector<double> atMostBackground(const Background& bg);
double exitLlr(const std::vector<double>& likelihood, const Background& bg, double q0);
double throughLlr(double through, double expected, double cv2);
struct Evidence {
    std::vector<double> fragmentLr;               // exitLr summed over the reads of each fragment near the join
    double through = 0, expected = 0, cv2 = 0;    // fragments through the join; expectation; its squared CV
    double copies = 1;                            // depth over the shallowest sequence of the library
    double pairsThrough = 0, pairsOut = 0;
    double pairsLost = 0;                         // pairs facing the join whose mate is placed nowhere
};
struct Verdict {
    bool decided = false;                         // false: no calibration, the caller keeps today's rule
    double exit = 0, throughLr = 0, pair = 0, q0 = 0;
    double pairLost = 0;                          // `pair` with the mates placed nowhere counted as elsewhere
    bool readsOk = false, pairsOk = false;
    bool circular() const { return decided && readsOk && pairsOk; }
    // One kind of evidence favours the linear end by kLoss : 1. Neither circular() nor against(): the test is silent.
    // `pairLost` is not asked: what is placed nowhere may be unassembled sequence of another molecule, and the
    // release's rule does not see it either.
    bool against() const;
};
// pairsLost: background of the pairs with the mates placed nowhere counted as elsewhere.
Verdict decide(const Evidence& e, const Background& reads, const Background& pairs, const Background& pairsLost);

// ---- which of several routes closes the circle -----------------------------------------------------
// logp[f][a] = log P(fragment f | route a). eps bounds the say of one fragment.
struct AlleleChoice {
    size_t best = 0;
    double margin = 0;     // log-likelihood over the runner-up
    double majority = 0;   // posterior probability that more than half of the molecules carry it
    bool decided = false;
};
AlleleChoice chooseAllele(const std::vector<std::vector<double>>& logp, double eps);

}  // namespace circlelr
}  // namespace ts
