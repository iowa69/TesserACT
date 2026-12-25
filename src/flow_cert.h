// Flow certificate (TESSERACT_DEEP_PASS, default 0): may a unitig that is deep for the genome carry a join?
//
// The resolver calls a unitig a repeat when it is deeper than 1.6 x the genome's single-copy depth, so every
// replicon above that depth is a repeat from end to end and no join inside it is ever evaluated. Depth cannot tell
// ten copies of one place from one copy of ten places. What tells them apart is where the copies GO:
//
//   flow       x(A->t) = pairs and threads that lead from chain end A to destination t, over the number the library
//              shows per unit of depth in that geometry (rho x exposure). It is a depth.
//   share      s(A->B) = x(A->B) / sum of x(A->t) over every destination the graph or the pairs offer. A lower
//              confidence bound is used: a destination with zero events keeps the flow zero events allow.
//   depth      the same question asked of the arms themselves: the picked arm must also hold the majority of the arms' own
//              depth. Events are counted at the junction, over a few hundred bases that a coverage dropout can empty; the
//              depth of an arm is read along the whole arm. Two replicons of similar depth, each with a dropout at one
//              junction, show two clear and opposite majorities of events, and only the arms' depth contradicts them.
//   whole      phi = the fraction of copies at a junction that carry the WHOLE path on both sides of it. If a
//              fraction s of the copies of u came from X and a fraction t of them goes on to Y, at least s + t - 1 of
//              them are X-u-Y (pigeonhole). u may have other copies elsewhere: the path spelled is then still a path
//              that exists, and most of the copies follow it. wholeAtJunction() carries this along a growing chain.
//
// A join needs the majority (1/2) of the copies on both sides and phi >= 1/2. 1/2 is the meaning of "majority", not a
// tuned value. No depth level, no genome-wide median and no plasmid model enters: depth cancels in every ratio.
#pragma once

#include <utility>
#include <vector>

namespace ts {
namespace flowcert {

constexpr double kAlpha = 0.01;         // one-sided error of each share bound, as for the other certificates
constexpr double kMajority = 0.5;
constexpr int kMinControls = 30;        // junctions the library must supply; with fewer the pass does not run
constexpr double kMinShape = 0.5, kMaxShape = 20.0;   // the local rate is never taken as known better than CV 22%

// A junction the first pass made: pairs seen, pairs expected (exposure x depth, before rho).
struct Control { double n = 0, expected = 0; };
struct Calibration {
    bool ready = false;
    int controls = 0;
    double rho = 1.0;                   // events per expected event
    double shape = kMinShape;           // gamma shape of the local rate (over-dispersion of the counts)
    double dropout = 1;                 // upper bound (1 - kAlpha) of the share of junctions with under half their events
    double depthShape = 0;              // gamma shape of a unitig's depth around its replicon's; 0: not measured, `shape` is used
};
// Rate = total seen / total expected; shape by moments. Junctions that expect less than one event carry no information
// about the rate and are not controls. Not ready below `minControls`.
Calibration calibrate(const std::vector<Control>& controls, int minControls = kMinControls);

// Neighbours of the first pass's chains hold the same copies, so their two depths are two draws of one law. For
// gamma draws of shape s, E[((a - b) / (a + b))^2] = 1 / (2s + 1). The square is taken one standard error high (few pairs do
// not make a narrow law); same limits as `shape`. 0 below `minControls` pairs.
double depthShape(const std::vector<std::pair<double, double>>& neighbours, int minControls = kMinControls);

// One destination of a chain end. `n` events seen, `exposure` = events expected per unit of depth (rho not applied).
// `cap` = depth of the thinnest graph piece only this destination uses: no more flow than that can pass (< 0: unknown).
struct Arm { double n = 0, exposure = 0, cap = -1; };

// Lower (1 - alpha) bound of the share of `pick` among pick + rivals. A rival's flow is Gamma (n + 1/2 events), times
// the local rate; where its cap is lower than that, the cap. A rival with neither exposure nor cap could hold
// anything: 0. A pick without events: 0.
double shareLowerBound(const Arm& pick, const std::vector<Arm>& rivals, const Calibration& cal, double alpha = kAlpha);
// The same for the depths of parallel arms between one pair of ends (which interior to spell).
double depthShareLowerBound(double pick, const std::vector<double>& rivals, const Calibration& cal, double alpha = kAlpha);

// The depth of an arm that belongs to one of its ends. `difference`: something was taken off.
struct ArmDepth { double mean = 0, var = 0; bool difference = false; };
ArmDepth armDepth(double depth, const Calibration& cal);   // the whole arm; spread `cal.depthShape`
// The same after what the events show going to other ends (`elsewhere`) is taken off, 0 at least. The variances of both
// numbers add up while the mean shrinks, so where most of an arm belongs elsewhere little is known of the rest.
ArmDepth armDepthLeft(double depth, const std::vector<Arm>& elsewhere, const Calibration& cal);
// The same bound for the picked arm's own depth among all arms'. No rival: 1. With a difference among
// the arms it is the better of two bounds: the gamma law, a rival's difference taken at its standard error
// at least (a noisy zero must not clear the way); and the largest s for which (1 - s) pick - s rest is above zero by the
// normal quantile of its own standard error (Fieller), which describes a difference near zero better and a clear one worse.
// Their error: this bound only decides where the events have already shown a majority, and they show a false one where a
// junction has lost its reads. A side is wrong when both happen, so with P(lost) <= cal.dropout the bound may be wrong with
// probability alpha / cal.dropout (never more than 1/2: the estimate itself must show the majority).
double armDepthShareLowerBound(const ArmDepth& pick, const std::vector<ArmDepth>& rivals, const Calibration& cal, double alpha = kAlpha);

// P(this many events or fewer) if every copy of the end (depth `depth`) goes to the pick, negative binomial with the
// library's own rate and spread. Below kAlpha the end holds copies that go where neither the graph nor the pairs show:
// refused. (A chromosome end beside a 10x unitig shows a tenth of the events that unitig's depth predicts.)
double allCopiesTail(const Arm& pick, double depth, const Calibration& cal);

// Fraction of the copies at a junction A->B that carry all of chain A and all of chain B. phiA, phiB = the fraction of the
// copies of the two facing unitigs that carry their whole chain (1 for a single unitig); shareA = share of A's copies that go
// to B, shareB = share of B's copies that come from A.
double wholeAtJunction(double phiA, double shareA, double phiB, double shareB);
// The same fraction at the far end of chain A after the join (`farA` before it).
double wholeAtFarEnd(double farA, double phiA, double shareA, double atJunction);

// Regularised incomplete beta function and its inverse (exposed for the tests).
double incompleteBeta(double a, double b, double x);
double betaQuantile(double a, double b, double p);

}  // namespace flowcert
}  // namespace ts
