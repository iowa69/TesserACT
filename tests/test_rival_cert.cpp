// R2 LR (TESSERACT_LOOP_RIVAL) and CR (TESSERACT_CHAIN_RIVAL): the rival certificates,
// src/rival_cert.{h,cpp}. The statistics and the decisions, on hand-made fragments and on the
// evidence measured at the loci the rules were built on.
//
// LR  wrap fragments: isWrap(), wrapCount(), the virtual junction of the controls, the noise count;
//     decideLoop(): a single-copy body of 527 bp behind a 511 bp loop with no wrap fragment is
//     refuted; MUST REFUSE a real duplication, bodies too short for a wrap fragment (no
//     expectation), a 356 bp body (P(0) = 0.027 > alpha), a 217 bp body, one wrap fragment
//     present, fewer than 64 controls; the depth as an exposure that only lowers; alpha.
// CR  offsetIdentity(): the chain's own offset, its tolerance; MUST REFUSE equal distances;
//     virtualPairCount(); posteriorAdjacent(); decideChain(): the bubble with a single-copy arm
//     and a detached two-copy arm is subsumed; MUST REFUSE a pick that is not single copy, an
//     arm linked to the source, an arm linked to the rival, an arm that holds no anchors (its
//     zero is silence), a thin pick, no arm, few controls.
// OL  (TESSERACT_OWN_LOOP) decideOwnCopy(): one stray molecule at a unitig of one copy's depth is none; MUST REFUSE a loop with its molecules, a
//     place too thin to tell, few controls; virtualThreadCount(), relativeShape().
// Shared: controlMoments(), the two likelihoods.
#include <cmath>

#include "rival_cert.h"
#include "test_env.h"
#include "test_v3_resolve_util.h"

using namespace v3r;
namespace rv = ts::rival;

namespace {

rv::SameFragment frag(int pos, int apparent, int lenF = 150, int lenR = 150) {
    rv::SameFragment f;
    f.pos = pos;
    f.apparent = apparent;
    f.lenF = static_cast<uint16_t>(lenF);
    f.lenR = static_cast<uint16_t>(lenR);
    return f;
}
std::string num(double x) { char b[48]; std::snprintf(b, sizeof b, "%.5f", x); return b; }

// ---- triggers --------------------------------------------------------------------------------------

uint64_t oid(uint32_t u, int o) { return (static_cast<uint64_t>(u) << 1) | static_cast<uint64_t>(o); }

void triggerTests() {
    std::printf("triggers\n");
    // LR: only the end's own unitig, entered as it is left.
    expect(rv::loopTrigger(oid(7, 0), oid(7, 0)) && rv::loopTrigger(oid(7, 1), oid(7, 1)), "LR: a direct loop back into the own unitig triggers");
    expect(!rv::loopTrigger(oid(7, 0), oid(7, 1)) && !rv::loopTrigger(oid(7, 1), oid(7, 0)), "LR MUST REFUSE an inverted loop: not triggered");
    expect(!rv::loopTrigger(oid(7, 0), oid(8, 0)) && !rv::loopTrigger(oid(7, 0), oid(3, 1)),
           "LR MUST REFUSE a rival that is another unitig, a member of the own chain included: not triggered");

    // CR: partner chain 5 = [10+, 11+, 12-, 13+]; the nominating end belongs to chain 2.
    const std::vector<uint64_t> chain = {oid(10, 0), oid(11, 0), oid(12, 1), oid(13, 0)};
    const uint32_t own = 2, part = 5, none = UINT32_MAX;
    expect(rv::chainTrigger(own, part, part, chain, 0, 2, oid(10, 0), oid(12, 1)) == 1,
           "CR: pick = the chain's front, rival = an interior member in the chain's orientation: +1");
    expect(rv::chainTrigger(own, part, part, chain, 3, 1, oid(13, 1), oid(11, 1)) == -1,
           "CR: the same from the chain's back, both entered reversed: -1");
    expect(rv::chainTrigger(own, part, 9, chain, 0, 2, oid(10, 0), oid(12, 1)) == 0, "CR MUST REFUSE a rival in a different chain");
    expect(rv::chainTrigger(own, part, none, chain, 0, 2, oid(10, 0), oid(12, 1)) == 0, "CR MUST REFUSE a rival in no chain");
    expect(rv::chainTrigger(own, none, none, chain, 0, 2, oid(10, 0), oid(12, 1)) == 0, "CR MUST REFUSE a pick in no chain");
    expect(rv::chainTrigger(part, part, part, chain, 0, 2, oid(10, 0), oid(12, 1)) == 0, "CR MUST REFUSE the nominating end's own chain");
    expect(rv::chainTrigger(own, part, part, chain, 1, 2, oid(11, 0), oid(12, 1)) == 0,
           "CR MUST REFUSE a pick interior to its chain (the reversed arrangement)");
    expect(rv::chainTrigger(own, part, part, chain, 0, 2, oid(10, 1), oid(12, 1)) == 0, "CR MUST REFUSE a pick entered at the chain's far end");
    expect(rv::chainTrigger(own, part, part, chain, 0, 2, oid(10, 0), oid(12, 0)) == 0, "CR MUST REFUSE a rival entered against the chain's orientation");
    expect(rv::chainTrigger(own, part, part, chain, 3, 1, oid(13, 1), oid(11, 0)) == 0, "CR MUST REFUSE the same from the back");
    expect(rv::chainTrigger(own, part, part, chain, 0, 0, oid(10, 0), oid(10, 0)) == 0 &&
           rv::chainTrigger(own, part, part, chain, 0, 7, oid(10, 0), oid(12, 1)) == 0 &&
           rv::chainTrigger(own, part, part, chain, 0, 2, oid(10, 0), oid(13, 0)) == 0,
           "CR MUST REFUSE positions that do not hold the two terminals");
}

// ---- LR ------------------------------------------------------------------------------------------

rv::LoopEvidence loop(int wrap, double lambda, double shape, double nu = 0.03, int controls = 256, double scale = 1.0) {
    rv::LoopEvidence e;
    e.wrap = wrap;
    e.lambda = lambda;
    e.shape = shape;
    e.nu = nu;
    e.controls = controls;
    e.scale = scale;
    return e;
}
bool kept(const rv::LoopVerdict& v, const char* reason) { return !v.refuted && std::string(v.reason) == reason; }

void loopStatisticTests() {
    std::printf("LR: wrap fragments\n");
    const int P = 511, lo = 60, hi = 1100;
    expect(!rv::isWrap(frag(100, 400), P, lo, hi), "a fragment that fits one copy is no wrap");
    expect(rv::isWrap(frag(400, -61), P, lo, hi), "the mate upstream of its read, 450 bp across the loop: a wrap");
    expect(rv::isWrap(frag(300, 100), P, lo, hi), "a fragment shorter than its reads, plausible across the loop: wrap-like");
    expect(!rv::isWrap(frag(300, 145), P, lo, hi), "reads that overlap by all but 5 bases: possible on one copy (slack 10)");
    expect(!rv::isWrap(frag(300, 100), P, lo, 600), "611 bp across the loop is no fragment of a library that ends at 600");
    expect(!rv::isWrap(frag(500, -470), P, lo, hi), "41 bp across the loop is below the library's shortest fragment");
    std::vector<rv::SameFragment> onU = {frag(100, 400), frag(400, -61), frag(300, 145), frag(380, -100), frag(10, 300)};
    expect(rv::wrapCount(onU, P, lo, hi) == 2, "wrapCount: two of five");

    // The virtual junction: the first copy is [y, y + 527), the second starts 511 further on.
    const int y = 1000, lenU = 527;
    std::vector<rv::SameFragment> ctl = {
        frag(y + 350, 450),    // forward read in copy 1, reverse read in copy 2: counted
        frag(y + 370, 420),    // the same
        frag(y + 100, 450),    // reverse read starts before the second copy
        frag(y + 400, 450),    // forward read runs past the end of copy 1
        frag(y + 350, 1200),   // no fragment of this library
        frag(y - 50, 700),     // forward read starts before copy 1
        frag(y + 20, 660),     // across the junction, but 149 bp apparent: possible on one copy
    };
    std::sort(ctl.begin(), ctl.end());
    expect(rv::virtualWrapCount(ctl, y, lenU, P, lo, hi) == 2, "virtualWrapCount: only fragments with a read inside each copy");
    expect(rv::virtualWrapCount(ctl, y + 5000, lenU, P, lo, hi) == 0, "virtualWrapCount: none at another origin");
    expect(rv::virtualWrapCount({}, y, lenU, P, lo, hi) == 0, "virtualWrapCount: no fragments, no count");

    std::vector<rv::SameFragment> single = {frag(100, 400), frag(5000, -61), frag(700, 100), frag(900, -700)};
    expect(rv::wrapNoiseCount(single, lenU, P, lo, hi) == 2, "wrapNoiseCount: wrap-like fragments shorter than the body");
    expect(rv::wrapNoiseCount(single, 90, P, lo, hi) == 1, "wrapNoiseCount: bounded by the body length");
}

void loopDecisionTests() {
    std::printf("LR: decideLoop()\n");
    {   // Single-copy body of 527 bp, loop of 511 bp, no wrap fragment where 15 are expected.
        const rv::LoopVerdict v = rv::decideLoop(loop(0, 15.0, 13.0));
        expect(v.refuted && v.posterior >= 0.99 && std::string(v.reason) == "refuted", "527 bp body, lambda 15, no wrap: refuted (" + num(v.posterior) + ")");
        expect(rv::decideLoop(loop(0, 10.13, 19.5, 0.0294)).refuted, "lambda 10.1, shape 19.5: refuted");
        expect(rv::decideLoop(loop(0, 18.4, 13.6, 0.028)).refuted && rv::decideLoop(loop(0, 26.9, 10.5, 0.14)).refuted,
               "the other long bodies measured, a noisier library included: refuted");
    }
    {   // MUST REFUSE: a real duplication shows the wrap fragments.
        const rv::LoopVerdict v = rv::decideLoop(loop(12, 15.0, 13.0));
        expect(kept(v, "posterior_not_decisive") && v.posterior < 1e-6, "MUST REFUSE a real duplication (w = 12 of 15): kept (" + num(v.posterior) + ")");
        expect(!rv::decideLoop(loop(3, 15.0, 13.0)).refuted, "MUST REFUSE a thin duplication (w = 3): kept");
    }
    {   // MUST REFUSE: bodies of 132-142 bp cannot hold a wrap fragment; the controls show none.
        double mean = 0, shape = 0;
        rv::controlMoments(std::vector<double>(256, 0.0), mean, shape);
        const rv::LoopVerdict v = rv::decideLoop(loop(0, mean, shape, 0.001));
        expect(!v.refuted && v.posterior < 0.6, "MUST REFUSE a short body with no expectation: kept (" + num(v.posterior) + ")");
        expect(kept(rv::decideLoop(loop(0, 0.0, 20.0)), "no_expectation"), "MUST REFUSE a zero expectation: kept, posterior 1/2");
    }
    {   // MUST REFUSE: 356 bp body, lambda 4.8, shape 6.5: P(0) = 0.027 > alpha.
        const rv::LoopVerdict v = rv::decideLoop(loop(0, 4.8, 6.5, 0.02));
        expect(kept(v, "posterior_not_decisive") && v.posterior > 0.95 && v.posterior < 0.99, "MUST REFUSE the 356 bp body: kept (" + num(v.posterior) + ")");
        expect(!rv::decideLoop(loop(0, 4.93, 7.97, 0.0199, 256, 0.877)).refuted, "MUST REFUSE the same body as the build measured it");
    }
    {   // MUST REFUSE: 217 bp body, lambda 0.8.
        const rv::LoopVerdict v = rv::decideLoop(loop(0, 0.8, 20.0));
        expect(kept(v, "posterior_not_decisive") && v.posterior < 0.75, "MUST REFUSE the 217 bp body: kept (" + num(v.posterior) + ")");
    }
    {   // MUST REFUSE: one wrap fragment where 8.5 are expected, in a library with wrap noise 0.14.
        const rv::LoopVerdict v = rv::decideLoop(loop(1, 8.5, 5.3, 0.14));
        expect(kept(v, "posterior_not_decisive") && v.posterior > 0.7 && v.posterior < 0.95, "MUST REFUSE one wrap fragment present: kept (" + num(v.posterior) + ")");
    }
    {   // Fewer than 64 controls: the tie ratio stays in force.
        const rv::LoopVerdict v = rv::decideLoop(loop(0, 15.0, 13.0, 0.03, 63));
        expect(kept(v, "few_controls") && v.posterior == 0.5, "MUST REFUSE with 63 controls: kept, no posterior");
        expect(rv::decideLoop(loop(0, 15.0, 13.0, 0.03, 64)).refuted, "64 controls decide");
    }
    {   // The depth of U is an exposure: it lowers the expectation, never raises it.
        expect(!rv::decideLoop(loop(0, 10.0, 20.0, 0.03, 256, 0.5)).refuted, "half the single-copy depth halves the expectation: kept");
        expect(rv::decideLoop(loop(0, 10.0, 20.0, 0.03, 256, 1.0)).refuted, "the same at full depth: refuted");
        const rv::LoopVerdict deep = rv::decideLoop(loop(0, 4.8, 6.5, 0.02, 256, 3.0)), one = rv::decideLoop(loop(0, 4.8, 6.5, 0.02, 256, 1.0));
        expect(deep.posterior == one.posterior && !deep.refuted, "a depth above single copy raises nothing");
    }
    {   // alpha, and the bounds on what the controls may claim.
        expect(!rv::decideLoop(loop(0, 15.0, 13.0), 1e-6).refuted, "alpha 1e-6: the same evidence is not decisive");
        const rv::LoopVerdict tight = rv::decideLoop(loop(0, 6.0, 1000.0)), capped = rv::decideLoop(loop(0, 6.0, rv::kMaxShape));
        expect(tight.posterior == capped.posterior, "the gamma shape is capped: the local rate is never taken as known exactly");
        const rv::LoopVerdict noNoise = rv::decideLoop(loop(1, 15.0, 13.0, 0.0)), floorNoise = rv::decideLoop(loop(1, 15.0, 13.0, rv::kNoiseFloor));
        expect(noNoise.posterior == floorNoise.posterior && noNoise.posterior > 0, "the noise rate has a floor: one fragment is never impossible");
    }
}

// ---- CR ------------------------------------------------------------------------------------------

rv::PairEvidence pe(double n, double lambda, double shape = 18.0, double scale = 1.0, double nu = 0.001, int controls = 256) {
    rv::PairEvidence e;
    e.n = n;
    e.lambda = lambda;
    e.shape = shape;
    e.scale = scale;
    e.nu = nu;
    e.controls = controls;
    return e;
}
// The bubble: single-copy arm picked with 41 pairs, the other arm with no pair to either side.
rv::ChainEvidence bubble() {
    rv::ChainEvidence e;
    e.pickSingleCopy = true;
    e.hasArm = true;
    e.pick = pe(41, 23.9, 18.6);
    e.armFrom = pe(0, 23.9, 18.6);
    e.armRival = pe(0, 27.9, 20.0);
    return e;
}
bool keptChain(const rv::ChainVerdict& v, const char* reason) { return !v.subsumed && std::string(v.reason) == reason; }

void chainTests() {
    std::printf("CR: offsetIdentity()\n");
    long diff = -1;
    expect(rv::offsetIdentity(247, 55, 192, &diff) && diff == 0, "247 = 55 + 192: the rival lies where the chain puts it");
    expect(rv::offsetIdentity(257, 55, 192) && !rv::offsetIdentity(258, 55, 192) && rv::offsetIdentity(237, 55, 192) && !rv::offsetIdentity(236, 55, 192),
           "tolerance: 10 bp either way");
    expect(rv::offsetIdentity(475, 55, 400) && !rv::offsetIdentity(476, 55, 400), "tolerance: 5% of a longer chain offset");
    expect(!rv::offsetIdentity(65, 65, 150, &diff) && diff == -150, "MUST REFUSE pick and rival at the same distance (65 and 65)");
    expect(!rv::offsetIdentity(177, 177, 320), "MUST REFUSE pick and rival at the same distance (177 and 177)");
    expect(!rv::offsetIdentity(55, 55, 0) && !rv::offsetIdentity(40, 55, -15), "no identity without a positive chain offset");

    std::printf("CR: virtualPairCount()\n");
    {
        // Left segment: midpoints in [-200, 0) of the origin; right segment: [55, 236).
        const std::vector<rv::Interval> left = {{-200, 0}}, right = {{55, 236}};
        std::vector<rv::SameFragment> f = {
            frag(900 - 150, 400),    // read midpoints at -75 and +175: counted
            frag(900 - 100, 350),    // -25 and +175: counted
            frag(900 - 150, 250),    // -75 and +25: the mate falls short of the right segment
            frag(900 - 400, 600),    // -325: the read lies before the left segment
            frag(900 - 150, 1500),   // no fragment of this library
            frag(900 + 10, 300),     // the read lies past the left segment
        };
        std::sort(f.begin(), f.end());
        expect(rv::virtualPairCount(f, 900, left, right, 60, 1100) == 2, "pairs with a read midpoint in each segment, plausible length");
        expect(rv::virtualPairCount(f, 900, left, {{55, 100}}, 60, 1100) == 0, "a narrower right segment holds none of them");
        expect(rv::virtualPairCount(f, 900, {}, right, 60, 1100) == 0 && rv::virtualPairCount(f, 900, left, {}, 60, 1100) == 0,
               "an empty side counts nothing");
        expect(rv::virtualPairCount(f, 900, left, {{55, 100}, {150, 236}}, 60, 1100) == 2, "several intervals on a side are one segment set");
    }

    std::printf("CR: posteriorAdjacent() and decideChain()\n");
    expect(rv::posteriorAdjacent(pe(41, 23.9)) > 0.999999, "41 pairs where 24 are expected: adjacent");
    expect(rv::posteriorAdjacent(pe(0, 23.9)) < 1e-4, "none where 24 are expected: detached");
    expect(rv::posteriorAdjacent(pe(0, 0.0)) == 0.5 && rv::posteriorAdjacent(pe(0, 9.0, 18.0, 0.0)) == 0.5, "no expectation: 1/2");
    expect(rv::posteriorAdjacent(pe(1, 20.0)) < 0.5, "one pair where 20 are expected is noise rather than adjacency");
    {
        const rv::ChainVerdict v = rv::decideChain(bubble());
        expect(v.subsumed && std::string(v.reason) == "subsumed" && v.pPick >= 0.99 && v.pArmFrom >= 0.99 && v.pArmRival >= 0.99,
               "the bubble: single-copy pick, the other arm detached from both ends: subsumed");
        rv::ChainEvidence thin = bubble();
        thin.pick = pe(22, 13.9, 20.0);
        thin.armFrom = pe(0, 13.9, 20.0);
        thin.armRival = pe(0, 15.8, 20.0);
        expect(rv::decideChain(thin).subsumed, "the same bubble in the thinnest library measured: subsumed");
    }
    {
        rv::ChainEvidence e = bubble();
        e.pickSingleCopy = false;
        expect(keptChain(rv::decideChain(e), "pick_not_single_copy"), "MUST REFUSE a pick that is not single copy");
    }
    {
        rv::ChainEvidence e = bubble();
        e.armFrom.n = 4;
        const rv::ChainVerdict v = rv::decideChain(e);
        expect(keptChain(v, "arm_not_detached_from_source") && v.pArmFrom < 0.5, "MUST REFUSE both arms linked to the source (4 pairs on the other arm)");
        e = bubble();
        e.armRival.n = 7;
        expect(keptChain(rv::decideChain(e), "arm_not_detached_from_rival"), "MUST REFUSE an arm linked to the rival (7 pairs)");
        // One pair on the other arm: decisive only while adjacency would have shown many more.
        e = bubble();
        e.armFrom.n = 1;
        expect(rv::decideChain(e).subsumed, "one pair where 24 are expected is still detachment: noise explains one pair, adjacency not the 23 missing");
        e.pick = pe(22, 13.9, 20.0);
        e.armFrom = pe(1, 13.9, 20.0);
        e.armRival = pe(0, 15.8, 20.0);
        const rv::ChainVerdict one = rv::decideChain(e);
        expect(keptChain(one, "arm_not_detached_from_source") && one.pArmFrom < 0.99,
               "MUST REFUSE one pair where 14 are expected: not decisive at alpha 0.01 (" + num(one.pArmFrom) + ")");
    }
    {   // The exposure of the arm: what its anchored reads could show.
        rv::ChainEvidence e = bubble();
        e.armFrom = pe(0, 9.14, 15.6, 0.445);
        const rv::ChainVerdict v = rv::decideChain(e);
        expect(keptChain(v, "arm_not_detached_from_source") && v.pArmFrom > 0.9 && v.pArmFrom < 0.99,
               "MUST REFUSE an arm of short unitigs with 0.44 of its reads anchored: zero pairs are not decisive (" + num(v.pArmFrom) + ")");
        e.armFrom = pe(0, 23.9, 18.6, 0.0);
        const rv::ChainVerdict none = rv::decideChain(e);
        expect(keptChain(none, "arm_not_detached_from_source") && none.pArmFrom == 0.5, "MUST REFUSE an arm that holds no anchor: its zero is silence");
        e = bubble();
        e.armRival = pe(0, 27.9, 20.0, 0.0);
        expect(keptChain(rv::decideChain(e), "arm_not_detached_from_rival"), "MUST REFUSE the same on the rival side");
        e = bubble();
        e.armFrom.scale = 3.0;
        expect(rv::decideChain(e).pArmFrom == rv::decideChain(bubble()).pArmFrom, "an exposure above 1 raises nothing");
    }
    {
        rv::ChainEvidence e = bubble();
        e.pick = pe(0, 23.9);
        expect(keptChain(rv::decideChain(e), "pick_adjacency_not_decisive"), "MUST REFUSE a pick with no pair of its own");
        e = bubble();
        e.pick = pe(2, 0.0);
        expect(keptChain(rv::decideChain(e), "pick_adjacency_not_decisive"), "MUST REFUSE a pick with no expectation");
        e = bubble();
        e.hasArm = false;
        expect(keptChain(rv::decideChain(e), "no_alternative_arm"), "MUST REFUSE a rival route with no arm of its own: nothing to test");
        e = bubble();
        e.armRival.controls = 63;
        const rv::ChainVerdict few = rv::decideChain(e);
        expect(keptChain(few, "few_controls") && few.pPick == 0.5, "MUST REFUSE with 63 controls on one count: the tie ratio stays");
        expect(!rv::decideChain(bubble(), 1e-9).subsumed, "alpha 1e-9: the same evidence is not decisive");
    }
}

void sharedTests() {
    std::printf("controlMoments() and the likelihoods\n");
    double mean = -1, shape = -1;
    rv::controlMoments({}, mean, shape);
    expect(mean == 0 && shape == rv::kMaxShape, "no controls: no mean");
    rv::controlMoments(std::vector<double>(256, 0.0), mean, shape);
    expect(mean > 0 && mean < 0.01 && shape == rv::kMaxShape, "all zero: the mean is half a count over the slots, not zero");
    {
        std::vector<double> poissonLike;
        for (int i = 0; i < 200; ++i) poissonLike.push_back(10 + (i % 5) - 2);   // variance 2 < mean 10
        rv::controlMoments(poissonLike, mean, shape);
        expect(std::fabs(mean - 10.0) < 1e-9 && shape == rv::kMaxShape, "spread at or below Poisson: the shape is capped");
        std::vector<double> wide;
        for (int i = 0; i < 200; ++i) wide.push_back(i % 2 ? 2.0 : 18.0);        // mean 10, variance ~64
        rv::controlMoments(wide, mean, shape);
        expect(std::fabs(mean - 10.0) < 1e-9 && shape > 1.5 && shape < 2.2, "overdispersed: shape = mean^2 / (variance - mean)");
        std::vector<double> wild;
        for (int i = 0; i < 200; ++i) wild.push_back(i % 20 ? 0.0 : 40.0);       // mean 2, variance ~76
        rv::controlMoments(wild, mean, shape);
        expect(shape == rv::kMinShape, "the shape has a floor");
    }
    double sumP = 0, sumNb = 0;
    for (int n = 0; n < 400; ++n) {
        sumP += std::exp(rv::logPoisson(n, 7.5));
        sumNb += std::exp(rv::logNegBin(n, 6.5, 4.8));
    }
    expect(std::fabs(sumP - 1.0) < 1e-9 && std::fabs(sumNb - 1.0) < 1e-9, "both likelihoods sum to one");
    expect(std::fabs(std::exp(rv::logNegBin(0, 6.5, 4.8)) - std::pow(6.5 / 11.3, 6.5)) < 1e-12, "NB(0) = (shape / (shape + mean))^shape");
    expect(rv::logPoisson(0, 0.0) == 0.0 && std::isinf(rv::logPoisson(1, 0.0)) && rv::logNegBin(0, 5.0, 0.0) == 0.0,
           "a zero mean allows a zero count only");
}

// ---- the certificates under review: exposure, noise, the tie after a certificate -----------------

void exposureAndNoiseTests() {
    std::printf("LR: anchor exposure and the noise term\n");
    {   // MUST REFUSE. A 302 bp body, control mean 8.39, shape 5, depth 0.976 of the single-copy
        // depth, no wrap fragment. Read with every read anchored, the posterior passes 0.99;
        // the body anchors 0.898 of its reads, and with that exposure it does not.
        rv::LoopEvidence e;
        e.controls = 256;
        e.lambda = 8.39;
        e.shape = 5.0;
        e.nu = 0.1076;
        e.scale = 0.976;
        const rv::LoopVerdict full = rv::decideLoop(e);
        e.exposure = 0.898;
        const rv::LoopVerdict thin = rv::decideLoop(e);
        expect(full.refuted && full.posterior > 0.990 && full.posterior < 0.993, "302 bp body, exposure 1: refuted at " + num(full.posterior));
        expect(!thin.refuted && thin.posterior > 0.985 && thin.posterior < 0.990 && std::string(thin.reason) == "posterior_not_decisive",
               "302 bp body, anchor exposure 0.898: MUST REFUSE at " + num(thin.posterior));
        e.exposure = 0.0;
        expect(!rv::decideLoop(e).refuted && std::string(rv::decideLoop(e).reason) == "no_expectation",
               "a body that holds no anchor has no expectation: kept");
        e.exposure = 3.0;
        expect(std::fabs(rv::decideLoop(e).posterior - full.posterior) < 1e-12, "the exposure can only lower the expectation");
    }
    {   // MUST REFUSE. Heavy wrap-like noise (nu = 30, as outward-facing or dovetailed pairs give).
        // A real second copy shows lambda + nu = 45 fragments; read against the signal alone that
        // looked like noise (posterior 0.995). With the noise in both hypotheses it does not.
        rv::LoopEvidence e;
        e.controls = 256;
        e.lambda = 15;
        e.shape = 15;
        e.nu = 30;
        e.wrap = 45;
        const rv::LoopVerdict v = rv::decideLoop(e);
        expect(!v.refuted && v.posterior < 0.5, "nu = 30, lambda = 15, 45 wrap fragments (a real copy): MUST REFUSE at " + num(v.posterior));
        e.lambda = 5;
        e.wrap = 35;
        expect(!rv::decideLoop(e).refuted && rv::decideLoop(e).posterior < 0.9,
               "nu = 30, lambda = 5, 35 wrap fragments: MUST REFUSE at " + num(rv::decideLoop(e).posterior));
        // A count far below both expectations is decisive by the arithmetic only: the noise model
        // itself does not fit, and the rule abstains.
        e.lambda = 15;
        e.wrap = 0;
        const rv::LoopVerdict z = rv::decideLoop(e);
        expect(!z.refuted && z.posterior > 0.99 && std::string(z.reason) == "noise_not_small",
               "nu = 30 against lambda = 15, no fragment at all: MUST REFUSE, the noise is not small (" + num(z.posterior) + ")");
        e.nu = 3.75;   // exactly a quarter of the expectation
        expect(rv::decideLoop(e).refuted, "noise at a quarter of the expectation: still decided");
        e.nu = 3.76;
        expect(!rv::decideLoop(e).refuted, "noise above a quarter of the expectation: abstains");
    }
    {   // The sum of the two counts.
        expect(std::fabs(rv::logSignalPlusNoise(7, 5, 8, 0) - rv::logNegBin(7, 5, 8)) < 1e-12, "no noise: the signal alone");
        expect(std::fabs(rv::logSignalPlusNoise(7, 5, 0, 3) - rv::logPoisson(7, 3)) < 1e-12, "no signal: the noise alone");
        double total = 0, mean = 0;
        for (int n = 0; n <= 400; ++n) {
            const double p = std::exp(rv::logSignalPlusNoise(n, 5, 8, 3));
            total += p;
            mean += n * p;
        }
        expect(std::fabs(total - 1.0) < 1e-9 && std::fabs(mean - 11.0) < 1e-6, "signal + noise is a distribution with mean m + nu");
        expect(std::fabs(std::exp(rv::logSignalPlusNoise(0, 5, 8, 3)) - std::exp(rv::logNegBin(0, 5, 8) - 3.0)) < 1e-15,
               "no fragment: both counts are zero");
        // CR: adjacent segments under the same noise.
        rv::PairEvidence pe;
        pe.controls = 256;
        pe.lambda = 5;
        pe.shape = 15;
        pe.nu = 30;
        pe.n = 35;
        expect(rv::posteriorAdjacent(pe) < 0.9 && !rv::noiseSmall(pe), "CR: 35 pairs at nu = 30, lambda = 5 are not decisive for adjacent");
        pe.nu = 0.05;
        pe.n = 6;
        expect(rv::posteriorAdjacent(pe) > 0.99 && rv::noiseSmall(pe), "CR: 6 pairs at nu = 0.05 are");
    }

    std::printf("CR: the joint posterior and the exposure of the ends\n");
    {
        auto bubble = [](double lambdaArm, double scaleArm) {
            rv::ChainEvidence e;
            e.pickSingleCopy = true;
            e.hasArm = true;
            e.pick.controls = e.armFrom.controls = e.armRival.controls = 256;
            e.pick.n = 22;
            e.pick.lambda = 20;
            e.pick.nu = 0.01;
            e.armFrom.lambda = e.armRival.lambda = lambdaArm;
            e.armFrom.shape = e.armRival.shape = 20;
            e.armFrom.nu = e.armRival.nu = 0.01;
            e.armFrom.scale = e.armRival.scale = scaleArm;
            return e;
        };
        // MUST REFUSE. Each arm count is decisive on its own (0.9935), the three together are not.
        const rv::ChainVerdict v = rv::decideChain(bubble(5.727, 1.0));
        expect(!v.subsumed && v.pArmFrom >= 0.99 && v.pArmRival >= 0.99 && v.pPick >= 0.99 && v.pJoint < 0.99 &&
               std::string(v.reason) == "joint_posterior_not_decisive",
               "three posteriors of 0.9935 each: MUST REFUSE, their product is " + num(v.pJoint));
        const rv::ChainVerdict strong = rv::decideChain(bubble(14.0, 1.0));
        expect(strong.subsumed && strong.pJoint >= 0.99, "arms expected at 14 pairs and silent: subsumed, joint " + num(strong.pJoint));
        // MUST REFUSE. An arm count that is decisive with both ends fully anchored (0.9903) is
        // not when an end anchors 5 % fewer of its reads.
        rv::ChainEvidence one = bubble(14.0, 1.0);
        one.armRival.lambda = 5.2;
        const rv::ChainVerdict full = rv::decideChain(one);
        one.armRival.scale = 0.95;
        const rv::ChainVerdict thin = rv::decideChain(one);
        expect(full.subsumed && full.pArmRival > 0.990 && full.pArmRival < 0.991, "end fully anchored: subsumed at " + num(full.pArmRival));
        expect(!thin.subsumed && thin.pArmRival < 0.99 && std::string(thin.reason) == "arm_not_detached_from_rival",
               "the rival end anchors 95 % of its reads: MUST REFUSE at " + num(thin.pArmRival));
        // Heavy noise on one count: abstains.
        rv::ChainEvidence noisy = bubble(14.0, 1.0);
        noisy.armFrom.nu = 6.0;
        expect(!rv::decideChain(noisy).subsumed && std::string(rv::decideChain(noisy).reason) == "noise_not_small",
               "an arm count whose noise is not small against its expectation: MUST REFUSE");
    }

    std::printf("the tie after a certificate\n");
    {
        const double tie = 3.0;
        const uint64_t A = oid(1, 0), B = oid(2, 0), C = oid(3, 1);
        std::vector<uint8_t> removed;
        double second = 0;
        {   // MUST REFUSE. Pick 20, chain rival 15 (certified), independent rival 10: pooled, the
            // pick would hold 35 >= 3 x 10 and join. Nothing was tested about the third candidate.
            std::vector<double> sc = {20, 15, 10};
            const size_t gone = rv::applyCertificates(sc, {A, B, C}, 0, {0, 1, 0}, tie, removed, second);
            expect(gone == 1 && sc == std::vector<double>({20, 0, 10}) && second == 10 && removed == std::vector<uint8_t>({0, 1, 0}),
                   "20 / 15 certified / 10: the rival leaves, the pick keeps 20");
            expect(sc[0] < tie * second, "20 / 15 certified / 10: MUST REFUSE, 20 is within the tie ratio of the third candidate");
        }
        {   // The certified rival was the only one: the tie is gone.
            std::vector<double> sc = {20, 15, 3};
            rv::applyCertificates(sc, {A, B, C}, 0, {0, 1, 0}, tie, removed, second);
            expect(second == 3 && sc[0] >= tie * second, "20 / 15 certified / 3: no near-tied rival is left");
        }
        {   // MUST REFUSE. Two routes of equal length to the same terminal carry the same pairs;
            // one arm certified, the other not: the terminal stays a rival, nothing is removed.
            std::vector<double> sc = {20, 15, 15};
            const size_t gone = rv::applyCertificates(sc, {A, B, B}, 0, {0, 1, 0}, tie, removed, second);
            expect(gone == 0 && sc == std::vector<double>({20, 15, 15}) && second == 15,
                   "parallel arms, one not certified: MUST REFUSE, the terminal keeps its score");
        }
        {   // Both arms certified: the terminal leaves once.
            std::vector<double> sc = {20, 15, 15, 2};
            const size_t gone = rv::applyCertificates(sc, {A, B, B, C}, 0, {0, 1, 1, 0}, tie, removed, second);
            expect(gone == 1 && sc == std::vector<double>({20, 0, 0, 2}) && second == 2, "parallel arms, both certified: one terminal removed");
        }
        {   // A route to the same terminal that is not near-tied needs no certificate and keeps its score.
            std::vector<double> sc = {20, 15, 2};
            const size_t gone = rv::applyCertificates(sc, {A, B, B}, 0, {0, 1, 0}, tie, removed, second);
            expect(gone == 1 && sc == std::vector<double>({20, 0, 2}) && second == 2, "a far-off route to the same terminal does not block");
        }
        {   // Nothing certified, and a second route to the pick's own terminal: untouched.
            std::vector<double> sc = {20, 18, 15};
            const size_t gone = rv::applyCertificates(sc, {A, A, B}, 0, {0, 0, 0}, tie, removed, second);
            expect(gone == 0 && sc == std::vector<double>({20, 18, 15}) && second == 18, "no certificate: scores unchanged");
        }
    }
}

void ownCopyTests() {
    std::printf("OL: another copy of the same unitig\n");
    // At one copy's depth the way from copy to copy shows 24 pairs and 12 reads; strays: one pair in twenty such places, one read in ten.
    const auto ask = [](double depth, double pairs, double reads, double shape = 8, double lambda = 24, int controls = 256) {
        rv::OwnCopyEvidence e;
        e.depth = e.rate = depth;
        e.depthShape = shape;
        e.pairs = {pairs, lambda, 12.0, 0.05};
        e.reads = {reads, lambda / 2, 12.0, 0.1};
        e.controls = controls;
        return rv::decideOwnCopy(e);
    };
    expect(ask(1, 1, 0).none && ask(1, 0, 1).none && ask(1, 1, 1).none, "one copy's depth and one stray: no other copy");
    expect(!ask(2, 24, 12).none && ask(2, 24, 12).posterior < 1e-9, "MUST REFUSE two copies, with the molecules between them");
    expect(!ask(1, 12, 6).none && !ask(0.4, 5, 2).none, "MUST REFUSE two copies at half the depth, and in a thin place");
    expect(ask(2, 1, 0).none, "two copies' depth, but one pair where 24 are due: the second copy is elsewhere");
    expect(!ask(0.1, 1, 0).none, "MUST REFUSE where so few molecules lie that a second copy would show no more than one");
    expect(!ask(1, 1, 0, 8, 24, 63).none && !ask(1, 1, 0, 8, 0.002).none, "MUST REFUSE few controls, and a way that no molecule can show");
    double last = 2;
    bool falls = true;
    for (int w = 0; w < 12; ++w) { const double p = ask(1, w, 0).posterior; falls = falls && p < last; last = p; }
    expect(falls && last < 0.01, "the more pairs lead back, the less it is chance");
    expect(ask(0.5, 1, 0, 8).posterior > ask(0.5, 1, 0, 0).posterior && ask(2, 3, 1, 8).posterior < ask(2, 3, 1, 0).posterior, "the depth speaks for one copy or for two");

    expect(rv::relativeShape({1, 1, 1, 1}) == rv::kMaxShape && rv::relativeShape({3}) == 0 && rv::relativeShape({}) == 0, "relativeShape: no spread, too few");
    expect(rv::relativeShape({0.5, 1.5, 0.5, 1.5, 0.5, 1.5}) == 4 && rv::relativeShape({5, 15, 5, 15, 5, 15}) == 4, "relativeShape: of the ratio, half as much again on both sides is 4");
    expect(rv::relativeShape({1, 1, 1, 1, 1, 4}) < 1.2, "relativeShape: one far off counts on the wide side (1.8 by the mean alone)");

    // Of three wraps in a unitig of 200 letters one has a read that runs over its end, and one a read from before its start.
    expect(rv::wrapCount({frag(-20, 100), frag(20, -30, 100, 60), frag(80, 60)}, 150, 100, 500) == 3 &&
           rv::insideWrapCount({frag(-20, 100), frag(20, -30, 100, 60), frag(80, 60)}, 200, 150, 100, 500) == 0 &&
           rv::insideWrapCount({frag(90, 20, 100, 60), frag(80, 60, 130)}, 200, 150, 100, 500) == 1, "insideWrapCount: both reads inside, as the controls are counted");

    // U has 201 letters and shares 86 with its neighbours at each end; the next copy begins 115 behind. Words of 31.
    const int y = 1000, lenU = 201, shared = 86, P = 115, lo = 60, hi = 600;
    std::vector<rv::SameFragment> reads = {
        frag(y + 40, 300, 150, 120),    // the first read ends 19 letters behind the start of U's own words in the second copy: too soon for two
        frag(y + 60, 300, 180, 120),    // from the first copy into the second
        frag(y - 120, 380, 150, 170),   // its mate does: 1090 to 1260
        frag(y - 20, 300, 230, 120),    // begins before the first copy
        frag(y + 60, 900, 180, 120),    // no fragment of this library
    };
    std::sort(reads.begin(), reads.end());
    expect(rv::virtualThreadCount(reads, y, lenU, shared, P, 31, lo, hi) == 2, "virtualThreadCount: reads that hold two words of U's own in both copies");
    expect(rv::virtualThreadCount(reads, y, 140, shared, P, 31, lo, hi) == 0, "virtualThreadCount: a unitig without words of its own shows none");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    triggerTests();
    loopStatisticTests();
    loopDecisionTests();
    ownCopyTests();
    chainTests();
    sharedTests();
    exposureAndNoiseTests();
    return finish("test_rival_cert");
}
