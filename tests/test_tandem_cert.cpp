// F1 (TESSERACT_TANDEM_CERT): the tandem copy-number certificate, src/tandem_cert.{h,cpp} and its
// hooks in src/resolve.cpp.
//
// 1. decide(): the decision on synthetic evidence and on the evidence measured at the loci the
//    rule was built and reviewed on (review/v18/fast/f1): one copy; the refusals -- thin or
//    one-sided attachment, contrary reads, a posterior that only the depth carries, flanks that
//    are not single-copy, a body/repeat depth ratio the certified n does not predict, a thread
//    total or split it does not predict, variant units, a copy number above one, the bound,
//    missing calibration; n = 0; alpha.
// 2. findLoci() and the Table lookups, both orientations; no locus when entry and exit are one unitig.
// 3. build(): exact counts from hand-made reads (both strands, a read short of a flank, a read
//    with a mismatch), counted per fragment; the variant census; the noise exposure; the depth
//    ratio and its calibration; a locus' evidence does not depend on the other loci of the run.
// 4. The resolver, on the T07 fixture with a repeat short enough for a read to thread
//    (genome U R (L R)^n X, R = 60 bp, L = 1 base, k = 31, 100 bp reads):
//      TESSERACT_TANDEM_CERT 0 (off)     no [tandem line, the T07 guard refuses (release)
//      = 2 (audit)                        the locus is logged with its certificate; contigs unchanged
//      = 1 (decide)                       n = 1: joined with the TRUE copy number.
//                                         n = 2: not certified (kMaxCertified), the guard stays;
//                                         with TESSERACT_TANDEM_CERT_MAX_COPIES=2: the TRUE copy number
//    with an anchorable body (L = 40 and 120 bp): the exit is no rival of the body (the release
//    joins U R X without the 100 bp body, or ties);
//    and the fixtures where the certificate must refuse and the release outcome must stand: a
//    near-identical unit family in the reads, a body deeper than one copy of R allows, an
//    uncertified anchorable body; TESSERACT_LOOP_DOMINANCE with the certificate; the ledger row.
#include "test_v3_resolve_util.h"
#include "test_env.h"

#include <cmath>

#include "ledger.h"
#include "tandem_cert.h"

using namespace v3r;
using ts::tandem::Evidence;
using ts::tandem::Params;
using ts::tandem::Verdict;

namespace {

// ---- 1. decide() ---------------------------------------------------------------------------

// Thread counts at a locus the library reads like its single-copy windows: flanks single-copy,
// a calibrated noise exposure of 1%, a variant census with nothing in it.
Evidence ev(double ab, double be, double bb, double ae, double lambda, double shape) {
    Evidence e;
    e.ab = ab; e.be = be; e.bb = bb; e.ae = ae;
    e.lambda = lambda;
    e.rateShape = shape;
    e.threadWindows = 256;
    e.noise = 0.01;
    e.flanksSingleCopy = true;
    e.haveNear = true;
    e.nearWindows = 256;
    e.nearRate = 0.05;
    e.exactReads = ab + be + bb + ae;
    return e;
}
// The depth ratio B / R with a calibration of 256 one-copy layouts centred on `oneCopy` with
// log-spread `sd` (a logistic of that spread: deterministic quantiles, tails a little heavier
// than a normal's).
Evidence withRatio(Evidence e, double ratio, double sd = 0.28, double oneCopy = 0.5) {
    e.haveRatio = true;
    e.ratio = ratio;
    e.bodyDepth = 20.0 * ratio;
    e.repeatDepth = 20.0;
    e.ratioCenter = std::log(oneCopy);
    e.ratioSd = sd;
    e.ratioDev.clear();
    const double pi = std::acos(-1.0);
    for (int i = 0; i < 256; ++i) {
        const double q = (i + 0.5) / 256.0;
        e.ratioDev.push_back(sd * std::sqrt(3.0) / pi * std::log(q / (1.0 - q)));
    }
    return e;
}
std::string show(const Verdict& v) {
    char buf[320];
    std::snprintf(buf, sizeof buf, " [copies=%d best=%d p=%.5f threads=%.5f runnerUp=%d:%.5f ratioP=%.4f totalP=%.4f balanceP=%.4f fitP=%.4f nearLimit=%.2f %s]",
                  v.copies, v.best, v.pBest, v.pThreads, v.runnerUp, v.pRunnerUp, v.ratioP, v.totalP, v.balanceP, v.fitP, v.nearLimit, v.reason);
    return buf;
}
bool is(const Verdict& v, int copies, const char* reason) {
    return v.copies == copies && std::string(v.reason) == reason;
}

void decisionTests() {
    std::printf("decide()\n");
    using ts::tandem::decide;
    {
        // a 292 bp repeat with 379 bp body, as audited: 11/9/0/0 fragments, 11.9 expected per pairing, B/R 0.58
        // where one copy shows 0.48 (spread 0.28).
        const Verdict v = decide(withRatio(ev(11, 9, 0, 0, 11.91, 8.49), 0.5844, 0.2778, 0.4825));
        expect(is(v, 1, "certified"), "one copy (S. aureus 292 bp repeat: 11/9/0/0): certified n = 1" + show(v));
        double sum = 0;
        for (double x : v.posterior) sum += x;
        expect(std::fabs(sum - 1.0) < 1e-9 && v.posterior.size() == static_cast<size_t>(ts::tandem::kMaxCopies) + 1,
               "the posterior covers n = 0..kMaxCopies and sums to 1");
        expect(v.pThreads >= 0.99 && v.ratioP > 0.05 && v.totalP > 0.05 && v.balanceP > 0.05,
               "one copy: the threads alone are decisive, and ratio, total and split fit" + show(v));
    }
    {
        // What the library cannot calibrate cannot be checked, and what cannot be checked is not certified.
        const Verdict noRatio = decide(ev(11, 9, 0, 0, 11.91, 8.49));
        expect(is(noRatio, -1, "no_depth_calibration") && noRatio.best == 1 && noRatio.pBest > 0.99,
               "no depth-ratio calibration: undecided, however decisive the threads" + show(noRatio));
        Evidence e = withRatio(ev(11, 9, 0, 0, 11.91, 8.49), 0.5);
        e.haveNear = false;
        expect(is(decide(e), -1, "no_variant_calibration"), "no variant census: undecided");
        e.haveNear = true;
        e.nearWindows = 12;
        expect(is(decide(e), -1, "no_variant_calibration"), "a census on fewer than kMinWindows windows: undecided");
        Evidence f = withRatio(ev(11, 9, 0, 0, 11.91, 8.49), 0.5);
        f.threadWindows = 12;
        expect(is(decide(f), -1, "no_calibration"), "fewer than kMinWindows thread windows: no_calibration");
        f.threadWindows = 256;
        f.lambda = 0;
        expect(is(decide(f), -1, "no_calibration"), "no single-copy expectation: no_calibration");
    }
    {
        // M4: a copy number above one is never certified by default. Two copies, well read
        // (30/31/29/0, B/R at two thirds): two is the mode at a decisive posterior, and stays open.
        const Evidence two = withRatio(ev(30, 31, 29, 0, 30.0, 20.0), 0.667, 0.15);
        const Verdict v = decide(two);
        expect(is(v, -1, "copies_above_limit") && v.best == 2 && v.pBest >= 0.99, "two copies, well read: mode 2, not certified by default" + show(v));
        Params allow;
        allow.maxCertified = 2;
        expect(is(decide(two, allow), 2, "certified"), "two copies with maxCertified = 2 (TESSERACT_TANDEM_CERT_MAX_COPIES): certified n = 2");
        // Three or four copies at high depth with the interior pairings 30% short (the reviewer's
        // scan certified a wrong n there): whatever the mode, nothing is certified.
        for (const double bb : {105.0, 70.0, 140.0}) {
            const Verdict w = decide(withRatio(ev(50, 50, bb, 0, 50.0, 20.0), 0.78, 0.15));
            expect(w.copies < 0 && w.best >= 2, "n >= 3 at high depth, interior deficit: undecided" + show(w));
        }
        // a 258 bp repeat with 359 bp body, a tandem array: 6/7/29/0, B/R 0.85. High copy, undecided at any limit.
        Params any;
        any.maxCertified = 11;
        const Verdict h = decide(withRatio(ev(6, 7, 29, 0, 11.2, 8.3), 0.85), any);
        expect(h.copies < 0 && h.best >= 3 && std::string(h.reason) == "posterior_not_decisive",
               "high-copy array (6/7/29/0): undecided even with every copy number allowed" + show(h));
        const Verdict one = decide(withRatio(ev(11, 12, 1, 0, 12.0, 8.2), 0.5));
        expect(one.copies < 0, "one B-R-B fragment among 23 attachments: undecided" + show(one));
    }
    {
        // M1: the depth confirms, it does not carry. a 254 bp repeat with 343 bp body: 3/2/0/0 at 1.8 expected,
        // the threads alone give one copy 0.83; a body at exactly the one-copy ratio does not make
        // that a certificate, at alpha 0.01 or (the floor) at any alpha.
        const Evidence thin = withRatio(ev(3, 2, 0, 0, 1.81, 1.97), 0.36, 0.368, 0.5236);
        const Verdict v = decide(thin);
        expect(is(v, -1, "posterior_not_decisive") && v.best == 1 && v.pThreads < ts::tandem::kThreadFloor,
               "threads alone below the floor (254/343, 3/2/0/0): undecided" + show(v));
        Params loose;
        loose.alpha = 0.25;
        const Verdict w = decide(thin, loose);
        expect(is(w, -1, "depth_carried") && w.pBest >= 0.75, "the same at alpha 0.25: posterior passes, the threads do not: depth_carried" + show(w));
        // The ratio moves the odds between two copy numbers by at most kDepthOddsCap, however far
        // it lies from one of them.
        const Evidence base = ev(6, 6, 0, 0, 6.0, 4.0);
        const Verdict t = decide(base), d = decide(withRatio(base, 0.50, 0.02));
        const double oddsT = t.posterior[1] / t.posterior[2], oddsD = d.posterior[1] / d.posterior[2];
        expect(oddsD > oddsT * 9.99 && oddsD <= oddsT * ts::tandem::kDepthOddsCap * (1 + 1e-9),
               "a ratio fourteen spreads from two copies' multiplies the odds 1:2 by kDepthOddsCap, no more" + show(t) + show(d));
        // ... and it cannot make a certificate of threads that say something else: 3/3/2/0 (two
        // copies by the threads) with the body at exactly the one-copy ratio.
        const Verdict against = decide(withRatio(ev(8, 8, 7, 0, 8.0, 8.0), 0.50, 0.02));
        expect(against.copies < 0, "a one-copy ratio against two-copy threads (8/8/7/0): undecided" + show(against));
        // A true two-copy array in a coverage dip (half the flank depth), its B-R-B fragments missing
        // by chance: 4/4/0/0 where 8 per pairing are expected, B/R at two thirds. The flank-scaled
        // depth of the first version read this body as one copy; the ratio does not move with the dip.
        const Verdict dip = decide(withRatio(ev(4, 4, 0, 0, 8.0, 5.0), 0.667));
        expect(dip.copies < 0, "two copies in a coverage dip, no B-R-B seen (4/4/0/0, B/R 0.67): undecided" + show(dip));
        const Verdict dip2 = decide(withRatio(ev(3, 4, 0, 0, 12.0, 8.0), 0.60));
        expect(dip2.copies < 0, "the same, thinner (3/4/0/0 at 12 expected): undecided" + show(dip2));
    }
    {
        // M2: flanks that are not single-copy unitigs. One copy as clean as it gets, and three
        // pooled copies carrying n = 1, 1, 2 (36/36/12/0): neither is a certificate.
        Evidence e = withRatio(ev(11, 9, 0, 0, 11.91, 8.49), 0.5);
        e.flanksSingleCopy = false;
        expect(is(decide(e), -1, "flank_not_single_copy"), "a flank that is not single-copy: undecided" + show(decide(e)));
        Evidence pooled = withRatio(ev(36, 36, 12, 0, 12.0, 8.0), 0.57);
        pooled.flanksSingleCopy = false;
        Params any;
        any.maxCertified = 11;
        expect(is(decide(pooled, any), -1, "flank_not_single_copy"), "pooled copies with n = 1, 1, 2: undecided" + show(decide(pooled, any)));
    }
    {
        // M3a, the R-copy veto. The threads say one copy at 1.00000, but B/R is 0.89: R is as deep
        // as ONE body, and one copy needs R twice.
        const Verdict v = decide(withRatio(ev(12, 11, 0, 0, 12.0, 10.0), 0.89, 0.15));
        expect(is(v, -1, "depth_ratio_misfit") && v.best == 1 && v.pBest > 0.99 && v.ratioP < ts::tandem::kFitP,
               "R at the depth of one body (B/R 0.89 where one copy shows 0.50 +- 0.15): depth_ratio_misfit" + show(v));
        // a 250 bp repeat with 200 bp body (Klebsiella library), as audited: 18/7/0/0 at 26.2 expected, B/R 0.96 against 0.49 (spread 0.25:
        // R is four k-mers long), 128 fragments with R at 1-3 substitutions beside 28 exact. The
        // census refuses it. No single check of the other three is below kFitP there (a four-k-mer
        // R at half its depth is a 1-2% event in this library), which is why the census is needed.
        Evidence cc = withRatio(ev(18, 7, 0, 0, 26.20, 10.43), 0.9614, 0.2513, 0.4895);
        cc.exactReads = 28;
        cc.nearReads = 128;
        cc.nearP = 0.0117;
        cc.nearRate = 0.03;
        const Verdict c1 = decide(cc);
        expect(is(c1, -1, "variant_units") && c1.best == 1 && c1.pBest > 0.9999, "R=250 as audited: refused (variant_units)" + show(c1));
        cc.nearReads = 0;
        cc.nearP = 1.0;
        const Verdict c2 = decide(cc);
        expect(c2.ratioP >= ts::tandem::kFitP && c2.ratioP < 0.03 && c2.totalP < 0.1 && c2.balanceP < 0.05 && c2.fitP < 0.02,
               "R=250 without its variants: ratio, total and split each unusual, none below kFitP alone" + show(c2));
        const Verdict low = decide(withRatio(ev(11, 9, 0, 0, 11.91, 8.49), 0.12, 0.20));
        expect(is(low, -1, "depth_ratio_misfit"), "a body far below half of R (B/R 0.12): depth_ratio_misfit" + show(low));
        const Verdict ok = decide(withRatio(ev(11, 9, 0, 0, 11.91, 8.49), 0.40, 0.20));
        expect(is(ok, 1, "certified"), "B/R 0.40 at a spread of 0.20: within what one copy shows, certified" + show(ok));
    }
    {
        // M3b, the predictive checks. Far fewer attaching fragments than two pairings give at this
        // depth, and attachments on one side only, are loci the model does not describe.
        const Verdict few = decide(withRatio(ev(2, 2, 0, 0, 40.0, 20.0), 0.5));
        expect(is(few, -1, "thread_total_misfit") && few.totalP < ts::tandem::kFitP, "4 attaching fragments where 80 are expected: thread_total_misfit" + show(few));
        const Verdict many = decide(withRatio(ev(60, 62, 0, 0, 12.0, 20.0), 0.5));
        expect(is(many, -1, "thread_total_misfit"), "122 attaching fragments where 24 are expected: thread_total_misfit" + show(many));
        const Verdict lop = decide(withRatio(ev(1, 14, 0, 0, 8.0, 8.0), 0.5));
        expect(is(lop, -1, "thread_balance_misfit") && lop.balanceP < ts::tandem::kFitP, "1 against 14 on the two sides of the body: thread_balance_misfit" + show(lop));
        const Verdict fine = decide(withRatio(ev(3, 10, 0, 0, 8.0, 8.0), 0.5));
        expect(is(fine, 1, "certified"), "3 against 10 is a split equal rates do show: certified" + show(fine));
    }
    {
        // M3c, variant units. 20 fragments carry R exactly; the library's single-copy windows show
        // 0.05 near matches (R at 1-3 substitutions) per exact one, so read errors give one. One
        // variant copy of R would give ten more. The two explanations cross at 10 / log(11) = 4.2.
        Evidence e = withRatio(ev(11, 9, 0, 0, 11.91, 8.49), 0.5);
        e.nearReads = 25;
        e.nearP = 1.0 / 257.0;
        const Verdict fam = decide(e);
        expect(is(fam, -1, "variant_units") && std::fabs(fam.nearLimit - 10.0 / std::log(11.0)) < 1e-9,
               "a family of near-identical units (25 near against 20 exact): variant_units" + show(fam));
        e.nearReads = 5;
        e.nearP = 0.04;
        expect(is(decide(e), -1, "variant_units"), "5 near matches where errors give 1 and a variant copy 11: variant_units" + show(decide(e)));
        e.nearReads = 4;
        expect(is(decide(e), 1, "certified"), "4 near matches: errors remain the better explanation, certified" + show(decide(e)));
        e.nearReads = 1;
        e.nearP = 0.30;
        expect(is(decide(e), 1, "certified"), "one near-match fragment is a sequencing error, not a family");
        // The limit is the library's: where single-copy windows show 0.4 near matches per exact one
        // (an uncorrected library), 12 of them beside 20 exact are what errors give.
        e.nearRate = 0.4;
        e.nearReads = 12;
        expect(is(decide(e), 1, "certified"), "12 near matches in a library that shows 8 by error: certified" + show(decide(e)));
        // Rare in the control windows is enough, whatever the count says.
        e.nearP = 1.0 / 257.0;
        expect(is(decide(e), -1, "variant_units"), "a near-match share no single-copy window shows: variant_units");
        // The checks together: a ratio, a total and a split that each pass kFitP but are all
        // unusual in the same locus.
        Evidence j = withRatio(ev(15, 4, 0, 0, 22.0, 10.0), 0.95, 0.25);
        const Verdict joint = decide(j);
        expect(is(joint, -1, "model_misfit") && joint.ratioP >= ts::tandem::kFitP && joint.totalP >= ts::tandem::kFitP &&
               joint.balanceP >= ts::tandem::kFitP && joint.fitP < ts::tandem::kFitP,
               "ratio, total and split each pass, together they do not: model_misfit" + show(joint));
    }
    {
        // m1: one side only, or too few fragments, attach nothing. (alpha is relaxed so that the
        // posterior passes and the attachment rule is what refuses.)
        Params loose;
        loose.alpha = 0.3;
        const Verdict oneSided = decide(withRatio(ev(0, 4, 0, 0, 4.13, 4.97), 0.5), loose);
        expect(oneSided.copies < 0 && oneSided.best == 1, "one-sided attachment (R=756, 0/4/0/0): undecided" + show(oneSided));
        const Verdict oneSidedDeep = decide(withRatio(ev(0, 6, 0, 0, 3.0, 20.0), 0.5), loose);
        expect(is(oneSidedDeep, -1, "thin_evidence"), "0/6/0/0: thin_evidence, whatever the posterior" + show(oneSidedDeep));
        const Verdict three = decide(withRatio(ev(2, 1, 0, 0, 1.5, 20.0), 0.5), loose);
        expect(is(three, -1, "thin_evidence") || std::string(three.reason) == "depth_carried" || std::string(three.reason) == "posterior_not_decisive",
               "three attaching fragments (2/1/0/0): undecided" + show(three));
        expect(three.copies < 0 && decide(withRatio(ev(1, 1, 0, 0, 1.0, 20.0), 0.5), loose).copies < 0 &&
               decide(withRatio(ev(2, 0, 0, 0, 1.0, 20.0), 0.5), loose).copies < 0,
               "two fragments (1/1/0/0, 2/0/0/0) never certify");
        const Verdict none = decide(withRatio(ev(0, 0, 0, 0, 12.0, 8.2), 0.5));
        expect(none.copies < 0, "ambiguous (0/0/0/0): undecided whatever the depth" + show(none));
        // Reads cannot thread R at all (thread string longer than a read: lambda ~ 0).
        const Verdict longR = decide(withRatio(ev(0, 0, 0, 0, 0.002, 20.0), 0.5, 0.15), loose);
        expect(longR.copies < 0 && longR.pBest < 0.7, "R longer than a read (no thread possible): depth alone never certifies" + show(longR));
    }
    {
        // m4: contrary reads. R=358/B=390: 15/6/1/1 and R=410: 18/17/0/2. And the
        // tolerance does not grow with depth: two exact A-R-E fragments beside 150 attachments.
        const Verdict v = decide(withRatio(ev(15, 6, 1, 1, 8.0, 5.0), 0.5));
        expect(v.copies < 0, "contrary reads (15/6/1/1): undecided" + show(v));
        Evidence contraryEv = withRatio(ev(18, 17, 0, 2, 7.56, 3.24), 0.45);
        contraryEv.noise = 0.019;
        expect(is(decide(contraryEv), -1, "contrary_reads"), "two A-R-E fragments beside 35 attachments: contrary_reads" + show(decide(contraryEv)));
        Evidence deep = withRatio(ev(75, 75, 0, 2, 75.0, 20.0), 0.5);
        deep.noise = 0.02;
        expect(is(decide(deep), -1, "contrary_reads"), "two contrary fragments beside 150 attachments at noise 0.02: still contrary_reads" + show(decide(deep)));
        deep.ae = 1;
        expect(is(decide(deep), 1, "certified"), "one contrary fragment beside 150 attachments at noise 0.02: noise explains it");
        Evidence shallow = withRatio(ev(12, 12, 0, 1, 12.0, 20.0), 0.5);
        shallow.noise = 0.02;
        expect(is(decide(shallow), -1, "contrary_reads"), "one contrary fragment beside 24 attachments: contrary_reads");
    }
    {
        // Zero copies: A-R-E only, and a body that does not look like a copy.
        const Verdict v = decide(withRatio(ev(0, 0, 0, 14, 12.0, 8.2), 0.02, 0.25));
        expect(is(v, 0, "certified"), "zero copies (0/0/0/14, body at 2% of R): certified n = 0" + show(v));
        const Verdict body = decide(withRatio(ev(0, 0, 0, 14, 12.0, 8.2), 0.45, 0.25));
        expect(is(body, -1, "depth_ratio_misfit") && body.best == 0, "A-R-E only, but the body is as deep as a copy: depth_ratio_misfit" + show(body));
    }
    {
        // More B-R-B than any n in range explains: the mode is the bound, which is not a count.
        Params any;
        any.maxCertified = 12;
        const Verdict v = decide(withRatio(ev(10, 10, 400, 0, 10.0, 20.0), 0.92), any);
        expect(v.copies < 0 && v.best == ts::tandem::kMaxCopies, "the bound of the range is never certified" + show(v));
    }
    {
        // alpha is the bar: a posterior between 0.9 and 0.999 passes one and fails the other.
        const Evidence e = withRatio(ev(5, 5, 0, 0, 5.0, 4.0), 0.5);
        Params loose, strict;
        loose.alpha = 0.1;
        strict.alpha = 1e-6;
        const Verdict a = decide(e, loose), b = decide(e, strict);
        expect(a.copies == 1 && b.copies < 0 && a.pBest == b.pBest,
               "alpha only moves the bar, not the posterior (5/5/0/0: certified at 0.1, not at 1e-6)" + show(a));
    }
    {
        // The locus' own counts carry the local rate: the same absent B-R-B is decisive where the
        // attachments are deep and not where they are thin.
        const Verdict deep = decide(withRatio(ev(12, 12, 0, 0, 12.0, 4.0), 0.5));
        const Verdict thin = decide(withRatio(ev(2, 2, 0, 0, 12.0, 4.0), 0.5));
        expect(deep.pBest > thin.pBest && deep.copies == 1, "an absent B-R-B weighs by how well the locus is read" +
                                                              show(deep) + show(thin));
    }
}

// ---- fixture graph: U R (L R)^n X -------------------------------------------------------------

struct Fixture {
    int k = 31;
    std::string U, R, L, X, genome;
    ts::UnitigGraph g;
};

// A base that differs from both arguments (the graph is only a de Bruijn graph if the body and
// the flank differ at the base next to R).
char other(char a, char b) {
    for (char c : {'A', 'C', 'G', 'T'}) if (c != a && c != b) return c;
    return 'A';
}

Fixture makeFixture(size_t copies, size_t rlen, size_t bodyLen, size_t flank, bool reverseR) {
    Fixture f;
    const size_t ov = static_cast<size_t>(f.k) - 1;
    f.U = dna(flank, 31);
    f.R = dna(rlen, 32);
    f.X = dna(flank, 34);
    f.L = dna(bodyLen, 33);
    f.L[0] = other(f.X.front(), f.L.size() > 1 ? f.L[1] : 'N');
    f.L.back() = other(f.U.back(), f.L.size() > 1 ? f.L[f.L.size() - 2] : f.L[0] == 'A' ? 'C' : f.L[0]);
    if (f.L.size() == 1) f.L[0] = other(f.U.back(), f.X.front());
    f.genome = f.U + f.R;
    for (size_t c = 0; c < copies; ++c) f.genome += f.L + f.R;
    f.genome += f.X;
    f.g.setK(f.k);
    f.g.nodes.resize(4);
    f.g.nodes[0].seq = f.U + f.R.substr(0, ov);
    f.g.nodes[1].seq = reverseR ? rc(f.R) : f.R;
    f.g.nodes[2].seq = f.R.substr(f.R.size() - ov) + f.L + f.R.substr(0, ov);
    f.g.nodes[3].seq = f.R.substr(f.R.size() - ov) + f.X;
    for (auto& nd : f.g.nodes) nd.coverage = 40;
    f.g.nodes[1].coverage = 40.0 * static_cast<double>(copies + 1);
    f.g.nodes[2].coverage = 40.0 * static_cast<double>(std::max<size_t>(copies, 1));
    // a -> b along the genome; R enters by its end 0 when stored forward, by its end 1 when reversed.
    const uint8_t rIn = reverseR ? 1 : 0, rOut = reverseR ? 0 : 1;
    auto link = [&](unsigned a, uint8_t aEnd, unsigned b, uint8_t bEnd) {
        f.g.nodes[a].ends[aEnd].push_back({b, bEnd});
        f.g.nodes[b].ends[bEnd].push_back({a, aEnd});
    };
    link(0, 1, 1, rIn);
    link(1, rOut, 3, 0);
    if (copies > 0) { link(1, rOut, 2, 0); link(2, 1, 1, rIn); }
    return f;
}

void tile(std::vector<Pair>& out, const std::string& g, size_t step, size_t len, size_t fmin, size_t fmax,
          unsigned seed) {
    std::mt19937 rng(seed);
    for (size_t p = 0; p + fmax <= g.size(); p += step) {
        const size_t frag = fmin + (fmax > fmin ? rng() % (fmax - fmin + 1) : 0);
        out.push_back({g.substr(p, len), rc(g.substr(p + frag - len, len))});
    }
}

uint64_t oid(uint32_t u, int o) { return (static_cast<uint64_t>(u) << 1) | static_cast<uint64_t>(o); }

// ---- 2. loci and lookups -----------------------------------------------------------------------

void locusTests() {
    std::printf("findLoci() and Table\n");
    for (int reversed = 0; reversed < 2; ++reversed) {
        const Fixture f = makeFixture(1, 60, 1, 400, reversed != 0);
        const std::vector<ts::tandem::Locus> loci = ts::tandem::findLoci(f.g);
        const std::string tag = reversed ? " (R stored reversed)" : "";
        expect(loci.size() == 1, "one tandem locus in U R L R X" + tag);
        if (loci.size() != 1) continue;
        const ts::tandem::Locus& l = loci[0];
        // R is reported forward; with R stored reversed the locus is the mirror image.
        const uint64_t A = reversed ? oid(3, 1) : oid(0, 0), E = reversed ? oid(0, 1) : oid(3, 0);
        const uint64_t B = reversed ? oid(2, 1) : oid(2, 0);
        expect(l.R == oid(1, 0) && l.B == B && l.A == A && l.E == E, "R, body, entry and exit are the expected oriented nodes" + tag);

        ts::tandem::Table t;
        ts::tandem::LocusResult lr;
        lr.locus = l;
        lr.verdict.copies = 1;
        t.loci.push_back(lr);
        t.index();
        expect(t.copies(l.A, l.R, l.B, l.E) == 1, "copies(): the locus as found" + tag);
        expect(t.copies(l.E ^ 1, l.R ^ 1, l.B ^ 1, l.A ^ 1) == 1, "copies(): the same locus walked from the other side" + tag);
        expect(t.copies(l.E, l.R, l.B, l.A) == -1 && t.copies(l.A, l.R, l.B ^ 1, l.E) == -1 &&
               t.copies(l.A ^ 1, l.R, l.B, l.E) == -1 && t.copies(l.A, l.R ^ 1, l.B, l.E) == -1,
               "copies(): any other entry, body, exit or direction is no certificate" + tag);
        uint64_t refuted = 0;
        expect(t.refutedSuccessor(l.A, l.R, refuted) && refuted == l.E, "one copy: after the entry flank the exit is ruled out" + tag);
        expect(t.refutedSuccessor(l.B, l.R, refuted) && refuted == l.B, "one copy: after the body the body is ruled out" + tag);
        expect(t.refutedSuccessor(l.E ^ 1, l.R ^ 1, refuted) && refuted == (l.A ^ 1), "one copy, mirrored: after the exit flank the entry is ruled out" + tag);
        expect(t.refutedSuccessor(l.B ^ 1, l.R ^ 1, refuted) && refuted == (l.B ^ 1), "one copy, mirrored: after the body the body is ruled out" + tag);
        expect(!t.refutedSuccessor(l.E, l.R, refuted) && !t.refutedSuccessor(l.A ^ 1, l.R ^ 1, refuted),
               "a tail that does not enter R rules nothing out" + tag);
        t.loci[0].verdict.copies = 2;
        expect(!t.refutedSuccessor(l.A, l.R, refuted), "two copies rule no successor out (the body follows the body once)" + tag);
        expect(t.copies(l.A, l.R, l.B, l.E) == 2, "copies(): two" + tag);
        t.loci[0].verdict.copies = -1;
        expect(t.copies(l.A, l.R, l.B, l.E) == -1 && !t.refutedSuccessor(l.A, l.R, refuted), "an undecided locus certifies nothing" + tag);
    }
    {
        // No loop edge: no locus. A body attached elsewhere too: no locus.
        Fixture f = makeFixture(0, 60, 1, 400, false);
        expect(ts::tandem::findLoci(f.g).empty(), "no loop, no locus");
        Fixture h = makeFixture(1, 60, 1, 400, false);
        h.g.nodes.resize(5);
        h.g.nodes[4].seq = dna(200, 77);
        h.g.nodes[4].coverage = 40;
        h.g.nodes[2].ends[1].push_back({4, 0});
        h.g.nodes[4].ends[0].push_back({2, 1});
        expect(ts::tandem::findLoci(h.g).empty(), "a body with a second way out is not a simple tandem loop");
        Fixture d = makeFixture(1, 60, 1, 400, false);
        d.g.nodes[2].deleted = true;
        expect(ts::tandem::findLoci(d.g).empty(), "a deleted body is no body");
        // n1: entry and exit are one unitig (a ring U R (L R) closed on U): not an array between two flanks.
        Fixture ring = makeFixture(1, 60, 1, 400, false);
        ring.g.nodes[3].deleted = true;
        ring.g.nodes[1].ends[1].clear();
        ring.g.nodes[1].ends[1].push_back({2, 0});
        ring.g.nodes[1].ends[1].push_back({0, 0});
        ring.g.nodes[0].ends[0].push_back({1, 1});
        expect(ts::tandem::findLoci(ring.g).empty(), "entry and exit on one unitig (a ring through R): no locus");
    }
}

// ---- 3. counting -------------------------------------------------------------------------------

bool sameEvidence(const Evidence& a, const Evidence& b) {
    return a.ab == b.ab && a.be == b.be && a.bb == b.bb && a.ae == b.ae && a.other == b.other && a.lambda == b.lambda &&
           a.rateShape == b.rateShape && a.threadWindows == b.threadWindows && a.noise == b.noise && a.scale == b.scale &&
           a.flanksSingleCopy == b.flanksSingleCopy && a.haveRatio == b.haveRatio && a.bodyDepth == b.bodyDepth &&
           a.repeatDepth == b.repeatDepth && a.ratio == b.ratio && a.ratioCenter == b.ratioCenter && a.ratioSd == b.ratioSd &&
           a.ratioDev == b.ratioDev && a.haveNear == b.haveNear && a.exactReads == b.exactReads && a.nearReads == b.nearReads &&
           a.nearP == b.nearP && a.nearWindows == b.nearWindows;
}

void countingTests() {
    std::printf("build(): exact thread counts\n");
    for (int reversed = 0; reversed < 2; ++reversed) {
        const Fixture f = makeFixture(1, 60, 1, 3000, reversed != 0);
        const std::string &U = f.U, &R = f.R, &L = f.L, &X = f.X;
        const std::string junk = dna(40, 99);
        std::vector<Pair> pairs;
        const std::string arb = U.substr(U.size() - 10) + R + L + R.substr(0, 10);
        const std::string bre = R.substr(R.size() - 10) + L + R + X.substr(0, 10);
        const std::string are = U.substr(U.size() - 5) + R + X.substr(0, 5);
        const std::string brb = R.substr(R.size() - 5) + L + R + L + R.substr(0, 5);
        for (int i = 0; i < 4; ++i) pairs.push_back({arb, junk});
        for (int i = 0; i < 3; ++i) pairs.push_back({junk, rc(bre)});          // the other strand, the second mate
        for (int i = 0; i < 2; ++i) pairs.push_back({rc(are), junk});
        pairs.push_back({brb, junk});
        // m3, counting is per fragment: two mates that show the same pairing are one observation;
        // two mates that show different pairings are one observation of each.
        pairs.push_back({arb, rc(arb)});
        pairs.push_back({arb, rc(bre)});
        // Not counted: one flank base only; a mismatch inside R; R cut short.
        pairs.push_back({U.substr(U.size() - 1) + R + L + R.substr(0, 10), junk});
        pairs.push_back({U.substr(U.size() - 10) + R + L, junk});
        std::string bad = arb;
        bad[10 + 30] = other(bad[10 + 30], bad[10 + 30]);
        pairs.push_back({bad, junk});
        pairs.push_back({U.substr(U.size() - 10) + R.substr(0, R.size() - 1), junk});
        // "other": R between two bases that belong to no neighbour.
        const std::string left = std::string(1, other(U[U.size() - 2], R[R.size() - 1])) + std::string(1, other(U.back(), L[0]));
        const std::string right = std::string(1, other(L[0], X[0])) + std::string(1, other(R[0], X[1]));
        pairs.push_back({left + R + right, junk});
        // Variant units: R with two and with three substitutions, between foreign flanks (three
        // fragments, one of them seen by both mates); four substitutions are no variant of R.
        auto mutate = [&](std::vector<size_t> at) {
            std::string v = R;
            for (size_t q : at) v[q] = other(v[q], v[q]);
            return v;
        };
        const std::string fam = dna(15, 81) + mutate({20, 40}) + dna(15, 82);
        pairs.push_back({fam, junk});
        pairs.push_back({fam, rc(fam)});
        pairs.push_back({junk, rc(dna(15, 83) + mutate({3, 30, 57}) + dna(15, 84))});
        pairs.push_back({dna(15, 85) + mutate({3, 20, 40, 57}) + dna(15, 86), junk});
        // Calibration: the flanks tiled, so the control windows have something to count.
        tile(pairs, U, 3, 100, 300, 300, 5);
        tile(pairs, X, 3, 100, 300, 300, 6);
        const ts::SequenceStore reads = store(pairs, "tc-count");
        std::vector<uint8_t> single = {1, 0, 0, 1};
        const ts::tandem::Table t = ts::tandem::build(f.g, reads, single, 40.0, 3);
        const std::string tag = reversed ? " (R stored reversed)" : "";
        expect(t.loci.size() == 1, "one locus counted" + tag);
        if (t.loci.size() != 1) continue;
        const Evidence& e = t.loci[0].evidence;
        // With R stored reversed the locus is the mirror image: entry and exit swap, and so do
        // A-R-B and B-R-E.
        const double ab = reversed ? e.be : e.ab, be = reversed ? e.ab : e.be;
        char got[240];
        std::snprintf(got, sizeof got, " [ARB=%.0f BRE=%.0f BRB=%.0f ARE=%.0f other=%.0f lambda=%.2f windows=%d exact=%.0f near=%.0f nearP=%.4f noise=%.5f ratio=%.3f oneCopy=%.3f sd=%.3f]",
                      e.ab, e.be, e.bb, e.ae, e.other, e.lambda, e.threadWindows, e.exactReads, e.nearReads, e.nearP, e.noise,
                      e.ratio, std::exp(e.ratioCenter), e.ratioSd);
        expect(ab == 6 && be == 4 && e.bb == 1 && e.ae == 2 && e.other == 1,
               std::string("fragments: A-R-B 6 (4 + both mates of one + one of a pair), B-R-E 4, B-R-B 1, A-R-E 2, other 1; short, mismatched and cut reads not counted") + got + tag);
        expect(e.threadWindows >= ts::tandem::kMinWindows && e.lambda > 5,
               "the single-copy expectation comes from control windows in the flanks" + tag);
        expect(e.flanksSingleCopy && std::fabs(e.scale - 1.0) < 1e-12, "both flanks are single-copy unitigs at the single-copy depth" + tag);
        // The census: 15 fragments carry R itself (every read above with a whole R), 4 carry it at
        // 1-3 substitutions (the mismatched read and the three variant fragments); no control window
        // of the error-free flanks shows a near match, so that share is beyond all of them.
        expect(e.haveNear && e.exactReads == 15 && e.nearReads == 4,
               std::string("variant census: 15 fragments with R, 4 with R at 1-3 substitutions (4 substitutions is not a variant)") + got + tag);
        expect(e.nearRate > 0 && e.nearRate < 0.001 && t.loci[0].verdict.nearLimit < 4,
               "variant census: the flanks are error-free, so the near-match rate is half a count over all their fragments" + tag);
        expect(e.nearWindows >= ts::tandem::kMinWindows && e.nearP < ts::tandem::kFitP,
               "no single-copy window shows that share of near matches: the census is significant" + tag);
        expect(e.noise > 0 && e.noise < 0.01, "noise: the stray share of the control fragments (none here, half a count over all of them)" + tag);
        expect(e.haveRatio && e.ratioDev.size() >= static_cast<size_t>(ts::tandem::kMinWindows) && std::fabs(std::exp(e.ratioCenter) - 0.5) < 0.05 &&
               e.ratioSd > 0 && e.repeatDepth > 0 && e.bodyDepth > 0,
               "the depth ratio is calibrated on one-copy layouts of the flanks: about one half" + tag);
        // One thread: same evidence (the pass is deterministic in the number of threads).
        const ts::tandem::Table t1 = ts::tandem::build(f.g, reads, single, 40.0, 1);
        expect(sameEvidence(t1.loci[0].evidence, e), "1 thread and 3 threads count the same" + tag);

        // M2: a flank outside the single-copy set is refused, whatever the counts say.
        const ts::tandem::Table pooled = ts::tandem::build(f.g, reads, {1, 0, 0, 0}, 40.0, 2);
        expect(!pooled.loci[0].evidence.flanksSingleCopy && pooled.loci[0].verdict.copies < 0,
               "an exit that is not a single-copy unitig: flanksSingleCopy = 0, undecided" + tag);

        // m2: the evidence of a locus does not depend on the other loci of the run. A second locus
        // with a short R and a 2 kb body (longer than a control layout) is added to the graph; its
        // flanks are not calibration sequence. The first locus must come out bit for bit the same.
        if (!reversed) {
            ts::UnitigGraph g2 = f.g;
            const size_t ov = static_cast<size_t>(f.k) - 1;
            const std::string U2 = dna(3000, 41), R2 = dna(44, 42), L2 = dna(2000, 43), X2 = dna(3000, 44);
            g2.nodes.resize(8);
            g2.nodes[4].seq = U2 + R2.substr(0, ov);
            g2.nodes[5].seq = R2;
            g2.nodes[6].seq = R2.substr(R2.size() - ov) + L2 + R2.substr(0, ov);
            g2.nodes[7].seq = R2.substr(R2.size() - ov) + X2;
            for (size_t u = 4; u < 8; ++u) g2.nodes[u].coverage = 40;
            auto link = [&](unsigned a, uint8_t aEnd, unsigned b, uint8_t bEnd) {
                g2.nodes[a].ends[aEnd].push_back({b, bEnd});
                g2.nodes[b].ends[bEnd].push_back({a, aEnd});
            };
            link(4, 1, 5, 0); link(5, 1, 7, 0); link(5, 1, 6, 0); link(6, 1, 5, 0);
            const ts::tandem::Table both = ts::tandem::build(g2, reads, {1, 0, 0, 1, 0, 0, 0, 0}, 40.0, 3);
            expect(both.loci.size() == 2 && both.at(1) && sameEvidence(both.at(1)->evidence, e) &&
                   both.at(1)->verdict.pBest == t.loci[0].verdict.pBest,
                   "a second locus in the run (short R, 2 kb body) changes nothing at the first");
        }
    }
}

// ---- 4. the resolver ---------------------------------------------------------------------------

enum class Outcome { Collapsed, Correct, NotJoined, Other };
const char* outcomeName(Outcome v) {
    switch (v) {
        case Outcome::Collapsed: return "joined with the WRONG copy number";
        case Outcome::Correct: return "joined with the TRUE copy number";
        case Outcome::NotJoined: return "not joined";
        default: return "other";
    }
}
struct Run { Outcome v = Outcome::Other; std::string log; std::vector<std::string> seqs; std::vector<ts::ledger::JoinRecord> rows; };

enum class Extra { None, VariantFamily, DeepBody };
struct Opt {
    const char* cert = "0";            // TESSERACT_TANDEM_CERT; nullptr = unset, which is on since 1.8.0b2
    bool reverseR = false;
    const char* guard = "1";           // TESSERACT_FIX_REVISIT_GUARD
    const char* maxCopies = nullptr;   // TESSERACT_TANDEM_CERT_MAX_COPIES
    const char* loopDominance = nullptr;
    Extra extra = Extra::None;
    bool ledger = false;
};

Run runCase(size_t copies, size_t bodyLen, const Opt& o) {
    releaseDefaults();
    setFlag("TESSERACT_FIX_REVISIT_GUARD", o.guard);
    setFlag("TESSERACT_TANDEM_CERT", o.cert);
    setFlag("TESSERACT_TANDEM_CERT_MAX_COPIES", o.maxCopies);
    setFlag("TESSERACT_LOOP_DOMINANCE", o.loopDominance);
    const Fixture f = makeFixture(copies, 60, bodyLen, 6000, o.reverseR);
    std::vector<Pair> pairs;
    tile(pairs, f.genome, 2, 100, 400, 600, 7);
    if (o.extra == Extra::VariantFamily) {
        // A near-identical unit elsewhere in the genome: R with two substitutions between foreign
        // flanks, read as deeply as the rest. No k-mer of it is in the graph.
        std::string v = f.R;
        v[20] = other(v[20], v[20]);
        v[40] = other(v[40], v[40]);
        tile(pairs, dna(300, 71) + v + dna(300, 72), 2, 100, 300, 400, 9);
    } else if (o.extra == Extra::DeepBody) {
        // Reads that cover the body and stop inside R on either side: the body becomes about three
        // times as deep as one copy, R gains less, and no read threads anything new.
        const std::string s = f.R.substr(f.R.size() - 40) + f.L + f.R.substr(0, 40);
        const std::string junk = dna(40, 99);
        for (int i = 0; i < 150; ++i) pairs.push_back({s, junk});
    }
    const ts::SequenceStore reads = store(pairs, "tc-resolve");
    ts::UnitigGraph g = f.g;
    std::filesystem::path ledgerDir;
    if (o.ledger) {
        ledgerDir = std::filesystem::temp_directory_path() / ("tesseract-tc-ledger-" + std::to_string(getpid()));
        std::filesystem::create_directories(ledgerDir);
        setFlag("TESSERACT_LEDGER", "1");
        ts::ledger::open(ledgerDir.string());
    }
    StderrCapture cap;
    cap.start();
    ts::PairedResolver r(g, reads, 1, 2, 2.0, 0.10);
    r.setScaffolding(true);
    r.buildSupport();
    Run out;
    std::vector<double> covs;
    r.resolve(out.seqs, covs);
    out.log = cap.stop();
    if (o.ledger) {
        out.rows = ts::ledger::joinRecords();
        ts::ledger::close();
        setFlag("TESSERACT_LEDGER", nullptr);
        std::filesystem::remove_all(ledgerDir);
    }
    const std::string collapsed = f.U + f.R + f.X;
    bool joined = false, correct = false, wrong = false;
    for (const auto& s0 : out.seqs) {
        const std::string s = s0.find(f.U.substr(0, 50)) != std::string::npos ? s0 : rc(s0);
        const bool u = s.find(f.U.substr(0, 50)) != std::string::npos;
        const bool x = s.find(f.X.substr(f.X.size() - 50)) != std::string::npos;
        if (u && x) {
            joined = true;
            if (s.find(f.genome) != std::string::npos) correct = true;
            else if (s.find(collapsed) != std::string::npos) wrong = true;
        }
    }
    out.v = !joined ? Outcome::NotJoined : correct ? Outcome::Correct : wrong ? Outcome::Collapsed : Outcome::Other;
    const auto tl = lines(out.log, "[tandem]");
    std::printf("[copies=%zu body=%zu cert=%s%s%s%s%s] %s | %s\n", copies, bodyLen, o.cert ? o.cert : "-", o.reverseR ? " reversed" : "",
                o.maxCopies ? " maxCopies" : "", o.loopDominance ? " loopDominance" : "",
                o.extra == Extra::VariantFamily ? " +variants" : o.extra == Extra::DeepBody ? " +deep body" : "",
                outcomeName(out.v), tl.empty() ? "(no [tandem] line)" : tl[0].c_str());
    if (std::getenv("V3R_DUMP_LOG")) std::printf("%s", out.log.c_str());
    setFlag("TESSERACT_TANDEM_CERT_MAX_COPIES", nullptr);
    setFlag("TESSERACT_LOOP_DOMINANCE", nullptr);
    return out;
}
Opt cert(const char* value) { Opt o; o.cert = value; return o; }

bool has(const std::string& line, const std::string& what) { return line.find(what) != std::string::npos; }
const ts::ledger::JoinRecord* tandemRow(const Run& r) {
    for (const auto& row : r.rows) if (row.kind == "tandem_cert") return &row;
    return nullptr;
}

void resolverTests() {
    std::printf("resolver\n");
    // Short body (61 bp at k = 31, not anchorable): the release offers only U R X and the guard refuses it.
    for (size_t copies : {size_t{1}, size_t{2}}) {
        const std::string c = "n=" + std::to_string(copies);
        const Run off = runCase(copies, 1, cert("0"));
        expect(off.v == Outcome::NotJoined, c + " flag 0: the guard refuses");
        expect(off.log.find("[tandem") == std::string::npos, c + " flag 0: no [tandem line is printed");
        const Run unset = runCase(copies, 1, cert(nullptr)), one = runCase(copies, 1, cert("1"));
        expect(unset.seqs == one.seqs && lines(unset.log, "[tandem]") == lines(one.log, "[tandem]") &&
               lines(unset.log, "[tandem]").size() == 1, c + " flag unset: decides, exactly as flag 1 (the default)");

        const Run audit = runCase(copies, 1, cert("2"));
        const auto al = lines(audit.log, "[tandem]");
        expect(audit.seqs == off.seqs, c + " audit: contigs identical to the flag off");
        expect(al.size() == 1, c + " audit: one [tandem] line for the one locus");
        if (!al.empty()) {
            expect(field(al[0], "R") == 1 && field(al[0], "B") == 2 && field(al[0], "lenR") == 60 && field(al[0], "lenB") == 61 &&
                   field(al[0], "period") == 61, c + " audit: the line names R, the body and the period");
            expect(field(al[0], "ARB") > 5 && field(al[0], "BRE") > 5 && field(al[0], "ARE") == 0 &&
                   (copies == 1 ? field(al[0], "BRB") == 0 : field(al[0], "BRB") > 5),
                   c + " audit: thread counts as the genome has them");
            expect(field(al[0], "flanksSingleCopy") == 1 && field(al[0], "near") == 0 && field(al[0], "best") == static_cast<long long>(copies),
                   c + " audit: single-copy flanks, no variant unit, the mode is the true copy number");
            if (copies == 1)
                expect(has(al[0], " verdict=n1 ") && has(al[0], "reason=certified"), c + " audit: certified at the true copy number");
            else
                expect(has(al[0], " verdict=undecided ") && has(al[0], "reason=copies_above_limit"),
                       c + " audit: two copies are the mode and are not certified (kMaxCertified = 1)");
        }
        const auto ar = lines(audit.log, "[tandem-result]");
        expect(ar.size() == 1 && field(ar[0], "mode") == 2 && field(ar[0], "guardLifted") == 0 && field(ar[0], "tieResolved") == 0 &&
               field(ar[0], "redirected") == 0 && field(ar[0], "joins") == 0, c + " audit: nothing decided");
        const auto rv = lines(audit.log, "[revisit]");
        expect(!rv.empty() && field(rv[0], "refused") > 0, c + " audit: the guard still refuses");

        for (int reversed = 0; reversed < 2; ++reversed) {
            const std::string tag = reversed ? " (R stored reversed)" : "";
            Opt o = cert("1");
            o.reverseR = reversed != 0;
            if (copies == 1) {
                const Run act = runCase(copies, 1, o);
                expect(act.v == Outcome::Correct, c + " decide: joined with the TRUE copy number" + tag);
                const auto res = lines(act.log, "[tandem-result]");
                expect(res.size() == 1 && field(res[0], "mode") == 1 && field(res[0], "guardLifted") > 0 && field(res[0], "joins") == 1,
                       c + " decide: the guard is lifted by the certificate, one join" + tag);
                const auto rv1 = lines(act.log, "[revisit]");
                expect(!rv1.empty() && field(rv1[0], "refused") == 0, c + " decide: nothing refused" + tag);
            } else {
                // M4: no certificate above one copy, so the release outcome stands ...
                Opt offO;
                offO.reverseR = reversed != 0;
                const Run offR = runCase(copies, 1, offO);
                const Run act = runCase(copies, 1, o);
                expect(act.v == Outcome::NotJoined && act.seqs == offR.seqs, c + " decide: not certified, the guard refuses as in the release" + tag);
                const auto res = lines(act.log, "[tandem-result]");
                expect(res.size() == 1 && field(res[0], "guardLifted") == 0 && field(res[0], "guardKept") > 0 && field(res[0], "joins") == 0,
                       c + " decide: guardKept > 0, no join" + tag);
                // ... and the spelling of n >= 2 stays reachable for the day it can be validated.
                o.maxCopies = "2";
                const Run exp = runCase(copies, 1, o);
                expect(exp.v == Outcome::Correct, c + " decide with TESSERACT_TANDEM_CERT_MAX_COPIES=2: joined with the TRUE copy number" + tag);
            }
        }
    }
    // The T07 guard switched off: the release joins U R X with the unit deleted; a certificate
    // spells the array there too (it is the measurement the guard was waiting for, not a part of it).
    {
        Opt o;
        o.guard = "0";
        const Run off = runCase(1, 1, o);
        o.cert = "1";
        const Run act = runCase(1, 1, o);
        expect(off.v == Outcome::Collapsed, "guard off, flag 0: the release collapse (T07)");
        expect(act.v == Outcome::Correct, "guard off, decide: joined with the TRUE copy number");
    }
    // No loop: nothing to certify, nothing changes.
    {
        const Run off = runCase(0, 1, cert("0")), act = runCase(0, 1, cert("1"));
        expect(off.v == Outcome::Correct && act.seqs == off.seqs, "no loop: joined as before, contigs identical with the flag on");
        expect(lines(act.log, "[tandem]").empty(), "no loop: no locus logged");
    }
    // m7: TESSERACT_LOOP_DOMINANCE (F4b) with the certificate. F4b compares single-read counts of
    // the exit and of the loop-back; no read thread spans this array, so it has nothing to compare
    // and refuses. Asked first, it kept the end open although the copy number was certified.
    {
        Opt o;
        o.loopDominance = "1";
        const Run off = runCase(1, 1, o);
        o.cert = "1";
        const Run act = runCase(1, 1, o);
        expect(off.v == Outcome::NotJoined, "loop dominance on, flag 0: F4b has no read evidence and refuses");
        expect(act.v == Outcome::Correct, "loop dominance on, decide: the certificate is asked first, joined with the TRUE copy number");
        const auto res = lines(act.log, "[tandem-result]");
        expect(res.size() == 1 && field(res[0], "guardLifted") > 0, "loop dominance on, decide: guardLifted > 0");
    }
    // M3c: a family of near-identical units in the reads. The exact threads are those of one copy,
    // but exact counting cannot see the variants: refused, and the release outcome stands.
    {
        Opt o;
        o.extra = Extra::VariantFamily;
        const Run off = runCase(1, 1, o);
        o.cert = "1";
        const Run act = runCase(1, 1, o);
        const auto al = lines(act.log, "[tandem]");
        expect(al.size() == 1 && has(al[0], "reason=variant_units") && field(al[0], "near") >= ts::tandem::kMinNear,
               "variant units of R in the reads: variant_units");
        expect(act.seqs == off.seqs && off.v == Outcome::NotJoined, "variant units: the guard refuses as in the release");
    }
    // M3a: a body deeper than one copy of R allows (B/R near one where one copy shows one half).
    {
        Opt o;
        o.extra = Extra::DeepBody;
        const Run off = runCase(1, 1, o);
        o.cert = "1";
        const Run act = runCase(1, 1, o);
        const auto al = lines(act.log, "[tandem]");
        expect(al.size() == 1 && has(al[0], "reason=depth_ratio_misfit") && field(al[0], "best") == 1,
               "R not twice as deep as the body: depth_ratio_misfit");
        expect(act.seqs == off.seqs && off.v == Outcome::NotJoined, "depth ratio misfit: the guard refuses as in the release");
    }
    // Anchorable body, 100 bp unitig (40 bp + 2 x 30): body and exit are both candidates of U, the
    // exit wins on pair counts, and the release joins U R X with the body left out as a contig of
    // its own (no revisit, so the T07 guard never sees it). The certificate rules the exit out after U.
    {
        const Run off = runCase(1, 40, cert("0"));
        const Run audit = runCase(1, 40, cert("2"));
        const Run act = runCase(1, 40, cert("1"));
        expect(off.v == Outcome::Collapsed, "anchorable 100 bp body, release: joined with the body left out (the defect)");
        const auto al = lines(audit.log, "[tandem]");
        expect(audit.seqs == off.seqs, "anchorable 100 bp body, audit: contigs identical to the flag off");
        expect(al.size() == 1 && has(al[0], " verdict=n1 "), "anchorable 100 bp body, audit: certified at one copy");
        expect(act.v == Outcome::Correct, "anchorable 100 bp body, decide: joined with the body in place");
        const auto res = lines(act.log, "[tandem-result]");
        expect(res.size() == 1 && field(res[0], "redirected") > 0 && field(res[0], "guardLifted") == 0 && field(res[0], "joins") >= 1,
               "anchorable 100 bp body, decide: the ruled-out exit is replaced by the body (redirected > 0)");
        expect(act.seqs.size() == 1, "anchorable 100 bp body, decide: one contig, no stray body");
        // The redirect needs the certificate: with a variant family in the reads the locus is
        // refused and the release's pick stands, defect and all.
        Opt o;
        o.extra = Extra::VariantFamily;
        const Run offV = runCase(1, 40, o);
        o.cert = "1";
        const Run actV = runCase(1, 40, o);
        const auto resV = lines(actV.log, "[tandem-result]");
        expect(actV.seqs == offV.seqs && resV.size() == 1 && field(resV[0], "redirected") == 0 && field(resV[0], "tieResolved") == 0 &&
               field(resV[0], "joins") == 0, "anchorable 100 bp body, no certificate: no redirect, the release outcome stands");
    }
    // Anchorable body, 180 bp unitig: the release scores body and exit within the tie ratio
    // (rival_within_tie_ratio; here a later stage still closes it). With the certificate there is
    // no tie to refuse.
    {
        const Run off = runCase(1, 120, cert("0"));
        const Run act = runCase(1, 120, cert("1"));
        const auto f0 = lines(off.log, "[resolveflags]"), f1 = lines(act.log, "[resolveflags]");
        expect(!f0.empty() && field(f0[0], "tie") > 0, "anchorable 180 bp body, release: body and exit tie");
        const auto res = lines(act.log, "[tandem-result]");
        expect(res.size() == 1 && field(res[0], "tieResolved") > 0 && !f1.empty() && field(f1[0], "tie") == 0,
               "anchorable 180 bp body, decide: the tie is resolved by the certificate (tieResolved > 0, tie = 0)");
        expect(act.v == Outcome::Correct, "anchorable 180 bp body, decide: joined with the body in place");
    }
    // m5: the ledger. A join made on a certificate has a row of its own (kind tandem_cert, decision
    // "certify") that names the hook, the locus, the counts and the posterior; the ledger changes
    // no contig; without a certificate there is no such row.
    {
        Opt o = cert("1");
        const Run plain = runCase(1, 1, o);
        o.ledger = true;
        const Run led = runCase(1, 1, o);
        const ts::ledger::JoinRecord* row = tandemRow(led);
        expect(led.seqs == plain.seqs, "ledger on: contigs identical");
        expect(row != nullptr, "ledger: a tandem_cert row for the certified join");
        if (row) {
            std::printf("  ledger row: decision=%s reason=%s split=%s thread_reads=%lld\n", row->decision.c_str(), row->reason.c_str(),
                        row->perSourceSplit.c_str(), row->threadReads);
            expect(row->decision == "certify" && has(row->reason, "tandem_cert:guard;R=1;B=2;") && has(row->reason, ";n=1;posterior=") &&
                   has(row->perSourceSplit, "ARB=") && has(row->perSourceSplit, ";BRB=0;ARE=0;") && row->threadReads > 10,
                   "ledger: the row names the hook, the locus, the counts and the posterior");
            size_t n = 0;
            for (const auto& x : led.rows) if (x.kind == "tandem_cert") ++n;
            expect(n == 1, "ledger: one row for the one join");
        }
        Opt tie = cert("1");
        tie.ledger = true;
        const Run ledTie = runCase(1, 120, tie);
        const ts::ledger::JoinRecord* tieRow = tandemRow(ledTie);
        expect(tieRow && has(tieRow->reason, "tandem_cert:tie;"), "ledger: a tie resolved by the certificate is a tandem_cert:tie row");
        Opt red = cert("1");
        red.ledger = true;
        const Run ledRed = runCase(1, 40, red);
        const ts::ledger::JoinRecord* redRow = tandemRow(ledRed);
        expect(redRow && has(redRow->reason, "tandem_cert:redirect;"), "ledger: a redirected pick is a tandem_cert:redirect row");
        Opt aud = cert("2");
        aud.ledger = true;
        expect(tandemRow(runCase(1, 1, aud)) == nullptr, "ledger, audit mode: no tandem_cert row");
    }
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    decisionTests();
    locusTests();
    countingTests();
    resolverTests();
    releaseDefaults();
    unsetenv("TESSERACT_TANDEM_CERT");
    return finish("test_tandem_cert (F1)");
}
