// src/evidence.{h,cpp}: all evidence at one place, one probability per join.
//
// Formulas against their definitions; each kind of evidence moves the odds the way it must (a thin end is
// rarely hit by chance, a pair no molecule can make speaks against, one stray pair is a factor and never a
// veto, letters alone are never surer than their cell, a few letters need a pair, a tandem array shares its
// letters, rivals stand in the denominator, an end pair behind a short contig is no rival); letters are never
// invented; and on a simulated sample with known truth the fixed point is found and the stated certainty holds.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "evidence.h"
#include "steady_draws.h"
#include "test_env.h"

namespace ev = ts::evidence;

namespace {

int failures = 0;
void check(bool ok, const std::string& what) {
    if (!ok) { ++failures; std::fprintf(stderr, "FAIL: %s\n", what.c_str()); }
}

std::vector<std::uint64_t> bell(double mean, double sd, int top) {
    std::vector<std::uint64_t> h(static_cast<std::size_t>(top) + 1);
    for (int f = 0; f <= top; ++f) h[static_cast<std::size_t>(f)] = static_cast<std::uint64_t>(1e6 / sd * std::exp(-0.5 * std::pow((f - mean) / sd, 2)));
    return h;
}

ev::Counts plainCounts(std::size_t ends) {
    ev::Counts c;
    c.fragments = bell(300, 30, 700);
    c.readLength = 150; c.seed = 12; c.ends = ends;
    for (int x = 1; x <= 380; ++x) for (int k = 0; k < 20; ++k) c.outX.push_back(x);
    c.readsOfEnd.assign(ends, 4.0);
    c.fitInside = {10, 9000, 800, 150, 40, 30};
    c.deepReads = 1e5; c.deepStrays = 300;
    c.lettersCompared = 1e5; c.lettersDiffering = 500;
    c.composition = {1, 1, 1, 1};
    c.decoyTried = 1e6; c.decoyHits.assign(12, 0.0);
    for (int o = 1; o < 12; ++o) c.decoyHits[static_cast<std::size_t>(o)] = 1e6 * std::pow(0.25, o);
    for (int o = 12; o <= 98; ++o) c.overlapLengths.push_back(o);
    return c;
}

ev::State plainState(const ev::Sample& s) {
    ev::State st;
    st.T.assign(static_cast<std::size_t>(s.cells()), 1.0); st.F.assign(static_cast<std::size_t>(s.cells()), 1.0);
    st.T[0] = 0.25 * s.ends;
    st.psi.assign(static_cast<std::size_t>(s.reach - s.minGap + 1), 1.0 / (s.reach - s.minGap + 1));
    st.eps = 0.02; st.share = 0.5; st.falseEnds = 20; st.rho = 0.2;
    return st;
}

ev::Candidate linked(int a, int b, int pairs, int x = 100, int y = 190) {
    ev::Candidate c; c.a = a; c.b = b; c.lengthA = c.lengthB = 5000;
    for (int i = 0; i < pairs; ++i) c.pairs.push_back({x + i, y - i, 0.0});
    return c;
}

double one(const ev::Sample& s, const ev::State& st, ev::Candidate c, bool pair = false) {
    std::vector<ev::Candidate> v{c};
    ev::weigh(s, st, v); ev::posteriors(v);
    return pair ? v[0].pPair : v[0].p;
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();

    // ---- formulas
    for (int n : {1, 7, 40, 150})
        for (double e : {0.001, 0.02, 0.3})
            for (double level : {0.5, 0.99, ev::sure()}) {
                double c = 0; int m = 0;
                for (; m <= n; ++m) {
                    c += std::exp(std::lgamma(n + 1.0) - std::lgamma(m + 1.0) - std::lgamma(n - m + 1.0)) * std::pow(e, m) * std::pow(1 - e, n - m);
                    if (c >= level) break;
                }
                check(ev::binomialLimit(n, e, level) == std::min(m, n), "binomial limit against its definition");
            }
    check(std::fabs(ev::sure() - 100.0 / 101.0) < 1e-15 && ev::accept(0.9902) && !ev::accept(0.99), "the price is 100 : 1");
    check(ev::fitBucket(true, 0) == 0 && ev::fitBucket(false, 0) == 1 && ev::fitBucket(false, 2) == 3 && ev::fitBucket(false, 9) == 4 && ev::fitBucket(false, 0, true) == 5 && ev::fitBucket(true, 0, true) == 0, "fit of a read");
    check(ev::kFits == 7 && ev::fitBucket(true, 0, false, true) == 6 && ev::fitBucket(true, 3, true, true) == 6 && ev::fitBucket(false, 1, false, true) == 2,
          "a read cut inside its contig is a class of its own");
    // the price is one value: it moves the line of the decision and nothing else
    check(std::fabs(ev::sure(20) - 20.0 / 21.0) < 1e-15 && ev::accept(0.96, 20) && !ev::accept(0.95, 20) && !ev::accept(0.96) && ev::accept(0.9902, 100),
          "a join is made when it is right `price` times for each time it is wrong");
    {
        ev::Counts normal = plainCounts(2000), bold = normal, none = normal;
        bold.price = 20;
        none.price = 0;
        const ev::Sample sn = ev::learnSample(normal), sb = ev::learnSample(bold);
        check(sn.price == ev::kPrice && sb.price == 20 && ev::learnSample(none).price == ev::kPrice, "the sample carries the caller's price; none stated: 100");
        check(sn.reach == sb.reach && sn.letterError == sb.letterError && sn.exactSight == sb.exactSight && sn.fit == sb.fit && sn.chance == sb.chance,
              "what the sample teaches does not ask for the price");
    }

    // ---- the sample
    ev::Counts cnt = plainCounts(2000);
    for (int k = 0; k < 10; ++k) for (int j = 0; j < 3; ++j) cnt.links.push_back({2 * k, 2 * k + 101, 370, 375, 5, 0});   // 10 pairs of ends, 3 pairs each, no molecule
    for (int k = 0; k < 500; ++k) cnt.links.push_back({200 + 2 * k, 1201 + 2 * k, 100, 190, 1, 1});
    const ev::Sample s = ev::learnSample(cnt);
    double sum = 0;
    for (double p : s.pdf) sum += p;
    check(std::fabs(sum - 1) < 1e-9 && std::fabs(s.tail[0] - 1) < 1e-9 && s.tailAt(-5) == 1.0, "fragment lengths sum to one");
    check(s.reach > 370 && s.reach < 385, "the reach is the length one fragment in two hundred exceeds");
    check(s.minGap == -150 && s.impossible == s.reach + 150, "pairs longer than reach + read length at the largest overlap: no molecule");
    check(s.impossibleEnds == 10 && s.falseEnds > 10 && s.falseEnds < 4000, "false pairs of ends are counted, and those not seen are added");
    check(std::fabs(s.pileUp - 21.0 / 32.0) < 1e-12, "pile-up: 20 further pairs on 10 false places");
    check(s.fit[0] < 0 && s.fit[5] < 0 && s.fit[1] > 0, "a read that is cut or lies at several places speaks for a false pair when the false pairs are so more often");
    check(std::fabs(s.chance[6] - (1e6 * std::pow(0.25, 6) + 0.5) / (1e6 + 1)) < 1e-12 && s.chance[0] == 1.0, "chance of a few letters from the decoys");
    check(s.lengthEdges.size() == 4 && s.cells() == 16, "classes of overlap length from the sample's own quantiles");
    check(std::fabs(s.letterError - 501.0 / 100100.0) < 1e-12, "letters differing in confirmed overlaps");
    check(ev::letterCell(s, 11, 0) == 0 && ev::letterCell(s, 12, 0) == 1 && ev::letterCell(s, 98, 0) == 13, "cell: length class");
    check(ev::letterCell(s, 98, 1) == 14 && ev::letterCell(s, 98, 30) == 15, "cell: exact, as errors do, more");

    // ---- pairs
    const ev::State st = plainState(s);
    {
        ev::Candidate c = linked(0, 3, 1);
        ev::Sample thin = s, deep = s;
        thin.readsOfEnd.assign(2000, 1.0); thin.readsSum = 2000; deep.readsOfEnd.assign(2000, 1.0); deep.readsOfEnd[0] = deep.readsOfEnd[3] = 40; deep.readsSum = 2078;
        check(one(thin, st, c, true) > one(deep, st, c, true), "a thin end is rarely hit by a false pair, a deep one more often");
        ev::Candidate far = linked(0, 3, 1, 370, 375);
        check(one(s, st, far, true) < 0.05 && one(s, st, c, true) > 0.9, "a pair no molecule can make does not join");
        ev::State more = st; more.falseEnds = 2000;
        check(one(s, more, c, true) < one(s, st, c, true), "more false pairs in the sample, less trust in one pair");
        double strays = 0, should = 0;
        ev::Candidate a1 = c; a1.awayA = {50};
        const double with = ev::pairLogOdds(s, st, a1, 10, false, &strays, &should), without = ev::pairLogOdds(s, st, c, 10, false);
        check(std::fabs(with - without - std::log(1 - strays * (1 - st.eps))) < 1e-9 && strays > 0.9 && std::fabs(should - 2 - strays) < 1e-12,
              "a mate that should cross and does not: 1 - beta (1 - eps)");
        ev::Candidate a2 = c; a2.awayA = {379};
        check(std::fabs(ev::pairLogOdds(s, st, a2, 200, false) - ev::pairLogOdds(s, st, c, 200, false)) < 0.05, "a mate that could not reach says nothing");
        ev::Candidate shortPartner = a1; shortPartner.lengthB = 100;
        check(ev::pairLogOdds(s, st, shortPartner, 10, false) > with + 1, "a molecule may pass over a short partner");
        // one stray pair is a factor, never a veto (seen in one isolate); ten strays against one pair refuse
        ev::Candidate t05 = linked(0, 3, 10); t05.awayA = {60};
        ev::Candidate rev = linked(0, 3, 1); rev.awayA = {60, 61, 62, 63, 64, 65, 66, 67, 68, 69};
        check(ev::accept(one(s, st, t05, true)), "ten pairs and one stray: joined");
        check(!ev::accept(one(s, st, rev, true)) && one(s, st, rev, true) < 0.01, "one pair and ten strays: not joined");
        check(std::isfinite(one(s, st, rev, true)) && one(s, st, rev, true) > 0, "strays never make the odds zero");
    }
    // ---- rivals
    {
        std::vector<ev::Candidate> v{linked(0, 3, 3), linked(0, 5, 3)};
        ev::weigh(s, st, v); ev::posteriors(v);
        check(v[0].p < 0.5 && v[1].p < 0.5 && std::fabs(v[0].p - v[1].p) < 1e-12, "two partners alike: neither is joined");
        v[1].behind = true;
        ev::weigh(s, st, v); ev::posteriors(v);
        check(v[1].p == 0 && ev::accept(v[0].p), "ends that see each other over a short contig are no rival and no join");
    }
    // ---- letters
    {
        ev::Candidate c; c.a = 0; c.b = 3; c.gapKnown = true; c.gap = -98; c.shared = 98; c.lengthA = c.lengthB = 5000;
        ev::State half = st; half.share = 1e-9;
        check(one(s, half, c) < 0.5 + 1e-6, "letters alone are never surer than the share of true ones in their cell");
        ev::State good = st; good.T[13] = 30; good.F[13] = 1;
        ev::Candidate p1 = c; p1.pairs.push_back({150, 248, 0.0});
        check(one(s, good, p1) > one(s, good, c) && ev::accept(one(s, good, p1)), "a pair of the right length on top of the letters");
        ev::Candidate away = c; away.awayA = {40, 50, 60, 70}; away.awayB = {45, 55};
        check(one(s, good, away) < 0.01, "an overlap whose pairs should cross and all go elsewhere");
        // a few letters, looked at because a pair pointed there
        ev::Candidate three = linked(0, 3, 1, 150, 153), nine = three, none = three;
        three.gapKnown = nine.gapKnown = true; three.gap = -3; three.shared = 3; nine.gap = -9; nine.shared = 9;
        std::vector<ev::Candidate> v3{three, none}, v9{nine, none};
        ev::weigh(s, st, v3); ev::posteriors(v3); ev::weigh(s, st, v9); ev::posteriors(v9);
        check(v3[0].p < 0.9 && v9[0].p > v3[0].p && v9[0].p > 0.99 * v9[0].pPair, "three letters do not fix the distance, nine do");
        check(std::fabs(v3[0].pPair - v3[1].pPair) < 1e-12 && v3[0].pPair > v3[0].p, "the pair of ends is surer than any one distance");
        check(v3[1].gapMean > -12 && v3[1].gapMean < 100 && v3[1].gapSd > 1, "without letters the pairs name the distance and its spread");
    }
    // ---- tandem arrays
    {
        std::string unit = "ACGTTGC", text, rnd;
        for (int i = 0; i < 12; ++i) text += unit;
        std::mt19937 g(7);
        for (int i = 0; i < 84; ++i) rnd.push_back("ACGT"[g() % 4]);
        check(ev::sameArray(s, text, 40, 33) && ev::sameArray(s, text, 26, 40) && !ev::sameArray(s, rnd, 40, 33) && !ev::sameArray(s, text, 40, 40), "a text that lies on itself when moved");
        check(!ev::sameArray(s, text, 40, 37), "not by a move that is no period");
        ev::Candidate c; c.a = 0; c.b = 3; c.gapKnown = true; c.gap = -40; c.shared = 40; c.lengthA = c.lengthB = 5000; c.pairs.push_back({150, 190, 0.0});
        ev::Candidate d = c; d.gap = -33; d.shared = 33;
        ev::State good = st; for (double& t : good.T) t = 30; good.T[0] = st.T[0];
        std::vector<ev::Candidate> alone{c}, both{c, d};
        ev::weigh(s, good, alone); ev::posteriors(alone);
        both[0].array = both[1].array = 0;
        ev::weigh(s, good, both); ev::posteriors(both);
        check(ev::accept(alone[0].p) && !ev::accept(both[0].p) && !ev::accept(both[1].p) && ev::accept(both[0].pPair), "an array: the ends are neighbours, the distance stays open");
    }
    // ---- twins
    {
        std::mt19937 g(11);
        std::string a, b;
        for (int i = 0; i < 150; ++i) a.push_back("ACGT"[g() % 4]);
        for (int i = 0; i < 150; ++i) b.push_back("ACGT"[g() % 4]);
        std::string snp = a; snp[70] = snp[70] == 'A' ? 'C' : 'A';
        check(ev::twins(s, a, snp) && ev::twins(s, a, a.substr(40)) && !ev::twins(s, a, b) && !ev::twins(s, a, a.substr(145)), "two branches of a variant are twins, two unrelated ends are not");
    }
    // ---- letters are never invented
    // ---- an echo: the shared letters stand a second time in an end text, so another distance fits the letters as well
    {
        ev::Candidate nine = linked(0, 3, 1, 150, 153), none = nine;
        nine.gapKnown = true; nine.gap = -9; nine.shared = 9;
        std::vector<ev::Candidate> plain{nine, none}, echo{nine, none};
        echo[0].echo = 1;
        ev::weigh(s, st, plain); ev::posteriors(plain); ev::weigh(s, st, echo); ev::posteriors(echo);
        check(echo[0].p <= 0.5 && echo[0].p < plain[0].p && !ev::accept(echo[0].p), "an echo is a rival of the same weight: the distance is not sure");
        check(echo[0].pPair >= plain[0].pPair - 1e-12, "the two ends are neighbours all the same");
        echo[0].gapKnown = false; echo[0].shared = 0; plain[0].gapKnown = false; plain[0].shared = 0;
        ev::weigh(s, st, plain); ev::posteriors(plain); ev::weigh(s, st, echo); ev::posteriors(echo);
        check(std::fabs(echo[0].p - plain[0].p) < 1e-12, "without letters there is no echo");
    }
    // ---- overlaps of dead ends without a differing letter: the sample's own count per length
    {
        ev::Counts c = plainCounts(2000);
        c.exactPairs.assign(32, 0.0); c.exactFalse.assign(32, 0.0); c.exactUnit.assign(32, 0.0);
        const double f[8] = {70, 20, 6, 2, 1.0, 0.5, 0.3, 0.2};
        for (int L = 12; L <= 19; ++L) { c.exactPairs[static_cast<std::size_t>(L)] = 150; c.exactFalse[static_cast<std::size_t>(L)] = f[L - 12]; c.exactUnit[static_cast<std::size_t>(L)] = 0.01; }
        for (int L = 20; L <= 31; ++L) { c.exactPairs[static_cast<std::size_t>(L)] = 5; c.exactFalse[static_cast<std::size_t>(L)] = 0.2; c.exactUnit[static_cast<std::size_t>(L)] = 0.01; }
        const ev::Sample x = ev::learnSample(c);
        check(x.exactSight == 20, "the first length with far fewer overlaps than the lengths before it: there the graph sees");
        check(x.exactOdds[11] == 0 && x.exactOdds[20] == 0 && x.exactOdds[31] == 0, "no count below the seed and none where the graph sees");
        check(std::fabs(x.exactOdds[17] - 149.5 / 0.51) < 1e-9 && x.exactOdds[14] < ev::kPrice && x.exactOdds[17] > ev::kPrice, "true : false per length, with the one more a further made-up end could add");
        const ev::State xs = plainState(x);
        ev::Candidate e; e.a = 0; e.b = 3; e.gapKnown = true; e.gap = -18; e.shared = 18; e.lengthA = e.lengthB = 5000;
        const double cells = one(x, xs, e);
        e.exact = true;
        check(!ev::accept(cells) && ev::accept(one(x, xs, e)), "18 letters between dead ends, the sample counts 100 right for a wrong one: joined");
        e.gap = -14; e.shared = 14;
        check(!ev::accept(one(x, xs, e)), "14 letters, the sample counts fewer: not by this count");
        e.gap = -22; e.shared = 22;
        const double seen = one(x, xs, e);
        e.exact = false;
        check(std::fabs(seen - one(x, xs, e)) < 1e-12, "where the graph sees, the count says nothing");
        ev::Counts none = plainCounts(2000);
        check(ev::learnSample(none).exactSight == 0 && ev::learnSample(none).exactOdds.empty(), "nothing counted, nothing said");
        // the sight is read off the order of the counts: a length with few pairs between lengths with many is no sight
        ev::Counts dip = c;
        dip.exactPairs[18] = 60;
        check(ev::learnSample(dip).exactSight == 20 && ev::learnSample(dip).exactOdds[19] > ev::kPrice, "one poor length before the sight does not move it");
        ev::Counts flat = c;
        for (int L = 20; L <= 31; ++L) flat.exactPairs[static_cast<std::size_t>(L)] = 150 - 4 * (L - 20);
        const ev::Sample fs = ev::learnSample(flat);
        check(fs.exactSight == 0 && fs.exactOdds[25] > ev::kPrice, "counts that fall slowly have no sight: the count speaks at every length");
        ev::Counts lone = c;
        for (int L = 20; L <= 31; ++L) lone.exactPairs[static_cast<std::size_t>(L)] = 150;
        lone.exactPairs[31] = 5;
        check(ev::learnSample(lone).exactSight == 0, "one last length with few pairs is not rarer than the price");
    }
    // ---- letters that differ in an overlap: what the molecules behind them say (Candidate::misread)
    {
        ev::Candidate c; c.a = 0; c.b = 3; c.gapKnown = true; c.gap = -98; c.shared = 98; c.differ = 1; c.lengthA = c.lengthB = 5000;
        c.pairs.push_back({150, 248, 0.0});
        ev::State good = st; good.T[static_cast<std::size_t>(ev::letterCell(s, 98, 1))] = 3000; good.F[static_cast<std::size_t>(ev::letterCell(s, 98, 1))] = 1;
        const double plain = one(s, good, c);
        c.misread = -12;
        const double copies = one(s, good, c);
        check(ev::accept(plain) && !ev::accept(copies) && copies < plain, "several good molecules behind both letters: two copies, not joined");
        c.misread = 3;
        check(std::fabs(one(s, good, c) - plain) < 1e-12, "poor letters are no proof of one place: the molecules speak only against a join");
        {
            std::vector<ev::Candidate> v{c};
            v[0].misread = -12;
            ev::weigh(s, good, v, false); ev::posteriors(v, false);
            check(std::fabs(v[0].p - plain) < 1e-12, "asked without the verdicts on single candidates, the kind alone answers");
        }
        // the share of true ones in a kind is kept twice: a candidate without a verdict of its own is not weighed down by those that have one
        ev::State two = good;
        two.Tq = two.T; two.Fq = two.F;
        two.T[static_cast<std::size_t>(ev::letterCell(s, 98, 1))] = 1; two.F[static_cast<std::size_t>(ev::letterCell(s, 98, 1))] = 30;
        c.misread = 0;
        check(std::fabs(one(s, two, c) - plain) < 1e-12, "no verdict of its own: the share among the candidates without one");
        c.misread = -0.5;
        check(one(s, two, c) < plain && !ev::accept(one(s, two, c)), "a verdict of its own: the share among all of the kind, and the verdict");
        // a third end shows the shared letters as well: without a pair the letters cannot say which partner it is; a pair across can
        ev::Candidate e; e.a = 0; e.b = 3; e.gapKnown = true; e.gap = -40; e.shared = 40; e.differ = 0; e.lengthA = e.lengthB = 5000;
        ev::State cell = st; cell.T[static_cast<std::size_t>(ev::letterCell(s, 40, 0))] = 3000; cell.F[static_cast<std::size_t>(ev::letterCell(s, 40, 0))] = 1;
        const double alone = one(s, cell, e);
        e.otherA = 1;
        const double third = one(s, cell, e);
        check(ev::accept(alone) && third <= 0.5 + 1e-9 && !ev::accept(third), "a third end with the same letters is a rival: not joined on the letters alone");
        check(one(s, cell, e, true) <= 0.5 + 1e-9, "and the two ends are not neighbours for sure either");
        e.otherA = 0; e.little = true;
        check(one(s, cell, e) <= 0.5 + 1e-9 && !ev::accept(one(s, cell, e, true)), "letters that lie over themselves: no join, and no neighbours on such letters");
        e.little = false; e.otherB = 2;
        check(one(s, cell, e) < third, "two such ends are two rivals");
        e.otherB = 1;
        for (int k = 0; k < 3; ++k) e.pairs.push_back({150, 248 + k, 0.0});
        const double withPairs = one(s, cell, e);
        e.otherB = 0;
        const double pairsOnly = one(s, cell, e);
        check(withPairs > third && withPairs <= pairsOnly, "pairs across say which partner it is");
    }
    check(ev::mergeOverlap("TTACGT", "ACGTAA", 4) == "ACGT", "agreeing letters are written once");
    check(ev::mergeOverlap("TTACGT", "ACCTAA", 4) == "ACNT" && ev::mergeOverlap("TTACNT", "ACGTAA", 4) == "ACNT", "a letter the texts do not agree on is N");
    check(ev::mergeOverlap("ttacgt", "ACGTAA", 4) == "ACGT" && ev::mergeOverlap("AC", "ACGT", 3).empty(), "case does not matter; no text, no letters");

    // ---- a simulated sample with known truth: the fixed point, and the stated certainty
    {
        std::mt19937 rng(12345);
        const std::vector<std::uint64_t> h = bell(300, 30, 700);
        std::vector<double> w(h.begin(), h.end());
        draws::discrete_distribution<int> frag(w.begin(), w.end());
        draws::uniform_real_distribution<double> u(0, 1);
        const int pairsOfEnds = 3000, contig = 3000, anchor = 20;
        const double strayRate = 0.03;
        ev::Counts c = plainCounts(static_cast<std::size_t>(4 * pairsOfEnds));
        c.outX.clear(); c.links.clear(); c.overlapLengths.clear(); c.readsOfEnd.assign(c.ends, 0.0);
        c.lettersCompared = c.lettersDiffering = 0;
        struct Read { int x; int mateEnd; int y; };                       // mateEnd -1: elsewhere or nowhere
        std::vector<std::vector<Read>> reads(c.ends);
        std::vector<int> gapOf(static_cast<std::size_t>(pairsOfEnds));
        auto partner = [&](int e) { return e % 4 == 1 ? e + 1 : e - 1; };  // contig 2k ends at 4k+1, contig 2k+1 begins at 4k+2
        for (int k = 0; k < pairsOfEnds; ++k) {
            const int g = u(rng) < 0.4 ? -(12 + static_cast<int>(u(rng) * 87)) : static_cast<int>(u(rng) * 150);
            gapOf[static_cast<std::size_t>(k)] = g;
            const double depth = std::vector<double>{2, 6, 20}[static_cast<std::size_t>(u(rng) * 3)];
            for (int e : {4 * k + 1, 4 * k + 2}) {
                const int n = 1 + draws::poisson_distribution<int>(depth)(rng);
                for (int i = 0; i < n; ++i) {
                    const int x = 1 + static_cast<int>(u(rng) * 380), f = frag(rng);
                    c.outX.push_back(x);
                    if (f <= x) continue;                                 // mate inside the same contig
                    const int y = f - x - g;
                    const bool lands = y >= anchor && y <= contig && u(rng) >= strayRate;
                    reads[static_cast<std::size_t>(e)].push_back({x, lands ? partner(e) : -1, y});
                }
            }
        }
        // relatives: an end and the partner of another end share letters; some of them carry false pairs
        std::vector<std::pair<int, int>> relatives;
        for (int k = 0; k + 1 < pairsOfEnds; k += 3) {
            relatives.push_back({4 * k + 1, 4 * (k + 1) + 2});
            if (u(rng) < 0.2)
                for (int i = 0; i < 1 + static_cast<int>(u(rng) * 3); ++i) reads[static_cast<std::size_t>(4 * k + 1)].push_back({1 + static_cast<int>(u(rng) * 380), 4 * (k + 1) + 2, 1 + static_cast<int>(u(rng) * 380)});
        }
        for (int i = 0; i < 150; ++i) {                                   // false pairs between ends that share nothing
            const int a = 4 * static_cast<int>(u(rng) * pairsOfEnds) + 1, b = 4 * static_cast<int>(u(rng) * pairsOfEnds) + 2;
            if (b != a + 1) reads[static_cast<std::size_t>(a)].push_back({1 + static_cast<int>(u(rng) * 380), b, 1 + static_cast<int>(u(rng) * 380)});
        }
        for (std::size_t e = 0; e < reads.size(); ++e) {
            c.readsOfEnd[e] += static_cast<double>(reads[e].size());
            for (const Read& r : reads[e]) if (r.mateEnd >= 0) {
                c.readsOfEnd[static_cast<std::size_t>(r.mateEnd)] += 1;   // the mate is a read of its own end
                c.links.push_back({static_cast<int>(e), r.mateEnd, r.x, r.y, 1, 1});
            }
        }
        auto fill = [&](ev::Candidate& cd) {
            cd.lengthA = cd.lengthB = contig;
            for (int side = 0; side < 2; ++side) {
                const int e = side ? cd.b : cd.a, o = side ? cd.a : cd.b;
                for (const Read& r : reads[static_cast<std::size_t>(e)]) {
                    if (r.mateEnd == o) cd.pairs.push_back(side ? ev::Pair{r.y, r.x, 0.0} : ev::Pair{r.x, r.y, 0.0});
                    else (side ? cd.awayB : cd.awayA).push_back(r.x);
                }
            }
            // a read that stands at the other end as somebody's mate looks out of that end too
            for (std::size_t e2 = 0; e2 < reads.size(); ++e2)
                for (const Read& r : reads[e2]) {
                    if (static_cast<int>(e2) == cd.a || static_cast<int>(e2) == cd.b) continue;
                    if (r.mateEnd == cd.a) cd.awayA.push_back(r.y);
                    if (r.mateEnd == cd.b) cd.awayB.push_back(r.y);
                }
        };
        std::vector<ev::Candidate> cs; std::vector<char> truth;
        for (int k = 0; k < pairsOfEnds; ++k) {
            ev::Candidate cd; cd.a = 4 * k + 1; cd.b = 4 * k + 2;
            const int g = gapOf[static_cast<std::size_t>(k)];
            if (g < 0) { cd.gapKnown = true; cd.gap = g; cd.shared = -g; cd.differ = draws::binomial_distribution<int>(-g, 0.005)(rng); c.overlapLengths.push_back(-g); }
            fill(cd);
            if (g < 0 && !cd.pairs.empty()) { c.lettersCompared += -g; c.lettersDiffering += cd.differ; }
            if (g < 0 || !cd.pairs.empty()) { cs.push_back(cd); truth.push_back(1); }
        }
        for (const auto& r : relatives) {
            ev::Candidate cd; cd.a = r.first; cd.b = r.second; cd.gapKnown = true;
            cd.shared = 12 + static_cast<int>(u(rng) * 87); cd.gap = -cd.shared; cd.differ = draws::binomial_distribution<int>(cd.shared, 0.005)(rng);
            c.overlapLengths.push_back(cd.shared);
            fill(cd); cs.push_back(cd); truth.push_back(0);
        }
        std::set<std::pair<int, int>> have;
        for (const ev::Candidate& cd : cs) have.insert({cd.a, cd.b});
        for (std::size_t e = 0; e < reads.size(); ++e)
            for (const Read& r : reads[e])
                if (r.mateEnd >= 0 && have.insert({std::min(static_cast<int>(e), r.mateEnd), std::max(static_cast<int>(e), r.mateEnd)}).second) {
                    ev::Candidate cd; cd.a = std::min(static_cast<int>(e), r.mateEnd); cd.b = std::max(static_cast<int>(e), r.mateEnd); fill(cd); cs.push_back(cd); truth.push_back(0);
                }
        const ev::Sample sim = ev::learnSample(c);
        {   // the same on several threads, to the last bit; tandem arrays among the candidates
            std::vector<ev::Candidate> asked = cs;
            for (std::size_t i = 0; i < asked.size(); ++i) if (asked[i].gapKnown && i % 7 < 3) asked[i].array = static_cast<int>(i / 7);
            const auto answers = [&](int threads) {
                std::vector<ev::Candidate> v = asked;
                const ev::State t = ev::fit(sim, v, 12, threads);
                std::vector<double> out{t.eps, t.share, t.falseEnds, t.rho};
                for (const auto* x : {&t.T, &t.F, &t.psi}) out.insert(out.end(), x->begin(), x->end());
                for (const ev::Candidate& k : v) for (const double x : {k.logOdds, k.p, k.pPair, k.gapMean, k.gapSd, k.letters, k.strays, k.should}) out.push_back(x);
                return out;
            };
            const std::vector<double> alone = answers(1);
            for (const int threads : {2, 8}) {
                const std::vector<double> many = answers(threads);
                check(many.size() == alone.size() && std::memcmp(many.data(), alone.data(), alone.size() * sizeof(double)) == 0, "the answers do not depend on the number of threads");
            }
        }
        const ev::State fx = ev::fit(sim, cs);
        double made = 0, wrong = 0, trueAll = 0, expectWrong = 0, mid = 0, midWrong = 0, midExpect = 0;
        for (std::size_t i = 0; i < cs.size(); ++i) {
            trueAll += truth[i];
            const double p = cs[i].gapKnown ? cs[i].p : cs[i].pPair;
            if (ev::accept(p)) { made += 1; wrong += !truth[i]; expectWrong += 1 - p; }
            else if (p > 0.5) { mid += 1; midWrong += !truth[i]; midExpect += 1 - p; }
        }
        std::fprintf(stderr, "  simulated sample: %zu candidates, %.0f true; joined %.0f, wrong %.0f (the model expects %.1f); between 0.5 and the limit %.0f, wrong %.0f (expects %.1f); "
                     "strays %.3f (true %.3f), false pairs of ends %.0f, false overlaps with a pair %.2f, share %.2f\n",
                     cs.size(), trueAll, made, wrong, expectWrong, mid, midWrong, midExpect, fx.eps, strayRate, fx.falseEnds, fx.rho, fx.share);
        check(made > 0.4 * trueAll, "a good part of the true neighbours of the simulated sample is joined");
        check(midWrong <= midExpect + 3 * std::sqrt(midExpect) + 3, "below the limit the model is not surer than the truth either");
        check(wrong <= 0.01 * made + 3, "of the joins called sure at most one in a hundred is wrong");
        check(fx.eps > 0.01 && fx.eps < 0.12, "the strays at true joins are found");
        check(fx.rho > 0.05 && fx.rho < 0.5, "how often a false overlap carries a pair is found (simulated 0.2)");
        {   // KINDS: the neighbours of this sample sit between dead ends, the outer ends of the contigs are forks (they have no partner here)
            ev::Counts k = c;
            k.deadEnd.assign(k.ends, 0);
            for (std::size_t e = 0; e < k.ends; ++e) k.deadEnd[e] = e % 4 == 1 || e % 4 == 2 ? 1 : 0;
            const ev::Sample kinds = ev::learnSample(k);
            std::vector<ev::Candidate> v = cs;
            const ev::State f = ev::fit(kinds, v);
            double more = 0, bad = 0, apart = 0;
            for (std::size_t i = 0; i < v.size(); ++i) {
                apart += truth[i] && !v[i].gapKnown;
                if (ev::accept(v[i].gapKnown ? v[i].p : v[i].pPair)) { more += 1; bad += !truth[i]; }
            }
            std::fprintf(stderr, "  by kind of ends: joined %.0f, wrong %.0f; neighbours whose letters do not meet: %.0f between dead ends (true, with a pair: %.0f), %.2f and %.2f elsewhere\n", more, bad,
                         f.near[2], apart, f.near[1], f.near[0]);
            check(more >= made && bad <= 0.01 * more + 3, "neighbours counted where they are: no join fewer, and of the sure ones at most one in a hundred is wrong");
            check(f.near[2] > 0.5 * apart && f.near[2] < 1.1 * apart && f.near[0] < 1 && f.near[1] < 1, "the neighbours are found between the dead ends");
        }
        double tExact = 0, fExact = 0;
        for (int k = 0; k < static_cast<int>(sim.lengthEdges.size()) + 1; ++k) { tExact += fx.T[static_cast<std::size_t>(1 + 3 * k)]; fExact += fx.F[static_cast<std::size_t>(1 + 3 * k)]; }
        check(tExact / fExact > 0.4 && tExact / fExact < 2.5, "the share of true ones among the exact overlaps is learned (simulated 1.2 : 1)");
    }

    // ---- kinds of ends: neighbours and false pairs are counted by how many of the two ends are dead
    for (const double level : {0.5, 0.95, ev::sure()})
        for (const int n : {1, 2, 7, 63, 5000}) {
            const double m = ev::poissonLeast(n, level);
            double below = 0;
            for (int i = 0; i < n; ++i) below += std::exp(i * std::log(m) - m - std::lgamma(i + 1.0));
            check(std::fabs(below - level) < 1e-6, "the smallest mean that shows so many events, against its definition");
        }
    check(ev::poissonLeast(0, 0.9) == 0 && std::fabs(ev::poissonLeast(1, ev::sure()) - std::log(101.0 / 100)) < 1e-9
              && std::fabs(ev::poissonLeast(6.25, 0.9) - (0.75 * ev::poissonLeast(6, 0.9) + 0.25 * ev::poissonLeast(7, 0.9))) < 1e-9, "no event, one event, and a count between two whole numbers");
    {
        ev::Counts c = plainCounts(2000);
        for (int k = 0; k < 400; ++k) c.links.push_back({2 * k, 2 * k + 801, 370, 375, 1, 1});       // pairs that no molecule can make, all between ends 0 ... 1599
        const ev::Sample even = ev::learnSample(c);
        check(!even.byKind() && even.kindOf(0, 801) == 0 && even.falseOdds[0] == 1 && even.exactPrice() == ev::kPrice, "ends that are not told apart are one kind, and nothing is weighed otherwise");
        const auto told = [&](int dead) {                    // so many dead ends, the first ones or (below 0) the last ones; one end is not asked
            ev::Counts k = c;
            k.deadEnd.assign(2000, 0);
            for (int e = 0; e < std::abs(dead); ++e) k.deadEnd[static_cast<std::size_t>(dead > 0 ? e : 1999 - e)] = 1;
            k.price = 50;
            return ev::learnSample(k);
        };
        const ev::Sample half = told(1000), last = told(-400), few = told(2);
        check(half.pairsOfKind[2] == 5e5 && half.pairsOfKind[1] == 1e6 && half.pairsOfKind[0] == 5e5 && half.kindOf(0, 1) == 2 && half.kindOf(0, 1500) == 1 && half.kindOf(1200, 1500) == 0,
              "pairs of ends by the number of dead ones");
        check(half.exactPrice() == 50, "with kinds an exact overlap stands for itself from the stated price on");
        for (const ev::Sample* q : {&half, &last, &few}) {
            double seen = 0, foretold = 0;
            for (std::size_t k = 0; k < ev::kKinds; ++k) { seen += q->falseSeen[k]; foretold += q->falseForetold[k]; }
            check(seen == 400 && std::fabs(foretold - 400) < 1e-6, "the kinds share out what all ends show, and the forecast as well");
        }
        // ends 0 ... 999 hold a quarter of the reads' pairs; both ends of a false pair are among them 100 times (2k and 2k + 801 below 1000: k < 100)
        check(half.falseSeen[2] == 100 && std::fabs(half.falseForetold[2] - 100) < 1e-9 && std::fabs(half.falseOdds[2] - 1) < 1e-9, "as many as foretold: the forecast stands");
        check(half.falseSeen[0] == 0 && half.falseForetold[0] == 100 && half.falseOdds[0] == 1, "fewer than foretold: the forecast stands, too");
        check(half.falseSeen[1] == 300 && std::fabs(half.falseOdds[1] - 301.0 / 201) < 1e-9, "more than foretold count as seen");
        check(last.falseSeen[2] == 0 && last.falseForetold[2] == 16 && last.falseOdds[2] == 1, "none seen where 16 are foretold: no licence to take them for rarer");
        ev::Counts bare = c;                                                                         // half of the dead ends have no read that looks out of them
        bare.deadEnd.assign(2000, 0);
        for (std::size_t e = 1600; e < 2000; ++e) { bare.deadEnd[e] = 1; if (e % 2) bare.readsOfEnd[e] = 0; }
        const ev::Sample b0 = ev::learnSample(bare);
        const double dead = 200 * c.readsOfEnd[0] + 200, sum = 1800 * c.readsOfEnd[0];
        check(std::fabs(b0.falseForetold[2] - 400 * dead * dead / (sum * sum)) < 1e-9, "an end without a read counts as one read in the forecast, as it does in the odds");
        check(few.falseSeen[2] == 0 && few.falseForetold[2] < 0.001 && few.falseOdds[2] == 1, "two dead ends say nothing about false pairs: the rate of all ends stands");
        // neighbours: the same pair of ends, judged with the kinds told apart. Between two dead ends, where most neighbours of this sample are, it is
        // surer than with neighbours spread evenly; where only two ends are dead, the rate of all ends stands for them
        const auto judged = [&](const ev::Sample& q, int neighbours) {
            std::vector<ev::Candidate> v;
            for (int k = 0; k < neighbours; ++k) { v.push_back(linked(2 * k, 2 * k + 1, 1)); v.back().awayA = v.back().awayB = {}; }
            const ev::State f = ev::fit(q, v);
            return std::make_pair(v[0].pPair, f);
        };
        ev::Sample plain = even;
        plain.price = 50;
        ev::Counts many = c;
        many.ends = 20000;
        many.readsOfEnd.assign(20000, 4.0);
        const ev::Sample manyEven = ev::learnSample(many);
        many.deadEnd.assign(20000, 0);
        for (std::size_t e = 0; e < 400; ++e) many.deadEnd[e] = 1;
        const ev::Sample manyTold = ev::learnSample(many);
        const auto a = judged(manyEven, 100), b = judged(manyTold, 100);
        std::fprintf(stderr, "  100 neighbours, 400 of 20,000 ends are dead: p %.6f evenly, %.6f by kind; counted %.1f, %.2f, %.2f\n", a.first, b.first, b.second.near[2], b.second.near[1], b.second.near[0]);
        check(b.first > a.first && b.second.near[2] > 70 && b.second.near[2] < 100 && b.second.near[0] < 0.51 && b.second.near[1] < 0.51, "a hundred neighbours between 400 dead ends of 20,000: each is surer than with neighbours spread evenly");
        const auto x = judged(plain, 1), y = judged(few, 1);
        const double before = std::log(x.first / (1 - x.first)), now = std::log(y.first / (1 - y.first));
        std::fprintf(stderr, "  one pair, and its ends are the only dead ones: log odds %.2f evenly, %.2f by kind\n", before, now);
        check(std::fabs(now - before) < 0.01, "the only pair of dead ends in the sample does not speak for itself");
    }

    // ---- stretch: a molecule proves the partner only as far as its letters reach
    {
        ev::Counts c = plainCounts(2000);
        c.misread = 4;
        c.hangClean.assign(151, 0.0); c.hangCut.assign(151, 0.0); c.lengths.assign(151, 0.0);
        c.lengths[150] = 1000;
        for (int u = 60; u <= 149; ++u) c.hangClean[static_cast<std::size_t>(u)] = 20;   // the contigs' own reads and the strangers that look like them
        c.hangCut[100] = 30;                                                             // reads from a second place that shares 100 letters
        const ev::Sample t = ev::learnSample(c);
        // a read of 150 letters shows a stretch of r letters with 150 - r - 2 * 5 + 1 starts: one start at r = 140, none beyond
        check(t.strangerShown == 140 && t.strangerSeen == 30, "the longest stretch a read can show; the reads that showed one");
        // 30 reads over the room of the stretches from 100 to 140 (1 + ... + 41 = 861 starts): so many strangers per letter of stretch, and every
        // stretch of u letters or more sends one to the reads that hold u letters
        const double rate = 30.0 / 861.0, at100 = 41 * rate, at130 = 11 * rate;
        check(std::fabs(ev::strangerOdds(t, 100) - at100 / (20 - at100)) < 1e-9 && std::fabs(ev::strangerOdds(t, 130) - at130 / (20 - at130)) < 1e-9,
              "the odds of a stranger among the reads that hold so many letters, from the reads that are cut inside as well");
        check(std::fabs(ev::strangerOdds(t, 70) - ev::strangerOdds(t, 100)) < 1e-9 && ev::strangerOdds(t, 141) == 0 && ev::strangerOdds(t, 150) == 0,
              "no stretch shorter than the shortest seen is counted, and none that no read can show");
        const ev::State st2 = plainState(t);
        ev::Candidate plain = linked(0, 3, 1), held = plain, whole = plain, other = plain;
        held.pairs[0].holdX = 100; held.pairs[0].hangX = 50; held.pairs[0].holdY = 190;
        whole.pairs[0].holdX = 150; whole.pairs[0].holdY = 190;
        other.pairs[0].holdX = 100; other.pairs[0].hangX = 50; other.pairs[0].holdY = 60; other.pairs[0].hangY = 90;
        const double free = ev::pairLogOdds(t, st2, plain, 0, false), capped = ev::pairLogOdds(t, st2, held, 0, false);
        check(std::fabs(ev::pairLogOdds(t, st2, whole, 0, false) - free) < 1e-12, "a molecule whose reads lie whole on their contigs is not limited by a stretch that reads can show");
        check(capped < free && capped <= -std::log(ev::strangerOdds(t, 100)) + 1e-9 && capped > -std::log(ev::strangerOdds(t, 100)) - 1,
              "a molecule that holds 100 letters is worth no more than the odds that 100 letters are not shared");
        ev::Candidate two = held; two.pairs.push_back(held.pairs[0]);
        check(ev::pairLogOdds(t, st2, two, 0, false) <= -std::log(ev::strangerOdds(t, 100)) + 1e-9, "two molecules within one stretch are one witness");
        // the other read reaches 90 letters over its end: at distance 0 they lie on this contig, the molecule holds 100 here and 60 + ... there
        check(ev::pairLogOdds(t, st2, other, 0, false) <= -std::log(ev::strangerOdds(t, 60)) + 1e-9 && ev::pairLogOdds(t, st2, other, 0, false) < capped + 1e-9,
              "the weaker side of the molecule counts");
        ev::Candidate far = other; far.pairs[0].holdY = 190; far.pairs[0].hangY = 0; far.pairs[0].hangX = 0; far.pairs[0].holdX = 100;
        check(std::fabs(ev::pairLogOdds(t, st2, far, 0, false) - capped) < 1e-9, "what a read shows beyond its end is no letter on its own contig");
    }

    if (failures) { std::fprintf(stderr, "test_evidence: %d FAILED\n", failures); return 1; }
    std::printf("test_evidence: all passed\n");
    return 0;
}
