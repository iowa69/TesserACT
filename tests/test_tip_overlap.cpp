// OV (TESSERACT_TIP_OVERLAP): overlapping dead ends that disagree, src/tip_overlap.{h,cpp}.
//
// 1. decide(): a tip's base carried into the other tip's flank (join), a diverged two-copy
//    repeat whose versions keep their own flanks (refuse, at every number of fragments and at
//    unequal abundance), two versions that share both flanks, tip errors seen by different
//    fragments, read errors, the reads that built the wrong tip, the bases chosen by all the
//    reads placed on a position (thin majority, tie, third base, fragments against the reads),
//    thin evidence, no calibration, two abundances, a second version in the flanks, alpha.
// 2. abundanceTail() and allowedDiff().
// 3. findCandidates(): the graph conditions, one refusal each, in all four orientations.
// 4. run() on hand-built graphs with simulated fragments:
//      a true junction whose two tips each carry one error                    -> joined, the truth
//      the same in audit mode                                                 -> graph untouched
//      the same at 0.3, 1, 10 and 100 times the depth of the rest             -> open at 0.3, joined above
//      the same read with overlapping mates and with mates far apart          -> joined
//      a diverged repeat with two copies, tips inside it (both versions span) -> refused at all four depths
//      a diverged repeat whose copies have their own flanks (nobody spans)    -> refused
//      two ends of different abundance, thin calibration, flag-off mode       -> nothing joined
//    with the bridge unitig (overlap shorter than k - 1) and the direct link (longer).
#include "steady_draws.h"
#include "tip_overlap.h"

#include <cmath>
#include <random>

#include "graph.h"
#include "seqio.h"
#include "test_env.h"
#include "test_v3_resolve_util.h"

using namespace v3r;
using ts::tipov::Candidate;
using ts::tipov::Evidence;
using ts::tipov::Stats;
using ts::tipov::Verdict;
using ts::tipov::Vote;

namespace {

char other(char c) { return c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A'; }

// ---- 1. decide() -------------------------------------------------------------------------------

// `n` fragments showing `pattern` (one character per position: 'A' / 'B' = the base of that tip,
// 'o' = another base, '.' = no vote) that reach tip A's flank ('L'), tip B's ('R') or both ('S').
void add(Evidence& e, char flank, const std::string& pattern, int n) {
    Vote v;
    v.link = flank == 'L' ? 1 : flank == 'R' ? 2 : 3;
    for (size_t i = 0; i < pattern.size(); ++i)
        v.at[i] = pattern[i] == 'A' ? 0 : pattern[i] == 'B' ? 1 : pattern[i] == 'o' ? 2 : -1;
    for (int i = 0; i < n; ++i) e.votes.push_back(v);
}
// A calibrated library (error 0.3% per base, 128 control windows) and two ends of one abundance.
Evidence lib(int sites, double shape = 20.0) {
    Evidence e;
    e.sites = sites;
    e.covA = e.covB = 30;
    e.errorRate = 0.003;
    e.shape = shape;
    e.controls = 128;
    // Ten fragments reach both flanks and two should and do not, as at the control windows.
    e.spanning = 10;
    e.oneSided = 2;
    e.spanShare = 0.8;
    e.spanConc = 30;
    e.chimera = 0.001;
    return e;
}
void pile(Evidence& e, int site, uint32_t a, uint32_t b, uint32_t other = 0) {
    e.pile[site][0] = a; e.pile[site][1] = b; e.pile[site][2] = other;
}
// The decision; where a test set no pileup, the reads placed on a position are the fragments' own.
Verdict dec(Evidence e, double alpha = ts::tipov::kAlpha) {
    bool any = false;
    for (int i = 0; i < e.sites; ++i) for (int x = 0; x < 3; ++x) any = any || e.pile[i][x] > 0;
    if (!any)
        for (const Vote& f : e.votes)
            for (int i = 0; i < e.sites; ++i) if (f.at[i] >= 0) ++e.pile[i][f.at[i]];
    return ts::tipov::decide(e, alpha);
}
std::string show(const Verdict& v) {
    char buf[200];
    std::snprintf(buf, sizeof buf, " [join=%d best=%d pBase=%.4f pTwoCopies=%.6f abundanceP=%.4f voters=%d %s]", v.join ? 1 : 0, v.best,
                  v.pBase, v.pH0, v.abundanceP, v.voters, v.reason);
    return buf;
}
bool open(const Verdict& v, const char* reason) { return !v.join && std::string(v.reason) == reason; }

void decisionTests() {
    std::printf("decide()\n");
    {
        // One differing base, tip B wrong at its start: fragments that reach tip B's flank carry
        // tip A's base. Seven exclude two copies, six do not.
        Evidence e = lib(1);
        add(e, 'R', "A", 7);
        const Verdict v = dec(e);
        expect(v.join && v.best == 0 && v.pH0 <= ts::tipov::kAlpha, "seven fragments with tip A's base and tip B's flank: joined with tip A's base" + show(v));
        Evidence six = lib(1);
        add(six, 'R', "A", 6);
        expect(open(dec(six), "two_copies_not_excluded"), "six such fragments: open" + show(dec(six)));
        // Beside ten fragments that show the same base with its own flank, six are enough and five are not.
        Evidence beside = lib(1);
        add(beside, 'L', "A", 10);
        add(beside, 'R', "A", 5);
        expect(open(dec(beside), "two_copies_not_excluded"), "five, beside ten of tip A's own flank: open" + show(dec(beside)));
        add(beside, 'R', "A", 1);
        expect(dec(beside).join && dec(beside).best == 0, "six, beside ten of tip A's own flank: joined" + show(dec(beside)));
        // The mirror: tip A wrong at its end.
        Evidence b = lib(1);
        add(b, 'L', "B", 7);
        expect(dec(b).join && dec(b).best == 1, "seven fragments with tip B's base and tip A's flank: joined with tip B's base");
        // A fragment that reaches both flanks counts in the row where it contradicts two copies.
        Evidence sp = lib(1);
        add(sp, 'S', "A", 7);
        expect(dec(sp).join && dec(sp).best == 0, "seven fragments across both flanks with tip A's base: joined with tip A's base" + show(dec(sp)));
        // A tip's base with that tip's own flank is what both hypotheses predict.
        Evidence own = lib(1);
        add(own, 'L', "A", 50);
        expect(open(dec(own), "two_copies_not_excluded") && dec(own).pH0 > 0.3,
               "fifty fragments with tip A's base and tip A's flank say nothing" + show(dec(own)));
        own.votes.clear();
        add(own, 'R', "B", 50);
        expect(!dec(own).join, "fifty fragments with tip B's base and tip B's flank say nothing");
    }
    {
        // A diverged repeat with two copies, each with its own flank: tip A's base comes with tip
        // A's flank, tip B's with tip B's. Refused at every number of fragments: 0.3, 1, 10 and
        // 100 times a depth that gives 20.
        for (int n : {6, 20, 200, 2000}) {
            Evidence e = lib(2);
            add(e, 'L', "AA", n / 2);
            add(e, 'R', "BB", n / 2);
            const Verdict v = dec(e);
            expect(open(v, "two_copies_not_excluded") && v.pH0 >= 0.9,
                   "two versions, each with its own flank, " + std::to_string(n) + " fragments: refused" + show(v));
        }
        Evidence one = lib(1);
        add(one, 'L', "A", 1000);
        add(one, 'R', "B", 1000);
        expect(open(dec(one), "two_copies_not_excluded"), "one differing base, 1000 fragments each way: refused" + show(dec(one)));
        // Copies of unequal abundance: 100 : 1 and 9 : 1.
        for (int minor : {20, 200}) {
            Evidence u = lib(2);
            add(u, 'L', "AA", 2000 - minor);
            add(u, 'R', "BB", minor);
            expect(open(dec(u), "two_copies_not_excluded") && dec(u).pH0 > 0.99,
                   "the second version in " + std::to_string(minor) + " of 2000 fragments, with its own flank: refused" + show(dec(u)));
        }
        // A thin second version that the reads of tip B's flank still carry: 9 of 30 show tip A's
        // base there (a systematic error of the copy), 21 tip B's.
        Evidence sys = lib(1);
        add(sys, 'L', "A", 30);
        add(sys, 'R', "A", 9);
        add(sys, 'R', "B", 21);
        expect(open(dec(sys), "two_copies_not_excluded") && dec(sys).pH0 > 0.99, "tip B's flank shows tip B's base 21 to 9: two copies" + show(dec(sys)));
        // Two versions that share both flanks (a repeat longer than the layout), in equal
        // numbers: the base does not depend on the flank, but no base is the reads' choice.
        Evidence shared = lib(1);
        add(shared, 'L', "A", 40); add(shared, 'L', "B", 40);
        add(shared, 'R', "A", 40); add(shared, 'R', "B", 40);
        expect(!dec(shared).join, "two versions that share both flanks, in equal numbers: open" + show(dec(shared)));
        Evidence deep = lib(1);
        add(deep, 'L', "A", 51000); add(deep, 'L', "B", 49000);
        add(deep, 'R', "A", 51000); add(deep, 'R', "B", 49000);
        expect(!dec(deep).join && (open(dec(deep), "two_versions_in_reads") || open(dec(deep), "two_copies_not_excluded")),
               "... 100000 fragments each side, 51 to 49: the base does not depend on the flank, but two versions in like numbers are two versions" + show(dec(deep)));
    }
    {
        // What a pair of tip errors looks like: each tip is wrong at its own end. Fragments that
        // reach tip B's flank carry tip A's base at tip B's error, and the other way round.
        Evidence e = lib(2);
        add(e, 'R', "A.", 8);
        add(e, 'L', ".B", 8);
        const Verdict v = dec(e);
        expect(v.join && v.best == 2, "tip errors seen by different fragments (8 + 8): joined, each base from the other tip" + show(v));
        Evidence thin = lib(2);
        add(thin, 'R', "A.", 4);
        add(thin, 'L', ".B", 4);
        expect(open(dec(thin), "two_copies_not_excluded"), "4 + 4 fragments: open" + show(dec(thin)));
        // One position is enough to exclude two copies; the other base is the reads' choice.
        Evidence onePos = lib(2);
        add(onePos, 'R', "A.", 8);
        pile(onePos, 0, 20, 3);
        pile(onePos, 1, 3, 20);
        expect(dec(onePos).join && dec(onePos).best == 2, "two copies excluded at one position, the other base from the pileup" + show(dec(onePos)));
        Evidence across = lib(2);
        add(across, 'S', "AB", 8);
        expect(dec(across).join && dec(across).best == 2, "eight fragments across both flanks showing both true bases: joined" + show(dec(across)));
        Evidence oneSide = lib(2);
        add(oneSide, 'R', "A.", 30);
        expect(open(dec(oneSide), "base_not_decided"), "a differing base no read shows: open" + show(dec(oneSide)));
    }
    {
        // 100 times the depth: errors at the library's rate do not stop a join.
        Evidence e = lib(2);
        add(e, 'R', "A.", 995); add(e, 'R', "B.", 3); add(e, 'R', "o.", 2);
        add(e, 'L', ".B", 996); add(e, 'L', ".A", 4);
        const Verdict v = dec(e);
        expect(v.join && v.best == 2 && v.pBase > 0.999, "2000 fragments with errors at the library's rate: joined" + show(v));
    }
    {
        // The reads that built the wrong tip: tip B's base with tip B's flank, beside more
        // fragments that carry tip A's base into tip B's flank.
        Evidence e = lib(1);
        add(e, 'L', "A", 10);
        add(e, 'R', "A", 8);
        add(e, 'R', "B", 2);
        expect(open(dec(e), "two_copies_not_excluded"), "8 against 2 among the fragments that reach tip B's flank: open" + show(dec(e)));
        add(e, 'R', "A", 4);
        expect(dec(e).join && dec(e).best == 0, "12 against 2: joined with tip A's base" + show(dec(e)));
    }
    {
        // The bases are the choice of all the fragments placed on a position, and must be sure.
        Evidence e = lib(1);
        add(e, 'L', "B", 8);
        pile(e, 0, 3, 13);
        const Verdict sure = dec(e);
        expect(sure.join && sure.best == 1 && sure.pBase >= 1.0 - ts::tipov::kAlpha,
               "two copies excluded, the base by 13 fragments to 3: joined with tip B's base" + show(sure));
        pile(e, 0, 3, 5);
        const Verdict thin = dec(e);
        expect(!thin.join && thin.best == 1 && thin.pBase > 0.5 && thin.pBase < 0.99,
               "the base by 5 to 3: open, a thin majority is not written into a contig" + show(thin));
        pile(e, 0, 2, 9);
        expect(open(dec(e), "base_not_decided"), "the base by 9 to 2: open" + show(dec(e)));
        pile(e, 0, 5, 5);
        expect(!dec(e).join && dec(e).best == -1, "a tie among the reads: open" + show(dec(e)));
        pile(e, 0, 3, 2, 6);
        expect(open(dec(e), "base_not_decided"), "a third base as common as the tips' bases: open" + show(dec(e)));
        pile(e, 0, 480, 520);
        expect(open(dec(e), "two_versions_in_reads"), "two versions in like numbers, 520 to 480: open" + show(dec(e)));
        pile(e, 0, 49000, 51000);
        expect(open(dec(e), "two_versions_in_reads"), "51000 to 49000: open at any depth" + show(dec(e)));
        pile(e, 0, 350, 650);
        expect(open(dec(e), "two_versions_in_reads"), "650 to 350 is still a split two copies of one abundance show: open" + show(dec(e)));
        pile(e, 0, 100, 900);
        expect(dec(e).join && dec(e).best == 1, "900 to 100 is not: joined with the commoner base" + show(dec(e)));
        pile(e, 0, 19, 2);
        expect(open(dec(e), "fragments_against_reads"), "the fragments that exclude two copies show the base the reads did not choose: open" + show(dec(e)));
        pile(e, 0, 0, 0);
        expect(dec(e).join && dec(e).best == 1, "(the same fragments with their own pileup: joined)");
    }
    {
        Evidence e = lib(1);
        add(e, 'R', "A", 50);
        expect(dec(e).join, "50 fragments: joined");
        Evidence none = e;
        none.controls = 63;
        expect(open(dec(none), "no_calibration"), "63 control windows: no_calibration, nothing joined");
        Evidence noError = e;
        noError.errorRate = 0;
        expect(open(dec(noError), "no_calibration"), "no measured error rate: no_calibration");
        Evidence uneven = e;
        uneven.covA = 3000;
        uneven.covB = 30;
        expect(open(dec(uneven), "abundance_differs"), "ends at 100 : 1 depth: abundance_differs" + show(dec(uneven)));
        uneven.covA = 39;
        expect(dec(uneven).join, "ends at 1.3 : 1 depth: one abundance, joined");
        Evidence flank = e;
        flank.flankP = 0.004;
        expect(open(dec(flank), "second_version_in_flank"), "more variant columns in the flanks than 99% of the control windows: refused");
        flank.flankP = 0.02;
        expect(dec(flank).join, "as many as 2% of the control windows show: not a reason to refuse");
        Evidence nobody = lib(1);
        expect(open(dec(nobody), "no_linked_fragment"), "no fragment: no_linked_fragment");
        Evidence o = lib(1);
        add(o, 'R', "o", 30);
        expect(!dec(o).join, "fragments show a base neither tip has: not joined" + show(dec(o)));
        Evidence zero = lib(0);
        expect(open(dec(zero), "no_differing_base"), "no differing base: not this rule's case");
        // alpha.
        Evidence five = lib(1);
        add(five, 'L', "A", 10);
        add(five, 'R', "A", 5);
        expect(!dec(five).join && dec(five, 0.05).join, "five fragments beside ten: open at alpha 1/101, joined at alpha 0.05" + show(dec(five)));
    }
    {
        // Two copies that show the SAME base (an exact repeat with a read error in one tip): the votes
        // agree on one base beside both flanks, and only a fragment that reaches both can tell.
        Evidence e = lib(1);
        add(e, 'L', "B", 6);
        add(e, 'R', "B", 10);
        pile(e, 0, 0, 16);
        expect(dec(e).join, "6 + 10 fragments with tip B's base, ten across both flanks: joined" + show(dec(e)));
        e.spanning = 0;
        e.oneSided = 12;
        expect(open(dec(e), "flanks_not_linked") && dec(e).pApart > 0.99, "MUST REFUSE when no fragment reaches both flanks" + show(dec(e)));
        e.oneSided = 0;
        expect(open(dec(e), "flanks_not_linked"), "MUST REFUSE none across, also when none was expected" + show(dec(e)));
        e.spanning = 1;
        expect(open(dec(e), "flanks_not_linked"), "MUST REFUSE a single fragment across" + show(dec(e)));
        e.spanning = 2;
        e.oneSided = 40;
        expect(!dec(e).join, "MUST REFUSE two across where forty should be and are not (chimeras inside the shared sequence)" + show(dec(e)));
        e.oneSided = 1;
        expect(dec(e).join, "two across and one not: joined" + show(dec(e)));
        e.chimera = 0.2;
        expect(open(dec(e), "flanks_not_linked"), "MUST REFUSE the same in a library where one pair in five joins two places" + show(dec(e)));
        e = lib(1);
        add(e, 'R', "A", 12);
        e.spanShare = 0;
        expect(open(dec(e), "flanks_not_linked"), "MUST REFUSE without control windows that a fragment crosses");
        // 2 : 1 depth, long and short flanks, with the library's spread between windows known.
        e = lib(1);
        add(e, 'R', "A", 12);
        e.covA = 40; e.covB = 80;
        expect(dec(e).join, "2 : 1 depth without a calibrated spread: the shape test alone lets it pass");
        e.depthSd = 0.12; e.depthBases = 2200;
        e.lenA = e.lenB = 50000;
        e.fragsA = 15000; e.fragsB = 30000;
        expect(open(dec(e), "abundance_differs"), "MUST REFUSE 2 : 1 depth of two long unitigs" + show(dec(e)));
        e.covB = 48;
        expect(dec(e).join, "1.2 : 1 is one abundance" + show(dec(e)));
        e.covB = 80; e.lenA = 220; e.fragsA = 12;
        expect(dec(e).join, "2 : 1 where one unitig is 220 bases long is not measured well enough to refuse" + show(dec(e)));
    }
    {
        // The same evidence decides the same whatever the depth of the two ends, as long as it is common.
        for (double cov : {0.3, 1.0, 10.0, 100.0}) {
            Evidence e = lib(1);
            e.covA = 30 * cov;
            e.covB = 33 * cov;
            add(e, 'R', "A", 12);
            Evidence r = lib(2);
            r.covA = 30 * cov;
            r.covB = 33 * cov;
            add(r, 'L', "AA", 10);
            add(r, 'R', "BB", 10);
            char tag[32];
            std::snprintf(tag, sizeof tag, "ends at %.1fx", cov);
            expect(dec(e).join && !dec(r).join, std::string(tag) + ": 12 fragments join, two versions with their own flanks refuse");
        }
    }
}

void smallTests() {
    std::printf("abundanceTail(), allowedDiff()\n");
    using ts::tipov::abundanceTail;
    using ts::tipov::allowedDiff;
    expect(allowedDiff(59) == 0 && allowedDiff(60) == 2 && allowedDiff(79) == 2 && allowedDiff(80) == 3 && allowedDiff(190) == 3,
           "differing bases allowed: none below 60, 2 from 60, 3 from 80");
    expect(std::fabs(abundanceTail(30, 30, 20) - 1.0) < 1e-9, "equal depths: tail 1");
    expect(std::fabs(abundanceTail(10, 30, 2) - 2.0 * (3 * 0.0625 - 2 * 0.015625)) < 1e-9, "Beta(2, 2) at 1/4: the closed form");
    expect(std::fabs(abundanceTail(1, 99, 0.5) - 2.0 * (2.0 / std::acos(-1.0)) * std::asin(std::sqrt(0.01))) < 1e-9,
           "Beta(1/2, 1/2) at 1/100: the arcsine law");
    expect(abundanceTail(30, 60, 20) > ts::tipov::kFitP && abundanceTail(30, 100, 20) < ts::tipov::kFitP,
           "shape 20: 2 : 1 is one abundance, 3.3 : 1 is not");
    expect(abundanceTail(30, 100, 3) > ts::tipov::kFitP, "shape 3 (a library with uneven coverage): 3.3 : 1 is still one abundance");
    expect(abundanceTail(0.3, 0.33, 20) == abundanceTail(300, 330, 20), "only the ratio counts: 0.3x and 300x alike");
    expect(abundanceTail(0, 30, 20) == 0.0, "an end without depth: refused");
}

// ---- 3. findCandidates() -----------------------------------------------------------------------

constexpr int K = 61;

struct G {
    ts::UnitigGraph g;
    explicit G(int k = K) { g.setK(k); }
    uint32_t node(const std::string& seq, double cov = 30.0) {
        ts::Unitig u;
        u.seq = seq;
        u.coverage = cov;
        g.nodes.push_back(u);
        return static_cast<uint32_t>(g.nodes.size() - 1);
    }
    bool hasLive(const std::string& s) const {
        for (const ts::Unitig& u : g.nodes) if (!u.deleted && (u.seq == s || u.seq == rc(s))) return true;
        return false;
    }
};
bool sameGraph(const ts::UnitigGraph& a, const ts::UnitigGraph& b) {
    if (a.k() != b.k() || a.nodes.size() != b.nodes.size()) return false;
    for (size_t i = 0; i < a.nodes.size(); ++i) {
        const ts::Unitig& x = a.nodes[i];
        const ts::Unitig& y = b.nodes[i];
        if (x.seq != y.seq || x.coverage != y.coverage || x.deleted != y.deleted) return false;
        for (int e = 0; e < 2; ++e) if (!(x.ends[e] == y.ends[e])) return false;
    }
    return true;
}

// A locus P cut into two unitigs that overlap by `L` bases from position `cut`, tip A wrong
// `fromEndA` bases before its end and tip B wrong `fromStartB` bases after its start (-1 = not).
struct Tips { std::string a, b; };
Tips cutTips(const std::string& P, size_t cut, size_t L, int fromEndA, int fromStartB) {
    Tips t;
    t.a = P.substr(0, cut + L);
    t.b = P.substr(cut);
    if (fromEndA >= 0) { char& c = t.a[t.a.size() - 1 - static_cast<size_t>(fromEndA)]; c = other(c); }
    if (fromStartB >= 0) { char& c = t.b[static_cast<size_t>(fromStartB)]; c = other(c); }
    return t;
}
const Candidate* only(const std::vector<Candidate>& c) { return c.size() == 1 ? &c[0] : nullptr; }
bool refused(const std::vector<Candidate>& c, const char* why) {
    if (c.empty()) return false;
    for (const Candidate& x : c) if (std::string(x.refused) != why) return false;
    return true;
}

void candidateTests() {
    std::printf("findCandidates()\n");
    using ts::tipov::findCandidates;
    const std::string P = dna(3000, 11);
    {
        // All four orientations of the two unitigs give the same pair, overlap and positions.
        const Tips t = cutTips(P, 1500, 80, 9, 6);
        for (int flip = 0; flip < 4; ++flip) {
            G f;
            const uint32_t a = f.node((flip & 1) ? rc(t.a) : t.a), b = f.node((flip & 2) ? rc(t.b) : t.b);
            const auto c = findCandidates(f.g);
            const Candidate* x = only(c);
            const bool ok = x && !x->refused[0] && x->overlap == 80 && x->sites.size() == 2 &&
                            ((x->ua == a && x->ub == b && x->ea == ((flip & 1) ? 0 : 1) && x->eb == ((flip & 2) ? 1 : 0) &&
                              x->sites[0] == 6 && x->sites[1] == 70));
            expect(ok, "orientation " + std::to_string(flip) + ": one eligible pair, overlap 80, positions 6 and 70");
        }
    }
    {
        G f;
        const Tips t = cutTips(P, 1500, 80, -1, -1);
        f.node(t.a); f.node(t.b);
        expect(refused(findCandidates(f.g), "exact_overlap"), "tips that agree: exact_overlap, another closer's case");
    }
    {
        G f;
        Tips t = cutTips(P, 1500, 80, 9, 6);
        for (size_t x : {20u, 40u}) t.b[x] = other(t.b[x]);
        f.node(t.a); f.node(t.b);
        expect(findCandidates(f.g).empty(), "four differing bases in 80: not a candidate");
        G s;
        const Tips u = cutTips(P, 1500, 59, 9, -1);
        s.node(u.a); s.node(u.b);
        expect(findCandidates(s.g).empty(), "an overlap of 59: not a candidate (below the dropout bridge's window)");
        G m;
        const Tips w = cutTips(P, 1500, 70, 9, 6);
        m.node(w.a); m.node(w.b);
        const auto c = findCandidates(m.g);
        expect(only(c) && !c[0].refused[0] && c[0].overlap == 70, "an overlap of 70 with two differing bases: eligible");
        G x;
        Tips y = cutTips(P, 1500, 70, 9, 6);
        y.b[30] = other(y.b[30]);
        x.node(y.a); x.node(y.b);
        expect(findCandidates(x.g).empty(), "an overlap of 70 with three: not a candidate");
    }
    {
        // A second end that fits as well: neither is the only candidate.
        G f;
        const Tips t = cutTips(P, 1500, 80, 9, 6);
        f.node(t.a); f.node(t.b);
        f.node(t.b.substr(0, 400) + dna(600, 12));
        expect(refused(findCandidates(f.g), "not_only_candidate") && findCandidates(f.g).size() == 2,
               "two ends with the same first 400 bases: not_only_candidate, both pairs");
        // ... also when the second fits exactly.
        G e;
        e.node(t.a); e.node(t.b);
        e.node(t.a.substr(t.a.size() - 80) + dna(600, 13));
        bool inexactRefused = false;
        for (const Candidate& c : findCandidates(e.g))
            if (!c.sites.empty()) inexactRefused = std::string(c.refused) == "not_only_candidate";
        expect(inexactRefused, "an exactly overlapping third end: the inexact pair is not the only candidate");
    }
    {
        // The overlap elsewhere in the graph, inside a unitig, exactly or nearly.
        const Tips t = cutTips(P, 1500, 80, 9, 6);
        for (int diffs = 0; diffs < 3; ++diffs) {
            G f;
            f.node(t.a); f.node(t.b);
            std::string copy = P.substr(1500, 80);
            for (int d = 0; d < diffs; ++d) copy[static_cast<size_t>(25 + 20 * d)] = other(copy[static_cast<size_t>(25 + 20 * d)]);
            f.node(dna(700, 14) + (diffs == 2 ? rc(copy) : copy) + dna(700, 15));
            expect(refused(findCandidates(f.g), "copy_elsewhere"),
                   "the overlap inside a third unitig with " + std::to_string(diffs) + " substitutions: copy_elsewhere");
        }
        G far;
        far.node(t.a); far.node(t.b);
        std::string copy = P.substr(1500, 80);
        for (size_t x : {10u, 20u, 30u, 40u, 50u, 60u}) copy[x] = other(copy[x]);
        far.node(dna(700, 14) + copy + dna(700, 15));
        expect(only(findCandidates(far.g)) && !findCandidates(far.g)[0].refused[0],
               "a copy with six substitutions in 80 is another sequence: eligible");
    }
    {
        // One unitig whose two ends overlap (a circle cut at a tip error): left open.
        G f;
        const std::string ring = dna(2000, 16);
        std::string u = ring + ring.substr(0, 80);
        u[u.size() - 10] = other(u[u.size() - 10]);
        f.node(u);
        expect(refused(findCandidates(f.g), "same_unitig"), "the two ends of one unitig: same_unitig");
    }
    {
        // A tandem motif offers the overlap at several offsets; a homopolymer run is low-complexity.
        G f;
        std::string motif;
        while (motif.size() < 200) motif += "ACGGTCATGCA";
        std::string a = dna(900, 17) + motif.substr(0, 160), b = motif.substr(0, 160) + dna(900, 18);
        a[a.size() - 9] = other(a[a.size() - 9]);
        f.node(a); f.node(b);
        const auto c = findCandidates(f.g);
        expect(!c.empty() && refused(c, "offset_ambiguous"), "tips inside a tandem motif: offset_ambiguous");
        G h;
        std::string run(90, 'A');
        std::string ha = dna(900, 19) + "C" + run, hb = run + "G" + dna(900, 20);
        ha[ha.size() - 40] = 'T';
        h.node(ha); h.node(hb);
        bool anyEligible = false;
        for (const Candidate& x : findCandidates(h.g)) anyEligible = anyEligible || !x.refused[0];
        expect(!anyEligible, "tips inside a homopolymer run: never eligible");
    }
    {
        // Linked ends and short unitigs are not dead ends of this rule.
        G f;
        const Tips t = cutTips(P, 1500, 80, 9, 6);
        const uint32_t a = f.node(t.a), b = f.node(t.b), c = f.node(t.a.substr(t.a.size() - 60) + dna(500, 21));
        f.g.nodes[a].ends[1].push_back({c, 0});
        f.g.nodes[c].ends[0].push_back({a, 1});
        (void)b;
        expect(findCandidates(f.g).empty(), "an end that has a link is not a dead end");
        G s;
        const std::string shortP = dna(400, 22);
        const Tips u = cutTips(shortP, 30, 80, 9, 6);   // tip A is 110 bases
        s.node(u.a); s.node(u.b);
        expect(findCandidates(s.g).empty(), "a unitig shorter than 2k is not searched");
    }
}

// ---- 4. run() ----------------------------------------------------------------------------------

// Fragments drawn uniformly over `genome` to `depth`-fold read coverage: lengths uniform in
// [fragLo, fragHi], either strand, substitutions at `error` per base.
void sample(std::vector<Pair>& pairs, const std::string& genome, double depth, size_t readLen, size_t fragLo, size_t fragHi,
            unsigned seed, double error = 0.002) {
    std::mt19937 rng(seed);
    const size_t n = static_cast<size_t>(depth * static_cast<double>(genome.size()) / (2.0 * static_cast<double>(readLen)));
    auto noisy = [&](std::string s) {
        for (char& c : s)
            if (draws::uniform_real_distribution<double>(0, 1)(rng) < error) c = other(c);
        return s;
    };
    for (size_t i = 0; i < n; ++i) {
        const size_t len = std::min(genome.size(), fragLo + rng() % (fragHi - fragLo + 1));
        const size_t at = rng() % (genome.size() - len + 1);
        const std::string frag = genome.substr(at, len);
        const size_t r = std::min(readLen, len);
        std::string first = frag.substr(0, r), second = rc(frag).substr(0, r);
        if (rng() & 1) std::swap(first, second);
        pairs.push_back({noisy(first), noisy(second)});
    }
}

struct Scene {
    std::string chromosome = dna(170000, 31);   // the rest of the genome: where the library is calibrated
    std::string locus = dna(4200, 32);          // the replicon the junction lies on
    double base = 30;                           // read depth of the chromosome
    size_t readLen = 100, fragLo = 250, fragHi = 350;
    std::vector<Pair> pairs;
    Scene() {}
    void reads(const std::string& genome, double depth, unsigned seed) { sample(pairs, genome, depth, readLen, fragLo, fragHi, seed); }
};

struct Outcome { Stats st; std::string log; std::vector<std::string> lines; };
Outcome runOn(ts::UnitigGraph& g, const ts::SequenceStore& reads, int mode, int threads = 2) {
    Outcome o;
    StderrCapture cap;
    cap.start();
    o.st = ts::tipov::run(g, reads, threads, mode);
    o.log = cap.stop();
    o.lines = lines(o.log, "[tipov]");
    return o;
}
bool has(const std::string& line, const std::string& what) { return line.find(what) != std::string::npos; }
std::string firstLine(const Outcome& o) { return o.lines.empty() ? std::string(" (no [tipov] line)") : " | " + o.lines[0]; }

// The junction: locus cut at 2000 with an overlap of 80, each tip wrong once.
void junction(G& f, const Scene& s, double relative, int flip = 0) {
    f.node(s.chromosome, s.base);
    const Tips t = cutTips(s.locus, 2000, 80, 9, 6);
    f.node((flip & 1) ? rc(t.a) : t.a, s.base * relative);
    f.node((flip & 2) ? rc(t.b) : t.b, s.base * relative);
}

// A diverged repeat of `len` bases with two copies (two differences, 6 and 70 bases into the
// overlap of 80 in its middle), each copy between its own flanks; tip A ends inside copy 1 and
// tip B starts inside copy 2. The rest of both copies is not in the graph.
struct Repeat { std::string copy1, copy2, tipA, tipB; };
Repeat repeat(size_t len) {
    const std::string x1 = dna(1500, 71), y1 = dna(1500, 72), x2 = dna(1500, 73), y2 = dna(1500, 74), r = dna(len, 75);
    const size_t cut = len / 2 - 40;
    std::string r2 = r;
    r2[cut + 6] = other(r2[cut + 6]);
    r2[cut + 70] = other(r2[cut + 70]);
    return {x1 + r + y1, x2 + r2 + y2, x1 + r.substr(0, cut + 80), r2.substr(cut) + y2};
}
// Reads of the chromosome and of both copies, the graph with the two tips, mode 1. True when
// the graph is untouched.
struct RepeatRun { Outcome o; bool untouched = false; };
RepeatRun runRepeat(const Repeat& rp, Scene s, double relative, unsigned seed) {
    s.reads(s.chromosome, s.base, seed);
    s.reads(rp.copy1, s.base * relative, seed + 1);
    s.reads(rp.copy2, s.base * relative, seed + 2);
    const ts::SequenceStore reads = store(s.pairs, "ov-repeat");
    G f;
    f.node(s.chromosome, s.base);
    f.node(rp.tipA, s.base * relative);
    f.node(rp.tipB, s.base * relative);
    const ts::UnitigGraph was = f.g;
    RepeatRun out;
    out.o = runOn(f.g, reads, 1);
    out.untouched = sameGraph(f.g, was);
    return out;
}

void runTests() {
    std::printf("run()\n");
    {
        // 1x: the locus as deep as the rest.
        Scene s;
        s.reads(s.chromosome, s.base, 41);
        s.reads(s.locus, s.base, 42);
        const ts::SequenceStore reads = store(s.pairs, "ov-1x");
        G off;
        junction(off, s, 1.0);
        const ts::UnitigGraph before = off.g;
        const Outcome zero = runOn(off.g, reads, 0);
        expect(sameGraph(off.g, before) && zero.log.empty(), "mode 0: no work, no line, graph untouched");

        G audit;
        junction(audit, s, 1.0);
        const Outcome au = runOn(audit.g, reads, 2);
        expect(sameGraph(audit.g, before), "audit: graph untouched");
        expect(au.st.pairs == 1 && au.st.eligible == 1 && au.st.decided == 1 && au.st.joined == 0,
               "audit: one pair, eligible, decided, not joined" + firstLine(au));
        expect(au.lines.size() == 1 && has(au.lines[0], " verdict=would_join ") && has(au.lines[0], " overlap=80 ") &&
               has(au.lines[0], " diff=2 ") && has(au.lines[0], " best=AB ") && has(au.lines[0], "R:A") &&
               (has(au.lines[0], "L:.B:") || has(au.lines[0], "L:AB:")),
               "audit: the line says would_join with tip A's base at tip B's error and tip B's at tip A's" + firstLine(au));
        expect(au.st.controls >= ts::tipov::kMinControls && au.st.errorRate > 0.0005 && au.st.errorRate < 0.006,
               "calibration: at least 64 control windows, the error rate the reads were given (0.2%)");
        expect(au.st.sharedAnchors == 33, "the 33 words inside the overlap that both tips hold are kept as anchors");
        expect(au.st.spanLo >= 240 && au.st.spanHi <= 360 && au.st.spans > 64, "calibration: the fragment lengths of the library (250..350)");
        expect(lines(au.log, "[tipov-summary]").size() == 1, "one [tipov-summary] line");

        for (int flip = 0; flip < 4; ++flip) {
            G f;
            junction(f, s, 1.0, flip);
            const Outcome on = runOn(f.g, reads, 1);
            expect(on.st.error.empty() && on.st.joined == 1 && on.st.basesChanged == 2 && f.g.validate().empty(),
                   "orientation " + std::to_string(flip) + ": joined, two tip bases rewritten, graph valid" + firstLine(on));
            expect(f.g.liveCount() == 2 && f.hasLive(s.locus), "orientation " + std::to_string(flip) + ": the joined unitig is the true locus");
        }
        {
            // Thread count changes nothing.
            G a, b;
            junction(a, s, 1.0);
            junction(b, s, 1.0);
            const Outcome one = runOn(a.g, reads, 1, 1), five = runOn(b.g, reads, 1, 5);
            expect(sameGraph(a.g, b.g) && one.lines == five.lines, "1 thread and 5 threads: same lines, same graph");
        }
        {
            // k = 127: the overlap (80) is shorter than k - 1, the join goes through a bridge unitig.
            G f(127);
            junction(f, s, 1.0);
            const Outcome on = runOn(f.g, reads, 1);
            expect(on.st.joined == 1 && on.st.merged >= 2 && f.g.validate().empty() && f.g.liveCount() == 2 && f.hasLive(s.locus),
                   "k = 127 (bridge unitig): joined, the true locus" + firstLine(on));
        }
        {
            // Ends of different abundance: refused before any read counts.
            G f;
            junction(f, s, 1.0);
            f.g.nodes[1].coverage = 3000;
            const ts::UnitigGraph was = f.g;
            const Outcome on = runOn(f.g, reads, 1);
            expect(on.st.joined == 0 && sameGraph(f.g, was) && on.lines.size() == 1 && has(on.lines[0], "reason=abundance_differs"),
                   "ends at 100 : 1 unitig depth: abundance_differs, graph untouched" + firstLine(on));
        }
        {
            // A copy of the overlap elsewhere in the graph: refused on the graph alone.
            G f;
            junction(f, s, 1.0);
            f.node(dna(900, 51) + s.locus.substr(2000, 80) + dna(900, 52), s.base);
            const Outcome on = runOn(f.g, reads, 1);
            expect(on.st.joined == 0 && on.st.eligible == 0 && on.lines.size() == 1 && has(on.lines[0], "reason=copy_elsewhere"),
                   "the overlap also inside another unitig: copy_elsewhere" + firstLine(on));
        }
    }
    {
        // Thin calibration: too little sequence for 64 control windows. Nothing is joined.
        Scene s;
        s.chromosome = dna(40000, 33);
        s.reads(s.chromosome, s.base, 43);
        s.reads(s.locus, s.base, 44);
        const ts::SequenceStore reads = store(s.pairs, "ov-thin");
        G f;
        junction(f, s, 1.0);
        const ts::UnitigGraph was = f.g;
        const Outcome on = runOn(f.g, reads, 1);
        expect(on.st.joined == 0 && sameGraph(f.g, was) && on.st.controls < ts::tipov::kMinControls && on.lines.size() == 1 &&
               has(on.lines[0], "reason=no_calibration"), "a 40 kb genome (thin calibration): no_calibration, graph untouched" + firstLine(on));
    }
    // Abundance: the locus at 0.3, 1, 10 and 100 times the depth of the rest of the genome.
    //   junction: the true junction with one error per tip;
    //   repeat:   a diverged repeat with two copies (400 bases, two differences), tip A ending
    //             inside copy 1 and tip B starting inside copy 2, the rest of both copies not in
    //             the graph: fragments of both copies reach unique words on both sides.
    for (double relative : {0.3, 1.0, 10.0, 100.0}) {
        char tag[32];
        std::snprintf(tag, sizeof tag, "%.1fx", relative);
        {
            Scene s;
            s.reads(s.chromosome, s.base, 61);
            s.reads(s.locus, s.base * relative, 62);
            const ts::SequenceStore reads = store(s.pairs, "ov-depth");
            G f;
            junction(f, s, relative);
            const ts::UnitigGraph was = f.g;
            const Outcome on = runOn(f.g, reads, 1);
            if (relative < 1.0)   // 9-fold depth: open unless enough fragments carry a base into the other tip's flank; never wrong
                expect((on.st.joined == 0 && sameGraph(f.g, was)) || (on.st.joined == 1 && f.hasLive(s.locus) && f.g.validate().empty()),
                       std::string(tag) + " junction: open, or joined to the true locus" + firstLine(on));
            else
                expect(on.st.joined == 1 && f.hasLive(s.locus) && f.g.validate().empty(), std::string(tag) + " junction: joined, the true locus" + firstLine(on));
        }
        {
            // The repeat reaches beyond both flanks of the layout (2400 bases): the fragments of
            // both copies reach both flanks, and the two versions come in like numbers.
            const RepeatRun r = runRepeat(repeat(2400), Scene(), relative, 63);
            expect(r.o.st.eligible == 1 && r.o.st.joined == 0 && r.o.st.decided == 0 && r.untouched,
                   std::string(tag) + " diverged two-copy repeat: refused, graph untouched" + firstLine(r.o));
            if (relative >= 1.0) {
                const std::string& l = r.o.lines.empty() ? std::string() : r.o.lines[0];
                expect((has(l, "reason=two_copies_not_excluded") || has(l, "reason=two_versions_in_reads")) && has(l, "R:A") && has(l, "R:B") &&
                       (has(l, "L:A") || has(l, "L:.A")) && (has(l, "L:B") || has(l, "L:.B")) && has(l, " variant_columns=0 "),
                       std::string(tag) + " diverged two-copy repeat: both versions reach both flanks, in like numbers" + firstLine(r.o));
            }
        }
        {
            // The repeat ends inside both flanks (400 bases): beyond its ends the reads of the
            // other copy differ from the layout column after column.
            const RepeatRun r = runRepeat(repeat(400), Scene(), relative, 163);
            expect(r.o.st.eligible == 1 && r.o.st.joined == 0 && r.untouched,
                   std::string(tag) + " diverged two-copy repeat ending inside the flanks: refused, graph untouched" + firstLine(r.o));
            if (relative >= 1.0)
                expect(r.o.lines.size() == 1 && has(r.o.lines[0], "reason=second_version_in_flank"),
                       std::string(tag) + " diverged two-copy repeat ending inside the flanks: second_version_in_flank");
        }
    }
    {
        // A diverged repeat whose copies each have their own flanks: X1 R Y1 and X2 R' Y2, tip A =
        // X1 R, tip B = R' Y2. No fragment holds a word of X1 and a word of Y2.
        Scene s;
        const std::string x1 = dna(1500, 81), y1 = dna(1500, 82), x2 = dna(1500, 83), y2 = dna(1500, 84), r = dna(80, 85);
        std::string r2 = r;
        r2[6] = other(r2[6]);
        r2[70] = other(r2[70]);
        s.reads(s.chromosome, s.base, 66);
        s.reads(x1 + r + y1, s.base * 10, 67);
        s.reads(x2 + r2 + y2, s.base * 10, 68);
        const ts::SequenceStore reads = store(s.pairs, "ov-flanks");
        G f;
        f.node(s.chromosome, s.base);
        f.node(x1 + r, s.base * 10);
        f.node(r2 + y2, s.base * 10);
        const ts::UnitigGraph was = f.g;
        const Outcome on = runOn(f.g, reads, 1);
        expect(on.st.joined == 0 && sameGraph(f.g, was) && on.lines.size() == 1 && has(on.lines[0], " spanning=0 ") &&
               has(on.lines[0], "reason=second_version_in_flank"),
               "two repeat copies with their own flanks: no fragment spans, and the reads leave the layout at both ends of the overlap" + firstLine(on));
        // The reads that cross one end of the overlap only are placed by the words both tips hold:
        // both versions of each differing base are in the pileup.
        const size_t at = on.lines.empty() ? std::string::npos : on.lines[0].find(" pileup=");
        unsigned a0 = 0, b0 = 0, o0 = 0;
        const bool parsed = at != std::string::npos && std::sscanf(on.lines[0].c_str() + at, " pileup=%u/%u/%u", &a0, &b0, &o0) == 3;
        expect(parsed && a0 > 100 && b0 > 100, "... placed by the words both tips hold: both versions in the pileup of the first differing base");
    }
    {
        // An exact repeat with two copies, X1 R Y1 and X2 R Y2, a dropout behind copy 1 and one before
        // copy 2, a read error in tip A. The chimera X1 R Y2 must not be made at any depth.
        for (double relative : {0.3, 1.0, 10.0, 100.0}) {
            int chimera = 0, eligible = 0, seen = 0;
            for (unsigned s = 0; s < 6; ++s) {
                for (int R : {90, 120}) {
                    Scene sc;
                    sc.reads(sc.chromosome, 30, 500 + s);
                    const std::string x1 = dna(1500, 601 + s * 10), y1 = dna(1500, 602 + s * 10), x2 = dna(1500, 603 + s * 10),
                                      y2 = dna(1500, 604 + s * 10), r = dna(static_cast<size_t>(R), 605 + s * 10);
                    const std::string c1 = x1 + r + y1, c2 = x2 + r + y2;
                    auto thin = [&](const std::string& g, size_t lo, size_t hi, unsigned seed) {
                        std::mt19937 q(seed);
                        const size_t n = static_cast<size_t>(30 * relative * static_cast<double>(g.size()) / 200);
                        for (size_t i = 0; i < n; ++i) {
                            const size_t len = 250 + q() % 101, at = q() % (g.size() - len + 1);
                            if (at < hi && at + len > lo) continue;
                            const std::string f = g.substr(at, len);
                            std::string a = f.substr(0, 100), b = rc(f).substr(0, 100);
                            if (q() & 1) std::swap(a, b);
                            sc.pairs.push_back({a, b});
                        }
                    };
                    const size_t e1 = 1500 + static_cast<size_t>(R);
                    thin(c1, e1, e1 + 20, 700 + s);
                    thin(c2, 1480, 1500, 800 + s);
                    for (int i = 0; i < 4; ++i) {   // fragments that end at the tips
                        const size_t len = 260 + static_cast<size_t>(i) * 20;
                        std::string f = c1.substr(e1 - len, len);
                        sc.pairs.push_back({f.substr(0, 100), rc(f).substr(0, 100)});
                        f = c2.substr(1500, len);
                        sc.pairs.push_back({f.substr(0, 100), rc(f).substr(0, 100)});
                    }
                    const ts::SequenceStore reads = store(sc.pairs, "ov-exact");
                    G f;
                    f.node(sc.chromosome, 30);
                    std::string A = x1 + r;
                    A[A.size() - 9] = other(A[A.size() - 9]);
                    f.node(A, 30 * relative);
                    f.node(r + y2, 30 * relative);
                    const Outcome on = runOn(f.g, reads, 1);
                    ++seen;
                    eligible += on.st.eligible == 1;
                    chimera += f.hasLive(x1 + r + y2) || on.st.joined > 0;
                }
            }
            char tag[32];
            std::snprintf(tag, sizeof tag, "%.1fx", relative);
            expect(eligible == seen && chimera == 0, std::string("MUST REFUSE an exact two-copy repeat with a tip error at ") + tag + ": " + std::to_string(chimera) +
                                                         " of " + std::to_string(seen) + " joined");
        }
    }
    {
        // Short fragments are measured: the accepted range does not depend on how long the longest
        // overlap is, and no junction changes another one's votes.
        std::string first[2];
        int lo[2] = {0, 0};
        for (int second = 0; second < 2; ++second) {
            Scene s;
            s.fragLo = 120;
            s.fragHi = 320;
            s.reads(s.chromosome, s.base, 41);
            s.reads(s.locus, s.base, 42);
            const std::string l2 = dna(4200, 777);
            s.reads(l2, s.base, 43);
            const ts::SequenceStore reads = store(s.pairs, "ov-short");
            G f;
            junction(f, s, 1.0);
            if (second) {
                const Tips t = cutTips(l2, 2000, 115, 9, 6);
                f.node(t.a, 30);
                f.node(t.b, 30);
            }
            const Outcome on = runOn(f.g, reads, 2);
            lo[second] = on.st.spanLo;
            first[second] = on.lines.empty() ? "" : on.lines[0].substr(on.lines[0].find(" shown="), on.lines[0].find(" mates_disagree=") - on.lines[0].find(" shown="));
        }
        expect(lo[0] <= 126 && lo[1] <= 126, "fragments of 120..320: the shortest are measured (lower limit " + std::to_string(lo[0]) + ", " + std::to_string(lo[1]) + ")");
        expect(!first[0].empty() && first[0] == first[1], "a second pair with a longer overlap does not change the votes of the first:" + first[0] + " /" + first[1]);
    }
    {
        // Copies of one fragment count once in the pileup, as in the votes.
        Scene s;
        s.reads(s.chromosome, s.base, 41);
        s.reads(s.locus, s.base, 42);
        std::string pile[2];
        for (int copies = 0; copies < 2; ++copies) {
            if (copies) {
                const std::string f = s.locus.substr(1900, 300);
                for (int i = 0; i < 50; ++i) s.pairs.push_back({f.substr(0, 100), rc(f).substr(0, 100)});
            }
            const ts::SequenceStore reads = store(s.pairs, "ov-copies");
            G f;
            junction(f, s, 1.0);
            const Outcome on = runOn(f.g, reads, 2);
            const size_t at = on.lines.empty() ? 0 : on.lines[0].find(" pileup=");
            pile[copies] = on.lines.empty() ? "" : on.lines[0].substr(at + 8, on.lines[0].find(' ', at + 1) - at - 8);
        }
        int a0 = 0, a1 = 0;
        std::sscanf(pile[0].c_str(), "%d", &a0);
        std::sscanf(pile[1].c_str(), "%d", &a1);
        expect(a0 > 0 && a1 <= a0 + 1, "fifty copies of one fragment add one to the pileup: " + pile[0] + " -> " + pile[1]);
    }
    // Mates: overlapping (fragments of 130..170 read 100 from each end) and far apart (550..650).
    for (int far = 0; far < 2; ++far) {
        Scene s;
        s.fragLo = far ? 550 : 130;
        s.fragHi = far ? 650 : 170;
        s.reads(s.chromosome, s.base, 91);
        s.reads(s.locus, s.base, 92);
        const ts::SequenceStore reads = store(s.pairs, far ? "ov-far" : "ov-near");
        const std::string tag = far ? "mates 350..450 apart" : "overlapping mates";
        G f;
        junction(f, s, 1.0);
        const Outcome on = runOn(f.g, reads, 1);
        expect(on.st.joined == 1 && f.hasLive(s.locus) && f.g.validate().empty(), tag + ": joined, the true locus" + firstLine(on));
        expect(far ? (on.st.spanLo >= 540 && on.st.spanHi <= 660) : (on.st.spanLo >= 125 && on.st.spanHi <= 175),
               tag + ": the library's fragment lengths are measured");
        // ... and the two-copy repeat is refused with either library, whether it ends inside the
        // flanks (with mates far apart each position is then voted by one copy alone: the votes
        // agree on a chimera, and only the flanks show it) or beyond them.
        Scene q;
        q.fragLo = s.fragLo;
        q.fragHi = s.fragHi;
        const RepeatRun inside = runRepeat(repeat(400), q, 1.0, 93);
        expect(inside.o.st.joined == 0 && inside.o.st.eligible == 1 && inside.untouched && inside.o.lines.size() == 1 &&
               has(inside.o.lines[0], "reason=second_version_in_flank"),
               tag + ": the diverged two-copy repeat ending inside the flanks is refused on its flanks" + firstLine(inside.o));
        const RepeatRun beyond = runRepeat(repeat(2400), q, 1.0, 96);
        expect(beyond.o.st.joined == 0 && beyond.o.st.eligible == 1 && beyond.untouched,
               tag + ": the diverged two-copy repeat reaching beyond the flanks is refused" + firstLine(beyond.o));
    }
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    decisionTests();
    smallTests();
    candidateTests();
    runTests();
    return finish("test_tip_overlap (OV)");
}
