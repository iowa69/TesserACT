// TESSERACT_WEAK_KMER: real sequence below the abundance cutoff (src/weak_kmer.{h,cpp}).
//
// Pure decisions are checked against exact values and enumeration; the search is checked on
// simulated reads whose origin is known, for replicons at 0.3x, 1x, 10x and 100x of a 40x
// chromosome, with every refusal the rule promises.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

#include "steady_draws.h"
#include "counter.h"
#include "test_env.h"
#include "weak_kmer.h"

using namespace ts;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) {
    std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str());
    if (!ok) ++failures;
}
std::string dir;
std::mt19937 rng(7);

std::string randomSeq(size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = codeBase(static_cast<int>(rng() & 3));
    return s;
}
std::string rc(std::string s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = codeBase(3 - baseCode(c));
    return r;
}
char other(char c) { return codeBase((baseCode(c) + 1) & 3); }

// Reads every `step` bases of [from, to), both strands alternating.
void tile(const std::string& g, size_t from, size_t to, size_t len, double depth, std::vector<std::string>& out) {
    const double step = static_cast<double>(len) / depth;
    int n = 0;
    for (double p = static_cast<double>(from); p + static_cast<double>(len) <= static_cast<double>(to); p += step) {
        const std::string r = g.substr(static_cast<size_t>(p), len);
        out.push_back(++n & 1 ? r : rc(r));
    }
    out.push_back(g.substr(to - len, len));   // both ends of the interval covered twice
    out.push_back(g.substr(to - len, len));
    out.push_back(g.substr(from, len));
    out.push_back(g.substr(from, len));
}

struct Result { KmerTable solid; double rate; double rawShare = 0; };
void run(const std::vector<std::string>& reads, int k, int mode, Result& r, double rate = 1e-4, int threads = 2,
         uint32_t cutoff = 2, double rawShare = 0, const std::vector<std::string>* mates = nullptr) {
    const std::string path = dir + "/r.fa";
    { std::ofstream o(path); for (size_t i = 0; i < reads.size(); ++i) o << ">r" << i << "\n" << reads[i] << "\n"; }
    SequenceStore st;
    Library lib; lib.r1 = path;
    if (mates) {   // the last reads have these mates, the others a mate too short to count
        lib.r2 = dir + "/r2.fa";
        std::ofstream o(lib.r2);
        for (size_t i = 0; i < reads.size(); ++i)
            o << ">r" << i << "\n" << (i + mates->size() < reads.size() ? "ACGTACGTAC" : (*mates)[i + mates->size() - reads.size()]) << "\n";
    }
    std::string err;
    if (!st.load({lib}, 1, err)) { std::printf("load: %s\n", err.c_str()); std::exit(1); }
    KmerCounter c(k, threads);
    c.count(st, {}, 0);
    weakk::ErrorRates er;
    er.all = rate;
    er.rawFalseShare = rawShare;
    if (mode >= 0) c.setWeakKmers(&st, mode, er);
    c.extractSolid(cutoff, r.solid);
    r.rate = c.weakErrorRates().all;
    r.rawShare = c.weakErrorRates().rawFalseShare;
}
bool spelled(const KmerTable& t, const std::string& s, int k) {
    bool ok = false;
    for (size_t p = 0; p + static_cast<size_t>(k) <= s.size(); ++p)
        if (!t.get(canonical(stringToKmer(s.substr(p, static_cast<size_t>(k)), k, ok), k))) return false;
    return true;
}
bool same(const KmerTable& a, const KmerTable& b) {
    bool eq = a.size() == b.size();
    a.forEach([&](Kmer x, uint32_t c) { eq = eq && b.get(x) == c; });
    return eq;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    testenv::Scratch tmpl("weakk");
    dir = mkdtemp(tmpl);

    std::printf("pure decisions\n");
    check(std::fabs(weakk::poissonUpper(0) - 2.995732) < 1e-4, "zero events: upper bound -ln(0.05), not zero");
    check(std::fabs(weakk::poissonUpper(1) - 4.743865) < 1e-4 && std::fabs(weakk::poissonUpper(5) - 10.513035) < 1e-4,
          "one and five events: exact Poisson limits");
    check(weakk::falseShare({}) == 1.0, "no calibration data: false share 1");
    check(weakk::falseShare({1e6, 0, 0, 5}) == 1.0, "no vacant end: false share 1");
    {
        // The bound against simulation: false witnesses land uniformly on the ends of the solid
        // k-mers; count those on vacant ends. The bound must hold in at least 95 % of libraries.
        draws::poisson_distribution<int> falseWitnesses(40);
        int held = 0;
        const int libs = 4000;
        const double S = 5000, V = 1000;   // vacant share 0.1: dense enough to see chance joins
        double meanChance = 0;
        for (int l = 0; l < libs; ++l) {
            const int n = falseWitnesses(rng);
            int vac = 0;
            for (int i = 0; i < n; ++i) vac += rng() % 10000 < V;
            weakk::Calibration c{S, V, static_cast<double>(n - vac), 100};
            meanChance += 4.0 / libs;
            held += weakk::falseShare(c) * 100 >= 0.1 * 40;
        }
        check(held >= 0.95 * libs, "bound covers the expected chance joins in >= 95 % of " + std::to_string(libs) +
                                       " simulated libraries (" + std::to_string(held) + ", mean " + std::to_string(meanChance) + ")");
    }
    {
        std::vector<uint64_t> h(100, 0);
        // 1,000,000 bases at rate 0.002, k = 21: (1-e)^21 of the occurrences are intact.
        const double intact = std::pow(1 - 0.002, 21);
        h[50] = static_cast<uint64_t>(1e6 * intact / 50);
        h[1] = static_cast<uint64_t>(1e6 * (1 - intact));
        check(std::fabs(weakk::errorRate(h, 2, 21) - 0.002) < 2e-5, "error rate recovered from the histogram");
        check(weakk::errorRate(std::vector<uint64_t>(5, 0), 2, 21) == 1.0, "empty histogram: nothing can be vouched for");
    }
    weakk::JoinEvidence e;
    e.errorRate = 1e-3;
    const double good = 1e-4;
    using V = weakk::Verdict;
    check(weakk::decide(e, good) == V::Admit, "one fragment, flanks overlap: admitted");
    check(weakk::decide(e, 1.0) == V::NoCalibration, "no calibration: refused");
    check(weakk::decide(e, 0.0100) == V::FalseShare && weakk::decide(e, 0.0098) == V::Admit,
          "false share against the loss ratio 1/101");
    { auto x = e; x.partners = 2; check(weakk::decide(x, good) == V::SeveralPartners, "two partners: refused"); }
    { auto x = e; x.sameEnd = true; check(weakk::decide(x, good) == V::Hairpin, "an end with itself: refused"); }
    { auto x = e; x.rivalFragments = 1; check(weakk::decide(x, good) == V::SeveralSequences, "1 against 1 sequence: refused");
      x.fragments = 2; check(weakk::decide(x, good) == V::Admit, "2 against 1: the single one is the error"); }
    { auto x = e; x.minorityRead = true; check(weakk::decide(x, good) == V::MinorityRead, "the only witness disagrees with its flank: refused"); }
    { auto x = e; x.uncovered = 9; check(weakk::decide(x, good) == V::Admit, "9 single-read bases at 1e-3: P(wrong) 0.9 %");
      x.uncovered = 11; check(weakk::decide(x, good) == V::UnsureBases, "11 at 1e-3: P(wrong) 1.1 %, refused");
      x.fragments = 2; check(weakk::decide(x, good) == V::Admit, "the same 11 read twice: admitted");
      x.weakRival = 2; check(weakk::decide(x, good) == V::WeakRival, "an equal count disagrees: refused"); }
    {
        // P(any wrong) against enumeration over which of 6 bases are wrong.
        double p = 0; const double r = 0.02;
        for (int m = 1; m < 64; ++m) { const int w = __builtin_popcount(static_cast<unsigned>(m)); p += std::pow(r, w) * std::pow(1 - r, 6 - w); }
        auto x = e; x.uncovered = 6; x.errorRate = r;
        check(std::fabs(weakk::wrongBaseProbability(x) - p) < 1e-12, "P(wrong base) equals the enumeration");
        x.flankRisk = 0.03;
        check(std::fabs(weakk::wrongBaseProbability(x) - (1 - (1 - p) * 0.97)) < 1e-12, "own-fragment flank bases add their risk");
        x.uncovered = 0;
        check(std::fabs(weakk::wrongBaseProbability(x) - 0.03) < 1e-12 && weakk::decide(x, good) == V::UnsureBases,
              "and count without an uncovered base between the flanks");
    }

    std::printf("simulated libraries: a 40x chromosome and a replicon with one dropout, crossed by one read\n");
    const int k = 31;
    const std::string chrom = randomSeq(60000);
    std::vector<std::string> base;
    tile(chrom, 0, chrom.size(), 150, 40, base);
    for (double level : {0.3, 1.0, 10.0, 100.0}) {
        const std::string rep = randomSeq(6000);
        for (int hole : {-20, 5}) {   // flanks overlapping by 20 bases, or 5 bases read once
            std::vector<std::string> reads = base;
            const size_t cut = 3000, right = static_cast<size_t>(3000 + hole);
            tile(rep, 0, cut, 150, 40 * level, reads);
            tile(rep, right, rep.size(), 150, 40 * level, reads);
            reads.push_back(rc(rep.substr(2930, 150)));
            Result off, on, audit, none;
            run(reads, k, 0, off); run(reads, k, 1, on); run(reads, k, 2, audit); run(reads, k, -1, none);
            const std::string joint = rep.substr(2900, 200);
            const std::string tag = std::to_string(level).substr(0, 5) + "x, hole " + std::to_string(hole) + ": ";
            check(!spelled(off.solid, joint, k), tag + "the cutoff opens the replicon");
            check(spelled(on.solid, joint, k), tag + "the witness closes it");
            check(same(off.solid, audit.solid) && same(off.solid, none.solid), tag + "modes 0 and 2 leave the table alone");
            size_t extra = 0;
            on.solid.forEach([&](Kmer x, uint32_t) { extra += off.solid.get(x) == 0; });
            check(extra == on.solid.size() - off.solid.size() && extra == static_cast<size_t>(k - 1 + hole), tag + "and nothing else enters");
        }
    }

    std::printf("must refuse\n");
    auto unchanged = [&](const std::vector<std::string>& reads, const char* what, double rate = 1e-4) {
        Result off, on;
        run(reads, k, 0, off, rate); run(reads, k, 1, on, rate);
        check(same(off.solid, on.solid), what);
    };
    {
        std::vector<std::string> reads = base;
        for (int i = 0; i < 300; ++i) {
            std::string r = chrom.substr(rng() % (chrom.size() - 150), 150);
            const size_t p = 40 + rng() % 70; r[p] = other(r[p]);
            reads.push_back(r);
        }
        unchanged(reads, "300 substitution errors beside deep sequence");
    }
    {
        std::vector<std::string> reads = base;
        for (int i = 0; i < 50; ++i)
            { const auto right = chrom.substr(rng() % 50000, 75); reads.push_back(chrom.substr(rng() % 50000, 75) + right); }
        unchanged(reads, "50 chimeric reads between covered places");
    }
    const std::string a = randomSeq(3000), b = randomSeq(3000), c = randomSeq(3000);
    auto islands = [&] {
        std::vector<std::string> reads = base;
        for (const std::string* s : {&a, &b, &c}) tile(*s, 0, s->size(), 150, 20, reads);
        return reads;
    };
    {
        std::vector<std::string> reads = islands();
        reads.push_back(a.substr(a.size() - 75) + b.substr(0, 75));
        Result on; run(reads, k, 1, on);
        check(spelled(on.solid, a.substr(a.size() - 60) + b.substr(0, 60), k), "control: one partner is joined");
        reads.push_back(a.substr(a.size() - 75) + c.substr(0, 75));
        unchanged(reads, "one end, two partners");
    }
    {
        std::vector<std::string> reads = islands();
        const std::string gap = randomSeq(6);
        std::string wrong = gap; wrong[3] = other(wrong[3]);
        reads.push_back(a.substr(a.size() - 72) + gap + b.substr(0, 72));
        reads.push_back(a.substr(a.size() - 72) + wrong + b.substr(0, 72));
        unchanged(reads, "two reads that disagree on a base nobody else covers");
        reads.pop_back();
        reads.push_back(a.substr(a.size() - 72) + wrong);
        unchanged(reads, "a read that disagrees and stops short of the other end");
        reads.pop_back();
        unchanged(reads, "six single-read bases in a library with 1 % errors", 0.01);
    }
    {
        std::vector<std::string> reads = islands();
        // A damaged copy seen twice, then a third read that runs from its tip into b.
        std::string tip = a.substr(1000, 60); tip[30] = other(tip[30]);
        reads.push_back(tip); reads.push_back(tip);
        reads.push_back(tip + b.substr(0, 90));
        unchanged(reads, "the tip of a damaged copy");
        {
            const std::string path = dir + "/t.fa";
            { std::ofstream o(path); for (size_t i = 0; i < reads.size(); ++i) o << ">r" << i << "\n" << reads[i] << "\n"; }
            SequenceStore st; Library lib; lib.r1 = path; std::string err;
            st.load({lib}, 1, err);
            KmerCounter kc(k, 2);
            kc.count(st, {}, 0);
            weakk::ErrorRates er; er.all = 1e-4;
            kc.setWeakKmers(&st, 1, er);
            weakk::Stats ws;
            weakk::findWitnessed(kc, st, k, 2, 2, 1, ws);
            check(ws.vacantEnds == ws.cleanEnds + 1 && ws.witnesses == 0, "that tip is vacant but not a clean end, and starts no join");
        }
        // Both mates of one damaged fragment: its error counts twice, 70 bases before the end:
        // beyond the k steps the flank walk sees.
        reads = islands();
        std::string damaged = a.substr(a.size() - 110) + b.substr(0, 40);
        damaged[40] = other(damaged[40]);
        std::vector<std::string> pair = reads;
        pair.push_back(damaged.substr(0, 110)); pair.push_back(damaged);
        unchanged(pair, "a witness whose flank disagrees with the deep one");
        reads.push_back(a.substr(a.size() - 75) + rc(a.substr(a.size() - 75)));
        unchanged(reads, "an end folded back on itself");
        {
            // The end exists only because the witness's own mate counts it a second time.
            std::vector<std::string> set = islands();
            const std::string w = a.substr(a.size() - 60) + "ACGTTGCA" + b.substr(0, 60);
            set.push_back(w); set.push_back(w.substr(0, 66));
            Result own; run(set, k, 1, own);
            check(spelled(own.solid, w, k), "an end nobody else holds is no objection");
            // Six flank bases that only the fragment's two mates show, and two between the flanks:
            // eight bases of one molecule. The two alone would pass at 0.2 % (0.4 %), the eight do not.
            set = islands();
            set.push_back(w);
            const std::vector<std::string> mate{rc(w.substr(0, 66))};
            Result o2, m2;
            run(set, k, 0, o2, 0.002, 2, 2, 0, &mate); run(set, k, 1, m2, 0.002, 2, 2, 0, &mate);
            check(same(o2.solid, m2.solid), "bases that only the two mates of one fragment show are priced as one reading");
            run(set, k, 1, m2, 1e-4, 2, 2, 0, &mate);
            check(spelled(m2.solid, w, k), "control: eight such bases at a low error rate are admitted");
            set.back() = w.substr(0, 66); set.push_back(w);
            const std::vector<std::string> none{"ACGTACGTAC"};
            run(set, k, 1, m2, 0.002, 2, 2, 0, &none);
            check(spelled(m2.solid, w, k), "control: a second fragment shows the six, the same rate is admitted");
        }
        // The damaged fragment runs 20 bases past the deep part and makes the end there; a sound
        // read goes on from that end into b.
        const std::string past = a + randomSeq(40);
        const std::string onward = past.substr(a.size() - 12, 32) + b.substr(0, 90);
        for (bool hurt : {true, false}) {
            std::string f = past.substr(a.size() - 110, 130);
            if (hurt) f[40] = other(f[40]);
            std::vector<std::string> set = islands();
            set.push_back(f); set.push_back(f); set.push_back(onward);
            if (hurt) { unchanged(set, "an end that only a damaged fragment and the witness reach"); continue; }
            Result ctl; run(set, k, 1, ctl);
            check(spelled(ctl.solid, past.substr(a.size() - 60, 80) + b.substr(0, 60), k), "control: the undamaged fragment's end is joined");
        }
    }
    {
        std::vector<std::string> reads = islands();
        reads.push_back(a.substr(a.size() - 75) + b.substr(0, 75));
        Result t1, t8; run(reads, k, 1, t1, 1e-4, 1); run(reads, k, 1, t8, 1e-4, 8);
        check(same(t1.solid, t8.solid), "same table with 1 and 8 threads");
    }
    {
        // The share measured on the uncorrected reads stays in force for later passes.
        std::vector<std::string> reads = islands();
        reads.push_back(a.substr(a.size() - 75) + b.substr(0, 75));
        Result first; run(reads, k, 1, first);
        check(first.rawShare > 0 && first.rawShare < 0.0099, "the first count records its false share");
        Result low, high, off;
        run(reads, k, 0, off);
        run(reads, k, 1, low, 1e-4, 2, 2, 0.005); run(reads, k, 1, high, 1e-4, 2, 2, 0.02);
        check(low.solid.size() > off.solid.size() && same(high.solid, off.solid), "a later pass is held to the raw share");
        check(high.rawShare == 0.02, "and does not replace it");
    }
    std::printf("cutoff 3 (deep library): k-mers seen twice are weak too\n");
    for (double level : {0.3, 1.0, 10.0, 100.0}) {
        // A 150x chromosome; the replicon has one dropout that `n` fragments cross.
        const std::string rep = randomSeq(4000);
        std::vector<std::string> deep;
        tile(chrom, 0, chrom.size(), 150, 150, deep);
        deep.push_back(chrom.substr(0, 150)); deep.push_back(chrom.substr(chrom.size() - 150));
        tile(rep, 0, 2000, 150, 150 * level, deep); tile(rep, 2005, rep.size(), 150, 150 * level, deep);
        for (size_t p : {size_t(0), size_t(1850), size_t(2005), rep.size() - 150}) deep.push_back(rep.substr(p, 150));   // ends three times
        const std::string joint = rep.substr(1950, 110), tag = std::to_string(level).substr(0, 5) + "x: ";
        for (int n : {1, 2}) {
            std::vector<std::string> set = deep;
            for (int i = 0; i < n; ++i) set.push_back(rep.substr(1925 + 3 * static_cast<size_t>(i), 150));
            Result off, on;
            run(set, k, 0, off, 1e-4, 2, 3); run(set, k, 1, on, 1e-4, 2, 3);
            check(!spelled(off.solid, joint, k) && spelled(on.solid, joint, k), tag + std::to_string(n) + " fragments close it");
            check(on.solid.size() - off.solid.size() == static_cast<size_t>(k + 4), tag + "and nothing else enters");
        }
        // Two fragments that disagree on one uncovered base: undecided.
        std::vector<std::string> set = deep;
        std::string x = rep.substr(1925, 150);
        set.push_back(x); x[77] = other(x[77]); set.push_back(x);
        Result off, on;
        run(set, k, 0, off, 1e-4, 2, 3); run(set, k, 1, on, 1e-4, 2, 3);
        check(same(off.solid, on.solid), tag + "two that disagree are refused");
    }
    {
        // Doubled errors stay out at cutoff 3: 300 places read wrong by two reads each.
        std::vector<std::string> set;
        tile(chrom, 0, chrom.size(), 150, 150, set);
        for (int i = 0; i < 300; ++i) {
            std::string r = chrom.substr(rng() % (chrom.size() - 150), 150);
            const size_t p = 40 + rng() % 70; r[p] = other(r[p]);
            set.push_back(r); set.push_back(r);
        }
        Result off, on;
        run(set, k, 0, off, 1e-3, 2, 3); run(set, k, 1, on, 1e-3, 2, 3);
        check(same(off.solid, on.solid), "300 errors seen twice each, beside deep sequence");
    }
    {
        // Quality classes: errors planted at 2 % in Q20 bases and 0.05 % in Q35 bases, then measured.
        setenv("TESSERACT_WEAK_KMER", "1", 1);
        const std::string g = randomSeq(30000), path = dir + "/q.fq";
        std::ofstream o(path);
        for (int i = 0; i < 12000; ++i) {
            const size_t p = rng() % (g.size() - 150);
            std::string s = g.substr(p, 150), q(150, 'D');   // Q35
            for (size_t j = 0; j < 150; ++j) {
                if (rng() % 10 == 0) q[j] = '5';             // Q20
                const uint32_t rate = q[j] == '5' ? 2000 : 50;
                if (rng() % 100000 < rate) s[j] = other(s[j]);
            }
            o << "@r" << i << "\n" << s << "\n+\n" << q << "\n";
        }
        o.close();
        SequenceStore st; Library lib; lib.r1 = path; std::string err;
        QualityTrim qt; qt.enabled = false; st.setQualityTrim(qt);
        check(st.load({lib}, 2, err) && st.hasConfidence(), "qualities kept as one bit per base");
        KmerCounter kc(21, 2);
        kc.count(st, {}, 0);
        kc.setWeakKmers(&st, 1, {});
        KmerTable t; kc.extractSolid(5, t);
        const weakk::ErrorRates& er = kc.weakErrorRates();
        check(er.byQuality && er.confident > 0.0004 && er.confident < 0.0007 && er.other > 0.017 && er.other < 0.024,
              "class error rates recovered: " + std::to_string(er.confident) + " and " + std::to_string(er.other));
        unsetenv("TESSERACT_WEAK_KMER");
    }
    std::printf("%s (%d failures)\n", failures ? "FAILED" : "all passed", failures);
    return failures ? 1 : 0;
}
