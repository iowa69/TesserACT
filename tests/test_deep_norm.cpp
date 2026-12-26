// p2/plasmid: DEEP_NORM read thinning (src/deep_norm.{h,cpp}).
//
// 1. Flags: unset = off with the b3b6d41 defaults; TESSERACT_DEEP_NORM_MATE=both selects the
//    dn7 rule, a number the b3b6d41 rule with that fraction.
// 2. Decision: the dn7 rule needs BOTH mates at the bar and keeps with probability from the
//    LOWER median; the b3b6d41 rule needs one mate at the bar and the other at F x it, and
//    keeps from the HIGHER median; the draw is the splitmix64 hash of the pair index.
// 3. Apply on real reads: off touches nothing; on, only deep pairs are selected, thinned
//    reads are masked whole with their mates, and the medians do not depend on the threads.
// 4. The counter line, idle and active.
// 5. TESSERACT_DEEP_VISIBLE: the exact binomial tail against enumeration; the visible pairs are
//    the guard's denominator only on proof; the wrong release rate stays under alpha; sound and
//    unsound libraries with a large plasmid at 0.3x, 1x, 10x and 100x. Hidden reads come back
//    exactly as they were.
// 6. Two separate plasmids at 100x with chimeric pairs between them: never one group; a small
//    circle that thinning starved of junction pairs is still nominated.
#include "steady_draws.h"
#include "deep_norm.h"
#include "counter.h"
#include "kmer.h"
#include "p2_libguard.h"
#include "organism.h"
#include "pairends.h"
#include "replicon.h"
#include "seqio.h"
#include "test_env.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <random>
#include <string>
#include <unistd.h>
#include <vector>

namespace {

int checks = 0;
void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { std::fprintf(stderr, "FAIL: %s\n", what.c_str()); std::exit(1); }
}

double drawOf(uint64_t unit) {   // the keep draw of the two source binaries
    return static_cast<double>(ts::mix64(unit ^ 0x5a17f1c3ULL) >> 11) / 9007199254740992.0;
}

void flags() {
    ts::DeepNormConfig c = ts::deepNormConfigFromEnv();
    check(!c.enabled() && c.sel == 0.0, "unset: off");
    check(c.target == 2.0 && !c.both && c.mate == 1.0 / 6.0, "unset: b3b6d41 defaults");
    setenv("TESSERACT_DEEP_NORM", "30", 1);
    setenv("TESSERACT_DEEP_NORM_MATE", "both", 1);
    c = ts::deepNormConfigFromEnv();
    check(c.enabled() && c.sel == 30.0 && c.both && c.target == 2.0, "DEEP_NORM=30 MATE=both: dn7");
    setenv("TESSERACT_DEEP_NORM_MATE", "0.16666666666666666", 1);
    c = ts::deepNormConfigFromEnv();
    check(!c.both && c.mate == 1.0 / 6.0, "MATE=0.16666666666666666 is exactly the 1/6 default");
    setenv("TESSERACT_DEEP_NORM_MATE", "0.25", 1);
    setenv("TESSERACT_DEEP_NORM_TARGET", "3", 1);
    c = ts::deepNormConfigFromEnv();
    check(!c.both && c.mate == 0.25 && c.target == 3.0, "MATE=0.25 TARGET=3");
    unsetenv("TESSERACT_DEEP_NORM");
    unsetenv("TESSERACT_DEEP_NORM_MATE");
    unsetenv("TESSERACT_DEEP_NORM_TARGET");
}

void decision() {
    using V = ts::DeepNormVerdict;
    ts::DeepNormConfig dn7; dn7.sel = 30; dn7.both = true;
    ts::DeepNormConfig dn8; dn8.sel = 30;                       // mate 1/6
    const double peak = 100;                                   // bar = 3000
    // One mate below the bar: dn7 never selects; dn8 selects when the other is >= 500.
    for (uint64_t u = 0; u < 200; ++u) {
        check(ts::deepNormDecide(dn7, peak, 9000.0f, 2999.0f, true, u) == V::Skip, "dn7: low mate skips");
        check(ts::deepNormDecide(dn7, peak, 2999.0f, 9000.0f, true, u) == V::Skip, "dn7: low mate skips (odd)");
        check(ts::deepNormDecide(dn8, peak, 9000.0f, 2999.0f, true, u) != V::Skip, "dn8: other mate >= 1/6 selects");
        check(ts::deepNormDecide(dn8, peak, 9000.0f, 499.0f, true, u) == V::Skip, "dn8: other mate < 1/6 skips");
        check(ts::deepNormDecide(dn8, peak, 2999.0f, 2999.0f, true, u) == V::Skip, "dn8: no mate at the bar");
    }
    // At the bar is selected (the test is `< bar`).
    bool sawSelect = false;
    for (uint64_t u = 0; u < 50; ++u) sawSelect |= ts::deepNormDecide(dn7, peak, 3000.0f, 3000.0f, true, u) != V::Skip;
    check(sawSelect, "dn7: both mates exactly at the bar are selected");
    // The keep probability: dn7 from the lower median (200/3000), dn8 from the higher
    // (200/60000). Every unit whose draw lies between the two is kept by dn7, thinned by dn8.
    const double keep7 = 2.0 * peak / 3000.0, keep8 = 2.0 * peak / 60000.0;
    size_t between = 0, agree = 0;
    for (uint64_t u = 0; u < 20000; ++u) {
        const double d = drawOf(u);
        const V v7 = ts::deepNormDecide(dn7, peak, 3000.0f, 60000.0f, true, u);
        const V v8 = ts::deepNormDecide(dn8, peak, 60000.0f, 3000.0f, true, u);
        check(v7 == (d < keep7 ? V::Keep : V::Thin), "dn7 verdict is draw < target x peak / lower");
        check(v8 == (d < keep8 ? V::Keep : V::Thin), "dn8 verdict is draw < target x peak / higher");
        if (d >= keep8 && d < keep7) { ++between; check(v7 == V::Keep && v8 == V::Thin, "lower vs higher"); }
        agree += v7 == v8;
    }
    check(between > 1000, "the lower-median rule keeps more pairs (" + std::to_string(between) + ")");
    check(agree > 0, "the rules agree where the draw is outside both");
    // A single-end read: medA alone, the read index as the unit.
    for (uint64_t u = 0; u < 200; ++u) {
        const V v = ts::deepNormDecide(dn7, peak, 5000.0f, 0.0f, false, u);
        check(v == (drawOf(u) < 2.0 * peak / 5000.0 ? V::Keep : V::Thin), "single read: own median");
        check(ts::deepNormDecide(dn7, peak, 2000.0f, 9e9f, false, u) == V::Skip, "single read below the bar");
        check(ts::deepNormDecide(dn8, peak, 5000.0f, 0.0f, false, u) == v, "single read: both rules agree");
    }
    // The target: 0 thins every selected unit.
    ts::DeepNormConfig zero = dn7; zero.target = 0;
    for (uint64_t u = 0; u < 200; ++u)
        check(ts::deepNormDecide(zero, peak, 5000.0f, 5000.0f, true, u) == V::Thin, "target 0 thins all");
}

std::mt19937 rng(61);
std::string randomSeq(size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = "ACGT"[rng() % 4];
    return s;
}
std::string rc(std::string s) {
    std::reverse(s.begin(), s.end());
    for (char& c : s) c = ts::codeBase(3 - ts::baseCode(c));
    return s;
}
void putKmers(ts::KmerTable& t, const std::string& s, int k, uint32_t count) {
    ts::Kmer f = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        f = ts::pushBack(f, ts::baseCode(s[i]), k);
        if (i + 1 >= static_cast<size_t>(k)) t.put(ts::canonical(f, k), count);
    }
}
bool fullyMasked(const ts::SequenceStore& r, size_t i) {
    for (uint32_t p = 0; p < r.length(i); ++p) if (r.baseAt(i, p) >= 0) return false;
    return true;
}
bool untouched(const ts::SequenceStore& r, size_t i) {
    for (uint32_t p = 0; p < r.length(i); ++p) if (r.baseAt(i, p) < 0) return false;
    return true;
}

void apply() {
    char templ[] = "/tmp/tesseract-deep-norm-XXXXXX";
    const char* tmp = mkdtemp(templ);
    check(tmp != nullptr, "temporary directory");
    const std::string dir = tmp;
    const int k = 21;
    const std::string plasmid = randomSeq(3000), chrom = randomSeq(20000), repeat = randomSeq(400);
    // Pairs, in this order: 300 plasmid-plasmid, 200 chromosome-chromosome, 200 repeat-flank
    // (one mate inside a short high-copy repeat, the other in unique flank); then 50 single
    // plasmid reads.
    std::ofstream a(dir + "/r1.fa"), b(dir + "/r2.fa"), s(dir + "/s.fa");
    auto pair = [&](const std::string& x, const std::string& y, int i) {
        a << ">p" << i << "/1\n" << x << '\n';
        b << ">p" << i << "/2\n" << rc(y) << '\n';
    };
    int id = 0;
    for (int i = 0; i < 300; ++i) { const size_t p = rng() % (plasmid.size() - 300); pair(plasmid.substr(p, 100), plasmid.substr(p + 200, 100), id++); }
    for (int i = 0; i < 200; ++i) { const size_t p = rng() % (chrom.size() - 300); pair(chrom.substr(p, 100), chrom.substr(p + 200, 100), id++); }
    for (int i = 0; i < 200; ++i) { const size_t p = rng() % (repeat.size() - 100); pair(repeat.substr(p, 100), chrom.substr(rng() % (chrom.size() - 100), 100), id++); }
    for (int i = 0; i < 50; ++i) s << ">s" << i << '\n' << plasmid.substr(rng() % (plasmid.size() - 100), 100) << '\n';
    a.close(); b.close(); s.close();
    ts::KmerTable t(200000);
    putKmers(t, chrom, k, 50);        // peak 50 -> bar 1500 (sel 30), 1/6 bar 250
    putKmers(t, repeat, k, 3000);     // deep, but its pairs' other mate is at 50
    putKmers(t, plasmid, k, 5000);
    const double peak = 50;

    auto load = [&]() {
        ts::Library pl; pl.r1 = dir + "/r1.fa"; pl.r2 = dir + "/r2.fa";
        ts::Library sl; sl.r1 = dir + "/s.fa";
        ts::SequenceStore r;
        std::string error;
        check(r.load({pl, sl}, 2, error), "load fixture " + error);
        return r;
    };
    {   // medians: thread-count independent, and as built
        ts::SequenceStore r = load();
        check(r.pairedReads() == 1400 && r.size() == 1450, "fixture shape");
        const std::vector<float> m1 = ts::deepNormMedians(r, t, k, 1);
        const std::vector<float> m3 = ts::deepNormMedians(r, t, k, 3);
        check(m1 == m3, "medians do not depend on the thread count");
        check(m1[0] == 5000.0f && m1[1] == 5000.0f && m1[600] == 50.0f && m1[1000] == 3000.0f &&
              m1[1001] == 50.0f && m1[1400] == 5000.0f, "medians");
    }
    {   // off: nothing runs, nothing is masked
        ts::SequenceStore r = load();
        const ts::DeepNormStats st = ts::deepNormApply(r, t, k, 2, peak, ts::DeepNormConfig());
        check(!st.ran && st.candidates() == 0 && st.maskedReads() == 0, "off: no work");
        bool all = true;
        for (size_t i = 0; i < r.size(); ++i) all = all && untouched(r, i);
        check(all, "off: every read untouched");
        ts::DeepNormConfig on; on.sel = 30;
        check(!ts::deepNormApply(r, t, k, 2, 0.0, on).ran, "no peak: no work");
    }
    for (int rule = 0; rule < 2; ++rule) {
        ts::SequenceStore r = load();
        ts::DeepNormConfig c; c.sel = 30; c.both = rule == 0;
        const ts::DeepNormStats st = ts::deepNormApply(r, t, k, 3, peak, c);
        const std::string tag = rule == 0 ? "dn7: " : "dn8: ";
        check(st.ran, tag + "ran");
        // dn7 selects the 300 plasmid pairs only; dn8 also the 200 repeat-flank pairs (the
        // flank mate, 50, is below 1/6 of the bar, 250 -- so not those either). Both select
        // the 50 single plasmid reads.
        check(st.selectedPairs == 300, tag + "selected pairs " + std::to_string(st.selectedPairs));
        check(st.selectedSingle == 50, tag + "selected singles");
        check(st.thinnedPairs > 250 && st.thinnedPairs < 300, tag + "most deep pairs thinned " + std::to_string(st.thinnedPairs));
        size_t masked = 0;
        for (size_t i = 0; i < r.size(); ++i) {
            if (fullyMasked(r, i)) { ++masked; continue; }
            check(untouched(r, i), tag + "a read is masked whole or not at all");
        }
        check(masked == st.maskedReads(), tag + "masked reads = 2 x thinned pairs + thinned singles");
        for (size_t i = 0; i < 1400; i += 2) check(fullyMasked(r, i) == fullyMasked(r, i + 1), tag + "mates masked together");
        for (size_t i = 600; i < 1400; ++i) check(untouched(r, i), tag + "chromosome and repeat-flank pairs untouched");
        // Each thinned pair is exactly the one whose draw is >= keep.
        for (size_t i = 0; i < 600; i += 2)
            check(fullyMasked(r, i) == !(drawOf(i / 2) < 2.0 * peak / 5000.0), tag + "pair verdict by its index");
    }
    {   // TESSERACT_DEEP_VISIBLE: the thinned reads are listed, hidden, and given back unchanged
        ts::SequenceStore plain = load(), kept = load(), before = load();
        ts::DeepNormConfig c; c.sel = 30; c.both = true;
        std::vector<uint32_t> held;
        const ts::DeepNormStats a = ts::deepNormApply(plain, t, k, 2, peak, c);
        const ts::DeepNormStats b = ts::deepNormApply(kept, t, k, 2, peak, c, &held);
        check(a.maskedReads() == b.maskedReads() && held.size() == b.maskedReads(), "held reads = thinned reads");
        // Marks from before (input N, corrector) and a base the corrector changed must survive.
        const uint32_t r = held.front();
        auto mark = [&](ts::SequenceStore& x) {
            x.setBase(r, 7, (x.baseAt(r, 7) + 1) & 3);
            x.maskRange(r, 0, 3); x.maskRange(r, 50, 51); x.maskRange(r, 90, x.length(r));
        };
        mark(kept); mark(before);
        auto equal = [&](const ts::SequenceStore& x, const ts::SequenceStore& y) {
            for (size_t i = 0; i < x.size(); ++i)
                for (uint32_t p = 0; p < x.length(i); ++p) if (x.baseAt(i, p) != y.baseAt(i, p)) return false;
            return true;
        };
        check(equal(kept, before), "listing alone hides nothing");
        ts::DeepHold hold;
        hold.hide(kept, held);
        check(hold.size() == held.size() && equal(kept, plain), "while hidden: exactly the reads thinning leaves");
        hold.release(kept);
        check(equal(kept, before), "after release: every read as it was, earlier marks included");
        check(hold.size() == 0, "nothing held any more");
        kept.maskRange(0, 0, 5);
        hold.release(kept);
        check(kept.baseAt(0, 0) < 0, "a second release does nothing");
        ts::SequenceStore none = load();
        ts::DeepHold empty;
        empty.hide(none, {}); empty.release(none);
        bool all = true;
        for (size_t i = 0; i < none.size(); ++i) all = all && untouched(none, i);
        check(all, "nothing thinned: nothing changes");
        // Two repeated ids, as a pair listed from both mates would give.
        hold.hide(before, {r, r}); hold.release(before);
        check(before.baseAt(r, 1) < 0 && before.baseAt(r, 10) >= 0 && before.baseAt(r, 50) < 0, "an id listed twice");
    }
    {   // the dn8 rule selects the repeat-flank pairs once the flank mate reaches 1/6 of the bar
        ts::KmerTable t2(200000);
        putKmers(t2, chrom, k, 300);      // flank now at 300 >= 250
        putKmers(t2, repeat, k, 3000);
        putKmers(t2, plasmid, k, 5000);
        ts::SequenceStore r7 = load(), r8 = load();
        ts::DeepNormConfig c7; c7.sel = 30; c7.both = true;
        ts::DeepNormConfig c8; c8.sel = 30;
        const ts::DeepNormStats s7 = ts::deepNormApply(r7, t2, k, 2, peak, c7);
        const ts::DeepNormStats s8 = ts::deepNormApply(r8, t2, k, 2, peak, c8);
        check(s7.selectedPairs == 300, "dn7 ignores repeat-flank pairs");
        check(s8.selectedPairs == 500, "dn8 selects repeat-flank pairs (" + std::to_string(s8.selectedPairs) + ")");
    }
    std::remove((dir + "/r1.fa").c_str());
    std::remove((dir + "/r2.fa").c_str());
    std::remove((dir + "/s.fa").c_str());
    rmdir(dir.c_str());
}

std::string printed(const ts::DeepNormConfig& c, const ts::DeepNormStats& s) {
    char* buf = nullptr;
    size_t len = 0;
    std::FILE* f = open_memstream(&buf, &len);
    ts::deepNormPrintCounts(f, c, s);
    std::fclose(f);
    std::string out(buf, len);
    std::free(buf);
    return out;
}

void counterLine() {
    check(printed(ts::DeepNormConfig(), ts::DeepNormStats()) ==
              "  [deep_norm_counts] enabled=0 ran=0 rule=off selected_pairs=0 thinned_pairs=0 "
              "selected_single=0 thinned_single=0 masked_reads=0\n",
          "idle counter line");
    ts::DeepNormConfig c; c.sel = 30; c.both = true;
    ts::DeepNormStats s; s.ran = true; s.selectedPairs = 7; s.thinnedPairs = 5; s.selectedSingle = 3; s.thinnedSingle = 2;
    check(printed(c, s) ==
              "  [deep_norm_counts] enabled=1 ran=1 rule=both selected_pairs=7 thinned_pairs=5 "
              "selected_single=3 thinned_single=2 masked_reads=12\n",
          "active counter line");
    c.both = false;
    check(printed(c, ts::DeepNormStats()).find("rule=mate:0.16666666666666666 ") != std::string::npos,
          "b3b6d41 rule named with its fraction");
}

void binomialTail() {
    // Enumeration in long double, by Pascal's recurrence on the distribution itself.
    for (double p : {0.25, 0.5, 0.9}) {
        std::vector<long double> f{1.0L};
        for (size_t n = 1; n <= 120; ++n) {
            std::vector<long double> g(n + 1, 0.0L);
            for (size_t x = 0; x < n; ++x) { g[x] += f[x] * (1.0L - p); g[x + 1] += f[x] * p; }
            f.swap(g);
            long double tail = 0;
            for (size_t x = n + 1; x-- > 0;) {
                tail += f[x];
                const double got = ts::binomialUpperTail(x, n, p);
                check(std::fabs(got - static_cast<double>(tail)) <= 1e-9 * std::max(1e-3, static_cast<double>(tail)),
                      "tail n=" + std::to_string(n) + " x=" + std::to_string(x));
            }
        }
    }
    check(ts::binomialUpperTail(0, 0, 0.25) == 1.0 && ts::binomialUpperTail(1, 0, 0.25) == 0.0, "tail of an empty sample");
    // Library-sized samples: the median of the distribution, and a share far above and far below.
    check(std::fabs(ts::binomialUpperTail(500000, 2000000, 0.25) - 0.5) < 0.002, "tail at the mean of two million");
    check(ts::binomialUpperTail(1369829, 1461256, 0.25) < 1e-300, "tail far above the mean");
    check(ts::binomialUpperTail(20000, 1461256, 0.25) > 1 - 1e-12, "tail far below the mean");
}

bool guardFires(size_t denominator, size_t fits) {
    ts::LibGuardStats s;
    s.enabled = true; s.pairs = denominator; s.inward = s.frObservations = fits;
    ts::libguard::decide(s);
    return s.fired;
}

void guardPairs() {
    const double bar = ts::libguard::kMinFrFit;
    // Nothing thinned, everything thinned, no pairs: today's denominator, whatever the fits.
    for (size_t fits : {size_t(0), size_t(300), size_t(1000)}) {
        const ts::GuardPairs g = ts::deepNormGuardPairs(1000, 0, fits, bar);
        check(g.denominator == 1000 && !g.proven, "nothing thinned: every pair counts");
    }
    check(ts::deepNormGuardPairs(1000, 1000, 0, bar).denominator == 1000, "all thinned: every pair counts");
    check(ts::deepNormGuardPairs(0, 0, 0, bar).denominator == 0, "no pairs");
    // Counts measured on two libraries with a 200 kb plasmid at 100x.
    check(guardFires(5752728, 1369829), "the rule in place refuses the sound library");
    const ts::GuardPairs e = ts::deepNormGuardPairs(5752728, 4291472, 1369829, bar);
    check(e.proven && e.denominator == 1461256 && !guardFires(e.denominator, 1369829), "the visible pairs release it");
    // Thin evidence: 3 of 4 visible pairs fit, and even 4 of 4, prove nothing; 5 of 5 do (0.25^5 < 1e-3).
    check(!ts::deepNormGuardPairs(100, 96, 3, bar).proven && !ts::deepNormGuardPairs(100, 96, 4, bar).proven, "four pairs prove nothing");
    check(ts::deepNormGuardPairs(100, 96, 4, bar).denominator == 100, "without proof every pair counts");
    check(ts::deepNormGuardPairs(100, 95, 5, bar).proven, "five of five reject a share of a quarter");
    // Exact size of the test: with the true share AT the bar a release happens with probability <= alpha.
    for (size_t n : {5, 20, 60, 120, 400, 2000}) {
        double worst = 0; bool seen = false, monotone = true;
        for (size_t x = 0; x <= n; ++x) {
            const bool p = ts::deepNormGuardPairs(10 * n, 9 * n, x, bar).proven;
            if (p && !seen) { seen = true; worst = ts::binomialUpperTail(x, n, bar); }
            monotone = monotone && (p || !seen);
        }
        check(seen && monotone && worst <= ts::kGuardPairsAlpha, "wrong release rate at n=" + std::to_string(n));
    }
    // The guard can be released, never set off.
    std::mt19937_64 rng(5);
    size_t released = 0;
    for (int i = 0; i < 20000; ++i) {
        const size_t pairs = 1 + rng() % 5000, held = rng() % (pairs + 1), fits = rng() % (pairs - held + 1);
        const bool was = guardFires(pairs, fits), now = guardFires(ts::deepNormGuardPairs(pairs, held, fits, bar).denominator, fits);
        check(was || !now, "a guard that was silent stays silent");
        released += was && !now;
    }
    check(released > 1000, "the comparison above saw releases");
    // A 4 % share of the genome on a plasmid at each level, thinned by the rule itself. Sound
    // library: 93 % of visible pairs fit. Unsound: 1 %, 10 % or 20 % do, as in the deep part.
    ts::DeepNormConfig c; c.sel = 30; c.both = true;
    const double peak = 55;
    for (double level : {0.3, 1.0, 10.0, 100.0}) {
        const size_t chrom = 40000, deep = static_cast<size_t>(1600 * level);
        const float m = static_cast<float>(level * peak);
        size_t held = 0;
        std::vector<char> visible(chrom + deep, 1);
        for (size_t u = 0; u < deep; ++u)
            if (ts::deepNormDecide(c, peak, m, m, true, chrom + u) == ts::DeepNormVerdict::Thin) { visible[chrom + u] = 0; ++held; }
        for (double share : {0.93, 0.20, 0.10, 0.01}) {
            size_t fits = 0;
            for (char v : visible) fits += v && static_cast<double>(rng() >> 11) / 9007199254740992.0 < share;
            const ts::GuardPairs g = ts::deepNormGuardPairs(chrom + deep, held, fits, bar);
            const bool was = guardFires(chrom + deep, fits), now = guardFires(g.denominator, fits);
            const std::string at = " at " + std::to_string(level) + "x, share " + std::to_string(share);
            check(now == (share < bar), "verdict" + at);
            if (level < 30) check(held == 0 && g.denominator == chrom + deep && now == was, "unchanged" + at);
            if (level == 100.0 && share > bar) check(was, "the rule in place refuses" + at);
        }
    }
}

// Two unrelated circular plasmids (4 and 6 kb) at `level` x a 30x chromosome, chimeric pairs at
// `rate`. Returns the groups under the thinned links alone, with every pair as grouping links (the
// fault) and with every pair for circles only (the rule).
struct Grouping { size_t thinLinks = 0, allLinks = 0; bool base = false, naive = false, rule = false; int circlesBase = 0, circlesRule = 0; size_t thinned = 0; };
Grouping twoPlasmids(double level, double rate, unsigned seed, double target = 2.0) {
    rng.seed(seed);
    const size_t len = 100, frag = 300;
    std::vector<std::string> g{randomSeq(60000), randomSeq(4000), randomSeq(6000)};
    std::vector<double> depth{30, 30 * level, 30 * level}, w;
    for (size_t i = 0; i < g.size(); ++i) w.push_back(depth[i] * static_cast<double>(g[i].size()));
    draws::discrete_distribution<size_t> pick(w.begin(), w.end());
    const size_t n = static_cast<size_t>((w[0] + w[1] + w[2]) / (2.0 * len));
    auto fragment = [&](size_t i) {
        const size_t p = rng() % (i ? g[i].size() : g[i].size() - frag);
        std::string f;
        for (size_t x = 0; x < frag; ++x) f.push_back(g[i][(p + x) % g[i].size()]);
        return rng() & 1 ? rc(f) : f;
    };
    char tmpl[] = "/tmp/deepgrp.XXXXXX";
    const std::string dir = mkdtemp(tmpl);
    {
        std::ofstream a(dir + "/1.fa"), b(dir + "/2.fa");
        for (size_t i = 0; i < n; ++i) {
            const std::string f = fragment(pick(rng));
            const bool chimera = static_cast<double>(rng()) / 4294967296.0 < rate;
            const std::string h = chimera ? fragment(pick(rng)) : f;
            a << ">" << i << "\n" << f.substr(0, len) << "\n";
            b << ">" << i << "\n" << rc(h).substr(0, len) << "\n";
        }
    }
    ts::SequenceStore st;
    ts::Library lib; lib.r1 = dir + "/1.fa"; lib.r2 = dir + "/2.fa";
    std::string err;
    check(st.load({lib}, 2, err), "two-plasmid library loads");
    std::remove(lib.r1.c_str()); std::remove(lib.r2.c_str()); rmdir(dir.c_str());
    ts::KmerTable trusted(200000);
    for (size_t i = 0; i < g.size(); ++i) putKmers(trusted, g[i], 21, static_cast<uint32_t>(depth[i] * 0.8));
    ts::DeepNormConfig c; c.sel = 30; c.both = true; c.target = target;
    std::vector<uint32_t> held;
    ts::deepNormApply(st, trusted, 21, 2, 24, c, &held);
    ts::InsertModel m;
    m.mean = 300; m.stddev = 10; m.observations = 100000; m.minPlausible = 200; m.maxPlausible = 400; m.usable = true;
    ts::DeepHold hold;
    hold.hide(st, held);
    const ts::ContigEndLinks thin(g, st, m, 2);
    hold.release(st);
    const ts::ContigEndLinks all(g, st, m, 2);
    // Both deep plasmids end at about twice the chromosome after thinning, whatever they were.
    const std::vector<double> covs{30, 63, 66};
    const ts::OrganismModel none;
    Grouping r;
    r.thinned = held.size() / 2;
    r.thinLinks = thin.linkWeight(1, 2); r.allLinks = all.linkWeight(1, 2);
    auto one = [&](const ts::RepliconAssignment& a) { return a.calls[1].group > 0 && a.calls[1].group == a.calls[2].group; };
    auto circles = [&](const ts::RepliconAssignment& a) { return int(a.calls[1].circular) + int(a.calls[2].circular); };
    const auto base = ts::assignReplicons(g, covs, {}, none, &thin, false);
    const auto rule = ts::assignReplicons(g, covs, {}, none, &thin, false, &all);
    r.base = one(base); r.naive = one(ts::assignReplicons(g, covs, {}, none, &all, false)); r.rule = one(rule);
    r.circlesBase = circles(base); r.circlesRule = circles(rule);
    check(!rule.calls[0].circular, "the linear chromosome is no circle");
    return r;
}

void separatePlasmids() {
    int naive = 0;
    for (double level : {0.3, 1.0, 10.0, 100.0})
        for (double rate : {0.0, 1e-4, 1e-3})
            for (unsigned seed : {1u, 2u, 3u}) {
                const Grouping r = twoPlasmids(level, rate, seed);
                const std::string at = " at " + std::to_string(level) + "x, chimeric " + std::to_string(rate);
                check(!r.rule || r.base, "every pair adds no group" + at);
                check(!r.rule, "two separate plasmids are not one" + at + " (" + std::to_string(r.thinLinks) + " links seen, " + std::to_string(r.allLinks) + " in all)");
                check(r.circlesRule >= r.circlesBase, "no circle nomination is lost" + at);
                if (level < 30) check(r.thinned == 0 && r.circlesRule == r.circlesBase && r.thinLinks == r.allLinks, "nothing thinned, nothing changes" + at);
                if (level == 100.0) { check(r.thinned > 0 && r.circlesRule == 2, "both circles nominated" + at); naive += r.naive; }
            }
    // Thinned until the junction pairs fall under the floor, as in a small circle: only the hidden pairs
    // can still nominate it.
    for (unsigned seed : {1u, 2u, 3u}) {
        const Grouping r = twoPlasmids(100.0, 1e-3, seed, 0.02);
        check(r.circlesBase == 0 && r.circlesRule == 2 && !r.rule, "circles starved by thinning are nominated by every pair, and stay apart");
    }
    check(naive >= 3, "grouping by every pair would have joined them (" + std::to_string(naive) + " of 9)");
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    flags();
    decision();
    apply();
    counterLine();
    binomialTail();
    guardPairs();
    separatePlasmids();
    std::printf("test_deep_norm: %d checks passed\n", checks);
    return 0;
}
