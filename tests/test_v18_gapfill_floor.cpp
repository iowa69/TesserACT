// D1 (v1.8, TESSERACT_GAPFILL_LOCAL_FLOOR) and TESSERACT_GAPFILL_PROVE_TRUNCATED, both default
// off: the two gap-filler rules of package WP-R.
//
// D1. The abundance floor of the local graph is max(2, min(12, 0.12 x pool depth)). The cap at
//     12 makes it an absolute number on every pool deeper than 100x. With the flag the floor is
//     max(2, 0.12 x pool depth). Fixtures: one scaffold L + 60 N + R, reads tiled from the
//     genome L.gap.R ("main") and from a second allele of the gap ("alt", three substitutions);
//     the pool is made deep by other copies of the two flanks that lead elsewhere.
//       shallow   pool < 100x                      floor identical, closure identical
//       adds      main 70, alt 28, pool ~390x      release: both paths, 70 < 3 x 28, ambiguous,
//                                                  open.  D1 alone: floor ~46 drops alt, one path,
//                                                  closed -- but D1 is a second opinion (resolver-6)
//                                                  and never overrides the release refusal: open
//       refuses   main 20, alt  8, pool ~390x      release: floor 12 drops alt, closed.  D1: no
//                                                  path at ~46, the ladder steps to 3, both
//                                                  paths, 20 < 3 x 8, open
//     As first written the rule moved closures in BOTH directions. A closure now needs the
//     release floor to close it too, with the same fill, so D1 only ever refuses.
//
// PROVE_TRUNCATED. fix 9 (TESSERACT_FIX_GAPFILL_STRICT_BUDGET) withholds a closure whose search
//     the expansion budget stopped. With the flag the search is repeated at the dominance floor
//     floor(best weakest / 3) + 1, which only omits paths the best path dominates; a closure is
//     taken when THAT search completes with one path or a dominant one. Fixtures: the left
//     flank also leads into a tangle (four alleles at a site every 32 bases, 4^n paths) that
//     never reaches the right flank.
//       dominated tangle  arms 14, main 140   budget stop; proof floor 47 prunes the arms: closed
//       strong tangle     arms 70, main 140   proof search stops at the budget too: withheld
#include <cmath>

#include "gapfill.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;

namespace {

constexpr size_t kFlankLen = 1500, kGapLen = 60;

struct Genome {
    std::string L = dna(kFlankLen, 301), gap = dna(kGapLen, 302), R = dna(kFlankLen, 303);
    std::string alt;
    Genome() {
        alt = gap;
        for (size_t p : {size_t(28), size_t(30), size_t(32)}) alt[p] = alt[p] == 'A' ? 'C' : 'A';
    }
    std::string main() const { return L + gap + R; }
    std::string scaffold() const { return L + std::string(kGapLen, 'N') + R; }
};

void tile(std::vector<Pair>& out, const std::string& seq, size_t step) {
    for (size_t p = 0; p + 300 <= seq.size(); p += step) wpr::fragment(out, seq, p, 300);
}

struct Closed {
    std::vector<std::string> contigs;
    ts::GapFillStats st;
    std::string log;
    bool closedWith(const Genome& g) const { return contigs.size() == 1 && contigs[0] == g.main(); }
    bool open(const Genome& g) const { return contigs.size() == 1 && contigs[0] == g.scaffold(); }
};
Closed close(const Genome& g, const ts::SequenceStore& reads) {
    Closed c;
    c.contigs = {g.scaffold()};
    StderrCapture cap;
    cap.start();
    c.st = ts::closeGaps(c.contigs, reads, 2, 31, 300);
    ts::logGapFillCounters(c.st);
    c.log = cap.stop();
    return c;
}

// The pool of the D1 fixtures: main and alt at the given steps, and `deep` tilings of two
// sequences that share only a flank with the scaffold (L then something else; something else
// then R), which is what a repeat next to a gap puts into the pool.
ts::SequenceStore d1Reads(const Genome& g, size_t mainStep, size_t altStep, bool deep, const std::string& tag) {
    std::vector<Pair> pairs;
    tile(pairs, g.main(), mainStep);
    if (altStep) tile(pairs, g.L.substr(kFlankLen - 400) + g.alt + g.R.substr(0, 400), altStep);
    if (deep) {
        std::string lx = dna(700, 311), yr = dna(700, 312);
        if (lx[0] == g.gap[0]) lx[0] = lx[0] == 'A' ? 'C' : 'A';
        if (yr.back() == g.gap.back()) yr.back() = yr.back() == 'A' ? 'C' : 'A';
        tile(pairs, g.L.substr(kFlankLen - 700) + lx, 1);
        tile(pairs, yr + g.R.substr(0, 700), 1);
    }
    return store(pairs, tag);
}

// The tangle of the PROVE fixtures: four alleles (A, C, G, T) at a site every 32 bases from
// base 100 on. With k = 31 one k-mer fits between two sites, so the alleles re-join after
// every site and the local graph holds 4^sites paths. Every pair has read 1 inside the left
// flank (which recruits it) and read 2 in the tangle; `mateStep` sets the depth of the arms.
ts::SequenceStore tangleReads(const Genome& g, size_t mateStep, const std::string& tag) {
    std::vector<Pair> pairs;
    tile(pairs, g.main(), 1);                       // main path: 140 per k-mer
    std::string base = dna(760, 321);
    if (base[0] == g.gap[0]) base[0] = base[0] == 'A' ? 'C' : 'A';
    for (int allele = 0; allele < 4; ++allele) {
        std::string t = base;
        for (size_t p = 100; p < t.size(); p += 32) t[p] = "ACGT"[allele];
        const std::string hap = g.L + t;
        size_t i = 0;
        for (size_t x = kFlankLen - 45; x + 100 <= hap.size(); x += mateStep, ++i)
            pairs.push_back({g.L.substr(kFlankLen - 260 + (i * 7) % 100, 100), rc(hap.substr(x, 100))});
    }
    return store(pairs, tag);
}

void pinLadderOnly() {
    // The 1.7.0 retries (anchor back-off on an unspanned gap, floor 1, the shorter word, the
    // overlap join) are pinned off so a gap's outcome is the floor ladder's alone.
    for (const char* f : {"TESSERACT_GAPFILL_BACKOFF_UNSPANNED", "TESSERACT_GAPFILL_FLOOR1",
                          "TESSERACT_GAPFILL_MULTIK", "TESSERACT_GAPFILL_OVERLAP"})
        setenv(f, "0", 1);
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    pinLadderOnly();
    const Genome g;

    // ---------------- D1 ----------------
    {   // shallow pool: the cap is not reached, the flag changes nothing
        const auto reads = d1Reads(g, 5, 0, false, "gf-shallow");
        setFlag("TESSERACT_GAPFILL_LOCAL_FLOOR", nullptr);
        const Closed off = close(g, reads);
        setFlag("TESSERACT_GAPFILL_LOCAL_FLOOR", "1");
        const Closed on = close(g, reads);
        std::printf("shallow: depth %.0f floor off %.0f on %.0f\n", off.st.meanLocalDepth, off.st.meanFloor, on.st.meanFloor);
        expect(off.st.meanLocalDepth < 100 && off.st.meanFloor == std::floor(0.12 * off.st.meanLocalDepth),
               "D1 shallow: below 100x the release floor is already 0.12 x depth");
        expect(on.st.meanFloor == off.st.meanFloor && on.contigs == off.contigs && off.closedWith(g),
               "D1 shallow: same floor, same closure");
        expect(lines(off.log, "[gapfill-localfloor]").empty() && lines(on.log, "[gapfill-localfloor]").size() == 1,
               "D1: the [gapfill-localfloor] line is printed only with the flag");
    }
    {   // a deep pool where the cap lets a minor allele make the gap ambiguous
        const auto reads = d1Reads(g, 2, 5, true, "gf-adds");
        setFlag("TESSERACT_GAPFILL_LOCAL_FLOOR", nullptr);
        const Closed off = close(g, reads);
        setFlag("TESSERACT_GAPFILL_LOCAL_FLOOR", "0");
        const Closed zero = close(g, reads);
        setFlag("TESSERACT_GAPFILL_LOCAL_FLOOR", "1");
        const Closed on = close(g, reads);
        std::printf("adds: depth %.0f floor off %.0f on %.0f; off closed=%zu ambiguous=%zu; on closed=%zu\n",
                    off.st.meanLocalDepth, off.st.meanFloor, on.st.meanFloor, off.st.gapsClosed, off.st.gapsAmbiguous,
                    on.st.gapsClosed);
        expect(off.st.meanLocalDepth > 100 && off.st.meanFloor == 12, "D1 adds: release floor is the cap, 12");
        expect(on.st.meanFloor == std::floor(0.12 * on.st.meanLocalDepth) && on.st.meanFloor > 28 && on.st.meanFloor < 70,
               "D1 adds: the flag's floor is 0.12 x depth, between the minor allele and the main path");
        expect(off.open(g) && off.st.gapsAmbiguous == 1, "D1 adds: release sees both alleles (70 < 3 x 28) and leaves the gap");
        expect(zero.contigs == off.contigs && zero.st.meanFloor == off.st.meanFloor, "D1: flag =0 is the unset path");
        // Resolver-6: D1 is a second opinion only. The local floor alone would drop the 7% allele
        // and close the gap with the main path, but the release floor kept both alleles
        // (ambiguous), and D1 must never turn that refusal into a closure.
        expect(on.open(g) && on.st.gapsClosed == 0, "D1 adds: the release floor sees both alleles, D1 cannot close it");
        expect(on.contigs == off.contigs, "D1 adds: the output is the release output");
    }
    {   // a deep pool where the gap's own path is thin
        const auto reads = d1Reads(g, 7, 17, true, "gf-refuses");
        setFlag("TESSERACT_GAPFILL_LOCAL_FLOOR", nullptr);
        const Closed off = close(g, reads);
        setFlag("TESSERACT_GAPFILL_LOCAL_FLOOR", "1");
        const Closed on = close(g, reads);
        std::printf("refuses: depth %.0f floor off %.0f on %.0f; off closed=%zu; on closed=%zu ambiguous=%zu\n",
                    off.st.meanLocalDepth, off.st.meanFloor, on.st.meanFloor, off.st.gapsClosed, on.st.gapsClosed,
                    on.st.gapsAmbiguous);
        expect(off.st.meanFloor == 12 && on.st.meanFloor > 20, "D1 refuses: floor 12 against 0.12 x depth above the main path's 20");
        expect(off.closedWith(g), "D1 refuses: release closes on the only path above 12");
        expect(on.open(g) && on.st.gapsAmbiguous == 1,
               "D1 refuses: a path at 5% of the pool depth is weighed against its 2% rival (20 < 3 x 8) and withheld");
    }
    setFlag("TESSERACT_GAPFILL_LOCAL_FLOOR", nullptr);

    // ---------------- PROVE_TRUNCATED ----------------
    auto run = [&](const ts::SequenceStore& reads, const char* strict, const char* prove) {
        setFlag("TESSERACT_FIX_GAPFILL_STRICT_BUDGET", strict);
        setFlag("TESSERACT_GAPFILL_PROVE_TRUNCATED", prove);
        return close(g, reads);
    };
    auto proveField = [](const Closed& c, const char* key) {
        const auto l = lines(c.log, "[gapfill-prove]");
        return l.size() == 1 ? field(l[0], key) : -1;
    };
    {
        const auto reads = tangleReads(g, 5, "gf-tangle");
        const Closed loose = run(reads, "0", nullptr), looseProve = run(reads, "0", "1");
        const Closed strict = run(reads, "1", nullptr), strictZero = run(reads, "1", "0"), proven = run(reads, "1", "1");
        std::printf("dominated tangle: truncated=%zu; loose closed=%zu; strict refused=%zu; proven closed=%zu (tried=%lld)\n",
                    strict.st.gapsTruncated, loose.st.gapsClosed, strict.st.gapsTruncatedRefused, proven.st.gapsClosed,
                    proveField(proven, "tried"));
        expect(loose.st.gapsTruncated == 1 && loose.st.gapsTruncatedAccepted == 1 && loose.closedWith(g),
               "prove: fixture -- the release search stops at the budget and the closure is taken (non-strict)");
        expect(looseProve.contigs == loose.contigs && proveField(looseProve, "tried") == 0,
               "prove: without the strict budget the flag has nothing to prove");
        expect(strict.open(g) && strict.st.gapsTruncatedRefused == 1, "prove: fix 9 withholds the truncated closure");
        expect(lines(strict.log, "[gapfill-prove]").empty(), "prove: no [gapfill-prove] line without the flag");
        expect(strictZero.contigs == strict.contigs && strictZero.st.gapsTruncatedRefused == 1 &&
               lines(strictZero.log, "[gapfill-prove]").empty(), "prove: flag =0 is the unset path");
        expect(proven.closedWith(g) && proven.st.gapsClosed == 1 && proven.st.gapsTruncatedRefused == 0,
               "prove: the search at the dominance floor completes with one path -- closed, with the true sequence");
        expect(proveField(proven, "tried") == 1 && proveField(proven, "closed") == 1, "prove: counted once tried, once closed");
    }
    {
        const auto reads = tangleReads(g, 1, "gf-tangle-strong");
        const Closed strict = run(reads, "1", nullptr), proven = run(reads, "1", "1");
        std::printf("strong tangle: strict refused=%zu; prove refused=%zu (tried=%lld closed=%lld)\n",
                    strict.st.gapsTruncatedRefused, proven.st.gapsTruncatedRefused, proveField(proven, "tried"),
                    proveField(proven, "closed"));
        expect(strict.open(g) && strict.st.gapsTruncatedRefused == 1, "prove (strong tangle): fix 9 withholds the closure");
        expect(proven.open(g) && proven.st.gapsTruncatedRefused == 1,
               "prove (strong tangle): arms above the dominance floor -- the proof search is stopped too, still withheld");
        expect(proveField(proven, "tried") == 1 && proveField(proven, "closed") == 0, "prove (strong tangle): tried, not closed");
    }
    setFlag("TESSERACT_FIX_GAPFILL_STRICT_BUDGET", nullptr);
    setFlag("TESSERACT_GAPFILL_PROVE_TRUNCATED", nullptr);
    return finish("test_v18_gapfill_floor (D1, PROVE_TRUNCATED)");
}
