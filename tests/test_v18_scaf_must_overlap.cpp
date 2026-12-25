// WP-R part B, TESSERACT_SPADES_SCAF_MUST_OVERLAP (the port specification 5.14, default off).
//
// A scaffold join is written as a run of Ns. When the pairs put the two flanks more than three
// standard errors into each other the N-run is the wrong claim: the join is kept only when the
// flank sequences really share an overlap the estimate does not contradict, refused otherwise.
// Predicate tests on the port specification numbers (estimate -300 at sigma 50 without an overlap is
// refused, -20 is kept), then the resolver on three unitig pairs with no graph link (k = 31):
//   gap +60     the pairs say the flanks are 60 bases apart       joined with and without the rule
//   overlap 50  the pairs say they overlap by 50, sequences don't release joins (as Ns), rule refuses
//   overlap 50, and the last 30 bases of P ARE the first 30 of Q  rule keeps the join (verified)
#include "resolve_evidence.h"
#include "test_env.h"
#include "test_v18_wpr_fixtures.h"

using namespace v3r;

namespace {

struct Fixture {
    std::string p, q;
    ts::UnitigGraph graph;
    std::vector<Pair> pairs;
    // `gap` > 0: bases between P's end and Q's start; < 0: the pairs overlap them by -gap bases.
    // `share`: P's last `share` bases are Q's first `share` (a verifiable overlap).
    Fixture(int gap, size_t share, size_t n = 9) {
        p = dna(3000, 501);
        q = dna(3000, 502);
        if (share) q.replace(0, share, p.substr(p.size() - share));
        graph.setK(31);
        for (const std::string* seq : {&p, &q}) {
            ts::Unitig u;
            u.seq = *seq;
            u.coverage = 40.0;
            graph.nodes.push_back(u);
            wpr::within(pairs, *seq, 3);   // >= 1000 same-unitig pairs: the insert model needs them
        }
        const std::string hap = gap >= 0 ? p + dna(static_cast<size_t>(gap), 503) + q
                                         : p.substr(0, p.size() + gap) + q;   // gap < 0: P's last -gap bases are not in the fragment
        for (size_t i = 0; i < n; ++i) wpr::fragment(pairs, hap, p.size() - 130 - i + (gap < 0 ? gap : 0), 300);
    }
};

wpr::Run run(const Fixture& fx, const ts::SequenceStore& reads, const char* flag) {
    setFlag("TESSERACT_SPADES_SCAF_MUST_OVERLAP", flag);
    return wpr::resolve(fx.graph, reads, 2.0, true);
}
long long field(const wpr::Run& r, const char* key) {
    const auto l = lines(r.log, "[scaf-must-overlap]");
    return l.size() == 1 ? ::field(l[0], key) : -1;
}

}  // namespace

int main() {
    testenv::clearTesseractEnv();
    wpr::resolverBaseline();

    using ts::detail::overlapVerifiesEstimate;
    using ts::detail::scaffoldMustOverlap;
    expect(scaffoldMustOverlap(-300, 50) && !scaffoldMustOverlap(-20, 50), "predicate: -300 at sigma 50 must overlap, -20 need not");
    expect(!scaffoldMustOverlap(-150, 50) && scaffoldMustOverlap(-150.5, 50), "predicate: the line is exactly -3 sigma");
    expect(scaffoldMustOverlap(-1, 0) && !scaffoldMustOverlap(0, 0) && !scaffoldMustOverlap(30, 0), "predicate: with no uncertainty any overlap claim must be verified");
    expect(overlapVerifiesEstimate(30, -40, 12) && !overlapVerifiesEstimate(3, -3, 12) && !overlapVerifiesEstimate(0, -50, 12),
           "predicate: a verified overlap is at least 4 bases");
    expect(!overlapVerifiesEstimate(30, -300, 50 / 3.0 * 0 + 10) && overlapVerifiesEstimate(30, -300, 100),
           "predicate: the estimate must not contradict the overlap (3 sigma + 20)");
    expect(ts::detail::longestFlankOverlap(std::string("AAACGTACGT"), std::string("ACGTACGTTT"), 30) == 8, "longestFlankOverlap: ACGTACGT");
    expect(ts::detail::longestFlankOverlap(std::string("AAAC"), std::string("GTTT"), 30) == 0, "longestFlankOverlap: none");
    expect(ts::detail::longestFlankOverlap(std::string("GGGACG"), std::string("ACGTTT"), 3) == 3 && ts::detail::longestFlankOverlap(std::string("GGGACG"), std::string("ACGTTT"), 2) == 0, "longestFlankOverlap: capped at the maximum");

    {   // gap +60: the rule has nothing to say
        const Fixture fx(60, 0);
        expect(fx.graph.validate().empty(), "fixture valid");
        const auto reads = store(fx.pairs, "mo-gap");
        const wpr::Run off = run(fx, reads, nullptr), zero = run(fx, reads, "0"), on = run(fx, reads, "1");
        expect(off.stats.scaffoldJoins == 1, "gap +60: the release scaffolds P to Q");
        expect(off.contigs == zero.contigs && off.log == zero.log, "gap +60: flag =0 is the unset path");
        expect(on.contigs == off.contigs && field(on, "refused") == 0 && field(on, "keptNoOverlapClaimed") == 1, "gap +60: the rule keeps it, no overlap claimed");
        expect(lines(off.log, "[scaf-must-overlap]").empty(), "release prints no [scaf-must-overlap] line");
    }
    {   // overlap by 50 bases that the sequences do not share
        const Fixture fx(-50, 0);
        const auto reads = store(fx.pairs, "mo-ov");
        const wpr::Run off = run(fx, reads, nullptr), on = run(fx, reads, "1");
        std::printf("overlap 50, unverified: release joins=%zu rule joins=%zu %s\n", off.stats.scaffoldJoins, on.stats.scaffoldJoins,
                    lines(on.log, "[scaf-must-overlap]").empty() ? "" : lines(on.log, "[scaf-must-overlap]")[0].c_str());
        expect(off.stats.scaffoldJoins == 1, "overlap 50: the release writes the join as Ns");
        expect(on.stats.scaffoldJoins == 0 && field(on, "refused") == 1, "overlap 50, no shared bases: refused");
        expect(on.contigs.size() == off.contigs.size() + 1, "overlap 50: one contig more, no other change");
    }
    {   // the same estimate, and the flanks do share 30 bases
        const Fixture fx(-50, 30);
        const auto reads = store(fx.pairs, "mo-ver");
        const wpr::Run off = run(fx, reads, nullptr), on = run(fx, reads, "1");
        std::printf("overlap 50, verified: release joins=%zu rule joins=%zu %s\n", off.stats.scaffoldJoins, on.stats.scaffoldJoins,
                    lines(on.log, "[scaf-must-overlap]").empty() ? "" : lines(on.log, "[scaf-must-overlap]")[0].c_str());
        expect(off.stats.scaffoldJoins == 1 && on.stats.scaffoldJoins == 1 && on.contigs == off.contigs && field(on, "keptVerifiedOverlap") == 1,
               "overlap 50, 30 shared bases: kept, output unchanged");
    }
    {   // the ledger names the refusal
        const Fixture fx(-50, 0);
        const auto reads = store(fx.pairs, "mo-led");
        const auto rows = wpr::withLedger("mo", [&] { run(fx, reads, "1"); });
        size_t refusals = 0;
        for (const auto& r : wpr::joinRows(rows, "scaffold", "refuse"))
            if (r.reason() == "must_overlap_no_verified_overlap") ++refusals;
        expect(refusals == 2, "ledger: one refuse row per port with reason must_overlap_no_verified_overlap");
    }
    setFlag("TESSERACT_SPADES_SCAF_MUST_OVERLAP", nullptr);
    return finish("test_v18_scaf_must_overlap (PORT 5.14)");
}
