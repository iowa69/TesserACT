// The decision-matrix audit of graph simplification (v1.8, DECISION_MATRIX.md 3.2 / 3.3).
//
// Every removal and every refusal of a graph rule already goes through UnitigGraph::ledgerRow
// (rule, unitig, competitor depth, ratio, decision, reason); with TESSERACT_DM=audit that row is
// also handed here. The feature vector is built from the graph AS IT STANDS (the call is made
// before deleteNode), nothing is written to it, and the engine's verdict is only recorded:
//
//   rule                         class   what is filled
//   tip, tip_multitrunk, tip_strand        TIP     len, topo (tip / dead end), n_sib, r, depth, sibling_depth, d_rel,
//                                                 dead_end_delta, degrees
//   bubble, bubble_strand, bubble_guard,   BULGE   len, topo=bulge, r_b (= r), ctx (single-unitig arms: the two
//   spades_bulge, path_bulge                       arms' depth over the depth of the flanking unitigs), d_rel,
//                                                 dead_end_delta, degrees
//   ec, ec_relative, ec_order*, ec_strand  CON     len, topo (connector / branch), r, r_lo / r_hi (all links of each
//                                                 end), d_rel, dead_end_delta, degrees
//   local_weak, isolated*                  ISO     len, topo (weak / isolated), nb_ratio (weak), circular (a
//                                                 self-link), final_rung (isolated_final), d_rel, dead_end_delta
//   every class: s_exp = the rung's genome-wide depth (s_model = peak: the GC-aware local expectation
//   is the resolver's), strand_* when the reason carries the self-calibration note (src/selfcal.h).
//   Not available at this point and left NaN: depth_ro, edits, identity, homopolymer, rl_lo / rl_hi,
//   subtree_ok, thr.
#include <cmath>
#include <cstring>
#include <limits>
#include <string>

#include "dm_audit.h"
#include "graph.h"
#include "ledger.h"

namespace ts {

void UnitigGraph::dmAuditGraph(const char* rule, uint32_t u, double competitorCov, double ratio,
                               const char* decision, const std::string& reason, uint64_t objKey) const {
    dm::Class cls;
    if (!dmaudit::classOfRule(rule, cls)) return;
    if (u >= nodes.size()) return;
    const Unitig& U = nodes[u];
    const double kNA = dm::kNA;
    const size_t len = U.seq.size();

    dm::Features f;
    f.len_bp = static_cast<double>(len);
    f.len_k = len >= static_cast<size_t>(k_) ? static_cast<double>(len - static_cast<size_t>(k_) + 1) : 1.0;
    f.depth = U.coverage;
    if (competitorCov >= 0 && std::isfinite(competitorCov)) f.sibling_depth = competitorCov;
    if (ledgerDepth_ > 0) {
        f.s_exp = ledgerDepth_;
        f.d_rel = U.coverage / ledgerDepth_;
        f.s_model = 3;   // sm_peak
    }
    f.in_deg = static_cast<double>(U.ends[0].size());
    f.out_deg = static_cast<double>(U.ends[1].size());
    f.dead_end_delta = static_cast<double>(deadEndChangeIfDeleted(u));
    const double rr = (std::isfinite(ratio) && ratio >= 0) ? ratio : kNA;

    // The junctions: per end, the strongest sibling over all links, and how many siblings there are.
    double bestAt[2] = {0, 0};
    int sibAt[2] = {0, 0};
    bool self = false;
    for (int e = 0; e < 2; ++e) {
        for (const Link& l : U.ends[e]) {
            if (l.to == u) { self = true; continue; }
            if (nodes[l.to].deleted) continue;
            for (const Link& s : nodes[l.to].ends[l.toEnd]) {
                if (s.to == u || nodes[s.to].deleted) continue;
                ++sibAt[e];
                bestAt[e] = std::max(bestAt[e], nodes[s.to].coverage);
            }
        }
    }
    const bool linked0 = !U.ends[0].empty(), linked1 = !U.ends[1].empty();
    f.circular = self ? 1.0 : 0.0;

    switch (cls) {
        case dm::Class::TIP: {
            const int att = linked0 ? 0 : 1;
            f.topo = sibAt[att] > 0 ? dm::topo::kTip : dm::topo::kDeadend;
            f.n_sib = sibAt[att];
            f.r = rr;
            break;
        }
        case dm::Class::BULGE: {
            f.topo = dm::topo::kBulge;
            f.r_b = rr;
            f.r = rr;
            // ctx: for an arm of one unitig, the depth of the region (this arm + the one it was judged against)
            // over the depth of the unitigs that flank it. Only when every neighbour is a flank, i.e. a
            // junction (>= 2 links on the facing end); a longer arm has arm unitigs as neighbours.
            if (f.sibling_depth == f.sibling_depth && linked0 && linked1) {
                double flank = 0;
                int n = 0;
                bool single = true;
                for (int e = 0; e < 2 && single; ++e)
                    for (const Link& l : U.ends[e]) {
                        if (nodes[l.to].deleted) continue;
                        if (nodes[l.to].ends[l.toEnd].size() < 2) { single = false; break; }
                        flank += nodes[l.to].coverage;
                        ++n;
                    }
                if (single && n > 0 && flank > 0) f.ctx = (U.coverage + f.sibling_depth) / (flank / n);
            }
            break;
        }
        case dm::Class::CON: {
            f.r = rr;
            const bool s0 = linked0 && sibAt[0] > 0 && bestAt[0] > 0;
            const bool s1 = linked1 && sibAt[1] > 0 && bestAt[1] > 0;
            if (s0 && s1) {
                const double a = U.coverage / bestAt[0], b = U.coverage / bestAt[1];
                f.r_lo = std::min(a, b);
                f.r_hi = std::max(a, b);
                f.topo = dm::topo::kConnector;
            } else if (s0 || s1) {
                f.topo = dm::topo::kBranch;   // r carries the one junction's ratio
                if (f.r != f.r) f.r = U.coverage / bestAt[s0 ? 0 : 1];
            } else {
                f.topo = (linked0 && linked1) ? dm::topo::kThrough : dm::topo::kDeadend;
            }
            f.n_sib = static_cast<double>(sibAt[0] + sibAt[1]);
            break;
        }
        case dm::Class::ISO: {
            if (!linked0 && !linked1) f.topo = dm::topo::kIsolated;
            else f.topo = dm::topo::kWeak;
            if (std::strcmp(rule, "local_weak") == 0) {
                f.topo = dm::topo::kWeak;
                f.nb_ratio = rr;
            }
            f.final_rung = std::strcmp(rule, "isolated_final") == 0 ? 1.0 : 0.0;
            break;
        }
        default: return;
    }
    dmaudit::strandFromReason(reason, f);

    dm::Context ctx;
    ctx.k = k_;
    ctx.round = ledgerRound_;
    ctx.obj = static_cast<long long>(u);
    ctx.lenBp = static_cast<long long>(len);
    ctx.objKey = objKey;
    ctx.finalRung = f.final_rung == 1.0;
    ctx.actual = std::string(rule) + ":" + decision;
    dmaudit::decide(cls, f, ledgerReadLen_, ctx, [&]() { return dmaudit::ObjectSeq{U.seq, std::string()}; });
}

}  // namespace ts
