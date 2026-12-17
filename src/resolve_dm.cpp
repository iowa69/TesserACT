// Resolver join decisions: the ledger row with its obj_key, and the decision-matrix audit of the
// same decision (v1.8, DECISION_MATRIX.md 3.2 / 3.3, class JOIN). Reads only; see src/dm_audit.h.
//
// Features filled from what a join row knows: src (pair / thread / lone / scaffold; route, prefix and
// linkage rows have none), support (the smaller of the two sides' pairs, else the one known), best
// (pairs from the join's side), second (the best rival's pairs; 0 when there is no rival), thr (reads
// threading it), mutual (1 for an accepted join, 0 for a refusal that says not_mutual), and PP / PA /
// AP / L when the join crossed a core and TESSERACT_LINKAGE_VETO measured the crossing. Not filled
// (NaN): core, from_core, pair_exp, n_cand, trunc, same_dest, route_unique, reach_ratio, chain_ok.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <string>

#include "dm_audit.h"
#include "ledger.h"
#include "resolve.h"
#include "seqio.h"

namespace ts {

namespace {

std::string tailOriented(const UnitigGraph& g, uint32_t u, int endLeaving, size_t n) {
    const std::string& s = g.nodes[u].seq;
    const std::string o = endLeaving == 1 ? s : reverseComplement(s);
    return o.size() > n ? o.substr(o.size() - n) : o;
}
std::string headOriented(const UnitigGraph& g, uint32_t u, int endEntering, size_t n) {
    const std::string& s = g.nodes[u].seq;
    const std::string o = endEntering == 0 ? s : reverseComplement(s);
    return o.size() > n ? o.substr(0, n) : o;
}

}  // namespace

void PairedResolver::ledgerJoin(std::string_view kind, long long fromNode, int fromEnd, long long toNode, int toEnd,
                                double pairsFrom, double pairsTo, long long bestRival, double rivalPairs,
                                long long threadReads, std::string_view perSourceSplit, std::string_view decision,
                                std::string_view reason, const JoinAuditExtra* extra) const {
    const size_t n = g_.nodes.size();
    const bool haveFrom = fromNode >= 0 && static_cast<size_t>(fromNode) < n && (fromEnd == 0 || fromEnd == 1);
    const bool haveTo = toNode >= 0 && static_cast<size_t>(toNode) < n && (toEnd == 0 || toEnd == 1);
    const uint64_t key = (haveFrom && haveTo)
        ? ledger::key::join(g_.nodes[static_cast<size_t>(fromNode)].seq, fromEnd, g_.nodes[static_cast<size_t>(toNode)].seq, toEnd, k_)
        : 0;
    ledger::join(k_, kind, fromNode, fromEnd, toNode, toEnd, pairsFrom, pairsTo, bestRival, rivalPairs, threadReads,
                 perSourceSplit, decision, reason, key);
    if (!dmaudit::on()) return;

    const double NA = dm::kNA;
    auto known = [](double v) { return std::isfinite(v) && v >= 0; };
    dm::Features f;
    if (kind == "pair" || kind == "fallback") f.src = 1;
    else if (kind == "thread") f.src = 2;
    else if (kind == "lone") f.src = 3;
    else if (kind == "scaffold") f.src = 4;
    if (known(pairsFrom) && known(pairsTo)) f.support = std::min(pairsFrom, pairsTo);
    else if (known(pairsFrom)) f.support = pairsFrom;
    if (known(pairsFrom)) f.best = pairsFrom;
    f.second = known(rivalPairs) ? rivalPairs : (bestRival < 0 ? 0.0 : NA);
    if (threadReads >= 0) f.thr = static_cast<double>(threadReads);
    if (decision == "accept") f.mutual = 1;
    else if (reason.find("not_mutual") != std::string_view::npos) f.mutual = 0;
    if (extra) { f.PP = extra->PP; f.PA = extra->PA; f.AP = extra->AP; f.L = extra->L; }

    dm::Context ctx;
    ctx.k = k_;
    ctx.obj = fromNode;
    ctx.other = toNode;
    ctx.fromEnd = fromEnd;
    ctx.toEnd = toEnd;
    ctx.objKey = key;
    ctx.actual = "join/" + std::string(kind) + ":" + std::string(decision);

    const double readLen = reads_.size() > 0 ? static_cast<double>(reads_.totalBases()) / static_cast<double>(reads_.size()) : 0.0;
    dm::Bounds b = dmaudit::boundsFor(static_cast<int>(readLen + 0.5), k_);
    b.tie = tieRatio_;
    if (insert_.usable) {
        b.i50 = insert_.mean;
        b.i95 = insert_.mean + 1.645 * insert_.stddev;
        b.i95_62 = b.i95 - 62.0;
    }
    dmaudit::decide(dm::Class::JOIN, f, static_cast<int>(readLen + 0.5), ctx,
                    [&]() {
                        dmaudit::ObjectSeq o;
                        if (haveFrom && haveTo) {
                            o.a = tailOriented(g_, static_cast<uint32_t>(fromNode), fromEnd, 150);
                            o.b = headOriented(g_, static_cast<uint32_t>(toNode), toEnd, 150);
                        }
                        return o;
                    }, &b);
}

// REP: one row per live unitig per resolver run, set against the repeat label the resolver used.
// Filled: len_bp, depth, s_exp (the single-copy depth of the unitig: the GC-aware fit when it
// converged, else the genome-wide median), d_rel, s_model (gc / peak), peak_ratio, n_entries and
// n_exits (live links at the start / end), both_branch, len_le_reach (the insert's upper bound),
// entry_min_frac and arm_sum_ratio (the entry depths over the core's depth). Not filled: none of the
// REP cells' features is NaN except entry_min_frac / arm_sum_ratio of an unlinked unitig.
void PairedResolver::auditRepeat(uint32_t u, bool repeat) const {
    if (!dmaudit::on() || medianCoverage_ <= 0) return;
    const Unitig& U = g_.nodes[u];
    if (U.deleted) return;
    const double s = repeatThresholdOf(u) / 1.6;   // kRepeatMultiplier (resolve.cpp)
    dm::Features f;
    f.len_bp = static_cast<double>(U.seq.size());
    f.len_k = U.seq.size() >= static_cast<size_t>(k_) ? static_cast<double>(U.seq.size() - static_cast<size_t>(k_) + 1) : 1.0;
    f.depth = U.coverage;
    f.s_exp = s;
    f.d_rel = s > 0 ? U.coverage / s : dm::kNA;
    f.s_model = gcModelApplied_ ? 1 : 3;
    f.peak_ratio = U.coverage / medianCoverage_;
    double entrySum[2] = {0, 0}, entryMin[2] = {1e300, 1e300};
    int live[2] = {0, 0};
    for (int e = 0; e < 2; ++e)
        for (const Link& l : U.ends[e]) {
            if (g_.nodes[l.to].deleted) continue;
            ++live[e];
            entrySum[e] += g_.nodes[l.to].coverage;
            entryMin[e] = std::min(entryMin[e], g_.nodes[l.to].coverage);
        }
    f.n_entries = live[0];
    f.n_exits = live[1];
    f.both_branch = (live[0] >= 2 && live[1] >= 2) ? 1.0 : 0.0;
    f.len_le_reach = f.len_bp <= (insert_.usable ? insert_.maxPlausible : 1000.0) ? 1.0 : 0.0;
    if (live[0] >= 2 && live[1] >= 2 && U.coverage > 0) {
        // the arms of a collapsed core sum to its depth: both sides, the weaker sum over the core
        const double sum = std::min(entrySum[0], entrySum[1]);
        f.arm_sum_ratio = sum / U.coverage;
        const int side = entrySum[0] <= entrySum[1] ? 0 : 1;
        f.entry_min_frac = entrySum[side] > 0 ? entryMin[side] / entrySum[side] : dm::kNA;
    }
    dm::Context ctx;
    ctx.k = k_;
    ctx.obj = u;
    ctx.lenBp = static_cast<long long>(U.seq.size());
    ctx.objKey = ledger::key::unitig(U.seq, k_);
    ctx.actual = repeat ? "isRepeat:repeat" : "isRepeat:unique";
    const double readLen = reads_.size() > 0 ? static_cast<double>(reads_.totalBases()) / static_cast<double>(reads_.size()) : 0.0;
    dm::Bounds b = dmaudit::boundsFor(static_cast<int>(readLen + 0.5), k_);
    dmaudit::decide(dm::Class::REP, f, static_cast<int>(readLen + 0.5), ctx, [&]() {
        return dmaudit::ObjectSeq{U.seq.size() > 2000 ? U.seq.substr((U.seq.size() - 2000) / 2, 2000) : U.seq, std::string()};
    }, &b);
}

}  // namespace ts
