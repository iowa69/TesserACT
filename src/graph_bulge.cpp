// TesserACT v1.8, package WP-G part B: path-aware bulge removal and the bubble guards.
//
//   flag (src/v18_flags.h, all default off)     what it switches                  here
//   TESSERACT_PATH_BULGE      G1   superbubble removal (understand/graph.md 4.3)  removePathBulges
//   TESSERACT_BUBBLE_GUARDS   F7 + R7 on every bubble rule                         bubbleGuard
//
// WHY A SUPERBUBBLE RULE. popBubbles walks two unbranched sides between a fork and a
// convergence. The error structures that survive in a GC-biased graph are nested: the error
// path itself forks (graph.md 4.3: true path 435 -> 706 -> 1031 -> 256, error path
// 435 -> 1374 -> {1656 -> 256 | 2155 -> 1031}; all three routes are 319 bp, and no unitig of
// the error structure is weak against a sibling that is not another unitig of the same
// structure). Seen as a whole it is a source end, a sink end and a small acyclic region
// between them, and a region-level comparison -- keep the widest path, drop what is far
// weaker than it -- decides it where every pairwise test cannot.
//
// THE DEFINITION. Vertices are (unitig, entry end). A source vertex s is a unitig end that
// forks. The region is found with the standard superbubble search (a vertex is expanded once
// all its predecessors have been; the region closes when exactly one vertex is left waiting):
// at most 30 unitigs inside, no tip (every inner unitig continues), no cycle, no unitig
// visited twice (a hairpin stops the search). The region is accepted when every source-to-sink
// path has about the same length: within max(3 bp, 5%) of each other and at most maxLen long.
//
// THE DECISION. The kept path is the s-to-t path whose minimum unitig depth is largest. An
// inner unitig off that path is a candidate when its depth is at most `ratio` x that minimum.
// A candidate is kept when
//   - it lies on a path that is less than minIdentity identical to the kept path;
//   - it is an exit of a collapsed core (a unitig branching at both ends and above 1.3 x the
//     expected single-copy depth): the core's copies are what the fork separates;
//   - the bubble guards say so (TESSERACT_BUBBLE_GUARDS);
//   - removing it would leave another inner unitig without a link at one end (a dead end it
//     did not have). The unitig that would be stranded is not removed either, so the check
//     is repeated until nothing changes: a removal is made only if the graph around it is
//     left whole.
// Everything removed is a unitig of its own: no sequence is edited. The ledger gets one row
// per removal ("path_bulge") and one per refusal ("keep", with the reason).
#include "graph.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "ledger.h"
#include "selfcal.h"
#include "steady_sort.h"

namespace ts {

namespace {

constexpr size_t kMaxInner = 30;         // unitigs inside the region
constexpr double kStrongShare = 0.3;     // an entry is strong at this share of the strongest one
constexpr double kCoreFactor = 1.3;      // collapsed core: above this x expected depth

inline double quotientOrNA(double a, double b) { return b > 0 ? a / b : ledger::kNA; }
inline uint32_t vid(uint32_t node, int entry) { return node * 2u + static_cast<uint32_t>(entry); }
inline uint32_t vnode(uint32_t v) { return v >> 1; }
inline int ventry(uint32_t v) { return static_cast<int>(v & 1u); }

}  // namespace

// ---------------------------------------------------------------------------
// Guards
// ---------------------------------------------------------------------------

bool UnitigGraph::withinOneEdit(const std::string& a, const std::string& b) {
    if (a == b) return true;
    const size_t la = a.size(), lb = b.size();
    if ((la > lb ? la - lb : lb - la) > 1) return false;
    if (la == lb) {
        size_t mism = 0;
        for (size_t i = 0; i < la; ++i) {
            if (a[i] != b[i] && ++mism > 1) return false;
        }
        return true;
    }
    const std::string& s = la < lb ? a : b;
    const std::string& l = la < lb ? b : a;
    size_t i = 0;
    while (i < s.size() && s[i] == l[i]) ++i;
    return s.compare(i, std::string::npos, l, i + 1, std::string::npos) == 0;
}

BubbleGuardVerdict UnitigGraph::bubbleGuard(const BubbleGuardInput& in) const {
    BubbleGuardVerdict v;
    // The strong entries of one side: live, distinct, at least kStrongShare x the strongest.
    auto strong = [&](const std::vector<uint32_t>& flanks) {
        std::vector<double> covs;
        std::vector<uint32_t> seen;
        double top = 0;
        for (uint32_t f : flanks) {
            if (f >= nodes.size() || nodes[f].deleted) continue;
            if (std::find(seen.begin(), seen.end(), f) != seen.end()) continue;
            seen.push_back(f);
            top = std::max(top, nodes[f].coverage);
        }
        for (uint32_t f : seen) {
            if (nodes[f].coverage >= kStrongShare * top) covs.push_back(nodes[f].coverage);
        }
        return covs;
    };
    const std::vector<double> src = strong(in.srcFlanks);
    const std::vector<double> sink = strong(in.sinkFlanks);

    // R7: both arms carry at least 0.3 of the stronger one, and the stronger one sits at
    // least 1.3 x above the depth of the unitigs it hangs on: a region raised over its own
    // flanks is a repeat, and the two arms are its copies.
    double flankMin = std::numeric_limits<double>::infinity();
    for (double c : src) flankMin = std::min(flankMin, c);
    for (double c : sink) flankMin = std::min(flankMin, c);
    if (std::isfinite(flankMin) && in.winnerCov > 0 && (in.raisedOnly || in.loserCov >= 0.3 * in.winnerCov) &&
        in.winnerCov >= 1.3 * flankMin) {
        v.block = true;
        v.reason = "R7_copy_difference";
        return v;
    }
    if (!in.relativeOnly) return v;

    // F7(a): the relative branch is for a single edit; anything longer or more complex is a
    // difference the ratio cannot tell from a copy difference.
    if (in.needSingleEdit && !in.singleEdit) {
        v.block = true;
        v.reason = "F7_not_single_edit";
        return v;
    }
    // F7(b): two strong entries mean the region is entered from two places; the loser is
    // judged against the weaker entering flank, not against the winning arm alone.
    for (const std::vector<double>* side : {&src, &sink}) {
        if (side->size() < 2) continue;
        const double weaker = *std::min_element(side->begin(), side->end());
        if (in.loserCov > in.ratio * weaker) {
            v.block = true;
            v.reason = "F7_weaker_flank";
            return v;
        }
    }
    return v;
}

bool UnitigGraph::coreStaysBranching(uint32_t c, const std::vector<uint32_t>& removed) const {
    if (c >= nodes.size() || nodes[c].deleted) return false;
    for (int e = 0; e < 2; ++e) {
        size_t live = 0;
        for (const Link& l : nodes[c].ends[e]) {
            if (nodes[l.to].deleted) continue;
            if (std::find(removed.begin(), removed.end(), l.to) != removed.end()) continue;
            ++live;
        }
        if (live < 2) return false;
    }
    return true;
}

// ---------------------------------------------------------------------------
// G1: superbubbles
// ---------------------------------------------------------------------------

size_t UnitigGraph::removePathBulges(double ratio, size_t maxLen, double minIdentity,
                                     double expectedDepth, bool guards, PathBulgeStats* stats, double baseRatio) {
    PathBulgeStats ps;
    // v1.8 SC (TESSERACT_STRAND_BUBBLES): the candidates reach the error-class ratio, and each one's
    // class decides (selfcal.h decideArm); the caller passes a positive ratio when this is on.
    selfcal::Rung* const sc = (sc_ && sc_->bubbles()) ? sc_ : nullptr;
    if (sc) sc->setPass("removePathBulges");
    const double candRatio = sc ? std::max(ratio, sc->errCapNow()) : ratio;
    const double ownRatio = baseRatio < 0 ? ratio : baseRatio;
    if (!(ratio > 0) || k_ < 2) {
        if (stats) *stats = ps;
        return 0;
    }
    const size_t ov = static_cast<size_t>(k_ - 1);
    const int band = static_cast<int>(std::max<size_t>(8, maxLen / 10));

    auto liveLinks = [&](uint32_t n, int end) {
        std::vector<Link> out;
        for (const Link& l : nodes[n].ends[end]) {
            if (!nodes[l.to].deleted) out.push_back(l);
        }
        return out;
    };
    auto succ = [&](uint32_t v) {
        std::vector<uint32_t> out;
        for (const Link& l : liveLinks(vnode(v), 1 - ventry(v))) out.push_back(vid(l.to, l.toEnd));
        ::steady::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        return out;
    };
    auto pred = [&](uint32_t v) {
        std::vector<uint32_t> out;
        for (const Link& l : liveLinks(vnode(v), ventry(v))) out.push_back(vid(l.to, 1 - l.toEnd));
        ::steady::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        return out;
    };
    auto weightOf = [&](uint32_t node) {   // what the unitig adds to a path
        const size_t n = nodes[node].seq.size();
        return n > ov ? n - ov : size_t(1);
    };
    auto isCore = [&](uint32_t n) {
        const Unitig& U = nodes[n];
        return !U.deleted && U.ends[0].size() >= 2 && U.ends[1].size() >= 2 &&
               expectedDepth > 0 && U.coverage >= kCoreFactor * expectedDepth;
    };
    auto pathSeq = [&](const std::vector<uint32_t>& vs) {
        std::string seq;
        for (uint32_t v : vs) {
            const std::string s = oriented(vnode(v), ventry(v));
            if (seq.empty()) seq = s;
            else seq += s.substr(std::min(ov, s.size()));
        }
        return seq;
    };

    for (uint32_t u = 0; u < nodes.size(); ++u) {
        for (int exitEnd = 0; exitEnd < 2; ++exitEnd) {
            if (nodes[u].deleted) break;
            if (liveLinks(u, exitEnd).size() < 2) continue;
            ++ps.sources;
            const uint32_t s = vid(u, 1 - exitEnd);

            // ---- the region: standard superbubble search from s ----
            std::vector<uint32_t> order;             // visit order, topological
            std::unordered_set<uint32_t> visited, seen, nodeSeen;
            std::vector<uint32_t> stack{s};
            seen.insert(s);
            bool ok = false;
            uint32_t t = 0;
            while (!stack.empty()) {
                const uint32_t v = stack.back();
                stack.pop_back();
                if (order.size() >= kMaxInner + 1) break;   // s + 30 inner
                if (!nodeSeen.insert(vnode(v)).second) break;   // a unitig twice: hairpin
                visited.insert(v);
                order.push_back(v);
                const std::vector<uint32_t> ch = succ(v);
                if (ch.empty()) break;                           // a tip
                bool cyc = false;
                for (uint32_t w : ch) {
                    if (vnode(w) == vnode(s) || visited.count(w)) { cyc = true; break; }
                    seen.insert(w);
                    bool all = true;
                    for (uint32_t p : pred(w)) {
                        if (!visited.count(p)) { all = false; break; }
                    }
                    if (all) stack.push_back(w);
                }
                if (cyc) break;
                if (stack.size() == 1 && seen.size() == visited.size() + 1) {
                    t = stack.back();
                    ok = true;
                    break;
                }
            }
            if (!ok || nodeSeen.count(vnode(t)) || order.size() < 2 || order.size() - 1 > kMaxInner) continue;
            // no edge back from the sink to the source
            {
                bool back = false;
                for (uint32_t w : succ(t)) {
                    if (vnode(w) == vnode(s)) back = true;
                }
                if (back) continue;
            }
            const std::vector<uint32_t> inner(order.begin() + 1, order.end());
            std::unordered_map<uint32_t, size_t> pos;   // vertex -> index in `order`
            for (size_t i = 0; i < order.size(); ++i) pos[order[i]] = i;

            // ---- lengths over the DAG ----
            const size_t N = order.size();
            std::vector<size_t> loLen(N, std::numeric_limits<size_t>::max()), hiLen(N, 0);
            loLen[0] = hiLen[0] = 0;
            for (size_t i = 1; i < N; ++i) {
                for (uint32_t p : pred(order[i])) {
                    auto it = pos.find(p);
                    if (it == pos.end()) continue;
                    const size_t pi = it->second;
                    if (loLen[pi] == std::numeric_limits<size_t>::max()) continue;
                    loLen[i] = std::min(loLen[i], loLen[pi] + weightOf(vnode(order[i])));
                    hiLen[i] = std::max(hiLen[i], hiLen[pi] + weightOf(vnode(order[i])));
                }
            }
            size_t pathLo = std::numeric_limits<size_t>::max(), pathHi = 0;
            for (uint32_t p : pred(t)) {
                auto it = pos.find(p);
                if (it == pos.end()) continue;
                pathLo = std::min(pathLo, loLen[it->second]);
                pathHi = std::max(pathHi, hiLen[it->second]);
            }
            if (pathLo == std::numeric_limits<size_t>::max()) continue;
            const double tol = std::max(3.0, 0.05 * static_cast<double>(pathHi));
            if (static_cast<double>(pathHi - pathLo) > tol) continue;     // lengths differ: not one bubble
            if (ov + pathHi > maxLen) continue;
            ++ps.bubbles;

            // ---- the kept path: the largest minimum depth ----
            std::vector<double> width(N, -1.0);
            std::vector<int> from(N, -1);
            width[0] = std::numeric_limits<double>::infinity();
            for (size_t i = 1; i < N; ++i) {
                const double c = nodes[vnode(order[i])].coverage;
                for (uint32_t p : pred(order[i])) {
                    auto it = pos.find(p);
                    if (it == pos.end() || width[it->second] < 0) continue;
                    const double w = std::min(width[it->second], c);
                    if (w > width[i]) {
                        width[i] = w;
                        from[i] = static_cast<int>(it->second);
                    }
                }
            }
            double M = -1;
            int tFrom = -1;
            for (uint32_t p : pred(t)) {
                auto it = pos.find(p);
                if (it == pos.end() || width[it->second] < 0) continue;
                if (width[it->second] > M) {
                    M = width[it->second];
                    tFrom = static_cast<int>(it->second);
                }
            }
            if (tFrom < 0 || !(M > 0)) continue;
            std::vector<uint32_t> kept;   // vertices, s excluded, t excluded, source to sink order
            std::unordered_set<uint32_t> keptNodes;
            for (int i = tFrom; i > 0; i = from[static_cast<size_t>(i)]) {
                kept.push_back(order[static_cast<size_t>(i)]);
                keptNodes.insert(vnode(order[static_cast<size_t>(i)]));
            }
            std::reverse(kept.begin(), kept.end());
            // the way on from each vertex to the sink with the widest bottleneck, for the
            // paths through a candidate
            std::vector<double> back(N, -1.0);
            std::vector<int> next(N, -1);
            for (size_t i = N; i-- > 1;) {
                const double c = nodes[vnode(order[i])].coverage;
                double best = -1;
                int nx = -1;
                bool toT = false;
                for (uint32_t w : succ(order[i])) {
                    if (w == t) { toT = true; continue; }
                    auto it = pos.find(w);
                    if (it == pos.end() || back[it->second] < 0) continue;
                    if (back[it->second] > best) { best = back[it->second]; nx = static_cast<int>(it->second); }
                }
                if (toT) {
                    best = std::numeric_limits<double>::infinity();
                    nx = -1;
                }
                if (best >= 0) { back[i] = std::min(c, best); next[i] = nx; }
            }

            // ---- candidates ----
            std::set<uint32_t> remove;   // unitig ids
            std::unordered_map<uint32_t, int> entryOf;   // unitig -> the end its vertex is entered through
            for (uint32_t v : inner) {
                const uint32_t n = vnode(v);
                entryOf[n] = ventry(v);
                if (keptNodes.count(n)) continue;
                if (nodes[n].coverage <= candRatio * M) remove.insert(n);
            }
            if (remove.empty()) { ++ps.kept; continue; }

            auto refuse = [&](uint32_t n, const char* why) {
                ++ps.vetoed;
                ledgerRow("path_bulge", n, M, quotientOrNA(nodes[n].coverage, M), "keep", why);
            };
            // The strand verdict of each candidate, against the kept path.
            std::unordered_map<uint32_t, std::string> strandNote;
            std::set<uint32_t> bypass;   // error-class: may pass the collapsed-core veto
            if (sc) {
                std::vector<std::pair<uint32_t, int>> keptSteps;
                for (uint32_t v : kept) keptSteps.emplace_back(vnode(v), ventry(v));
                for (auto it = remove.begin(); it != remove.end();) {
                    const uint32_t n = *it;
                    const double r = nodes[n].coverage / M;
                    selfcal::Call call;
                    if (r > sc->cfg().floorRatio) {
                        const std::vector<std::pair<uint32_t, int>> arm{{n, entryOf[n]}};
                        call = sc->call(*this, arm, &keptSteps);
                    }
                    const selfcal::Verdict sv = sc->bubbleVerdict(call, r, false, r <= ownRatio, true, true);
                    strandNote[n] = std::string(sv.reason) + " " + call.note();
                    if (!sv.pop) {
                        refuse(n, strandNote[n].c_str());
                        it = remove.erase(it);
                        continue;
                    }
                    if (sv.coreBypass) bypass.insert(n);
                    ++it;
                }
                if (remove.empty()) continue;
            }

            // collapsed core: its exits stay
            for (auto it = remove.begin(); it != remove.end();) {
                bool core = false;
                bool coreStays = true;   // v1.8 SC: every core this unitig is an exit of keeps both ends branching without it
                for (int e = 0; e < 2; ++e) {
                    for (const Link& l : nodes[*it].ends[e]) {
                        if (!nodes[l.to].deleted && l.to != *it && isCore(l.to)) {
                            core = true;
                            if (!coreStaysBranching(l.to, std::vector<uint32_t>(remove.begin(), remove.end()))) coreStays = false;
                        }
                    }
                }
                if (core && sc && bypass.count(*it) && coreStays) {
                    ++sc->bubble.coreBypass;   // an error-class arm that cannot merge two copies: the veto stands down
                    ++it;
                } else if (core) {
                    if (sc) ++sc->bubble.coreVeto;
                    refuse(*it, "veto:exit_of_collapsed_core");
                    it = remove.erase(it);
                } else {
                    ++it;
                }
            }
            // identity of a path through the candidate against the kept path
            const std::string keptSeq = pathSeq(kept);
            for (auto it = remove.begin(); it != remove.end();) {
                const uint32_t n = *it;
                // the prefix (widest way from s) and the suffix (widest way to t) through n
                size_t idx = 0;
                for (size_t i = 1; i < N; ++i) {
                    if (vnode(order[i]) == n) { idx = i; break; }
                }
                std::vector<uint32_t> through;
                for (int i = static_cast<int>(idx); i > 0; i = from[static_cast<size_t>(i)]) {
                    through.push_back(order[static_cast<size_t>(i)]);
                }
                std::reverse(through.begin(), through.end());
                for (int i = next[idx]; i >= 0; i = next[static_cast<size_t>(i)]) {
                    through.push_back(order[static_cast<size_t>(i)]);
                }
                const std::string as = pathSeq(through);
                if (sequenceIdentity(as, keptSeq, band) < minIdentity) {
                    refuse(n, "veto:identity<min");
                    it = remove.erase(it);
                } else {
                    ++it;
                }
            }
            // the bubble guards
            if (guards) {
                BubbleGuardInput gi;
                gi.winnerCov = M;
                gi.ratio = ratio;
                gi.relativeOnly = true;
                gi.needSingleEdit = false;
                // At ratio < 0.3 every candidate is below the 0.3 x winner share, so R7 here
                // rests on the raised region alone.
                gi.raisedOnly = true;
                // graph-5: the flanks are the unitigs the region hangs on, s and t themselves; the
                // unitigs beyond them (pred(s), succ(t)) are outside the bubble and must not decide.
                gi.srcFlanks.push_back(vnode(s));
                gi.sinkFlanks.push_back(vnode(t));
                for (auto it = remove.begin(); it != remove.end();) {
                    gi.loserCov = nodes[*it].coverage;
                    const BubbleGuardVerdict gv = bubbleGuard(gi);
                    if (gv.block) { refuse(*it, gv.reason); it = remove.erase(it); }
                    else ++it;
                }
            }
            // no dead end: every unitig that stays keeps a link at each end it had one
            for (bool changed = true; changed && !remove.empty();) {
                changed = false;
                std::vector<uint32_t> region;
                for (uint32_t v : order) region.push_back(vnode(v));
                region.push_back(vnode(t));
                for (uint32_t n : region) {
                    if (remove.count(n)) continue;
                    for (int e = 0; e < 2; ++e) {
                        size_t liveBefore = 0, liveAfter = 0;
                        std::vector<uint32_t> doomedHere;
                        for (const Link& l : nodes[n].ends[e]) {
                            if (nodes[l.to].deleted) continue;
                            ++liveBefore;
                            if (remove.count(l.to)) doomedHere.push_back(l.to);
                            else ++liveAfter;
                        }
                        if (liveBefore > 0 && liveAfter == 0) {
                            for (uint32_t d : doomedHere) {
                                if (remove.erase(d)) {
                                    refuse(d, "veto:would_strand_neighbour");
                                    changed = true;
                                }
                            }
                        }
                    }
                }
            }
            if (remove.empty()) continue;

            for (uint32_t n : remove) {
                ledgerRow("path_bulge", n, M, quotientOrNA(nodes[n].coverage, M), "remove",
                          sc && strandNote.count(n) ? strandNote[n].c_str() : "cov<=ratio*kept_path_min");
                deleteNode(n);
                ++ps.removedNodes;
            }
        }
    }
    if (stats) *stats = ps;
    return ps.removedNodes;
}

}  // namespace ts
