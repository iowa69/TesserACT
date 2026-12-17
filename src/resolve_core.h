// v1.8 WP-R part C: graph predicates for repeat cores that the resolver and its tests share
// (REGRESSION.md section 5 F1, F2, F5; misassembly_patterns.md section 11 R1, R8).
// Header only, no state. "o" is the orientation of UnitigGraph::exits(): the links beyond the
// end the unitig is left through when read in orientation o.
#pragma once

#include <algorithm>
#include <cstddef>
#include <vector>

#include "graph.h"
#include "linkage.h"

namespace ts {
namespace detail {

inline size_t liveLinks(const UnitigGraph& g, uint32_t u, int o) {
    size_t n = 0;
    for (const Link& l : g.exits(u, o)) if (!g.nodes[l.to].deleted) ++n;
    return n;
}

// F1/F2: a core by topology alone: short enough for a fragment to span and branching at both ends.
inline bool isTopoCore(const UnitigGraph& g, uint32_t u, double reach) {
    return !g.nodes[u].deleted && static_cast<double>(g.nodes[u].seq.size()) <= reach &&
           liveLinks(g, u, 0) >= 2 && liveLinks(g, u, 1) >= 2;
}

// F5(c): the unitig links to itself, or to a neighbour that links straight back to it.
inline bool hasLoopBack(const UnitigGraph& g, uint32_t u) {
    for (int o = 0; o < 2; ++o)
        for (const Link& l : g.exits(u, o)) {
            if (g.nodes[l.to].deleted) continue;
            if (l.to == u) return true;
            for (const Link& back : g.exits(l.to, UnitigGraph::enterOrient(l)))
                if (back.to == u && !g.nodes[back.to].deleted) return true;
        }
    return false;
}

// F5: why a core is not anchorable ("" when it is, or when it is no core): its own sequence
// (length - 2(k-1)) is shorter than the anchoring word; its depth is at least 1.3 x its
// strongest live neighbour; or it has a loop-back.
inline const char* lookthroughReason(const UnitigGraph& g, uint32_t u, int k, double reach) {
    if (!isTopoCore(g, u, reach)) return "";
    const double own = static_cast<double>(g.nodes[u].seq.size()) - 2.0 * (k - 1);
    if (own < LinkageCounter::kWord) return "short";
    double strongest = 0;
    for (int o = 0; o < 2; ++o)
        for (const Link& l : g.exits(u, o))
            if (!g.nodes[l.to].deleted) strongest = std::max(strongest, g.nodes[l.to].coverage);
    if (strongest > 0 && g.nodes[u].coverage >= 1.3 * strongest) return "deep";
    if (hasLoopBack(g, u)) return "loop";
    return "";
}

// R1: a collapsed core defined by its own arms. Both ends branch (>= 2 live links); on at least
// one side two arms each carry >= 0.25 x the core's depth and all arms together 0.6-1.4 x; the
// two strong arms come from different places (no shared far neighbour: the two arms of a
// bubble rejoin, the entries of a collapsed repeat do not; an arm that is a contig end has no
// far neighbour and shares none).
inline bool isArmCore(const UnitigGraph& g, uint32_t u, double reach) {
    if (!isTopoCore(g, u, reach)) return false;
    const double d = g.nodes[u].coverage;
    for (int o = 0; o < 2; ++o) {
        std::vector<double> depths;
        std::vector<std::vector<uint32_t>> far;   // far neighbours of each strong arm
        std::vector<uint32_t> seen;
        for (const Link& l : g.exits(u, o)) {
            if (g.nodes[l.to].deleted || l.to == u) continue;
            if (std::find(seen.begin(), seen.end(), l.to) != seen.end()) continue;
            seen.push_back(l.to);
            depths.push_back(g.nodes[l.to].coverage);
            if (g.nodes[l.to].coverage >= 0.25 * d) {
                std::vector<uint32_t> f;
                for (const Link& m : g.exits(l.to, UnitigGraph::enterOrient(l)))
                    if (!g.nodes[m.to].deleted && m.to != u) f.push_back(m.to);
                far.push_back(std::move(f));
            }
        }
        if (!linkage::armSideIsCore(depths, d)) continue;
        bool ok = far.size() >= 2;
        for (size_t a = 0; ok && a < far.size(); ++a) {
            for (size_t b = a + 1; ok && b < far.size(); ++b)
                for (const uint32_t x : far[a])
                    if (std::find(far[b].begin(), far[b].end(), x) != far[b].end()) { ok = false; break; }
        }
        if (ok) return true;
    }
    return false;
}

// R8: a segment x attached to the repeat `r` at both of its ends and nowhere else. A direct join
// across r that does not visit x deletes it. Returns the unitig id of such an x with depth
// >= minDepth that is not in `route`, or UINT32_MAX.
inline uint32_t skippedLoopSegment(const UnitigGraph& g, uint32_t r, double minDepth,
                                   const std::vector<uint32_t>& route) {
    for (int o = 0; o < 2; ++o)
        for (const Link& l : g.exits(r, o)) {
            const uint32_t x = l.to;
            if (x == r || g.nodes[x].deleted || g.nodes[x].coverage < minDepth) continue;
            if (std::find(route.begin(), route.end(), x) != route.end()) continue;
            bool onlyR[2] = {true, true};
            size_t live[2] = {0, 0};
            for (int e = 0; e < 2; ++e)
                for (const Link& m : g.exits(x, e)) {
                    if (g.nodes[m.to].deleted) continue;
                    ++live[e];
                    if (m.to != r) onlyR[e] = false;
                }
            if (live[0] >= 1 && live[1] >= 1 && onlyR[0] && onlyR[1]) return x;
        }
    return UINT32_MAX;
}

}  // namespace detail
}  // namespace ts
