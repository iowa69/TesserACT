// Shared helpers for the v1.8 SPAdes-port graph tests (tests/test_spades_*.cpp; package WP-G
// part A, review/v18/spades/PORT_SPEC.md 5.1-5.8). Header only: the Makefile builds
// tests/test_*.cpp, never this file on its own.
//
// The graphs are hand-built the way tests/test_v3_graph_simplify_stop.cpp builds them: random
// sequences that share real (k-1)-base overlaps, then validate(). Two things are added here:
//
//   linkAll()        links every pair of ends whose (k-1)-mers overlap exactly, which is what
//                    UnitigGraph::build() does. The links around a junction then form the
//                    complete block a real graph has, and no link can be forgotten or invented.
//   overlapError()   checks the other direction after an operation: every link still spells an
//                    exact (k-1) overlap of the two sequences. A merge that spliced the wrong
//                    strand or the wrong end would pass validate() and fail here.
#pragma once

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "counter.h"
#include "graph.h"
#include "kmer.h"

namespace sgf {

inline int& failures() { static int f = 0; return f; }
inline int& checks() { static int c = 0; return c; }
inline void expect(bool ok, const std::string& what) {
    ++checks();
    if (!ok) {
        ++failures();
        std::printf("  FAIL  %s\n", what.c_str());
    }
}
inline int finish(const char* name) {
    std::printf("%s: %s (%d checks, %d failure%s)\n", name, failures() ? "FAILED" : "ALL PASSED",
                checks(), failures(), failures() == 1 ? "" : "s");
    return failures() ? 1 : 0;
}

inline std::string rc(const std::string& s) { return ts::reverseComplement(s); }

// The (k-1)-mer that leaves unitig `s` through end `e`, read in the direction of travel.
inline std::string leaving(const std::string& s, int e, size_t K1) {
    return e == 1 ? s.substr(s.size() - K1) : rc(s.substr(0, K1));
}
// The (k-1)-mer met first when unitig `s` is entered through end `e`.
inline std::string entering(const std::string& s, int e, size_t K1) {
    return e == 0 ? s.substr(0, K1) : rc(s.substr(s.size() - K1));
}

struct Builder {
    int k;
    size_t K1;
    std::mt19937 rng;
    ts::UnitigGraph g;

    Builder(int kmer, unsigned seed) : k(kmer), K1(static_cast<size_t>(kmer - 1)), rng(seed) {
        g.setK(kmer);
    }
    std::string rnd(size_t n) {
        std::string s(n, 'A');
        for (char& c : s) c = "ACGT"[rng() & 3];
        return s;
    }
    // A base that differs from `c` (for the base at which two branches part).
    static char other(char c, int step = 1) {
        const std::string b = "ACGT";
        return b[(b.find(c) + static_cast<size_t>(step)) % 4];
    }
    std::string tail(const std::string& s) const { return s.substr(s.size() - K1); }
    std::string head(const std::string& s) const { return s.substr(0, K1); }
    uint32_t add(const std::string& seq, double cov) {
        ts::Unitig u;
        u.seq = seq;
        u.coverage = cov;
        g.nodes.push_back(u);
        return static_cast<uint32_t>(g.nodes.size() - 1);
    }
    // One link, by hand (for the graphs that must NOT be a complete block).
    void link(uint32_t u, int ue, uint32_t v, int ve) {
        const ts::Link a{v, static_cast<uint8_t>(ve)}, b{u, static_cast<uint8_t>(ue)};
        g.nodes[u].ends[ue].push_back(a);
        if (!(u == v && ue == ve)) g.nodes[v].ends[ve].push_back(b);
    }
    // Every exact (k-1) overlap between two unitig ends becomes a link, as in build().
    void linkAll() {
        const uint32_t n = static_cast<uint32_t>(g.nodes.size());
        for (uint32_t u = 0; u < n; ++u) {
            for (int ue = 0; ue < 2; ++ue) {
                const std::string out = leaving(g.nodes[u].seq, ue, K1);
                for (uint32_t v = 0; v < n; ++v) {
                    for (int ve = 0; ve < 2; ++ve) {
                        if (out != entering(g.nodes[v].seq, ve, K1)) continue;
                        const ts::Link l{v, static_cast<uint8_t>(ve)};
                        auto& lu = g.nodes[u].ends[ue];
                        bool have = false;
                        for (const ts::Link& x : lu) have = have || x == l;
                        if (!have) lu.push_back(l);
                    }
                }
            }
        }
    }
};

// Tips nested `levels` deep, for the passes that clip one level at a time. X forks into Y and
// a chain a1..an of one-k-mer unitigs at 5x; each a_i forks into a dead branch b_i (10x, 30
// bases) and a_(i+1); a_n forks into b_n and c (20x, 40 k-mers). b_i is a tip beside a_(i+1)
// only once the chain below it has merged up to c's coverage, so a pass that does not put
// merged unitigs back in its queue clips one level per round, deepest first. X and Y are 40x.
inline void addNestedTips(Builder& b, int levels) {
    const std::string X = b.rnd(600);
    b.add(X, 40);
    b.add(b.tail(X) + "A" + b.rnd(600), 40);
    std::string a = b.tail(X) + "C";
    b.add(a, 5);
    for (int i = 1; i <= levels; ++i) {
        const char next = "ACGT"[b.rng() & 3];
        b.add(b.tail(a) + Builder::other(next) + b.rnd(9), 10);          // b_i
        if (i < levels) {
            a = b.tail(a) + next;                                         // a_(i+1)
            b.add(a, 5);
        } else {
            b.add(b.tail(a) + next + b.rnd(39), 20);                      // c
        }
    }
    b.linkAll();
}

// "" when every link of every live unitig is an exact (k-1) overlap of the two sequences.
inline std::string overlapError(const ts::UnitigGraph& g) {
    const size_t K1 = static_cast<size_t>(g.k() - 1);
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        if (g.nodes[u].deleted) continue;
        if (g.nodes[u].seq.size() < K1 + 1) return "unitig " + std::to_string(u) + " is shorter than k";
        for (int e = 0; e < 2; ++e) {
            for (const ts::Link& l : g.nodes[u].ends[e]) {
                if (leaving(g.nodes[u].seq, e, K1) != entering(g.nodes[l.to].seq, l.toEnd, K1)) {
                    return "link " + std::to_string(u) + ":" + std::to_string(e) + " -> " +
                           std::to_string(l.to) + ":" + std::to_string(l.toEnd) + " is not a (k-1) overlap";
                }
            }
        }
    }
    return "";
}

// validate() and overlapError() together.
inline std::string broken(const ts::UnitigGraph& g) {
    const std::string v = g.validate();
    return v.empty() ? overlapError(g) : v;
}

// Pairs of ends that a compaction would merge: 0 on a compacted graph.
inline size_t mergeablePairs(const ts::UnitigGraph& g) {
    size_t n = 0;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        if (g.nodes[u].deleted) continue;
        for (int e = 0; e < 2; ++e) {
            if (g.nodes[u].ends[e].size() != 1) continue;
            const ts::Link l = g.nodes[u].ends[e][0];
            if (l.to == u) continue;
            if (g.nodes[l.to].ends[l.toEnd].size() == 1) ++n;
        }
    }
    return n / 2;
}

inline size_t live(const ts::UnitigGraph& g) { return g.liveCount(); }

// The live unitig spelling exactly `seq` (either strand), or -1.
inline long find(const ts::UnitigGraph& g, const std::string& seq) {
    const std::string r = rc(seq);
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        if (g.nodes[u].deleted) continue;
        if (g.nodes[u].seq == seq || g.nodes[u].seq == r) return static_cast<long>(u);
    }
    return -1;
}

// True when some live unitig contains `sub` on either strand.
inline bool contains(const ts::UnitigGraph& g, const std::string& sub) {
    const std::string r = rc(sub);
    for (const ts::Unitig& u : g.nodes) {
        if (u.deleted) continue;
        if (u.seq.find(sub) != std::string::npos || u.seq.find(r) != std::string::npos) return true;
    }
    return false;
}

// The live unitigs as sorted (canonical sequence, coverage) pairs: what two runs are compared by.
inline std::vector<std::pair<std::string, double>> snapshot(const ts::UnitigGraph& g) {
    std::vector<std::pair<std::string, double>> out;
    for (const ts::Unitig& u : g.nodes) {
        if (u.deleted) continue;
        const std::string r = rc(u.seq);
        out.emplace_back(u.seq < r ? u.seq : r, u.coverage);
    }
    std::sort(out.begin(), out.end());
    return out;
}

// Adds every k-mer of `s` to a solid table at multiplicity `count` (for build()-made graphs).
inline void addSeq(ts::KmerTable& t, const std::string& s, int k, uint32_t count) {
    if (s.size() < static_cast<size_t>(k)) return;
    ts::Kmer fwd = 0, rcK = 0;
    int valid = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        const int c = ts::baseCode(s[i]);
        if (c < 0) { valid = 0; continue; }
        fwd = ts::pushBack(fwd, c, k);
        rcK = ts::pushFrontRc(rcK, c, k);
        if (++valid < k) continue;
        const ts::Kmer canon = fwd < rcK ? fwd : rcK;
        const uint64_t sum = static_cast<uint64_t>(t.get(canon)) + count;
        t.put(canon, sum > 0xFFFFFFFFull ? 0xFFFFFFFFu : static_cast<uint32_t>(sum));
    }
}

}  // namespace sgf
