// A1 (performance batch A): differential test of the gap-close nominator.
//
// nominateGapJoins scans every read pair against a k-mer index of the tip neighbourhoods at
// every rung. The A1 change runs that scan on all threads, rolls the probe k-mers in one 64-bit
// word and keeps the index in a flat table; it must not change a single nomination or counter.
//
// This file holds a VERBATIM copy of the function as released in v1.8.0b1 (commit ec5db5f,
// src/assembler.cpp lines 291-443; only its name differs) and compares it with the tree's
// nominateGapJoins on random graphs and read sets:
//   * repeats shared between tips, on both strands (ambiguous index k-mers);
//   * low-complexity and reverse-complement-palindromic sequence (an even probe k has
//     palindromic k-mers; an odd one, 31 included, cannot);
//   * N, IUPAC and lowercase bases in unitigs and reads, and bases masked after loading;
//   * reads and unitigs shorter than the probe k, single-end libraries behind the paired one;
//   * probe k of 31 mostly, plus even, small, 32, above 32 (the multiword path) and
//     degenerate values;
//   * TESSERACT_FIX_GAP_NOMINATOR=1 (the default since 1.4.0) and =0 (the legacy
//     first-writer index), and TESSERACT_GAP_ORIENTED=1 (the routed call);
//   * 1, 2, 7, 24 and 64 threads (on a case of a few pairs, more threads than there are blocks
//     to hand out) and a thread count of 0; the larger cases also -3 and 1000.
// It compares the nominated set, the voted count and every GapNominatorStats field.
//
// Two more parts, after the random cases:
//   * genome-scale cases (the generator of the A1 review supplement): a random genome with
//     repeats on both strands, cut into unitigs with breaks and bubbles, so the index holds
//     10^5 keys and more -- many doublings of the table and a filter of millions of bits;
//   * allocation failure: a std::bad_alloc inside the scan, on the calling thread or on a
//     worker thread, must reach the caller as that exception (as it did when the scan was one
//     loop) and must not end the process in std::terminate. This file replaces the global
//     operator new to inject the failure.
//
// The test compiles against both signatures: on a tree whose nominateGapJoins takes no thread
// count it compares the old code with its own copy (the harness check, run before the change).
//
//   test_gap_nominator_diff [--cases N] [--big PAIRS] [--genome BP] [--gpairs N] [--gcases N]
//                           [--alloc PAIRS] [--seed S] [--case I] [--verbose] [--tmp DIR]
//   test_gap_nominator_diff --bench PAIRS [--threads T] [--tmp DIR]      timing, not a test
// With no argument it runs 300 cases, one of 20,000 pairs, two genome-scale cases (300 kb,
// 30,000 pairs; probe k 31 and 33) and the allocation-failure sweep on two cases of 4,000 pairs
// (probe k 31, and a probe k above 32).
// --genome 0, --big 0 and --alloc 0 leave a part out. The A1 acceptance run was
// --cases 12000 --genome 2000000 --gpairs 200000 --gcases 6.
#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
#include <new>
#include <random>
#include <set>
#include <string>
#include <thread>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#include <fcntl.h>
#include <unistd.h>

#include "envflags.h"
#include "gap_evidence.h"
#include "graph.h"
#include "graph_fix_flags.h"
#include "kmer.h"
#include "seqio.h"
#include "test_env.h"

using namespace ts;

// ---- allocation-failure injection ---------------------------------------------------------------
// The global allocation functions, replaced so that the test can make one allocation fail: the
// n-th made by the calling thread, or the n-th made by all other threads together, counted from
// arm(). With `persist` every allocation after that one fails too, on every thread, as when
// memory really has run out. Only the throwing forms fail, so an injected failure is always a
// std::bad_alloc that the code under test has to let through. Off (the state outside the
// allocation-failure part) they are malloc and free behind one relaxed load.
namespace allocfail {
enum : int { kOff = 0, kCount = 1, kFail = 2 };
std::atomic<int> mode{kOff};
std::atomic<bool> onWorkers{false}, persist{false}, tripped{false};
std::atomic<long> failAt{0};
std::atomic<long> callerAllocs{0}, workerAllocs{0}, callerFailed{0}, workerFailed{0};
thread_local bool isCaller = false;   // set on the test's main thread only

bool fails() {
    const int m = mode.load(std::memory_order_relaxed);
    if (m == kOff) return false;
    const bool caller = isCaller;
    const long n = (caller ? callerAllocs : workerAllocs).fetch_add(1, std::memory_order_relaxed) + 1;
    if (m != kFail) return false;
    const bool hit = (persist.load(std::memory_order_relaxed) && tripped.load(std::memory_order_relaxed)) ||
                     (caller != onWorkers.load(std::memory_order_relaxed) &&
                      n == failAt.load(std::memory_order_relaxed));
    if (!hit) return false;
    tripped.store(true, std::memory_order_relaxed);
    (caller ? callerFailed : workerFailed).fetch_add(1, std::memory_order_relaxed);
    return true;
}
void reset(int m, bool workers, bool keepFailing, long n) {
    mode.store(kOff);
    onWorkers.store(workers);
    persist.store(keepFailing);
    failAt.store(n);
    tripped.store(false);
    callerAllocs.store(0); workerAllocs.store(0); callerFailed.store(0); workerFailed.store(0);
    mode.store(m);
}
void count() { reset(kCount, false, false, 0); }
void arm(bool workers, bool keepFailing, long n) { reset(kFail, workers, keepFailing, n); }
void disarm() { mode.store(kOff); }
void* get(std::size_t n) { return std::malloc(n ? n : 1); }
}  // namespace allocfail

// Not inlined: where the compiler can see through operator delete to free() but not through
// operator new to malloc(), GCC reports a mismatched pair (-Wmismatched-new-delete).
#if defined(__GNUC__) || defined(__clang__)
#define ALLOCFAIL_NOINLINE __attribute__((noinline))
#else
#define ALLOCFAIL_NOINLINE
#endif

ALLOCFAIL_NOINLINE void* operator new(std::size_t n) {
    void* p = allocfail::fails() ? nullptr : allocfail::get(n);
    if (!p) throw std::bad_alloc();
    return p;
}
ALLOCFAIL_NOINLINE void* operator new[](std::size_t n) {
    void* p = allocfail::fails() ? nullptr : allocfail::get(n);
    if (!p) throw std::bad_alloc();
    return p;
}
ALLOCFAIL_NOINLINE void* operator new(std::size_t n, const std::nothrow_t&) noexcept { return allocfail::get(n); }
ALLOCFAIL_NOINLINE void* operator new[](std::size_t n, const std::nothrow_t&) noexcept { return allocfail::get(n); }
ALLOCFAIL_NOINLINE void operator delete(void* p) noexcept { std::free(p); }
ALLOCFAIL_NOINLINE void operator delete[](void* p) noexcept { std::free(p); }
ALLOCFAIL_NOINLINE void operator delete(void* p, std::size_t) noexcept { std::free(p); }
ALLOCFAIL_NOINLINE void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
ALLOCFAIL_NOINLINE void operator delete(void* p, const std::nothrow_t&) noexcept { std::free(p); }
ALLOCFAIL_NOINLINE void operator delete[](void* p, const std::nothrow_t&) noexcept { std::free(p); }

namespace v180b1 {

// ---- BEGIN verbatim copy: src/assembler.cpp at v1.8.0b1 (ec5db5f), lines 291-443 ----
std::set<std::pair<uint64_t, uint64_t>> nominateGapJoinsOld(const UnitigGraph& g,
                                                         const SequenceStore& reads,
                                                         size_t maxDistToTip, int probeK,
                                                         uint32_t minVotes, size_t* votedOut,
                                                         GapNominatorStats* statsOut) {
    const int nomFix = fixflags::fixLevel("TESSERACT_FIX_GAP_NOMINATOR");
    GapNominatorStats localStats;
    GapNominatorStats& ns = statsOut ? *statsOut : localStats;
    ns = GapNominatorStats();
    ns.fix = nomFix;
    if (env::on("TESSERACT_GAP_ORIENTED", false)) {
        ns.oriented = 1;
        return nominateOrientedGapJoins(g, reads, maxDistToTip, probeK, minVotes, votedOut);
    }
    std::set<std::pair<uint64_t, uint64_t>> out;
    if (votedOut) *votedOut = 0;
    if (!reads.paired()) return out;

    const size_t n = g.nodes.size();
    const size_t ov = static_cast<size_t>(g.k() - 1);

    // Walk back from every dead end along non-branching paths, so a read sitting upstream
    // of a dead end still votes for it. This is SPAdes' OutTipMap.
    std::unordered_map<uint64_t, uint64_t> tipOf;
    for (uint32_t u = 0; u < n; ++u) {
        if (g.nodes[u].deleted) continue;
        for (int e = 0; e < 2; ++e) {
            if (!g.nodes[u].ends[e].empty()) continue;
            const uint64_t tip = (static_cast<uint64_t>(u) << 1) | static_cast<uint64_t>(e);
            ++ns.tips;
            // Oriented id (node << 1) | tip-facing end; the legacy path uses only the node.
            std::vector<std::pair<uint64_t, size_t>> stack{{tip, 0}};
            tipOf[tip] = tip;
            while (!stack.empty()) {
                const uint64_t curO = stack.back().first;
                const uint32_t cur = static_cast<uint32_t>(curO >> 1);
                const size_t dist = stack.back().second;
                stack.pop_back();
                const int back = nomFix ? 1 - static_cast<int>(curO & 1) : 1 - e;
                if (dist > maxDistToTip) continue;
                for (const Link& l : g.nodes[cur].ends[back]) {
                    if (g.nodes[l.to].deleted) continue;
                    // only follow a path that does not branch on the way to the tip
                    const int testEnd = nomFix ? static_cast<int>(l.toEnd)
                                               : 1 - static_cast<int>(l.toEnd);
                    if (g.nodes[l.to].ends[testEnd].size() != 1) continue;
                    const uint64_t oid =
                        (static_cast<uint64_t>(l.to) << 1) | static_cast<uint64_t>(l.toEnd);
                    if (!tipOf.emplace(oid, tip).second) continue;
                    const size_t add = g.nodes[l.to].seq.size() > ov
                                           ? g.nodes[l.to].seq.size() - ov : 0;
                    stack.push_back({oid, dist + add});
                }
            }
        }
    }
    ns.walked = tipOf.size();
    if (tipOf.size() < 2) return out;

    // A k-mer index over the tip neighbourhood only. A read that lands anywhere else is
    // invisible, which is how SPAdes restricts attention without a filtering pass.
    std::unordered_map<Kmer, uint64_t, KmerHasher> idx;
    // Fix: the value is a placement (node << 1) | canonical-is-reverse, indexed over the
    // neighbourhood nodes in node order; a k-mer seen at two placements is ambiguous.
    constexpr uint64_t kAmbiguous = UINT64_MAX - 1;
    if (nomFix) {
        std::vector<uint32_t> nodesSorted;
        nodesSorted.reserve(tipOf.size());
        for (const auto& kv : tipOf) nodesSorted.push_back(static_cast<uint32_t>(kv.first >> 1));
        std::sort(nodesSorted.begin(), nodesSorted.end());
        nodesSorted.erase(std::unique(nodesSorted.begin(), nodesSorted.end()), nodesSorted.end());
        for (uint32_t u : nodesSorted) {
            const std::string& seq = g.nodes[u].seq;
            if (static_cast<int>(seq.size()) < probeK) continue;
            Kmer fwd = 0, rc = 0;
            int valid = 0;
            for (size_t p = 0; p < seq.size(); ++p) {
                const int c = baseCode(seq[p]);
                if (c < 0) { valid = 0; fwd = 0; rc = 0; continue; }
                fwd = pushBack(fwd, c, probeK);
                rc = pushFrontRc(rc, c, probeK);
                if (++valid < probeK || fwd == rc) continue;
                const uint64_t val = (static_cast<uint64_t>(u) << 1) | (rc < fwd ? 1u : 0u);
                auto ins = idx.emplace(fwd < rc ? fwd : rc, val);
                if (!ins.second && ins.first->second != val && ins.first->second != kAmbiguous) {
                    ins.first->second = kAmbiguous;
                    ++ns.ambiguousKmers;
                }
            }
        }
    } else
    for (const auto& kv : tipOf) {
        const uint32_t u = static_cast<uint32_t>(kv.first >> 1);
        const std::string& seq = g.nodes[u].seq;
        if (static_cast<int>(seq.size()) < probeK) continue;
        Kmer fwd = 0, rc = 0;
        int valid = 0;
        for (size_t p = 0; p < seq.size(); ++p) {
            const int c = baseCode(seq[p]);
            if (c < 0) { valid = 0; fwd = 0; rc = 0; continue; }
            fwd = pushBack(fwd, c, probeK);
            rc = pushFrontRc(rc, c, probeK);
            if (++valid < probeK) continue;
            idx.emplace(fwd < rc ? fwd : rc, kv.second);   // first writer wins
        }
    }
    ns.indexedKmers = idx.size();
    if (idx.empty()) return out;

    size_t strandRejects = 0;
    auto tipForRead = [&](size_t r) -> uint64_t {
        const uint32_t len = reads.length(r);
        if (static_cast<int>(len) < probeK) return UINT64_MAX;
        Kmer fwd = 0, rc = 0;
        int valid = 0;
        for (uint32_t p = 0; p < len; ++p) {
            const int c = reads.baseAt(r, p);
            if (c < 0) { valid = 0; fwd = 0; rc = 0; continue; }
            fwd = pushBack(fwd, c, probeK);
            rc = pushFrontRc(rc, c, probeK);
            if (++valid < probeK) continue;
            auto it = idx.find(fwd < rc ? fwd : rc);
            if (it == idx.end()) continue;
            if (!nomFix) return it->second;
            if (it->second == kAmbiguous) continue;
            // The read runs toward the node's 3' end when it agrees with the stored strand;
            // it may vote only for a tip that end faces.
            const uint32_t node = static_cast<uint32_t>(it->second >> 1);
            const bool readReverse = ((rc < fwd) ? 1u : 0u) != (it->second & 1);
            auto t = tipOf.find((static_cast<uint64_t>(node) << 1) | (readReverse ? 0u : 1u));
            if (t == tipOf.end()) { ++strandRejects; return UINT64_MAX; }
            return t->second;
        }
        return UINT64_MAX;
    };

    std::map<std::pair<uint64_t, uint64_t>, uint32_t> votes;
    const size_t pairs = reads.pairCount();
    for (size_t p = 0; p < pairs; ++p) {
        const uint64_t a = tipForRead(p * 2);
        if (a == UINT64_MAX) continue;
        const uint64_t b = tipForRead(p * 2 + 1);
        if (b == UINT64_MAX || b == a) continue;
        if ((a >> 1) == (b >> 1)) continue;            // same unitig
        ++votes[{std::min(a, b), std::max(a, b)}];
    }
    for (const auto& kv : votes) {
        if (kv.second >= minVotes) out.insert(kv.first);
    }
    if (votedOut) *votedOut = votes.size();
    ns.strandRejects = strandRejects;
    return out;
}
// ---- END verbatim copy ----

}  // namespace v180b1

namespace {

using NomSet = std::set<std::pair<uint64_t, uint64_t>>;

// The tree's nominateGapJoins, with a thread count when its signature takes one.
template <class G, class R>
auto callTree(int, const G& g, const R& reads, size_t maxDist, int probeK, uint32_t minVotes,
              size_t* voted, GapNominatorStats* st, int threads)
    -> decltype(nominateGapJoins(g, reads, maxDist, probeK, minVotes, voted, st, threads)) {
    return nominateGapJoins(g, reads, maxDist, probeK, minVotes, voted, st, threads);
}
template <class G, class R>
NomSet callTree(long, const G& g, const R& reads, size_t maxDist, int probeK, uint32_t minVotes,
                size_t* voted, GapNominatorStats* st, int) {
    return nominateGapJoins(g, reads, maxDist, probeK, minVotes, voted, st);
}
template <class G, class = void>
struct TreeTakesThreads : std::false_type {};
template <class G>
struct TreeTakesThreads<
    G, std::void_t<decltype(nominateGapJoins(
           std::declval<const G&>(), std::declval<const SequenceStore&>(), size_t{0}, 0,
           uint32_t{0}, static_cast<size_t*>(nullptr), static_cast<GapNominatorStats*>(nullptr), 0))>>
    : std::true_type {};
constexpr bool kTreeTakesThreads = TreeTakesThreads<UnitigGraph>::value;

// Deterministic on every platform: no std:: distributions.
struct Rng {
    std::mt19937_64 e;
    explicit Rng(uint64_t s) : e(s) {}
    size_t below(size_t n) { return n ? static_cast<size_t>(e() % n) : 0; }
    size_t range(size_t lo, size_t hi) { return lo + below(hi - lo + 1); }   // inclusive
    bool chance(double p) { return static_cast<double>(e() >> 11) * (1.0 / 9007199254740992.0) < p; }
    template <class T, size_t N>
    T pick(const T (&a)[N]) { return a[below(N)]; }
};

std::string rndSeq(Rng& r, size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = "ACGT"[r.below(4)];
    return s;
}
// Reverse complement that keeps case and leaves every other character where it falls.
std::string rcAny(const std::string& s) {
    std::string out(s.rbegin(), s.rend());
    for (char& c : out) {
        switch (c) {
            case 'A': c = 'T'; break;  case 'C': c = 'G'; break;
            case 'G': c = 'C'; break;  case 'T': c = 'A'; break;
            case 'a': c = 't'; break;  case 'c': c = 'g'; break;
            case 'g': c = 'c'; break;  case 't': c = 'a'; break;
            default: break;
        }
    }
    return out;
}
std::string lowComplexity(Rng& r, size_t n) {
    static const char* const units[] = {"A", "T", "AT", "CG", "AC", "ACGT", "AAT", "GATC", "AATT", "GC"};
    const std::string u = r.pick(units);
    std::string s;
    while (s.size() < n) s += u;
    s.resize(n);
    return s;
}
// Equal to its own reverse complement: every even-length window centred on the middle is a
// palindromic k-mer.
std::string rcPalindrome(Rng& r, size_t n) {
    const std::string half = rndSeq(r, std::max<size_t>(1, n / 2));
    return half + rcAny(half);
}
std::string piece(Rng& r, const std::string& s, size_t maxLen) {
    if (s.empty()) return s;
    const size_t len = std::min(s.size(), std::max<size_t>(1, maxLen));
    return s.substr(r.below(s.size() - len + 1), len);
}
// Substitutions, invalid characters and lowercase runs. `invalid` is the alphabet of
// non-ACGT characters to scatter (reads must stay parseable FASTQ).
void addNoise(Rng& r, std::string& s, double pSub, double pInvalid, const char* invalid, double pLower) {
    const size_t nInv = std::strlen(invalid);
    for (char& c : s) {
        if (pSub > 0 && r.chance(pSub)) c = "ACGT"[r.below(4)];
        if (pInvalid > 0 && r.chance(pInvalid)) c = invalid[r.below(nInv)];
    }
    if (pLower > 0 && !s.empty() && r.chance(pLower)) {
        const size_t runs = r.range(1, 3);
        for (size_t i = 0; i < runs; ++i) {
            const size_t a = r.below(s.size()), b = std::min(s.size(), a + r.range(1, 60));
            for (size_t p = a; p < b; ++p)
                s[p] = static_cast<char>(std::tolower(static_cast<unsigned char>(s[p])));
        }
    }
}

struct Case {
    UnitigGraph g;
    std::vector<std::string> r1, r2, se;
    size_t maxDist = 5000;
    int probeK = 31;
    uint32_t minVotes = 2;
    bool oriented = false;                       // also run TESSERACT_GAP_ORIENTED=1
    struct Mask { size_t read; uint32_t from, to; };
    struct Set { size_t read; uint32_t pos; int code; };
    std::vector<Mask> masks;
    std::vector<Set> sets;
};

void addLink(UnitigGraph& g, uint32_t a, int ea, uint32_t b, int eb, bool symmetric) {
    g.nodes[a].ends[ea].push_back(Link{b, static_cast<uint8_t>(eb)});
    if (symmetric) g.nodes[b].ends[eb].push_back(Link{a, static_cast<uint8_t>(ea)});
}

int pickProbeK(Rng& r) {
    static const int even[] = {30, 32, 16, 20, 12, 32, 30};
    static const int odd[] = {15, 21, 25, 29};
    static const int wide[] = {33, 34, 40, 63, 64, 65};
    static const int tiny[] = {1, 2, 3, 5, 8};
    static const int odd2[] = {0, -1, 127, 128, 129, 140};
    const size_t x = r.below(100);
    if (x < 55) return 31;
    if (x < 70) return r.pick(even);
    if (x < 78) return r.pick(odd);
    if (x < 91) return r.pick(wide);
    if (x < 97) return r.pick(tiny);
    return r.pick(odd2);
}

void makeCase(Rng& r, Case& c, size_t forcePairs) {
    static const int graphKs[] = {21, 33, 55, 77, 99, 127};
    c.probeK = pickProbeK(r);
    c.g.setK(r.pick(graphKs));
    {
        const size_t x = r.below(100);
        c.maxDist = x < 10 ? 0 : x < 35 ? r.range(1, 200) : x < 60 ? r.range(200, 2000) : 5000;
        const size_t y = r.below(100);
        c.minVotes = y < 5 ? 0 : y < 30 ? 1 : y < 80 ? 2 : y < 95 ? 3 : 5;
    }
    c.oriented = r.chance(0.03);

    // A pool of segments that several unitigs share, on either strand: repeats.
    std::vector<std::string> pool;
    const size_t nPool = r.range(2, 8);
    for (size_t i = 0; i < nPool; ++i) {
        const size_t x = r.below(100);
        if (x < 55 || pool.empty()) pool.push_back(rndSeq(r, r.range(30, 300)));
        else if (x < 70) pool.push_back(lowComplexity(r, r.range(20, 200)));
        else if (x < 88) pool.push_back(rcPalindrome(r, r.range(20, 200)));
        else {
            std::string s = pool[r.below(pool.size())];
            addNoise(r, s, 0.01, 0, "N", 0);
            pool.push_back(s);
        }
    }

    const size_t n = r.chance(0.05) ? r.range(40, 120) : r.range(2, 30);
    const double pInvalid = r.chance(0.3) ? 0.002 + 0.02 * static_cast<double>(r.below(100)) / 100.0 : 0.0;
    const double pLower = r.chance(0.4) ? 0.5 : 0.0;
    std::vector<int> flip(n, 0);
    for (size_t i = 0; i < n; ++i) {
        Unitig u;
        if (r.chance(0.06)) {
            u.seq = rndSeq(r, r.range(1, 40));            // shorter than most probe k
        } else {
            const size_t parts = r.range(1, 3);
            for (size_t p = 0; p < parts; ++p) {
                std::string s = r.chance(0.5) ? rndSeq(r, r.range(10, 400))
                                              : piece(r, pool[r.below(pool.size())], r.range(20, 300));
                if (r.chance(0.5)) s = rcAny(s);
                u.seq += s;
            }
        }
        addNoise(r, u.seq, 0, pInvalid, "NnRX*-", pLower);
        u.coverage = 30;
        u.deleted = r.chance(0.08);
        flip[i] = r.chance(0.5) ? 1 : 0;
        c.g.nodes.push_back(std::move(u));
    }
    // Chains (with random stored orientation), then a few extra links: branches, self links,
    // hairpins, parallel links and the odd one-sided link.
    const double chainProb = 0.9 * static_cast<double>(r.below(101)) / 100.0;
    for (size_t i = 1; i < n; ++i) {
        if (!r.chance(chainProb)) continue;
        addLink(c.g, static_cast<uint32_t>(i - 1), flip[i - 1] ? 0 : 1, static_cast<uint32_t>(i),
             flip[i] ? 1 : 0, true);
    }
    const size_t extra = r.below(n / 2 + 1);
    for (size_t i = 0; i < extra; ++i) {
        addLink(c.g, static_cast<uint32_t>(r.below(n)), static_cast<int>(r.below(2)),
             static_cast<uint32_t>(r.below(n)), static_cast<int>(r.below(2)), !r.chance(0.03));
    }

    // Reads. A few "hot" unitigs take most of them, so end-pairs collect repeated votes.
    std::vector<uint32_t> hot;
    for (size_t i = 0, h = r.range(2, 6); i < h; ++i) hot.push_back(static_cast<uint32_t>(r.below(n)));
    const double pSub = r.chance(0.5) ? 0.01 * static_cast<double>(r.below(100)) / 100.0 : 0.0;
    const double pReadN = r.chance(0.4) ? 0.02 * static_cast<double>(r.below(100)) / 100.0 : 0.0;
    const double pReadLower = r.chance(0.3) ? 0.3 : 0.0;
    auto readLen = [&]() -> size_t {
        const size_t x = r.below(100);
        return x < 10 ? r.range(1, 40) : x < 92 ? r.range(25, 160) : r.range(150, 260);
    };
    auto fromNode = [&](uint32_t u) {
        std::string s = piece(r, c.g.nodes[u].seq, readLen());
        if (r.chance(0.5)) s = rcAny(s);
        return s;
    };
    auto makeRead = [&](uint32_t u) {
        std::string s;
        const size_t x = r.below(100);
        if (x < 60) {
            s = fromNode(u);
        } else if (x < 70) {                               // across a link
            const int e = static_cast<int>(r.below(2));
            const Unitig& a = c.g.nodes[u];
            if (a.ends[e].empty()) s = fromNode(u);
            else {
                const Link& l = a.ends[e][r.below(a.ends[e].size())];
                const std::string left = e == 1 ? a.seq : rcAny(a.seq);
                const std::string right = l.toEnd == 0 ? c.g.nodes[l.to].seq : rcAny(c.g.nodes[l.to].seq);
                const size_t L = readLen(), la = std::min(left.size(), r.range(1, L));
                s = left.substr(left.size() - la) + right.substr(0, std::min(right.size(), L - la));
                if (r.chance(0.5)) s = rcAny(s);
            }
        } else if (x < 80) {
            s = piece(r, pool[r.below(pool.size())], readLen());
            if (r.chance(0.5)) s = rcAny(s);
        } else if (x < 93) {
            s = rndSeq(r, readLen());
        } else {
            s = fromNode(u).substr(0, r.range(1, 30));    // shorter than probe k = 31
        }
        if (s.empty()) s = "A";
        addNoise(r, s, pSub, pReadN, "NnRYKM", pReadLower);
        return s;
    };
    auto pickNode = [&]() -> uint32_t {
        return r.chance(0.7) ? hot[r.below(hot.size())] : static_cast<uint32_t>(r.below(n));
    };
    size_t pairs;
    {
        const size_t x = r.below(100);
        pairs = forcePairs ? forcePairs : x < 2 ? r.range(2000, 9000) : x < 8 ? r.range(1, 3) : r.range(4, 250);
    }
    if (!forcePairs && r.chance(0.03)) pairs = 0;          // single-end only: reads.paired() is false
    for (size_t p = 0; p < pairs; ++p) {
        const uint32_t a = pickNode();
        const uint32_t b = r.chance(0.3) ? a : pickNode();
        c.r1.push_back(makeRead(a));
        c.r2.push_back(makeRead(b));
    }
    if (pairs == 0 || r.chance(0.1)) {
        for (size_t i = 0, m = r.range(1, 40); i < m; ++i) c.se.push_back(makeRead(pickNode()));
    }
    // Bases changed and ranges masked after loading, as the read corrector does.
    const size_t nReads = c.r1.size() * 2 + c.se.size();
    auto lenOf = [&](size_t read) -> uint32_t {
        if (read < c.r1.size() * 2) return static_cast<uint32_t>((read & 1 ? c.r2 : c.r1)[read / 2].size());
        return static_cast<uint32_t>(c.se[read - c.r1.size() * 2].size());
    };
    if (r.chance(0.1)) {
        for (size_t i = 0, m = r.range(1, 10); i < m; ++i) {
            const size_t read = r.below(nReads);
            c.sets.push_back({read, static_cast<uint32_t>(r.below(lenOf(read))), static_cast<int>(r.below(4))});
        }
    }
    if (r.chance(0.35)) {
        for (size_t i = 0, m = 1 + nReads / 8; i < m; ++i) {
            const size_t read = r.below(nReads);
            const uint32_t len = lenOf(read), from = static_cast<uint32_t>(r.below(len));
            c.masks.push_back({read, from, from + static_cast<uint32_t>(r.range(1, 40))});
        }
    }
}

std::string tmpDir;

void writeFastq(const std::string& path, const std::vector<std::string>& seqs, const char* tag) {
    std::string buf;
    for (size_t i = 0; i < seqs.size(); ++i) {
        buf += '@';
        buf += 'r';
        buf += std::to_string(i);
        buf += tag;
        buf += '\n';
        buf += seqs[i];
        buf += "\n+\n";
        buf.append(seqs[i].size(), 'I');
        buf += '\n';
    }
    std::ofstream f(path, std::ios::binary);
    f.write(buf.data(), static_cast<std::streamsize>(buf.size()));
}

// load() prints one "[seqio]" line per call on stderr; ten thousand of them bury a failure.
struct QuietStderr {
    int saved = -1;
    QuietStderr() {
        std::fflush(stderr);
        saved = dup(2);
        const int nul = open("/dev/null", O_WRONLY);
        if (nul >= 0) { dup2(nul, 2); close(nul); }
    }
    ~QuietStderr() {
        std::fflush(stderr);
        if (saved >= 0) { dup2(saved, 2); close(saved); }
    }
};

bool loadReads(const Case& c, SequenceStore& reads, std::string& err) {
    std::vector<Library> libs;
    if (!c.r1.empty()) {
        Library lib;
        lib.r1 = tmpDir + "/r1.fq";
        lib.r2 = tmpDir + "/r2.fq";
        writeFastq(lib.r1, c.r1, "/1");
        writeFastq(lib.r2, c.r2, "/2");
        libs.push_back(lib);
    }
    if (!c.se.empty()) {
        Library lib;
        lib.r1 = tmpDir + "/se.fq";
        writeFastq(lib.r1, c.se, "");
        libs.push_back(lib);
    }
    QualityTrim qt;
    qt.enabled = false;
    reads.setQualityTrim(qt);
    {
        QuietStderr quiet;
        if (!reads.load(libs, 1, err)) return false;
    }
    for (const Case::Set& s : c.sets) reads.setBase(s.read, s.pos, s.code);
    for (const Case::Mask& m : c.masks) reads.maskRange(m.read, m.from, m.to);
    return true;
}

struct Result {
    NomSet nom;
    size_t voted = 0;
    GapNominatorStats st;
};
bool same(const Result& a, const Result& b) {
    return a.nom == b.nom && a.voted == b.voted && a.st.fix == b.st.fix &&
           a.st.oriented == b.st.oriented && a.st.tips == b.st.tips && a.st.walked == b.st.walked &&
           a.st.indexedKmers == b.st.indexedKmers && a.st.ambiguousKmers == b.st.ambiguousKmers &&
           a.st.strandRejects == b.st.strandRejects;
}
void show(const char* who, const Result& x) {
    std::printf("    %-10s nominated=%zu voted=%zu fix=%d oriented=%d tips=%zu walked=%zu "
                "indexedKmers=%zu ambiguousKmers=%zu strandRejects=%zu\n",
                who, x.nom.size(), x.voted, x.st.fix, x.st.oriented, x.st.tips, x.st.walked,
                x.st.indexedKmers, x.st.ambiguousKmers, x.st.strandRejects);
}
// Stale values the call must overwrite.
void poison(Result& x) {
    x.voted = 987654321;
    x.st.fix = 77; x.st.oriented = 77;
    x.st.tips = x.st.walked = x.st.indexedKmers = x.st.ambiguousKmers = x.st.strandRejects = 123456789;
}

void setMode(int fix, bool oriented) {
    setenv("TESSERACT_FIX_GAP_NOMINATOR", fix ? "1" : "0", 1);
    if (oriented) setenv("TESSERACT_GAP_ORIENTED", "1", 1);
    else unsetenv("TESSERACT_GAP_ORIENTED");
}

struct Totals {
    size_t cases = 0, comparisons = 0, failures = 0;
    size_t withNominations = 0, withVotes = 0, withAmbiguous = 0, withStrandRejects = 0;
    size_t nominated = 0, voted = 0, ambiguous = 0, strandRejects = 0, indexed = 0, pairs = 0;
    size_t k31 = 0, kEven = 0, kWide = 0, kOther = 0, legacyCalls = 0, fixCalls = 0, orientedCalls = 0;
    size_t maskedCases = 0, singleEndCases = 0, unpairedCases = 0;
    size_t genomeCases = 0, maxIndexed = 0;
};

// 0 is taken as one thread; 64 is more threads than this machine has cores, and on a case of a
// few pairs more than there are blocks to hand out.
const int kThreadCounts[] = {1, 2, 7, 24, 0, 64};
// The larger cases add a negative count and a thousand threads.
const int kWideThreadCounts[] = {1, 2, 7, 24, 0, 64, -3, 1000};

// One loaded case: the old copy once per mode, the tree's function at every thread count.
template <size_t N>
bool compareCase(const Case& c, const SequenceStore& reads, const char* what, uint64_t seed, size_t index,
                 const int (&threadCounts)[N], Totals& tot, bool verbose) {
    ++tot.cases;
    tot.pairs += reads.pairCount();
    if (c.probeK == 31) ++tot.k31;
    else if (c.probeK > 32) ++tot.kWide;
    else if (c.probeK > 0 && c.probeK % 2 == 0) ++tot.kEven;
    else ++tot.kOther;
    if (!c.masks.empty()) ++tot.maskedCases;
    if (!c.se.empty()) ++tot.singleEndCases;
    if (c.r1.empty()) ++tot.unpairedCases;

    bool ok = true;
    for (int mode = 0; mode < (c.oriented ? 3 : 2); ++mode) {
        const int fix = mode == 1 ? 0 : 1;
        const bool oriented = mode == 2;
        setMode(fix, oriented);
        Result o;
        poison(o);
        o.nom = v180b1::nominateGapJoinsOld(c.g, reads, c.maxDist, c.probeK, c.minVotes, &o.voted, &o.st);
        if (oriented) ++tot.orientedCalls; else if (fix) ++tot.fixCalls; else ++tot.legacyCalls;
        if (!oriented) tot.maxIndexed = std::max(tot.maxIndexed, o.st.indexedKmers);
        if (!oriented && fix) {
            tot.nominated += o.nom.size();
            tot.voted += o.voted;
            tot.ambiguous += o.st.ambiguousKmers;
            tot.strandRejects += o.st.strandRejects;
            tot.indexed += o.st.indexedKmers;
            if (!o.nom.empty()) ++tot.withNominations;
            if (o.voted) ++tot.withVotes;
            if (o.st.ambiguousKmers) ++tot.withAmbiguous;
            if (o.st.strandRejects) ++tot.withStrandRejects;
        }
        if (verbose) {
            std::printf("  %s %zu mode fix=%d oriented=%d probeK=%d maxDist=%zu minVotes=%u nodes=%zu pairs=%zu\n",
                        what, index, fix, oriented ? 1 : 0, c.probeK, c.maxDist, c.minVotes, c.g.nodes.size(),
                        reads.pairCount());
            show("v1.8.0b1", o);
        }
        for (int threads : threadCounts) {
            Result t;
            poison(t);
            t.nom = callTree(0, c.g, reads, c.maxDist, c.probeK, c.minVotes, &t.voted, &t.st, threads);
            ++tot.comparisons;
            bool good = same(o, t);
            // The optional outputs may be null.
            if (good && threads == 7) {
                const NomSet bare = callTree(0, c.g, reads, c.maxDist, c.probeK, c.minVotes,
                                             static_cast<size_t*>(nullptr),
                                             static_cast<GapNominatorStats*>(nullptr), threads);
                good = bare == o.nom;
            }
            if (!good) {
                ok = false;
                ++tot.failures;
                std::printf("  FAIL  %s %zu (seed %llu) fix=%d oriented=%d threads=%d probeK=%d maxDist=%zu "
                            "minVotes=%u graphK=%d nodes=%zu pairs=%zu\n",
                            what, index, static_cast<unsigned long long>(seed), fix, oriented ? 1 : 0, threads,
                            c.probeK, c.maxDist, c.minVotes, c.g.k(), c.g.nodes.size(), reads.pairCount());
                show("v1.8.0b1", o);
                show("tree", t);
            }
            if (!kTreeTakesThreads) break;
        }
    }
    return ok;
}

// One random case. A forced pair count marks the larger case, which takes the wide thread list.
bool runCase(uint64_t seed, size_t index, size_t forcePairs, Totals& tot, bool verbose) {
    Rng r(seed * 0x9E3779B97F4A7C15ULL + index);
    Case c;
    makeCase(r, c, forcePairs);
    SequenceStore reads;
    std::string err;
    if (!loadReads(c, reads, err)) {
        std::printf("  FAIL  case %zu: load: %s\n", index, err.c_str());
        ++tot.failures;
        return false;
    }
    return forcePairs ? compareCase(c, reads, "case", seed, index, kWideThreadCounts, tot, verbose)
                      : compareCase(c, reads, "case", seed, index, kThreadCounts, tot, verbose);
}

// ---- genome-scale cases ---------------------------------------------------------------------------
// The generator of the A1 review supplement (its R2). A random genome with repeats on both
// strands (some diverged) and low-complexity and palindromic islands, cut into unitigs: linked
// neighbours overlap by k-1, three in ten junctions are breaks, a tenth of the nodes get a
// diverged copy hung on as a bubble or a stray branch, a few nodes are deleted. FR pairs across
// it with errors, N, lowercase, short reads and chimeric mates, and one read in a hundred masked.
// Most of the genome lies in some tip neighbourhood, so the index holds a large share of its
// k-mers: 2 Mb gives 1.2 to 1.5 million keys.
void makeGenomeCase(Rng& r, Case& c, size_t genomeLen, size_t pairs, int graphK, int probeK) {
    c.probeK = probeK;
    c.maxDist = 5000;
    c.minVotes = 2;
    c.g.setK(graphK);
    std::string G = rndSeq(r, genomeLen);
    for (size_t i = 0, n = genomeLen / 15000; i < n; ++i) {
        const size_t len = r.range(100, 3000), src = r.below(genomeLen - len);
        std::string s = G.substr(src, len);
        if (r.chance(0.5)) s = rcAny(s);
        if (r.chance(0.3)) addNoise(r, s, 0.003, 0, "N", 0);
        const size_t copies = r.range(1, 4);
        for (size_t j = 0; j < copies; ++j) G.replace(r.below(genomeLen - len), len, s);
    }
    for (size_t i = 0, n = genomeLen / 50000; i < n; ++i) {
        const std::string s = r.chance(0.5) ? lowComplexity(r, r.range(30, 400)) : rcPalindrome(r, r.range(30, 400));
        G.replace(r.below(genomeLen - s.size()), s.size(), s);
    }
    std::vector<std::pair<size_t, size_t>> seg;
    for (size_t pos = 0; pos < genomeLen;) {
        const size_t len = std::min(genomeLen - pos, r.chance(0.1) ? r.range(40, 200) : r.range(200, 6000));
        seg.push_back({pos, pos + len});
        pos += len;
    }
    const size_t n = seg.size();
    std::vector<char> linked(n, 0), flip(n, 0);
    for (size_t i = 1; i < n; ++i) linked[i] = r.chance(0.7) ? 1 : 0;   // linked to i-1
    for (size_t i = 0; i < n; ++i) {
        Unitig u;
        size_t to = seg[i].second;
        if (i + 1 < n && linked[i + 1]) to = std::min(genomeLen, to + static_cast<size_t>(graphK - 1));
        u.seq = G.substr(seg[i].first, to - seg[i].first);
        if (i + 1 < n && !linked[i + 1] && u.seq.size() > 100) u.seq.resize(u.seq.size() - r.below(80));
        addNoise(r, u.seq, 0, r.chance(0.2) ? 0.0005 : 0.0, "NnRX", r.chance(0.2) ? 0.5 : 0.0);
        flip[i] = r.chance(0.5) ? 1 : 0;
        if (flip[i]) u.seq = rcAny(u.seq);
        u.coverage = 100;
        u.deleted = r.chance(0.02);
        c.g.nodes.push_back(std::move(u));
    }
    for (size_t i = 1; i < n; ++i) {
        if (!linked[i]) continue;
        addLink(c.g, static_cast<uint32_t>(i - 1), flip[i - 1] ? 0 : 1, static_cast<uint32_t>(i), flip[i] ? 1 : 0,
                true);
    }
    // Bubbles and stray links: a branch point stops the walk, and the alternative shares k-mers.
    for (size_t i = 0, m = n / 10; i < m; ++i) {
        const size_t a = r.below(n);
        Unitig u;
        u.seq = c.g.nodes[a].seq;
        addNoise(r, u.seq, 0.01, 0, "N", 0);
        if (r.chance(0.5)) u.seq = rcAny(u.seq);
        u.coverage = 10;
        c.g.nodes.push_back(std::move(u));
        const uint32_t id = static_cast<uint32_t>(c.g.nodes.size() - 1);
        addLink(c.g, static_cast<uint32_t>(r.below(n)), static_cast<int>(r.below(2)), id,
                static_cast<int>(r.below(2)), true);
        if (r.chance(0.7))
            addLink(c.g, id, static_cast<int>(r.below(2)), static_cast<uint32_t>(r.below(n)),
                    static_cast<int>(r.below(2)), !r.chance(0.05));
    }
    c.r1.reserve(pairs);
    c.r2.reserve(pairs);
    auto L = [&]() -> size_t { return r.chance(0.04) ? r.range(5, 40) : r.range(90, 151); };
    for (size_t p = 0; p < pairs; ++p) {
        const size_t ins = r.range(200, 900), at = r.below(genomeLen - ins);
        const size_t l1 = std::min(L(), ins), l2 = std::min(L(), ins);
        std::string a = G.substr(at, l1);
        std::string b = r.chance(0.02) ? G.substr(r.below(genomeLen - l2), l2) : rcAny(G.substr(at + ins - l2, l2));
        if (r.chance(0.5)) std::swap(a, b);
        addNoise(r, a, 0.004, r.chance(0.2) ? 0.003 : 0.0, "NnRY", 0.05);
        addNoise(r, b, 0.004, r.chance(0.2) ? 0.003 : 0.0, "NnRY", 0.05);
        if (a.empty()) a = "A";
        if (b.empty()) b = "A";
        c.r1.push_back(std::move(a));
        c.r2.push_back(std::move(b));
    }
    for (size_t i = 0, m = r.range(0, 200); i < m; ++i) c.se.push_back(rndSeq(r, r.range(20, 150)));
    const size_t nReads = c.r1.size() * 2 + c.se.size();
    auto lenOf = [&](size_t read) -> uint32_t {
        if (read < c.r1.size() * 2) return static_cast<uint32_t>((read & 1 ? c.r2 : c.r1)[read / 2].size());
        return static_cast<uint32_t>(c.se[read - c.r1.size() * 2].size());
    };
    for (size_t i = 0, m = nReads / 100; i < m; ++i) {
        const size_t read = r.below(nReads);
        const uint32_t len = lenOf(read), from = static_cast<uint32_t>(r.below(len));
        c.masks.push_back({read, from, from + static_cast<uint32_t>(r.range(1, 60))});
    }
}

// Genome-scale case `i`: probe k 31, then 33 (the multiword window at scale), 32, 30, 21, 31.
bool runGenomeCase(uint64_t seed, size_t i, size_t genomeLen, size_t pairs, Totals& tot, bool verbose) {
    static const int probeKs[] = {31, 33, 32, 30, 21, 31};
    static const int graphKs[] = {55, 127, 99, 33, 77, 21};
    Rng r(seed * 0x9E3779B97F4A7C15ULL + 0x6E0000 + i);
    Case c;
    makeGenomeCase(r, c, genomeLen, pairs, graphKs[i % 6], probeKs[i % 6]);
    SequenceStore reads;
    std::string err;
    if (!loadReads(c, reads, err)) {
        std::printf("  FAIL  genome case %zu: load: %s\n", i, err.c_str());
        ++tot.failures;
        return false;
    }
    ++tot.genomeCases;
    return compareCase(c, reads, "genome case", seed, i, kWideThreadCounts, tot, verbose);
}

// ---- allocation failure ---------------------------------------------------------------------------
// The scan's workers allocate: a vote-map node for every new end-pair. The caller allocates
// before, during and after the scan: the tip walk, the index, one state object per thread it
// starts, its own share of the votes, the merge. Whichever of these fails, the call must throw
// std::bad_alloc to its caller with every thread joined -- an exception that escapes a thread, or
// that unwinds past a running one, ends the process in std::terminate instead.
//
// The sweep fails, in turn, every allocation the calling thread makes (so each of the thread
// state objects, with one to twenty-two workers already running) and the first allocations of
// the worker threads, once on its own and once with every later allocation failing too. A call
// that does not reach the armed allocation must return the right result.
struct AllocSweep {
    size_t armed = 0, threw = 0, threwOnWorker = 0, completed = 0, wrong = 0;
};
const int kAllocThreads = 24;

void armedCall(const Case& c, const SequenceStore& reads, const Result& want, bool onWorkers, bool persist,
               long n, AllocSweep& sw) {
    Result t;
    poison(t);
    bool threw = false;
    allocfail::arm(onWorkers, persist, n);
    try {
        t.nom = callTree(0, c.g, reads, c.maxDist, c.probeK, c.minVotes, &t.voted, &t.st, kAllocThreads);
    } catch (const std::bad_alloc&) {
        threw = true;
    }
    allocfail::disarm();
    const long failed = allocfail::callerFailed.load() + allocfail::workerFailed.load();
    ++sw.armed;
    if (threw && failed > 0) {
        ++sw.threw;
        if (allocfail::workerFailed.load() > 0) ++sw.threwOnWorker;
    } else if (!threw && failed == 0 && same(want, t)) {
        ++sw.completed;
    } else {
        ++sw.wrong;
        std::printf("  FAIL  allocation failure (%s thread, allocation %ld%s): %s\n",
                    onWorkers ? "worker" : "calling", n, persist ? " and all later ones" : "",
                    threw ? "std::bad_alloc thrown though no allocation was failed"
                          : failed ? "an allocation failed and the call returned as if it had not"
                                   : "the call returned a different result");
        show("v1.8.0b1", want);
        show("tree", t);
    }
}

// `wide` picks the window type: probe k 31 (one 64-bit word, as at both call sites) or a probe k
// above 32 (the multiword Kmer); the scan is one template, instantiated for each.
bool runAllocFailures(uint64_t seed, size_t firstIndex, size_t pairs, bool wide, bool verbose) {
    setMode(1, false);
    const char* const window = wide ? "multiword window" : "one-word window";
    // A case whose pairs cast votes for several end-pairs, so that the workers allocate.
    std::unique_ptr<Case> held;
    std::unique_ptr<SequenceStore> heldReads;
    Result want;
    size_t index = firstIndex;
    for (;; ++index) {
        if (index == firstIndex + 2000) {
            std::printf("  FAIL  allocation failure, %s: no case with votes among 2000\n", window);
            return false;
        }
        Rng r(seed * 0x9E3779B97F4A7C15ULL + index);
        held.reset(new Case());
        makeCase(r, *held, pairs);
        if (wide ? held->probeK <= 32 || held->probeK > 128 : held->probeK != 31) continue;
        heldReads.reset(new SequenceStore());
        std::string err;
        if (!loadReads(*held, *heldReads, err)) {
            std::printf("  FAIL  allocation failure, %s: case %zu: load: %s\n", window, index, err.c_str());
            return false;
        }
        poison(want);
        want.nom = v180b1::nominateGapJoinsOld(held->g, *heldReads, held->maxDist, held->probeK, held->minVotes,
                                               &want.voted, &want.st);
        if (want.voted >= 8 && !want.nom.empty()) break;
    }
    const Case& c = *held;
    const SequenceStore& reads = *heldReads;
    // How many allocations one call makes. The split between the caller and the workers varies
    // from run to run (whoever takes a block allocates its votes): take the largest of a few.
    long callerMax = 0, workerMax = 0;
    for (int i = 0; i < 20 && (i < 5 || workerMax == 0); ++i) {
        Result t;
        allocfail::count();
        t.nom = callTree(0, c.g, reads, c.maxDist, c.probeK, c.minVotes, &t.voted, &t.st, kAllocThreads);
        allocfail::disarm();
        callerMax = std::max(callerMax, allocfail::callerAllocs.load());
        workerMax = std::max(workerMax, allocfail::workerAllocs.load());
        if (!same(want, t)) {
            std::printf("  FAIL  allocation failure: case %zu differs from the v1.8.0b1 copy before any failure\n", index);
            return false;
        }
    }
    std::printf("  allocation failure, %s: case %zu, %zu pairs, probeK=%d, voted=%zu nominated=%zu; one call at %d "
                "threads allocates up to %ld times on the calling thread and %ld on the workers\n",
                window, index, reads.pairCount(), c.probeK, want.voted, want.nom.size(), kAllocThreads, callerMax,
                workerMax);
    std::fflush(stdout);   // if the process dies in std::terminate below, the lines above are out

    AllocSweep caller, workers;
    for (int persist = 0; persist < 2; ++persist) {
        for (long n = 1; n <= callerMax + 2; ++n) armedCall(c, reads, want, false, persist != 0, n, caller);
        for (long n = 1; n <= std::min<long>(workerMax + 2, 48); ++n)
            armedCall(c, reads, want, true, persist != 0, n, workers);
    }
    // Which worker allocates first is a race; make sure at least one failure was on a worker.
    for (int i = 0; i < 200 && workerMax > 0 && workers.threwOnWorker == 0; ++i)
        armedCall(c, reads, want, true, false, 1, workers);

    Result after;
    poison(after);
    after.nom = callTree(0, c.g, reads, c.maxDist, c.probeK, c.minVotes, &after.voted, &after.st, kAllocThreads);
    const bool intact = same(want, after);
    if (!intact) {
        std::printf("  FAIL  allocation failure: the call after the sweep differs from the v1.8.0b1 copy\n");
        show("v1.8.0b1", want);
        show("tree", after);
    }
    bool ok = intact && caller.wrong == 0 && workers.wrong == 0 && caller.threw > 0;
    // The serial v1.8.0b1 signature has no worker threads; a machine that never runs a second
    // worker (workerMax == 0 after twenty calls) cannot exercise them either.
    const bool workersRan = kTreeTakesThreads && workerMax > 0;
    if (workersRan && workers.threwOnWorker == 0) ok = false;
    std::printf("  %s  std::bad_alloc reaches the caller (%s): calling thread, %zu armed calls, %zu threw, %zu ran "
                "to the right result; worker threads, %zu armed calls, %zu threw (%zu on a worker), %zu ran to the "
                "right result%s\n",
                ok ? "PASS" : "FAIL", window, caller.armed, caller.threw, caller.completed, workers.armed,
                workers.threw, workers.threwOnWorker, workers.completed,
                workersRan ? "" : kTreeTakesThreads ? " (NOTE: no worker thread allocated; that part did not run)"
                                                   : " (serial signature: no worker threads)");
    return ok;
}

// A scaled timing: a random genome cut into unitigs, chained except at `gaps` breaks, and
// 2x150 pairs drawn across it. Reports the old copy and the tree at 1 and `threads` threads.
int bench(uint64_t seed, size_t pairs, int threads) {
    Rng r(seed);
    const size_t genome = 4600000, nodeLen = 2000, gaps = 150;
    const std::string G = rndSeq(r, genome);
    UnitigGraph g;
    g.setK(99);
    const size_t n = genome / nodeLen;
    std::vector<char> brk(n, 0);
    for (size_t i = 0; i < gaps; ++i) brk[r.range(1, n - 1)] = 1;
    for (size_t i = 0; i < n; ++i) {
        Unitig u;
        // Neighbours overlap by k-1, as unitigs do; a break drops 60 bases instead.
        const size_t from = i * nodeLen, to = std::min(genome, (i + 1) * nodeLen + (i + 1 < n && !brk[i + 1] ? 98 : 0));
        u.seq = G.substr(from, to - from);
        if (i + 1 < n && brk[i + 1]) u.seq.resize(u.seq.size() - 60);
        const bool flipped = r.chance(0.5);
        if (flipped) u.seq = rcAny(u.seq);
        u.coverage = 300;
        g.nodes.push_back(std::move(u));
        brk[i] = static_cast<char>(brk[i] | (flipped ? 2 : 0));
    }
    for (size_t i = 1; i < n; ++i) {
        if (brk[i] & 1) continue;
        addLink(g, static_cast<uint32_t>(i - 1), (brk[i - 1] & 2) ? 0 : 1, static_cast<uint32_t>(i),
             (brk[i] & 2) ? 1 : 0, true);
    }
    Case c;
    c.r1.reserve(pairs);
    c.r2.reserve(pairs);
    for (size_t p = 0; p < pairs; ++p) {
        const size_t ins = r.range(250, 600), at = r.below(genome - ins);
        std::string a = G.substr(at, 150), b = rcAny(G.substr(at + ins - 150, 150));
        if (r.chance(0.5)) std::swap(a, b);
        if (r.chance(0.2)) addNoise(r, a, 0.005, 0.003, "N", 0);
        if (r.chance(0.2)) addNoise(r, b, 0.005, 0.003, "N", 0);
        c.r1.push_back(std::move(a));
        c.r2.push_back(std::move(b));
    }
    SequenceStore reads;
    std::string err;
    if (!loadReads(c, reads, err)) { std::printf("bench: load: %s\n", err.c_str()); return 2; }
    c.r1.clear(); c.r1.shrink_to_fit();
    c.r2.clear(); c.r2.shrink_to_fit();
    std::printf("bench: genome %zu bp, %zu unitigs, %zu breaks, %zu read pairs (2x150)\n", genome, n, gaps,
                reads.pairCount());
    int rc = 0;
    for (int fix = 1; fix >= 0; --fix) {
        setMode(fix, false);
        Result o;
        auto t0 = std::chrono::steady_clock::now();
        o.nom = v180b1::nominateGapJoinsOld(g, reads, 5000, 31, 2, &o.voted, &o.st);
        const double tOld = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("  fix=%d v1.8.0b1 copy, 1 thread: %8.2f s\n", fix, tOld);
        show("v1.8.0b1", o);
        const int counts[] = {1, 2, 7, threads};
        for (int th : counts) {
            Result t;
            t0 = std::chrono::steady_clock::now();
            t.nom = callTree(0, g, reads, 5000, 31, 2, &t.voted, &t.st, th);
            const double tNew = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            const bool good = same(o, t);
            std::printf("  fix=%d tree, %2d thread%s: %8.2f s  (%.1fx)  %s\n", fix, th, th == 1 ? " " : "s",
                        tNew, tNew > 0 ? tOld / tNew : 0.0, good ? "identical" : "DIFFERENT");
            if (!good) { show("tree", t); rc = 1; }
            if (!kTreeTakesThreads) break;
        }
    }
    return rc;
}

}  // namespace

int main(int argc, char** argv) {
    testenv::clearTesseractEnv();
    // Release 1.3.0 state for every other fix; the nominator's own variable is set per call.
    setenv("TESSERACT_FIXES", "0", 1);

    allocfail::isCaller = true;
    size_t cases = 300, big = 20000, only = SIZE_MAX, benchPairs = 0;
    size_t genome = 300000, genomePairs = 30000, genomeCases = 2, allocPairs = 4000;
    uint64_t seed = 20261221;
    int benchThreads = 24;
    bool verbose = false;
    std::string tmpRoot = "/tmp";
    if (const char* t = std::getenv("TMPDIR")) { if (*t) tmpRoot = t; }
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto val = [&]() -> const char* { return i + 1 < argc ? argv[++i] : "0"; };
        if (a == "--cases") cases = static_cast<size_t>(std::strtoull(val(), nullptr, 10));
        else if (a == "--big") big = static_cast<size_t>(std::strtoull(val(), nullptr, 10));
        else if (a == "--genome") genome = static_cast<size_t>(std::strtoull(val(), nullptr, 10));
        else if (a == "--gpairs") genomePairs = static_cast<size_t>(std::strtoull(val(), nullptr, 10));
        else if (a == "--gcases") genomeCases = static_cast<size_t>(std::strtoull(val(), nullptr, 10));
        else if (a == "--alloc") allocPairs = static_cast<size_t>(std::strtoull(val(), nullptr, 10));
        else if (a == "--seed") seed = std::strtoull(val(), nullptr, 10);
        else if (a == "--case") only = static_cast<size_t>(std::strtoull(val(), nullptr, 10));
        else if (a == "--bench") benchPairs = static_cast<size_t>(std::strtoull(val(), nullptr, 10));
        else if (a == "--threads") benchThreads = std::atoi(val());
        else if (a == "--tmp") tmpRoot = val();
        else if (a == "--verbose") verbose = true;
        else { std::printf("unknown argument %s\n", a.c_str()); return 2; }
    }
    std::string tmpl = tmpRoot + "/tess_gapnom_diff.XXXXXX";
    const char* d = mkdtemp(&tmpl[0]);
    if (!d) { std::printf("cannot create a temporary directory under %s\n", tmpRoot.c_str()); return 2; }
    tmpDir = d;
    auto cleanup = [&]() {
        for (const char* f : {"/r1.fq", "/r2.fq", "/se.fq"}) std::remove((tmpDir + f).c_str());
        rmdir(tmpDir.c_str());
    };

    std::printf("test_gap_nominator_diff: nominateGapJoins %s\n",
                kTreeTakesThreads ? "takes a thread count (threads 1, 2, 7, 24, 0, 64; larger cases also -3, 1000; "
                                    "against the v1.8.0b1 copy)"
                                  : "takes no thread count (v1.8.0b1 signature: harness check, old against its copy)");
    if (benchPairs) {
        const int rc = bench(seed, benchPairs, benchThreads);
        cleanup();
        return rc;
    }

    Totals tot;
    bool allocOk = true, allocRan = false;
    if (only != SIZE_MAX) {
        runCase(seed, only, 0, tot, true);
    } else {
        for (size_t i = 0; i < cases && tot.failures < 10; ++i) runCase(seed, i, 0, tot, verbose);
        // One larger read set, so every thread takes many blocks.
        if (tot.failures < 10 && big) runCase(seed, cases, big, tot, verbose);
        // Genome-scale indexes. A genome under 20 kb is too short for the generator.
        if (genome >= 20000 && genomePairs) {
            for (size_t i = 0; i < genomeCases && tot.failures < 10; ++i)
                runGenomeCase(seed, i, genome, genomePairs, tot, verbose);
        }
        if (tot.failures < 10 && allocPairs) {
            allocRan = true;
            allocOk = runAllocFailures(seed, cases + 1000, allocPairs, false, verbose);
            allocOk = runAllocFailures(seed, cases + 1000, allocPairs, true, verbose) && allocOk;
        }
    }
    cleanup();

    std::printf("  cases %zu (probe k: 31 x%zu, even <= 32 x%zu, above 32 x%zu, other x%zu); "
                "masked reads in %zu, single-end library in %zu, no paired library in %zu\n",
                tot.cases, tot.k31, tot.kEven, tot.kWide, tot.kOther, tot.maskedCases, tot.singleEndCases,
                tot.unpairedCases);
    std::printf("  calls of the v1.8.0b1 copy: fix=1 x%zu, fix=0 x%zu, oriented x%zu; comparisons %zu; "
                "read pairs %zu\n",
                tot.fixCalls, tot.legacyCalls, tot.orientedCalls, tot.comparisons, tot.pairs);
    std::printf("  fix=1 totals: nominated %zu (in %zu cases), voted %zu (in %zu), indexedKmers %zu, "
                "ambiguousKmers %zu (in %zu), strandRejects %zu (in %zu)\n",
                tot.nominated, tot.withNominations, tot.voted, tot.withVotes, tot.indexed, tot.ambiguous,
                tot.withAmbiguous, tot.strandRejects, tot.withStrandRejects);
    std::printf("  genome-scale cases %zu; largest index %zu k-mers\n", tot.genomeCases, tot.maxIndexed);
    // A differential test that never reaches the branches it exists for proves nothing.
    bool exercised = true;
    if (only == SIZE_MAX && cases >= 300) {
        exercised = tot.withNominations > 0 && tot.withVotes > 0 && tot.withAmbiguous > 0 &&
                    tot.withStrandRejects > 0 && tot.k31 > 0 && tot.kEven > 0 && tot.kWide > 0 &&
                    tot.maskedCases > 0;
        std::printf("  %s  the cases reach nominations, votes, ambiguous k-mers, strand rejects and every probe-k class\n",
                    exercised ? "PASS" : "FAIL");
    }
    // 65,536 keys is seven doublings of the table and a filter of half a million bits.
    if (only == SIZE_MAX && tot.genomeCases > 0 && genome >= 300000) {
        const bool large = tot.maxIndexed >= 65536;
        exercised = exercised && large;
        std::printf("  %s  a genome-scale case indexes at least 65,536 k-mers\n", large ? "PASS" : "FAIL");
    }
    std::printf("  %s  nominated set, voted count and GapNominatorStats identical in %zu comparisons\n",
                tot.failures == 0 ? "PASS" : "FAIL", tot.comparisons);
    if (!allocRan && only == SIZE_MAX) std::printf("  (the allocation-failure part was left out)\n");
    const bool ok = tot.failures == 0 && exercised && allocOk;
    std::printf("test_gap_nominator_diff: %s (%zu failure%s)\n", ok ? "ALL PASSED" : "FAILED", tot.failures,
                tot.failures == 1 ? "" : "s");
    return ok ? 0 : 1;
}
