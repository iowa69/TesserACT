// Dropout bridging; see dropout_bridge.h. Default OFF (TESSERACT_DROPOUT_BRIDGE=1).
#include "dropout_bridge.h"
#include "worker_pool.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <set>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "dm_audit.h"
#include "envflags.h"
#include "kmer.h"
#include "ledger.h"
#include "memory_plan.h"
#include "p2_ends.h"
#include "resolve_evidence.h"
#include "tip_overlap.h"
#include "util.h"
#include "v18_flags.h"
#include "word_tables.h"
#include "steady_sort.h"

namespace ts {

// src/resolve.h declares this too; it is repeated here because resolve.h also declares a ts::Hit
// that this file's own anonymous Hit would make ambiguous.
std::vector<double> expectedSingleCopyDepths(const UnitigGraph& graph, const SequenceStore& reads,
                                             bool* gcModelApplied);

namespace {

constexpr int kA = 31;                 // anchor length; one 64-bit word
constexpr int kW = 60;                 // terminal window
constexpr int kMaxMismatches = 2;      // read vs both windows, in total
constexpr uint64_t kAMask = (uint64_t{1} << (2 * kA)) - 1;
constexpr uint64_t kEmptyKey = ~uint64_t{0};   // never a 62-bit A-mer

// Verbatim copy of the anonymous-namespace lowComplexity() in graph.cpp, which this
// file cannot reach; the design names that exact test.
bool lowComplexity(const std::string& s) {
    if (s.empty()) return true;
    size_t counts[4] = {0, 0, 0, 0};
    size_t total = 0;
    for (char c : s) {
        switch (c) {
            case 'A': ++counts[0]; ++total; break;
            case 'C': ++counts[1]; ++total; break;
            case 'G': ++counts[2]; ++total; break;
            case 'T': ++counts[3]; ++total; break;
            default: break;
        }
    }
    if (total == 0) return true;
    size_t best = 0;
    for (size_t c : counts) best = std::max(best, c);
    const double limit = total >= 40 ? 0.90 : (total >= 20 ? 0.82 : 0.75);
    return static_cast<double>(best) > limit * static_cast<double>(total);
}

// Open-addressing map from a canonical A-mer to a small index, with a bit prefilter so
// the ~all read A-mers that miss cost one probe. 20 bytes for an item: of a metagenome every
// eighth base of the graph is one.
class AmerMap {
public:
    void build(const std::vector<std::pair<uint64_t, uint32_t>>& items) {
        const size_t cap = items.size() + items.size() / 2 + 16;
        keys_.assign(cap, kEmptyKey);
        vals_.assign(cap, 0);
        size_t bits = size_t{1} << 16;
        while (bits < items.size() * 16) bits <<= 1;
        filter_.assign(bits / 64, 0);
        fmask_ = bits - 1;
        for (const auto& kv : items) {
            const uint64_t h = mix64(kv.first);
            const uint64_t fb = (h >> 24) & fmask_;
            filter_[fb >> 6] |= uint64_t{1} << (fb & 63);
            size_t i = first(h);
            while (keys_[i] != kEmptyKey && keys_[i] != kv.first) i = after(i);
            keys_[i] = kv.first;
            vals_[i] = kv.second;
        }
    }
    const uint32_t* find(uint64_t key) const {
        if (keys_.empty()) return nullptr;
        const uint64_t h = mix64(key);
        const uint64_t fb = (h >> 24) & fmask_;
        if (!((filter_[fb >> 6] >> (fb & 63)) & 1)) return nullptr;
        for (size_t i = first(h);; i = after(i)) {
            if (keys_[i] == key) return &vals_[i];
            if (keys_[i] == kEmptyKey) return nullptr;
        }
    }

private:
    size_t first(uint64_t h) const { return static_cast<size_t>((static_cast<unsigned __int128>(h) * keys_.size()) >> 64); }
    size_t after(size_t i) const { return i + 1 == keys_.size() ? 0 : i + 1; }

    std::vector<uint64_t> keys_;
    std::vector<uint32_t> vals_;
    std::vector<uint64_t> filter_;
    uint64_t fmask_ = 0;
};

// Rolls canonical A-mers over a string; fn(fwd, rc, startPos). Non-ACGT resets.
template <typename Fn>
void forEachAmer(const std::string& s, Fn&& fn) {
    uint64_t fwd = 0, rev = 0;
    int valid = 0;
    for (size_t p = 0; p < s.size(); ++p) {
        const int c = baseCode(s[p]);
        if (c < 0) { valid = 0; fwd = rev = 0; continue; }
        fwd = ((fwd << 2) | static_cast<uint64_t>(c)) & kAMask;
        rev = (rev >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kA - 1)));
        if (++valid >= kA) fn(fwd, rev, p + 1 - static_cast<size_t>(kA));
    }
}

// How often the live graph holds each of the n words of `all`.
std::vector<std::atomic<uint32_t>> timesInGraph(const UnitigGraph& g, const AmerMap& all, size_t n, int threads) {
    std::vector<std::atomic<uint32_t>> count(n);
    for (auto& c : count) c.store(0, std::memory_order_relaxed);
    if (n > 0) eachUnitig(g, threads, [&](uint32_t u) {
        forEachAmer(g.nodes[u].seq, [&](uint64_t fwd, uint64_t rev, size_t) {
            if (const uint32_t* id = all.find(fwd < rev ? fwd : rev)) count[*id].fetch_add(1, std::memory_order_relaxed);
        });
    });
    return count;
}

// One eligible dead end (u, e). OUT is the sequence running out of the end (u.seq for
// e = 1, rc(u.seq) for e = 0); IN = rc(OUT) is what a traversal entering the end reads.
struct End {
    uint32_t u = 0;
    uint8_t e = 0;
    double cov = 0;
    size_t len = 0;
    int window = 0;          // min(W, |tail|)
    std::string tail;        // OUT.last(T), T = min(|u|, max(W, K-1))
    std::string head;        // IN.first(T) = rc(tail)
};

// A window A-mer: which end, the distance from its first base to the tip in OUT
// coordinates (A..W), and whether its canonical form is the OUT-strand sequence.
struct Anchor {
    uint32_t end = 0;
    uint16_t off = 0;
    bool canonIsOut = false;
};

struct Hit {
    uint32_t end;
    int32_t implied;     // exit: read position of OUT's tip; enter: read position of IN's start
    int32_t pos;         // A-mer start in the read
    uint8_t enter;
};

// One read's vote for "end a runs into end b with `g` bases between them". Direction-
// normalised so a <= b: a read that natively ran b -> a is recorded reverse-complemented.
struct Nom {
    uint32_t a = 0, b = 0;
    int32_t g = 0;
    uint32_t read = 0;
    uint64_t pairId = 0;
    int32_t key = 0;         // native 5' end's distance to the native exit tip
    uint8_t strand = 0;      // 0 = native a -> b, 1 = native b -> a
    uint16_t rawVotes = 0;   // gap bases that the corrector had masked (read raw)
    uint8_t mm = 0;          // mismatches against the two flanks (OF log)
    uint8_t elsewhere = 0;   // TIPS: the bases inside the end it enters fit another place of the graph as well
    uint16_t held = 0;       // TIPS: bases of the end it enters that the read agrees with, up to where it fits best
    std::string gap;         // normalised gap bases, g > 0 only
};

// ---- OF (TESSERACT_DROPOUT_SINGLE; src/dropout_single.h): what the read scan also collects ------
constexpr uint64_t kNoPlace = ~uint64_t{0};
constexpr uint32_t kNoBin = ~uint32_t{0};
constexpr int kJumpBins = 64;          // zone-wide distance bins of a local chimera; beyond them it is distant
constexpr double kReachFallback = 1000.0;   // fragment reach where the library gave none (the resolver's fallback)

// Sparse exact anchors in unitig interiors, the depth bins and the control cuts.
struct CalIndex {
    AmerMap map;
    std::vector<uint32_t> unitig, pos;   // per anchor
    std::vector<uint8_t> canonIsFwd;
    std::vector<uint32_t> binBase;       // per unitig: its first depth bin, kNoBin without one
    std::vector<uint32_t> binCount;      // per unitig: its depth bins
    uint32_t bins = 0;
    uint32_t margin = 0;                 // bases every anchor, bin and cut keeps from both unitig ends
    uint32_t block = 0;                  // bases of a depth bin
    int controlGap = 0;
    uint32_t cuts = 0;                   // cut q owns the ends ctlBase + 2q (left) and ctlBase + 2q + 1 (right)
    std::vector<uint32_t> cutUnitig, cutPos;   // unitig and position of the left tip
};

struct OverRec {
    uint32_t end = 0, read = 0;
    uint64_t pairId = 0;
    int32_t start = 0;                   // the read's first base: distance from the tip,
    bool leaves = false;                 // inside the unitig when it leaves the tip, beyond the tip when it enters
    std::string seq;                     // the read beyond the tip, in the end's OUT orientation
};

// The terminal stretch of every dead end: sparse exact anchors, unique in the graph, from the tip
// up to kStretch bases inside the unitig. They place the reads near the tips, which the interior
// anchors of CalIndex leave out: how deep the stretch is read, and which reads leave the unitig.
constexpr int kStretch = 32768;        // twice the longest repeat looked for
constexpr int kStepBin = 32;           // bases of a bin of the distance to the tip
struct TermIndex {
    AmerMap map;
    std::vector<uint32_t> unitig, pos;
    std::vector<uint8_t> canonIsFwd;
    std::vector<int32_t> endOf[2];     // per unitig: the index of its dead end e, or -1
    // Counters by the distance to the tip, one for kStepBin bases: those of end i are [from[i], from[i + 1]). --meta: no more than its unitig has bases, for a deep mixture
    // has a million open ends, most of them on a few hundred bases, and two such tables; there is nothing to count behind the other end.
    std::vector<size_t> from;
    size_t bins(size_t i) const { return from[i + 1] - from[i]; }
};
// Guard: the rest of the graph, what neither CalIndex nor TermIndex covers (short unitigs, the stretches
// next to ends that have a link), so that a mate there has a place too.
struct RestIndex {
    AmerMap map;
    std::vector<uint32_t> unitig, pos;
    std::vector<uint8_t> canonIsFwd;
};
// A read that holds the terminal sequence of an end and is another sequence further up.
struct EntryRec {
    uint32_t end = 0;
    int32_t at = 0;                    // distance from the tip to the first base that differs for good
    uint32_t read = 0;
    uint64_t pairId = 0;
    std::string seq;                   // the read from there on, away from the tip
};
constexpr size_t kEntrySeq = 60;

// TIPS: a read placed on the terminal stretch of a dead end, near its tip.
struct TipRead {
    uint32_t end = 0, read = 0;
    int32_t tip = 0;                   // read position of the first base beyond the tip, the read running OUT of the end
    uint8_t reversed = 0;              // the read's reverse complement is what runs out
};

struct SingleLocal {
    std::vector<TipRead> tips;
    std::vector<EntryRec> entries;
    std::vector<uint32_t> leaving;     // control cuts: reads by (bases beyond the cut, mismatches there)
    std::vector<uint64_t> lenHist;
    uint64_t eligible = 0, exposed = 0, distant = 0, same = 0, flip = 0, indel = 0, mixed = 0;
    std::vector<uint64_t> jumpSame, jumpFlip;   // local chimeras per distance bin: same strand; fold-backs
    std::vector<std::pair<uint32_t, uint64_t>> win;   // (end, fragment) anchored in a terminal window
    std::vector<OverRec> over;
    std::vector<Nom> xout, ctl;          // nominations with an end outside the release band; between control ends
    std::vector<uint64_t> tandemReads, tandemOther;   // guard: reads across interior tandems by (kind, repeating bases); of another length
    std::vector<uint64_t> breakOverlap;  // guard: chimeric reads by the bases their two segments share at the break
};

// TIPS: two ends with the bases next to the junction as the reads settle them, and what was counted.
struct TipSettled {
    End a, b;                          // tail / head rewritten within kW bases of the tip
    std::string gap;
    std::vector<uint8_t> weakGap, weakA, weakB;   // weakA[0] / weakB[0]: the base next to the junction
    uint32_t winA = 0, winB = 0, partnersA = 0, partnersB = 0;
    double pairOdds = 1.0;
    int held = 0;                      // the longest hold of a crossing read on the end it enters (Nom::held)
    bool alone = false;                // one fragment crosses: SINGLE's case, and its tests apply too
    std::vector<uint64_t> vouch;       // fragments whose mates face each other over the junction and were counted
    const char* failed = nullptr;
    std::string note;
    // Does this read, by its own qualities, contradict the bridge?
    std::function<bool(int side, const OverRec&, const std::string& want, double strict)> contrary;
};

// Guard: where a read lies on the terminal stretches, its first base possibly beyond the unitig's end.
constexpr int64_t kPlaceShift = int64_t{1} << 20;
inline uint64_t packTerm(uint32_t unitig, bool forward, int64_t lo) {
    const uint64_t l = static_cast<uint64_t>(std::max<int64_t>(0, std::min<int64_t>(lo + kPlaceShift, 0x7ffffffe)));
    return (static_cast<uint64_t>(unitig) << 32) | (forward ? (uint64_t{1} << 31) : 0) | l;
}

inline uint64_t packPlace(uint32_t unitig, bool forward, int64_t lo) {
    const uint64_t l = static_cast<uint64_t>(std::max<int64_t>(0, std::min<int64_t>(lo, 0x7fffffff)));
    return (static_cast<uint64_t>(unitig) << 32) | (forward ? (uint64_t{1} << 31) : 0) | l;
}

// "This is another sequence" against "this sequence, read with errors at the rule's own tolerance"
// (kMaxMismatches in the two windows): the log-odds a mismatch adds and a match takes back.
const double kErrTol = static_cast<double>(kMaxMismatches) / (2.0 * kW);
const double kPerMismatch = std::log(0.75 / kErrTol), kPerMatch = std::log((1.0 - kErrTol) / 0.25);

// The canonical A-mer at s[p, p + kA); false when it holds a non-ACGT base.
bool amerAt(const std::string& s, size_t p, uint64_t& canon, bool& canonIsFwd) {
    uint64_t fwd = 0, rev = 0;
    for (int i = 0; i < kA; ++i) {
        const int c = baseCode(s[p + static_cast<size_t>(i)]);
        if (c < 0) return false;
        fwd = ((fwd << 2) | static_cast<uint64_t>(c)) & kAMask;
        rev = (rev >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kA - 1)));
    }
    canonIsFwd = fwd < rev;
    canon = canonIsFwd ? fwd : rev;
    return true;
}

// The first `n` bases a traversal reads when it enters unitig `seq` at end `e` (the end's IN strand).
std::string inwardPrefix(const std::string& seq, int e, size_t n) {
    n = std::min(n, seq.size());
    return e == 0 ? seq.substr(0, n) : reverseComplement(seq.substr(seq.size() - n));
}

// Same effect as UnitigGraph::addLink (private): record the link on both sides.
void linkEnds(UnitigGraph& g, uint32_t u, int ue, uint32_t v, int ve) {
    const Link a{v, static_cast<uint8_t>(ve)};
    auto& lu = g.nodes[u].ends[ue];
    if (std::find(lu.begin(), lu.end(), a) == lu.end()) lu.push_back(a);
    const Link b{u, static_cast<uint8_t>(ue)};
    auto& lv = g.nodes[v].ends[ve];
    if (std::find(lv.begin(), lv.end(), b) == lv.end()) lv.push_back(b);
}

// Of the candidates (word, number) with their unitig, position and strand those whose word stands once in the graph: an index of them.
template <class Index>
void keepSingle(const UnitigGraph& g, int threads, std::vector<std::pair<uint64_t, uint32_t>>& items, std::vector<uint32_t>& unitig, std::vector<uint32_t>& pos,
                std::vector<uint8_t>& canonIsFwd, Index& ix) {
    std::vector<std::atomic<uint32_t>> count;
    {
        AmerMap all;
        all.build(items);
        count = timesInGraph(g, all, items.size(), threads);
    }
    size_t n = 0;                                      // moved up in place: the number of a candidate is its place
    for (size_t i = 0; i < items.size(); ++i) {
        if (count[i] != 1) continue;
        items[n] = {items[i].first, static_cast<uint32_t>(n)};
        unitig[n] = unitig[i];
        pos[n] = pos[i];
        canonIsFwd[n] = canonIsFwd[i];
        ++n;
    }
    std::vector<std::atomic<uint32_t>>().swap(count);
    items.resize(n);
    ix.map.build(items);
    ix.unitig.assign(unitig.begin(), unitig.begin() + static_cast<long>(n));
    ix.pos.assign(pos.begin(), pos.begin() + static_cast<long>(n));
    ix.canonIsFwd.assign(canonIsFwd.begin(), canonIsFwd.begin() + static_cast<long>(n));
}

// OF: the interior anchors, the depth bins and the control cuts. The cuts are appended to `ends`
// as virtual ends (left end = the unitig up to the cut, right end = the unitig from controlGap
// bases behind it), so the scan treats them with the rule's own anchors, gap and mismatch tests.
void buildCalIndex(const UnitigGraph& g, uint32_t maxReadLen, int gMax, int threads, std::vector<End>& ends, CalIndex& ix) {
    const int K = g.k();
    const uint32_t T = static_cast<uint32_t>(std::max(kW, K - 1));
    ix.margin = std::max(maxReadLen, T);
    ix.block = 1;
    while (ix.block < maxReadLen) ix.block <<= 1;
    // Reads shorter than two windows cross only where the flanks overlap (gMax < 0); the control
    // cuts then overlap by the same number of bases, or no read could ever cross one.
    ix.controlGap = std::max(-(kW - 1), std::min(kW / 2, gMax));
    ix.binBase.assign(g.nodes.size(), kNoBin);
    ix.binCount.assign(g.nodes.size(), 0);

    // Interior anchors: one A-mer every kCalStride bases, kept when it occurs once in the graph.
    std::vector<std::pair<uint64_t, uint32_t>> items;
    std::vector<uint32_t> cu, cp;
    std::vector<uint8_t> cf;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted || U.seq.size() < 2 * static_cast<size_t>(ix.margin) + static_cast<size_t>(kA)) continue;
        const size_t last = U.seq.size() - ix.margin - static_cast<size_t>(kA);
        for (size_t q = ix.margin; q <= last; q += static_cast<size_t>(dsingle::kCalStride)) {
            uint64_t canon = 0;
            bool isFwd = false;
            if (!amerAt(U.seq, q, canon, isFwd)) continue;
            items.push_back({canon, static_cast<uint32_t>(cu.size())});
            cu.push_back(u);
            cp.push_back(static_cast<uint32_t>(q));
            cf.push_back(isFwd ? 1 : 0);
        }
        // Depth bins over the same interior; the last block is left out (reads that start there
        // run past the anchors).
        const uint32_t nb = static_cast<uint32_t>((U.seq.size() - 2 * static_cast<size_t>(ix.margin)) / ix.block);
        if (nb >= 3) {
            ix.binBase[u] = ix.bins;
            ix.binCount[u] = nb - 1;
            ix.bins += nb - 1;
        }
    }
    if (!items.empty()) keepSingle(g, threads, items, cu, cp, cf, ix);

    // Control cuts, evenly spaced over the positions a cut may take. A cut keeps its windows
    // `margin` bases inside the unitig, and two cuts lie further apart than a read can reach.
    const size_t span = static_cast<size_t>(2 * kW + ix.controlGap);
    size_t avail = 0;
    for (const Unitig& U : g.nodes) {
        if (U.deleted || U.seq.size() < 2 * static_cast<size_t>(ix.margin) + span) continue;
        avail += U.seq.size() - 2 * static_cast<size_t>(ix.margin) - span + 1;
    }
    const size_t spacing = std::max<size_t>((avail + dsingle::kControlCuts - 1) / dsingle::kControlCuts,
                                            span + maxReadLen);
    size_t carry = spacing / 2;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted || U.seq.size() < 2 * static_cast<size_t>(ix.margin) + span) continue;
        const size_t here = U.seq.size() - 2 * static_cast<size_t>(ix.margin) - span + 1;
        size_t off = carry;
        for (; off < here; off += spacing) {
            const size_t tip = ix.margin + static_cast<size_t>(kW) + off;       // first base behind the left end
            const size_t in = static_cast<size_t>(static_cast<long>(tip) + ix.controlGap);   // first base of the right end
            End L;
            L.u = u;
            L.e = 1;
            L.cov = U.coverage;
            L.len = tip;
            L.tail = U.seq.substr(tip - T, T);
            L.head = reverseComplement(L.tail);
            L.window = kW;
            End R;
            R.u = u;
            R.e = 0;
            R.cov = U.coverage;
            R.len = U.seq.size() - in;
            R.head = U.seq.substr(in, T);
            R.tail = reverseComplement(R.head);
            R.window = kW;
            ends.push_back(std::move(L));
            ends.push_back(std::move(R));
            ix.cutUnitig.push_back(u);
            ix.cutPos.push_back(static_cast<uint32_t>(tip));
            ++ix.cuts;
        }
        carry = off - here;
    }
}

// OF: the anchors of the terminal stretches of ends[0, nReal).
void buildTermIndex(const UnitigGraph& g, const std::vector<End>& ends, uint32_t nReal, int threads, TermIndex& ix) {
    for (auto& v : ix.endOf) v.assign(g.nodes.size(), -1);
    for (uint32_t i = 0; i < nReal; ++i) ix.endOf[ends[i].e][ends[i].u] = static_cast<int32_t>(i);
    constexpr size_t kBins = static_cast<size_t>(kStretch / kStepBin);
    ix.from.assign(static_cast<size_t>(nReal) + 1, 0);
    for (uint32_t i = 0; i < nReal; ++i)
        ix.from[i + 1] = ix.from[i] + (memplan::lean() ? std::min(kBins, g.nodes[ends[i].u].seq.size() / static_cast<size_t>(kStepBin) + 1) : kBins);
    std::vector<std::pair<uint64_t, uint32_t>> items;
    std::vector<uint32_t> cu, cp;
    std::vector<uint8_t> cf;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        const bool at0 = ix.endOf[0][u] >= 0, at1 = ix.endOf[1][u] >= 0;
        const std::string& s = g.nodes[u].seq;
        if ((!at0 && !at1) || s.size() < static_cast<size_t>(kA)) continue;
        const size_t last = s.size() - static_cast<size_t>(kA);
        for (size_t q = 0; q <= last; q += static_cast<size_t>(dsingle::kCalStride)) {
            if (!(at0 && q < static_cast<size_t>(kStretch)) && !(at1 && last - q < static_cast<size_t>(kStretch))) continue;
            uint64_t canon = 0;
            bool isFwd = false;
            if (!amerAt(s, q, canon, isFwd)) continue;
            items.push_back({canon, static_cast<uint32_t>(cu.size())});
            cu.push_back(u);
            cp.push_back(static_cast<uint32_t>(q));
            cf.push_back(isFwd ? 1 : 0);
        }
    }
    if (!items.empty()) keepSingle(g, threads, items, cu, cp, cf, ix);
}

// Guard: anchors, unique in the graph, wherever the two other indexes have none.
void buildRestIndex(const UnitigGraph& g, const CalIndex& cix, const TermIndex& tix, int threads, RestIndex& ix) {
    std::vector<std::pair<uint64_t, uint32_t>> items;
    std::vector<uint32_t> cu, cp;
    std::vector<uint8_t> cf;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted || U.seq.size() < static_cast<size_t>(kA)) continue;
        const size_t last = U.seq.size() - static_cast<size_t>(kA);
        const bool inner = U.seq.size() >= 2 * static_cast<size_t>(cix.margin) + static_cast<size_t>(kA);
        for (size_t q = 0; q <= last; q += static_cast<size_t>(dsingle::kCalStride)) {
            if (inner && q >= cix.margin && q <= last - cix.margin) continue;
            if ((tix.endOf[0][u] >= 0 && q < static_cast<size_t>(kStretch)) || (tix.endOf[1][u] >= 0 && last - q < static_cast<size_t>(kStretch))) continue;
            uint64_t canon = 0;
            bool isFwd = false;
            if (!amerAt(U.seq, q, canon, isFwd)) continue;
            items.push_back({canon, static_cast<uint32_t>(cu.size())});
            cu.push_back(u);
            cp.push_back(static_cast<uint32_t>(q));
            cf.push_back(isFwd ? 1 : 0);
        }
    }
    if (!items.empty()) keepSingle(g, threads, items, cu, cp, cf, ix);
}

// A pair by place: own start, mate's unitig, end and start.
using Spot = std::array<int64_t, 4>;

// `guardFlag`, `singleFlag` and `tipsFlag`: TESSERACT_SINGLE_GUARD, TESSERACT_DROPOUT_SINGLE and TESSERACT_TIPS.
DropoutBridgeStats bridgeWith(UnitigGraph& g, const SequenceStore& reads, int threads, uint32_t minReads, bool trace,
                              int guardFlag, int singleFlag, int tipsFlag, std::set<uint64_t>& spent) {
    util::Timer timer;
    const long long rss0 = util::currentMemoryBytes();
    long long rssPeak = rss0;
    auto sampleRss = [&] { rssPeak = std::max(rssPeak, util::currentMemoryBytes()); };

    DropoutBridgeStats st;
    st.enabled = true;
    const int K = g.k();
    st.k = K;
    if (threads <= 0) threads = 1;
    if (minReads < 2) minReads = 2;
    st.minReads = minReads;
    // OF (TESSERACT_DROPOUT_SINGLE): 0 = off, 1 = decide, 2 = audit. Off, nothing below differs.
    // A floor above two fragments switches it off: one fragment must not do what two may not.
    // TIPS (TESSERACT_TIPS; below, 4c) decides on the same calibration: it needs the scan of OF, in audit
    // mode where OF itself is off.
    const int tipsMode = minReads > 2 ? 0 : tipsFlag;
    // TESSERACT_SINGLE_GUARD (0 = off) runs the same rule with more evidence in it, whatever the other flag says.
    const int guardMode = minReads > 2 ? 0 : guardFlag;
    const bool guard = guardMode != 0;
    const int ofMode = minReads > 2 ? 0 : guard ? guardMode : singleFlag;
    const int singleMode = ofMode != 0 ? ofMode : (tipsMode != 0 ? 2 : 0);
    // While SINGLE or TIPS acts, a fragment supports one join only: `spent` holds the fragments whose reads
    // cross a join already made, or whose mates vouched for one.
    const bool once = guardMode == 1 || tipsMode == 1;
    const std::set<uint64_t> earlier = once ? spent : std::set<uint64_t>();   // by the stage before the bridge
    st.singleMode = singleMode;
    const double med = g.medianCoverage();
    st.medianCoverage = med;
    const int gMin = -(K - 2);
    const int gMax = static_cast<int>(reads.maxReadLength()) - 2 * kW;

    // ---- 1. eligible dead ends ------------------------------------------------------
    // R5 (TESSERACT_DROPOUT_LOCAL, default off): the depth band is taken around the single-copy
    // depth expected for THIS unitig (theta, or theta x the GC model's expectation) instead of
    // the genome-wide median, which on a library with GC coverage bias leaves no dead end
    // eligible (E. coli library 1: 36 dead ends, 0 eligible).
    const bool dropoutLocal = v18::resolverRules().dropoutLocal;
    std::vector<double> localSingle;
    size_t localOnlyEligible = 0, globalOnlyEligible = 0;
    if (dropoutLocal) {
        localSingle = expectedSingleCopyDepths(g, reads, nullptr);
        if (localSingle.empty()) std::fprintf(stderr, "[dropout-local] enabled=1 no_expected_depth=1 (global band kept)\n");
    }
    std::vector<End> ends;
    std::vector<End> extraEnds;   // OF: dead ends outside the depth band (never seen by the release rule)
    const size_t tailWant = static_cast<size_t>(std::max(kW, K - 1));
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted) continue;
        for (int e = 0; e < 2; ++e) {
            if (!U.ends[e].empty()) continue;
            ++st.deadEnds;
            if (U.seq.size() < static_cast<size_t>(2 * K)) continue;
            const bool globalBand = U.coverage >= 0.4 * med && U.coverage <= 1.6 * med;
            bool inBand = true;
            if (dropoutLocal && u < localSingle.size() && localSingle[u] > 0) {
                const bool localBand = detail::dropoutDepthEligible(U.coverage, localSingle[u]);
                if (localBand && !globalBand) ++localOnlyEligible;
                if (!localBand && globalBand) ++globalOnlyEligible;
                if (ledger::enabled() && localBand != globalBand)
                    ledger::graph(K, 0, "dropout_local", u, static_cast<long long>(U.seq.size()), U.coverage,
                                  med, med > 0 ? U.coverage / med : ledger::kNA, localSingle[u],
                                  static_cast<int>(U.ends[0].size()), static_cast<int>(U.ends[1].size()),
                                  localBand ? "keep" : "refuse",
                                  localBand ? "eligible_on_local_depth_not_global" : "eligible_on_global_depth_not_local");
                if (!localBand) inBand = false;
            } else if (!globalBand) inBand = false;
            if (!inBand && singleMode == 0) continue;
            End en;
            en.u = u;
            en.e = static_cast<uint8_t>(e);
            en.cov = U.coverage;
            en.len = U.seq.size();
            const size_t T = std::min(U.seq.size(), tailWant);
            en.tail = e == 1 ? U.seq.substr(U.seq.size() - T)
                             : reverseComplement(U.seq.substr(0, T));
            en.head = reverseComplement(en.tail);
            en.window = static_cast<int>(std::min<size_t>(kW, T));
            (inBand ? ends : extraEnds).push_back(std::move(en));
        }
    }
    if (dropoutLocal)
        std::fprintf(stderr, "[dropout-local] enabled=1 dead_ends=%zu eligible=%zu local_only=%zu global_only=%zu\n",
                     st.deadEnds, ends.size(), localOnlyEligible, globalOnlyEligible);
    // ends[0, nStd) are the release rule's ends, in its order. OF appends the dead ends outside the
    // band [nStd, nReal) and the control cuts [nReal, ...): the release rule never looks at them.
    const uint32_t nStd = static_cast<uint32_t>(ends.size());
    for (End& en : extraEnds) ends.push_back(std::move(en));
    std::vector<End>().swap(extraEnds);
    const uint32_t nReal = static_cast<uint32_t>(ends.size());
    CalIndex cix;
    if (singleMode != 0) buildCalIndex(g, static_cast<uint32_t>(reads.maxReadLength()), gMax, threads, ends, cix);
    TermIndex tix;
    if (singleMode != 0) buildTermIndex(g, ends, nReal, threads, tix);
    RestIndex rix;
    if (guard) buildRestIndex(g, cix, tix, threads, rix);
    // Guard: the tandems of the interiors (units up to an anchor), from the length on that a junction could need.
    std::vector<std::vector<dsingle::Tandem>> interiorTandems(guard ? g.nodes.size() : 0);
    if (guard) {
        WorkerPool pool;
        for (int t = 0; t < threads; ++t)
            pool.emplace_back([&, t] {
                for (size_t u = static_cast<size_t>(t); u < g.nodes.size(); u += static_cast<size_t>(threads))
                    if (!g.nodes[u].deleted && g.nodes[u].seq.size() >= 2 * static_cast<size_t>(cix.margin) + static_cast<size_t>(kA))
                        interiorTandems[u] = dsingle::tandems(g.nodes[u].seq, static_cast<uint32_t>(kA), dsingle::tandemNeed(2 * static_cast<size_t>(kW), 0));
            });
        for (auto& th : pool) th.join();
    }

    // ---- 2. anchor index --------------------------------------------------------------
    // Every canonical A-mer of every window, then two uniqueness filters: exactly one
    // occurrence over all windows, and exactly one occurrence in the live graph.
    std::vector<Anchor> anchors;
    std::vector<uint64_t> anchorKey;
    std::vector<uint32_t> windowCount;
    std::vector<uint32_t> keptPerEnd;   // anchors each end kept
    AmerMap table;
    {
        NumberOf idx(ends.size() * static_cast<size_t>(kW - kA + 1));
        for (uint32_t i = 0; i < ends.size(); ++i) {
            const End& en = ends[i];
            const std::string& t = en.tail;
            const size_t T = t.size();
            if (en.window < kA) continue;
            const std::string win = t.substr(T - static_cast<size_t>(en.window));
            forEachAmer(win, [&](uint64_t fwd, uint64_t rev, size_t p) {
                const uint64_t canon = fwd < rev ? fwd : rev;
                uint32_t& id = idx[canon];
                if (id != NumberOf::kNew) { ++windowCount[id]; return; }
                id = static_cast<uint32_t>(anchors.size());
                Anchor an;
                an.end = i;
                an.off = static_cast<uint16_t>(static_cast<size_t>(en.window) - p);
                an.canonIsOut = fwd < rev;
                anchors.push_back(an);
                anchorKey.push_back(canon);
                windowCount.push_back(1);
            });
        }
        std::vector<std::pair<uint64_t, uint32_t>> items;
        items.reserve(anchors.size());
        for (uint32_t id = 0; id < anchors.size(); ++id) items.push_back({anchorKey[id], id});
        std::vector<std::atomic<uint32_t>> graphCount;
        {
            AmerMap all;
            all.build(items);
            graphCount = timesInGraph(g, all, anchors.size(), threads);
        }
        keptPerEnd.assign(ends.size(), 0);
        std::vector<Anchor> kept;
        items.clear();
        for (uint32_t id = 0; id < anchors.size(); ++id) {
            if (windowCount[id] != 1 || graphCount[id] != 1) {
                if (anchors[id].end < nStd) ++st.anchorsDropped;
                continue;
            }
            items.push_back({anchorKey[id], static_cast<uint32_t>(kept.size())});
            kept.push_back(anchors[id]);
            ++keptPerEnd[anchors[id].end];
            if (anchors[id].end < nStd) ++st.anchors;
        }
        anchors.swap(kept);
        table.build(items);
        for (uint32_t i = 0; i < nStd; ++i) {
            if (keptPerEnd[i] > 0) ++st.eligible;
            else ++st.endsNoAnchor;
        }
    }
    sampleRss();

    // ---- 3. read scan -------------------------------------------------------------------
    std::vector<Nom> noms;
    // OF: what the same scan collects for the calibration and the one-fragment candidates.
    const size_t pairedReads = reads.pairedReads();
    const uint32_t maxLen = static_cast<uint32_t>(reads.maxReadLength());
    const int zone = std::max(0, gMax) + 1 + 2 * kMaxMismatches;   // junction positions a gap may hide
    std::vector<SingleLocal> slocal(singleMode != 0 ? static_cast<size_t>(threads) : 0);
    std::vector<uint64_t> placeOf;     // per read: unitig, strand and leftmost base of its first interior anchor
    std::vector<uint64_t> facing;      // TIPS, per read: the dead end it runs out to, and the bases from its first one to the tip
    if (tipsMode != 0) facing.assign(reads.size(), kNoPlace);
    std::vector<uint64_t> termOf;      // guard, per read: its place on a terminal stretch (packTerm)
    // One for all threads: reads per depth bin, and per (end, bin of the distance from the tip to the read's far edge).
    std::vector<std::atomic<uint32_t>> bins(singleMode != 0 ? cix.bins : 0), term(singleMode != 0 ? tix.from.back() : 0);
    for (auto* v : {&bins, &term}) for (auto& c : *v) c.store(0, std::memory_order_relaxed);
    if (guard) termOf.assign(reads.size(), kNoPlace);
    if (singleMode != 0) {
        placeOf.assign(reads.size(), kNoPlace);
        for (SingleLocal& sl : slocal) {
            sl.lenHist.assign(static_cast<size_t>(maxLen) + 1, 0);
            sl.jumpSame.assign(static_cast<size_t>(kJumpBins), 0);
            sl.jumpFlip.assign(static_cast<size_t>(kJumpBins), 0);
            sl.leaving.assign((static_cast<size_t>(maxLen) + 1) * (dsingle::kLeaveCap + 1), 0);
            if (guard) sl.breakOverlap.assign(2 * dsingle::kMaxInsert + 1, 0);
            if (guard) sl.tandemReads.assign(dsingle::kTandemKinds * (dsingle::kTandemCap + 1), 0);
            if (guard) sl.tandemOther.assign(dsingle::kTandemKinds * (dsingle::kTandemCap + 1), 0);
        }
    }
    if ((!anchors.empty() || singleMode != 0) && reads.size() > 0) {
        std::vector<std::vector<Nom>> local(static_cast<size_t>(threads));
        std::vector<size_t> localHit(static_cast<size_t>(threads), 0);
        std::vector<size_t> localMaskedHit(static_cast<size_t>(threads), 0);
        // The unitig's own bases beyond a control end, outwards; fn(i, base) returns false to stop.
        auto beyondCut = [&](uint32_t end, auto&& fn) {
            const uint32_t q = (end - nReal) / 2;
            const std::string& s = g.nodes[cix.cutUnitig[q]].seq;
            const long tip = static_cast<long>(cix.cutPos[q]);
            if (((end - nReal) & 1u) == 0) {
                for (size_t i = 0; static_cast<size_t>(tip) + i < s.size(); ++i)
                    if (!fn(i, s[static_cast<size_t>(tip) + i])) return;
            } else {
                for (long x = tip + cix.controlGap - 1, i = 0; x >= 0; --x, ++i) {
                    const int b = baseCode(s[static_cast<size_t>(x)]);
                    if (!fn(static_cast<size_t>(i), b < 0 ? 'N' : codeBase(3 - b))) return;
                }
            }
        };
        auto worker = [&](int tid) {
            auto& out = local[static_cast<size_t>(tid)];
            std::vector<Hit> hits;
            struct CHit { uint32_t id; int32_t pos; bool fwdCanon; };
            std::vector<CHit> chits;
            struct THit { uint32_t unitig; bool forward; int64_t lo; uint32_t pos; };   // lo: unitig place of the read's leftmost base
            std::vector<THit> thits, rhits;
            auto byPlace = [](const THit& x, const THit& y) {
                if (x.unitig != y.unitig) return x.unitig < y.unitig;
                if (x.forward != y.forward) return x.forward < y.forward;
                if (x.lo != y.lo) return x.lo < y.lo;
                return x.pos < y.pos;
            };
            // The placement most of the anchors give: (first of them, how many); v is sorted.
            auto bestPlace = [&](std::vector<THit>& v) {
                ::steady::sort(v.begin(), v.end(), byPlace);
                size_t bestLo = 0, bestN = 0;
                for (size_t a = 0; a < v.size();) {
                    size_t b = a;
                    while (b < v.size() && v[b].unitig == v[a].unitig && v[b].forward == v[a].forward && v[b].lo == v[a].lo) ++b;
                    if (b - a > bestN) { bestN = b - a; bestLo = a; }
                    a = b;
                }
                return std::make_pair(bestLo, bestN);
            };
            SingleLocal* sl = singleMode != 0 ? &slocal[static_cast<size_t>(tid)] : nullptr;
            struct Grp { uint32_t end; bool enter; int32_t implied, first, last; };
            std::vector<Grp> exits, enters;
            for (size_t r = static_cast<size_t>(tid); r < reads.size();
                 r += static_cast<size_t>(threads)) {
                const uint32_t len = reads.length(r);
                if (len < static_cast<uint32_t>(kA)) continue;
                hits.clear();
                chits.clear();
                thits.clear();
                rhits.clear();
                // Rolled THROUGH the corrector's mask (rawBaseAt), as forEachKmerRaw does for the
                // gap filler. correctReads masks from the point where correction stalls to the
                // read's end, so a read that spans a dropout has the far flank masked: with a
                // masked roll the 2x301 sentinel gave 3 nominations from 25,804 anchor-hitting
                // reads. An anchor is an exact 31-mer match to sequence unique in the graph, so
                // reading raw bases here admits no base the graph does not already carry.
                uint64_t fwd = 0, rev = 0;
                for (uint32_t p = 0; p < len; ++p) {
                    const int c = reads.rawBaseAt(r, p);
                    fwd = ((fwd << 2) | static_cast<uint64_t>(c)) & kAMask;
                    rev = (rev >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kA - 1)));
                    if (p + 1 < static_cast<uint32_t>(kA)) continue;
                    const bool fwdCanon = fwd < rev;
                    if (sl) {
                        const uint32_t* cid = cix.map.find(fwdCanon ? fwd : rev);
                        if (cid) chits.push_back({*cid, static_cast<int32_t>(p) + 1 - kA, fwdCanon});
                        const uint32_t* tid2 = tix.map.find(fwdCanon ? fwd : rev);
                        if (tid2) {
                            const bool along = fwdCanon == (tix.canonIsFwd[*tid2] != 0);
                            const int64_t start = static_cast<int64_t>(p) + 1 - kA, at = tix.pos[*tid2];
                            thits.push_back({tix.unitig[*tid2], along,
                                             along ? at - start : at - (static_cast<int64_t>(len) - kA - start), tix.pos[*tid2]});
                        }
                        const uint32_t* rid = guard ? rix.map.find(fwdCanon ? fwd : rev) : nullptr;
                        if (rid) {
                            const bool along = fwdCanon == (rix.canonIsFwd[*rid] != 0);
                            const int64_t start = static_cast<int64_t>(p) + 1 - kA, at = rix.pos[*rid];
                            rhits.push_back({rix.unitig[*rid], along,
                                             along ? at - start : at - (static_cast<int64_t>(len) - kA - start), rix.pos[*rid]});
                        }
                    }
                    const uint32_t* id = table.find(fwdCanon ? fwd : rev);
                    if (!id) continue;
                    const Anchor& an = anchors[*id];
                    const int32_t start = static_cast<int32_t>(p) + 1 - kA;
                    if (an.end < nStd) {
                        for (int32_t x = start; x <= static_cast<int32_t>(p); ++x) {
                            if (reads.baseAt(r, static_cast<uint32_t>(x)) < 0) {
                                ++localMaskedHit[static_cast<size_t>(tid)];
                                break;
                            }
                        }
                    }
                    if (fwdCanon == an.canonIsOut) {
                        hits.push_back({an.end, start + an.off, start, 0});           // exits
                    } else {
                        hits.push_back({an.end, start - (an.off - kA), start, 1});    // enters
                    }
                }
                const uint64_t pairIdOfRead = r < pairedReads ? static_cast<uint64_t>(r >> 1)
                                                              : static_cast<uint64_t>(pairedReads / 2 + (r - pairedReads));
                if (sl) {
                    // OF calibration: the read's place, and whether its interior anchors contradict
                    // the unitig they lie in.
                    ++sl->lenHist[std::min(len, maxLen)];
                    if (len >= static_cast<uint32_t>(2 * kA + dsingle::kCalStride - 1)) ++sl->eligible;
                    if (!chits.empty()) {
                        const CHit& h0 = chits[0];
                        const uint32_t u0 = cix.unitig[h0.id];
                        const bool s0 = h0.fwdCanon == (cix.canonIsFwd[h0.id] != 0);
                        const int64_t p0 = static_cast<int64_t>(cix.pos[h0.id]);
                        const int64_t d0 = s0 ? p0 - h0.pos : p0 + h0.pos;
                        const int64_t lo = s0 ? p0 - h0.pos : p0 + h0.pos + kA - static_cast<int64_t>(len);
                        placeOf[r] = packPlace(u0, s0, lo);
                        if (cix.binBase[u0] != kNoBin && lo >= static_cast<int64_t>(cix.margin)) {
                            const uint64_t b = static_cast<uint64_t>(lo - cix.margin) / cix.block;
                            if (b < cix.binCount[u0]) bins[cix.binBase[u0] + b].fetch_add(1, std::memory_order_relaxed);
                        }
                        if (chits.back().pos - h0.pos >= kA) {
                            ++sl->exposed;
                            int cls = 0;       // 1 indel, 2 local, 3 distant
                            bool flipped = false;
                            int64_t jumpBp = 0;
                            size_t breakAt = 0;
                            for (size_t x = 1; x < chits.size(); ++x) {
                                const CHit& h = chits[x];
                                const uint32_t u = cix.unitig[h.id];
                                const bool sx = h.fwdCanon == (cix.canonIsFwd[h.id] != 0);
                                const int64_t px = static_cast<int64_t>(cix.pos[h.id]);
                                breakAt = x;
                                if (u != u0) { cls = 3; break; }
                                if (sx != s0) { cls = 2; flipped = true; jumpBp = std::llabs(px - p0); break; }
                                const int64_t dd = std::llabs((sx ? px - h.pos : px + h.pos) - d0);
                                if (dd >= kA) { cls = 2; jumpBp = dd; break; }
                                if (dd > 0) cls = 1;
                            }
                            if (cls == 2 && jumpBp / zone >= kJumpBins) cls = 3;   // two places of one unitig
                            if (guard && cls >= 2) {
                                // The last anchor of the first segment and the first of the second, each
                                // extended towards the break as long as the read spells the unitig.
                                size_t last = 0;
                                for (size_t x = 1; x < breakAt; ++x) last = x;
                                auto spelled = [&](const CHit& h, bool up) {   // read bases beyond the anchor that agree
                                    const std::string& us = g.nodes[cix.unitig[h.id]].seq;
                                    const bool along = h.fwdCanon == (cix.canonIsFwd[h.id] != 0);
                                    const int64_t at = cix.pos[h.id];
                                    int n = 0;
                                    for (int64_t q = up ? h.pos + kA : h.pos - 1; q >= 0 && q < static_cast<int64_t>(len); q += up ? 1 : -1, ++n) {
                                        const int64_t x = along ? at + (q - h.pos) : at + kA - 1 - (q - h.pos);
                                        if (x < 0 || x >= static_cast<int64_t>(us.size())) break;
                                        const int b = reads.rawBaseAt(r, static_cast<uint32_t>(q));
                                        if (codeBase(along ? b : 3 - b) != us[static_cast<size_t>(x)]) break;
                                    }
                                    return n;
                                };
                                const int end1 = chits[last].pos + kA + spelled(chits[last], true);
                                const int start2 = chits[breakAt].pos - spelled(chits[breakAt], false);
                                const int m = std::max(-dsingle::kMaxInsert, std::min(dsingle::kMaxInsert, end1 - start2));
                                ++sl->breakOverlap[static_cast<size_t>(m + dsingle::kMaxInsert)];
                            }
                            if (guard && cls < 2 && !interiorTandems[u0].empty()) {
                                // Every tandem with an anchor that starts before it and one that ends behind it: do
                                // the two lie as far apart in the read as in the unitig?
                                const CHit &c1 = chits.front(), &c2 = chits.back();
                                const int64_t pLo = cix.pos[(s0 ? c1 : c2).id], pHi = static_cast<int64_t>(cix.pos[(s0 ? c2 : c1).id]) + kA;
                                const auto& ts = interiorTandems[u0];
                                for (auto it = std::upper_bound(ts.begin(), ts.end(), pLo, [](int64_t v, const dsingle::Tandem& t) { return v < static_cast<int64_t>(t.from); });
                                     it != ts.end() && static_cast<int64_t>(it->from) < pHi; ++it) {
                                    if (static_cast<int64_t>(it->to) >= pHi) continue;
                                    const CHit *left = nullptr, *right = nullptr;   // nearest to the tandem on either side
                                    for (const CHit& h : chits) {
                                        const int64_t at = cix.pos[h.id];
                                        if (at < static_cast<int64_t>(it->from) && (!left || at > static_cast<int64_t>(cix.pos[left->id]))) left = &h;
                                        if (at + kA > static_cast<int64_t>(it->to) && (!right || at < static_cast<int64_t>(cix.pos[right->id]))) right = &h;
                                    }
                                    if (!left || !right) continue;
                                    auto diag = [&](const CHit& h) { return s0 ? static_cast<int64_t>(cix.pos[h.id]) - h.pos : static_cast<int64_t>(cix.pos[h.id]) + h.pos; };
                                    const size_t slot = static_cast<size_t>(dsingle::tandemKind(it->unit)) * (dsingle::kTandemCap + 1) + std::min(it->same, dsingle::kTandemCap);
                                    ++sl->tandemReads[slot];
                                    if (diag(*left) != diag(*right)) ++sl->tandemOther[slot];
                                }
                            }
                            if (cls == 3) ++sl->distant;
                            else if (cls == 2 && flipped) { ++sl->flip; ++sl->jumpFlip[static_cast<size_t>(jumpBp / zone)]; }
                            else if (cls == 2) { ++sl->same; ++sl->jumpSame[static_cast<size_t>(jumpBp / zone)]; }
                            else if (cls == 1) ++sl->indel;
                        }
                    }
                }
                if (thits.empty() && chits.empty() && !rhits.empty()) {
                    const THit& T = rhits[bestPlace(rhits).first];
                    termOf[r] = packTerm(T.unitig, T.forward, T.lo);
                }
                if (sl && !thits.empty()) {
                    // The read on the terminal stretches: the placement most of its anchors give.
                    const auto most = bestPlace(thits);
                    const size_t bestLo = most.first, bestN = most.second;
                    for (size_t a = 0; tipsMode != 0 && a < thits.size();) {   // TIPS: every placement near a tip
                        size_t b = a;
                        while (b < thits.size() && thits[b].unitig == thits[a].unitig && thits[b].forward == thits[a].forward &&
                               thits[b].lo == thits[a].lo) ++b;
                        for (int e = 0; e < 2; ++e) {
                            const int32_t ei = tix.endOf[e][thits[a].unitig];
                            if (ei < 0) continue;
                            const int64_t tip = e == 1 ? static_cast<int64_t>(g.nodes[thits[a].unitig].seq.size()) - thits[a].lo
                                                       : thits[a].lo + static_cast<int64_t>(len);
                            if (tip <= 0 || tip - static_cast<int64_t>(len) >= kW) continue;
                            sl->tips.push_back({static_cast<uint32_t>(ei), static_cast<uint32_t>(r), static_cast<int32_t>(tip),
                                                static_cast<uint8_t>((e == 1) != thits[a].forward)});
                        }
                        a = b;
                    }
                    const THit& T = thits[bestLo];
                    if (guard) termOf[r] = packTerm(T.unitig, T.forward, T.lo);
                    const std::string& us = g.nodes[T.unitig].seq;
                    const int64_t uLen = static_cast<int64_t>(us.size()), rLen = static_cast<int64_t>(len);
                    const int64_t firstAnchor = T.pos, lastAnchor = thits[bestLo + bestN - 1].pos;
                    if (tipsMode != 0) {
                        const int32_t ei = tix.endOf[T.forward ? 1 : 0][T.unitig];
                        const int64_t d = T.forward ? uLen - T.lo : T.lo + rLen;
                        if (ei >= 0 && d > 0 && d < 0x7fffffff) facing[r] = (static_cast<uint64_t>(ei) << 32) | static_cast<uint64_t>(d);
                    }
                    auto baseAlong = [&](int64_t x) {   // the read's base laid on unitig position x
                        const int64_t q = x - T.lo;
                        return codeBase(T.forward ? reads.rawBaseAt(r, static_cast<uint32_t>(q))
                                                  : 3 - reads.rawBaseAt(r, static_cast<uint32_t>(rLen - 1 - q)));
                    };
                    for (int e = 0; e < 2; ++e) {
                        const int32_t ei = tix.endOf[e][T.unitig];
                        if (ei < 0) continue;
                        const int64_t far = e == 1 ? uLen - T.lo : T.lo + rLen;   // tip to the read's far edge
                        if (far > 0 && far / kStepBin < static_cast<int64_t>(tix.bins(static_cast<size_t>(ei))) &&
                            (e == 1 ? T.lo >= 0 : T.lo + rLen <= uLen))
                            term[tix.from[static_cast<size_t>(ei)] + static_cast<size_t>(far / kStepBin)].fetch_add(1, std::memory_order_relaxed);
                        // Away from the tip, from the last anchor on: where does the read become another
                        // sequence? The stretch from there to the read's end (or the unitig's) that
                        // says so best, by the rule's own tolerance.
                        const int64_t step = e == 1 ? -1 : 1;
                        const int64_t begin = e == 1 ? firstAnchor - 1 : lastAnchor + kA;
                        const int64_t stop = e == 1 ? std::max<int64_t>(0, T.lo) - 1 : std::min(uLen, T.lo + rLen);
                        double tail = 0, best = 0;
                        int64_t bestAt = -1;
                        int differ = 0, bestDiffer = 0;
                        for (int64_t x = stop - step; step > 0 ? x >= begin : x <= begin; x -= step) {
                            if (baseAlong(x) != us[static_cast<size_t>(x)]) { tail += kPerMismatch; ++differ; }
                            else tail -= kPerMatch;
                            if (tail > best) { best = tail; bestAt = x; bestDiffer = differ; }
                        }
                        if (bestAt < 0 || bestDiffer <= kMaxMismatches ||
                            best < std::log((1.0 + dsingle::kLossRatio) * static_cast<double>(rLen))) continue;
                        EntryRec en;
                        en.end = static_cast<uint32_t>(ei);
                        en.at = static_cast<int32_t>(std::min<int64_t>(0x7fffffff, e == 1 ? uLen - bestAt : bestAt + 1));
                        if (en.at > kStretch) continue;
                        en.read = static_cast<uint32_t>(r);
                        en.pairId = pairIdOfRead;
                        for (int64_t x = bestAt; x >= T.lo && x < T.lo + rLen && en.seq.size() < kEntrySeq; x += step)
                            en.seq.push_back(baseAlong(x));
                        sl->entries.push_back(std::move(en));
                    }
                }
                if (hits.empty()) continue;
                bool anyStd = nStd == ends.size();
                for (size_t x = 0; !anyStd && x < hits.size(); ++x) anyStd = hits[x].end < nStd;
                if (anyStd) ++localHit[static_cast<size_t>(tid)];
                if (hits.size() < 2 && !sl) continue;
                ::steady::sort(hits.begin(), hits.end(), [](const Hit& x, const Hit& y) {
                    if (x.end != y.end) return x.end < y.end;
                    if (x.enter != y.enter) return x.enter < y.enter;
                    return x.pos < y.pos;
                });
                exits.clear();
                enters.clear();
                for (size_t lo = 0; lo < hits.size();) {
                    size_t hi = lo;
                    while (hi < hits.size() && hits[hi].end == hits[lo].end) ++hi;
                    // hits[lo..hi) share an end; sorted exits first, then enters.
                    const bool anyExit = hits[lo].enter == 0;
                    const bool anyEnter = hits[hi - 1].enter == 1;
                    bool consistent = !(anyExit && anyEnter);
                    for (size_t x = lo + 1; consistent && x < hi; ++x) {
                        if (hits[x].implied != hits[lo].implied) consistent = false;
                    }
                    if (consistent) {
                        Grp gr{hits[lo].end, anyEnter, hits[lo].implied, hits[lo].pos,
                               hits[hi - 1].pos};
                        (anyEnter ? enters : exits).push_back(gr);
                    }
                    lo = hi;
                }
                if (sl) {
                    // OF: every fragment anchored in a terminal window, and what a read shows
                    // beyond the tip of a dead end when it follows the end up to there.
                    for (const Grp& X : exits) {
                        sl->win.push_back({X.end, pairIdOfRead});
                        const End& EI = ends[X.end];
                        const int32_t tip = X.implied, Ti = static_cast<int32_t>(EI.tail.size());
                        if (tip <= 0 || tip >= static_cast<int32_t>(len)) continue;
                        int mm = 0;
                        for (int32_t x = X.first; x < tip && mm <= kMaxMismatches; ++x) {
                            const int32_t t = Ti - (tip - x);
                            if (t < 0) { mm = kMaxMismatches + 1; break; }
                            if (codeBase(reads.rawBaseAt(r, static_cast<uint32_t>(x))) != EI.tail[static_cast<size_t>(t)]) ++mm;
                        }
                        if (mm > kMaxMismatches) continue;
                        if (X.end >= nReal) {   // a control cut: how far the reads differ from the true sequence beyond it
                            size_t n = 0, bad = 0;
                            beyondCut(X.end, [&](size_t i, char want) {
                                if (static_cast<int32_t>(i) >= static_cast<int32_t>(len) - tip) return false;
                                ++n;
                                bad += codeBase(reads.rawBaseAt(r, static_cast<uint32_t>(tip) + static_cast<uint32_t>(i))) != want;
                                return true;
                            });
                            ++sl->leaving[n * (dsingle::kLeaveCap + 1) + std::min(bad, dsingle::kLeaveCap)];
                            continue;
                        }
                        OverRec o;
                        o.end = X.end;
                        o.start = tip;
                        o.leaves = true;
                        o.read = static_cast<uint32_t>(r);
                        o.pairId = pairIdOfRead;
                        o.seq.resize(static_cast<size_t>(static_cast<int32_t>(len) - tip));
                        for (int32_t x = tip; x < static_cast<int32_t>(len); ++x)
                            o.seq[static_cast<size_t>(x - tip)] = codeBase(reads.rawBaseAt(r, static_cast<uint32_t>(x)));
                        sl->over.push_back(std::move(o));
                    }
                    for (const Grp& Y : enters) {
                        sl->win.push_back({Y.end, pairIdOfRead});
                        const End& EJ = ends[Y.end];
                        const int32_t in = Y.implied, Tj = static_cast<int32_t>(EJ.head.size());
                        if (in <= 0 || in >= static_cast<int32_t>(len)) continue;
                        int mm = 0;
                        const int32_t yEnd = std::min<int32_t>(Y.last + kA, static_cast<int32_t>(len));
                        for (int32_t x = in; x < yEnd && mm <= kMaxMismatches; ++x) {
                            const int32_t t = x - in;
                            if (t >= Tj) { mm = kMaxMismatches + 1; break; }
                            if (codeBase(reads.rawBaseAt(r, static_cast<uint32_t>(x))) != EJ.head[static_cast<size_t>(t)]) ++mm;
                        }
                        if (mm > kMaxMismatches) continue;
                        if (Y.end >= nReal) {
                            size_t n = 0, bad = 0;
                            beyondCut(Y.end, [&](size_t i, char want) {
                                if (static_cast<int32_t>(i) >= in) return false;
                                ++n;
                                bad += codeBase(3 - reads.rawBaseAt(r, static_cast<uint32_t>(in) - 1 - static_cast<uint32_t>(i))) != want;
                                return true;
                            });
                            ++sl->leaving[n * (dsingle::kLeaveCap + 1) + std::min(bad, dsingle::kLeaveCap)];
                            continue;
                        }
                        OverRec o;
                        o.end = Y.end;
                        o.start = in;
                        o.read = static_cast<uint32_t>(r);
                        o.pairId = pairIdOfRead;
                        o.seq.resize(static_cast<size_t>(in));
                        for (int32_t x = 0; x < in; ++x)   // reverse complement of read[0, in)
                            o.seq[static_cast<size_t>(in - 1 - x)] =
                                codeBase(3 - reads.rawBaseAt(r, static_cast<uint32_t>(x)));
                        sl->over.push_back(std::move(o));
                    }
                }
                for (const Grp& X : exits) {
                    for (const Grp& Y : enters) {
                        const int32_t tipPos = X.implied;
                        const int32_t inStart = Y.implied;
                        const int32_t gap = inStart - tipPos;
                        if (gap < gMin || gap > gMax) continue;
                        if (tipPos <= 0 || tipPos > static_cast<int32_t>(len) || inStart < 0 ||
                            inStart >= static_cast<int32_t>(len)) continue;
                        const End& EI = ends[X.end];
                        const End& EJ = ends[Y.end];
                        const int32_t Ti = static_cast<int32_t>(EI.tail.size());
                        const int32_t Tj = static_cast<int32_t>(EJ.head.size());
                        int mm = 0;
                        // OUT_i from the first exit hit to the tip.
                        for (int32_t x = X.first; x < tipPos && mm <= kMaxMismatches; ++x) {
                            const int32_t t = Ti - (tipPos - x);
                            if (t < 0) { mm = kMaxMismatches + 1; break; }
                            if (codeBase(reads.rawBaseAt(r, static_cast<uint32_t>(x))) !=
                                EI.tail[static_cast<size_t>(t)]) ++mm;
                        }
                        // IN_j from its start (or the tip, when the flanks overlap and
                        // OUT_i already covered those read bases) to the end of the last hit.
                        const int32_t yEnd = std::min<int32_t>(Y.last + kA, static_cast<int32_t>(len));
                        for (int32_t x = std::max(inStart, tipPos); x < yEnd && mm <= kMaxMismatches; ++x) {
                            const int32_t t = x - inStart;
                            if (t >= Tj) { mm = kMaxMismatches + 1; break; }
                            if (codeBase(reads.rawBaseAt(r, static_cast<uint32_t>(x))) !=
                                EJ.head[static_cast<size_t>(t)]) ++mm;
                        }
                        if (mm > kMaxMismatches) continue;
                        Nom n;
                        n.g = gap;
                        n.read = static_cast<uint32_t>(r);
                        n.pairId = pairIdOfRead;
                        n.mm = static_cast<uint8_t>(mm);
                        n.key = tipPos;
                        std::string gs;
                        if (gap > 0) {
                            gs.resize(static_cast<size_t>(gap));
                            for (int32_t x = tipPos; x < inStart; ++x) {
                                gs[static_cast<size_t>(x - tipPos)] =
                                    codeBase(reads.rawBaseAt(r, static_cast<uint32_t>(x)));
                                if (reads.baseAt(r, static_cast<uint32_t>(x)) < 0 &&
                                    n.rawVotes < 0xffff) ++n.rawVotes;
                            }
                        }
                        if (X.end <= Y.end) {
                            n.a = X.end; n.b = Y.end; n.strand = 0; n.gap = std::move(gs);
                        } else {
                            n.a = Y.end; n.b = X.end; n.strand = 1; n.gap = reverseComplement(gs);
                        }
                        if (n.b < nStd) { out.push_back(std::move(n)); continue; }   // the release rule's nominations
                        // OF: a pair with a dead end outside the band, or two control ends. A dead end
                        // paired with a control end is a read that leaves the end into a unitig interior.
                        if (n.a >= nReal) sl->ctl.push_back(std::move(n));
                        else if (n.b < nReal) sl->xout.push_back(std::move(n));
                        else ++sl->mixed;
                    }
                }
            }
        };
        WorkerPool pool;
        pool.reserve(static_cast<size_t>(threads));
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
        for (auto& th : pool) th.join();
        for (int t = 0; t < threads; ++t) {
            st.readsHit += localHit[static_cast<size_t>(t)];
            st.maskedHits += localMaskedHit[static_cast<size_t>(t)];
            for (Nom& n : local[static_cast<size_t>(t)]) noms.push_back(std::move(n));
            std::vector<Nom>().swap(local[static_cast<size_t>(t)]);
        }
    }
    sampleRss();
    // Deterministic whatever the thread count.
    ::steady::sort(noms.begin(), noms.end(), [](const Nom& x, const Nom& y) {
        if (x.a != y.a) return x.a < y.a;
        if (x.b != y.b) return x.b < y.b;
        return x.read < y.read;
    });
    st.nominations = noms.size();

    // ---- 4. acceptance ------------------------------------------------------------------
    struct Group { size_t lo, hi; std::vector<size_t> byPair; };
    std::vector<Group> groups;
    for (size_t lo = 0; lo < noms.size();) {
        size_t hi = lo;
        while (hi < noms.size() && noms[hi].a == noms[lo].a && noms[hi].b == noms[lo].b) ++hi;
        Group gr{lo, hi, {}};
        // Sorted by read id, hence by pair id: keep the first read of each pair.
        for (size_t x = lo; x < hi; ++x) {
            if (gr.byPair.empty() || noms[gr.byPair.back()].pairId != noms[x].pairId)
                gr.byPair.push_back(x);
        }
        groups.push_back(std::move(gr));
        lo = hi;
    }
    st.pairsNominated = groups.size();
    // A partner with >= 2 distinct pairs is a competitor, whatever else it fails.
    std::vector<uint32_t> strong(ends.size(), 0);
    for (const Group& gr : groups) {
        if (gr.byPair.size() < 2) continue;
        const Nom& n = noms[gr.lo];
        ++strong[n.a];
        if (n.b != n.a) ++strong[n.b];
    }

    // TIPS: the distance of a bridge is what a crossing read says, and where the path a bridge would write
    // agrees with itself at a shift across the junction only a read that holds the whole array and
    // leaves it on both sides says it (tip_overlap.h). All three rules of this stage ask it while TIPS acts.
    const double pinAlpha = 1.0 / (1.0 + dsingle::kLossRatio);
    auto pinned = [&](const End& A, const End& B, int gap, const std::string& between, const Nom* from, const Nom* to, double floorErr, size_t* seen, bool keepB = false) {
        const size_t flank = 2 * static_cast<size_t>(maxLen);
        auto inwards = [&](const End& E) {   // with the last bases as this rule writes them
            std::string s = inwardPrefix(g.nodes[E.u].seq, E.e, flank);
            const size_t n = std::min(s.size(), E.head.size());
            return s.replace(0, n, E.head, 0, n);
        };
        const std::string left = inwards(A), right = inwards(B);
        const int tipA = static_cast<int>(left.size());
        // Where the tips overlap the path shows a's bases, or b's.
        const size_t shared = gap < 0 ? static_cast<size_t>(-gap) : 0;
        const std::string path = keepB ? reverseComplement(left).substr(0, left.size() - std::min(left.size(), shared)) + between + right
                                       : reverseComplement(left) + between + right.substr(std::min(right.size(), shared));
        const std::vector<tipov::SelfShift> shifts = tipov::selfShifts(path, tipA, tipA + gap, static_cast<int>(maxLen), pinAlpha);
        if (seen) *seen = shifts.size();
        if (shifts.empty()) return true;
        for (const Nom* n = from; n != to; ++n) {
            if (n->g != gap) continue;
            const uint32_t len = reads.length(n->read);
            std::string s(len, 'N');
            std::vector<double> e(len, 0.0);
            for (uint32_t p = 0; p < len; ++p) {
                const uint32_t q = n->strand ? len - 1 - p : p;
                const int c = tipov::sequencedBase(reads, n->read, q);
                s[p] = codeBase(n->strand ? 3 - c : c);
                e[p] = std::max(floorErr, tipov::sequencedError(reads, n->read, q));
            }
            const int at = n->strand == 0 ? tipA - n->key : tipA + gap - static_cast<int>(len) + n->key;
            if (tipov::pinsDistance(s, e, at, path, tipA, tipA + gap, shifts, pinAlpha)) return true;
        }
        return false;
    };

    // TIPS: one molecule copied comes back with R1 and R2 swapped as often as not. Where both its mates
    // cross, the smaller of their two starts names it, whichever mate comes first.
    auto startOf = [](const Nom& n) { return std::pair<int, int32_t>{n.strand, n.key}; };

    struct Accepted {
        uint32_t a, b; int32_t g; std::string consensus; size_t reads, pairs, frags, modal;
        int single = -1;   // OF: index of its junction record, -1 for the release rule's bridges
    };
    std::vector<Accepted> accepted;
    for (const Group& gr : groups) {
        const Nom& n0 = noms[gr.lo];
        const End& EA = ends[n0.a];
        const End& EB = ends[n0.b];
        const size_t nReads = gr.hi - gr.lo;
        const size_t nPairs = gr.byPair.size();
        std::vector<size_t> frags;
        {
            std::set<std::pair<int, int32_t>> seen;
            for (size_t x : gr.byPair) {
                std::pair<int, int32_t> start{noms[x].strand, noms[x].key};
                if (tipsMode == 1)
                    for (size_t y = x + 1; y < gr.hi && noms[y].pairId == noms[x].pairId; ++y) start = std::min(start, startOf(noms[y]));
                if (seen.insert(start).second) frags.push_back(x);
            }
        }
        std::map<int32_t, size_t> gCount;
        for (size_t x : frags) ++gCount[noms[x].g];
        int32_t mode = 0;
        size_t modal = 0;
        for (const auto& kv : gCount) {
            if (kv.second > modal) { modal = kv.second; mode = kv.first; }
        }
        // M10 (TESSERACT_LEDGER, report-only): one row per bridge decision between two dead
        // ends that at least two read pairs nominate. pairs_from = distinct pairs, thread_reads
        // = distinct fragments spanning the dropout; the split column carries the rest.
        auto ledgerRow = [&](const char* decision, const char* why) {
            if (!ledger::enabled() || nPairs < 2) return;
            char detail[224];
            std::snprintf(detail, sizeof detail,
                          "gap=%d;reads=%zu;modal=%zu;cov_a=%.2f;cov_b=%.2f;len_a=%zu;len_b=%zu;partners_a=%u;partners_b=%u",
                          static_cast<int>(mode), nReads, modal, EA.cov, EB.cov, EA.len, EB.len,
                          strong[n0.a], strong[n0.b]);
            const uint64_t jkey = ledger::key::join(g.nodes[EA.u].seq, EA.e, g.nodes[EB.u].seq, EB.e, K);
            ledger::join(K, "dropout", EA.u, EA.e, EB.u, EB.e, static_cast<double>(nPairs), ledger::kNA, -1,
                         ledger::kNA, static_cast<long long>(frags.size()), detail, decision, why, jkey);
            if (dmaudit::on()) {   // v1.8 SC: matrix audit, reads only
                dm::Features gf;
                gf.gap_kind = 3;   // gap_bridge
                gf.votes = static_cast<double>(nPairs);
                gf.len_bp = static_cast<double>(mode);
                dmaudit::gap("dropout", K, 0, EA.u, EA.e, EB.u, EB.e, jkey, decision, gf, [&]() {
                    dmaudit::ObjectSeq o;
                    const std::string& sa = g.nodes[EA.u].seq;
                    const std::string& sb = g.nodes[EB.u].seq;
                    const std::string a = EA.e == 1 ? sa : reverseComplement(sa);
                    const std::string b = EB.e == 0 ? sb : reverseComplement(sb);
                    o.a = a.size() > 150 ? a.substr(a.size() - 150) : a;
                    o.b = b.size() > 150 ? b.substr(0, 150) : b;
                    return o;
                });
            }
        };
        auto refuse = [&](size_t& counter, const char* why) {
            ++counter;
            ledgerRow("refuse", why);
            if (trace && nPairs >= minReads) {
                std::fprintf(stderr,
                             "[dropoutbridge-refused] reason=%s a=%u:%d b=%u:%d gap=%d reads=%zu "
                             "pairs=%zu frags=%zu modal=%zu cov_a=%.2f cov_b=%.2f len_a=%zu len_b=%zu\n",
                             why, EA.u, EA.e, EB.u, EB.e, static_cast<int>(mode), nReads, nPairs,
                             frags.size(), modal, EA.cov, EB.cov, EA.len, EB.len);
            }
        };
        if (nPairs < minReads) { refuse(st.refMinReads, "minreads"); continue; }
        if (frags.size() < minReads) { refuse(st.refDup, "dup"); continue; }
        if (modal < minReads || 3 * modal < 2 * frags.size()) { refuse(st.refModal, "modal"); continue; }
        std::string consensus;
        size_t rawVotes = 0;
        if (mode > 0) {
            std::vector<const Nom*> modalNoms;
            for (size_t x : frags) {
                if (noms[x].g == mode) { modalNoms.push_back(&noms[x]); rawVotes += noms[x].rawVotes; }
            }
            bool ok = true;
            consensus.resize(static_cast<size_t>(mode));
            for (size_t p = 0; ok && p < static_cast<size_t>(mode); ++p) {
                size_t cnt[4] = {0, 0, 0, 0};
                for (const Nom* m : modalNoms) {
                    const int c = baseCode(m->gap[p]);
                    if (c >= 0) ++cnt[c];
                }
                int best = 0;
                for (int c = 1; c < 4; ++c) if (cnt[c] > cnt[best]) best = c;
                if (3 * cnt[best] < 2 * modalNoms.size()) ok = false;
                consensus[p] = codeBase(best);
            }
            if (!ok) { refuse(st.refConsensus, "consensus"); continue; }
        }
        if (strong[n0.a] > 1 || strong[n0.b] > 1) { refuse(st.refCompeting, "competing"); continue; }
        const size_t o = mode < 0 ? static_cast<size_t>(-mode) : 0;
        if (mode < 0) {
            if (o >= EA.tail.size() || o >= EB.head.size() ||
                EA.tail.compare(EA.tail.size() - o, o, EB.head, 0, o) != 0) {
                refuse(st.refOverlap, "overlap");
                continue;
            }
        }
        {
            const std::string winA = EA.tail.substr(EA.tail.size() - static_cast<size_t>(EA.window));
            const size_t wb = static_cast<size_t>(EB.window);
            const std::string winB = o < wb ? EB.head.substr(o, wb - o) : std::string();
            if (lowComplexity(winA + consensus + winB)) { refuse(st.refLowComplexity, "lowcx"); continue; }
        }
        if (EA.u == EB.u) { refuse(st.refSelf, "self"); continue; }
        if (tipsMode == 1 && !pinned(EA, EB, mode, consensus, &noms[gr.lo], &noms[gr.lo] + nReads, 0.0, nullptr)) {
            std::fprintf(stderr, "[tips-distance] rule=bridge a=%u:%d b=%u:%d gap=%d frags=%zu refused=copy_number_open junction=%s|%s|%s\n", EA.u, EA.e, EB.u, EB.e, static_cast<int>(mode),
                         frags.size(), EA.tail.substr(EA.tail.size() - static_cast<size_t>(EA.window)).c_str(), consensus.c_str(), EB.head.substr(std::min(o, EB.head.size()), static_cast<size_t>(EB.window)).c_str());
            refuse(st.refModal, "copy_number_open");
            continue;
        }
        if (once && !earlier.empty()) {
            // Fragments that a stage before this one joined other ends by are no evidence here.
            const size_t fresh = static_cast<size_t>(std::count_if(frags.begin(), frags.end(), [&](size_t x) { return noms[x].g == mode && !earlier.count(noms[x].pairId); }));
            if (fresh < minReads) { refuse(st.refDup, "fragment_spent"); continue; }
        }
        st.rawGapVotes += rawVotes;
        if (once) for (size_t x = gr.lo; x < gr.hi; ++x) spent.insert(noms[x].pairId);
        accepted.push_back({n0.a, n0.b, mode, std::move(consensus), nReads, nPairs, frags.size(), modal});
    }
    sampleRss();

    // ---- 4b. OF (TESSERACT_DROPOUT_SINGLE): end pairs that exactly ONE fragment nominates --------
    // Decided by dsingle::decide() on the calibration this scan collected. Mode 2 prints every
    // decision and changes nothing; mode 1 appends the approved pairs to `accepted`, behind the
    // release rule's own, so its bridges keep their unitig ids.
    std::vector<dsingle::Junction> singleJunctions;
    if (singleMode != 0) {
        dsingle::Calibration cal;
        double rateAway = -1, rateAwayEnd = -1;   // stray pairs per pair, lower bounds; < 0: not measured
        cal.anchor = kA;
        cal.window = kW;
        cal.maxMismatches = kMaxMismatches;
        cal.gapMax = gMax;
        cal.controlGap = cix.controlGap;
        cal.guard = guard;
        cal.gapMin = gMin;
        cal.kmer = K;
        cal.blockBase = static_cast<double>(cix.block);
        cal.lenHist.assign(static_cast<size_t>(maxLen) + 1, 0.0);
        cal.zone = zone;
        cal.maxReadLen = static_cast<int>(maxLen);
        cal.sameJump.assign(static_cast<size_t>(kJumpBins), 0.0);
        cal.flipJump.assign(static_cast<size_t>(kJumpBins), 0.0);
        std::vector<std::pair<uint32_t, uint64_t>> win;
        std::vector<OverRec> over;
        std::vector<Nom> xnoms, cnoms;
        std::vector<TipRead> tipReads;
        uint64_t mixed = 0;
        std::vector<EntryRec> entries;
        cal.leaving.assign(static_cast<size_t>(maxLen) + 1, std::vector<double>(dsingle::kLeaveCap + 1, 0.0));
        for (SingleLocal& sl : slocal) {
            for (size_t x = 0; x < sl.leaving.size(); ++x)
                cal.leaving[x / (dsingle::kLeaveCap + 1)][x % (dsingle::kLeaveCap + 1)] += static_cast<double>(sl.leaving[x]);
            for (EntryRec& en : sl.entries) entries.push_back(std::move(en));
            if (guard) {
                cal.breakOverlap.resize(sl.breakOverlap.size(), 0.0);
                cal.tandemReads.resize(dsingle::kTandemKinds, std::vector<double>(dsingle::kTandemCap + 1, 0.0));
                cal.tandemOther.resize(dsingle::kTandemKinds, std::vector<double>(dsingle::kTandemCap + 1, 0.0));
                for (size_t x = 0; x < sl.tandemReads.size(); ++x) {
                    cal.tandemReads[x / (dsingle::kTandemCap + 1)][x % (dsingle::kTandemCap + 1)] += static_cast<double>(sl.tandemReads[x]);
                    cal.tandemOther[x / (dsingle::kTandemCap + 1)][x % (dsingle::kTandemCap + 1)] += static_cast<double>(sl.tandemOther[x]);
                }
                for (size_t x = 0; x < sl.breakOverlap.size(); ++x) cal.breakOverlap[x] += static_cast<double>(sl.breakOverlap[x]);
            }
            std::vector<uint32_t>().swap(sl.leaving);
            std::vector<EntryRec>().swap(sl.entries);
            for (size_t x = 0; x < sl.lenHist.size(); ++x) cal.lenHist[x] += static_cast<double>(sl.lenHist[x]);
            cal.eligibleReads += static_cast<double>(sl.eligible);
            cal.exposedReads += static_cast<double>(sl.exposed);
            cal.chimericDistant += static_cast<double>(sl.distant);
            cal.chimericSame += static_cast<double>(sl.same);
            cal.chimericFlip += static_cast<double>(sl.flip);
            cal.indelReads += static_cast<double>(sl.indel);
            mixed += sl.mixed;
            for (size_t x = 0; x < cal.sameJump.size(); ++x) {
                cal.sameJump[x] += static_cast<double>(sl.jumpSame[x]);
                cal.flipJump[x] += static_cast<double>(sl.jumpFlip[x]);
            }
            win.insert(win.end(), sl.win.begin(), sl.win.end());
            for (OverRec& o : sl.over) over.push_back(std::move(o));
            for (Nom& n : sl.xout) xnoms.push_back(std::move(n));
            tipReads.insert(tipReads.end(), sl.tips.begin(), sl.tips.end());
            std::vector<TipRead>().swap(sl.tips);
            for (Nom& n : sl.ctl) cnoms.push_back(std::move(n));
            std::vector<uint64_t>().swap(sl.lenHist);
            std::vector<std::pair<uint32_t, uint64_t>>().swap(sl.win);
            std::vector<OverRec>().swap(sl.over);
            std::vector<Nom>().swap(sl.xout);
            std::vector<Nom>().swap(sl.ctl);
        }
        {
            double bases = 0;
            for (size_t L = 0; L < cal.lenHist.size(); ++L) {
                cal.reads += cal.lenHist[L];
                bases += cal.lenHist[L] * static_cast<double>(L);
            }
            cal.meanReadLen = cal.reads > 0 ? bases / cal.reads : 0;
        }
        // Fragments anchored in each terminal window.
        ::steady::sort(win.begin(), win.end());
        win.erase(std::unique(win.begin(), win.end()), win.end());
        std::vector<uint32_t> winOf(ends.size(), 0);
        for (const auto& x : win) ++winOf[x.first];
        std::vector<std::pair<uint32_t, uint64_t>>().swap(win);
        cal.deadEnds = static_cast<int>(nReal);
        for (uint32_t i = 0; i < nReal; ++i) cal.windowMass += static_cast<double>(winOf[i]);
        // Spread of the depth between adjacent blocks of one unitig, per block size.
        {
            size_t agg = 1;
            for (int level = 0; level < dsingle::kDepthLevels; ++level, agg *= 4) {
                std::vector<double> dev;
                std::vector<double> counting;   // of each pair of blocks; the median, as empty blocks would swamp the mean
                for (uint32_t u = 0; u < cix.binBase.size(); ++u) {
                    if (cix.binBase[u] == kNoBin) continue;
                    const size_t blocks = cix.binCount[u] / agg;
                    for (size_t t = 0; t + 1 < blocks; t += 2) {
                        double n1 = 0, n2 = 0;
                        for (size_t x = 0; x < agg; ++x) {
                            n1 += static_cast<double>(bins[cix.binBase[u] + t * agg + x]);
                            n2 += static_cast<double>(bins[cix.binBase[u] + (t + 1) * agg + x]);
                        }
                        dev.push_back(std::fabs(std::log((n1 + 0.5) / (n2 + 0.5))));
                        counting.push_back(1.0 / (n1 + 0.5) + 1.0 / (n2 + 0.5));
                    }
                }
                cal.depthPairs[level] = static_cast<int>(dev.size());
                if (dev.empty()) continue;
                ::steady::sort(dev.begin(), dev.end());
                ::steady::sort(counting.begin(), counting.end());
                const double sampling = counting[counting.size() / 2];
                const double sd = 1.4826 * dev[dev.size() / 2];   // robust sd of the log ratio
                const double var = (sd * sd - sampling) / 2.0;
                cal.depthSigma[level] = var > 0 ? std::sqrt(var) : 0.0;
                // What the counting error alone could hide: the standard error of that variance.
                cal.depthSigmaErr[level] = std::sqrt(sampling * std::sqrt(2.0 / static_cast<double>(dev.size())) / 2.0);
            }
        }
        // Fragment lengths, from the pairs whose two reads lie in one unitig interior and face
        // each other: the reach a mate may have.
        double fragReach = kReachFallback;
        size_t fragPairs = 0;
        int fragMedian = 0;
        std::vector<uint32_t> hist(65536, 0);
        std::vector<double> fragHist;      // guard: the lengths themselves; empty when they are too few to know
        {
            for (size_t r = 0; r + 1 < pairedReads; r += 2) {
                const uint64_t x = placeOf[r], y = placeOf[r + 1];
                if (x == kNoPlace || y == kNoPlace || (x >> 32) != (y >> 32)) continue;
                const bool fx = (x >> 31) & 1, fy = (y >> 31) & 1;
                if (fx == fy) continue;
                const int64_t lf = static_cast<int64_t>((fx ? x : y) & 0x7fffffff);
                const int64_t lr = static_cast<int64_t>((fx ? y : x) & 0x7fffffff);
                const int64_t frag = lr + static_cast<int64_t>(reads.length(fx ? r + 1 : r)) - lf;
                if (frag <= 0 || frag >= 65536) continue;
                ++hist[static_cast<size_t>(frag)];
                ++fragPairs;
            }
            if (fragPairs >= static_cast<size_t>(dsingle::kMinControls)) {
                size_t seen = 0;
                for (size_t L = 0; L < hist.size(); ++L) {
                    seen += hist[L];
                    if (2 * seen >= fragPairs) { fragMedian = static_cast<int>(L); break; }
                }
                std::vector<uint32_t> dev(65536, 0);
                for (size_t L = 0; L < hist.size(); ++L)
                    dev[static_cast<size_t>(std::abs(static_cast<int>(L) - fragMedian))] += hist[L];
                size_t mad = 0;
                seen = 0;
                for (size_t L = 0; L < dev.size(); ++L) {
                    seen += dev[L];
                    if (2 * seen >= fragPairs) { mad = L; break; }
                }
                // median + 4 robust sd, the resolver's "mean + 4 sd"
                fragReach = static_cast<double>(fragMedian) + 4.0 * 1.4826 * static_cast<double>(mad);
                if (guard) fragHist.assign(hist.begin(), hist.end());
            }
        }
        cal.fragMedian = fragMedian;

        // ---- guard: pairs whose two reads lie in different places ----------------------------------
        // A read points out of one end of its unitig, `out` bases from its first base to that tip. Its
        // mate belongs on the same unitig, or behind that end.
        struct Side { uint32_t unitig; int end; int64_t out, in; };   // in: from the read's first base back to the other tip
        struct PairRec { uint32_t end; Side own, mate; uint64_t pairId; };
        std::vector<PairRec> leaving, entering;    // by dead end: fragments that leave its tip; that lie in its stretch and point away
        // Pairs that could have shown a stray mate: reads that leave each tip; reads of each stretch that point
        // away from the tip, by distance. And, by distance, every read that points out of a tip.
        std::vector<uint32_t> awayTrials(guard ? nReal : 0, 0), enterTrials(guard ? tix.from.back() : 0, 0);
        std::vector<std::pair<uint32_t, int32_t>> outward;
        const double reach = fragReach;
        // A pair that faces itself on one unitig is no stray for being somewhat long: twice the spread that `reach` allows.
        const double homeReach = 2.0 * reach - static_cast<double>(fragMedian);
        {
            auto sideOf = [&](size_t r, Side& s) {
                bool f;
                int64_t lo;
                const int64_t L = static_cast<int64_t>(reads.length(r));
                if (guard && termOf[r] != kNoPlace) {
                    s.unitig = static_cast<uint32_t>(termOf[r] >> 32);
                    f = (termOf[r] >> 31) & 1;
                    lo = static_cast<int64_t>(termOf[r] & 0x7fffffff) - kPlaceShift;
                } else if (placeOf[r] != kNoPlace) {
                    s.unitig = static_cast<uint32_t>(placeOf[r] >> 32);
                    f = (placeOf[r] >> 31) & 1;
                    lo = static_cast<int64_t>(placeOf[r] & 0x7fffffff);
                } else {
                    return false;
                }
                const int64_t uLen = static_cast<int64_t>(g.nodes[s.unitig].seq.size());
                s.end = f ? 1 : 0;
                s.out = f ? uLen - lo : lo + L;
                s.in = uLen - s.out;
                return true;
            };
            for (size_t r = 0; guard && r + 1 < pairedReads; r += 2) {
                Side a, b;
                const bool hasA = sideOf(r, a), hasB = sideOf(r + 1, b);
                for (int side = 0; side < 2; ++side) {
                    if (!(side ? hasB : hasA)) continue;
                    const Side& x = side ? b : a;
                    if (tix.endOf[x.end][x.unitig] >= 0 && x.out > 0 && static_cast<double>(x.out) <= reach)
                        outward.push_back({static_cast<uint32_t>(tix.endOf[x.end][x.unitig]), static_cast<int32_t>(x.out)});
                }
                if (!hasA || !hasB) continue;
                const int64_t uLen = static_cast<int64_t>(g.nodes[a.unitig].seq.size());
                const int64_t frag = a.out + b.out - uLen;
                const bool home = a.unitig == b.unitig && a.end != b.end && frag > 0 && static_cast<double>(frag) <= homeReach;
                for (int side = 0; side < 2; ++side) {
                    const Side& x = side ? b : a;
                    const Side& y = side ? a : b;
                    const bool deep = static_cast<double>(x.out) > reach;     // the fragment cannot leave the unitig
                    const bool toEnd = static_cast<double>(y.out) <= reach;
                    if (deep) {
                        // The background is taken away from every dead end's stretch.
                        const int32_t behind = tix.endOf[1 - x.end][x.unitig];
                        if (behind < 0 || x.in > kStretch) {
                            cal.interiorPairs += 1;
                            if (!home) { cal.interiorAway += 1; cal.interiorAwayEnd += toEnd; }
                        } else {
                            const size_t bin = static_cast<size_t>(std::max<int64_t>(0, x.in) / kStepBin);
                            if (bin < tix.bins(static_cast<size_t>(behind))) ++enterTrials[tix.from[static_cast<size_t>(behind)] + bin];
                            if (!home) entering.push_back({static_cast<uint32_t>(behind), x, y, static_cast<uint64_t>(r >> 1)});
                        }
                    } else if (tix.endOf[x.end][x.unitig] >= 0) {
                        ++awayTrials[static_cast<size_t>(tix.endOf[x.end][x.unitig])];
                        if (!home) leaving.push_back({static_cast<uint32_t>(tix.endOf[x.end][x.unitig]), x, y, static_cast<uint64_t>(r >> 1)});
                    }
                }
            }
            ::steady::sort(outward.begin(), outward.end());
            auto byEnd = [](const PairRec& x, const PairRec& y) { return x.end != y.end ? x.end < y.end : x.pairId < y.pairId; };
            ::steady::sort(leaving.begin(), leaving.end(), byEnd);
            ::steady::sort(entering.begin(), entering.end(), byEnd);
        }
        auto pairsOf = [](const std::vector<PairRec>& v, uint32_t end) {
            auto lo = std::lower_bound(v.begin(), v.end(), end, [](const PairRec& x, uint32_t e) { return x.end < e; });
            auto hi = lo;
            while (hi != v.end() && hi->end == end) ++hi;
            return std::make_pair(lo, hi);
        };

        auto outwardOf = [&](uint32_t end) {   // reads that point out of the tip, by distance
            std::vector<double> out(static_cast<size_t>(reach) + 1, 0.0);
            for (auto it = std::lower_bound(outward.begin(), outward.end(), std::make_pair(end, int32_t{0})); it != outward.end() && it->first == end; ++it)
                out[static_cast<size_t>(it->second)] += 1.0;
            return out;
        };

        // ---- a second entry into the terminal sequence of an end ---------------------------------
        // One fragment that becomes another sequence within kShortRepeat of the tip, or two or more
        // that do so at one place and into one sequence further up. Of the latter a deep library
        // shows a few by chance (errors that repeat, minor variants): entryNull is how many of at
        // least the same share of the local depth the stretches of the OTHER ends lead one to expect
        // between the tip and that place. The place reported is the one hardest to explain by chance.
        ::steady::sort(entries.begin(), entries.end(), [](const EntryRec& x, const EntryRec& y) {
            if (x.end != y.end) return x.end < y.end;
            if (x.at != y.at) return x.at < y.at;
            return x.read < y.read;
        });
        std::vector<int> entryFrags(nReal, 0), entryAt(nReal, 0);
        std::vector<double> entryNull(nReal, 0.0);
        std::vector<char> entryVeto(nReal, 0);
        std::vector<std::vector<dsingle::EntryPlace>> entryPlaces(nReal);
        struct EntryGroup { uint32_t end; int at, frags; double share; };
        std::vector<EntryGroup> groups;
        std::vector<char> used(entries.size(), 0);
        for (size_t lo = 0; lo < entries.size();) {
            size_t hi = lo;
            while (hi < entries.size() && entries[hi].end == entries[lo].end) ++hi;
            const uint32_t i = entries[lo].end;
            const double depth = std::max(1e-9, ends[i].cov);
            for (size_t x = lo; x < hi; ++x) {
                if (used[x]) continue;
                std::set<uint64_t> frags{entries[x].pairId};
                for (size_t y = x + 1; y < hi && entries[y].at <= entries[x].at + kMaxMismatches; ++y) {
                    // Aligned on the unitig: the later one starts (at_y - at_x) bases further up.
                    const size_t shift = static_cast<size_t>(entries[y].at - entries[x].at);
                    double odds = 0;
                    for (size_t z = 0; z + shift < entries[x].seq.size() && z < entries[y].seq.size(); ++z)
                        odds += entries[x].seq[z + shift] == entries[y].seq[z] ? kPerMatch : -kPerMismatch;
                    if (odds > std::log(1.0 + dsingle::kLossRatio)) { frags.insert(entries[y].pairId); used[y] = 1; }
                }
                if (entries[x].at <= static_cast<int32_t>(dsingle::kShortRepeat)) {
                    if (static_cast<int>(frags.size()) > entryFrags[i]) { entryFrags[i] = static_cast<int>(frags.size()); entryAt[i] = entries[x].at; }
                } else if (frags.size() >= 2) {
                    groups.push_back({i, entries[x].at, static_cast<int>(frags.size()), static_cast<double>(frags.size()) / depth});
                }
            }
            lo = hi;
        }
        double stretchSum = 0;
        auto stretchOf = [&](uint32_t i) {
            return std::max(0.0, static_cast<double>(std::min<size_t>(ends[i].len, static_cast<size_t>(kStretch))) - dsingle::kShortRepeat);
        };
        for (uint32_t i = 0; i < nReal; ++i) {
            if (ends[i].len < static_cast<size_t>(kA)) continue;
            cal.endsExamined += 1;
            // Near the tip, all of them (the short class). One read can veto its own end; it does not
            // count here: far more ends show one than finished genomes hold repeats at.
            if (entryFrags[i] >= 2) cal.endsSecondEntry += 1;
            if (entryFrags[i] == 1) cal.endsOneRead += 1;
            entryVeto[i] = entryFrags[i] > 0;
            stretchSum += stretchOf(i);
        }
        cal.entryGroups = static_cast<double>(groups.size());
        cal.entryStretch = stretchSum;
        std::vector<double> shares;
        std::vector<std::vector<double>> sharesOf(nReal);
        for (const EntryGroup& y : groups) { shares.push_back(y.share); sharesOf[y.end].push_back(y.share); }
        ::steady::sort(shares.begin(), shares.end());
        for (const EntryGroup& x : groups) {
            if (entryFrags[x.end] > 0 && entryAt[x.end] <= static_cast<int>(dsingle::kShortRepeat)) continue;   // vetoed
            // of the other ends, at least as deep
            const double alike = static_cast<double>(shares.end() - std::lower_bound(shares.begin(), shares.end(), x.share)) -
                                 static_cast<double>(std::count_if(sharesOf[x.end].begin(), sharesOf[x.end].end(), [&](double y) { return y >= x.share; }));
            const double others = stretchSum - stretchOf(x.end);
            const double rate = others > 0 ? alike / others : 0.0;
            const double expect = rate * (static_cast<double>(x.at) - dsingle::kShortRepeat);
            if (rate > 0) entryPlaces[x.end].push_back({static_cast<double>(x.at), rate});
            else entryVeto[x.end] = 1;
            if (entryFrags[x.end] == 0 || expect < entryNull[x.end]) {
                entryFrags[x.end] = x.frags;
                entryAt[x.end] = x.at;
                entryNull[x.end] = expect;
            }
        }
        // Reads on either side of a repeat boundary D bases up from the tip of end i, D in steps of
        // half an octave: reads whose far edge lies in the upper half of [0, D) (from two fragment
        // lengths on where that is more) against those wholly beyond the next step.
        auto stepsOf = [&](uint32_t i) {
            std::vector<dsingle::DepthStep> out;
            const std::atomic<uint32_t>* bin = &term[tix.from[i]];
            // At a dead end the reads thin out over about a fragment: not at the far edge either.
            const long edge = g.nodes[ends[i].u].ends[1 - ends[i].e].empty() ? static_cast<long>(std::max<double>(maxLen, cal.fragMedian)) : 0;
            const long usable = std::min<long>(static_cast<long>(ends[i].len) - edge, kStretch) / kStepBin;
            for (double from = dsingle::kShortRepeat; from < dsingle::kLongestRepeat * 0.999; from *= std::sqrt(2.0)) {
                dsingle::DepthStep s;
                s.from = from;
                s.to = std::min(dsingle::kLongestRepeat, from * std::sqrt(2.0));
                if (s.to > static_cast<double>(ends[i].len)) break;
                const long n1 = static_cast<long>(from) / kStepBin;
                const long n0 = std::min(n1, static_cast<long>(std::ceil(std::max(std::min(from / 2.0, 2.0 * cal.fragMedian), static_cast<double>(maxLen)) / kStepBin)));
                const long f0 = static_cast<long>(std::ceil((s.to + static_cast<double>(maxLen)) / kStepBin));
                const long f1 = std::min(usable, f0 + 4 * std::max<long>(n1 - n0, static_cast<long>(cix.block) / kStepBin));
                for (long b = n0; b < n1 && b < usable; ++b) { s.nearReads += bin[b]; s.nearBases += kStepBin; }
                for (long b = f0; b < f1; ++b) { s.farReads += bin[b]; s.farBases += kStepBin; }
                out.push_back(s);
            }
            return out;
        };

        // Groups of nominations: (a, b), sorted by read. frags = distinct fragments (a pair counts
        // once, and so do pairs that start at the same base on the same strand).
        struct SGroup { size_t lo, hi; size_t frags; };
        auto groupOf = [&](const std::vector<Nom>& v) {
            std::vector<SGroup> out;
            for (size_t lo = 0; lo < v.size();) {
                size_t hi = lo;
                while (hi < v.size() && v[hi].a == v[lo].a && v[hi].b == v[lo].b) ++hi;
                std::set<std::pair<int, int32_t>> starts;
                uint64_t lastPair = ~uint64_t{0};
                for (size_t x = lo; x < hi; ++x) {
                    if (v[x].pairId == lastPair) continue;
                    lastPair = v[x].pairId;
                    std::pair<int, int32_t> start{v[x].strand, v[x].key};
                    if (tipsMode == 1)
                        for (size_t y = x + 1; y < hi && v[y].pairId == lastPair; ++y) start = std::min(start, startOf(v[y]));
                    starts.insert(start);
                }
                out.push_back({lo, hi, starts.size()});
                lo = hi;
            }
            return out;
        };
        auto byEndsThenRead = [](const Nom& x, const Nom& y) {
            if (x.a != y.a) return x.a < y.a;
            if (x.b != y.b) return x.b < y.b;
            return x.read < y.read;
        };

        // Control cuts: crossing fragments of each cut, and the false nominations between cuts.
        ::steady::sort(cnoms.begin(), cnoms.end(), byEndsThenRead);
        const std::vector<SGroup> cgroups = groupOf(cnoms);
        std::vector<uint32_t> cross(cix.cuts, 0);
        std::vector<size_t> crossAt(cix.cuts, ~size_t{0});   // a crossing nomination of the cut
        size_t indelCross = 0;
        std::vector<size_t> falseOnce;   // false nominations that one fragment makes: the negative control
        for (const SGroup& gr : cgroups) {
            const Nom& n0 = cnoms[gr.lo];
            const bool sameCut = n0.b == n0.a + 1 && ((n0.a - nReal) & 1u) == 0;
            std::set<uint64_t> okPairs, otherPairs;
            for (size_t x = gr.lo; x < gr.hi; ++x) {
                if (sameCut && cnoms[x].g == cix.controlGap) {
                    okPairs.insert(cnoms[x].pairId);
                    crossAt[(n0.a - nReal) / 2] = x;
                } else {
                    otherPairs.insert(cnoms[x].pairId);
                }
            }
            if (sameCut) {
                cross[(n0.a - nReal) / 2] = static_cast<uint32_t>(okPairs.size());
                indelCross += otherPairs.size();
            } else {
                cal.controlFalse += static_cast<double>(otherPairs.size());
                if (gr.frags == 1) falseOnce.push_back(gr.lo);
            }
        }
        std::vector<uint32_t> usedCuts;
        {
            // Cuts that overlap by an anchor or more share the words inside the overlap, which anchor neither.
            const uint32_t fullWindow = static_cast<uint32_t>(kW - kA + 1 - std::max(0, -cix.controlGap - (kA - 1)));
            double mass = 0, squares = 0;
            for (uint32_t q = 0; q < cix.cuts; ++q) {
                const uint32_t L = nReal + 2 * q, R = L + 1;
                if (keptPerEnd[L] != fullWindow || keptPerEnd[R] != fullWindow) continue;   // a window that is not unique
                usedCuts.push_back(q);
                if (cross[q] > 0) ++cal.crossedControls;
                cal.multipliers.push_back(
                    dsingle::controlMultiplier(cal, static_cast<double>(cross[q]),
                                               static_cast<double>(std::min(winOf[L], winOf[R]))));
                for (uint32_t e : {L, R}) {
                    mass += static_cast<double>(winOf[e]);
                    squares += static_cast<double>(winOf[e]) * static_cast<double>(winOf[e]);
                }
            }
            cal.controlPairMass = (mass * mass - squares) / 2.0;
        }
        std::fprintf(stderr, "%s\n", dsingle::formatCalibration(cal, singleMode).c_str());
        if (guard)
            std::fprintf(stderr, "[single-guard-cal] interior_pairs=%.0f stray=%.0f stray_at_an_end=%.0f fragment_lengths=%zu\n",
                         cal.interiorPairs, cal.interiorAway, cal.interiorAwayEnd, fragHist.empty() ? size_t{0} : fragPairs);
        for (int kind = 0; guard && kind < dsingle::kTandemKinds; ++kind) {
            std::string row;
            for (uint32_t m : {8u, 10u, 12u, 16u, 24u}) {
                double all = 0, other = 0;
                for (uint32_t x = m; x <= dsingle::kTandemCap; ++x) { all += cal.tandemReads[static_cast<size_t>(kind)][x]; other += cal.tandemOther[static_cast<size_t>(kind)][x]; }
                char t[64];
                std::snprintf(t, sizeof t, " %u+:%.0f/%.0f", m, other, all);
                row += t;
            }
            std::fprintf(stderr, "[single-guard-cal] tandem_unit=%s other_length/reads by repeating bases:%s\n", kind == 0 ? "1" : kind == 1 ? "2" : kind == 2 ? "3" : kind == 3 ? "4-6" : "7+", row.c_str());
        }
        rateAway = dsingle::strayRate(cal.interiorAway, cal.interiorPairs);
        rateAwayEnd = dsingle::strayRate(cal.interiorAwayEnd, cal.interiorPairs);
        st.singleCalibration = cal;

        // Positive control: the cuts that exactly one fragment crosses, decided as if they were
        // dead ends, and the bases that one read gave for the gap against the unitig's own.
        {
            size_t once = 0, recovered = 0, refPosterior = 0, refAbundance = 0, refOther = 0;
            size_t gapBases = 0, gapErrors = 0;
            for (uint32_t q : usedCuts) {
                if (cross[q] != 1 || crossAt[q] == ~size_t{0}) continue;
                ++once;
                const uint32_t L = nReal + 2 * q, R = L + 1;
                dsingle::Candidate c;
                c.control = true;
                c.gap = cix.controlGap;
                c.covA = ends[L].cov;
                c.covB = ends[R].cov;
                c.lenA = static_cast<double>(ends[L].len);
                c.lenB = static_cast<double>(ends[R].len);
                c.winA = static_cast<double>(winOf[L]);
                c.winB = static_cast<double>(winOf[R]);
                const dsingle::Decision d = dsingle::decide(cal, c);
                if (d.join) ++recovered;
                else if (std::string(d.reason) == "posterior") ++refPosterior;
                else if (std::string(d.reason) == "abundance") ++refAbundance;
                else ++refOther;
                const Nom& n = cnoms[crossAt[q]];
                const std::string truth = g.nodes[cix.cutUnitig[q]].seq.substr(cix.cutPos[q], static_cast<size_t>(std::max(0, cix.controlGap)));
                for (size_t x = 0; x < truth.size() && x < n.gap.size(); ++x) {
                    ++gapBases;
                    if (truth[x] != n.gap[x]) ++gapErrors;
                }
            }
            // Negative control: two control ends that are NOT the two sides of one cut and that one
            // fragment pairs are false by construction. Decided on the posterior alone (their
            // true partners, which every one of them has, are not held against them).
            // ... and once more with the thinner windows of the dead ends themselves (their median):
            // the chimera a thin junction would show.
            size_t falseJoin = 0, falseThin = 0;
            double thinWindow = 0, expectedFalse = 0;
            {
                std::vector<uint32_t> w;
                for (uint32_t i = 0; i < nReal; ++i) {
                    if (winOf[i] > 0) w.push_back(winOf[i]);
                    expectedFalse += dsingle::falseNominations(cal, static_cast<double>(winOf[i]), static_cast<double>(ends[i].len)) / 2.0;
                }
                ::steady::sort(w.begin(), w.end());
                if (!w.empty()) thinWindow = static_cast<double>(w[w.size() / 2]);
            }
            for (size_t lo : falseOnce) {
                const Nom& n = cnoms[lo];
                dsingle::Candidate c;
                c.control = true;
                c.gap = n.g;
                c.covA = ends[n.a].cov;
                c.covB = ends[n.b].cov;
                c.lenA = static_cast<double>(ends[n.a].len);
                c.lenB = static_cast<double>(ends[n.b].len);
                c.winA = static_cast<double>(winOf[n.a]);
                c.winB = static_cast<double>(winOf[n.b]);
                if (dsingle::decide(cal, c).join) ++falseJoin;
                c.winA = std::min(c.winA, thinWindow);
                c.winB = std::min(c.winB, thinWindow);
                if (dsingle::decide(cal, c).join) ++falseThin;
            }
            std::fprintf(stderr,
                         "[dropout-single-ctl] cuts=%u used=%zu crossed_once=%zu recovered=%zu refused_posterior=%zu "
                         "refused_abundance=%zu refused_other=%zu one_read_gap_bases=%zu one_read_gap_errors=%zu "
                         "false_nominations=%.0f false_one_fragment=%zu false_would_join=%zu thin_window=%.0f false_thin_would_join=%zu expected_false_nominations_upper=%.3g indel_crossings=%zu "
                         "end_to_interior=%llu fragment_pairs=%zu fragment_median=%d fragment_reach=%.0f\n",
                         cix.cuts, usedCuts.size(), once, recovered, refPosterior, refAbundance, refOther, gapBases,
                         gapErrors, cal.controlFalse, falseOnce.size(), falseJoin, thinWindow, falseThin, expectedFalse, indelCross,
                         static_cast<unsigned long long>(mixed), fragPairs, fragMedian, fragReach);
            st.singleControlOnce = once;
            st.singleControlRecovered = recovered;
            st.singleControlFalse = falseOnce.size();
            st.singleControlFalseJoined = falseJoin;
            st.singleExpectedFalse = expectedFalse;
        }
        std::vector<Nom>().swap(cnoms);

        // Every nomination between two dead ends, the release rule's own included.
        std::vector<Nom> all = noms;
        for (Nom& n : xnoms) all.push_back(std::move(n));
        std::vector<Nom>().swap(xnoms);
        ::steady::sort(all.begin(), all.end(), byEndsThenRead);
        const std::vector<SGroup> sgroups = groupOf(all);
        std::vector<uint32_t> partners(nReal, 0);
        for (const SGroup& gr : sgroups) {
            ++partners[all[gr.lo].a];
            if (all[gr.lo].b != all[gr.lo].a) ++partners[all[gr.lo].b];
        }
        ::steady::sort(over.begin(), over.end(), [](const OverRec& x, const OverRec& y) {
            if (x.end != y.end) return x.end < y.end;
            return x.read < y.read;
        });
        std::vector<size_t> overAt(static_cast<size_t>(nReal) + 1, 0);
        for (const OverRec& o : over) ++overAt[o.end + 1];
        for (uint32_t i = 0; i < nReal; ++i) overAt[i + 1] += overAt[i];

        // A read that leaves a tip contradicts the bridge when it differs at more than kMaxMismatches
        // bases and either "another sequence" explains its bases better than "this sequence, read
        // with errors at the rule's own tolerance", or the reads that leave the library's own control
        // cuts differ that much from the true sequence too rarely (kFitP over the reads looked at).
        // One that only kFitP of those would match says nothing.

        std::map<std::string, size_t> reasons;
        // `ts` = nullptr: OF, one fragment by the release rule's anchors. Else TIPS (4c): the fragments the
        // qualities vouch for, on ends whose last bases the reads have settled.
        auto evaluate = [&](const std::vector<Nom>& all, const SGroup& gr, const TipSettled* ts) {
            const Nom& n0 = all[gr.lo];
            // SINGLE judges every bridge that one fragment alone crosses, the ones TIPS proposes too: those need
            // both rules. Where several fragments cross, TIPS decides as it does without SINGLE.
            const bool guarded = guard && (!ts || ts->alone);
            const End& EA = ts ? ts->a : ends[n0.a];
            const End& EB = ts ? ts->b : ends[n0.b];
            // The unitig read inwards from its tip, with those last bases.
            auto inward = [&](const End& E, size_t n) {
                std::string in = inwardPrefix(g.nodes[E.u].seq, E.e, n);
                if (ts) in.replace(0, std::min(in.size(), E.head.size()), E.head, 0, std::min(in.size(), E.head.size()));
                return in;
            };
            const size_t nReads = gr.hi - gr.lo;
            dsingle::Candidate c;
            c.gap = n0.g;
            c.fragments = ts ? static_cast<int>(gr.frags) : 1;
            c.counted = ts != nullptr;
            c.guarded = guarded;
            if (ts) c.pairOdds = ts->pairOdds;
            c.shortHold = ts && ts->held < kA;
            c.partnersA = static_cast<int>(ts ? ts->partnersA : partners[n0.a]);
            c.partnersB = static_cast<int>(ts ? ts->partnersB : partners[n0.b]);
            c.deadA = g.nodes[EA.u].ends[EA.e].empty();
            c.deadB = g.nodes[EB.u].ends[EB.e].empty();
            c.covA = EA.cov;
            c.covB = EB.cov;
            c.lenA = static_cast<double>(EA.len);
            c.lenB = static_cast<double>(EB.len);
            c.winA = static_cast<double>(ts ? std::max(winOf[n0.a], ts->winA) : winOf[n0.a]);
            c.winB = static_cast<double>(ts ? std::max(winOf[n0.b], ts->winB) : winOf[n0.b]);
            // The release tests, on the reads of the one fragment.
            bool bothMates = false;
            int maxMm = 0;
            for (size_t x = gr.lo; x < gr.hi; ++x) {
                maxMm = std::max(maxMm, static_cast<int>(all[x].mm));
                if (!ts && (all[x].g != n0.g || (n0.g > 0 && all[x].gap != n0.gap))) c.failedTest = "consensus";
                if (all[x].read != n0.read && all[x].pairId == n0.pairId) bothMates = true;
            }
            const size_t o = n0.g < 0 ? static_cast<size_t>(-n0.g) : 0;
            const std::string consensus = ts ? ts->gap : n0.g > 0 ? n0.gap : std::string();
            if (ts && ts->failed) c.failedTest = ts->failed;
            if (once && !ts && spent.count(n0.pairId)) c.failedTest = "fragment_spent";
            if (!c.failedTest && n0.g < 0 &&
                (o >= EA.tail.size() || o >= EB.head.size() ||
                 EA.tail.compare(EA.tail.size() - o, o, EB.head, 0, o) != 0))
                c.failedTest = "overlap";
            if (!c.failedTest) {
                const std::string winA = EA.tail.substr(EA.tail.size() - static_cast<size_t>(EA.window));
                const size_t wb = static_cast<size_t>(EB.window);
                const std::string winB = o < wb ? EB.head.substr(o, wb - o) : std::string();
                if (lowComplexity(winA + consensus + winB)) c.failedTest = "lowcx";
            }
            if (!c.failedTest && EA.u == EB.u) c.failedTest = "self";
            if (!c.failedTest && n0.g < 0 && o > static_cast<size_t>(K - 1)) c.failedTest = "overlap";
            if (!c.failedTest && !ts && tipsMode == 1 && !pinned(EA, EB, n0.g, consensus, &all[gr.lo], &all[gr.lo] + nReads, 0.0, nullptr)) c.failedTest = "copy_number_open";

            // Reads that leave either tip: do they follow the bridge?
            const std::string beyondA = consensus + inward(EB, static_cast<size_t>(maxLen) + o).substr(o);
            const std::string beyondB = reverseComplement(consensus) +
                                        inward(EA, static_cast<size_t>(maxLen) + o).substr(o);
            std::vector<uint32_t> confirm(consensus.size(), 0);   // reads other than n0 that agree at each gap base
            int support = 0;
            size_t looked = 0;   // other reads that leave either tip
            for (uint32_t e : {n0.a, n0.b}) looked += overAt[e + 1] - overAt[e];
            const double strict = dsingle::kFitP / static_cast<double>(std::max<size_t>(1, looked)), pool = 10.0 / strict;
            std::set<uint64_t> spoke[2];
            // Guard. Where a read starts, on the axis a -> b with 0 the first base behind a's tip, and its strand:
            // a fragment with a read that starts where the crossing read does is a copy of it, whatever its bases.
            auto startOf = [&](const OverRec& ov, int side) {
                return side == 0 ? std::make_pair(ov.leaves ? -ov.start : ov.start - 1, ov.leaves)
                                 : std::make_pair(ov.leaves ? n0.g + ov.start - 1 : n0.g - ov.start, !ov.leaves);
            };
            std::set<uint64_t> copies;
            if (guarded) {
                std::set<std::pair<int32_t, bool>> starts;
                for (size_t y = gr.lo; y < gr.hi; ++y)
                    starts.insert(all[y].strand == 0 ? std::make_pair(-all[y].key, true) : std::make_pair(all[y].g + all[y].key - 1, false));
                for (int side = 0; side < 2; ++side) {
                    const uint32_t e = side == 0 ? n0.a : n0.b;
                    for (size_t x = overAt[e]; x < overAt[e + 1]; ++x)
                        if (over[x].pairId != n0.pairId && starts.count(startOf(over[x], side))) copies.insert(over[x].pairId);
                }
            }
            // Guard: a tandem across the junction, and whether a second fragment reads through it.
            const std::string runLeft = EA.tail.substr(EA.tail.size() - std::min<size_t>(kW, EA.tail.size()));
            std::vector<dsingle::Tandem> runs;
            if (guarded && o < EB.head.size()) runs = dsingle::tandemsAcross(runLeft + consensus + EB.head.substr(o, kW), runLeft.size(), n0.g);
            bool runRead = false;   // a second fragment reads through all of them
            double runError = 0;    // ... else how often the library's reads get the length of such a one wrong
            int64_t runNeed[2] = {0, 0};
            const int64_t runTold = static_cast<int64_t>(std::ceil(std::log(1.0 + dsingle::kLossRatio) / kPerMatch));   // bases behind it that tell its end
            for (const dsingle::Tandem& t : runs) {
                runError = std::max(runError, dsingle::tandemErrorUpper(cal, t));
                runNeed[0] = std::max(runNeed[0], static_cast<int64_t>(t.to) - static_cast<int64_t>(runLeft.size()) + runTold);
                runNeed[1] = std::max(runNeed[1], static_cast<int64_t>(runLeft.size()) + n0.g - static_cast<int64_t>(t.from) + runTold);
            }
            for (int side = 0; side < 2; ++side) {
                const uint32_t e = side == 0 ? n0.a : n0.b;
                const std::string& want = side == 0 ? beyondA : beyondB;
                for (size_t x = overAt[e]; x < overAt[e + 1]; ++x) {
                    const OverRec& ov = over[x];
                    bool crossing = false;
                    for (size_t y = gr.lo; y < gr.hi; ++y) crossing = crossing || all[y].read == ov.read;
                    if (crossing) continue;
                    bool counted = ov.pairId == n0.pairId;   // its fragment speaks already
                    if (ts) for (size_t y = gr.lo; y < gr.hi; ++y) counted = counted || all[y].pairId == ov.pairId;
                    const size_t len = std::min(ov.seq.size(), want.size());
                    size_t mm = 0;
                    for (size_t y = 0; y < len; ++y) mm += ov.seq[y] != want[y];
                    const double odds = static_cast<double>(mm) * kPerMismatch - static_cast<double>(len - mm) * kPerMatch;
                    if (ts && mm > 0 && !ts->contrary(side, ov, want, strict)) {
                        // The read's own qualities explain its differences: it does not contradict.
                        if (mm > static_cast<size_t>(kMaxMismatches)) continue;
                    } else if (mm > static_cast<size_t>(kMaxMismatches)) {
                        const double p = cal.leavingP(len, mm, pool);
                        if (odds > 0 || p < strict) { ++c.contrary; continue; }
                        if (p < dsingle::kFitP) continue;   // too divergent to vouch for anything
                    }
                    if (copies.count(ov.pairId)) continue;   // the same molecule again
                    if (!runs.empty() && ov.pairId != n0.pairId && static_cast<int64_t>(len) >= runNeed[side] &&
                        ov.seq.compare(0, static_cast<size_t>(runNeed[side]), want, 0, static_cast<size_t>(runNeed[side])) == 0)
                        runRead = true;
                    if (len > 0) ++support;
                    // Long enough to tell the bridge from any other sequence: it speaks against a
                    // second copy that goes on another way. One fragment speaks once.
                    if (-odds > std::log(1.0 + dsingle::kLossRatio) && !counted && spoke[side].insert(ov.pairId).second)
                        ++(side == 0 ? c.sideA : c.sideB).support;
                    for (size_t y = 0; y < len && y < consensus.size(); ++y) {
                        if (ov.seq[y] != want[y]) continue;
                        ++confirm[side == 0 ? y : consensus.size() - 1 - y];
                    }
                }
            }
            for (size_t x = gr.lo + 1; x < gr.hi; ++x)
                for (size_t y = 0; (!guarded || all[x].pairId == n0.pairId) && y < consensus.size() && y < all[x].gap.size(); ++y)
                    if (all[x].gap[y] == consensus[y]) ++confirm[y];

            c.tandem = !runs.empty() && !runRead && runError >= dsingle::kFitP;

            // Does read m, laid on the path with its first base at `hi` and running back, spell it? At the
            // rule's tolerance, and no worse than the reads of the library do.
            auto spellsPath = [&](const std::string& path, int64_t hi, size_t m, uint32_t lenM) {
                size_t n = 0, bad = 0;
                for (uint32_t q = 0; q < lenM; ++q) {
                    const int64_t x = hi - static_cast<int64_t>(q);
                    if (x < 0 || x >= static_cast<int64_t>(path.size())) continue;
                    ++n;
                    bad += codeBase(3 - reads.rawBaseAt(m, q)) != path[static_cast<size_t>(x)];
                }
                return n >= static_cast<size_t>(kA) && (bad <= static_cast<size_t>(kMaxMismatches) || cal.leavingP(n, bad, 10.0 / dsingle::kFitP) >= dsingle::kFitP);
            };

            // The mate of the crossing read. The path runs out of the read's exit end X, over the
            // gap and into its enter end Y, `reach` bases to each side; the mate belongs on its
            // reverse strand, no further from the read's first base than a fragment reaches.
            c.mate = dsingle::Mate::None;
            double mateReach = 0;   // bases of Y that the fragment spans up to its mate's first base
            bool mateOnY = false;   // the mate holds an anchor of Y itself: the fragment reached Y and no look-alike of its first bases
            if (n0.read < pairedReads) {
                const size_t m = reads.mateOf(n0.read);
                const uint32_t lenM = reads.length(m);
                const End& X = n0.strand == 0 ? EA : EB;
                const End& Y = n0.strand == 0 ? EB : EA;
                const std::string& sx = g.nodes[X.u].seq;
                const std::string& sy = g.nodes[Y.u].seq;
                const size_t R = static_cast<size_t>(fragReach) + 1;
                const std::string left = X.e == 1 ? sx.substr(sx.size() - std::min(R, sx.size()))
                                                  : reverseComplement(sx.substr(0, std::min(R, sx.size())));
                const std::string right = inwardPrefix(sy, Y.e, R + o).substr(std::min(o, sy.size()));
                const std::string path = left + (n0.strand == 0 ? consensus : reverseComplement(consensus)) + right;
                const int64_t tipAt = static_cast<int64_t>(left.size());
                const int64_t readStart = tipAt - n0.key;
                if (bothMates) {
                    c.mate = dsingle::Mate::Consistent;
                } else if (lenM < static_cast<uint32_t>(kA)) {
                    c.mate = dsingle::Mate::Unplaced;
                } else {
                    std::unordered_map<uint64_t, std::pair<int32_t, bool>> where;
                    forEachAmer(path, [&](uint64_t fwd, uint64_t rev, size_t q) {
                        const bool isFwd = fwd < rev;
                        auto it = where.find(isFwd ? fwd : rev);
                        if (it == where.end()) where.emplace(isFwd ? fwd : rev, std::make_pair(static_cast<int32_t>(q), isFwd));
                        else it->second.first = -1;   // twice on the path: no place
                    });
                    size_t same = 0, opposite = 0;
                    bool wordOfY = false;
                    int64_t hiPath = -1;
                    uint64_t fwd = 0, rev = 0;
                    for (uint32_t q = 0; q < lenM; ++q) {
                        const int cb = reads.rawBaseAt(m, q);
                        fwd = ((fwd << 2) | static_cast<uint64_t>(cb)) & kAMask;
                        rev = (rev >> 2) | (static_cast<uint64_t>(3 - cb) << (2 * (kA - 1)));
                        if (q + 1 < static_cast<uint32_t>(kA)) continue;
                        const bool isFwd = fwd < rev;
                        const auto it = where.find(isFwd ? fwd : rev);
                        if (it == where.end() || it->second.first < 0) continue;
                        const int64_t mp = static_cast<int64_t>(q) + 1 - kA;
                        if (isFwd == it->second.second) { ++same; continue; }
                        wordOfY = wordOfY || it->second.first >= tipAt + n0.g;
                        if (opposite++ == 0) hiPath = it->second.first + kA - 1 + mp;   // path base of the mate's first base
                    }
                    const uint64_t pl = placeOf[m];
                    if (opposite > 0 && opposite >= same) {
                        const int64_t frag = hiPath + 1 - readStart;
                        c.mate = frag > 0 && static_cast<double>(frag) <= fragReach ? dsingle::Mate::Consistent
                                                                                    : dsingle::Mate::Contradicts;
                        if (c.mate == dsingle::Mate::Consistent && spellsPath(path, hiPath, m, lenM)) {
                            mateReach = static_cast<double>(hiPath + 1 - tipAt - n0.g);
                            mateOnY = wordOfY;
                        }
                    } else if (same > 0) {
                        c.mate = dsingle::Mate::Contradicts;
                    } else if (pl == kNoPlace) {
                        c.mate = dsingle::Mate::Unplaced;
                    } else {
                        const uint32_t zu = static_cast<uint32_t>(pl >> 32);
                        const bool zf = (pl >> 31) & 1;
                        const int64_t zlo = static_cast<int64_t>(pl & 0x7fffffff);
                        const int64_t yAt = tipAt + n0.g;   // path base of Y's first inward base
                        if (zu == Y.u || zu == X.u) {
                            // In X or Y, beyond what the path holds. Its last base and strand on the path:
                            int64_t hi = 0;
                            bool forwardOnPath = false;
                            if (zu == Y.u) {
                                hi = Y.e == 0 ? yAt + zlo + lenM - 1 : yAt + static_cast<int64_t>(sy.size()) - 1 - zlo;
                                forwardOnPath = Y.e == 0 ? zf : !zf;
                            } else {
                                hi = X.e == 1 ? tipAt - static_cast<int64_t>(sx.size()) + zlo + lenM - 1 : tipAt - 1 - zlo;
                                forwardOnPath = X.e == 1 ? zf : !zf;
                            }
                            const int64_t frag = hi + 1 - readStart;
                            c.mate = !forwardOnPath && frag > 0 && static_cast<double>(frag) <= fragReach
                                         ? dsingle::Mate::Consistent
                                         : dsingle::Mate::Contradicts;
                            mateOnY = zu == Y.u && c.mate == dsingle::Mate::Consistent;
                        } else {
                            // In the interior of another unitig: reachable only through all of Y.
                            const int64_t needed = yAt + static_cast<int64_t>(sy.size()) + cix.margin - readStart;
                            c.mate = static_cast<double>(needed) > fragReach ? dsingle::Mate::Contradicts
                                                                             : dsingle::Mate::Unknown;
                        }
                    }
                }
            }

            c.shortHold = c.shortHold && !mateOnY;

            // Every flank base a crossing read covers, and whether the read differs there (`fromTip`
            // = 1 is the tip base of the end). The whole read is compared, as far as the terminal
            // sequences reach, not only the stretch between its anchors that the scan tested: a
            // base beyond the last anchor that hit is one the scan never saw. A read that differs
            // within kA - 1 bases of the junction does not spell the anchor-length words across it;
            // the scan's own stretch always holds those bases, so that count is the same on either
            // span.
            auto flankCompare = [&](const Nom& nr, auto&& fn) {
                const bool exitIsA = nr.strand == 0;
                const End& X = exitIsA ? EA : EB;
                const End& Y = exitIsA ? EB : EA;
                const int32_t tipPos = nr.key, inStart = tipPos + nr.g;
                const int32_t Ti = static_cast<int32_t>(X.tail.size()), Tj = static_cast<int32_t>(Y.head.size());
                const int32_t lenR = static_cast<int32_t>(reads.length(nr.read));
                for (int32_t q = 0; q < tipPos && q < lenR; ++q) {
                    const int32_t t = Ti - (tipPos - q);
                    if (t < 0) continue;
                    fn(exitIsA, tipPos - q,
                       codeBase(reads.rawBaseAt(nr.read, static_cast<uint32_t>(q))) != X.tail[static_cast<size_t>(t)]);
                }
                for (int32_t q = std::max(inStart, tipPos); q < lenR; ++q) {
                    const int32_t t = q - inStart;
                    if (t >= Tj) break;
                    fn(!exitIsA, t + 1,
                       codeBase(reads.rawBaseAt(nr.read, static_cast<uint32_t>(q))) != Y.head[static_cast<size_t>(t)]);
                }
            };
            {
                int best = -1;
                for (size_t x = gr.lo; x < gr.hi; ++x) {
                    int near = 0;
                    flankCompare(all[x], [&](bool, int32_t fromTip, bool differs) {
                        if (differs && fromTip <= kA - 1) ++near;
                    });
                    if (best < 0 || near < best) best = near;
                }
                c.junctionMismatches = std::max(0, best);
            }

            dsingle::SpanTest spanned;
            std::vector<uint64_t> vouched;   // the fragments of c.pairsFor
            size_t spanning = 0;
            std::string enterNote[2];   // the least likely group that enters: pairs, distance from the tip, class, origin
            // How far up from each tip the crossing fragment itself spells the end. Its molecule holds
            // that much of both unitigs, so a repeat that is shorter cannot have misled it.
            {
                const std::string fromA = inward(EA, static_cast<size_t>(maxLen));   // from the tip inwards
                const std::string fromB = inward(EB, static_cast<size_t>(maxLen));
                auto spelled = [&](const Nom& nr, bool exitSide) {   // from the tip inwards, while the read is the unitig
                    const std::string& want = exitSide == (nr.strand == 0) ? fromA : fromB;
                    const int64_t lenR = static_cast<int64_t>(reads.length(nr.read));
                    std::vector<uint8_t> differs;
                    for (size_t t = 0; t < want.size(); ++t) {
                        const int64_t q = exitSide ? static_cast<int64_t>(nr.key) - 1 - static_cast<int64_t>(t)
                                                   : static_cast<int64_t>(nr.key) + nr.g + static_cast<int64_t>(t);
                        if (q < 0 || q >= lenR) break;
                        const int code = reads.rawBaseAt(nr.read, static_cast<uint32_t>(q));
                        differs.push_back(codeBase(exitSide ? 3 - code : code) != want[t]);
                    }
                    // The outer stretch that is better explained as another sequence does not count.
                    double tail = 0, best = 0;
                    size_t cut = differs.size();
                    for (size_t t = differs.size(); t-- > 0;) {
                        tail += differs[t] ? kPerMismatch : -kPerMatch;
                        if (tail > best) { best = tail; cut = t; }
                    }
                    return static_cast<double>(cut);
                };
                for (size_t x = gr.lo; x < gr.hi; ++x) {
                    for (bool exitSide : {true, false}) {
                        const bool isA = exitSide == (all[x].strand == 0);
                        double& ext = (isA ? c.sideA : c.sideB).extent;
                        ext = std::max(ext, spelled(all[x], exitSide));
                    }
                }
                double& ext = (n0.strand == 0 ? c.sideB : c.sideA).extent;   // Y, the end the read enters
                ext = std::max(ext, mateReach);
                c.sideA.secondEntry = entryVeto[n0.a] ? entryFrags[n0.a] : 0;
                c.sideB.secondEntry = entryVeto[n0.b] ? entryFrags[n0.b] : 0;
                c.sideA.entries = entryPlaces[n0.a];
                c.sideB.entries = entryPlaces[n0.b];
                c.sideA.steps = stepsOf(n0.a);
                c.sideB.steps = stepsOf(n0.b);
                if (guarded) {
                    // Fragments by where their two reads start: copies of one fragment count once, and a copy of
                    // the crossing one not at all (its read starts where the crossing read does).
                    std::map<std::pair<int, int>, std::vector<uint64_t>> joined;
                    for (int side = 0; side < 2; ++side) {
                        const uint32_t me = side ? n0.b : n0.a, other = side ? n0.a : n0.b;
                        const End& EO = ends[other];
                        dsingle::RepeatSide& S = side ? c.sideB : c.sideA;
                        auto spotOf = [](const PairRec& p) { return Spot{p.own.out, p.mate.unitig, p.mate.end, p.mate.out}; };
                        std::set<Spot> away, awayEnd;
                        const auto lv = pairsOf(leaving, me);
                        for (auto it = lv.first; it != lv.second; ++it) {
                            if (it->pairId == n0.pairId) continue;
                            const double frag = static_cast<double>(it->own.out + it->mate.out + n0.g);
                            if (it->mate.unitig == EO.u && it->mate.end == EO.e && frag > 0 && frag <= homeReach) {
                                if (frag > reach) continue;   // too long to vouch, too near to object
                                const int64_t atA = side ? it->mate.out : it->own.out, atB = side ? it->own.out : it->mate.out;
                                bool copy = false;
                                for (size_t y = gr.lo; y < gr.hi; ++y)
                                    copy = copy || std::llabs((all[y].strand == 0 ? atA : atB) - all[y].key) <= kMaxMismatches;
                                if (!copy) joined[{static_cast<int>(atA), static_cast<int>(atB)}].push_back(it->pairId);
                                continue;
                            }
                            // Through the whole partner and out of its other end: the graph explains it.
                            if (it->mate.unitig != EO.u && it->mate.unitig != ends[me].u &&
                                static_cast<double>(it->own.out + it->mate.out + n0.g + gMin) + static_cast<double>(EO.len) <= reach) continue;
                            // Anything else the bridge cannot explain; and of those, the ones that lie where a
                            // sequence that follows this end would put them.
                            away.insert(spotOf(*it));
                            if (static_cast<double>(it->own.out + it->mate.out + gMin) <= reach) awayEnd.insert(spotOf(*it));
                        }
                        const double trials = static_cast<double>(awayTrials[me]);
                        S.pairsAway = static_cast<int>(away.size());
                        S.pairsAwayP = std::min(dsingle::strayP(static_cast<double>(away.size()), trials, rateAway),
                                                dsingle::strayP(static_cast<double>(awayEnd.size()), trials, rateAwayEnd));
                        S.strayUpper = dsingle::poissonUpper(cal.interiorAwayEnd) / std::max(1.0, cal.interiorPairs) * trials;
                        // Entering: a second entrance gathers its pairs within one fragment's reach, and their mates
                        // too, at the place they come from. Every such group, against the stray pairs of as many
                        // bases, times the stretches it could have been. Class 0: from anywhere in another unitig (a
                        // read that folds back into its own unitig is a local chimera, and those gather); class 1: out
                        // of a unitig end. No further from the tip than the longest repeat looked for.
                        for (int cls = 0; cls < 2; ++cls) {
                            std::map<Spot, int64_t> in;     // by place: distance from the tip
                            const auto en = pairsOf(entering, me);
                            for (auto it = en.first; it != en.second; ++it)
                                if (it->pairId != n0.pairId && static_cast<double>(it->own.in) <= dsingle::kLongestRepeat &&
                                    (cls == 0 ? it->mate.unitig != ends[me].u : static_cast<double>(it->mate.out) <= reach)) in.emplace(spotOf(*it), std::max<int64_t>(0, it->own.in));
                            S.pairsIn = std::max(S.pairsIn, static_cast<int>(in.size()));
                            const uint32_t* bin = &enterTrials[tix.from[me]];
                            std::vector<std::array<int64_t, 4>> places;
                            places.reserve(in.size());
                            for (const auto& x : in) places.push_back({x.first[1], x.first[2], x.second, x.first[3]});
                            const std::vector<uint32_t> groups = dsingle::groupSizes(places, reach);
                            size_t at = 0;
                            for (const auto& x : in) {
                                const double group = groups[at++];
                                double seen = 0;
                                for (int64_t b = x.second / kStepBin; b < static_cast<int64_t>(tix.bins(me)) && static_cast<double>(b * kStepBin) <= static_cast<double>(x.second) + reach; ++b) seen += bin[b];
                                const double windows = std::ceil((static_cast<double>(x.second) + 1.0) / reach);
                                const double chance = windows * dsingle::strayP(group, seen, cls ? rateAwayEnd : rateAway);
                                if (chance < S.pairsInP) {
                                    S.pairsInP = chance;
                                    enterNote[side] = "/" + std::to_string(static_cast<int>(group)) + "@" + std::to_string(x.second) + (cls ? "end" : "any") + "<" + std::to_string(x.first[1]) + ":" + std::to_string(x.first[2]) + "@" + std::to_string(x.first[3]);
                                }
                            }
                        }
                    }
                    // Without the library's lengths no pair can vouch: none counts.
                    if (!fragHist.empty() && !joined.empty()) {
                        std::vector<std::pair<int, int>> spans;
                        for (const auto& x : joined) spans.push_back(x.first);
                        spanned = dsingle::spanTest(fragHist, reach, n0.g, spans, outwardOf(n0.a), outwardOf(n0.b), c.lenA, c.lenB, kA);
                        c.lengthP = spanned.p;
                        size_t at = 0;
                        for (const auto& x : joined) {   // the lengths of all of them count; one that vouched elsewhere does not vouch here
                            if (!spanned.likely[at++]) continue;
                            if (once && std::any_of(x.second.begin(), x.second.end(), [&](uint64_t id) { return spent.count(id) != 0; })) continue;
                            ++c.pairsFor;
                            vouched.insert(vouched.end(), x.second.begin(), x.second.end());
                        }
                    }
                    spanning = joined.size();
                }
            }

            if (ts) {
                // The settled bases replace the test of one read against the tips; the other crossing
                // fragments speak against a second copy as every read that follows the bridge does.
                c.junctionMismatches = 0;
                c.sideA.support += static_cast<int>(gr.frags) - 1;
                c.sideB.support += static_cast<int>(gr.frags) - 1;
            }
            const dsingle::Decision d = dsingle::decide(cal, c);
            if (!ts) ++reasons[d.reason];

            // The inserted bases rest on one fragment: a base is weak unless another read
            // confirms it or, where the reads kept their qualities, its quality reaches kWeakQ.
            dsingle::Junction jn;
            const size_t fl = static_cast<size_t>(kW);
            jn.left = EA.tail.substr(EA.tail.size() - std::min(fl, EA.tail.size()));
            jn.gap = consensus;
            jn.right = o < EB.head.size() ? EB.head.substr(o, fl) : std::string();
            jn.weak.assign(consensus.size(), 0);
            jn.weakLeft.assign(jn.left.size(), 0);
            jn.weakRight.assign(jn.right.size(), 0);
            jn.oneReadLength = !runs.empty() && !runRead;
            jn.a = EA.u;
            jn.b = EB.u;
            // Flank bases the crossing fragment contradicts: a read of it differs there and no read
            // of it agrees (where the two mates overlap, one of them can vouch for the unitig's
            // base). `fromTip` = 1 is the tip base of the end. End b's first o bases are a's last.
            size_t flankWeak = 0;
            {
                std::vector<uint8_t> differL(jn.left.size(), 0), agreeL(jn.left.size(), 0);
                std::vector<uint8_t> differR(jn.right.size(), 0), agreeR(jn.right.size(), 0);
                auto tallyFlank = [&](bool endA, int32_t fromTip, bool differs) {
                    if (fromTip < 1) return;
                    size_t d = static_cast<size_t>(fromTip);
                    if (!endA) {
                        if (d - 1 >= o) {
                            const size_t x = d - 1 - o;
                            if (x < differR.size()) (differs ? differR : agreeR)[x] = 1;
                            return;
                        }
                        d = o - (d - 1);   // inside the overlap: the same base, counted from a's tip
                    }
                    if (d <= differL.size()) (differs ? differL : agreeL)[differL.size() - d] = 1;
                };
                for (size_t x = gr.lo; x < gr.hi; ++x) flankCompare(all[x], tallyFlank);
                for (size_t x = 0; x < differL.size(); ++x)
                    if (differL[x] && !agreeL[x]) { jn.weakLeft[x] = 1; ++flankWeak; }
                for (size_t x = 0; x < differR.size(); ++x)
                    if (differR[x] && !agreeR[x]) { jn.weakRight[x] = 1; ++flankWeak; }
            }
            int minQ = -1;
            size_t weak = 0;
            if (ts) {
                flankWeak = 0;
                jn.weak = ts->weakGap;
                for (size_t x = 0; x < jn.weakLeft.size(); ++x)
                    flankWeak += jn.weakLeft[jn.weakLeft.size() - 1 - x] = x < ts->weakA.size() ? ts->weakA[x] : 0;
                for (size_t x = 0; x < jn.weakRight.size(); ++x)
                    flankWeak += jn.weakRight[x] = x < ts->weakB.size() ? ts->weakB[x] : 0;
                // One fragment under SINGLE: a base no other read shows stays weak whatever its quality.
                if (guarded)
                    for (size_t y = 0; y < jn.weak.size(); ++y) if (confirm[y] == 0) jn.weak[y] = 1;
                for (uint8_t w : jn.weak) weak += w;
            } else
            for (size_t y = 0; y < consensus.size(); ++y) {
                int q = -1;
                if (reads.hasOriginalQualities()) {
                    const size_t native = n0.strand == 0 ? y : consensus.size() - 1 - y;
                    q = reads.originalQualityAt(n0.read, static_cast<uint32_t>(static_cast<size_t>(n0.key) + native));
                    if (q >= 0 && (minQ < 0 || q < minQ)) minQ = q;
                }
                // Guard: a quality has not been shown to predict the errors of this library; it clears nothing.
                if (confirm[y] == 0 && (guarded || q < dsingle::kWeakQ)) { jn.weak[y] = 1; ++weak; }
            }

            std::string junction = jn.left + "|" + consensus + "|" + jn.right;
            if (ts) {   // the bases that will be marked, in lower case
                auto low = [&](size_t at, const std::vector<uint8_t>& w) { for (size_t x = 0; x < w.size(); ++x) if (w[x]) junction[at + x] = static_cast<char>(junction[at + x] + 32); };
                low(0, jn.weakLeft);
                low(jn.left.size() + 1, jn.weak);
                low(jn.left.size() + consensus.size() + 2, jn.weakRight);
            }
            if (guarded)
                std::fprintf(stderr, "[%s] a=%u:%d b=%u:%d gap_odds=%.3g pairs_for=%d pair_odds=%.3g away_a=%d~%.3g away_b=%d~%.3g enter_a=%d~%.3g%s enter_b=%d~%.3g%s "
                                     "spanning=%zu length_p=%.3g length_shift=%.0f mean_length=%.0f tandem=%s length_error=%.3g copies=%zu\n",
                             ts ? "tips-guard" : "single-guard", EA.u, EA.e, EB.u, EB.e, d.gapOdds, c.pairsFor, d.pairOdds, c.sideA.pairsAway, c.sideA.pairsAwayP, c.sideB.pairsAway,
                             c.sideB.pairsAwayP, c.sideA.pairsIn, c.sideA.pairsInP, enterNote[0].c_str(), c.sideB.pairsIn, c.sideB.pairsInP, enterNote[1].c_str(),
                             spanning, c.lengthP, spanned.shift, spanned.meanLength, runs.empty() ? "none" : runRead ? "read_twice" : "read_once", runError, copies.size());
            std::fprintf(stderr,
                         "[%s] decision=%s reason=%s a=%u:%d b=%u:%d gap=%d reads=%zu mismatches=%d "
                         "p_h0=%.3g bar=%.3g lambda0=%.3g lambda_distant=%.3g lambda_model=%.3g lambda_control=%.3g "
                         "lambda_local=%.3g peak_same=%.0f peak_flip=%.0f flip_from_bin=%d p1=%.3g expected=%.2f "
                         "win_a=%u win_b=%u cov_a=%.2f cov_b=%.2f len_a=%zu "
                         "len_b=%zu abundance_p=%.3g abundance_sd=%.3f abundance_level=%d partners_a=%u partners_b=%u "
                         "p_chimera=%.3g repeat_a=%.3g repeat_b=%.3g extent_a=%.0f extent_b=%.0f told_a=%d told_b=%d depth_z_a=%.2f depth_z_b=%.2f entries_a=%d@%d~%.3g entries_b=%d@%d~%.3g "
                         "contrary=%d support=%d junction_mm=%d mate=%s inserted=%zu weak=%zu flank_weak=%zu min_q=%d in_band=%d "
                         "%sjunction=%s\n", ts ? "tips-bridge" : "dropout-single",
                         d.join ? ((ts ? tipsMode : singleMode) == 1 ? "join" : "would_join") : "refuse", d.reason, EA.u, EA.e, EB.u,
                         EB.e, static_cast<int>(n0.g), nReads, maxMm, d.pH0, d.bar, d.lambda0, d.lambdaDistant,
                         d.lambdaModel, d.lambdaControl, d.lambdaLocal, d.peakSame, d.peakFlip, d.flipFromBin, d.p1,
                         d.expected, winOf[n0.a], winOf[n0.b],
                         EA.cov, EB.cov, EA.len, EB.len, d.abundanceP, d.abundanceSigma, d.abundanceLevel,
                         partners[n0.a], partners[n0.b], d.pChimera, d.repeatA, d.repeatB, c.sideA.extent, c.sideB.extent,
                         c.sideA.support, c.sideB.support, d.depthZA, d.depthZB, entryFrags[n0.a], entryAt[n0.a], entryNull[n0.a], entryFrags[n0.b], entryAt[n0.b], entryNull[n0.b], c.contrary, support, c.junctionMismatches, dsingle::mateName(c.mate),
                         consensus.size(), weak, flankWeak, minQ, n0.b < nStd ? 1 : 0, ts ? ts->note.c_str() : "", junction.c_str());
            if (!ts) {
                SingleDecisionRow row;
                row.unitigA = EA.u;
                row.unitigB = EB.u;
                row.endA = EA.e;
                row.endB = EB.e;
                row.reads = nReads;
                row.inserted = consensus.size();
                row.weak = weak;
                row.flankWeak = flankWeak;
                row.support = support;
                row.gapBases = consensus;
                row.candidate = c;
                row.decision = d;
                st.singleDecisions.push_back(std::move(row));
            }
            if (!d.join) return false;
            if (!ts) ++st.singleApproved;
            if ((ts ? tipsMode : singleMode) != 1) return true;
            if (ledger::enabled()) {
                char detail[224];
                std::snprintf(detail, sizeof detail,
                              "gap=%d;reads=%zu;p_h0=%.3g;lambda0=%.3g;p1=%.3g;win_a=%u;win_b=%u;cov_a=%.2f;cov_b=%.2f",
                              static_cast<int>(n0.g), nReads, d.pH0, d.lambda0, d.p1, winOf[n0.a], winOf[n0.b], EA.cov,
                              EB.cov);
                const uint64_t jkey = ledger::key::join(g.nodes[EA.u].seq, EA.e, g.nodes[EB.u].seq, EB.e, K);
                ledger::join(K, "dropout", EA.u, EA.e, EB.u, EB.e, 1.0, ledger::kNA, -1, ledger::kNA, 1, detail,
                             "accept", ts ? "tips_posterior" : "one_fragment_posterior", jkey);
            }
            Accepted ac{n0.a, n0.b, n0.g, consensus, nReads, 1, 1, 1};
            ac.single = static_cast<int>(singleJunctions.size());
            accepted.push_back(std::move(ac));
            singleJunctions.push_back(std::move(jn));
            if (once) {
                for (size_t x = gr.lo; x < gr.hi; ++x) spent.insert(all[x].pairId);
                spent.insert(vouched.begin(), vouched.end());
                if (ts) spent.insert(ts->vouch.begin(), ts->vouch.end());
            }
            if (ts) { ends[n0.a] = ts->a; ends[n0.b] = ts->b; }   // each has this one partner; written back at the insertion
            return true;
        };
        std::set<std::pair<uint32_t, uint32_t>> bridged;
        for (const Accepted& ac : accepted) bridged.insert({ac.a, ac.b});
        for (const SGroup& gr : sgroups) {
            if (gr.frags != 1) continue;
            ++st.singleCandidates;
            if (evaluate(all, gr, nullptr) && singleMode == 1) bridged.insert({all[gr.lo].a, all[gr.lo].b});
        }
        // ---- 4c. TIPS (TESSERACT_TIPS): crossing reads without an exact anchor on both sides ------------
        // The bridge asks for an exact 31-mer of either end within kW bases of its tip, at most
        // kMaxMismatches differences and a junction one read spells without fault. Where the reads are
        // thin the tips' last bases and the reads' own are the least sure ones, and true crossings fail
        // there. Here a read counts when it lies on one end by any unique word of its last kStretch bases and its bases beyond the tip
        // fit the head of another dead end better than any other place of the graph (odds 1 / alpha
        // over both strands), each base weighed by its quality. Then the bases next to the junction are
        // settled by all reads that lie on either tip, and the pair is judged by OF's posterior
        // (chimera, repeat copy, abundance, contrary reads, mate, second entry, only partner).
        // At least two fragments must hold the junction, reads across it or pairs of mates that face each
        // other over it; a bridge that rests on one alone is made only where OF (one fragment) is on too.
        // Where no crossing read holds kA bases of the end it enters, the two places may share a short element
        // only: the upper bound for that (kLoneElementEnds) enters the posterior, unless the crossing read's own mate holds
        // kA bases of that end; pairs of mates over the gap lower it.
        // Overlaps of kW bases and more are tip_overlap.cpp's.
        if (tipsMode != 0) {
            const double alpha = 1.0 / (1.0 + dsingle::kLossRatio);
            double graphBases = 1;
            for (const Unitig& U : g.nodes) if (!U.deleted) graphBases += static_cast<double>(U.seq.size());
            const double sureOdds = std::log(2.0 * graphBases / alpha);
            // Mismatches per base of the reads that leave the control cuts: no base counts as surer.
            double leftBases = 0, leftWrong = 0;
            for (size_t L = 0; L < cal.leaving.size(); ++L)
                for (size_t m = 0; m < cal.leaving[L].size(); ++m) {
                    leftBases += cal.leaving[L][m] * static_cast<double>(L);
                    leftWrong += cal.leaving[L][m] * static_cast<double>(m);
                }
            const double floorErr = std::min(0.1, (leftWrong + 0.5) / (leftBases + 1.0));
            auto oddsOf = [](bool match, double e) { return match ? std::log((1.0 - e) / 0.25) : std::log(e / 0.75); };
            struct Laid { std::string s; std::vector<double> e; };
            auto lay = [&](uint32_t r, bool reversed) {
                Laid o;
                const uint32_t n = reads.length(r);
                o.s.resize(n);
                o.e.resize(n);
                for (uint32_t p = 0; p < n; ++p) {
                    const uint32_t q = reversed ? n - 1 - p : p;
                    const int c = tipov::sequencedBase(reads, r, q);
                    o.s[p] = codeBase(reversed ? 3 - c : c);
                    o.e[p] = std::max(floorErr, tipov::sequencedError(reads, r, q));
                }
                return o;
            };
            auto comp = [](char c) { return codeBase(3 - baseCode(c)); };
            ::steady::sort(tipReads.begin(), tipReads.end(), [](const TipRead& x, const TipRead& y) {
                return std::tie(x.end, x.read, x.tip, x.reversed) < std::tie(y.end, y.read, y.tip, y.reversed);
            });
            std::vector<size_t> tipAt(static_cast<size_t>(nReal) + 1, 0);
            for (const TipRead& t : tipReads) ++tipAt[t.end + 1];
            for (uint32_t i = 0; i < nReal; ++i) tipAt[i + 1] += tipAt[i];

            // The heads of all dead ends, and their seeds.
            constexpr int kTipSeed = 12;
            std::vector<std::string> head(nReal);
            using Seeds = ValuesOf<uint32_t, std::pair<uint32_t, int32_t>>;
            std::vector<Seeds::Item> given;
            auto seedAt = [](const std::string& s, size_t p, uint32_t& code) {
                code = 0;
                for (int i = 0; i < kTipSeed; ++i) {
                    const int c = baseCode(s[p + static_cast<size_t>(i)]);
                    if (c < 0) return false;
                    code = (code << 2) | static_cast<uint32_t>(c);
                }
                return true;
            };
            for (uint32_t i = 0; i < nReal; ++i) {
                head[i] = inwardPrefix(g.nodes[ends[i].u].seq, ends[i].e, static_cast<size_t>(maxLen));
                uint32_t code = 0;
                for (size_t p = 0; p + kTipSeed <= head[i].size(); ++p)
                    if (seedAt(head[i], p, code)) given.push_back({code, {i, static_cast<int32_t>(p)}});
            }
            const Seeds seeds(given, threads);
            std::vector<Seeds::Item>().swap(given);
            auto pairOf = [&](uint32_t r) {
                return r < pairedReads ? static_cast<uint64_t>(r >> 1) : static_cast<uint64_t>(pairedReads / 2 + (r - pairedReads));
            };

            // What a read holds of the end it enters, to be looked up in the whole graph.
            struct Beyond { std::string s; std::vector<double> e; uint32_t end = 0; int32_t off = 0; double odds = 0; size_t nom = 0; };
            std::vector<Beyond> beyonds;
            std::vector<Nom> tnoms;
            std::vector<std::pair<uint32_t, uint64_t>> inWindow;
            size_t leavers = 0;
            // Some hundred reads at a time on every thread; what they give is put together in their order.
            struct Given { std::vector<Beyond> beyonds; std::vector<Nom> tnoms; std::vector<std::pair<uint32_t, uint64_t>> inWindow; size_t leavers = 0; };
            constexpr size_t kBlock = 256;
            std::vector<Given> givenBy((tipReads.size() + kBlock - 1) / kBlock);
            auto enters = [&](const TipRead& t, Given& out) {
                const int32_t len = static_cast<int32_t>(reads.length(t.read));
                if (std::min(t.tip, len) - std::max(0, t.tip - kW) >= kA) out.inWindow.push_back({t.end, pairOf(t.read)});
                if (t.tip >= len) return;
                ++out.leavers;
                const Laid o = lay(t.read, t.reversed != 0);
                // The end itself: the read lies on it, and does not turn into another sequence further up.
                const std::string& own = head[t.end];
                double sum = 0;
                bool leaves = false;
                {
                    const int32_t from = std::max(0, t.tip - static_cast<int32_t>(own.size()));
                    double outer = 0;
                    for (int32_t p = from; p < t.tip; ++p) {
                        const double x = oddsOf(o.s[static_cast<size_t>(p)] == comp(own[static_cast<size_t>(t.tip - 1 - p)]), o.e[static_cast<size_t>(p)]);
                        sum += x;
                        outer -= x;
                        leaves = leaves || outer > sureOdds;
                    }
                }
                if (leaves || sum < sureOdds) return;
                struct Fit { uint32_t end; int32_t in; double odds; int mm; int held; };
                std::vector<Fit> fits;
                std::set<std::pair<uint32_t, int32_t>> tried;
                uint32_t code = 0;
                for (int32_t p = std::max(0, t.tip - kW); p + kTipSeed <= len; ++p) {
                    if (!seedAt(o.s, static_cast<size_t>(p), code)) continue;
                    seeds.each(code, [&](const std::pair<uint32_t, int32_t>& kv) {
                        const int32_t in = p - kv.second;
                        if (in < 0 || in <= t.tip - kW || kv.first == t.end || !tried.insert({kv.first, in}).second) return;
                        const std::string& h = head[kv.first];
                        double odds = 0, top = 0;
                        int mm = 0, agreed = 0, held = 0;
                        for (int32_t q = std::max(in, t.tip); q < len && q - in < static_cast<int32_t>(h.size()); ++q) {
                            const bool same = o.s[static_cast<size_t>(q)] == h[static_cast<size_t>(q - in)];
                            odds += oddsOf(same, o.e[static_cast<size_t>(q)]);
                            mm += !same;
                            agreed += same;
                            if (odds > top) { top = odds; held = agreed; }
                        }
                        if (odds >= sureOdds) fits.push_back({kv.first, in, odds, mm, held});
                    });
                }
                double best = 0;
                for (const Fit& f : fits) best = std::max(best, f.odds);
                for (const Fit& f : fits) {
                    if (f.odds < best - std::log(1.0 / alpha)) continue;   // a second place that fits as well is a second partner
                    Nom n;
                    n.g = f.in - t.tip;
                    n.read = t.read;
                    n.pairId = pairOf(t.read);
                    n.mm = static_cast<uint8_t>(std::min(255, f.mm));
                    n.held = static_cast<uint16_t>(std::min(65535, f.held));
                    n.a = std::min(t.end, f.end);
                    n.b = std::max(t.end, f.end);
                    const uint32_t exit = t.reversed ? f.end : t.end;   // where the read, as sequenced, runs out
                    n.strand = exit == n.a ? 0 : 1;
                    n.key = t.reversed ? len - f.in : t.tip;
                    if (n.g > 0) {
                        n.gap = o.s.substr(static_cast<size_t>(t.tip), static_cast<size_t>(n.g));
                        if (t.end != n.a) n.gap = reverseComplement(n.gap);
                    }
                    Beyond by;
                    by.end = f.end;
                    by.off = std::max(f.in, t.tip) - f.in;
                    by.odds = f.odds;
                    by.nom = out.tnoms.size();
                    for (int32_t q = f.in + by.off; q < len && q - f.in < static_cast<int32_t>(head[f.end].size()); ++q) {
                        by.s.push_back(o.s[static_cast<size_t>(q)]);
                        by.e.push_back(o.e[static_cast<size_t>(q)]);
                    }
                    out.beyonds.push_back(std::move(by));
                    out.tnoms.push_back(std::move(n));
                }
            };
            shareOut(givenBy.size(), threads, [&](size_t q) {
                for (size_t x = q * kBlock; x < std::min(tipReads.size(), (q + 1) * kBlock); ++x) enters(tipReads[x], givenBy[q]);
            });
            for (Given& x : givenBy) {
                for (Beyond& b : x.beyonds) { b.nom += tnoms.size(); beyonds.push_back(std::move(b)); }
                for (Nom& n : x.tnoms) tnoms.push_back(std::move(n));
                inWindow.insert(inWindow.end(), x.inWindow.begin(), x.inWindow.end());
                leavers += x.leavers;
                x = Given();
            }
            ::steady::sort(inWindow.begin(), inWindow.end());
            inWindow.erase(std::unique(inWindow.begin(), inWindow.end()), inWindow.end());
            // A short element with copies elsewhere is no neighbour: where the read's bases inside the
            // end it enters fit another place of the graph within the odds of a wrong join, or a part of
            // them at a unitig's edge does, this read does not say which place it reached. (TipRead asks
            // a unique word on the side the read leaves.) Seeds of the read and of the end itself, so that a
            // misread base hides no copy.
            size_t repeated = 0;
            if (!beyonds.empty()) {
                std::vector<Seeds::Item> asked;
                for (uint32_t i = 0; i < beyonds.size(); ++i) {
                    const Beyond& b = beyonds[i];
                    for (int32_t p = 0; p + kTipSeed <= static_cast<int32_t>(b.s.size()); ++p) {
                        uint32_t own = 0, code = 0;
                        const bool read = seedAt(b.s, static_cast<size_t>(p), own);
                        if (read) asked.push_back({own, {i, p}});
                        if (seedAt(head[b.end], static_cast<size_t>(b.off + p), code) && !(read && code == own)) asked.push_back({code, {i, p}});
                    }
                }
                const Seeds bseeds(asked, threads);
                std::vector<Seeds::Item>().swap(asked);
                std::vector<std::atomic<uint8_t>> elsewhere(tnoms.size());
                for (auto& x : elsewhere) x = 0;
                const double bar = std::log(1.0 / alpha);
                eachUnitig(g, threads, [&](uint32_t u) {
                    uint32_t code = 0;
                    for (int back = 0; back < 2; ++back) {
                        const std::string turned = back ? reverseComplement(g.nodes[u].seq) : std::string();
                        const std::string& s = back ? turned : g.nodes[u].seq;
                        const int64_t n = static_cast<int64_t>(s.size());
                        for (size_t p = 0; p + kTipSeed <= s.size(); ++p) {
                            if (!seedAt(s, p, code)) continue;
                            bseeds.each(code, [&](const std::pair<uint32_t, int32_t>& kv) {
                                const Beyond& b = beyonds[kv.first];
                                if (elsewhere[b.nom]) return;
                                const int64_t at = static_cast<int64_t>(p) - kv.second;
                                if (u == ends[b.end].u && back == (ends[b.end].e == 0 ? 0 : 1) && at == b.off) return;   // the place itself
                                double odds = 0;
                                for (int64_t q = std::max<int64_t>(0, -at); q < static_cast<int64_t>(b.s.size()) && at + q < n; ++q)
                                    odds += oddsOf(b.s[static_cast<size_t>(q)] == s[static_cast<size_t>(at + q)], b.e[static_cast<size_t>(q)]);
                                if (odds >= b.odds - bar) elsewhere[b.nom] = 1;
                            });
                        }
                    }
                });
                for (size_t i = 0; i < tnoms.size(); ++i) { tnoms[i].elsewhere = elsewhere[i]; repeated += elsewhere[i]; }
            }
            auto order = [](const Nom& x, const Nom& y) { return std::tie(x.a, x.b, x.read, x.g, y.elsewhere, y.held) < std::tie(y.a, y.b, y.read, y.g, x.elsewhere, x.held); };   // seen from both ends: the doubtful one stays
            ::steady::sort(tnoms.begin(), tnoms.end(), order);
            tnoms.erase(std::unique(tnoms.begin(), tnoms.end(), [](const Nom& x, const Nom& y) {
                            return x.a == y.a && x.b == y.b && x.read == y.read && x.g == y.g; }), tnoms.end());
            // Partners: every end either scan pairs it with.
            std::set<std::pair<uint32_t, uint32_t>> known;
            for (const Nom& n : all) known.insert({n.a, n.b});
            for (const Nom& n : tnoms) known.insert({n.a, n.b});
            std::vector<uint32_t> tpartners(nReal, 0);
            for (const auto& kv : known) { ++tpartners[kv.first]; if (kv.second != kv.first) ++tpartners[kv.second]; }
            std::vector<uint8_t> taken(nReal, 0);
            for (const auto& kv : bridged) taken[kv.first] = taken[kv.second] = 1;
            std::vector<uint32_t> twin(nReal, 0);
            for (const auto& kv : inWindow) ++twin[kv.first];

            // Pairs of mates that face each other over two dead ends, and the reads that face each end from
            // within a fragment's reach.
            struct Facing { int64_t da, db; uint64_t pairId; };
            std::map<std::pair<uint32_t, uint32_t>, std::vector<Facing>> links;
            std::vector<double> near(nReal, 0);
            for (size_t r = 0; r + 1 < pairedReads; r += 2) {
                const uint64_t x = facing[r], y = facing[r + 1];
                for (const uint64_t z : {x, y})
                    if (z != kNoPlace && static_cast<double>(z & 0x7fffffff) <= fragReach) near[z >> 32] += 1;
                if (x == kNoPlace || y == kNoPlace || (x >> 32) == (y >> 32)) continue;
                const uint64_t lo = std::min(x, y), hi = std::max(x, y);
                links[{static_cast<uint32_t>(lo >> 32), static_cast<uint32_t>(hi >> 32)}].push_back(
                    {static_cast<int64_t>(lo & 0x7fffffff), static_cast<int64_t>(hi & 0x7fffffff), static_cast<uint64_t>(r >> 1)});
            }

            tipov::PairDistances distances(hist, -(K - 1));
            size_t pairs = 0, approved = 0, alone = 0, byReads = 0, byPairs = 0, byOne = 0;
            for (size_t lo = 0; lo < tnoms.size();) {
                size_t hi = lo;
                while (hi < tnoms.size() && tnoms[hi].a == tnoms[lo].a && tnoms[hi].b == tnoms[lo].b) ++hi;
                std::vector<Nom> v(tnoms.begin() + static_cast<long>(lo), tnoms.begin() + static_cast<long>(hi));
                lo = hi;
                const uint32_t a = v[0].a, b = v[0].b;
                if (taken[a] || taken[b]) continue;
                ++pairs;
                // Reads whose bases fit another place as well stay partners (tpartners) and are no evidence.
                const size_t nominated = v.size();
                if (std::any_of(v.begin(), v.end(), [](const Nom& n) { return !n.elsewhere; }))
                    v.erase(std::remove_if(v.begin(), v.end(), [](const Nom& n) { return n.elsewhere != 0; }), v.end());
                // So does a fragment that already supports another join.
                const size_t fitting = v.size();
                const bool allSpent = once && std::all_of(v.begin(), v.end(), [&](const Nom& n) { return spent.count(n.pairId) != 0; });
                if (once && !allSpent)
                    v.erase(std::remove_if(v.begin(), v.end(), [&](const Nom& n) { return spent.count(n.pairId) != 0; }), v.end());
                // Fragments per distance; one fragment (two mates, or copies with one start) counts once.
                auto fragsOf = [&](int32_t gap, bool any) {
                    std::map<uint64_t, std::pair<int, int32_t>> first;   // the pair's smaller start: see startOf
                    for (const Nom& n : v)
                        if (any || n.g == gap) { const auto it = first.insert({n.pairId, startOf(n)}).first; it->second = std::min(it->second, startOf(n)); }
                    std::set<std::pair<int, int32_t>> starts;
                    for (const auto& kv : first) starts.insert(kv.second);
                    return starts.size();
                };
                int32_t gap = v[0].g;
                size_t modal = 0;
                for (const Nom& n : v) { const size_t f = fragsOf(n.g, false); if (f > modal) { modal = f; gap = n.g; } }
                const size_t total = fragsOf(0, true);
                std::vector<Nom> use;
                for (const Nom& n : v) if (n.g == gap) use.push_back(n);
                const size_t clean = static_cast<size_t>(std::min_element(use.begin(), use.end(), [](const Nom& x, const Nom& y) { return x.mm < y.mm; }) - use.begin());
                std::swap(use[0], use[clean]);

                TipSettled ts;
                ts.a = ends[a];
                ts.b = ends[b];
                ts.winA = std::max(twin[a], static_cast<uint32_t>(modal));   // a fragment that crosses lies in both windows
                ts.winB = std::max(twin[b], static_cast<uint32_t>(modal));
                ts.partnersA = tpartners[a];
                ts.partnersB = tpartners[b];
                if (v[0].elsewhere) ts.failed = "copy_elsewhere";
                else if (allSpent) ts.failed = "fragment_spent";
                else if (3 * modal < 2 * total) ts.failed = "several_distances";
                // Other fragments whose mates face each other over this junction at a length the library
                // has. Were every mate of the reads near one end thrown at random on the graph, this many
                // would lie near the other end and face it: a bound that needs no chimera rate.
                size_t across = 0;
                std::vector<int64_t> spanned;   // the lengths of all pairs across, less the gap
                {
                    std::set<uint64_t> crossed;
                    for (const Nom& n : v) crossed.insert(n.pairId);
                    std::set<std::pair<int64_t, int64_t>> at, atSpent;   // by place; a copy of a spent fragment is spent
                    const auto it = links.find({a, b});
                    if (once && it != links.end())
                        for (const Facing& f : it->second) if (spent.count(f.pairId)) atSpent.insert({f.da, f.db});
                    if (it != links.end())
                        for (const Facing& f : it->second) {
                            if (crossed.count(f.pairId) == 0) spanned.push_back(f.da + f.db);
                            if (crossed.count(f.pairId) == 0 && f.da + f.db + gap > 0 && static_cast<double>(f.da + f.db + gap) <= fragReach && atSpent.count({f.da, f.db}) == 0) {
                                at.insert({f.da, f.db});
                                ts.vouch.push_back(f.pairId);
                            }
                        }
                    across = at.size();
                    for (const Nom& n : v) if (n.g == gap) ts.held = std::max(ts.held, static_cast<int>(n.held));
                    const double random = std::min(near[a], near[b]) * fragReach / (2.0 * graphBases);
                    if (across > 0 && random < 1.0)
                        ts.pairOdds = std::exp(static_cast<double>(across) * std::log(std::max(1e-300, random)) - std::lgamma(static_cast<double>(across) + 1.0));
                }
                // One fragment and nothing else: a chimera of the library preparation looks the same, however
                // rare it is. That case belongs to OF and follows its switch.
                const bool single = modal + across < 2;
                ts.alone = modal < 2;
                alone += single;
                if (single && ofMode != 1 && !ts.failed) ts.failed = "one_fragment";

                // ---- the bases next to the junction. Column 0 is the first base beyond a's tip, column
                // `gap` the first base of b.
                const int32_t C0 = -kW, C1 = gap + kW;
                const size_t cols = static_cast<size_t>(C1 - C0);
                std::string ofA(cols, 0), ofB(cols, 0), path(cols, 'N');
                for (int32_t c = C0; c < C1; ++c) {
                    const size_t x = static_cast<size_t>(c - C0);
                    if (c < 0 && static_cast<size_t>(-c) <= ts.a.tail.size()) ofA[x] = ts.a.tail[ts.a.tail.size() - static_cast<size_t>(-c)];
                    if (c >= gap && static_cast<size_t>(c - gap) < ts.b.head.size()) ofB[x] = ts.b.head[static_cast<size_t>(c - gap)];
                    path[x] = ofA[x] ? ofA[x] : ofB[x] ? ofB[x] : c >= 0 && c < gap ? use[0].gap[static_cast<size_t>(c)] : 'N';
                }
                std::vector<std::array<double, 4>> like(cols, std::array<double, 4>{0, 0, 0, 0});
                std::vector<std::array<uint8_t, 8>> sure(cols, std::array<uint8_t, 8>{});   // [base * 2 + strand]: a sure base seen
                std::vector<uint32_t> seen(cols, 0);
                std::set<uint32_t> crossing, laid;
                for (const Nom& n : use) crossing.insert(n.read);
                int contraryReads = 0;
                std::map<uint64_t, std::vector<std::tuple<size_t, int, double, int>>> byFragment;
                for (uint32_t side = 0; side < 2; ++side) {
                    const uint32_t e = side == 0 ? a : b;
                    for (size_t x = tipAt[e]; x < tipAt[e + 1]; ++x) {
                        const TipRead& t = tipReads[x];
                        if (laid.count(t.read)) continue;
                        const Laid o = lay(t.read, t.reversed != 0);
                        const int32_t len = static_cast<int32_t>(o.s.size());
                        std::vector<std::tuple<size_t, int, double, int>> votes;
                        double beyond = 0, near = 0;
                        for (int32_t p = 0; p < len; ++p) {
                            const int32_t c = side == 0 ? p - t.tip : gap - 1 - (p - t.tip);
                            if (c < C0 || c >= C1) continue;
                            const size_t y = static_cast<size_t>(c - C0);
                            const char base = side == 0 ? o.s[static_cast<size_t>(p)] : comp(o.s[static_cast<size_t>(p)]);
                            const bool same = (ofA[y] && base == ofA[y]) || (ofB[y] && base == ofB[y]) || base == path[y];
                            (p >= t.tip ? beyond : near) += oddsOf(same, o.e[static_cast<size_t>(p)]);
                            votes.push_back(std::make_tuple(y, baseCode(base), o.e[static_cast<size_t>(p)], static_cast<int>((side == 1) != (t.reversed != 0))));
                        }
                        if (crossing.count(t.read) == 0) {
                            if (beyond < -sureOdds) ++contraryReads;
                            if (beyond < 0 || near < 0) continue;   // it goes another way: no vote on this path
                        }
                        laid.insert(t.read);
                        auto& f = byFragment[pairOf(t.read)];
                        f.insert(f.end(), votes.begin(), votes.end());
                    }
                }
                for (auto& kv : byFragment) {   // two mates on one column are one molecule: the surer base speaks
                    ::steady::sort(kv.second.begin(), kv.second.end(), [](const auto& x, const auto& y) {
                        return std::make_tuple(std::get<0>(x), std::get<2>(x), std::get<1>(x)) < std::make_tuple(std::get<0>(y), std::get<2>(y), std::get<1>(y)); });
                    size_t last = ~size_t{0};
                    for (const auto& w : kv.second) {
                        const size_t y = std::get<0>(w);
                        if (y == last) continue;
                        last = y;
                        const double e = std::get<2>(w);
                        for (int z = 0; z < 4; ++z) like[y][static_cast<size_t>(z)] += std::log(z == std::get<1>(w) ? 1.0 - e : e / 3.0);
                        if (e <= std::max(floorErr, alpha * 1.02)) sure[y][static_cast<size_t>(std::get<1>(w) * 2 + std::get<3>(w))] = 1;
                        ++seen[y];
                    }
                }
                std::string settled(cols, 'N');
                std::vector<uint8_t> weakCol(cols, 0);
                size_t rewritten = 0, disputed = 0;
                for (size_t y = 0; y < cols; ++y) {
                    const int32_t c = C0 + static_cast<int32_t>(y);
                    int best = 0;
                    for (int z = 1; z < 4; ++z) if (like[y][static_cast<size_t>(z)] > like[y][static_cast<size_t>(best)]) best = z;
                    double others = 0;
                    for (int z = 0; z < 4; ++z) if (z != best) others += std::exp(like[y][static_cast<size_t>(z)] - like[y][static_cast<size_t>(best)]);
                    const double wrong = others / (1.0 + others);
                    const bool agree = (!ofA[y] || !ofB[y] || ofA[y] == ofB[y]) && (ofA[y] || ofB[y]);
                    const char unitig = ofA[y] ? ofA[y] : ofB[y];
                    if (seen[y] == 0) {
                        settled[y] = unitig ? unitig : path[y];
                        weakCol[y] = 1;   // no read vouches for it: at the contig's end it was marked, inside a contig it stays marked
                        continue;
                    }
                    settled[y] = codeBase(best);
                    // The last K - 1 bases at the other end of a short unitig are a link's: a base further
                    // from the tip than K keeps what the unitig says.
                    if ((c < 0 ? -c : c - gap + 1) > K && unitig) { settled[y] = unitig; weakCol[y] = settled[y] != codeBase(best) && wrong <= alpha; }
                    // The unitig's own base stands unless the reads are sure of another.
                    if (agree && settled[y] != unitig && wrong > alpha) { settled[y] = unitig; weakCol[y] = 1; }
                    bool strands[2] = {false, false}, against = false;
                    for (int z = 0; z < 4; ++z)
                        for (int d = 0; d < 2; ++d) {
                            if (!sure[y][static_cast<size_t>(z * 2 + d)]) continue;
                            if (codeBase(z) == settled[y]) strands[d] = true; else against = true;
                        }
                    if (!agree || settled[y] != unitig) ++disputed;
                    if (wrong > alpha * 1.02) weakCol[y] = 1;
                    if (against && !(strands[0] && strands[1])) weakCol[y] = 1;
                    if (c < 0 && ofA[y] && settled[y] != ofA[y]) ++rewritten;
                    if (c >= gap && ofB[y] && settled[y] != ofB[y]) ++rewritten;
                }
                for (int32_t c = C0; c < C1; ++c) {
                    const size_t y = static_cast<size_t>(c - C0);
                    if (settled[y] == 'N') continue;
                    if (c < 0) ts.a.tail[ts.a.tail.size() - static_cast<size_t>(-c)] = settled[y];
                    if (c >= gap && static_cast<size_t>(c - gap) < ts.b.head.size()) ts.b.head[static_cast<size_t>(c - gap)] = settled[y];
                    if (c >= 0 && c < gap) { ts.gap.push_back(settled[y]); ts.weakGap.push_back(weakCol[y]); }
                }
                ts.a.head = reverseComplement(ts.a.tail);
                ts.b.tail = reverseComplement(ts.b.head);
                for (int32_t c = -1; c >= C0; --c) ts.weakA.push_back(weakCol[static_cast<size_t>(c - C0)]);
                for (int32_t c = std::max(0, gap); c < C1; ++c) ts.weakB.push_back(weakCol[static_cast<size_t>(c - C0)]);
                if (!ts.failed && contraryReads > 0) ts.failed = "contrary_reads";
                // The distance. Pairs of mates vouch for the neighbourhood only; the distance is the crossing
                // read's. Where the written path agrees with itself at a shift across the junction the read
                // may lie one unit off: one of them must hold the whole array and leave it on both sides. And
                // the lengths of the pairs across must not say another distance.
                size_t shiftsSeen = 0;
                int pairsSay = gap;
                double pairsOdds = 0;
                {
                    bool held = pinned(ts.a, ts.b, gap, ts.gap, use.data(), use.data() + use.size(), floorErr, &shiftsSeen);
                    // Bases that the reads rewrote may be the array itself, running on past the place where the
                    // read left it: the tips as they were must stand the test too.
                    if (held && rewritten > 0)
                        held = pinned(ends[a], ts.b, gap, ts.gap, use.data(), use.data() + use.size(), floorErr, nullptr) &&
                               pinned(ts.a, ends[b], gap, ts.gap, use.data(), use.data() + use.size(), floorErr, nullptr, true);
                    pairsOdds = distances.odds(spanned, gap, pairsSay);
                    if (!ts.failed && !held) ts.failed = "copy_number_open";
                    if (!ts.failed && pairsOdds > std::log(fragReach / alpha)) ts.failed = "pair_lengths";
                }
                ts.contrary = [&](int side, const OverRec& ov, const std::string& want, double strict) {
                    const uint32_t e = side == 0 ? a : b;
                    for (size_t x = tipAt[e]; x < tipAt[e + 1]; ++x) {
                        const TipRead& t = tipReads[x];
                        if (t.read != ov.read) continue;
                        const Laid o = lay(t.read, t.reversed != 0);
                        double odds = 0, mean = 0;
                        int bad = 0;
                        for (size_t q = 0; static_cast<size_t>(t.tip) + q < o.s.size() && q < want.size(); ++q) {
                            const size_t p = static_cast<size_t>(t.tip) + q;
                            const bool same = o.s[p] == want[q];
                            odds += oddsOf(same, o.e[p]);
                            if (o.e[p] > std::max(floorErr, alpha * 1.02)) continue;
                            mean += o.e[p];
                            bad += !same;
                        }
                        if (odds < 0) return true;
                        double below = 0;   // P(fewer than `bad` sure bases misread)
                        for (int n = 0; n < bad; ++n) below += std::exp(-mean + n * std::log(std::max(1e-12, mean)) - std::lgamma(n + 1.0));
                        return 1.0 - below < strict;
                    }
                    return true;
                };
                char note[320];
                std::snprintf(note, sizeof note, "fragments=%zu of=%zu pairs_across=%zu held=%d copies_elsewhere=%zu spent=%zu self_shifts=%zu pairs_say=%d~%.3g rewritten=%zu disputed=%zu contrary_far=%d floor_err=%.4f ", modal, total, across, ts.held, nominated - fitting, fitting - v.size(), shiftsSeen, pairsSay, pairsOdds, rewritten,
                              disputed, contraryReads, floorErr);
                ts.note = note;
                if (evaluate(use, SGroup{0, use.size(), modal}, &ts)) {
                    ++approved;
                    (modal > 1 ? byReads : across > 0 ? byPairs : byOne) += 1;
                    taken[a] = taken[b] = 1;
                }
            }
            std::fprintf(stderr, "[tips-bridge-sum] mode=%d tip_reads=%zu leaving=%zu nominations=%zu pairs=%zu one_fragment=%zu copies_elsewhere=%zu approved=%zu crossed_by_several=%zu by_one_and_pairs=%zu by_one=%zu qualities=%d\n", tipsMode, tipReads.size(),
                         leavers, tnoms.size(), pairs, alone, repeated, approved, byReads, byPairs, byOne, reads.hasSequencedQualities() ? 1 : 0);
        }
        std::string tally;
        for (const auto& kv : reasons) tally += " " + kv.first + "=" + std::to_string(kv.second);
        std::fprintf(stderr, "[dropout-single-sum] mode=%d candidates=%zu approved=%zu%s\n", singleMode,
                     st.singleCandidates, st.singleApproved, tally.c_str());
        std::vector<uint64_t>().swap(placeOf);
        std::vector<uint64_t>().swap(facing);
    }
    sampleRss();

    // ---- 5. insertion (closeGapsByOverlap::insertBridge convention) -----------------------
    const size_t K1 = static_cast<size_t>(K - 1);
    std::vector<std::array<uint32_t, 2>> singleEnds;   // of the one-fragment bridges made
    for (const Accepted& ac : accepted) {
        const End& EA = ends[ac.a];
        const End& EB = ends[ac.b];
        // M10: the outcome of an accepted bridge at insertion (report-only).
        auto ledgerRow = [&](const char* decision, const char* why) {
            if (!ledger::enabled()) return;
            char detail[192];
            std::snprintf(detail, sizeof detail, "gap=%d;reads=%zu;modal=%zu;cov_a=%.2f;cov_b=%.2f;len_a=%zu;len_b=%zu",
                          static_cast<int>(ac.g), ac.reads, ac.modal, EA.cov, EB.cov, EA.len, EB.len);
            const uint64_t jkey = ledger::key::join(g.nodes[EA.u].seq, EA.e, g.nodes[EB.u].seq, EB.e, K);
            ledger::join(K, "dropout", EA.u, EA.e, EB.u, EB.e, static_cast<double>(ac.pairs), ledger::kNA, -1,
                         ledger::kNA, static_cast<long long>(ac.frags), detail, decision, why, jkey);
            if (dmaudit::on()) {   // v1.8 SC: matrix audit, reads only
                dm::Features gf;
                gf.gap_kind = 3;   // gap_bridge
                gf.votes = static_cast<double>(ac.pairs);
                gf.len_bp = static_cast<double>(ac.g);
                dmaudit::gap("dropout", K, 0, EA.u, EA.e, EB.u, EB.e, jkey, decision, gf, [&]() {
                    dmaudit::ObjectSeq o;
                    const std::string& sa = g.nodes[EA.u].seq;
                    const std::string& sb = g.nodes[EB.u].seq;
                    const std::string a = EA.e == 1 ? sa : reverseComplement(sa);
                    const std::string b = EB.e == 0 ? sb : reverseComplement(sb);
                    o.a = a.size() > 150 ? a.substr(a.size() - 150) : a;
                    o.b = b.size() > 150 ? b.substr(0, 150) : b;
                    return o;
                });
            }
        };
        if (g.nodes[EA.u].deleted || g.nodes[EB.u].deleted) { ledgerRow("refuse", "end_deleted"); continue; }
        if (!g.nodes[EA.u].ends[EA.e].empty() || !g.nodes[EB.u].ends[EB.e].empty()) {
            ledgerRow("refuse", "end_already_bridged");
            continue;
        }
        std::string bseq = EA.tail.substr(EA.tail.size() - K1);
        if (ac.g >= 0) {
            bseq += ac.consensus;
            bseq += EB.head.substr(0, K1);
        } else {
            const size_t o = static_cast<size_t>(-ac.g);
            if (o > K1) { ledgerRow("refuse", "overlap_longer_than_k_minus_1"); continue; }
            bseq += EB.head.substr(o, K1 - o);
        }
        if (bseq.size() < static_cast<size_t>(K)) { ledgerRow("refuse", "bridge_shorter_than_k"); continue; }   // must be a legal unitig
        // TIPS: the settled last bases of the two ends go into their unitigs, once nothing can refuse the join.
        if (tipsMode == 1)
            for (const End* E : {&EA, &EB}) {
                std::string& seq = g.nodes[E->u].seq;
                if (E->e == 1) seq.replace(seq.size() - E->tail.size(), E->tail.size(), E->tail);
                else seq.replace(0, E->head.size(), E->head);
            }
        ledgerRow("accept", ac.g < 0 ? "bridged_overlap" : "bridged_gap");
        if (trace) {
            const size_t fl = 30;
            std::string junction = EA.tail.substr(EA.tail.size() - fl);
            if (ac.g >= 0) junction += ac.consensus + EB.head.substr(0, fl);
            else junction += EB.head.substr(static_cast<size_t>(-ac.g), fl);
            std::fprintf(stderr,
                         "[dropoutbridge-join] a=%u:%d b=%u:%d gap=%d reads=%zu frags=%zu cov_a=%.2f "
                         "cov_b=%.2f len_a=%zu len_b=%zu pairs=%zu modal=%zu bridge_len=%zu junction=%s\n",
                         EA.u, EA.e, EB.u, EB.e, static_cast<int>(ac.g), ac.reads, ac.frags, EA.cov,
                         EB.cov, EA.len, EB.len, ac.pairs, ac.modal, bseq.size(), junction.c_str());
        }
        Unitig nb;
        nb.seq = std::move(bseq);
        nb.coverage = std::min(EA.cov, EB.cov);
        const uint32_t b = static_cast<uint32_t>(g.nodes.size());
        g.nodes.push_back(std::move(nb));
        linkEnds(g, EA.u, EA.e, b, 0);
        linkEnds(g, b, 1, EB.u, EB.e);
        ++st.bridged;
        if (ac.g < 0) ++st.overlapBridged;
        else st.bpAdded += static_cast<size_t>(ac.g);
        if (ac.single >= 0) {
            ++st.singleBridged;
            st.singleJunctions.push_back(singleJunctions[static_cast<size_t>(ac.single)]);
            st.singleJunctions.back().overlap = ac.g < 0 ? static_cast<size_t>(-ac.g) : 0;
            singleEnds.push_back({ac.a, ac.b});
        }
    }
    if (guard && !singleEnds.empty()) {
        // The unsupported-tip rule of p2_ends.h, on both ends of every bridge as they were before it.
        auto stretch = [&](uint32_t e) {   // the last bases, in the end's OUT orientation
            const std::string& s = g.nodes[ends[e].u].seq;
            const size_t n = std::min(s.size(), dsingle::kTipStretch);
            return ends[e].e == 1 ? s.substr(s.size() - n) : reverseComplement(s.substr(0, n));
        };
        const size_t first = st.singleJunctions.size() - singleEnds.size();
        for (size_t i = 0; i < singleEnds.size(); ++i) {
            st.singleJunctions[first + i].outLeft = stretch(singleEnds[i][0]);
            st.singleJunctions[first + i].outRight = stretch(singleEnds[i][1]);
        }
        dsingle::measureTips(st.singleJunctions, first, reads, threads, "single-guard-tips");
    }
    if (singleMode != 0)
        std::fprintf(stderr, "[dropout-single-bridged] mode=%d approved=%zu bridged=%zu\n", singleMode,
                     st.singleApproved, st.singleBridged);
    if (st.bridged > 0) {
        st.merged = g.compact();
        st.error = g.validate();
        if (!st.error.empty()) st.error = "dropout bridge left an invalid graph: " + st.error;
    }
    sampleRss();
    st.rssDeltaMb = static_cast<double>(rssPeak - rss0) / (1024.0 * 1024.0);
    st.seconds = timer.elapsed();
    return st;
}

}  // namespace

DropoutBridgeStats bridgeDropouts(UnitigGraph& g, const SequenceStore& reads, int threads, uint32_t minReads, bool trace,
                                  std::set<uint64_t>* spent) {
    int guardFlag = static_cast<int>(env::integer("TESSERACT_SINGLE_GUARD", 0));
    const int singleFlag = static_cast<int>(env::integer("TESSERACT_DROPOUT_SINGLE", 0));
    const int tipsFlag = static_cast<int>(env::integer("TESSERACT_TIPS", 0));
    if (guardFlag == 2 && (singleFlag != 0 || tipsFlag != 0)) {
        // An audit changes nothing: it looks at a copy, and the rule that is on decides as without it.
        UnitigGraph copy = g;
        std::set<uint64_t> none;
        bridgeWith(copy, reads, threads, minReads, false, guardFlag, 0, 0, none);
        guardFlag = 0;
    }
    std::set<uint64_t> own;
    return bridgeWith(g, reads, threads, minReads, trace, guardFlag, singleFlag, tipsFlag, spent ? *spent : own);
}

std::string formatDropoutBridgeStats(const DropoutBridgeStats& s) {
    char buf[1024];
    std::snprintf(buf, sizeof(buf),
                  "[dropoutbridge] K=%d med=%.2f deadends=%zu eligible=%zu anchors=%zu anchors_dropped=%zu "
                  "reads_hit=%zu pairs_nominated=%zu ref_minreads=%zu ref_dup=%zu ref_modal=%zu "
                  "ref_consensus=%zu ref_competing=%zu ref_overlap=%zu ref_lowcx=%zu ref_self=%zu "
                  "bridged=%zu overlap_bridged=%zu bp_added=%zu seconds=%.2f min_reads=%u nominations=%zu "
                  "ends_noanchor=%zu merged=%zu raw_gap_votes=%zu masked_hits=%zu rss_delta_mb=%.1f enabled=%d",
                  s.k, s.medianCoverage, s.deadEnds, s.eligible, s.anchors, s.anchorsDropped, s.readsHit,
                  s.pairsNominated, s.refMinReads, s.refDup, s.refModal, s.refConsensus, s.refCompeting,
                  s.refOverlap, s.refLowComplexity, s.refSelf, s.bridged, s.overlapBridged, s.bpAdded,
                  s.seconds, s.minReads, s.nominations, s.endsNoAnchor, s.merged, s.rawGapVotes,
                  s.maskedHits, s.rssDeltaMb, s.enabled ? 1 : 0);
    return buf;
}

}  // namespace ts
