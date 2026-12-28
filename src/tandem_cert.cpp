#include "tandem_cert.h"
#include "worker_pool.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <thread>

#include "graph.h"
#include "seqio.h"
#include "tandem_count.h"
#include "steady_sort.h"

namespace ts {
namespace tandem {
namespace {

uint64_t oid(uint32_t u, int o) { return (static_cast<uint64_t>(u) << 1) | static_cast<uint64_t>(o & 1); }
uint32_t unitigOf(uint64_t x) { return static_cast<uint32_t>(x >> 1); }
int orientOf(uint64_t x) { return static_cast<int>(x & 1); }
uint64_t flip(uint64_t x) { return x ^ 1; }

// Live successors of an oriented node; a duplicated adjacency entry is one successor.
std::vector<uint64_t> successors(const UnitigGraph& g, uint64_t x) {
    std::vector<uint64_t> out;
    for (const Link& l : g.exits(unitigOf(x), orientOf(x))) {
        if (l.to >= g.nodes.size() || g.nodes[l.to].deleted) continue;
        const uint64_t y = oid(l.to, UnitigGraph::enterOrient(l));
        if (std::find(out.begin(), out.end(), y) == out.end()) out.push_back(y);
    }
    return out;
}
std::vector<uint64_t> predecessors(const UnitigGraph& g, uint64_t x) {
    std::vector<uint64_t> out = successors(g, flip(x));
    for (uint64_t& y : out) y = flip(y);
    return out;
}
// B is a loop body of R: it leaves R, returns to R, and touches nothing else.
bool isBody(const UnitigGraph& g, uint64_t R, uint64_t B) {
    if (unitigOf(B) == unitigOf(R)) return false;
    const std::vector<uint64_t> s = successors(g, B), p = predecessors(g, B);
    return s.size() == 1 && s[0] == R && p.size() == 1 && p[0] == R;
}

// ---- pattern counting ------------------------------------------------------------------------
// A pattern is a substring of a unitig's forward sequence; an occurrence is a match of it, or of
// its reverse complement, in a read. Exact patterns are found through one seed (their first
// seedLen bases, and the first seedLen bases of their reverse complement) and then verified base
// by base. Near patterns (the variant census) are found through four disjoint seeds, so that a
// match with up to kNearMismatches substitutions keeps one of them intact, and verified by
// Hamming distance. A masked or ambiguous read base matches nothing.
enum : uint8_t {
    kClassified = 0,      // a repeat node: every occurrence is classified by its flank bases, per fragment
    kPerFragment = 1,     // counted once per fragment (the larger of the two mates' counts)
    kPerOccurrence = 2,   // counted per occurrence (k-mer depth)
};
struct Pattern {
    uint32_t node = 0, off = 0, len = 0;
    uint8_t kind = kPerOccurrence;
};
// A near pattern. `control`: the kFlank bases on either side of it in its unitig are the genome's
// own, so a fragment that carries other bases there shows a pairing that does not exist.
struct NearPattern {
    uint32_t node = 0, off = 0, len = 0;
    bool control = false;
};
struct NearCounts {
    uint64_t exact = 0;     // fragments containing the pattern
    uint64_t near = 0;      // ... containing it with 1..kNearMismatches substitutions
    uint64_t carried = 0;   // control: fragments containing it together with kFlank bases on each side
    uint64_t stray = 0;     // control: of those, the ones whose flank bases are not the genome's
};

uint64_t mix(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

// The 2-bit packing of s[from, from + len), or of its reverse complement. false when a base is not ACGT.
bool packSeed(const std::string& s, size_t from, int len, bool reverse, uint64_t& out) {
    out = 0;
    for (int j = 0; j < len; ++j) {
        const int c = baseCode(reverse ? s[from + static_cast<size_t>(len - 1 - j)] : s[from + static_cast<size_t>(j)]);
        if (c < 0) return false;
        out = (out << 2) | static_cast<uint64_t>(reverse ? 3 - c : c);
    }
    return true;
}

class SeedIndex {
public:
    // `shift`: where the seed starts inside the pattern as the read shows it (0 for exact patterns).
    struct Entry { uint32_t pattern; uint32_t rev; int32_t shift; int32_t next; };

    SeedIndex(const std::vector<std::pair<uint64_t, Entry>>& seeds, int seedLen) : seedLen_(seedLen) {
        size_t slots = 16;
        while (slots < seeds.size() * 2) slots <<= 1;
        keys_.assign(slots, kEmpty);
        head_.assign(slots, -1);
        mask_ = slots - 1;
        size_t bits = size_t{1} << 16;
        while (bits < seeds.size() * 16 && bits < (size_t{1} << 26)) bits <<= 1;
        bloom_.assign(bits / 64, 0);
        bloomMask_ = bits - 1;
        entries_.reserve(seeds.size());
        for (const auto& sd : seeds) {
            const uint64_t h = mix(sd.first);
            size_t slot = h & mask_;
            while (keys_[slot] != kEmpty && keys_[slot] != sd.first) slot = (slot + 1) & mask_;
            keys_[slot] = sd.first;
            Entry e = sd.second;
            e.next = head_[slot];
            head_[slot] = static_cast<int32_t>(entries_.size());
            entries_.push_back(e);
            const uint64_t b = (h >> 32) & bloomMask_;
            bloom_[b >> 6] |= uint64_t{1} << (b & 63);
        }
    }
    int seedLen() const { return seedLen_; }
    bool empty() const { return entries_.empty(); }
    // Index of the first entry carrying `seed`, or -1; follow Entry::next.
    int32_t find(uint64_t seed) const {
        const uint64_t h = mix(seed);
        const uint64_t b = (h >> 32) & bloomMask_;
        if (!((bloom_[b >> 6] >> (b & 63)) & 1ULL)) return -1;
        size_t slot = h & mask_;
        while (keys_[slot] != kEmpty) {
            if (keys_[slot] == seed) return head_[slot];
            slot = (slot + 1) & mask_;
        }
        return -1;
    }
    const Entry& entry(int32_t i) const { return entries_[static_cast<size_t>(i)]; }

private:
    static constexpr uint64_t kEmpty = std::numeric_limits<uint64_t>::max();   // a seed has at most 62 bits
    int seedLen_;
    std::vector<uint64_t> keys_;
    std::vector<int32_t> head_;
    std::vector<Entry> entries_;
    std::vector<uint64_t> bloom_;
    uint64_t mask_ = 0, bloomMask_ = 0;
};

// The neighbour bases that classify a read through R, as base codes in R's frame.
struct Flanks {
    std::vector<int8_t> leftA, leftB;     // the bases before R (last element adjacent to R)
    std::vector<int8_t> rightB, rightE;   // the bases after R (first element adjacent to R)
};

std::vector<int8_t> codes(const std::string& s) {
    std::vector<int8_t> out(s.size());
    for (size_t i = 0; i < s.size(); ++i) out[i] = static_cast<int8_t>(baseCode(s[i]));
    return out;
}
// The last (up to) m bases an oriented predecessor contributes before R begins.
std::vector<int8_t> leftFlank(const UnitigGraph& g, uint64_t pred, size_t ov, size_t m) {
    const std::string s = g.oriented(unitigOf(pred), orientOf(pred));
    if (s.size() <= ov) return {};
    const size_t have = std::min(m, s.size() - ov);
    return codes(s.substr(s.size() - ov - have, have));
}
// The first (up to) m bases an oriented successor contributes after R ends.
std::vector<int8_t> rightFlank(const UnitigGraph& g, uint64_t succ, size_t ov, size_t m) {
    const std::string s = g.oriented(unitigOf(succ), orientOf(succ));
    if (s.size() <= ov) return {};
    const size_t have = std::min(m, s.size() - ov);
    return codes(s.substr(ov, have));
}

using ClassCounts = std::array<uint64_t, 9>;   // [left * 3 + right]; left A,B,other; right B,E,other

// One pass over the reads, fragment by fragment (the mate of read i is i ^ 1 below
// reads.pairedReads(); a read above it is a fragment of its own).
//   Patterns [0, flanks.size()) are the repeat nodes of the loci (each whole, forward): an
//   occurrence is classified by its flanks into `classes`. Every other exact pattern is counted
//   in `counts`, per fragment or per occurrence as its kind says. Near patterns are counted in
//   `nearCounts`. A fragment-level count is the larger of the two mates' counts: two mates that
//   overlap show one molecule twice, while two occurrences in one read are two places.
void scanReads(const UnitigGraph& g, const SequenceStore& reads, const std::vector<Pattern>& pats,
               const std::vector<Flanks>& flanks, int seedLen, const std::vector<NearPattern>& nearPats,
               int nearSeedLen, int threads, std::vector<uint64_t>& counts, std::vector<ClassCounts>& classes,
               std::vector<NearCounts>& nearCounts) {
    std::vector<std::pair<uint64_t, SeedIndex::Entry>> seeds;
    seeds.reserve(pats.size() * 2);
    for (size_t i = 0; i < pats.size(); ++i) {
        const Pattern& p = pats[i];
        const std::string& s = g.nodes[p.node].seq;
        if (p.len < static_cast<uint32_t>(seedLen) || static_cast<size_t>(p.off) + p.len > s.size()) continue;
        uint64_t f = 0, r = 0;
        if (!packSeed(s, p.off, seedLen, false, f) || !packSeed(s, p.off + p.len - static_cast<size_t>(seedLen), seedLen, true, r)) continue;
        seeds.push_back({f, SeedIndex::Entry{static_cast<uint32_t>(i), 0, 0, -1}});
        seeds.push_back({r, SeedIndex::Entry{static_cast<uint32_t>(i), 1, 0, -1}});
    }
    const SeedIndex index(seeds, seedLen);
    // Four disjoint seeds per near pattern, at multiples of a quarter of its length.
    std::vector<std::pair<uint64_t, SeedIndex::Entry>> nearSeeds;
    if (nearSeedLen >= kMinNearSeed) {
        for (size_t i = 0; i < nearPats.size(); ++i) {
            const NearPattern& p = nearPats[i];
            const std::string& s = g.nodes[p.node].seq;
            const uint32_t quarter = p.len / 4;
            if (quarter < static_cast<uint32_t>(nearSeedLen) || static_cast<size_t>(p.off) + p.len > s.size()) continue;
            for (uint32_t c = 0; c < 4; ++c) {
                uint64_t f = 0, r = 0;
                const size_t from = p.off + static_cast<size_t>(c) * quarter;
                if (!packSeed(s, from, nearSeedLen, false, f) || !packSeed(s, from, nearSeedLen, true, r)) continue;
                nearSeeds.push_back({f, SeedIndex::Entry{static_cast<uint32_t>(i), 0, static_cast<int32_t>(c * quarter), -1}});
                nearSeeds.push_back({r, SeedIndex::Entry{static_cast<uint32_t>(i), 1,
                                                         static_cast<int32_t>(p.len - c * quarter - static_cast<uint32_t>(nearSeedLen)), -1}});
            }
        }
    }
    const SeedIndex nearIndex(nearSeeds, std::max(1, nearSeedLen));
    const bool nearOn = !nearIndex.empty();

    const size_t nPairs = reads.pairedReads() / 2;
    const size_t nFragments = nPairs + (reads.size() - nPairs * 2);
    const size_t T = static_cast<size_t>(std::max(1, threads));
    std::vector<std::vector<uint64_t>> localCounts(T);
    std::vector<std::vector<ClassCounts>> localClasses(T);
    std::vector<std::vector<NearCounts>> localNear(T);
    const uint64_t seedMask = seedLen >= 32 ? ~uint64_t{0} : ((uint64_t{1} << (2 * seedLen)) - 1);
    const uint64_t nearMask = nearSeedLen >= 32 ? ~uint64_t{0} : ((uint64_t{1} << (2 * std::max(1, nearSeedLen))) - 1);

    // One fragment-level observation: `key` is the pattern, `sub` the class (9 = the pattern itself;
    // near patterns: 0 exact, 1 near, 2 carried, 3 stray), `mate` which read showed it.
    struct Hit {
        uint32_t key; uint8_t sub, mate;
        bool operator<(const Hit& o) const { return key != o.key ? key < o.key : sub != o.sub ? sub < o.sub : mate < o.mate; }
    };
    // Adds, for every (key, sub), the larger of the two mates' counts.
    auto fold = [](std::vector<Hit>& hits, const auto& add) {
        ::steady::sort(hits.begin(), hits.end());
        for (size_t i = 0; i < hits.size();) {
            size_t j = i;
            uint64_t c[2] = {0, 0};
            while (j < hits.size() && hits[j].key == hits[i].key && hits[j].sub == hits[i].sub) { ++c[hits[j].mate & 1]; ++j; }
            add(hits[i].key, hits[i].sub, std::max(c[0], c[1]));
            i = j;
        }
        hits.clear();
    };

    auto worker = [&](size_t tid) {
        std::vector<uint64_t>& cnt = localCounts[tid];
        std::vector<ClassCounts>& cls = localClasses[tid];
        std::vector<NearCounts>& nr = localNear[tid];
        cnt.assign(pats.size(), 0);
        cls.assign(flanks.size(), ClassCounts{});
        nr.assign(nearPats.size(), NearCounts{});
        std::vector<int8_t> rd;
        std::vector<Hit> hits, nearHits;
        struct Seen { uint32_t pattern; uint32_t rev; long start; };
        std::vector<Seen> seen;   // near occurrences already verified in this read (several seeds find one)

        auto scanRead = [&](size_t read, uint8_t mate) {
            const uint32_t len = reads.length(read);
            if (len < static_cast<uint32_t>(std::min(seedLen, nearOn ? nearSeedLen : seedLen))) return;
            rd.resize(len);
            for (uint32_t p = 0; p < len; ++p) rd[p] = static_cast<int8_t>(reads.baseAt(read, p));
            seen.clear();
            uint64_t fwd = 0, fwdNear = 0;
            int valid = 0;
            for (uint32_t i = 0; i < len; ++i) {
                const int c = rd[i];
                if (c < 0) { valid = 0; fwd = 0; fwdNear = 0; continue; }
                fwd = ((fwd << 2) | static_cast<uint64_t>(c)) & seedMask;
                fwdNear = ((fwdNear << 2) | static_cast<uint64_t>(c)) & nearMask;
                ++valid;
                if (nearOn && valid >= nearSeedLen) {
                    for (int32_t e = nearIndex.find(fwdNear); e >= 0; e = nearIndex.entry(e).next) {
                        const SeedIndex::Entry& en = nearIndex.entry(e);
                        const NearPattern& pat = nearPats[en.pattern];
                        const long start = static_cast<long>(i) + 1 - nearSeedLen - en.shift;
                        const long L = static_cast<long>(pat.len);
                        if (start < 0 || start + L > static_cast<long>(len)) continue;
                        bool dup = false;
                        for (const Seen& sn : seen) if (sn.pattern == en.pattern && sn.rev == en.rev && sn.start == start) { dup = true; break; }
                        if (dup) continue;
                        seen.push_back({en.pattern, en.rev, start});
                        const std::string& s = g.nodes[pat.node].seq;
                        // The genome base at offset d of the pattern as this read shows it (d may reach into the flanks).
                        auto want = [&](long d) -> int {
                            const int code = baseCode(s[static_cast<size_t>(static_cast<long>(pat.off) + (en.rev ? L - 1 - d : d))]);
                            return code < 0 ? 4 : (en.rev ? 3 - code : code);
                        };
                        int dist = 0;
                        for (long j = 0; j < L && dist <= kNearMismatches; ++j)
                            if (rd[static_cast<size_t>(start + j)] != want(j)) ++dist;
                        if (dist > kNearMismatches) continue;
                        if (dist > 0) { nearHits.push_back({en.pattern, 1, mate}); continue; }
                        nearHits.push_back({en.pattern, 0, mate});
                        if (!pat.control) continue;
                        if (start < kFlank || start + L + kFlank > static_cast<long>(len)) continue;
                        bool carried = true, own = true;
                        for (long d = -kFlank; d < L + kFlank && carried; ++d) {
                            if (d == 0) d = L;
                            const int code = rd[static_cast<size_t>(start + d)];
                            if (code < 0) carried = false;
                            else if (code != want(d)) own = false;
                        }
                        if (!carried) continue;
                        nearHits.push_back({en.pattern, 2, mate});
                        if (!own) nearHits.push_back({en.pattern, 3, mate});
                    }
                }
                if (valid < seedLen) continue;
                for (int32_t e = index.find(fwd); e >= 0; e = index.entry(e).next) {
                    const SeedIndex::Entry& en = index.entry(e);
                    const Pattern& pat = pats[en.pattern];
                    const uint32_t start = i + 1 - static_cast<uint32_t>(seedLen);
                    if (start + pat.len > len) continue;
                    const std::string& s = g.nodes[pat.node].seq;
                    bool match = true;
                    if (!en.rev) {
                        for (uint32_t j = static_cast<uint32_t>(seedLen); j < pat.len; ++j)
                            if (rd[start + j] != baseCode(s[pat.off + j])) { match = false; break; }
                    } else {
                        for (uint32_t j = static_cast<uint32_t>(seedLen); j < pat.len; ++j) {
                            const int code = baseCode(s[pat.off + pat.len - 1 - j]);
                            if (code < 0 || rd[start + j] != 3 - code) { match = false; break; }
                        }
                    }
                    if (!match) continue;
                    if (pat.kind == kPerOccurrence) { ++cnt[en.pattern]; continue; }
                    if (pat.kind == kPerFragment) { hits.push_back({en.pattern, 9, mate}); continue; }
                    // A read through R. `at(d)`: the base at offset d in R's frame (d < 0 before R,
                    // d >= |R| after it), -1 when the read does not carry it.
                    const Flanks& f = flanks[en.pattern];
                    const long L = static_cast<long>(pat.len);
                    auto at = [&](long d) -> int {
                        const long pos = en.rev ? static_cast<long>(start) + L - 1 - d : static_cast<long>(start) + d;
                        if (pos < 0 || pos >= static_cast<long>(len)) return -1;
                        const int code = rd[static_cast<size_t>(pos)];
                        return code < 0 ? -1 : (en.rev ? 3 - code : code);
                    };
                    auto matchLeft = [&](const std::vector<int8_t>& fl) {
                        if (fl.empty()) return false;
                        const long m = static_cast<long>(fl.size());
                        for (long q = 0; q < m; ++q)
                            if (at(q - m) != fl[static_cast<size_t>(q)]) return false;
                        return true;
                    };
                    auto matchRight = [&](const std::vector<int8_t>& fl) {
                        if (fl.empty()) return false;
                        for (size_t q = 0; q < fl.size(); ++q)
                            if (at(L + static_cast<long>(q)) != fl[q]) return false;
                        return true;
                    };
                    auto carries = [&](long from, long to) {   // every base of [from, to) is in the read
                        for (long d = from; d < to; ++d) if (at(d) < 0) return false;
                        return true;
                    };
                    int left = -1, right = -1;
                    if (matchLeft(f.leftA)) left = 0;
                    else if (matchLeft(f.leftB)) left = 1;
                    else if (carries(-static_cast<long>(std::max(f.leftA.size(), f.leftB.size())), 0)) left = 2;
                    if (left < 0) continue;
                    if (matchRight(f.rightB)) right = 0;
                    else if (matchRight(f.rightE)) right = 1;
                    else if (carries(L, L + static_cast<long>(std::max(f.rightB.size(), f.rightE.size())))) right = 2;
                    if (right < 0) continue;
                    hits.push_back({en.pattern, static_cast<uint8_t>(left * 3 + right), mate});
                }
            }
        };

        const size_t lo = nFragments * tid / T, hi = nFragments * (tid + 1) / T;
        for (size_t frag = lo; frag < hi; ++frag) {
            if (frag < nPairs) { scanRead(frag * 2, 0); scanRead(frag * 2 + 1, 1); }
            else scanRead(nPairs * 2 + (frag - nPairs), 0);
            if (!hits.empty())
                fold(hits, [&](uint32_t key, uint8_t sub, uint64_t c) {
                    if (sub == 9) cnt[key] += c; else cls[key][sub] += c;
                });
            if (!nearHits.empty())
                fold(nearHits, [&](uint32_t key, uint8_t sub, uint64_t c) {
                    NearCounts& x = nr[key];
                    (sub == 0 ? x.exact : sub == 1 ? x.near : sub == 2 ? x.carried : x.stray) += c;
                });
        }
    };
    WorkerPool pool;
    for (size_t t = 0; t < T; ++t) pool.emplace_back(worker, t);
    for (auto& th : pool) th.join();

    counts.assign(pats.size(), 0);
    classes.assign(flanks.size(), ClassCounts{});
    nearCounts.assign(nearPats.size(), NearCounts{});
    for (size_t t = 0; t < T; ++t) {
        for (size_t i = 0; i < pats.size(); ++i) counts[i] += localCounts[t][i];
        for (size_t i = 0; i < flanks.size(); ++i)
            for (size_t q = 0; q < 9; ++q) classes[i][q] += localClasses[t][i][q];
        for (size_t i = 0; i < nearPats.size(); ++i) {
            nearCounts[i].exact += localNear[t][i].exact;
            nearCounts[i].near += localNear[t][i].near;
            nearCounts[i].carried += localNear[t][i].carried;
            nearCounts[i].stray += localNear[t][i].stray;
        }
    }
}

// Up to `want` distinct windows of `len` bases, evenly spaced over the single-copy unitigs.
struct Slot { uint32_t node = 0, off = 0; };
std::vector<Slot> spread(const UnitigGraph& g, const std::vector<uint8_t>& ok, size_t len, size_t want) {
    std::vector<Slot> out;
    uint64_t total = 0;
    for (size_t u = 0; u < g.nodes.size(); ++u)
        if (u < ok.size() && ok[u] && !g.nodes[u].deleted && g.nodes[u].seq.size() >= len)
            total += g.nodes[u].seq.size() - len + 1;
    if (total == 0 || want == 0) return out;
    std::vector<uint64_t> targets;
    for (size_t i = 0; i < want; ++i) {
        const uint64_t t = static_cast<uint64_t>((static_cast<long double>(i) + 0.5L) * static_cast<long double>(total) /
                                                 static_cast<long double>(want));
        if (targets.empty() || t != targets.back()) targets.push_back(std::min(t, total - 1));
    }
    uint64_t acc = 0;
    size_t ti = 0;
    for (size_t u = 0; u < g.nodes.size() && ti < targets.size(); ++u) {
        if (!(u < ok.size() && ok[u] && !g.nodes[u].deleted && g.nodes[u].seq.size() >= len)) continue;
        const uint64_t span = g.nodes[u].seq.size() - len + 1;
        while (ti < targets.size() && targets[ti] < acc + span) {
            out.push_back({static_cast<uint32_t>(u), static_cast<uint32_t>(targets[ti] - acc)});
            ++ti;
        }
        acc += span;
    }
    return out;
}

void meanVar(const std::vector<double>& v, double& mean, double& var) {
    mean = var = 0;
    if (v.empty()) return;
    for (double x : v) mean += x;
    mean /= static_cast<double>(v.size());
    if (v.size() < 2) return;
    for (double x : v) var += (x - mean) * (x - mean);
    var /= static_cast<double>(v.size() - 1);
}

// Two-sided tail of a gamma-Poisson (negative binomial) count with gamma shape r and mean m:
// twice the smaller of P(X <= c) and P(X >= c), at most 1.
double countTwoSided(double c, double r, double m) {
    if (!(m > 0) || !(r > 0)) return 1.0;
    const long n = std::max(0L, std::lround(c));
    const double q = m / (r + m);   // P(k) = Gamma(k + r) / (k! Gamma(r)) (1 - q)^r q^k
    double logp = r * std::log1p(-q), lower = 0, below = 0;
    for (long k = 0; k <= n; ++k) {
        const double pk = std::exp(logp);
        lower += pk;
        if (k < n) below += pk;
        logp += std::log((static_cast<double>(k) + r) / (static_cast<double>(k) + 1.0)) + std::log(q);
    }
    return std::min(1.0, 2.0 * std::min(lower, 1.0 - below));
}

// Two-sided exact binomial tail of a split a : b under equal rates.
double splitTwoSided(double a, double b) {
    const long n = std::lround(a + b), k = std::lround(std::min(a, b));
    if (n <= 0) return 1.0;
    double tail = 0;
    for (long i = 0; i <= k; ++i)
        tail += std::exp(std::lgamma(static_cast<double>(n) + 1.0) - std::lgamma(static_cast<double>(i) + 1.0) -
                         std::lgamma(static_cast<double>(n - i) + 1.0) - static_cast<double>(n) * std::log(2.0));
    return std::min(1.0, 2.0 * tail);
}

}  // namespace

std::vector<Locus> findLoci(const UnitigGraph& g) {
    std::vector<Locus> loci;
    const size_t k = static_cast<size_t>(std::max(1, g.k()));
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        if (g.nodes[u].deleted || g.nodes[u].seq.size() < k) continue;
        const uint64_t R = oid(u, 0);
        const std::vector<uint64_t> succ = successors(g, R), pred = predecessors(g, R);
        if (succ.size() != 2 || pred.size() != 2) continue;
        const bool b0 = isBody(g, R, succ[0]), b1 = isBody(g, R, succ[1]);
        if (b0 == b1) continue;   // no body, or two (a closed component: which one is the body is not defined)
        const uint64_t B = b0 ? succ[0] : succ[1];
        const uint64_t E = b0 ? succ[1] : succ[0];
        if (pred[0] != B && pred[1] != B) continue;
        const uint64_t A = pred[0] == B ? pred[1] : pred[0];
        if (unitigOf(A) == unitigOf(B) || unitigOf(E) == unitigOf(B) || unitigOf(A) == u || unitigOf(E) == u) continue;
        // Entry and exit are two different unitigs: one unitig on both sides is a ring or a
        // hairpin through R, not an array between two flanks.
        if (unitigOf(A) == unitigOf(E)) continue;
        if (g.nodes[unitigOf(B)].seq.size() < k) continue;
        loci.push_back({R, B, A, E});
    }
    return loci;
}

double contraryTail(double contrary, double fragments, double noise, double stray, double carried) {
    const long c = std::max(0L, std::lround(contrary));
    if (c <= 0) return 1.0;
    if (!(fragments > 0) || !(noise > 0)) return 0.0;
    // Plug-in: Poisson with mean noise * fragments.
    const double m = noise * fragments;
    double below = 0, term = std::exp(-m);
    for (long k = 0; k < c; ++k) { below += term; term *= m / static_cast<double>(k + 1); }
    const double plugIn = std::min(1.0, std::max(0.0, 1.0 - below));
    if (!(carried > 0)) return plugIn;
    // Marginal: negative binomial with shape a = stray + 1/2 and odds fragments / (carried + 1).
    const double a = std::max(0.0, stray) + 0.5, b = carried + 1.0;
    const double q = fragments / (b + fragments);
    double logp = a * std::log1p(-q);   // P(X = 0)
    below = 0;
    for (long k = 0; k < c; ++k) {
        below += std::exp(logp);
        logp += std::log((static_cast<double>(k) + a) / (static_cast<double>(k) + 1.0)) + std::log(q);
    }
    const double marginal = std::min(1.0, std::max(0.0, 1.0 - below));
    return std::min(plugIn, marginal);
}

namespace {
Verdict decideOnce(const Evidence& e, const Params& p);
double pairTail(const std::vector<double>& known, double gain);
double pairMargin(const PairSpan& s, const std::vector<double>& threads, int best, int over, int N);
std::vector<double> threadLikelihood(const Evidence& e, const Params& p);
}

Verdict decide(const Evidence& e, const Params& p) {
    if (p.count == 2) {
        // Audit: the decision without the pairs stands; what mode 1 would have decided is carried along.
        Params off = p, act = p;
        off.count = 0;
        act.count = 1;
        Verdict v = decide(e, off);
        const Verdict w = decide(e, act);
        v.pairMargin = w.pairMargin;
        v.pairFitP = w.pairFitP;
        v.pairMisfitP = w.pairMisfitP;
        v.pairBest = w.pairBest;
        v.byPairs = w.byPairs;
        v.countedCopies = w.copies;
        v.countedReason = w.reason;
        return v;
    }
    if (p.count == 1) {
        // The reads decide as without the lengths. The lengths may certify a count of their own, or refuse this one.
        Params off = p;
        off.count = 0;
        Verdict v = decide(e, off);
        if (!e.pairs.have) return v;
        const Verdict w = decideOnce(e, p);
        const int N = std::max(2, p.maxCopies);
        const double bar = std::log((1.0 - p.alpha) / p.alpha);
        const char* refused = nullptr;
        if (v.copies >= 0) {
            const double odd = pairTail(e.pairs.freeGainWithoutLoudest, pairFreeGainWithoutLoudest(e.pairs, e.pairs.repeat + v.copies * e.pairs.period));
            if (odd < kFitP) refused = "pair_lengths_misfit";
            else if (w.best != v.copies && (w.copies >= 0 || pairMargin(e.pairs, threadLikelihood(e, p), w.best, v.copies, N) >= bar))
                refused = "pair_lengths_other_count";
            v.pairMisfitP = odd;
        }
        if (!refused && w.copies >= 0) {
            Verdict out = w;
            out.contraryCopies = v.contraryCopies;
            out.contraryReason = v.contraryReason;
            return out;
        }
        v.pairMargin = w.pairMargin;
        v.pairFitP = w.pairFitP;
        if (v.copies < 0) v.pairMisfitP = w.pairMisfitP;
        v.pairBest = w.pairBest;
        v.byPairs = w.byPairs;
        if (refused) { v.copies = -1; v.reason = refused; }
        return v;
    }
    if (p.contrary != 2) return decideOnce(e, p);
    // Audit: the release decision stands; what mode 1 would have decided is carried along.
    Params release = p, act = p;
    release.contrary = 0;
    act.contrary = 1;
    Verdict v = decideOnce(e, release);
    const Verdict w = decideOnce(e, act);
    v.contrary = w.contrary;
    v.contraryP = w.contraryP;
    v.contraryCalibrated = w.contraryCalibrated;
    if (v.reason == std::string("contrary_reads")) { v.contraryCopies = w.copies; v.contraryReason = w.reason; }
    return v;
}

namespace {
// How often a hidden known join shows a gain of at least this much; `known` is not empty.
double pairTail(const std::vector<double>& known, double gain) {
    const auto beyond = std::count_if(known.begin(), known.end(), [&](double x) { return x >= gain; });
    return (1.0 + static_cast<double>(beyond)) / (1.0 + static_cast<double>(known.size()));
}

// The log odds of `best` over `over`, or with over = -1 the smallest over any other n: each without the pair that
// speaks loudest for `best`, and at the worst of no local shift of the lengths and PairSpan::shift either way. Over
// a larger n the lengths stand alone: a copy that the reads of R do not show is what they are asked about. Over a
// smaller n the reads count too, `threads` being their log likelihoods: they show the body or they do not.
// 0 with fewer than two pairs: one fragment never decides.
double pairMargin(const PairSpan& s, const std::vector<double>& threads, int best, int over, int N) {
    if (s.ae.size() < 2) return 0;
    const size_t b = static_cast<size_t>(best);
    double margin = std::numeric_limits<double>::infinity();
    for (const int shift : {0, s.shift, -s.shift}) {
        if (shift == 0 && std::isfinite(margin)) break;   // no shift to try
        const std::vector<double> least = pairOddsWithoutLoudest(s, best, N, shift);
        for (int n = 0; n <= N; ++n) {
            if (n == best || (over >= 0 && n != over)) continue;
            const size_t i = static_cast<size_t>(n);
            margin = std::min(margin, s.weight * least[i] + (n < best ? threads[b] - threads[i] : 0.0));
        }
    }
    return margin;
}

// Threads: Poisson counts with a shared gamma rate, the rate integrated out (terms equal for
// every n dropped).
std::vector<double> threadLikelihood(const Evidence& e, const Params& p) {
    const int N = std::max(2, p.maxCopies);
    const double eta = std::min(0.5, std::max(1e-6, e.noise > 0 ? e.noise : p.noise));
    const double r = std::min(kMaxRateShape, std::max(kMinRateShape, e.rateShape));
    const double scale = e.scale > 0 ? e.scale : 1.0;
    const double beta = r / (scale * e.lambda);
    const double C = e.ab + e.be + e.bb + e.ae;
    std::vector<double> lt(static_cast<size_t>(N) + 1, 0.0);
    for (int n = 0; n <= N; ++n) {
        const double eab = n >= 1 ? 1.0 : eta;
        const double ebe = n >= 1 ? 1.0 : eta;
        const double ebb = n >= 2 ? static_cast<double>(n - 1) : eta;
        const double eae = n == 0 ? 1.0 : eta;
        lt[static_cast<size_t>(n)] = e.ab * std::log(eab) + e.be * std::log(ebe) + e.bb * std::log(ebb) +
                                     e.ae * std::log(eae) - (r + C) * std::log(beta + eab + ebe + ebb + eae);
    }
    return lt;
}

Verdict decideOnce(const Evidence& e, const Params& p) {
    Verdict v;
    const int N = std::max(2, p.maxCopies);
    v.posterior.assign(static_cast<size_t>(N) + 1, 0.0);
    if (e.threadWindows < p.minWindows || !(e.lambda > 0)) { v.reason = "no_calibration"; return v; }
    const double eta = std::min(0.5, std::max(1e-6, e.noise > 0 ? e.noise : p.noise));
    const double r = std::min(kMaxRateShape, std::max(kMinRateShape, e.rateShape));
    const double scale = e.scale > 0 ? e.scale : 1.0;
    const double C = e.ab + e.be + e.bb + e.ae;
    std::vector<double> lt = threadLikelihood(e, p);
    // Depth: the ratio B / R against what n copies show, in units of the library's spread.
    // `obs` is the log ratio relative to one copy.
    std::vector<double> ll = lt;
    const bool ratio = e.haveRatio && e.ratio > 0 && e.ratioSd > 0 && static_cast<int>(e.ratioDev.size()) >= p.minWindows;
    const double obs = ratio ? std::log(e.ratio) - e.ratioCenter : 0.0;
    auto expected = [](int n) { return std::log(2.0 * static_cast<double>(n) / (static_cast<double>(n) + 1.0)); };   // n >= 1
    if (ratio) {
        std::vector<double> ld(static_cast<size_t>(N) + 1, 0.0);
        ld[0] = obs > 0 ? -0.5 * (obs / e.ratioSd) * (obs / e.ratioSd) : 0.0;
        double top = ld[0];
        for (int n = 1; n <= N; ++n) {
            const double z = (obs - expected(n)) / e.ratioSd;
            ld[static_cast<size_t>(n)] = -0.5 * z * z;
            top = std::max(top, ld[static_cast<size_t>(n)]);
        }
        const double floor = top - std::log(kDepthOddsCap);
        for (int n = 0; n <= N; ++n) ll[static_cast<size_t>(n)] += std::max(ld[static_cast<size_t>(n)], floor);
    }
    // TC: the lengths of the pairs that hold the array, as far as they can be trusted here (PairSpan::weight).
    const bool pairs = p.count != 0 && e.pairs.have;
    const std::vector<double> readsOnly = lt;
    if (pairs) {
        const std::vector<double> lp = pairLogLikelihood(e.pairs, N);
        for (int n = 0; n <= N; ++n) {
            ll[static_cast<size_t>(n)] += e.pairs.weight * lp[static_cast<size_t>(n)];
            lt[static_cast<size_t>(n)] += e.pairs.weight * lp[static_cast<size_t>(n)];
        }
    }
    auto normalise = [](const std::vector<double>& l) {
        std::vector<double> out(l.size(), 0.0);
        double top = l[0], sum = 0;
        for (double x : l) top = std::max(top, x);
        for (size_t n = 0; n < l.size(); ++n) { out[n] = std::exp(l[n] - top); sum += out[n]; }
        for (double& x : out) x /= sum;
        return out;
    };
    v.posterior = normalise(ll);
    for (int n = 0; n <= N; ++n) {
        const double x = v.posterior[static_cast<size_t>(n)];
        if (v.best < 0 || x > v.pBest) { v.runnerUp = v.best; v.pRunnerUp = v.pBest; v.best = n; v.pBest = x; }
        else if (v.runnerUp < 0 || x > v.pRunnerUp) { v.runnerUp = n; v.pRunnerUp = x; }
    }
    v.pThreads = normalise(lt)[static_cast<size_t>(v.best)];

    if (pairs) {
        v.pairBest = v.best;
        v.pairMargin = pairMargin(e.pairs, readsOnly, v.best, -1, N);
        const int core = e.pairs.repeat + v.best * e.pairs.period;
        v.pairFitP = pairTail(e.pairs.freeGain, pairFreeGain(e.pairs, core));
        v.pairMisfitP = pairTail(e.pairs.freeGainWithoutLoudest, pairFreeGainWithoutLoudest(e.pairs, core));
        v.byPairs = v.best >= 1 && v.pairMargin >= std::log((1.0 - p.alpha) / p.alpha) && v.pairFitP >= kFitP;
    }

    // How well the locus fits what `best` says.
    if (ratio) {
        size_t beyond = 0;
        if (v.best >= 1) {
            const double dev = std::fabs(obs - expected(v.best));
            for (double x : e.ratioDev) if (std::fabs(x) >= dev) ++beyond;
        } else {
            for (double x : e.ratioDev) if (x <= obs) ++beyond;
        }
        v.ratioP = (1.0 + static_cast<double>(beyond)) / (1.0 + static_cast<double>(e.ratioDev.size()));
    }
    const double attach = v.best == 0 ? e.ae : e.ab + e.be + (v.best >= 2 ? e.bb : 0.0);
    v.totalP = countTwoSided(attach, r, static_cast<double>(v.best == 0 ? 1 : v.best + 1) * scale * e.lambda);
    if (v.best >= 1) v.balanceP = splitTwoSided(e.ab, e.be);
    {
        // Fisher: -2 sum log p is chi-square with 2m degrees of freedom; its upper tail for an
        // even number of degrees is exp(-x) sum_{j<m} x^j / j! at x = -sum log p.
        double x = 0;
        int m = 0;
        for (const double q : {v.best >= 1 ? v.ratioP : 1.0, v.totalP, v.balanceP, e.haveNear ? e.nearP : 1.0}) {
            x -= std::log(std::max(q, 1e-300));
            ++m;
        }
        double term = 1.0, sum = 1.0;
        for (int j = 1; j < m; ++j) { term *= x / static_cast<double>(j); sum += term; }
        v.fitP = std::min(1.0, std::exp(-x) * sum);
    }
    {
        // Read errors give m0 = nearRate * exact near matches; one variant copy of R gives as many
        // again as one of the best + 1 exact copies shows. Above the count where the two Poisson
        // likelihoods cross, the variant copy is the better explanation.
        const double m0 = std::max(e.nearRate, 0.0) * e.exactReads;
        const double m1 = m0 + e.exactReads / static_cast<double>(v.best + 1);
        v.nearLimit = m0 > 0 && m1 > m0 ? (m1 - m0) / std::log(m1 / m0) : 0.0;
    }

    // The first condition that fails is the reason. What the reads say comes first, then what
    // could not be calibrated, then the fit.
    if (!e.flanksSingleCopy) { v.reason = "flank_not_single_copy"; return v; }
    if (!(v.pBest >= 1.0 - p.alpha)) { v.reason = "posterior_not_decisive"; return v; }
    if (v.best >= N) { v.reason = "copy_number_at_bound"; return v; }
    if (v.best > p.maxCertified) { v.reason = "copies_above_limit"; return v; }
    if (pairs && v.pairMisfitP < kFitP) { v.reason = "pair_lengths_misfit"; return v; }
    if (!(v.pThreads >= kThreadFloor)) { v.reason = "depth_carried"; return v; }
    const double contrary = v.best == 0 ? e.ab + e.be + e.bb : v.best == 1 ? e.bb + e.ae : e.ae;
    bool contraryRefused = contrary > std::min(static_cast<double>(kMaxContrary), std::floor(eta * C));
    if (p.contrary != 0) {
        // CT (TESSERACT_TANDEM_CONTRARY). The release allowance floor(eta * C) is 0 below 1 / eta
        // classified fragments (250 to 1000 at the exposures libraries show), so one stray fragment
        // always vetoed. Mode 1 asks instead how often noise alone shows this many, with the
        // uncertainty of eta. Only an exposure calibrated on this library, with its counts and on
        // enough control windows, is used; otherwise the release allowance stands.
        v.contrary = contrary;
        v.contraryCalibrated = e.noise > 0 && e.noiseCarried > 0 && e.haveNear && e.nearWindows >= p.minWindows;
        v.contraryP = contraryTail(contrary, C, eta, e.noiseStray, e.noiseCarried);
        if (p.contrary == 1 && v.contraryCalibrated)
            contraryRefused = contrary > static_cast<double>(kMaxContrary) || !(v.contraryP >= p.alpha);
    }
    if (contraryRefused) { v.reason = "contrary_reads"; return v; }
    if (pairs) {
        // TC: here the lengths certify or nobody does; what the reads decide alone, decide() has asked them.
        if (!v.byPairs) { v.reason = "pair_lengths_not_decisive"; return v; }
        // A fragment can be read across R and hold the array as well, so the two counts are not added.
        const double held = std::max(e.ab + e.be, static_cast<double>(e.pairs.ae.size()));
        if (e.ab < kMinAttachSide || e.be < kMinAttachSide || held < kMinAttach || (v.best >= 2 && e.bb < 1)) { v.reason = "thin_evidence"; return v; }
        // The depth ratio and the variant census ask whether R or B hides a further copy; the lengths have excluded
        // that, and R and B may well occur elsewhere in the genome. They do not exclude that a written copy of R is
        // in truth the variant. Then the exact reads of that copy are missing: on one side, or on both.
        if (v.totalP < kFitP) { v.reason = "thread_total_misfit"; return v; }
        if (v.balanceP < kFitP) { v.reason = "thread_balance_misfit"; return v; }
        v.copies = v.best;
        v.reason = "certified_by_pairs";
        return v;
    }
    const bool attached = v.best == 0 ? e.ae >= kMinAttach
                                      : e.ab >= kMinAttachSide && e.be >= kMinAttachSide && e.ab + e.be >= kMinAttach &&
                                        (v.best < 2 || e.bb >= 1);
    if (!attached) { v.reason = "thin_evidence"; return v; }
    if (!ratio) { v.reason = "no_depth_calibration"; return v; }
    if (!e.haveNear || e.nearWindows < p.minWindows) { v.reason = "no_variant_calibration"; return v; }
    if (v.best >= 1 ? v.ratioP < kFitP : !(v.ratioP < kFitP)) { v.reason = "depth_ratio_misfit"; return v; }
    if (v.totalP < kFitP) { v.reason = "thread_total_misfit"; return v; }
    if (v.balanceP < kFitP) { v.reason = "thread_balance_misfit"; return v; }
    if (e.nearReads >= kMinNear && (e.nearP < kFitP || e.nearReads > v.nearLimit)) { v.reason = "variant_units"; return v; }
    if (v.fitP < kFitP) { v.reason = "model_misfit"; return v; }
    v.copies = v.best;
    v.reason = "certified";
    return v;
}
}  // namespace

void Table::index() {
    byRepeat_.clear();
    for (size_t i = 0; i < loci.size(); ++i) byRepeat_[unitigOf(loci[i].locus.R)] = i;
}

const LocusResult* Table::at(uint32_t r) const {
    const auto it = byRepeat_.find(r);
    return it == byRepeat_.end() ? nullptr : &loci[it->second];
}

int Table::copies(uint64_t entry, uint64_t R, uint64_t body, uint64_t exit) const {
    const LocusResult* lr = at(unitigOf(R));
    if (!lr || lr->verdict.copies < 0) return -1;
    const Locus& l = lr->locus;
    if (R == l.R) return (body == l.B && entry == l.A && exit == l.E) ? lr->verdict.copies : -1;
    return (flip(body) == l.B && flip(entry) == l.E && flip(exit) == l.A) ? lr->verdict.copies : -1;
}

bool Table::refutedSuccessor(uint64_t tail, uint64_t R, uint64_t& refuted) const {
    const LocusResult* lr = at(unitigOf(R));
    if (!lr || lr->verdict.copies != 1) return false;
    const Locus& l = lr->locus;
    if (R == l.R) {
        if (tail == l.A) { refuted = l.E; return true; }
        if (tail == l.B) { refuted = l.B; return true; }
        return false;
    }
    if (tail == flip(l.E)) { refuted = flip(l.A); return true; }
    if (tail == flip(l.B)) { refuted = flip(l.B); return true; }
    return false;
}

Table build(const UnitigGraph& g, const SequenceStore& reads, const std::vector<uint8_t>& singleCopy, double theta,
            int threads, const Params& params) {
    Table table;
    const std::vector<Locus> loci = findLoci(g);
    if (loci.empty() || g.k() < 2) return table;
    const size_t k = static_cast<size_t>(g.k()), ov = k - 1;
    const int seedLen = static_cast<int>(std::min<size_t>(31, k));
    auto norm = [&](uint32_t u) {
        const double x = theta > 0 ? g.nodes[u].coverage / theta : 1.0;
        return x > 0 ? x : 1.0;
    };
    auto lenOf = [&](uint64_t x) { return g.nodes[unitigOf(x)].seq.size(); };

    std::vector<Pattern> pats;
    std::vector<Flanks> flanks;
    for (const Locus& l : loci) {
        const uint32_t r = unitigOf(l.R);
        pats.push_back({r, 0, static_cast<uint32_t>(g.nodes[r].seq.size()), kClassified});
        Flanks f;
        f.leftA = leftFlank(g, l.A, ov, kFlank);
        f.leftB = leftFlank(g, l.B, ov, kFlank);
        f.rightB = rightFlank(g, l.B, ov, kFlank);
        f.rightE = rightFlank(g, l.E, ov, kFlank);
        flanks.push_back(std::move(f));
    }
    // Thread controls: one set of windows per thread-string length W = |R| + 2 kFlank. The window
    // itself is counted exactly (lambda); its core, the |R| bases without the flank bases, goes
    // through the variant census and the noise count like the R of a locus.
    struct Control { size_t first = 0, nearFirst = 0; std::vector<Slot> slots; };
    std::map<size_t, Control> threadControl;
    std::vector<NearPattern> nearPats;
    std::vector<size_t> nearOfLocus(loci.size(), SIZE_MAX);
    int nearSeedLen = 31;
    auto censused = [&](size_t lenR) { return lenR / 4 >= static_cast<size_t>(kMinNearSeed); };
    for (size_t i = 0; i < loci.size(); ++i) {
        const size_t lenR = lenOf(loci[i].R);
        if (!censused(lenR)) continue;
        nearSeedLen = std::min(nearSeedLen, static_cast<int>(lenR / 4));
        nearOfLocus[i] = nearPats.size();
        nearPats.push_back({unitigOf(loci[i].R), 0, static_cast<uint32_t>(lenR), false});
    }
    for (const Locus& l : loci) {
        const size_t lenR = lenOf(l.R), W = lenR + 2 * static_cast<size_t>(kFlank);
        if (threadControl.count(W)) continue;
        Control c;
        c.first = pats.size();
        c.slots = spread(g, singleCopy, W, kThreadWindows);
        for (const Slot& s : c.slots) pats.push_back({s.node, s.off, static_cast<uint32_t>(W), kPerFragment});
        c.nearFirst = nearPats.size();
        if (censused(lenR))
            for (const Slot& s : c.slots)
                nearPats.push_back({s.node, s.off + static_cast<uint32_t>(kFlank), static_cast<uint32_t>(lenR), true});
        threadControl.emplace(W, std::move(c));
    }
    // The k-mers of every R and of every body.
    std::vector<size_t> repeatFirst(loci.size(), 0), repeatKmers(loci.size(), 0);
    std::vector<size_t> bodyFirst(loci.size(), 0), bodyKmers(loci.size(), 0);
    for (size_t i = 0; i < loci.size(); ++i) {
        const uint32_t r = unitigOf(loci[i].R), b = unitigOf(loci[i].B);
        repeatFirst[i] = pats.size();
        repeatKmers[i] = g.nodes[r].seq.size() - k + 1;
        for (size_t j = 0; j < repeatKmers[i]; ++j)
            pats.push_back({r, static_cast<uint32_t>(j), static_cast<uint32_t>(k), kPerOccurrence});
        bodyFirst[i] = pats.size();
        bodyKmers[i] = g.nodes[b].seq.size() - k + 1;
        for (size_t j = 0; j < bodyKmers[i]; ++j)
            pats.push_back({b, static_cast<uint32_t>(j), static_cast<uint32_t>(k), kPerOccurrence});
    }
    // Ratio controls: regions of regionKmers consecutive k-mers of single-copy sequence. The size
    // is fixed (halved only while the graph has too few unitigs that long), so the windows do not
    // move with the loci of the run.
    size_t regionKmers = kRatioRegionKmers;
    std::vector<Slot> regions = spread(g, singleCopy, regionKmers + ov, kRatioRegions);
    while (regions.size() < static_cast<size_t>(params.minWindows) && regionKmers > 64) {
        regionKmers /= 2;
        regions = spread(g, singleCopy, regionKmers + ov, kRatioRegions);
    }
    const size_t regionFirst = pats.size();
    for (const Slot& s : regions)
        for (size_t j = 0; j < regionKmers; ++j)
            pats.push_back({s.node, s.off + static_cast<uint32_t>(j), static_cast<uint32_t>(k), kPerOccurrence});

    std::vector<uint64_t> counts;
    std::vector<ClassCounts> classes;
    std::vector<NearCounts> nearCounts;
    scanReads(g, reads, pats, flanks, seedLen, nearPats, nearSeedLen, threads, counts, classes, nearCounts);

    std::vector<PairSpan> spans;   // TC
    SpanLibrary spanLibrary;
    if (params.count != 0) spanLibrary = collectSpans(g, reads, loci, singleCopy, theta, threads, spans);

    auto sumOf = [&](size_t first, size_t n) {
        uint64_t s = 0;
        for (size_t j = 0; j < n; ++j) s += counts[first + j];
        return static_cast<double>(s);
    };

    for (size_t i = 0; i < loci.size(); ++i) {
        const Locus& l = loci[i];
        LocusResult res;
        res.locus = l;
        Evidence& e = res.evidence;
        const ClassCounts& c = classes[i];
        e.ab = static_cast<double>(c[0 * 3 + 0]);
        e.ae = static_cast<double>(c[0 * 3 + 1]);
        e.bb = static_cast<double>(c[1 * 3 + 0]);
        e.be = static_cast<double>(c[1 * 3 + 1]);
        e.other = static_cast<double>(c[2] + c[5] + c[6] + c[7] + c[8]);

        // Threads: the single-copy expectation and its dispersion.
        const size_t lenR = lenOf(l.R), W = lenR + 2 * static_cast<size_t>(kFlank);
        const Control& tc = threadControl[W];
        std::vector<double> vals;
        for (size_t j = 0; j < tc.slots.size(); ++j)
            vals.push_back(static_cast<double>(counts[tc.first + j]) / norm(tc.slots[j].node));
        double mean = 0, var = 0;
        meanVar(vals, mean, var);
        e.threadWindows = static_cast<int>(vals.size());
        e.lambda = std::max(mean, 0.5 / (static_cast<double>(vals.size()) + 1.0));
        e.rateShape = (var > mean && mean > 0) ? mean * mean / (var - mean) : kMaxRateShape;
        e.rateShape = std::min(kMaxRateShape, std::max(kMinRateShape, e.rateShape));

        // Noise and variant units, on the cores of the same control windows.
        if (nearOfLocus[i] != SIZE_MAX) {
            const NearCounts& own = nearCounts[nearOfLocus[i]];
            e.exactReads = static_cast<double>(own.exact);
            e.nearReads = static_cast<double>(own.near);
            const double share = own.exact + own.near > 0
                ? static_cast<double>(own.near) / static_cast<double>(own.exact + own.near) : 0.0;
            uint64_t carried = 0, stray = 0, exactAll = 0, nearAll = 0;
            size_t windows = 0, atLeast = 0;
            for (size_t j = 0; j < tc.slots.size(); ++j) {
                const NearCounts& w = nearCounts[tc.nearFirst + j];
                carried += w.carried;
                stray += w.stray;
                exactAll += w.exact;
                nearAll += w.near;
                if (w.exact + w.near == 0) continue;
                ++windows;
                if (static_cast<double>(w.near) / static_cast<double>(w.exact + w.near) >= share) ++atLeast;
            }
            e.nearWindows = static_cast<int>(windows);
            e.haveNear = windows >= static_cast<size_t>(params.minWindows);
            e.nearP = (1.0 + static_cast<double>(atLeast)) / (1.0 + static_cast<double>(windows));
            if (carried > 0) e.noise = (static_cast<double>(stray) + 0.5) / (static_cast<double>(carried) + 1.0);
            e.noiseCarried = static_cast<double>(carried);   // CT: the counts behind the estimate
            e.noiseStray = static_cast<double>(stray);
            if (exactAll > 0) e.nearRate = (static_cast<double>(nearAll) + 0.5) / (static_cast<double>(exactAll) + 1.0);
        }

        // The flanks.
        double scaleSum = 0;
        int scaleN = 0;
        for (const uint64_t x : {l.A, l.E}) {
            const uint32_t u = unitigOf(x);
            if (u < singleCopy.size() && singleCopy[u] && theta > 0) { scaleSum += g.nodes[u].coverage / theta; ++scaleN; }
        }
        e.flanksSingleCopy = scaleN == 2;
        e.scale = scaleN ? scaleSum / scaleN : 1.0;

        // The depth ratio B / R, and the same statistic on one-copy layouts R, B, R of
        // single-copy sequence (a body longer than a region leaves room for is calibrated on
        // the part that fits: a shorter window is never the tighter one). Half an occurrence is
        // added to every window sum, at the locus and in the controls alike, so that an unread
        // window is a small number instead of an undefined one.
        const size_t kR = repeatKmers[i], kB = bodyKmers[i];
        e.repeatDepth = sumOf(repeatFirst[i], kR) / static_cast<double>(kR);
        e.bodyDepth = sumOf(bodyFirst[i], kB) / static_cast<double>(kB);
        if (regionKmers > 2 * kR && e.repeatDepth > 0) {
            const size_t cal = std::min(kB, regionKmers - 2 * kR);
            e.ratio = ((sumOf(bodyFirst[i], kB) + 0.5) / static_cast<double>(kB)) /
                      ((sumOf(repeatFirst[i], kR) + 1.0) / static_cast<double>(kR));
            std::vector<double> logs;
            for (size_t q = 0; q < regions.size(); ++q) {
                const size_t at = regionFirst + q * regionKmers;
                const double r1 = (sumOf(at, kR) + 0.5) / static_cast<double>(kR);
                const double b = (sumOf(at + kR, cal) + 0.5) / static_cast<double>(cal);
                const double r2 = (sumOf(at + kR + cal, kR) + 0.5) / static_cast<double>(kR);
                logs.push_back(std::log(b / (r1 + r2)));
            }
            if (logs.size() >= static_cast<size_t>(params.minWindows)) {
                ::steady::sort(logs.begin(), logs.end());
                const size_t h = logs.size() / 2;
                e.ratioCenter = logs.size() % 2 ? logs[h] : 0.5 * (logs[h - 1] + logs[h]);
                double ss = 0;
                for (double& x : logs) { x -= e.ratioCenter; ss += x * x; }
                e.ratioSd = std::sqrt(ss / static_cast<double>(logs.size()));
                e.ratioDev = std::move(logs);
                e.haveRatio = e.ratioSd > 0;
            }
        }

        if (params.count != 0) {
            calibrateSpan(spanLibrary, e.scale, params.alpha, std::max(params.minWindows, kMinSpanJoins), spans[i]);
            e.pairs = std::move(spans[i]);
        }
        res.verdict = decide(e, params);
        table.loci.push_back(std::move(res));
    }
    table.index();
    return table;
}

std::vector<std::pair<uint32_t, uint32_t>> controlSlots(const UnitigGraph& graph, const std::vector<uint8_t>& ok,
                                                        size_t len, size_t want) {
    std::vector<std::pair<uint32_t, uint32_t>> out;
    for (const Slot& s : spread(graph, ok, len, want)) out.emplace_back(s.node, s.off);
    return out;
}

}  // namespace tandem
}  // namespace ts
