// Phase 2, emit-B: canonical 31-mer helpers and the two count tables the end-of-run read pass fills.
//
// Encoding (identical to the kqa prototype, kqa.cpp, and to forEachMarkerKmer in
// organism.h): A=0 C=1 G=2 T=3, the newest base in the low bits, canonical = min(forward, reverse
// complement); any other character (N, IUPAC) breaks the run. Lower-case bases count as their upper-case
// base, so a contigs.fasta record with lower-case tips gives the same k-mers as the upper-case record.
#pragma once

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace ts {
namespace p2 {

constexpr int kK = 31;
constexpr uint64_t kKMask = (1ULL << (2 * kK)) - 1;

// splitmix64 finalizer: the same function as kqa's mix() and organism.h's markerHash().
inline uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// A number below n for a hash, in the order of the hashes: for tables whose length is no power of two.
inline size_t partOf(uint64_t h, size_t n) { return static_cast<size_t>((static_cast<unsigned __int128>(h) * n) >> 64); }

// kqa's 1-in-S hash sampling of canonical k-mers (kqa.cpp `sampled`).
inline bool sqaSampled(uint64_t canon, uint64_t s) { return (mix64(canon ^ 0x5bd1e995ULL) % s) == 0; }

inline int baseCode2(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

// f(pos, canon) for every valid canonical 31-mer of s[0, len); pos is the k-mer's start.
template <class F>
inline void forEachCanon31(const char* s, size_t len, F&& f) {
    uint64_t fw = 0, rv = 0;
    int valid = 0;
    constexpr int shift = 2 * (kK - 1);
    for (size_t i = 0; i < len; ++i) {
        const int c = baseCode2(s[i]);
        if (c < 0) { valid = 0; fw = rv = 0; continue; }
        fw = ((fw << 2) | static_cast<uint64_t>(c)) & kKMask;
        rv = (rv >> 2) | (static_cast<uint64_t>(3 - c) << shift);
        if (++valid >= kK) f(i + 1 - kK, fw < rv ? fw : rv);
    }
}

// Canonical 31-mer of s[pos, pos+31), or UINT64_MAX when it holds a non-ACGT character.
uint64_t canon31At(const std::string& s, size_t pos);
std::string reverseComplement(const std::string& s);

// Exact counts over a key set fixed before counting: keys are added single-threaded, then frozen;
// hit() is then thread-safe (relaxed atomic increments) and count() reads the total.
class FixedCountTable {
public:
    // Before the first addKey(), when it is known that no more than `most` keys come (the same one twice counts twice): they go into the table at once,
    // from any number of threads, and it has one and a half places for each, 18 bytes. Without it they are gathered first, 8 bytes, and the table is a power of two, 24 to 48 bytes a key.
    // What the table answers is the same.
    void expect(size_t most);
    void addKey(uint64_t canon);
    // `filter`: also build the 2 MiB negative-test bitset (worth it for a table probed with every read
    // k-mer; small per-end tables skip it).
    void freeze(bool filter = true, int threads = 1);
    void resetCounts();
    size_t size() const { return n_; }
    bool contains(uint64_t canon) const;
    void hit(uint64_t canon) { hitHashed(canon, mix64(canon)); }   // thread-safe after freeze()
    // The same with h = mix64(canon) already computed by the caller (the read pass shares it).
    void hitHashed(uint64_t canon, uint64_t h);
    void hitSerial(uint64_t canon);           // after freeze(); single-threaded use
    uint32_t count(uint64_t canon) const;     // 0 for an unknown key
    size_t memoryBytes() const { return pending_.capacity() * 8 + keys_.capacity() * 12 + filter_.capacity() * 8; }

private:
    size_t slotOf(uint64_t canon) const { return slotOfH(canon, mix64(canon)); }
    size_t firstOf(uint64_t h) const { return mask_ ? static_cast<size_t>(h) & mask_ : partOf(h, keys_.size()); }
    void clearCounts();
    size_t slotOfH(uint64_t canon, uint64_t h) const;
    std::vector<uint64_t> pending_;
    std::vector<uint64_t> keys_;              // key + 1; 0 = empty
    std::unique_ptr<std::atomic<uint32_t>[]> counts_;
    std::vector<uint64_t> filter_;            // one bit per top-24-bit hash value: a cheap negative test
    size_t mask_ = 0, n_ = 0;                 // mask_ 0: after expect(), as many places as were asked for
    bool frozen_ = false;
};

// The kqa table, sharded so several threads can insert: per canonical k-mer, the read count `rc`
// (saturating at 2^32-1) and the assembly multiplicity `ac` (saturating at 65535). Totals are sums,
// so the result does not depend on the thread count or the insertion order.
class ShardedCountTable {
public:
    static constexpr int kShardBits = 6;
    static constexpr size_t kShards = size_t(1) << kShardBits;
    struct Slot { uint64_t key; uint32_t rc; uint16_t ac; uint16_t pad; };

    ShardedCountTable();
    // For --meta, before the first word comes: 12 bytes a place and one shard after the other growing by an eighth, 17 to 20 bytes a word, and not 23 to 46
    // and twice as much for a moment. Everything that is asked of the table is answered the same.
    // most > 0: no more than so many words. The caller gives only those that sqaSampled() takes with `first`. Where more than `most` come, half of them go, and
    // one in 16 of all words is counted, then one in 32, up to one in kMostSample. What stays has been counted from the beginning; how many stay depends on
    // the words alone, not on the threads. When that does not help either, everything is given up. The same happens when the memory is at its end: nothing is thrown.
    void keepSmall(size_t most = 0, uint64_t first = 8);
    static constexpr double kMostBytes = 20;          // of a word
    static constexpr uint64_t kMostSample = 64;
    uint64_t sample() const { return sample_; }       // what is there: one in so many words
    bool gaveUp() const { return gone_; }
    // Thread-safe batch insert of read k-mers (each +1 to rc). `shard` = shardOf(k) of every key.
    void addReadBatch(size_t shard, const uint64_t* keys, size_t n);
    // The same for k-mers of the assembly (each +1 to ac).
    void addAssemblyBatch(size_t shard, const uint64_t* keys, size_t n);
    void addAssembly(uint64_t canon) { addAssemblyBatch(shardOf(canon), &canon, 1); }
    static size_t shardOf(uint64_t canon) { return static_cast<size_t>(mix64(canon) >> (64 - kShardBits)); }
    size_t distinct() const;
    size_t memoryBytes() const;
    // f(canon, rc, ac) over every k-mer stored in one shard, after the pass (order is unspecified: every
    // consumer either sums or sorts what it collects).
    template <class F>
    void forEach(size_t shard, F&& f) const {
        const Shard& s = shards_[shard];
        for (size_t i = 0; i < s.keys.size(); ++i)
            if (s.keys[i]) f(s.keys[i] - 1, readsAt(s, i), copiesAt(s, i));
        for (const Slot& x : shards_[shard].slots)
            if (x.key) f(x.key - 1, x.rc, x.ac);
    }
    template <class F>
    void forEach(F&& f) const { for (size_t s = 0; s < kShards; ++s) forEach(s, f); }
    // rc of one k-mer (0 when absent).
    uint32_t readCount(uint64_t canon) const;

private:
    struct Shard {
        std::mutex m;
        std::vector<Slot> slots;
        size_t n = 0, mask = 0;
        // after keepSmall(), in place of the slots: key + 1, by the order of the hashes; the counts, and what goes beyond them
        std::vector<uint64_t> keys;
        std::vector<uint32_t> counts;
        std::unordered_map<uint64_t, std::pair<uint64_t, uint64_t>> more;
    };
    static constexpr int kReadBits = 22;              // of the counts of a place: the reads below, the copies in the assembly above
    static constexpr uint32_t kReads = (1u << kReadBits) - 1, kCopies = (1u << (32 - kReadBits)) - 1;
    static uint32_t readsAt(const Shard& s, size_t i);
    static uint16_t copiesAt(const Shard& s, size_t i);
    static size_t placeOf(const Shard& s, uint64_t canon);
    void addSmall(size_t shard, const uint64_t* keys, size_t n, bool ofRead);
    bool rebuild(Shard& s, size_t places);            // with the words that are sampled now; false: no memory, and nothing has changed
    void thin();
    void giveUp();
    static size_t slotHash(uint64_t canon) { return static_cast<size_t>(mix64(canon)); }
    Slot& insert(Shard& s, uint64_t canon);
    void grow(Shard& s);
    std::vector<Shard> shards_;
    bool small_ = false;
    uint64_t first_ = 8;
    std::atomic<size_t> most_{0}, words_{0};
    std::atomic<uint64_t> sample_{8};
    std::atomic<bool> gone_{false};
    std::mutex growing_, thinning_;                   // the first is taken with a shard in hand, the second before any
};

}  // namespace p2
}  // namespace ts
