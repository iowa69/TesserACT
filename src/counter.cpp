#include "counter.h"

#include "util.h"
#include "weak_kmer.h"

#include <algorithm>
#include <atomic>
#include <cstring>
#include <cstdio>
#include <mutex>
#include <new>
#include <thread>
#include <utility>

#include <sys/mman.h>

namespace ts {
namespace {

constexpr double kMaxLoad = 0.6;
constexpr size_t kMinCapacity = 1024;
constexpr size_t kHistMax = 100000;

void rehashTable(std::vector<Kmer>& keys, std::vector<uint32_t>& counts, size_t& mask,
                 size_t newCapacity) {
    std::vector<Kmer> nk(newCapacity);
    std::vector<uint32_t> nc(newCapacity, 0);
    const size_t nmask = newCapacity - 1;
    for (size_t i = 0; i < counts.size(); ++i) {
        if (counts[i] == 0) continue;
        size_t j = kmerHash(keys[i]) & nmask;
        while (nc[j] != 0) j = (j + 1) & nmask;
        nk[j] = keys[i];
        nc[j] = counts[i];
    }
    keys.swap(nk);
    counts.swap(nc);
    mask = nmask;
}

size_t capacityFor(size_t expectedEntries) {
    size_t cap = kMinCapacity;
    if (expectedEntries) {
        const double target = static_cast<double>(expectedEntries) / kMaxLoad;
        while (static_cast<double>(cap) < target && cap <= (~static_cast<size_t>(0) >> 1)) cap <<= 1;
    }
    return cap;
}

}  // namespace

void KmerTable::reserve(size_t expectedEntries) {
    const size_t cap = capacityFor(expectedEntries);
    if (cap <= capacity()) return;
    rehashTable(keys_, counts_, mask_, cap);
}

void KmerTable::growIfNeeded() {
    const size_t cap = capacity();
    if (cap == 0) return;
    if (size_ * 5 > cap * 3) rehashTable(keys_, counts_, mask_, cap * 2);
}

void KmerTable::put(Kmer key, uint32_t count) {
    if (count == 0) {
        erase(key);
        return;
    }
    if (capacity() == 0) rehashTable(keys_, counts_, mask_, kMinCapacity);
    size_t i = kmerHash(key) & mask_;
    while (counts_[i] != 0) {
        if (keys_[i] == key) {
            counts_[i] = count;
            return;
        }
        i = (i + 1) & mask_;
    }
    keys_[i] = key;
    counts_[i] = count;
    ++size_;
    growIfNeeded();
}

void KmerTable::erase(Kmer key) {
    if (capacity() == 0) return;
    size_t hole = kmerHash(key) & mask_;
    while (true) {
        if (counts_[hole] == 0) return;
        if (keys_[hole] == key) break;
        hole = (hole + 1) & mask_;
    }
    // Backward shift: pull every following entry of the same probe run back into
    // the hole if the hole sits inside its [ideal, current] window. The load
    // factor guarantees an empty slot terminates the walk.
    size_t j = hole;
    for (;;) {
        j = (j + 1) & mask_;
        if (counts_[j] == 0) break;
        const size_t ideal = kmerHash(keys_[j]) & mask_;
        if (((j - hole) & mask_) <= ((j - ideal) & mask_)) {
            keys_[hole] = keys_[j];
            counts_[hole] = counts_[j];
            hole = j;
        }
    }
    counts_[hole] = 0;
    keys_[hole] = 0;
    --size_;
}

void KmerTable::clear() {
    std::fill(counts_.begin(), counts_.end(), 0u);
    size_ = 0;
}

namespace {

// Counting layout. Neighbouring k-mers of a read mostly share their minimizer, the m-mer of least
// hash (either strand). Such a run is stored as one 8-byte reference into the packed reads, filed in
// a shard chosen by the minimizer, so all copies of a k-mer reach the same shard. Each shard is then
// counted on its own in a small per-thread table, with keys of only the 64-bit words that k needs
// (one for k <= 32, four above 96), and kept in arrays of exactly the size needed. Nothing is
// dropped, and no table for the whole library ever exists.
constexpr int kMinimizer = 11;
constexpr unsigned long long kShardInstances = 1 << 18;   // k-mers per shard aimed at
constexpr size_t kMinShards = 64;
constexpr size_t kMaxShards = 4096;
constexpr size_t kStageRuns = 16;                 // runs a thread stages per shard
constexpr size_t kChunkRuns = 256;                // 2 KiB, the unit in which a shard grows
constexpr size_t kSlabWords = kChunkRuns * 1024;  // 2 MiB, the unit taken from the system

// A run of k-mers: position of the first base in the packed sequence, and the number of k-mers.
constexpr int kRunCountBits = 16;
constexpr uint64_t kMaxRun = (uint64_t{1} << kRunCountBits) - 1;

// Zeroed pages straight from the system, returned to it when released. Heap memory freed by many
// threads can stay resident in the allocator, which would defeat the purpose here.
class Pages {
public:
    Pages() = default;
    explicit Pages(size_t bytes) : bytes_(bytes) {
        if (!bytes_) return;
        void* p = ::mmap(nullptr, bytes_, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (p == MAP_FAILED) { bytes_ = 0; throw std::bad_alloc(); }
        p_ = static_cast<uint64_t*>(p);
    }
    Pages(Pages&& o) noexcept : p_(o.p_), bytes_(o.bytes_) { o.p_ = nullptr; o.bytes_ = 0; }
    Pages& operator=(Pages&& o) noexcept {
        std::swap(p_, o.p_);
        std::swap(bytes_, o.bytes_);
        return *this;
    }
    ~Pages() { if (p_) ::munmap(p_, bytes_); }
    uint64_t* words() const { return p_; }

private:
    uint64_t* p_ = nullptr;
    size_t bytes_ = 0;
};

// Hands out chunks and frees them all at once.
class ChunkArena {
public:
    uint64_t* take() {
        std::lock_guard<std::mutex> lock(mu_);
        const size_t slab = next_ / kSlabWords;
        if (slab == slabs_.size()) slabs_.emplace_back(kSlabWords * sizeof(uint64_t));
        uint64_t* p = slabs_[slab].words() + next_ % kSlabWords;
        next_ += kChunkRuns;
        return p;
    }

private:
    std::mutex mu_;
    std::vector<Pages> slabs_;
    size_t next_ = 0;
};

// The runs filed in one shard, `used` of them in the last chunk.
struct RunList {
    std::vector<uint64_t*> chunks;
    size_t used = kChunkRuns;

    void append(const uint64_t* p, size_t n, ChunkArena& arena) {
        while (n) {
            if (used == kChunkRuns) { chunks.push_back(arena.take()); used = 0; }
            const size_t m = std::min(n, kChunkRuns - used);
            std::memcpy(chunks.back() + used, p, m * sizeof(uint64_t));
            used += m;
            p += m;
            n -= m;
        }
    }
};

inline int packedBase(const uint64_t* data, uint64_t pos) {
    return static_cast<int>((data[pos >> 5] >> ((pos & 31) * 2)) & 3);
}

// Cuts a sequence into runs of k-mers with one minimizer hash.
class RunCutter {
public:
    explicit RunCutter(int k) : k_(k), m_(std::min(k, kMinimizer)), window_(k - m_ + 1), ring_(static_cast<size_t>(window_)) {}

    // baseAt(p) is a base code, or negative where no k-mer may pass. Calls emit(minimizer hash,
    // position of the run, k-mers in it).
    template <typename BaseAt, typename Emit>
    void cut(size_t len, BaseAt&& baseAt, Emit&& emit) {
        const uint64_t mask = (uint64_t{1} << (2 * m_)) - 1;
        const int top = 2 * (m_ - 1);
        uint64_t fwd = 0, rc = 0, best = 0, runHash = 0, runLen = 0;
        size_t runAt = 0;
        int valid = 0, slot = 0, bestAge = 0;
        auto close = [&]() { if (runLen) emit(runHash, runAt, runLen); runLen = 0; };
        for (size_t p = 0; p < len; ++p) {
            const int c = baseAt(p);
            if (c < 0) { close(); valid = 0; continue; }
            fwd = ((fwd << 2) | static_cast<uint64_t>(c)) & mask;
            rc = (rc >> 2) | (static_cast<uint64_t>(3 - c) << top);
            if (++valid < m_) continue;
            const uint64_t h = mix64(fwd < rc ? fwd : rc);
            ring_[static_cast<size_t>(slot)] = h;
            if (++slot == window_) slot = 0;
            ++bestAge;
            if (valid == m_ || h <= best) {
                best = h;
                bestAge = 0;
            } else if (bestAge >= window_) {   // the minimum has left the window: slot is now the oldest
                best = ~uint64_t{0};
                for (int i = 0; i < window_; ++i) {
                    const uint64_t x = ring_[static_cast<size_t>(slot + i < window_ ? slot + i : slot + i - window_)];
                    if (x <= best) { best = x; bestAge = window_ - 1 - i; }
                }
            }
            if (valid < k_) continue;
            if (runLen && (best != runHash || runLen == kMaxRun)) close();
            if (!runLen) { runHash = best; runAt = p + 1 - static_cast<size_t>(k_); }
            ++runLen;
        }
        close();
    }

private:
    int k_, m_, window_;
    std::vector<uint64_t> ring_;
};

template <int W>
struct Key {
    uint64_t w[W];
    bool operator==(const Key& o) const {
        for (int i = 0; i < W; ++i) if (w[i] != o.w[i]) return false;
        return true;
    }
    bool operator<(const Key& o) const {
        for (int i = W - 1; i > 0; --i) if (w[i] != o.w[i]) return w[i] < o.w[i];
        return w[0] < o.w[0];
    }
};

template <int W>
Kmer widen(const uint64_t* w) {
    Kmer r;
    for (int i = 0; i < W; ++i) r.w[i] = w[i];
    return r;
}

// kmerHash() of a k-mer whose words from W up are zero.
template <int W>
struct Hasher {
    uint64_t seed = 0;
    Hasher() { for (int i = kKmerWords - 1; i >= W; --i) seed = mix64(seed); }
    uint64_t operator()(const uint64_t* w) const {
        uint64_t h = seed;
        for (int i = W - 1; i >= 0; --i) h = mix64(w[i] ^ h);
        return h;
    }
};

// Rolling canonical k-mer in W words over a packed sequence; the same values as forEachKmer().
template <int W>
class Roller {
public:
    explicit Roller(int k) : k_(k), rcShift_(2 * (k - 1) % 64), rcWord_(2 * (k - 1) / 64),
                             topShift_(64 * W - 2 * k) {}
    // Loads the k-mer at `pos`. The packed order is that of the reverse strand, first base lowest.
    void load(const uint64_t* data, uint64_t pos) {
        const uint64_t first = pos >> 5, last = (pos + static_cast<uint64_t>(k_) - 1) >> 5;
        const int bits = static_cast<int>(pos & 31) * 2;
        for (int i = 0; i < W; ++i) {
            const uint64_t at = first + static_cast<uint64_t>(i);
            uint64_t v = at <= last ? data[at] >> bits : 0;
            if (bits && at < last) v |= data[at + 1] << (64 - bits);
            rc_.w[i] = ~v;
        }
        rc_.w[W - 1] &= ~uint64_t{0} >> topShift_;
        Key<W> r;                               // the forward strand is its reverse complement
        for (int i = 0; i < W; ++i) r.w[i] = reverse2BitGroups64(~rc_.w[W - 1 - i]);
        for (int i = 0; i < W; ++i) {
            fwd_.w[i] = r.w[i] >> topShift_;
            if (topShift_ && i + 1 < W) fwd_.w[i] |= r.w[i + 1] << (64 - topShift_);
        }
    }
    void push(int c) {
        for (int i = W - 1; i > 0; --i) fwd_.w[i] = (fwd_.w[i] << 2) | (fwd_.w[i - 1] >> 62);
        fwd_.w[0] = (fwd_.w[0] << 2) | static_cast<uint64_t>(c);
        fwd_.w[W - 1] &= ~uint64_t{0} >> topShift_;
        for (int i = 0; i < W - 1; ++i) rc_.w[i] = (rc_.w[i] >> 2) | (rc_.w[i + 1] << 62);
        rc_.w[W - 1] >>= 2;
        rc_.w[rcWord_] |= static_cast<uint64_t>(3 - c) << rcShift_;
    }
    const Key<W>& canonical() const { return fwd_ < rc_ ? fwd_ : rc_; }

private:
    Key<W> fwd_, rc_;
    int k_, rcShift_, rcWord_;
    int topShift_;                              // unused high bits of the last word
};

uint32_t addSaturating(uint32_t a, uint32_t b) {
    const uint64_t c = static_cast<uint64_t>(a) + b;
    return c > 0xFFFFFFFFull ? 0xFFFFFFFFu : static_cast<uint32_t>(c);
}

// The table in which one thread counts one shard after another.
template <int W>
class ShardTable {
public:
    struct Slot { Key<W> key; uint32_t count; };

    void begin() {
        const size_t cap = capacityFor(size_ + size_ / 8);   // the last shard predicts this one
        if (cap > slots_.size()) slots_ = std::vector<Slot>(cap);
        else for (size_t i = 0; i < cap; ++i) slots_[i].count = 0;
        mask_ = cap - 1;
        size_ = 0;
    }
    void prefetch(uint64_t h) const { __builtin_prefetch(&slots_[h & mask_], 1); }
    void add(const Key<W>& key, uint64_t h, uint32_t n) {
        size_t i = h & mask_;
        while (slots_[i].count != 0) {
            if (slots_[i].key == key) {
                slots_[i].count = addSaturating(slots_[i].count, n);
                return;
            }
            i = (i + 1) & mask_;
        }
        slots_[i].key = key;
        slots_[i].count = n;
        if (++size_ * 5 > (mask_ + 1) * 3) grow();
    }
    size_t size() const { return size_; }
    template <typename Fn>
    void forEach(Fn&& fn) const {
        for (size_t i = 0; i <= mask_; ++i) if (slots_[i].count != 0) fn(slots_[i].key, slots_[i].count);
    }

private:
    void grow() {
        const size_t cap = (mask_ + 1) * 2;
        std::vector<Slot> bigger(cap);
        forEach([&](const Key<W>& key, uint32_t n) {
            size_t j = hash_(key.w) & (cap - 1);
            while (bigger[j].count != 0) j = (j + 1) & (cap - 1);
            bigger[j].key = key;
            bigger[j].count = n;
        });
        slots_.swap(bigger);
        mask_ = cap - 1;
    }

    Hasher<W> hash_;
    std::vector<Slot> slots_;
    size_t mask_ = 0;
    size_t size_ = 0;
};

// A counted shard: the keys seen more than once, then the keys seen once, then the counts of the
// former. A k-mer seen once therefore costs only its key.
struct Sealed {
    Pages pages;
    size_t keys = 0;
    size_t repeated = 0;

    template <int W> const uint64_t* key(size_t i) const { return pages.words() + i * W; }
    template <int W> uint32_t* counts() const { return reinterpret_cast<uint32_t*>(pages.words() + keys * W); }
    template <int W, typename Fn>
    void forEach(Fn&& fn) const {
        const uint32_t* c = counts<W>();
        for (size_t i = 0; i < keys; ++i) fn(key<W>(i), i < repeated ? c[i] : 1u);
    }
};

template <typename Fn>
void runThreads(size_t n, Fn&& fn) {
    if (n <= 1) { fn(size_t{0}); return; }
    std::vector<std::thread> pool;
    pool.reserve(n);
    for (size_t t = 0; t < n; ++t) pool.emplace_back([&fn, t]() { fn(t); });
    for (auto& th : pool) th.join();
}

// Slots of the countOf() index for this many k-mers: a power of two, 1.7 to 3.3 per k-mer.
size_t slotsFor(size_t keys) {
    size_t cap = 16;
    while (cap * 3 < keys * 5) cap <<= 1;
    return cap;
}

void tally(std::vector<uint64_t>& hist, uint32_t c) { hist[c < kHistMax ? c : kHistMax] += 1; }

}  // namespace

struct KmerCounter::Shards {
    int words = 1;                // 64-bit words per key
    std::vector<Sealed> sealed;   // sized by the first count(), so a later one finds its shards

    // Index for countOf(): per shard an open-addressed table of positions + 1 in `sealed`.
    std::vector<std::vector<uint32_t>> slots;
    std::mutex indexMu;
    std::atomic<bool> indexed{false};
    void dropIndex() { indexed.store(false); std::vector<std::vector<uint32_t>>().swap(slots); }
};

KmerCounter::~KmerCounter() = default;

KmerCounter::KmerCounter(int k, int threads)
    : k_(k), threads_(threads > 0 ? threads : 1), shards_(new Shards()) {
    shards_->words = std::min(kKmerWords, std::max(1, (2 * k + 63) / 64));
}

void KmerCounter::count(const SequenceStore& store, const std::vector<std::string>& extraSeqs,
                        uint32_t extraWeight) {
    if (k_ < 1 || k_ > kMaxK) return;
    switch (shards_->words) {
        case 1: countWords<1>(store, extraSeqs, extraWeight); break;
        case 2: countWords<2>(store, extraSeqs, extraWeight); break;
        case 3: countWords<3>(store, extraSeqs, extraWeight); break;
        default: countWords<4>(store, extraSeqs, extraWeight); break;
    }
}

template <int W>
void KmerCounter::countWords(const SequenceStore& store, const std::vector<std::string>& extraSeqs,
                             uint32_t extraWeight) {
    std::vector<Sealed>& sealed = shards_->sealed;
    shards_->dropIndex();
    const size_t nReads = store.size();
    const int k = k_;
    const bool useExtra = extraWeight > 0 && !extraSeqs.empty();
    const bool readsOnlyHist = wantReadsHistogram_ && useExtra;

    // The contigs, packed as the reads are; extraAt[i] is where contig i starts.
    std::vector<uint64_t> extraData, extraAt;
    if (useExtra) {
        uint64_t bases = 0;
        for (const std::string& s : extraSeqs) { extraAt.push_back(bases); bases += s.size(); }
        extraData.assign((bases + 31) / 32, 0);
        for (size_t i = 0; i < extraSeqs.size(); ++i) {
            for (size_t p = 0; p < extraSeqs[i].size(); ++p) {
                const uint64_t at = extraAt[i] + p;
                extraData[at >> 5] |= static_cast<uint64_t>(std::max(0, baseCode(extraSeqs[i][p]))) << ((at & 31) * 2);
            }
        }
    }

    if (sealed.empty()) {
        unsigned long long instances = 0;
        auto addLength = [&](size_t len) { if (len >= static_cast<size_t>(k)) instances += len - static_cast<size_t>(k) + 1; };
        for (size_t r = 0; r < nReads; ++r) addLength(store.length(r));
        if (useExtra) for (const std::string& s : extraSeqs) addLength(s.size());
        size_t n = kMinShards;
        while (n < kMaxShards && n * kShardInstances < instances) n <<= 1;
        sealed.resize(forcedShards_ ? forcedShards_ : n);
    }
    const size_t nShards = sealed.size();

    // Blocks amortise the atomic hand-out; reads inside a block are contiguous
    // so the packed sequence buffer is walked linearly.
    constexpr size_t kBlock = 1024;
    const size_t nBlocks = (nReads + kBlock - 1) / kBlock;
    size_t nThreads = static_cast<size_t>(threads_);
    if (nThreads > nBlocks + extraSeqs.size()) nThreads = std::max<size_t>(1, nBlocks + extraSeqs.size());

    std::atomic<bool> stop{false};
    std::atomic<uint64_t> totalKmers{0};
    std::atomic<size_t> nextBlock{0}, nextExtra{0}, nextShard{0};
    auto checkMemory = [&]() {
        if (memoryLimit_ > 0 && !stop.load(std::memory_order_relaxed)) {
            const long long rss = util::currentMemoryBytes();
            if (rss > 0 && rss > memoryLimit_) stop.store(true, std::memory_order_relaxed);
        }
        return !stop.load(std::memory_order_relaxed);
    };

    ChunkArena arena;
    std::vector<RunList> fromReads(nShards), fromExtra(useExtra ? nShards : 0);
    std::vector<std::mutex> locks(nShards);
    std::vector<uint64_t> readsHist(readsOnlyHist ? kHistMax + 1 : 0, 0);
    std::mutex histMu;

    auto file = [&](bool extra) {
        std::vector<RunList>& lists = extra ? fromExtra : fromReads;
        std::vector<uint64_t> buf(nShards * kStageRuns);
        std::vector<uint8_t> fill(nShards, 0);
        uint64_t kmers = 0;
        auto flush = [&](size_t s) {
            if (fill[s] == 0) return;
            std::lock_guard<std::mutex> lock(locks[s]);
            lists[s].append(&buf[s * kStageRuns], fill[s], arena);
            fill[s] = 0;
        };
        // The least of many hashes is not evenly spread, so it is mixed again to choose the shard.
        auto add = [&](uint64_t h, uint64_t pos, uint64_t n) {
            const size_t s = static_cast<size_t>((static_cast<unsigned __int128>(mix64(h)) * nShards) >> 64);
            buf[s * kStageRuns + fill[s]] = pos << kRunCountBits | n;
            if (++fill[s] == kStageRuns) flush(s);
            kmers += n;
        };
        RunCutter cutter(k);
        while (!extra) {
            const size_t b = nextBlock.fetch_add(1, std::memory_order_relaxed);
            if (b >= nBlocks) break;
            // Checked once per block rather than per k-mer: reading /proc is a
            // syscall, and a block is large enough that overshoot is bounded.
            if (!checkMemory()) return;
            const size_t end = std::min(nReads, (b + 1) * kBlock);
            for (size_t r = b * kBlock; r < end; ++r) {
                const uint32_t len = store.length(r);
                if (len < static_cast<uint32_t>(k)) continue;
                const uint64_t at = store.offsetOf(r);
                cutter.cut(len, [&](size_t p) { return store.baseAt(r, static_cast<uint32_t>(p)); },
                           [&](uint64_t h, size_t p, uint64_t n) { add(h, at + p, n); });
            }
        }
        while (extra) {
            const size_t i = nextExtra.fetch_add(1, std::memory_order_relaxed);
            if (i >= extraSeqs.size()) break;
            if (!checkMemory()) return;
            const std::string& seq = extraSeqs[i];
            cutter.cut(seq.size(), [&](size_t p) { return baseCode(seq[p]); },
                       [&](uint64_t h, size_t p, uint64_t n) { add(h, extraAt[i] + p, n); });
        }
        for (size_t s = 0; s < nShards; ++s) flush(s);
        totalKmers.fetch_add(kmers * (extra ? extraWeight : 1), std::memory_order_relaxed);
    };

    auto countShards = [&]() {
        ShardTable<W> table;
        const Hasher<W> hash;
        Roller<W> roll(k);
        std::vector<uint64_t> hist(readsHist.size(), 0);
        auto addRuns = [&](const RunList& list, const uint64_t* data, uint32_t weight) {
            // The slot of a k-mer is fetched kDelay k-mers before it is needed, and the sequence of
            // a run a few runs ahead.
            constexpr size_t kDelay = 8;
            Key<W> key[kDelay];
            uint64_t h[kDelay];
            size_t seen = 0;
            auto add = [&]() {
                const size_t j = seen++ % kDelay;
                if (seen > kDelay) table.add(key[j], h[j], weight);
                key[j] = roll.canonical();
                h[j] = hash(key[j].w);
                table.prefetch(h[j]);
            };
            for (size_t c = 0; c < list.chunks.size(); ++c) {
                const uint64_t* runs = list.chunks[c];
                const size_t n = c + 1 == list.chunks.size() ? list.used : kChunkRuns;
                for (size_t i = 0; i < n; ++i) {
                    if (i + 6 < n) __builtin_prefetch(&data[runs[i + 6] >> (kRunCountBits + 5)]);
                    uint64_t pos = runs[i] >> kRunCountBits;
                    roll.load(data, pos);
                    add();
                    pos += static_cast<uint64_t>(k);
                    for (uint64_t left = (runs[i] & kMaxRun) - 1; left; --left) {
                        roll.push(packedBase(data, pos++));
                        add();
                    }
                }
            }
            for (size_t j = seen > kDelay ? seen - kDelay : 0; j < seen; ++j) table.add(key[j % kDelay], h[j % kDelay], weight);
        };
        for (;;) {
            const size_t s = nextShard.fetch_add(1, std::memory_order_relaxed);
            if (s >= nShards || !checkMemory()) break;
            Sealed& out = sealed[s];
            table.begin();
            out.forEach<W>([&](const uint64_t* w, uint32_t n) {   // from an earlier count()
                Key<W> key;
                std::memcpy(key.w, w, sizeof(key.w));
                table.add(key, hash(w), n);
            });
            addRuns(fromReads[s], store.packedData(), 1);
            if (readsOnlyHist) table.forEach([&](const Key<W>&, uint32_t n) { tally(hist, n); });
            if (useExtra) addRuns(fromExtra[s], extraData.data(), extraWeight);
            if (table.size() == 0) continue;

            size_t repeated = 0;
            table.forEach([&](const Key<W>&, uint32_t n) { repeated += n > 1; });
            Sealed done;
            done.keys = table.size();
            done.repeated = repeated;
            done.pages = Pages(done.keys * W * sizeof(uint64_t) + repeated * sizeof(uint32_t));
            uint64_t* many = done.pages.words();
            uint64_t* once = many + repeated * W;
            uint32_t* counts = done.counts<W>();
            table.forEach([&](const Key<W>& key, uint32_t n) {
                uint64_t*& to = n > 1 ? many : once;
                std::memcpy(to, key.w, sizeof(key.w));
                to += W;
                if (n > 1) *counts++ = n;
            });
            out = std::move(done);
        }
        if (readsOnlyHist) {
            std::lock_guard<std::mutex> lock(histMu);
            for (size_t i = 0; i < hist.size(); ++i) readsHist[i] += hist[i];
        }
    };

    runThreads(nThreads, [&](size_t) { file(false); });
    if (useExtra && !stop.load()) runThreads(nThreads, [&](size_t) { file(true); });
    if (!stop.load()) runThreads(std::min(static_cast<size_t>(threads_), nShards), [&](size_t) { countShards(); });
    if (stop.load()) exceeded_ = true;

    // The reads alone, before the carry-over was added (graph-8).
    if (readsOnlyHist && !exceeded_) {
        while (!readsHist.empty() && readsHist.back() == 0) readsHist.pop_back();
        stats_.readsOnlyHistogram = std::move(readsHist);
    }
    uint64_t distinct = 0;
    for (const Sealed& s : sealed) distinct += s.keys;
    stats_.totalKmers = totalKmers.load(std::memory_order_relaxed);
    stats_.distinctKmers = distinct;
}

uint32_t KmerCounter::chooseCutoff(const std::vector<uint64_t>& histogram, double& peakOut,
                                   double* errorThresholdOut) {
    peakOut = 0;
    const size_t n = histogram.size();
    if (n <= 3) return 2;

    // Weighting by c picks the coverage mode rather than the error shoulder,
    // which always dominates by raw distinct-k-mer count.
    //
    // Index kHistMax is a saturation bucket holding every k-mer at or above the
    // limit, so it is a floor rather than an observed count. Weighting it by
    // that index credits it with a mass it never had, and at small k -- where
    // collapsed repeats and low-complexity sequence pile up there -- it
    // outweighs the real coverage mode. That put the peak at the limit itself
    // and dragged the valley search across the whole range, yielding absurd
    // cutoffs that emptied the solid set.
    //
    // Keyed off kHistMax rather than the argument's length so a caller passing
    // a histogram already truncated to its used range does not lose a genuine
    // top bin.
    const size_t last = std::min(n, kHistMax);
    size_t peak = 0;
    unsigned __int128 best = 0;
    for (size_t c = 3; c < last; ++c) {
        const unsigned __int128 v = static_cast<unsigned __int128>(histogram[c]) * c;
        if (v > best) {
            best = v;
            peak = c;
        }
    }
    // The weighted argmax can still land inside the error shoulder. On a very deep
    // library the shoulder holds tens of millions of distinct k-mers, and if the genome
    // mode is broad enough that no single bin dominates, `histogram[c]*c` peaks at c=6
    // while the graph's real median coverage is 70-160x. Measured on 6 of 666 Klebsiella
    // isolates, all sequenced to 250-449x: every one reported peak=6 and retained 25-43
    // MILLION solid k-mers for a ~5.7 Mb genome. The cutoff then stayed at 2 and the graph
    // drowned -- one strain assembled 3.96 Mb of a 5.75 Mb genome into 4,405 contigs.
    //
    // The shoulder and the genome mode differ in SHAPE, not just position: inside the
    // shoulder the histogram is still falling steeply, whereas at a genuine coverage mode
    // it is flat or rising. So walk up while the decline stays steep. This needs no genome
    // size and no second pass -- it is the same information the search already has.
    if (peak > 0 && peak < last) {
        size_t c = peak;
        size_t guard = 0;
        while (c + 1 < last && guard++ < kHistMax) {
            const uint64_t here = histogram[c], next = histogram[c + 1];
            if (next == 0 || here < next) break;              // flat or rising: a real mode
            if (here < next + next / 4) break;                // decline shallower than 25%
            ++c;
        }
        if (c > peak) {
            // Re-run the weighted argmax above the shoulder we just walked out of.
            unsigned __int128 b2 = 0;
            size_t p2 = 0;
            for (size_t d = c; d < last; ++d) {
                const unsigned __int128 v = static_cast<unsigned __int128>(histogram[d]) * d;
                if (v > b2) { b2 = v; p2 = d; }
            }
            if (p2 > peak) peak = p2;
        }
    }

    peakOut = static_cast<double>(peak);
    if (errorThresholdOut) *errorThresholdOut = 0;
    if (peak < 5) return 2;

    size_t valley = 1;
    uint64_t lowest = ~static_cast<uint64_t>(0);
    for (size_t c = 1; c < peak; ++c) {
        if (histogram[c] < lowest) {
            lowest = histogram[c];
            valley = c;
        }
    }

    // Cutting at the valley was costing far more than it saved.
    //
    // The valley is where the error shoulder meets the coverage distribution
    // -- but on a real bacterial genome the counts between them are not empty,
    // they hold the genuinely low-coverage sequence: AT-rich prophages and
    // genomic islands, low-copy plasmids, the k-mers either side of a repeat.
    // Diffing TesserACT against SPAdes on the closed-reference panel, every large
    // region SPAdes recovered and TesserACT did not was AT-rich (GC 29-42%
    // against a 57% genome), and the whole difference was this threshold.
    //
    // Measured on one such isolate, cutting at the valley (5) against a flat 2:
    //
    //     cutoff  NGA50     genome fraction  misassemblies  contigs
    //     5        39,855   97.43%           1              328
    //     3        86,779   98.15%           0              195
    //     2       132,059   98.41%           1              157
    //
    // for reference SPAdes on the same reads: 81,707 / 98.58% / 3 / 188.
    //
    // The error k-mers a low cutoff lets through do not survive anyway: they
    // enter the graph as tips, bubbles and erroneous connections, which is what
    // simplify() exists to remove, and it removes them by topology -- evidence
    // a count threshold does not have. So be permissive here and strict there.
    //
    // The scaling keeps a floor of 2 up to ~125x and rises slowly beyond it, on
    // the reasoning that error k-mers reach a given count more often as depth
    // grows. The panel spans 41-89x, so anything above that is extrapolation
    // and is deliberately gentle; the valley still caps the result, so a
    // library whose error shoulder really does run long is still respected.
    // The error threshold for SIMPLIFICATION, which is a different question from the
    // abundance cutoff above. The cutoff is deliberately permissive because errors are
    // meant to die by topology; but the topology rules then need to know where error-level
    // coverage actually sits, and a fixed multiple of the mean cannot know that.
    //
    // SPAdes fits a mixture and clamps the result to the midpoint between the valley and
    // the coverage mean (kmer_coverage_model.cpp:358-363). The clamp is the robust part --
    // it is what keeps the number small at high k, where the distribution is thin -- so
    // that is what is taken here, floored at the valley itself.
    if (errorThresholdOut) {
        double t = static_cast<double>(valley) +
                   (static_cast<double>(peak) - static_cast<double>(valley)) * 0.5;
        if (t < static_cast<double>(valley)) t = static_cast<double>(valley);
        *errorThresholdOut = t;
    }

    const uint32_t permissive =
        std::max<uint32_t>(2, static_cast<uint32_t>((peak + 25) / 50));
    uint32_t cutoff = std::min<uint32_t>(permissive, static_cast<uint32_t>(valley));
    if (cutoff < 2) cutoff = 2;
    return cutoff;
}

size_t KmerCounter::addTrusted(const std::vector<std::string>& seqs, KmerTable& out,
                               uint32_t floorCount) const {
    const int k = k_;
    if (k <= 0 || floorCount == 0) return 0;
    size_t added = 0;
    for (const std::string& seq : seqs) {
        Kmer fwd = 0, rc = 0;
        int valid = 0;
        for (size_t p = 0; p < seq.size(); ++p) {
            const int c = baseCode(seq[p]);
            if (c < 0) { valid = 0; fwd = 0; rc = 0; continue; }
            fwd = pushBack(fwd, c, k);
            rc = pushFrontRc(rc, c, k);
            if (++valid < k) continue;
            const Kmer key = fwd < rc ? fwd : rc;
            // Never lower a measured count: a k-mer the reads saw keeps the depth they
            // gave it, which is what the coverage model and every simplification rule
            // downstream are entitled to read.
            if (out.get(key) == 0) { out.put(key, floorCount); ++added; }
        }
    }
    return added;
}

namespace {

// Calls fn(Kmer, count) for every k-mer of a counted shard.
template <typename Fn>
void forEachOf(const Sealed& s, int words, Fn&& fn) {
    switch (words) {
        case 1: s.forEach<1>([&](const uint64_t* w, uint32_t n) { fn(widen<1>(w), n); }); break;
        case 2: s.forEach<2>([&](const uint64_t* w, uint32_t n) { fn(widen<2>(w), n); }); break;
        case 3: s.forEach<3>([&](const uint64_t* w, uint32_t n) { fn(widen<3>(w), n); }); break;
        default: s.forEach<4>([&](const uint64_t* w, uint32_t n) { fn(widen<4>(w), n); }); break;
    }
}

}  // namespace

size_t KmerCounter::shardCount() const { return shards_->sealed.size(); }

void KmerCounter::forEachInShard(size_t s, const std::function<void(const Kmer&, uint32_t)>& fn) const {
    forEachOf(shards_->sealed[s], shards_->words, fn);
}

namespace {

// The shard that count() filed this k-mer in: the least m-mer hash, as RunCutter finds it.
size_t shardOf(const Kmer& key, int k, size_t nShards) {
    const int m = std::min(k, kMinimizer), top = 2 * (m - 1);
    const uint64_t mask = (uint64_t{1} << (2 * m)) - 1;
    uint64_t fwd = 0, rc = 0, best = ~uint64_t{0};
    for (int i = k - 1, seen = 1; i >= 0; --i, ++seen) {
        const uint64_t c = (key.w[i >> 5] >> ((i & 31) * 2)) & 3;
        fwd = ((fwd << 2) | c) & mask;
        rc = (rc >> 2) | ((3 - c) << top);
        if (seen >= m) best = std::min(best, mix64(fwd < rc ? fwd : rc));
    }
    return static_cast<size_t>((static_cast<unsigned __int128>(mix64(best)) * nShards) >> 64);
}

template <int W>
uint32_t lookUp(const Sealed& s, const std::vector<uint32_t>& slots, const Kmer& key) {
    const size_t mask = slots.size() - 1;
    const uint32_t* c = s.counts<W>();
    for (size_t j = kmerHash(key) & mask; slots[j] != 0; j = (j + 1) & mask) {
        const size_t i = slots[j] - 1;
        if (std::memcmp(s.key<W>(i), key.w, W * sizeof(uint64_t)) == 0) return i < s.repeated ? c[i] : 1u;
    }
    return 0;
}

}  // namespace

uint32_t KmerCounter::countOf(const Kmer& key) const {
    Shards& sh = *shards_;
    if (sh.sealed.empty()) return 0;
    if (!sh.indexed.load(std::memory_order_acquire)) {
        std::lock_guard<std::mutex> lock(sh.indexMu);
        if (!sh.indexed.load(std::memory_order_relaxed)) {
            sh.slots.resize(sh.sealed.size());
            std::atomic<size_t> next{0};
            runThreads(static_cast<size_t>(threads_), [&](size_t) {
                for (size_t s; (s = next.fetch_add(1)) < sh.sealed.size();) {
                    const Sealed& from = sh.sealed[s];
                    std::vector<uint32_t>& slots = sh.slots[s];
                    if (from.keys == 0) continue;
                    const size_t cap = slotsFor(from.keys);
                    slots.assign(cap, 0);
                    uint32_t at = 0;
                    forEachOf(from, sh.words, [&](const Kmer& x, uint32_t) {
                        size_t j = kmerHash(x) & (cap - 1);
                        while (slots[j] != 0) j = (j + 1) & (cap - 1);
                        slots[j] = ++at;
                    });
                }
            });
            sh.indexed.store(true, std::memory_order_release);
        }
    }
    const size_t s = shardOf(key, k_, sh.sealed.size());
    const std::vector<uint32_t>& slots = sh.slots[s];
    if (slots.empty()) return 0;
    switch (sh.words) {
        case 1: return lookUp<1>(sh.sealed[s], slots, key);
        case 2: return lookUp<2>(sh.sealed[s], slots, key);
        case 3: return lookUp<3>(sh.sealed[s], slots, key);
        default: return lookUp<4>(sh.sealed[s], slots, key);
    }
}

void KmerCounter::extractSolid(uint32_t forcedCutoff, KmerTable& out) {
    std::vector<uint64_t> hist(kHistMax + 1, 0);
    for (const Sealed& s : shards_->sealed) {
        forEachOf(s, shards_->words, [&](const Kmer&, uint32_t c) { tally(hist, c); });
    }

    double peak = 0;
    double fittedErr = 0;
    const uint32_t autoCutoff = chooseCutoff(hist, peak, &fittedErr);
    stats_.errorThreshold = fittedErr;
    const uint32_t cutoff = forcedCutoff ? forcedCutoff : autoCutoff;

    uint64_t solid = 0;
    for (size_t c = cutoff; c <= kHistMax; ++c) solid += hist[c];

    std::vector<weakk::Admitted> weak;
    // The index countOf() builds comes on top of the counted shards. Where the budget does not hold it the rung
    // goes on without this step, as with the flag off.
    bool indexFits = true;
    if (weakMode_ > 0 && weakReads_ && memoryLimit_ > 0) {
        long long index = 0;
        for (const Sealed& s : shards_->sealed) if (s.keys) index += static_cast<long long>(slotsFor(s.keys) * sizeof(uint32_t));
        const long long rss = util::currentMemoryBytes();
        indexFits = rss <= 0 || rss + index <= memoryLimit_;
        if (!indexFits)
            std::fprintf(stderr, "  k=%-3d [weak_kmer] skipped: the k-mer index needs %.2f GB on top of %.2f GB, more than --max-memory\n", k_,
                         static_cast<double>(index) / 1073741824.0, static_cast<double>(rss) / 1073741824.0);
    }
    if (weakMode_ > 0 && weakReads_ && !shards_->sealed.empty() && indexFits) {
        if (weakRates_.all <= 0)
            weakRates_ = weakk::measureErrorRates(*this, *weakReads_, k_, cutoff, threads_, weakk::errorRate(hist, cutoff, k_));
        weakk::Stats ws;
        weak = weakk::findWitnessed(*this, *weakReads_, k_, cutoff, threads_, weakMode_, ws);
        // The first count is the one of the uncorrected reads; without a join it says nothing.
        if (weakRates_.rawFalseShare <= 0 && ws.joins > 0) weakRates_.rawFalseShare = ws.falseShare;
        std::fprintf(stderr, "  k=%-3d [weak_kmer] mode=%d cutoff=%u vacant=%zu clean=%zu witnesses=%zu onto_tip=%zu "
                             "onto_occupied=%zu joins=%zu false_share=%.2e admit=%zu no_calibration=%zu "
                             "false_share_refused=%zu several_partners=%zu same_end=%zu several_sequences=%zu "
                             "weak_rival=%zu unsure_bases=%zu minority_read=%zu kmers=%zu error_rate=%.2e own_flank=%zu\n",
                     k_, weakMode_, cutoff, ws.vacantEnds, ws.cleanEnds, ws.witnesses, ws.landTip, ws.landOccupied,
                     ws.joins, ws.falseShare, ws.verdicts[0], ws.verdicts[1], ws.verdicts[2], ws.verdicts[3],
                     ws.verdicts[4], ws.verdicts[5], ws.verdicts[6], ws.verdicts[7], ws.verdicts[8], ws.kmersAdmitted, weakRates_.all, ws.ownFlank);
        if (weakMode_ != 1) weak.clear();
    }
    shards_->dropIndex();

    out.clear();
    out.reserve(solid + weak.size());
    std::vector<std::pair<Kmer, uint32_t>> batch;   // prefetched together, then inserted
    batch.reserve(32);
    auto insertBatch = [&]() {
        for (const auto& e : batch) out.put(e.first, e.second);
        batch.clear();
    };
    for (Sealed& s : shards_->sealed) {
        forEachOf(s, shards_->words, [&](const Kmer& key, uint32_t c) {
            if (c < cutoff) return;
            out.prefetch(key);
            batch.emplace_back(key, c);
            if (batch.size() == 32) insertBatch();
        });
        // Released one shard at a time: the compact table and the counted shards
        // are never both fully resident.
        s = Sealed();
    }
    insertBatch();
    for (const weakk::Admitted& a : weak) out.put(a.key, a.count);
    shards_->sealed.clear();

    size_t used = kHistMax + 1;
    while (used > 0 && hist[used - 1] == 0) --used;
    hist.resize(used);
    hist.shrink_to_fit();

    stats_.histogram = std::move(hist);
    stats_.solidKmers = solid;
    stats_.cutoff = cutoff;
    stats_.peakCoverage = peak;
    stats_.estimatedGenomeSize = static_cast<double>(solid);
}

}  // namespace ts
