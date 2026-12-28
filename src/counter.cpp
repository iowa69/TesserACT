#include "counter.h"
#include "worker_pool.h"
#include "envflags.h"
#include "second_layer_parallel.h"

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

constexpr size_t kMinCapacity = 1024;
constexpr size_t kHistMax = 100000;

// A power of two, for the tables in which the shards are counted.
size_t capacityFor(size_t expectedEntries) {
    size_t cap = kMinCapacity;
    while (cap * 3 < expectedEntries * 5 && cap <= (~static_cast<size_t>(0) >> 4)) cap <<= 1;
    return cap;
}

// Slots of a KmerTable: any number will do, and it is filled to at most 7 in 10.
size_t slotsForWords(size_t words) { return std::max(kMinCapacity, words + words * 3 / 7 + 1); }
bool full(size_t words, size_t slots) { return words * 10 > slots * 7; }

int wordsFor(int k) { return std::min(kKmerWords, std::max(1, (2 * k + 63) / 64)); }

}  // namespace

void KmerTable::shape(int k) {
    *this = KmerTable();
    k_ = k;
    words_ = wordsFor(k);
    step_ = 1 + 2 * static_cast<size_t>(words_);
    for (int i = kKmerWords - 1; i >= words_; --i) seed_ = mix64(seed_);
}

void KmerTable::shape(int k, const uint64_t* text, uint64_t bases, std::vector<uint64_t> more, uint64_t moreBases) {
    shape(k);
    byReference_ = true;
    step_ = 3;
    text_ = text;
    bases_ = bases;
    more_ = std::move(more);
    moreBases_ = moreBases;
}

size_t KmerTable::bytesFor(size_t entries, int k, bool byReference) {
    return slotsForWords(entries) * sizeof(uint32_t) * (byReference ? 3 : 1 + 2 * static_cast<size_t>(wordsFor(k)));
}

void KmerTable::rehash(size_t newCapacity) {
    ZeroedArray<uint32_t> old(newCapacity * step_);
    old.swap(cells_);
    const size_t n = cap_;
    cap_ = newCapacity;
    for (size_t i = 0; i < n; ++i) {
        const uint32_t* c = &old[i * step_];
        if (*c == 0) continue;
        size_t j = slotFor(hashOf(read(c)));
        while (*cell(j) != 0) j = after(j);
        std::copy(c, c + step_, cell(j));
    }
}

void KmerTable::reserve(size_t expectedEntries) {
    const size_t cap = slotsForWords(expectedEntries);
    if (cap > cap_) rehash(cap);
}

uint64_t KmerTable::keep(const Kmer& key) {
    const uint64_t at = moreBases_;
    more_.resize((moreBases_ + static_cast<uint64_t>(k_) + 31) / 32, 0);
    for (int i = k_ - 1; i >= 0; --i, ++moreBases_)
        more_[moreBases_ >> 5] |= ((key.w[i >> 5] >> ((i & 31) * 2)) & 3) << ((moreBases_ & 31) * 2);
    return (bases_ + at) << 1;
}

void KmerTable::put(const Kmer& key, uint32_t count) {
    if (count == 0) {
        erase(key);
        return;
    }
    if (const size_t i = slotOf(key); i < cap_) {
        *cell(i) = count;
        return;
    }
    if (cap_ == 0) rehash(kMinCapacity);
    else if (full(size_ + 1, cap_)) rehash(cap_ * 2);
    putNew(key, count, byReference_ ? keep(key) : 0);
    ++size_;
}

void KmerTable::erase(const Kmer& key) {
    size_t hole = slotOf(key);
    if (hole >= cap_) return;
    // Backward shift: pull every following entry of the same probe run back into
    // the hole if the hole sits inside its [ideal, current] window. The load
    // factor guarantees an empty slot terminates the walk.
    auto back = [&](size_t from, size_t to) { return from <= to ? to - from : to + cap_ - from; };
    for (size_t j = after(hole); *cell(j) != 0; j = after(j)) {
        if (back(hole, j) <= back(slotFor(hashOf(read(cell(j)))), j)) {
            std::copy(cell(j), cell(j) + step_, cell(hole));
            hole = j;
        }
    }
    std::fill(cell(hole), cell(hole) + step_, 0u);
    --size_;
}

void KmerTable::clear() {
    if (!cells_.empty()) std::fill(&cells_[0], &cells_[0] + cells_.size(), 0u);
    size_ = 0;
}

namespace {

// Counting layout. Neighbouring k-mers of a read mostly share their minimizer, the m-mer of least
// hash (either strand). Such a run is stored as one 8-byte reference into the packed reads, filed in
// a shard chosen by the minimizer, so all copies of a k-mer reach the same shard. Each shard is then
// counted on its own in a small per-thread table, and kept in arrays of exactly the size needed: eight
// bytes for a k-mer, which are its letters for k <= 32 and above that the place in the packed reads
// where it stands. Nothing is dropped, and no table for the whole library ever exists. Where the runs
// of all shards together would take more than the run budget, the reads are cut again for each part
// of the shards.
constexpr int kMinimizer = 11;
constexpr unsigned long long kShardInstances = 1 << 18;   // k-mers per shard aimed at
constexpr size_t kMinShards = 64;
constexpr size_t kMaxShards = 16384;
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
    bool otherStrand() const { return !(fwd_ < rc_); }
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

// A word being counted; one that does not fit into 64 bits also with a place where it stands (as KmerTable::putNew takes it).
template <int W>
struct Counted {
    Key<W> key;
    uint32_t count, low, high;
    void put(uint64_t place) { low = static_cast<uint32_t>(place); high = static_cast<uint32_t>(place >> 32); }
    uint64_t place() const { return static_cast<uint64_t>(high) << 32 | low; }
};
template <>
struct Counted<1> {
    Key<1> key;
    uint32_t count;
    void put(uint64_t) {}
    uint64_t place() const { return 0; }
};

// The table in which one thread counts one shard after another.
template <int W>
class ShardTable {
public:
    using Slot = Counted<W>;

    void begin() {
        const size_t cap = capacityFor(size_ + size_ / 8);   // the last shard predicts this one
        if (cap > slots_.size()) slots_ = std::vector<Slot>(cap);
        else for (size_t i = 0; i < cap; ++i) slots_[i].count = 0;
        mask_ = cap - 1;
        size_ = 0;
    }
    void prefetch(uint64_t h) const { __builtin_prefetch(&slots_[h & mask_], 1); }
    void add(const Key<W>& key, uint64_t h, uint32_t n, uint64_t place) {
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
        slots_[i].put(place);
        if (++size_ * 5 > (mask_ + 1) * 3) grow();
    }
    size_t size() const { return size_; }
    template <typename Fn>
    void forEach(Fn&& fn) const {
        for (size_t i = 0; i <= mask_; ++i) if (slots_[i].count != 0) fn(slots_[i]);
    }

private:
    void grow() {
        const size_t cap = (mask_ + 1) * 2;
        std::vector<Slot> bigger(cap);
        forEach([&](const Slot& s) {
            size_t j = hash_(s.key.w) & (cap - 1);
            while (bigger[j].count != 0) j = (j + 1) & (cap - 1);
            bigger[j] = s;
        });
        slots_.swap(bigger);
        mask_ = cap - 1;
    }

    Hasher<W> hash_;
    std::vector<Slot> slots_;
    size_t mask_ = 0;
    size_t size_ = 0;
};

// A counted shard: the words seen more than once, then the words seen once, then the counts of the
// former. A word seen once therefore costs 8 bytes: its letters, or its place << 24 | 24 bits of its hash.
struct Sealed {
    Pages pages;
    size_t keys = 0;
    size_t repeated = 0;

    uint64_t entry(size_t i) const { return pages.words()[i]; }
    uint32_t* counts() const { return reinterpret_cast<uint32_t*>(pages.words() + keys); }
    uint32_t count(size_t i) const { return i < repeated ? counts()[i] : 1u; }
};

// Where the words of an index over a shard (countOf) stand: positions + 1, in 16 bits if they fit; 0 is an empty slot.
struct ShardIndex {
    size_t slots = 0;
    std::vector<uint16_t> narrow;
    std::vector<uint32_t> wide;

    static size_t slotsFor(size_t keys) { return keys + keys * 2 / 3 + 2; }
    static size_t bytesFor(size_t keys) { return slotsFor(keys) * (keys < 65535 ? sizeof(uint16_t) : sizeof(uint32_t)); }
    void size(size_t keys) {
        slots = slotsFor(keys);
        if (keys < 65535) narrow.assign(slots, 0); else wide.assign(slots, 0);
    }
    size_t at(size_t j) const { return wide.empty() ? narrow[j] : wide[j]; }
    void set(size_t j, size_t v) { if (wide.empty()) narrow[j] = static_cast<uint16_t>(v); else wide[j] = static_cast<uint32_t>(v); }
    size_t first(uint64_t h) const { return static_cast<size_t>((static_cast<unsigned __int128>(h) * slots) >> 64); }
    size_t next(size_t j) const { return j + 1 == slots ? 0 : j + 1; }
};

template <typename Fn>
void runThreads(size_t n, Fn&& fn) {
    if (n <= 1) { fn(size_t{0}); return; }
    WorkerPool pool;
    pool.reserve(n);
    for (size_t t = 0; t < n; ++t) pool.emplace_back([&fn, t]() { fn(t); });
    for (auto& th : pool) th.join();
}

void tally(std::vector<uint64_t>& hist, uint32_t c) { hist[c < kHistMax ? c : kHistMax] += 1; }

}  // namespace

struct KmerCounter::Shards {
    int k = 0, words = 1;         // 64-bit words per k-mer
    std::vector<Sealed> sealed;   // sized by the first count(), so a later one finds its shards

    // Where the entries of more than 64 bits point to: the packed reads, and behind them what was counted with them, the
    // molecules and the contigs. `more` is where the letters of `extra` lie, also once a table keeps them.
    const uint64_t* text = nullptr;
    const uint64_t* more = nullptr;
    uint64_t bases = 0, extraBases = 0;
    std::vector<uint64_t> extra;

    Kmer word(uint64_t entry) const {
        if (words == 1) return Kmer(entry);
        const uint64_t r = entry >> 24, at = r >> 1;
        return at < bases ? packedKmer(text, at, k, r & 1) : packedKmer(more, at - bases, k, r & 1);
    }
    void prefetch(uint64_t entry) const {
        if (words > 1 && entry >> 25 < bases) __builtin_prefetch(&text[entry >> 30]);
    }
    // fn(k-mer, count, place as KmerTable::putNew takes it) for all in a shard.
    template <typename Fn>
    void forEach(const Sealed& s, Fn&& fn) const {
        for (size_t i = 0; i < s.keys; ++i) {
            if (i + 12 < s.keys) prefetch(s.entry(i + 12));
            fn(word(s.entry(i)), s.count(i), s.entry(i) >> 24);
        }
    }

    std::vector<ShardIndex> index;   // for countOf()
    std::mutex indexMu;
    std::atomic<bool> indexed{false};
    void dropIndex() { indexed.store(false); std::vector<ShardIndex>().swap(index); }
};

KmerCounter::~KmerCounter() = default;

KmerCounter::KmerCounter(int k, int threads)
    : k_(k), threads_(threads > 0 ? threads : 1), shards_(new Shards()) {
    shards_->k = k;
    shards_->words = wordsFor(k);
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
    const SequenceStore* const molecules = molecules_.size() ? &molecules_ : nullptr;
    const bool useExtra = extraWeight > 0 && !extraSeqs.empty();
    const bool readsOnlyHist = wantReadsHistogram_ && useExtra;

    shards_->text = store.packedData();
    shards_->bases = store.size() ? store.offsetOf(store.size()) : 0;

    // The letters of the molecules, moved here in whole 64-bit words; moleculesAt is where the first one starts.
    std::vector<uint64_t>& extraData = shards_->extra;
    uint64_t moleculesAt = 0;
    if (molecules) {
        moleculesAt = static_cast<uint64_t>(extraData.size()) * 32;
        shards_->extraBases = moleculesAt + molecules->offsetOf(molecules->size());
        std::vector<uint64_t> letters = molecules_.takeLetters();
        if (extraData.empty()) extraData = std::move(letters);
        else extraData.insert(extraData.end(), letters.begin(), letters.end());
    }
    // The contigs, packed as the reads are; extraAt[i] is where contig i starts.
    std::vector<uint64_t> extraAt;
    if (useExtra) {
        uint64_t& bases = shards_->extraBases;
        for (const std::string& s : extraSeqs) { extraAt.push_back(bases); bases += s.size(); }
        extraData.resize((bases + 31) / 32, 0);
        for (size_t i = 0; i < extraSeqs.size(); ++i) {
            for (size_t p = 0; p < extraSeqs[i].size(); ++p) {
                const uint64_t at = extraAt[i] + p;
                extraData[at >> 5] |= static_cast<uint64_t>(std::max(0, baseCode(extraSeqs[i][p]))) << ((at & 31) * 2);
            }
        }
    }
    shards_->more = extraData.data();

    unsigned long long instances = 0, runs = 0;   // of the longest reads they can be: ambiguous bases are not looked at
    const unsigned long long window = static_cast<unsigned long long>(k - std::min(k, kMinimizer) + 1);
    auto addLength = [&](size_t len) {
        if (len < static_cast<size_t>(k)) return;
        const unsigned long long n = len - static_cast<size_t>(k) + 1;
        instances += n;
        runs += 1 + 2 * (n - 1) / (window + 1);   // a new least hash comes after half a window, on average
    };
    for (size_t r = 0; r < nReads; ++r) addLength(store.length(r));
    if (molecules) for (size_t r = 0; r < molecules->size(); ++r) addLength(molecules->length(r));
    if (useExtra) for (const std::string& s : extraSeqs) addLength(s.size());
    if (sealed.empty()) {
        size_t n = kMinShards;
        while (n < kMaxShards && n * kShardInstances < instances) n <<= 1;
        sealed.resize(forcedShards_ ? forcedShards_ : n);
    }
    const size_t nShards = sealed.size();

    // Blocks amortise the atomic hand-out; reads inside a block are contiguous
    // so the packed sequence buffer is walked linearly.
    constexpr size_t kBlock = 1024;
    const size_t nBlocks = (nReads + kBlock - 1) / kBlock, moleculeBlocks = molecules ? (molecules->size() + kBlock - 1) / kBlock : 0;
    const size_t parts = nBlocks + moleculeBlocks + extraSeqs.size();
    const size_t nThreads = std::min(static_cast<size_t>(threads_), std::max<size_t>(1, parts));
    const size_t passes = std::min<size_t>(nShards, static_cast<size_t>(runs * sizeof(uint64_t) / runBudget_) + 1);
    size_t pass = 0, passFrom = 0, passTo = nShards;   // the shards of this pass over the reads

    std::atomic<bool> stop{false};
    std::atomic<uint64_t> totalKmers{0};
    std::atomic<size_t> nextBlock{0}, nextMolecules{0}, nextExtra{0}, nextShard{0};
    auto checkMemory = [&]() {
        if (memoryLimit_ > 0 && !stop.load(std::memory_order_relaxed)) {
            const long long rss = util::currentMemoryBytes();
            if (rss > 0 && rss > memoryLimit_) stop.store(true, std::memory_order_relaxed);
        }
        return !stop.load(std::memory_order_relaxed);
    };

    std::unique_ptr<ChunkArena> arena;
    std::vector<RunList> fromReads(nShards), fromMolecules(molecules ? nShards : 0), fromExtra(useExtra ? nShards : 0);
    std::vector<std::mutex> locks(nShards);
    std::vector<uint64_t> readsHist(readsOnlyHist ? kHistMax + 1 : 0, 0);
    std::mutex histMu;

    enum Source { kReads, kMolecules, kContigs };
    auto file = [&](Source source) {
        std::vector<RunList>& lists = source == kReads ? fromReads : source == kMolecules ? fromMolecules : fromExtra;
        std::vector<uint64_t> buf(nShards * kStageRuns);
        std::vector<uint8_t> fill(nShards, 0);
        uint64_t kmers = 0;
        auto flush = [&](size_t s) {
            if (fill[s] == 0) return;
            std::lock_guard<std::mutex> lock(locks[s]);
            lists[s].append(&buf[s * kStageRuns], fill[s], *arena);
            fill[s] = 0;
        };
        // The least of many hashes is not evenly spread, so it is mixed again to choose the shard.
        auto add = [&](uint64_t h, uint64_t pos, uint64_t n) {
            kmers += n;
            const size_t s = static_cast<size_t>((static_cast<unsigned __int128>(mix64(h)) * nShards) >> 64);
            if (s < passFrom || s >= passTo) return;
            buf[s * kStageRuns + fill[s]] = pos << kRunCountBits | n;
            if (++fill[s] == kStageRuns) flush(s);
        };
        RunCutter cutter(k);
        while (source == kReads) {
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
        while (source == kMolecules) {
            const size_t b = nextMolecules.fetch_add(1, std::memory_order_relaxed);
            if (b >= moleculeBlocks) break;
            if (!checkMemory()) return;
            const size_t end = std::min(molecules->size(), (b + 1) * kBlock);
            for (size_t r = b * kBlock; r < end; ++r) {
                const uint64_t at = moleculesAt + molecules->offsetOf(r);
                cutter.cut(molecules->length(r), [&](size_t p) { return packedBase(extraData.data(), at + p); },
                           [&](uint64_t h, size_t p, uint64_t n) { add(h, at + p, n); });
            }
        }
        while (source == kContigs) {
            const size_t i = nextExtra.fetch_add(1, std::memory_order_relaxed);
            if (i >= extraSeqs.size()) break;
            if (!checkMemory()) return;
            const std::string& seq = extraSeqs[i];
            cutter.cut(seq.size(), [&](size_t p) { return baseCode(seq[p]); },
                       [&](uint64_t h, size_t p, uint64_t n) { add(h, extraAt[i] + p, n); });
        }
        for (size_t s = 0; s < nShards; ++s) flush(s);
        if (pass == 0) totalKmers.fetch_add(kmers * (source == kContigs ? extraWeight : 1), std::memory_order_relaxed);
    };

    auto countShards = [&]() {
        ShardTable<W> table;
        const Hasher<W> hash;
        Roller<W> roll(k);
        std::vector<uint64_t> hist(readsHist.size(), 0);
        auto addRuns = [&](const RunList& list, const uint64_t* data, uint64_t firstPlace, uint32_t weight) {
            // The slot of a k-mer is fetched kDelay k-mers before it is needed, and the sequence of
            // a run a few runs ahead.
            constexpr size_t kDelay = 8;
            Key<W> key[kDelay];
            uint64_t h[kDelay], place[kDelay];
            size_t seen = 0;
            auto add = [&](uint64_t at) {
                const size_t j = seen++ % kDelay;
                if (seen > kDelay) table.add(key[j], h[j], weight, place[j]);
                key[j] = roll.canonical();
                h[j] = hash(key[j].w);
                place[j] = (firstPlace + at) << 1 | roll.otherStrand();
                table.prefetch(h[j]);
            };
            for (size_t c = 0; c < list.chunks.size(); ++c) {
                const uint64_t* runs = list.chunks[c];
                const size_t n = c + 1 == list.chunks.size() ? list.used : kChunkRuns;
                for (size_t i = 0; i < n; ++i) {
                    if (i + 6 < n) __builtin_prefetch(&data[runs[i + 6] >> (kRunCountBits + 5)]);
                    uint64_t pos = runs[i] >> kRunCountBits;
                    roll.load(data, pos);
                    add(pos);
                    for (uint64_t left = (runs[i] & kMaxRun) - 1; left; --left) {
                        roll.push(packedBase(data, pos + static_cast<uint64_t>(k)));
                        add(++pos);
                    }
                }
            }
            for (size_t j = seen > kDelay ? seen - kDelay : 0; j < seen; ++j) table.add(key[j % kDelay], h[j % kDelay], weight, place[j % kDelay]);
        };
        for (;;) {
            const size_t s = nextShard.fetch_add(1, std::memory_order_relaxed);
            if (s >= passTo || !checkMemory()) break;
            Sealed& out = sealed[s];
            table.begin();
            shards_->forEach(out, [&](const Kmer& x, uint32_t n, uint64_t place) {   // from an earlier count()
                Key<W> key;
                std::memcpy(key.w, x.w, sizeof(key.w));
                table.add(key, hash(key.w), n, place);
            });
            addRuns(fromReads[s], store.packedData(), 0, 1);
            if (molecules) addRuns(fromMolecules[s], extraData.data(), shards_->bases, 1);
            if (readsOnlyHist) table.forEach([&](const Counted<W>& c) { tally(hist, c.count); });
            if (useExtra) addRuns(fromExtra[s], extraData.data(), shards_->bases, extraWeight);
            if (table.size() == 0) continue;

            size_t repeated = 0;
            table.forEach([&](const Counted<W>& c) { repeated += c.count > 1; });
            Sealed done;
            done.keys = table.size();
            done.repeated = repeated;
            done.pages = Pages(done.keys * sizeof(uint64_t) + repeated * sizeof(uint32_t));
            uint64_t* many = done.pages.words();
            uint64_t* once = many + repeated;
            uint32_t* counts = done.counts();
            table.forEach([&](const Counted<W>& c) {
                *(c.count > 1 ? many : once)++ = W == 1 ? c.key.w[0] : c.place() << 24 | (hash(c.key.w) & 0xFFFFFF);
                if (c.count > 1) *counts++ = c.count;
            });
            out = std::move(done);
        }
        if (readsOnlyHist) {
            std::lock_guard<std::mutex> lock(histMu);
            for (size_t i = 0; i < hist.size(); ++i) readsHist[i] += hist[i];
        }
    };

    for (; pass < passes && !stop.load(); ++pass) {
        passFrom = nShards * pass / passes;
        passTo = nShards * (pass + 1) / passes;
        arena.reset(new ChunkArena());
        nextBlock = nextMolecules = nextExtra = 0;
        nextShard = passFrom;
        runThreads(nThreads, [&](size_t) { file(kReads); });
        if (molecules && !stop.load()) runThreads(nThreads, [&](size_t) { file(kMolecules); });
        if (useExtra && !stop.load()) runThreads(nThreads, [&](size_t) { file(kContigs); });
        if (!stop.load()) runThreads(std::min(static_cast<size_t>(threads_), passTo - passFrom), [&](size_t) { countShards(); });
        for (std::vector<RunList>* lists : {&fromReads, &fromMolecules, &fromExtra})
            for (size_t s = passFrom; s < passTo && s < lists->size(); ++s) (*lists)[s] = RunList();
    }
    arena.reset();
    molecules_ = SequenceStore();                      // counted, and their letters are kept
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
    // TESSERACT_PEAK_VALLEY: a shoulder only falls, a mode is climbed first. Below about 8 reads per word the
    // far side of the genome's own mode falls by more than a quarter per step (Poisson: lambda / (c + 1)), and the walk
    // below would run through the whole mode into the repeats.
    bool genuine = false;
    if (peak > 1 && env::on("TESSERACT_PEAK_VALLEY", false))
        for (size_t c = 1; c < peak && !genuine; ++c) genuine = histogram[c] < histogram[c + 1];
    if (!genuine && peak > 0 && peak < last) {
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

size_t KmerCounter::shardCount() const { return shards_->sealed.size(); }

void KmerCounter::forEachInShard(size_t s, const std::function<void(const Kmer&, uint32_t)>& fn) const {
    shards_->forEach(shards_->sealed[s], [&](const Kmer& x, uint32_t n, uint64_t) { fn(x, n); });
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

}  // namespace

uint32_t KmerCounter::countOf(const Kmer& key) const {
    Shards& sh = *shards_;
    if (sh.sealed.empty()) return 0;
    if (!sh.indexed.load(std::memory_order_acquire)) {
        std::lock_guard<std::mutex> lock(sh.indexMu);
        if (!sh.indexed.load(std::memory_order_relaxed)) {
            sh.index.resize(sh.sealed.size());
            std::atomic<size_t> next{0};
            runThreads(static_cast<size_t>(threads_), [&](size_t) {
                for (size_t s; (s = next.fetch_add(1)) < sh.sealed.size();) {
                    if (sh.sealed[s].keys == 0) continue;
                    ShardIndex& to = sh.index[s];
                    to.size(sh.sealed[s].keys);
                    size_t n = 0;
                    sh.forEach(sh.sealed[s], [&](const Kmer& x, uint32_t, uint64_t) {
                        size_t j = to.first(kmerHash(x));
                        while (to.at(j) != 0) j = to.next(j);
                        to.set(j, ++n);
                    });
                }
            });
            sh.indexed.store(true, std::memory_order_release);
        }
    }
    const size_t s = shardOf(key, k_, sh.sealed.size());
    const ShardIndex& in = sh.index[s];
    if (in.slots == 0) return 0;
    const Sealed& from = sh.sealed[s];
    const uint64_t h = kmerHash(key);
    for (size_t j = in.first(h), v; (v = in.at(j)) != 0; j = in.next(j)) {
        const uint64_t e = from.entry(v - 1);
        if (sh.words == 1 ? e == key.w[0] : ((e ^ h) & 0xFFFFFF) == 0 && sh.word(e) == key) return from.count(v - 1);
    }
    return 0;
}

void KmerCounter::extractSolid(uint32_t forcedCutoff, KmerTable& out) {
    std::vector<Sealed>& sealed = shards_->sealed;
    const size_t nThreads = std::min(static_cast<size_t>(threads_), sealed.size());
    std::vector<uint64_t> hist(kHistMax + 1, 0);
    {
        std::atomic<size_t> next{0};
        std::mutex histMu;
        secondlayer::parallel(nThreads, threads_, [&](size_t) {
            std::vector<uint64_t> own(hist.size(), 0);
            for (size_t s; (s = next.fetch_add(1)) < sealed.size();) {
                for (size_t i = 0; i < sealed[s].repeated; ++i) tally(own, sealed[s].count(i));
                own[1] += sealed[s].keys - sealed[s].repeated;
            }
            std::lock_guard<std::mutex> lock(histMu);
            for (size_t i = 0; i < hist.size(); ++i) hist[i] += own[i];
        });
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
        for (const Sealed& s : shards_->sealed) index += static_cast<long long>(ShardIndex::bytesFor(s.keys));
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
        weak = weakk::findWitnessed(*this, *weakReads_, k_, cutoff, threads_, weakMode_, ws, witnesses_);
        // The first count is the one of the uncorrected reads; without a join it says nothing.
        if (weakRates_.rawFalseShare <= 0 && ws.joins > 0) weakRates_.rawFalseShare = ws.falseShare;
        std::fprintf(stderr, "  k=%-3d [weak_kmer] mode=%d cutoff=%u vacant=%zu clean=%zu witnesses=%zu onto_tip=%zu "
                             "onto_occupied=%zu joins=%zu false_share=%.2e admit=%zu no_calibration=%zu "
                             "false_share_refused=%zu several_partners=%zu same_end=%zu several_sequences=%zu "
                             "weak_rival=%zu unsure_bases=%zu minority_read=%zu kmers=%zu error_rate=%.2e own_flank=%zu\n",
                     k_, weakMode_, cutoff, ws.vacantEnds, ws.cleanEnds, ws.witnesses, ws.landTip, ws.landOccupied,
                     ws.joins, ws.falseShare, ws.verdicts[0], ws.verdicts[1], ws.verdicts[2], ws.verdicts[3],
                     ws.verdicts[4], ws.verdicts[5], ws.verdicts[6], ws.verdicts[7], ws.verdicts[8], ws.kmersAdmitted, weakRates_.all, ws.ownFlank);
        weakStats_ = ws;
        if (weakMode_ != 1) weak.clear();
    }
    shards_->dropIndex();

    // The table takes the letters over, they are not copied: they stay where shards_->more says.
    if (byReference_ && shards_->words > 1) out.shape(k_, shards_->text, shards_->bases, std::move(shards_->extra), shards_->extraBases);
    else out.shape(k_);
    out.reserve((cutoff <= kHistMax ? solid : hist[kHistMax]) + weak.size());   // above kHistMax the histogram only knows a bound
    std::atomic<size_t> nextShard{0}, inserted{0};
    secondlayer::parallel(nThreads, threads_, [&](size_t) {
        struct Word { Kmer x; uint32_t count; uint64_t place; };
        std::vector<Word> batch;   // prefetched together, then inserted
        batch.reserve(32);
        size_t n = 0;
        auto insertBatch = [&]() {
            for (const Word& w : batch) out.putNew(w.x, w.count, w.place);
            n += batch.size();
            batch.clear();
        };
        for (size_t s; (s = nextShard.fetch_add(1)) < sealed.size();) {
            shards_->forEach(sealed[s], [&](const Kmer& key, uint32_t c, uint64_t place) {
                if (c < cutoff) return;
                out.prefetch(key);
                batch.push_back({key, c, place});
                if (batch.size() == 32) insertBatch();
            });
            // Released one shard at a time: the compact table and the counted shards
            // are never both fully resident.
            sealed[s] = Sealed();
        }
        insertBatch();
        inserted += n;
    });
    out.added(inserted);
    for (const weakk::Admitted& a : weak) out.put(a.key, a.count);
    shards_->sealed.clear();
    std::vector<uint64_t>().swap(shards_->extra);
    shards_->more = nullptr;
    shards_->extraBases = 0;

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
