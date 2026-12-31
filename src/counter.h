// Parallel k-mer counting.
//
// The reads are cut into runs of k-mers that share a minimizer, the runs are filed
// into shards, and each shard is counted on its own in a small table. Every
// distinct k-mer is kept, errors included, but in packed arrays: 8 bytes for one
// seen once. The solid (above-threshold) k-mers are then put into a
// single dense table that the graph builder queries, and the arrays are freed.
#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <new>
#include <string>
#include <utility>
#include <vector>

#include "kmer.h"
#include "seqio.h"
#include "weak_kmer.h"

namespace ts {
namespace save { struct Fields; }          // save_fields.h: writes the parts of a class to a save point and reads them back

// Zeroed memory that is not touched here: the system hands out a large one page by page to the thread that first writes to
// it, so a table is also cleared by all the threads that fill it.
template <class T>
class ZeroedArray {
public:
    ZeroedArray() = default;
    explicit ZeroedArray(size_t n) : p_(static_cast<T*>(std::calloc(n ? n : 1, sizeof(T)))), n_(n) { if (!p_) throw std::bad_alloc(); }
    ZeroedArray(const ZeroedArray& o) : ZeroedArray(o.n_) { std::copy(o.p_, o.p_ + n_, p_); }
    ZeroedArray& operator=(ZeroedArray o) noexcept { swap(o); return *this; }
    ~ZeroedArray() { std::free(p_); }
    void swap(ZeroedArray& o) noexcept { std::swap(p_, o.p_); std::swap(n_, o.n_); }
    size_t size() const { return n_; }
    bool empty() const { return n_ == 0; }
    T& operator[](size_t i) { return p_[i]; }
    const T& operator[](size_t i) const { return p_[i]; }

private:
    T* p_ = nullptr;
    size_t n_ = 0;
};

// Table of words and their counts: open addressing, the count and the word side by side in slots of equal size, so that a
// look-up touches one place in memory. A count of 0 marks an empty slot, so a word must have a positive count to be stored.
//
// A default table takes any word, four 64-bit words each. After shape(k) it holds words of k letters only, in as many 64-bit
// words as they need. By reference, a word is not stored at all: the slot says where it stands in the packed reads and holds
// 24 bits of its hash, which tell the places worth reading. A slot then takes 12 bytes whatever the length, and an answer is
// as exact as before, because the letters at that place are compared.
class KmerTable {
    friend struct save::Fields;
public:
    KmerTable() = default;
    explicit KmerTable(size_t expectedEntries) { reserve(expectedEntries); }

    // Empties the table, for words of k letters from now on.
    void shape(int k);
    // The same by reference: `bases` letters of `text`, two bits each, first letter lowest, as SequenceStore packs them, and
    // behind them `moreBases` of `more`, which the table keeps. The text must neither change nor go while the table is used.
    void shape(int k, const uint64_t* text, uint64_t bases, std::vector<uint64_t> more, uint64_t moreBases);

    void reserve(size_t expectedEntries);

    // Inserts or overwrites. Not thread-safe.
    void put(const Kmer& key, uint32_t count);
    // For several threads at once: a word that is not in the table and that nobody else puts in, after a reserve() that
    // holds them all; nothing may read meanwhile. Then added(), once, with their number. `place`, for a table by reference
    // only: where the word starts in the text << 1 | 1 if it is the other strand's.
    void putNew(const Kmer& key, uint32_t count, uint64_t place = 0) {
        const uint64_t h = hashOf(key);
        size_t i = slotFor(h);
        for (uint32_t none = 0; !__atomic_compare_exchange_n(cell(i), &none, count, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED); none = 0) i = after(i);
        write(cell(i), key, h, place);
    }
    void added(size_t n) { size_ += n; }

    uint32_t get(const Kmer& key) const {
        const size_t i = slotOf(key);
        return i < cap_ ? *cell(i) : 0;
    }
    bool contains(const Kmer& key) const { return slotOf(key) < cap_; }
    // Place of a key in the table, capacity() if it is not there: lets a caller mark keys with one bit each. Holds until the next put() or erase().
    size_t slotOf(const Kmer& key) const {
        if (size_ == 0) return cap_;
        const uint64_t h = hashOf(key);
        for (size_t i = slotFor(h);; i = after(i)) {
            const uint32_t* c = cell(i);
            if (*c == 0) return cap_;
            if (holds(c, key, h)) return i;
        }
    }
    // What stands at a place below capacity(); a count of 0 marks an empty one.
    uint32_t countAt(size_t place) const { return *cell(place); }
    Kmer keyAt(size_t place) const { return read(cell(place)); }

    // Asks for the cache line that get() or put() of this k-mer will touch.
    void prefetch(const Kmer& key) const { if (cap_) __builtin_prefetch(cell(slotFor(hashOf(key))), 1); }
    // The step after it, for who asks for several words at a time: the letters that the slot points to, in a table by reference.
    void prefetchWord(const Kmer& key) const {
        if (!byReference_ || size_ == 0) return;
        const uint64_t h = hashOf(key);
        size_t i = slotFor(h);
        while (*cell(i) != 0 && ((reference(cell(i)) ^ h) & kTag) != 0) i = after(i);
        if (*cell(i) == 0) return;
        uint64_t at = reference(cell(i)) >> 25;
        const uint64_t* const from = at < bases_ ? text_ : more_.data();
        if (at >= bases_) at -= bases_;
        __builtin_prefetch(&from[at >> 5]);
        __builtin_prefetch(&from[(at + static_cast<uint64_t>(k_) - 1) >> 5]);
    }

    // Asks for the letters of the word at a place, where they stand elsewhere: for a caller that goes through all places.
    void prefetchAt(size_t place) const {
        if (byReference_ && place < cap_ && countAt(place) != 0)
            if (const uint64_t at = reference(cell(place)) >> 25; at < bases_) __builtin_prefetch(&text_[at >> 5]);
    }

    // Marks a k-mer as removed. Uses backward-shift deletion so lookups stay
    // correct without tombstones.
    void erase(const Kmer& key);

    size_t size() const { return size_; }
    size_t capacity() const { return cap_; }
    size_t bytes() const { return cells_.size() * sizeof(uint32_t) + more_.capacity() * sizeof(uint64_t); }
    static size_t bytesFor(size_t entries, int k, bool byReference);   // of a table reserved for so many words

    template <typename Fn>
    void forEach(Fn&& fn) const {
        for (size_t i = 0; i < cap_; ++i) if (countAt(i) != 0) fn(keyAt(i), countAt(i));
    }

    void clear();

private:
    static constexpr uint64_t kTag = (uint64_t{1} << 24) - 1;
    uint32_t* cell(size_t i) { return &cells_[i * step_]; }
    const uint32_t* cell(size_t i) const { return &cells_[i * step_]; }
    size_t after(size_t i) const { return i + 1 == cap_ ? 0 : i + 1; }
    uint64_t hashOf(const Kmer& key) const {                  // kmerHash() of a word of this length
        uint64_t h = seed_;
        for (int i = words_ - 1; i >= 0; --i) h = mix64(key.w[i] ^ h);
        return h;
    }
    size_t slotFor(uint64_t h) const { return static_cast<size_t>((static_cast<unsigned __int128>(h) * cap_) >> 64); }
    static uint64_t reference(const uint32_t* c) { uint64_t r; std::memcpy(&r, c + 1, sizeof(r)); return r; }
    Kmer read(const uint32_t* c) const {
        if (byReference_) {
            const uint64_t r = reference(c) >> 24, at = r >> 1;
            return at < bases_ ? packedKmer(text_, at, k_, r & 1) : packedKmer(more_.data(), at - bases_, k_, r & 1);
        }
        Kmer x;
        std::memcpy(x.w, c + 1, static_cast<size_t>(words_) * sizeof(uint64_t));
        return x;
    }
    void write(uint32_t* c, const Kmer& key, uint64_t h, uint64_t place) const {
        const uint64_t r = place << 24 | (h & kTag);
        if (byReference_) std::memcpy(c + 1, &r, sizeof(r));
        else std::memcpy(c + 1, key.w, static_cast<size_t>(words_) * sizeof(uint64_t));
    }
    bool holds(const uint32_t* c, const Kmer& key, uint64_t h) const {
        if (byReference_) return ((reference(c) ^ h) & kTag) == 0 && read(c) == key;
        for (int i = 0; i < words_; ++i) {
            uint64_t w;
            std::memcpy(&w, c + 1 + 2 * i, sizeof(w));
            if (w != key.w[i]) return false;
        }
        return true;
    }
    void rehash(size_t newCapacity);
    uint64_t keep(const Kmer& key);                           // writes a word behind the text; its place

    ZeroedArray<uint32_t> cells_;
    size_t cap_ = 0, size_ = 0;
    size_t step_ = 1 + 2 * kKmerWords;                        // 32-bit words per slot
    int words_ = kKmerWords, k_ = 0;
    uint64_t seed_ = 0;                                       // the hash after the words that are zero at this length
    bool byReference_ = false;
    const uint64_t* text_ = nullptr;
    uint64_t bases_ = 0, moreBases_ = 0;
    std::vector<uint64_t> more_;
};

struct CountingStats {
    uint64_t totalKmers = 0;        // every k-mer instance observed
    uint64_t distinctKmers = 0;     // distinct before filtering
    uint64_t solidKmers = 0;        // distinct after the abundance cutoff
    uint32_t cutoff = 0;            // the threshold actually applied
    double peakCoverage = 0;        // coverage mode of solid k-mers
    double estimatedGenomeSize = 0;
    std::vector<uint64_t> histogram;   // count -> distinct k-mers with it
    std::vector<uint64_t> readsOnlyHistogram;   // the same before the carry-over was added (setReadsOnlyHistogram)
    // Coverage below which an edge is error-level, fitted from this rung's own histogram
    // rather than assumed as a fixed multiple of the mean. SPAdes fits one per rung and
    // its values move a long way across a ladder (7, 10, 4, 12, 2 on one library), which a
    // fixed multiple cannot track. 0 when the histogram is too poor to fit.
    double errorThreshold = 0;
};

class KmerCounter {
public:
    KmerCounter(int k, int threads);

    // Abort counting if resident memory exceeds this many bytes (0 = no limit).
    // Counting is where memory peaks, so this is the only place worth guarding.
    void setMemoryLimit(long long bytes) { memoryLimit_ = bytes; }
    bool exceededMemory() const { return exceeded_; }
    // graph-8: when set, count() with a carry-over keeps the histogram of the reads alone in
    // stats().readsOnlyHistogram (each shard counts its reads first, then the contigs).
    void setReadsOnlyHistogram(bool on) { wantReadsHistogram_ = on; }
    // Texts that the next count() counts as reads, beside its store: the words that only the whole molecule of a pair shows
    // (mate_words.h). Their letters are kept with those of the contigs: a word may stand nowhere else.
    void setMolecules(SequenceStore texts) { molecules_ = std::move(texts); }
    // The same molecules as witnesses for words below the cutoff (weak_kmer.h).
    void setWitnesses(const MateWords* molecules) { witnesses_ = molecules; }
    // Number of shards (0 = from the size of the input). It never changes a count.
    void setShards(size_t n) { forcedShards_ = n; }
    // Bytes for the runs of k-mers (counter.cpp) held at a time; where the reads need more, they are cut in several
    // passes, each for a part of the shards. It never changes a count.
    void setRunBudget(size_t bytes) { runBudget_ = bytes ? bytes : 1; }
    // extractSolid() then gives a table by reference (KmerTable): for a caller that leaves the reads as they are, and in
    // place, for as long as the table lives.
    void setTableByReference(bool on) { byReference_ = on; }
    // Declared here and defaulted in the .cpp so `Shards` may stay incomplete in
    // every other translation unit.
    ~KmerCounter();

    // Counts all k-mers in `store`. `extraSeqs` lets earlier assembly stages
    // feed contigs back in as additional evidence for the next k. The store must
    // stay as it is until extractSolid() is through.
    void count(const SequenceStore& store, const std::vector<std::string>& extraSeqs,
               uint32_t extraWeight);

    // Every counted k-mer, those seen once included; between count() and extractSolid().
    size_t shardCount() const;
    void forEachInShard(size_t s, const std::function<void(const Kmer&, uint32_t)>& fn) const;

    // Chooses an abundance cutoff from the count histogram and builds the
    // compact table of solid k-mers. Pass 0 for `forcedCutoff` to auto-detect.
    void extractSolid(uint32_t forcedCutoff, KmerTable& out);

    // Insert every k-mer of `seqs` into an already-extracted solid table, regardless of
    // how often -- or whether -- the reads observed it.
    //
    // This is the carry-over path, and it is deliberately NOT part of count(). Counting
    // the previous rung's contigs alongside the reads puts their k-mers into the same
    // abundance histogram that the cutoff is chosen from, so the carry-over both has to
    // clear a threshold and moves the threshold it has to clear. SPAdes keeps the two
    // apart -- previous-K contigs arrive as a TrustedContigs library on a separate stream,
    // with the comment "Has to be separate stream for not counting it in coverage", and
    // their k-mers enter the graph unconditionally. Since each rung's contigs are trusted
    // into the next, the effect is transitive: the final graph accumulates every rung's
    // resolved sequence.
    //
    // A k-mer already present keeps its measured count, so real coverage is never
    // overwritten. One the reads never produced enters at `floorCount` -- present, but
    // claiming no more depth than the threshold it was exempted from.
    size_t addTrusted(const std::vector<std::string>& seqs, KmerTable& out, uint32_t floorCount) const;

    const CountingStats& stats() const { return stats_; }

    // TESSERACT_WEAK_KMER (weak_kmer.h): when set, extractSolid() also admits the k-mers below the
    // cutoff that a read of `reads` witnesses between two vacant ends (mode 1), or only logs them
    // (mode 2). `rates` come from the count of the uncorrected reads; left at 0 they are measured here.
    void setWeakKmers(const SequenceStore* reads, int mode, const weakk::ErrorRates& rates) {
        weakReads_ = reads; weakMode_ = mode; weakRates_ = rates;
    }
    const weakk::ErrorRates& weakErrorRates() const { return weakRates_; }
    const weakk::Stats& weakStats() const { return weakStats_; }   // of the last extractSolid()
    // Count of one k-mer, 0 if it was never seen; between count() and the end of extractSolid(). The
    // first call builds an index of 3 to 7 bytes per distinct k-mer, freed by extractSolid().
    uint32_t countOf(const Kmer& canonicalKey) const;

    // Cutoff chosen by locating the error/signal valley in the histogram.
    static uint32_t chooseCutoff(const std::vector<uint64_t>& histogram, double& peakOut,
                                 double* errorThresholdOut = nullptr);

private:
    struct Shards;
    template <int W>
    void countWords(const SequenceStore& store, const std::vector<std::string>& extraSeqs, uint32_t extraWeight);

    int k_;
    int threads_;
    std::unique_ptr<Shards> shards_;
    CountingStats stats_;
    long long memoryLimit_ = 0;
    size_t forcedShards_ = 0;
    size_t runBudget_ = size_t{1} << 30;
    bool byReference_ = false;
    bool exceeded_ = false;
    bool wantReadsHistogram_ = false;
    SequenceStore molecules_;
    const MateWords* witnesses_ = nullptr;
    const SequenceStore* weakReads_ = nullptr;
    int weakMode_ = 0;
    weakk::ErrorRates weakRates_;
    weakk::Stats weakStats_;
};

}  // namespace ts
