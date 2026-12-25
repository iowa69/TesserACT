// Parallel k-mer counting.
//
// The reads are cut into runs of k-mers that share a minimizer, the runs are filed
// into shards, and each shard is counted on its own in a small table. Every
// distinct k-mer is kept, errors included, but in packed arrays: 8 bytes for one
// seen once at k <= 32. The solid (above-threshold) k-mers are then put into a
// single dense table that the graph builder queries, and the arrays are freed.
#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "kmer.h"
#include "seqio.h"
#include "weak_kmer.h"

namespace ts {

// Dense open-addressed table mapping k-mer -> count. A count of 0 marks an
// empty slot, so a k-mer must have a positive count to be stored.
class KmerTable {
public:
    KmerTable() = default;
    explicit KmerTable(size_t expectedEntries) { reserve(expectedEntries); }

    void reserve(size_t expectedEntries);

    // Inserts or overwrites. Not thread-safe.
    void put(Kmer key, uint32_t count);

    uint32_t get(Kmer key) const {
        if (mask_ == 0) return 0;
        size_t i = kmerHash(key) & mask_;
        while (true) {
            if (counts_[i] == 0) return 0;
            if (keys_[i] == key) return counts_[i];
            i = (i + 1) & mask_;
        }
    }

    bool contains(Kmer key) const { return get(key) != 0; }

    // Asks for the cache lines that get() or put() of this k-mer will touch.
    void prefetch(const Kmer& key) const {
        if (mask_ == 0) return;
        const size_t i = kmerHash(key) & mask_;
        __builtin_prefetch(&counts_[i], 1);
        __builtin_prefetch(&keys_[i], 1);
    }

    // Marks a k-mer as removed. Uses backward-shift deletion so lookups stay
    // correct without tombstones.
    void erase(Kmer key);

    size_t size() const { return size_; }
    size_t capacity() const { return mask_ ? mask_ + 1 : 0; }

    template <typename Fn>
    void forEach(Fn&& fn) const {
        if (counts_.empty()) return;   // mask_ == 0 is also the empty state
        for (size_t i = 0; i <= mask_; ++i) {
            if (counts_[i] != 0) fn(keys_[i], counts_[i]);
        }
    }

    void clear();

private:
    void growIfNeeded();

    std::vector<Kmer> keys_;
    std::vector<uint32_t> counts_;
    size_t mask_ = 0;
    size_t size_ = 0;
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
    // Number of shards (0 = from the size of the input). It never changes a count.
    void setShards(size_t n) { forcedShards_ = n; }
    // Declared here and defaulted in the .cpp so `Shards` may stay incomplete in
    // every other translation unit.
    ~KmerCounter();

    // Counts all k-mers in `store`. `extraSeqs` lets earlier assembly stages
    // feed contigs back in as additional evidence for the next k.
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
    // Count of one k-mer, 0 if it was never seen; between count() and the end of extractSolid(). The
    // first call builds an index of 7 to 14 bytes per distinct k-mer, freed by extractSolid().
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
    bool exceeded_ = false;
    bool wantReadsHistogram_ = false;
    const SequenceStore* weakReads_ = nullptr;
    int weakMode_ = 0;
    weakk::ErrorRates weakRates_;
};

}  // namespace ts
