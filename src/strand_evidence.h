// Strand-aware read evidence for CANDIDATE unitigs (v1.8 self-calibration, package SC).
//
// WHAT IT COUNTS. For a unitig that a simplification rule is about to judge (a bubble arm, a tip, a
// connector), how many of the reads that cover its k-mers cover them forwards and how many
// backwards, with "forwards" meaning: in the same spelling as the unitig as it is traversed by the
// rule. A real stretch of genome is sequenced from both strands, so its reads split about evenly;
// a systematic sequencing error (a motif-specific miscall) is read on one strand only.
//
// HOW (memory bounded, one pass). A Table holds, per CANONICAL k-mer, two counters: reads whose
// forward k-mer IS the canonical spelling ("same") and reads that carry its reverse complement
// ("opp"). Nothing about orientation is fixed when the table is built. It is applied at verdict
// time, to the k-mers as the unitig being judged spells them (`isCanonical` on the k-mer in that
// unitig's own spelling), so a unitig that was merged from parts facing opposite ways is counted
// correctly: the orientation of a part is whatever the merged sequence says, not what an arm
// looked like when the query set was made.
//
// The query set is every k-mer of the graph as it stands at the start of a rung, thinned by a
// hash filter (keep a k-mer iff the low `shift` bits of its hash are zero) so that it never
// exceeds `cap` entries. Keys are the exact canonical k-mers, never a hash. The table is filled
// once per rung by one multithreaded pass over the read store, and since every k-mer of every
// later unitig of the rung is a k-mer of that first graph (simplification removes sequence and
// joins unitigs, it creates none), arms that appear after merges are covered too.
//
// WHICH READS. Paired reads only (the store lays single-end libraries above pairedReads()): a merged read
// takes R1's orientation, so an error in its R2-derived half would read as balanced.
//
// WHICH BASES. The reads of the engine's own store: corrected reads when the correction stage ran
// (the default), original reads otherwise. The graph's k-mer counts were made from this very store,
// so the strand counts and the coverage the rules compare are measurements of the same bases.
// Original bases are retained only with quality consensus or TESSERACT_GAPFILL_ORIGINAL (about
// +0.44 GB on E. coli library 2, defaults.h), and the corrector changes 0.1 % of its bases, so the
// decision here is: use the store as it is, and say so in the report ("bases=corrected|original").
#pragma once

#include <atomic>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "kmer.h"

namespace ts {

class UnitigGraph;
class SequenceStore;

namespace strand {

// Counts for one candidate, as a sum over the table's sampled k-mers of the candidate.
struct ArmEvidence {
    uint64_t fwd = 0;                 // reads reading the k-mers in the candidate's own spelling
    uint64_t rev = 0;                 // reads reading them reverse-complemented
    uint64_t blockMinor = 0;          // sum over blocks of 32 consecutive k-mers of min(fwd, rev) of the block
    std::vector<uint32_t> totals;     // fwd + rev of each sampled k-mer that was seen at least once
    uint32_t unseen = 0;              // sampled k-mers with no read at all (carried contigs, k-mers of masked reads)
    // Debug only (TESSERACT_SELFCAL_DUMP): when set, evidence() appends each block's (fwd, rev) here. Never read by a decision.
    std::vector<std::pair<uint64_t, uint64_t>>* blocks = nullptr;

    uint32_t sampled() const { return static_cast<uint32_t>(totals.size()); }
    // Median over the sampled k-mers of the read count: the number of reads that stand for the arm.
    double medianCount() const;
    // The share of the reads that are on the minor strand: blockMinor / (fwd + rev); 0.5 when nothing
    // was seen. The minor strand is decided per block of 32 consecutive k-mers (one read length of
    // overlap-correlated k-mers), not per arm, so an arm merged from parts that face opposite ways (a
    // one-strand error run in each, read in opposite directions of the spelling) is still one-strand.
    double minorShare() const;
    void merge(const ArmEvidence& o);
};

class Table {
public:
    // Smallest shift such that totalKmers / 2^shift <= cap.
    static int chooseShift(uint64_t totalKmers, uint64_t cap);

    void init(int k, int shift, uint64_t expectedEntries);
    // Inserts every sampled canonical k-mer of the live unitigs. Single-threaded; init() first.
    void addGraph(const UnitigGraph& g);
    void addSequence(const std::string& seq);      // tests, and hand-made query sets
    // One pass over every read of the store (both mates, as sequenced). `threads` workers.
    // Counts the first `limit` reads of the store (the selfcal rung passes pairedReads(): merged and single-end
    // reads, stored above them, are not strand evidence).
    void countStore(const SequenceStore& reads, int threads, size_t limit = static_cast<size_t>(-1));
    // One read given as ACGT text; thread-safe. Characters outside ACGT restart the window.
    void countRead(const char* s, size_t n);
    // Adds the k-mers of `seq`, read in this spelling, to `out`.
    void evidence(const std::string& seq, ArmEvidence& out) const;

    int k() const { return k_; }
    int shift() const { return shift_; }
    uint64_t entries() const { return entries_; }
    size_t bytes() const;
    uint64_t readsScanned() const { return reads_.load(); }
    uint64_t kmersHit() const { return hits_.load(); }
    bool empty() const { return entries_ == 0; }

private:
    bool sampled(uint64_t h) const { return (h & mask_) == 0; }
    int64_t find(const Kmer& canon, uint64_t h) const;
    void insert(const Kmer& canon, uint64_t h);

    int k_ = 0;
    int shift_ = 0;
    uint64_t mask_ = 0;
    uint64_t slotMask_ = 0;
    uint64_t entries_ = 0;
    std::vector<Kmer> keys_;
    std::vector<uint8_t> used_;
    std::unique_ptr<std::atomic<uint32_t>[]> same_;
    std::unique_ptr<std::atomic<uint32_t>[]> opp_;
    std::atomic<uint64_t> reads_{0};
    std::atomic<uint64_t> hits_{0};
};

}  // namespace strand
}  // namespace ts
