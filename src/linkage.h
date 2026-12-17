// v1.8 WP-R part C: entry-to-exit linkage counted in the reads, and the pure decision rules that
// read it (misassembly_patterns.md section 11, R1, R2, R3, R5).
//
// A collapsed repeat core has several entries and several exits; the graph cannot say which
// entry goes with which exit, and the pair score of a join across it mixes the reads of every
// copy. What does say it is the number of templates (read pairs, or single reads) that carry a
// k-mer specific to the entry AND a k-mer specific to the exit:
//
//   PP  templates with the path's entry-specific and the path's exit-specific k-mer
//   PA  templates with the path's entry and a RIVAL exit
//   AP  templates with a RIVAL entry and the path's exit
//
// LinkageCounter counts these for a fixed, memory-bounded set of labelled k-mer windows. Collect
// the windows first (addWindow), then make ONE pass over the read store (count). A window is
// the stretch of an unitig's own sequence next to one of its ends, i.e. the bases that are not
// part of the (k-1) overlap with the node on the other side of the junction, so its k-mers
// belong to that unitig and to no neighbour. A k-mer claimed by two different labels is dropped.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "seqio.h"

namespace ts {

class LinkageCounter {
public:
    static constexpr int kWord = 31;                 // the anchoring word of the resolver
    static constexpr size_t kDefaultMaxKmers = 6000000;   // memory bound: about 6e6 x ~40 bytes

    explicit LinkageCounter(size_t maxKmers = kDefaultMaxKmers) : maxKmers_(maxKmers) {}

    // Registers the 31-mers of `seq` (either strand) under `label`. A k-mer already held by
    // another label becomes ambiguous and is ignored. Returns the number of k-mers taken; when
    // the bound is reached nothing more is taken and truncated() turns true.
    size_t addWindow(const std::string& seq, uint32_t label);

    // One pass over `reads`, `threads` workers. A template is a read pair (reads 2i, 2i+1 of the
    // paired part of the store) or a single read; it carries a label when at least
    // `minHits` of that label's k-mers occur in it (either read, either strand).
    void count(const SequenceStore& reads, int threads, int minHits = 2);

    // Templates carrying the label / both labels (order does not matter; 0 when unknown).
    uint32_t templates(uint32_t label) const;
    uint32_t together(uint32_t a, uint32_t b) const;

    // Resolver-9: k-mers a label still owns (after the memory bound and after k-mers shared with
    // another label were dropped). A label that owns fewer than kMinUsableKmers cannot carry the
    // `minHits` test, so its templates/together() read 0 for lack of evidence, not for lack of
    // linkage; callers must treat it as having no window.
    static constexpr size_t kMinUsableKmers = 8;
    size_t labelKmers(uint32_t label) const;
    bool usable(uint32_t label) const { return labelKmers(label) >= kMinUsableKmers; }

    size_t kmers() const { return table_.size(); }
    bool truncated() const { return truncated_; }
    bool counted() const { return counted_; }
    size_t templatesSeen() const { return templatesSeen_; }

private:
    static uint64_t pairKey(uint32_t a, uint32_t b) {
        return a < b ? (static_cast<uint64_t>(a) << 32) | b : (static_cast<uint64_t>(b) << 32) | a;
    }
    size_t maxKmers_;
    std::unordered_map<uint64_t, uint32_t> table_;   // canonical 31-mer -> label (kAmbiguous: dropped)
    std::unordered_map<uint32_t, uint32_t> single_;
    std::unordered_map<uint64_t, uint32_t> pair_;
    mutable std::unordered_map<uint32_t, size_t> labelKmers_;
    mutable bool labelKmersValid_ = false;
    bool truncated_ = false;
    bool counted_ = false;
    size_t templatesSeen_ = 0;
};

namespace linkage {

// ---- R2: entry-to-exit linkage required to cross a collapsed core ------------------------------

struct Library {
    double readLen = 0;      // r
    double i50 = 0;          // median insert (the fitted mean)
    double i95 = 0;          // upper insert quantile (mean + 1.645 sd)
};

enum class Verdict {
    Join,         // the linkage supports the path
    Veto,         // the linkage contradicts the path
    Unconfirmed,  // within reach of the library but not enough templates either way
    TooLong,      // L > i95 - 62: no template can link entry and exit
};

// The decision matrix of R2 for a stretch of length L between the last entry-specific and the
// first exit-specific k-mer (bases):
//   L <= i50            PP >= 3 and PP >= 3 x max(PA, AP) joins; min(PA,AP) >= 3 with
//                       PP <= max(1, 0.12 (PA + AP)) is a veto
//   i50 < L <= i95 - 62 PP >= 2 with PA = AP = 0 joins; PA + AP >= 3 with PP <= 1 is a veto
//   L > i95 - 62        TooLong
Verdict verdict(double L, uint32_t PP, uint32_t PA, uint32_t AP, const Library& lib);
const char* verdictName(Verdict v);

// ---- R1: a collapsed core defined by its own arms ----------------------------------------------

// `armDepths` are the depths of the live neighbours on one side of the core. True when at least
// two of them carry >= 0.25 x coreDepth each and all of them together are within
// [0.6, 1.4] x coreDepth.
bool armSideIsCore(const std::vector<double>& armDepths, double coreDepth);

// ---- R5: reads long enough to reach a distance -------------------------------------------------

// Number of reads (of a sample of lengths, sorted ascending) whose length >= distance + k.
size_t readsReaching(const std::vector<uint32_t>& sortedLengths, double distance, int k);
// True when the reads able to reach the two distances are within `factor` of each other.
bool equallyReachable(const std::vector<uint32_t>& sortedLengths, double distA, double distB, int k,
                      double factor = 2.0);

// ---- F4a: dominance of one read route over the rest --------------------------------------------

// Best count at least `ratio` x the runner-up (a lone route dominates when positive).
bool dominates(const std::vector<double>& counts, size_t best, double ratio);

// ---- R3: choosing among same-destination routes by linkage, then depth agreement ---------------

// `linked[i]` templates linking the entry arm to route i's distinguishing arm; `armDepth[i]` the
// depth of that arm; `entryDepth` the entry's depth. Returns the chosen route, or -1 when
// neither the linked arm (>= 3 and >= 3 x the rival) nor depth agreement (the rival's
// |ln(d/entry)| at least 3 x the chosen one's, floored at 0.05) decides; `byLinkage` says which.
int chooseLinkedRoute(const std::vector<uint32_t>& linked, const std::vector<double>& armDepth,
                      double entryDepth, bool* byLinkage = nullptr);

}  // namespace linkage
}  // namespace ts
