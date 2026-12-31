#include "gapfill.h"
#include "worker_pool.h"
#include "envflags.h"
#include "defaults.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <mutex>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "dm_audit.h"
#include "emit_fixflags.h"
#include "fill_check.h"
#include "gapfill_copy.h"
#include "gapfill_thread.h"
#include "kmer.h"
#include "ledger.h"
#include "perhaps.h"
#include "second_layer_parallel.h"
#include "util.h"
#include "v18_flags.h"
#include "weak_kmer.h"
#include "steady_sort.h"

namespace ts {

namespace {

// A gap needs at least this much sequence on both sides to be worked on: the
// flank is what recruits the reads and anchors the walk.
constexpr uint32_t kMinFlank = 40;

// Search limits. A gap is a small, local problem -- if it does not fall out
// within this budget the answer would not be trustworthy anyway.
constexpr int kMaxExpansions = 200000;
constexpr size_t kMaxSolutions = 24;  // enough to tell "one clear way" from "many"
// How far past the estimated gap to look. The estimate comes from a fragment
// model whose spread is tens of bases and whose mean is pulled around by the
// chimeric pairs in any real library, so it is a hint about the order of
// magnitude, not a length.
constexpr int kSlackBases = 900;
constexpr uint16_t kCountCeil = 60000;

// A gap this long was estimated from the fragment model with little to go on;
// closing it from 150 bp reads is not something to trust.
constexpr uint32_t kMaxGapLen = 3000;

// A flank that pulls in more reads than a few hundred x of local depth is not
// a flank, it is a repeat.
constexpr size_t kMaxRecruits = 40000;

// How far the best path must outrun the runner-up on its weakest step
// before it is written as sequence rather than left as Ns.
constexpr double kDominanceRatio = 3.0;

constexpr uint32_t kAmbiguousGap = UINT32_MAX;

// fix 11 back-off limits: moved anchors tried per side, and the expansion budget all back-off
// ladders of one gap may spend together (the release ladder alone may spend 3 budgets).
constexpr size_t kBackoffCandidatesPerSide = 8;
constexpr long long kBackoffExpansionBudget = 8LL * kMaxExpansions;

struct Gap {
    uint32_t contig = 0;
    uint32_t start = 0;    // first N
    uint32_t len = 0;      // number of Ns
};

// Encoded 2-bit sequence of one recruited read, so the per-gap reassembly does
// not have to go back through the store's ambiguity bitmap for every k-mer.
struct Local {
    std::unordered_map<Kmer, uint16_t, KmerHasher> counts;

    uint16_t at(const Kmer& km, int k) const {
        auto it = counts.find(canonical(km, k));
        return it == counts.end() ? 0 : it->second;
    }
};

// One way through the gap, with the evidence behind its weakest step.
struct Solution {
    std::string seq;
    uint16_t weakest = 0;   // smallest k-mer count anywhere along the path
};

// Depth-first walk from the left anchor towards the right one, appending one
// base at a time. Every distinct way through is collected rather than the
// first, because a gap almost always sits where the graph was hard, and which
// of two candidate paths is real is a question about their coverage -- not
// about which the search happened to reach first.
struct Walker {
    const Local& local;
    int k;
    Kmer target;
    uint32_t minLen;
    uint32_t maxLen;
    uint16_t minCount;
    int expansions = 0;
    std::vector<Solution> solutions;
    // fix 9: set when the expansion budget stopped the search while some branch was still
    // unexplored. The walk returns at exactly the release points; this only records it.
    bool truncated = false;

    // One base of the path being tried: its continuations, and which of them is being followed.
    // The path lies in a vector, not on the stack of the thread. A level of a function that calls
    // itself took 416 bytes, and a thread has 512 KiB on a Mac: a gap of 1,300 bases ended the run.
    struct Cand { int base; uint16_t count; };
    struct Level {
        Kmer cur;
        Cand cands[4];
        int nc = 0;
        int i = 0;
        uint16_t weakest = 0;
        bool below = false;   // cands[i] is the last base of `out`, and what follows it has been tried
    };
    std::vector<Level> levels{};

    void enter(const Kmer& cur, uint16_t weakest) {
        if (solutions.size() >= kMaxSolutions) return;
        if (expansions > kMaxExpansions) { truncated = true; return; }
        ++expansions;

        // Candidate next bases, strongest first: a real continuation is
        // normally the deepest one, so the best answer is found early and the
        // rest of the search only has to weigh what else could fit.
        Level l;
        l.cur = cur;
        l.weakest = weakest;
        for (int b = 0; b < 4; ++b) {
            const uint16_t c = local.at(pushBack(cur, b, k), k);
            if (c >= minCount) l.cands[l.nc++] = {b, c};
        }
        // Insertion sort by hand: with at most four candidates std::sort's
        // threshold machinery costs more than the sort, and it makes GCC's
        // bounds analysis complain about a fixed array it cannot overrun.
        for (int i = 1; i < l.nc; ++i) {
            const Cand key = l.cands[i];
            int j = i - 1;
            while (j >= 0 && l.cands[j].count < key.count) { l.cands[j + 1] = l.cands[j]; --j; }
            l.cands[j + 1] = key;
        }
        levels.push_back(l);
    }

    void walk(const Kmer& seed, std::string& out, uint16_t weakest) {
        levels.clear();
        enter(seed, weakest);
        while (!levels.empty()) {
            Level& l = levels.back();
            if (l.below) {
                l.below = false;
                out.pop_back();
                if (solutions.size() >= kMaxSolutions) { levels.pop_back(); continue; }
                if (expansions > kMaxExpansions) {
                    if (l.i + 1 < l.nc) truncated = true;
                    levels.pop_back();
                    continue;
                }
                ++l.i;
            }
            if (l.i >= l.nc) { levels.pop_back(); continue; }
            const Kmer nxt = pushBack(l.cur, l.cands[l.i].base, k);
            const uint16_t w = std::min(l.weakest, l.cands[l.i].count);
            out.push_back(codeBase(l.cands[l.i].base));
            // `minLen` is k: the walk has to have written the whole target
            // k-mer itself before the prefix in front of it is the gap. A
            // shorter hit would mean the target overlaps the left flank, which
            // is a claim about the join, not about the gap, and is not this
            // stage's to make.
            if (nxt == target && out.size() >= minLen) {
                // The target k-mer is the first k-mer of the right flank, so
                // the bases that fill the gap are everything before it.
                solutions.push_back({out.substr(0, out.size() - static_cast<size_t>(k)), w});
                out.pop_back();
                if (solutions.size() >= kMaxSolutions) { levels.pop_back(); continue; }
                ++l.i;
                continue;
            }
            l.below = true;
            if (out.size() < maxLen) enter(nxt, w);   // `l` is not valid after this
        }
    }
};

// Outcome of one floor ladder between one pair of anchors.
struct LadderResult {
    bool closed = false;
    size_t solutions = 0;       // of the deciding search (the last one run)
    int expansions = 0;         // of the deciding search
    long long totalExpansions = 0;
    bool truncated = false;     // deciding search stopped at the budget with work left
    bool capped = false;        // deciding search stopped at kMaxSolutions
    bool refusedTruncated = false;  // would have closed; withheld by the strict flag
    // M10 (ledger-only; no decision reads these): the deciding search's floor, the weakest
    // k-mer count on its best path and on the runner-up, and what decided.
    uint16_t floor = 0, bestWeakest = 0, runnerUpWeakest = 0;
    const char* why = "no_path";
};

// A closure after back-off replaces flank bases as well as Ns; two such closures a few
// dozen bases apart could claim the same bases.
struct Replacement {
    uint32_t contig = 0;
    uint32_t start = 0;
    uint32_t len = 0;
    bool backedOff = false;
    bool closed = false;
};

// Walking each contig left to right, a closure's replaced stretch must end at or before
// the next closure's seed k-mer starts -- which also keeps the next stretch clear of this
// closure's target k-mer, the two conditions being the same inequality. Release closures
// always pass (their anchors hold no N, so a seed never starts inside the Ns before it);
// where a clash involves a back-off closure, the back-off closure is dropped.
size_t cancelBackoffClashes(std::vector<Replacement>& reps, int k) {
    size_t cancelled = 0;
    size_t prev = SIZE_MAX;
    for (size_t gi = 0; gi < reps.size(); ++gi) {
        Replacement& c = reps[gi];
        if (!c.closed) continue;
        if (prev != SIZE_MAX && reps[prev].contig == c.contig &&
            static_cast<uint64_t>(c.start) <
                static_cast<uint64_t>(reps[prev].start) + reps[prev].len + static_cast<uint64_t>(k)) {
            if (c.backedOff) { c.closed = false; ++cancelled; continue; }
            if (reps[prev].backedOff) { reps[prev].closed = false; ++cancelled; }
        }
        prev = gi;
    }
    return cancelled;
}

}  // namespace

size_t cancelBackoffClashes(std::vector<GapClosure>& closures, int k) {
    std::vector<Replacement> reps(closures.size());
    for (size_t i = 0; i < closures.size(); ++i) {
        reps[i].contig = closures[i].contig;
        reps[i].start = closures[i].repStart;
        reps[i].len = closures[i].repLen;
        reps[i].backedOff = closures[i].backedOff;
        reps[i].closed = closures[i].closed;
    }
    const size_t cancelled = cancelBackoffClashes(reps, k);
    for (size_t i = 0; i < closures.size(); ++i) closures[i].closed = reps[i].closed;
    return cancelled;
}

std::vector<uint8_t> readsWithInputAmbiguity(const SequenceStore& reads, int threads) {
    std::vector<uint8_t> out(reads.size(), 0);
    if (threads <= 0) threads = 1;
    auto worker = [&](int tid) {
        for (size_t r = static_cast<size_t>(tid); r < reads.size(); r += static_cast<size_t>(threads)) {
            const uint32_t len = reads.length(r);
            for (uint32_t p = 0; p < len; ++p) {
                if (reads.baseAt(r, p) < 0) { out[r] = 1; break; }
            }
        }
    };
    WorkerPool pool;
    pool.reserve(static_cast<size_t>(threads));
    for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
    for (auto& th : pool) th.join();
    return out;
}

GapFillStats gapFillIdleStats() {
    GapFillStats s;
    s.strictBudget = emitfix::enabled(emitfix::kGapfillStrict);
    s.backoff = emitfix::backoffBases();
    s.skipInputN = emitfix::enabled(emitfix::kGapfillSkipInputN);
    return s;
}

void logGapFillCounters(const GapFillStats& s) {
    std::fprintf(stderr,
                 "[gapfill-budget] strict=%d truncated=%zu truncAccepted=%zu truncRefused=%zu "
                 "capped=%zu cappedAccepted=%zu searches=%zu\n",
                 s.strictBudget ? 1 : 0, s.gapsTruncated, s.gapsTruncatedAccepted,
                 s.gapsTruncatedRefused, s.gapsCapped, s.gapsCappedAccepted, s.searches);
    std::fprintf(stderr,
                 "[gapfill-backoff] B=%d seedBelowFloor=%zu targetBelowFloor=%zu seedBackedOff=%zu "
                 "targetBackedOff=%zu attempts=%zu closedAfterBackoff=%zu trimmedBp=%zu cancelled=%zu\n",
                 s.backoff, s.seedBelowFloor, s.targetBelowFloor, s.seedBackedOff, s.targetBackedOff,
                 s.backoffAttempts, s.closedAfterBackoff, s.trimmedBp, s.backoffCancelled);
    std::fprintf(stderr,
                 "[gapfill-inputn] enabled=%d provenance=%d reads_input_n=%zu recruited_input_n=%zu "
                 "kmers_skipped_input_n=%zu\n",
                 s.skipInputN ? 1 : 0, s.inputNProvenance ? 1 : 0, s.readsInputN, s.recruitedInputN,
                 s.kmersSkippedInputN);
    if (s.skipInputN && !s.inputNProvenance) {
        std::fprintf(stderr, "[gapfill-inputn] WARNING: %s is on but no input-N provenance was "
                             "supplied; reads were read as in release\n", emitfix::kGapfillSkipInputN);
    }
}

GapFillStats closeGaps(std::vector<std::string>& contigs, const SequenceStore& reads,
                       int threads, int k, int flank,
                       const std::vector<uint8_t>* inputAmbiguousReads) {
    return closeGaps(contigs, reads, threads, k, flank, inputAmbiguousReads, nullptr, nullptr);
}

GapFillStats closeGaps(std::vector<std::string>& contigs, const SequenceStore& reads,
                       int threads, int k, int flank,
                       const std::vector<uint8_t>* inputAmbiguousReads,
                       const std::vector<uint8_t>* allow, size_t* blocked) {
    return closeGaps(contigs, reads, threads, k, flank, inputAmbiguousReads, allow, blocked, nullptr);
}

GapFillStats closeGaps(std::vector<std::string>& contigs, const SequenceStore& reads,
                       int threads, int k, int flank,
                       const std::vector<uint8_t>* inputAmbiguousReads,
                       const std::vector<uint8_t>* allow, size_t* blocked,
                       const GapFillThreadContext* threadCtx,
                       const fillcheck::Context* check) {
    if (blocked) *blocked = 0;
    GapFillStats stats;
    util::Timer timer;
    // Fix switches, read per call (never cached): see emit_fixflags.h.
    const bool strictBudget = emitfix::enabled(emitfix::kGapfillStrict);
    const int backoff = emitfix::backoffBases();
    // v1.8 (WP-R), read per call, all default off.
    // D1 (TESSERACT_GAPFILL_LOCAL_FLOOR): the abundance floor of the local graph is
    // max(2, 0.12 x local depth) without the release cap at 12. The cap makes the floor an
    // absolute 12 on every pool deeper than 100x, which is where the pool also holds the most
    // reads of other repeat copies (E. coli libraries 1/2 run at 100-600x in their GC-rich regions).
    const bool localFloor = v18::resolverRules().gapfillLocalFloor;
    // TESSERACT_GAPFILL_PROVE_TRUNCATED (regression review, K. pneumoniae library 2): fix 9
    // withholds every closure whose search ran out of budget, because "one path" and
    // "dominates the rest" are unproven on a prefix of the paths. Most of that budget is spent
    // on paths the dominance rule would discard anyway. With the flag such a closure gets one
    // more search at the dominance floor -- floor(best weakest / kDominanceRatio) + 1 -- which
    // can only omit paths the best path dominates; when THAT search finishes (no budget stop,
    // no solution cap) and still gives one path or a dominant one, the closure is proven under
    // the unchanged rule and is taken. Otherwise it stays withheld. Only meaningful with fix 9 on.
    const bool proveTruncated = env::on("TESSERACT_GAPFILL_PROVE_TRUNCATED", false);
    // R2 (src/gapfill_thread.h), read per call, both default 0.
    // GT (TESSERACT_GAPFILL_THREAD_WORD; 1 = decide, 2 = audit): a gap the release ladder left
    // as "ambiguous_paths" or "truncated_search_strict_budget" is searched again with the
    // read-thread admission test. DC (TESSERACT_GAPFILL_DOMINANCE_CAL; audit at any non-zero
    // value): the library-calibrated dominance decision is logged next to the release's.
    // Both run after every release decision is made, and only GT = 1 changes a gap.
    const int threadMode = static_cast<int>(env::integer("TESSERACT_GAPFILL_THREAD_WORD", 0));
    const bool domCal = env::integer("TESSERACT_GAPFILL_DOMINANCE_CAL", 0) != 0;
    std::atomic<size_t> nProofTried{0}, nProofClosed{0};
    // M10: the join ledger (report-only). One record per gap, written in gap order after the
    // parallel section so the rows do not depend on scheduling.
    const bool ledgerOn = ledger::enabled();
    struct GapAudit {
        const char* why = nullptr;
        uint16_t floor = 0, bestWeakest = 0, runnerUpWeakest = 0;
        size_t solutions = 0, reads = 0;
        int expansions = 0;
    };
    std::vector<GapAudit> gapAudit;
    // fix 11 also for gaps nothing spanned although both anchors clear the floor. On thin
    // libraries the seed is usually the last k bases of a contig that runs 1-2 bases into an
    // error stub: the stub k-mer is spelled by the 2-3 reads that carry the error, so it is not
    // "low", yet no walk from it reaches the target. Measured on an Acinetobacter library (17x): seed counts
    // 2-4 against target counts 5-37 at the open gaps. Default off; every gap fix 11 already
    // handles, and every release closure, is unchanged.
    const bool backoffUnspanned = defaults::gapfillBackoffUnspanned();   // opt-in (src/defaults.h)
    std::atomic<size_t> nUnspannedTried{0}, nUnspannedClosed{0};
    // A last floor of 1, tried only when floors {minCount,3,2} found NO path (never after an
    // ambiguous result: a lower floor can only add paths). On thin libraries the junction a
    // dropout leaves is often crossed by one read only: on an Acinetobacter library (17x), 18 of the 21 gaps
    // still open after the stub-tolerant closer had a 21-mer minimum count of exactly 1 across
    // the junction -- unreachable at any floor >= 2, while SPAdes, which keeps count-1 k-mers of
    // corrected reads, crosses them. Accepted only as the single path, from an untruncated
    // search, and no longer than one read can vouch for (kFloor1MaxFill). Default off.
    const bool floor1 = defaults::gapfillFloor1();   // opt-in (src/defaults.h)
    const bool multiK = defaults::gapfillMultiK();   // opt-in (src/defaults.h)
    const bool overlapJoin = defaults::gapfillOverlap();   // opt-in (src/defaults.h)
    // TESSERACT_GAPFILL_ORIGINAL: the floor-1 vote and locus check (and so every retry closure)
    // read the bases as sequenced instead of as corrected. On thin libraries the corrector can
    // rewrite a read of this locus to a paralog's spelling, and a fill spelled from the paralog then
    // finds the corrected reads agreeing with it (an 8x Acinetobacter library, one contig, and the 4 retry fills the
    // corrected-read checks passed there). Bases below kOriginalMinQ count as unknown.
    const bool originalEvidence = defaults::gapfillOriginal() && reads.hasOriginalQualities();
    constexpr int kOriginalMinQ = 10;
    constexpr size_t kOvlMin = 20;
    constexpr size_t kOvlExactBelow = 40;   // overlaps shorter than this must match exactly
    constexpr int kOvlBand = 3;
    constexpr size_t kOvlPerEdit = 40;
    constexpr int kOvlUnique = 3;
    constexpr int kOvlVoteK = 21;
    std::atomic<size_t> nOvlTried{0}, nOvlJoined{0}, nOvlAmbiguous{0}, nOvlTie{0}, nOvlEdits{0};
    std::atomic<size_t> nMultiKTried{0}, nMultiKClosed{0}, nMultiKVetoed{0};
    constexpr size_t kFloor1MaxFill = 150;
    // The single floor-1 path is the spelling of the one read that crosses the hole, so a
    // sequencing error in that read becomes a wrong base in the contig (on 19 isolates at
    // 8-20x the unvoted fill wrote bases the remapped reads unanimously contradict at 4 sites,
    // with read-absent 21-mers at 7 joins SPAdes spells differently). The reads either side of
    // the hole still cover most written bases. Each written base is checked with
    // kFloor1VoteK-mers of the same recruited reads: if another base at that position is seen
    // in >= 2 reads and more often than the fill's own, the fill is withheld and the gap stays
    // open. Short k because the flanking reads overlap the hole by less than the walk's k.
    constexpr int kFloor1VoteK = 17;
    // The vote cannot see a read from another copy of the sequence. A flank 31-mer the copies
    // share recruits the other copy's reads, and where this locus is thin they can be the only
    // reads across the hole: on an 8x Acinetobacter library a fill spelled a paralog's three SNPs within
    // 20 bases, backed by three of its read pairs against one read from this locus. Those
    // reads disagree with this locus' flanks, though. Each recruited read is placed on the
    // contig around the fill (kFloor1CtxFlank bases past either anchor) by its unique
    // kFloor1PlaceK-mers; it speaks for this locus when it overlaps those outer flanks by at
    // least kFloor1MinFlankOverlap bases with at most kFloor1FlankMismatch mismatches there.
    // Every base of the anchors and the fill must then be spelled by such a read, and no other
    // base may be seen in >= 2 of their fragments and more often than the path's own. The
    // anchors are checked too: in that 8x case the paralog's bases sat in the seed
    // k-mer, a dead-end tip the graph had already followed into the other copy, and the fill
    // written from it was clean. Refused there, the fix 11 back-off can still step past the tip.
    // Two refinements, both from fills that check refused although every base was right:
    //  - A read whose whole placement disagrees with the context at more than
    //    max(kFloor1NoisyMismatch, kFloor1NoisyFraction of its overlap) bases is a degraded
    //    tail, not evidence: on a third Acinetobacter library two such reads (11-15 mismatches each, both matching
    //    the flanks exactly) outvoted the one clean read at a base SPAdes and every raw read
    //    agree on. It no longer votes either way.
    //  - Across a long fill no read reaches 20 bases into an outer flank from the middle (a
    //    135-base fill left five bases with no anchored read). A read that is not anchored but
    //    matches the context almost exactly (>= kFloor1CleanOverlap bases, <= kFloor1CleanMismatch
    //    mismatches) may spell such a base. It never votes against anchored reads: on an 8x library
    //    one clean but unanchored read would otherwise have cancelled the two anchored reads
    //    that outvote a fill whose 21-mers no raw read contains.
    constexpr size_t kFloor1CtxFlank = 150;
    constexpr int kFloor1PlaceK = 21;
    constexpr size_t kFloor1MinFlankOverlap = 20;
    constexpr int kFloor1FlankMismatch = 2;
    constexpr int kFloor1NoisyMismatch = 3;
    constexpr double kFloor1NoisyFraction = 0.04;
    constexpr size_t kFloor1CleanOverlap = 60;
    constexpr int kFloor1CleanMismatch = 1;
    std::atomic<size_t> nFloor1Tried{0}, nFloor1Closed{0}, nFloor1Vetoed{0}, nFloor1Unthreaded{0};
    const bool skipInputN = emitfix::enabled(emitfix::kGapfillSkipInputN);
    stats.strictBudget = strictBudget;
    stats.backoff = backoff;
    stats.skipInputN = skipInputN;
    const bool provenance = inputAmbiguousReads != nullptr && inputAmbiguousReads->size() == reads.size();
    stats.inputNProvenance = provenance;
    // fix 27: only a read that carried a non-ACGT base in the input is read with its ambiguous
    // positions skipped. Every other read keeps the release raw read-through of correction
    // masks, which is what this stage relies on at coverage dropouts.
    const bool useInputN = skipInputN && provenance;
    if (useInputN) {
        for (uint8_t v : *inputAmbiguousReads) stats.readsInputN += v ? 1 : 0;
    }
    auto hadInputN = [&](size_t r) { return useInputN && (*inputAmbiguousReads)[r] != 0; };

    if (contigs.empty() || reads.size() == 0) return stats;
    if (threads <= 0) threads = 1;
    k = std::max(19, std::min(k, 31));
    if (flank < static_cast<int>(kMinFlank)) flank = static_cast<int>(kMinFlank);

    // ---- 1. locate the gaps ---------------------------------------------
    std::vector<Gap> gaps;
    std::vector<size_t> runOf;   // the N-run each gap is, counted over all runs (fill_check.h)
    for (uint32_t c = 0; c < contigs.size(); ++c) {
        const std::string& s = contigs[c];
        uint32_t i = 0;
        while (i < s.size()) {
            if (s[i] != 'N') { ++i; continue; }
            uint32_t j = i;
            while (j < s.size() && s[j] == 'N') ++j;
            ++stats.gapsSeen;
            // Organism Model 2.0 C1e: a gap the junction ledger does not allow is left as N.
            if (allow && stats.gapsSeen - 1 < allow->size() && !(*allow)[stats.gapsSeen - 1]) {
                if (blocked) ++*blocked;
                i = j;
                continue;
            }
            const uint32_t len = j - i;
            const bool roomLeft = i >= std::max<uint32_t>(kMinFlank, static_cast<uint32_t>(k));
            const bool roomRight = s.size() - j >= std::max<uint32_t>(kMinFlank, static_cast<uint32_t>(k));
            if (len <= kMaxGapLen && roomLeft && roomRight) { gaps.push_back({c, i, len}); runOf.push_back(stats.gapsSeen - 1); }
            i = j;
        }
    }
    if (gaps.empty()) {
        stats.seconds = timer.elapsed();
        return stats;
    }

    // ---- 2. index the flanks --------------------------------------------
    // A k-mer shared by two gaps identifies neither, so it is dropped rather
    // than dragging one gap's reads into the other's reassembly.
    struct Shelf { std::mutex guard; std::unordered_map<Kmer, uint32_t, KmerHasher> gapOf; };
    std::vector<Shelf> flankIndex(1024);           // by the hash of the k-mer; what it says of a k-mer does not depend on the order of the gaps
    Perhaps nearGap(2 * static_cast<size_t>(flank) * gaps.size());      // the hashes of its k-mers
    auto shelfOf = [&](const Kmer& canon) -> Shelf& { return flankIndex[kmerHash(canon) >> 54]; };
    // The gap of a flank k-mer: kAmbiguousGap when it has several; nullptr when it is none.
    auto flankGap = [&](const Kmer& canon) -> const uint32_t* {
        const auto& gapOf = shelfOf(canon).gapOf;
        const auto it = gapOf.find(canon);
        return it == gapOf.end() ? nullptr : &it->second;
    };
    auto indexRange = [&](const std::string& s, size_t from, size_t to, uint32_t gid) {
        if (to <= from || to - from < static_cast<size_t>(k)) return;
        Kmer fwd = 0, rc = 0;
        int valid = 0;
        for (size_t p = from; p < to; ++p) {
            const int b = baseCode(s[p]);
            if (b < 0) { valid = 0; continue; }
            fwd = pushBack(fwd, b, k);
            rc = pushFrontRc(rc, b, k);
            if (++valid < k) continue;
            const Kmer canon = fwd < rc ? fwd : rc;
            nearGap.add(kmerHash(canon));
            Shelf& shelf = shelfOf(canon);
            const std::lock_guard<std::mutex> l(shelf.guard);
            const auto in = shelf.gapOf.emplace(canon, gid);
            if (!in.second && in.first->second != gid) in.first->second = kAmbiguousGap;
        }
    };
    secondlayer::parallel(gaps.size(), threads, [&](size_t i) {
        const uint32_t g = static_cast<uint32_t>(i);
        const std::string& s = contigs[gaps[g].contig];
        const size_t ls = gaps[g].start > static_cast<uint32_t>(flank)
                              ? gaps[g].start - static_cast<uint32_t>(flank) : 0;
        indexRange(s, ls, gaps[g].start, g);
        const size_t re = std::min(s.size(), static_cast<size_t>(gaps[g].start + gaps[g].len + flank));
        indexRange(s, gaps[g].start + gaps[g].len, re, g);
    });

    // ---- 3. recruit reads ------------------------------------------------
    // A read is recruited by its own k-mers or by its mate's: the reads that
    // actually sit *inside* the gap share no k-mer with either flank, and the
    // mate is the only thing that can place them.
    std::vector<std::vector<uint32_t>> bucket(gaps.size());
    {
        std::vector<std::vector<std::vector<uint32_t>>> local(
            static_cast<size_t>(threads), std::vector<std::vector<uint32_t>>(gaps.size()));
        const bool paired = reads.paired();
        auto worker = [&](int tid) {
            auto& mine = local[static_cast<size_t>(tid)];
            std::vector<Kmer> words;
            for (size_t r = static_cast<size_t>(tid); r < reads.size();
                 r += static_cast<size_t>(threads)) {
                uint32_t hit = kAmbiguousGap;
                bool conflict = false;
                words.clear();
                auto take = [&](const Kmer& km, uint32_t) { words.push_back(km); nearGap.ahead(kmerHash(km)); };
                if (hadInputN(r)) forEachKmer(reads, r, k, take);
                else forEachKmerRaw(reads, r, k, take);
                for (const Kmer& km : words) {
                    if (conflict) break;
                    if (!nearGap.has(kmerHash(km))) continue;
                    const uint32_t* gap = flankGap(km);
                    if (!gap || *gap == kAmbiguousGap) continue;
                    if (hit == kAmbiguousGap) hit = *gap;
                    else if (hit != *gap) conflict = true;
                }
                if (conflict || hit == kAmbiguousGap) continue;
                mine[hit].push_back(static_cast<uint32_t>(r));
                if (paired && reads.hasMate(r)) {
                    mine[hit].push_back(static_cast<uint32_t>(reads.mateOf(r)));
                }
            }
        };
        WorkerPool pool;
        pool.reserve(static_cast<size_t>(threads));
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
        for (auto& th : pool) th.join();

        secondlayer::parallel(gaps.size(), threads, [&](size_t g) {
            size_t total = 0;
            for (int t = 0; t < threads; ++t) total += local[static_cast<size_t>(t)][g].size();
            bucket[g].reserve(total);
            for (int t = 0; t < threads; ++t) {
                auto& v = local[static_cast<size_t>(t)][g];
                bucket[g].insert(bucket[g].end(), v.begin(), v.end());
                std::vector<uint32_t>().swap(v);
            }
            ::steady::sort(bucket[g].begin(), bucket[g].end());
            bucket[g].erase(std::unique(bucket[g].begin(), bucket[g].end()), bucket[g].end());
        });
        for (size_t g = 0; g < gaps.size(); ++g) {
            stats.readsRecruited += bucket[g].size();
            if (useInputN) {
                for (uint32_t r : bucket[g]) stats.recruitedInputN += (*inputAmbiguousReads)[r] ? 1 : 0;
            }
        }
    }

    // ---- 4. one local reassembly per gap ---------------------------------
    std::vector<std::string> fill(gaps.size());
    std::vector<uint8_t> closed(gaps.size(), 0);
    // What a closure replaces: the Ns, or -- after a back-off -- the Ns plus the flank tip
    // bases between the moved anchors. Read only where closed[g].
    std::vector<uint32_t> repStart(gaps.size(), 0), repLen(gaps.size(), 0);
    // 0 = release anchors; else the release attempt's outcome, kept so a cancelled
    // back-off closure is counted as the release would count it: 1 ambiguous,
    // 2 unspanned, 3 unspanned and out of budget.
    std::vector<uint8_t> backedOff(gaps.size(), 0);
    std::vector<uint8_t> ovlJoined(gaps.size(), 0);   // TESSERACT_GAPFILL_OVERLAP closures
    if (ledgerOn) gapAudit.resize(gaps.size());
    // R2: the release ladder's outcome per gap, kept only for GT and DC.
    std::vector<LadderResult> relOf;
    if (threadMode != 0 || domCal) relOf.resize(gaps.size());
    std::atomic<size_t> cursor{0};
    std::atomic<size_t> nAmbiguous{0}, nNoPath{0}, nThinPool{0}, nBudget{0};
    enum : uint8_t { kLeftNot, kLeftThin, kLeftAmbiguous, kLeftNoPath, kLeftBudget };
    std::vector<uint8_t> leftAs(gaps.size(), kLeftNot);   // which of these counts an open gap is in
    std::vector<uint8_t> ownFill(gaps.size(), 0);         // TESSERACT_GAPFILL_COPY closures
    std::atomic<size_t> nSeedGone{0}, nTargetGone{0};
    std::atomic<size_t> dbgDepth{0}, dbgFloor{0};
    std::atomic<size_t> nTruncated{0}, nTruncAccepted{0}, nTruncRefused{0}, nCapped{0}, nCappedAccepted{0};
    std::atomic<size_t> nSeedBackedOff{0}, nTargetBackedOff{0}, nAttempts{0};
    std::atomic<size_t> nKmersSkippedInputN{0}, nSearches{0};
    const bool debug = env::present("TESSERACT_GF_DEBUG");

    auto solve = [&](int) {
        int kc = k;   // word length of the attempt in progress (TESSERACT_GAPFILL_MULTIK)
        // True during a shorter-word retry: the release counters (and the counter lines built from
        // them) describe the 31-word attempt only; the retry reports on its own line.
        bool quiet = false;
        Local local;
        std::string path;
        // The floor-1 vote's short k-mer counts for the gap being solved, built on first use.
        size_t curGap = 0;
        bool voteBuilt = false;
        std::unordered_map<Kmer, uint16_t, KmerHasher> voteCounts;
        auto voteAt = [&](const std::string& w, size_t j) -> uint16_t {
            bool okv = false;
            const Kmer km = stringToKmer(w.substr(j, static_cast<size_t>(kFloor1VoteK)), kFloor1VoteK, okv);
            if (!okv) return 0;
            auto it = voteCounts.find(canonical(km, kFloor1VoteK));
            return it == voteCounts.end() ? 0 : it->second;
        };
        // True when no written base of `w` (positions [from, to)) is outvoted.
        auto floor1VoteOk = [&](std::string w, size_t from, size_t to) -> bool {
            if (!voteBuilt) {
                voteCounts.clear();
                for (uint32_t r : bucket[curGap]) {
                    auto count = [&](const Kmer& km, uint32_t) {
                        uint16_t& c = voteCounts[km];
                        if (c < kCountCeil) ++c;
                    };
                    if (originalEvidence) forEachKmerOriginal(reads, r, kFloor1VoteK, kOriginalMinQ, count);
                    else if (hadInputN(r)) forEachKmer(reads, r, kFloor1VoteK, count);
                    else forEachKmerRaw(reads, r, kFloor1VoteK, count);
                }
                voteBuilt = true;
            }
            const size_t kv = static_cast<size_t>(kFloor1VoteK);
            if (w.size() < kv) return true;
            for (size_t i = from; i < to; ++i) {
                const size_t j0 = i + 1 >= kv ? i + 1 - kv : 0;
                const size_t j1 = std::min(i, w.size() - kv);
                uint16_t own = 0;
                for (size_t j = j0; j <= j1; ++j) own = std::max(own, voteAt(w, j));
                const char base = w[i];
                for (const char alt : {'A', 'C', 'G', 'T'}) {
                    if (alt == base) continue;
                    w[i] = alt;
                    uint16_t other = 0;
                    for (size_t j = j0; j <= j1; ++j) other = std::max(other, voteAt(w, j));
                    w[i] = base;
                    if (other >= 2 && other > own) return false;
                }
            }
            return true;
        };
        // The ladder call in progress: its contig and anchor positions (seed k-mer start,
        // target k-mer start), so the floor-1 locus check can see the flanks.
        const std::string* ctxContig = nullptr;
        size_t ctxSeedPos = 0, ctxTargetPos = 0;
        // True when every base of `core` (seed + fill + target) is spelled by reads that match
        // this locus' outer flanks (or, failing those, by a near-exact unanchored read), and none
        // is outvoted by the anchored reads (see kFloor1CtxFlank).
        auto floor1LocusOk = [&](const std::string& core, size_t fillLen) -> bool {
            if (fillLen == 0 || ctxContig == nullptr) return true;
            const std::string& s = *ctxContig;
            const size_t kk = static_cast<size_t>(kc);
            size_t lb = ctxSeedPos;
            while (lb > 0 && ctxSeedPos - lb < kFloor1CtxFlank && baseCode(s[lb - 1]) >= 0) --lb;
            const size_t rb = ctxTargetPos + kk;
            size_t re = rb;
            while (re < s.size() && re - rb < kFloor1CtxFlank && baseCode(s[re]) >= 0) ++re;
            const std::string ctx = s.substr(lb, ctxSeedPos - lb) + core + s.substr(rb, re - rb);
            const size_t coreFrom = ctxSeedPos - lb, coreTo = coreFrom + core.size();
            const size_t coreLen = core.size();
            const size_t pk = static_cast<size_t>(kFloor1PlaceK);
            if (ctx.size() < pk) return true;

            // Forward kFloor1PlaceK-mers of the context; a repeated one places nothing.
            std::unordered_map<Kmer, int32_t, KmerHasher> where;
            where.reserve(ctx.size() * 2);
            {
                Kmer km = 0;
                int valid = 0;
                for (size_t p = 0; p < ctx.size(); ++p) {
                    const int b = baseCode(ctx[p]);
                    if (b < 0) { valid = 0; continue; }
                    km = pushBack(km, b, kFloor1PlaceK);
                    if (++valid < kFloor1PlaceK) continue;
                    const int32_t at = static_cast<int32_t>(p + 1 - pk);
                    auto ins = where.emplace(km, at);
                    if (!ins.second) ins.first->second = -1;
                }
            }

            std::vector<uint16_t> agree(coreLen, 0);
            std::vector<std::array<uint16_t, 4>> alt(coreLen, std::array<uint16_t, 4>{0, 0, 0, 0});
            constexpr size_t kNoFrag = SIZE_MAX;
            std::vector<size_t> lastAgree(coreLen, kNoFrag);
            std::vector<std::array<size_t, 4>> lastAlt(coreLen, std::array<size_t, 4>{kNoFrag, kNoFrag, kNoFrag, kNoFrag});
            std::vector<uint8_t> filled(coreLen, 0);
            std::string q[2];
            std::unordered_map<long, int> votes;
            for (uint32_t r : bucket[curGap]) {
                const uint32_t len = reads.length(r);
                if (len < pk) continue;
                q[0].resize(len);
                q[1].resize(len);
                for (uint32_t p = 0; p < len; ++p) {
                    int c = reads.rawBaseAt(r, p);
                    if (originalEvidence) {
                        c = reads.originalBaseAt(r, p);
                        const int qv = reads.originalQualityAt(r, p);
                        if (qv >= 0 && qv < kOriginalMinQ) c = -1;
                    }
                    q[0][p] = c < 0 ? 'N' : "ACGT"[c];
                    q[1][len - 1 - p] = c < 0 ? 'N' : "TGCA"[c];
                }
                // Best offset over both orientations by exact placement k-mer hits.
                int bestHits = 0, bestO = 0;
                long bestOff = 0;
                for (int o = 0; o < 2; ++o) {
                    votes.clear();
                    Kmer km = 0;
                    int valid = 0;
                    for (uint32_t p = 0; p < len; ++p) {
                        const int b = baseCode(q[o][p]);
                        if (b < 0) { valid = 0; km = 0; continue; }
                        km = pushBack(km, b, kFloor1PlaceK);
                        if (++valid < kFloor1PlaceK) continue;
                        auto it = where.find(km);
                        if (it == where.end() || it->second < 0) continue;
                        const long off = static_cast<long>(it->second) - static_cast<long>(p + 1 - pk);
                        const int h = ++votes[off];
                        if (h > bestHits) { bestHits = h; bestO = o; bestOff = off; }
                    }
                }
                if (bestHits == 0) continue;
                const std::string& rd = q[bestO];
                const long from = std::max<long>(0, bestOff);
                const long to = std::min<long>(static_cast<long>(ctx.size()), bestOff + static_cast<long>(len));
                size_t flankOverlap = 0;
                int flankMismatch = 0;
                for (long p = from; p < to; ++p) {
                    if (static_cast<size_t>(p) >= coreFrom && static_cast<size_t>(p) < coreTo) continue;
                    ++flankOverlap;
                    const char fb = rd[static_cast<size_t>(p - bestOff)];
                    if (fb != 'N' && fb != ctx[static_cast<size_t>(p)]) ++flankMismatch;
                }
                int coreMismatch = 0;
                for (long p = std::max<long>(from, static_cast<long>(coreFrom));
                     p < std::min<long>(to, static_cast<long>(coreTo)); ++p) {
                    const char cb = rd[static_cast<size_t>(p - bestOff)];
                    if (cb != 'N' && cb != ctx[static_cast<size_t>(p)]) ++coreMismatch;
                }
                const size_t overlap = static_cast<size_t>(to - from);
                const int mismatch = flankMismatch + coreMismatch;
                const bool anchored = flankOverlap >= kFloor1MinFlankOverlap && flankMismatch <= kFloor1FlankMismatch;
                const bool noisy = static_cast<double>(mismatch) >
                                   std::max(static_cast<double>(kFloor1NoisyMismatch),
                                            kFloor1NoisyFraction * static_cast<double>(overlap));
                const bool voter = anchored && !noisy;
                const bool filler = !anchored && overlap >= kFloor1CleanOverlap && mismatch <= kFloor1CleanMismatch;
                if (!voter && !filler) continue;
                const long fa = std::max<long>(from, static_cast<long>(coreFrom));
                const long fb = std::min<long>(to, static_cast<long>(coreTo));
                if (filler) {
                    for (long p = fa; p < fb; ++p) {
                        if (rd[static_cast<size_t>(p - bestOff)] == ctx[static_cast<size_t>(p)])
                            filled[static_cast<size_t>(p) - coreFrom] = 1;
                    }
                    continue;
                }
                // One fragment counts once: overlapping mates spell the same molecule.
                const size_t frag = reads.hasMate(r) ? (static_cast<size_t>(r) >> 1)
                                                     : static_cast<size_t>(r) + reads.size();
                for (long p = fa; p < fb; ++p) {
                    const size_t i = static_cast<size_t>(p) - coreFrom;
                    const char b = rd[static_cast<size_t>(p - bestOff)];
                    if (b == 'N') continue;
                    if (b == ctx[static_cast<size_t>(p)]) {
                        if (lastAgree[i] != frag) { lastAgree[i] = frag; ++agree[i]; }
                    } else {
                        const int c = baseCode(b);
                        if (lastAlt[i][c] != frag) { lastAlt[i][c] = frag; ++alt[i][c]; }
                    }
                }
            }
            for (size_t i = 0; i < coreLen; ++i) {
                if (agree[i] == 0 && !filled[i]) return false;
                for (int c = 0; c < 4; ++c)
                    if (alt[i][c] >= 2 && alt[i][c] > agree[i]) return false;
            }
            return true;
        };
        // A retry closure at a shorter word (TESSERACT_GAPFILL_MULTIK) passes the floor-1 checks.
        auto retryFillOk = [&](const Kmer& sd, const Kmer& tg, const std::string& f) -> bool {
            const size_t ks = static_cast<size_t>(kc);
            const std::string core = kmerToString(sd, kc) + f + kmerToString(tg, kc);
            return floor1VoteOk(core, ks, ks + f.size()) && floor1LocusOk(core, f.size());
        };
        // TESSERACT_GAPFILL_PROVE_TRUNCATED. `bestWeakest` is the weakest k-mer count on the
        // best path of a search at `floorTried` that the budget stopped. Every path with a
        // k-mer below proofFloor = floor(bestWeakest / kDominanceRatio) + 1 has a weakest count
        // <= bestWeakest / kDominanceRatio, so the best path dominates it under the ladder's own
        // rule and it cannot change the decision; the search at proofFloor omits exactly those.
        // True, with the fill, only when that search ran to completion (no budget stop, below
        // the solution cap) and gives one path or a dominant one. Its best path is at least as
        // strong as the stopped search's, so the omitted paths stay dominated.
        auto proveAtDominanceFloor = [&](const Kmer& seed, const Kmer& target, uint32_t expect, uint32_t maxLen,
                                         uint16_t floorTried, uint16_t bestWeakest, std::string& fillOut,
                                         uint16_t& provenBest, uint16_t& provenRunnerUp, uint16_t& proofFloor) -> bool {
            const double scaled = std::floor(static_cast<double>(bestWeakest) / kDominanceRatio) + 1.0;
            proofFloor = static_cast<uint16_t>(std::min(static_cast<double>(kCountCeil), scaled));
            if (proofFloor <= floorTried) return false;   // nothing to omit: the same search again
            if (!quiet) ++nProofTried;
            Walker w{local, kc, target, static_cast<uint32_t>(kc), maxLen, proofFloor, 0, {}};
            path.clear();
            w.walk(seed, path, kCountCeil);
            if (w.truncated || w.solutions.empty() || w.solutions.size() >= kMaxSolutions) return false;
            size_t bestI = 0;
            for (size_t i = 1; i < w.solutions.size(); ++i) {
                const Solution& a = w.solutions[i];
                const Solution& b = w.solutions[bestI];
                const long da = std::labs(static_cast<long>(a.seq.size()) - static_cast<long>(expect));
                const long db = std::labs(static_cast<long>(b.seq.size()) - static_cast<long>(expect));
                if (a.weakest > b.weakest || (a.weakest == b.weakest && da < db)) bestI = i;
            }
            uint16_t runnerUp = 0;
            for (size_t i = 0; i < w.solutions.size(); ++i)
                if (i != bestI && w.solutions[i].weakest > runnerUp) runnerUp = w.solutions[i].weakest;
            if (w.solutions.size() != 1 &&
                static_cast<double>(w.solutions[bestI].weakest) < kDominanceRatio * static_cast<double>(runnerUp))
                return false;
            fillOut = w.solutions[bestI].seq;
            provenBest = w.solutions[bestI].weakest;
            provenRunnerUp = runnerUp;
            return true;
        };
        // The floor ladder from `seed` to `target`. `expect` is the length the replaced
        // stretch is predicted to have (the tie-break) and `maxLen` the walk ceiling.
        // Writes `fillOut` only when it closes.
        auto ladder = [&](const Kmer& seed, const Kmer& target, uint32_t expect, uint32_t maxLen,
                          uint16_t minCount, std::string& fillOut) -> LadderResult {
            LadderResult res;
            // A gap exists because coverage there is poor -- that is usually
            // why the graph stopped in the first place. Starting at the floor
            // the flanks justify and stepping down only when nothing spans the
            // gap keeps the strict answer when there is one, and still reaches
            // the sequence sitting under a dropout. Stepping down after an
            // *ambiguous* result would be pointless: a lower floor can only add
            // paths, never remove them.
            const uint16_t floors[3] = {minCount, static_cast<uint16_t>(3), static_cast<uint16_t>(2)};
            // fix 38: each floor runs at most once, and only below every floor already tried.
            // The release test compared a floor with the array entry before it only, so with
            // minCount == 2 the floor-2 walk ran twice; a walk depends only on its inputs, so
            // the repeat returned the same nothing at up to a full budget of expansions.
            uint16_t lowestTried = UINT16_MAX;
            for (int f = 0; f < 3; ++f) {
                if (floors[f] >= lowestTried) continue;
                lowestTried = floors[f];
                // The estimated gap is only an estimate -- the true distance
                // can be shorter (the model over-shot) or longer.
                Walker w{local, kc, target, static_cast<uint32_t>(kc), maxLen, floors[f], 0, {}};
                path.clear();
                w.walk(seed, path, kCountCeil);
                if (!quiet) ++nSearches;
                res.solutions = w.solutions.size();
                res.expansions = w.expansions;
                res.totalExpansions += w.expansions;
                res.truncated = w.truncated;
                res.capped = w.solutions.size() >= kMaxSolutions;
                res.floor = floors[f];
                res.why = w.truncated ? "no_path_out_of_budget" : "no_path";
                if (res.solutions == 0) continue;   // nothing spanned it; try a lower floor

                // Rank by the weakest link: a path that never drops below 40x
                // is read-backed along its whole length, while one that dips to
                // 3x is a chain of coincidences that happens to end in the
                // right place. Ties on that go to the length the fragment model
                // predicted.
                size_t bestI = 0;
                for (size_t i = 1; i < w.solutions.size(); ++i) {
                    const Solution& a = w.solutions[i];
                    const Solution& b = w.solutions[bestI];
                    const long da = std::labs(static_cast<long>(a.seq.size()) - static_cast<long>(expect));
                    const long db = std::labs(static_cast<long>(b.seq.size()) - static_cast<long>(expect));
                    if (a.weakest > b.weakest || (a.weakest == b.weakest && da < db)) bestI = i;
                }
                uint16_t runnerUp = 0;
                for (size_t i = 0; i < w.solutions.size(); ++i) {
                    if (i != bestI && w.solutions[i].weakest > runnerUp)
                        runnerUp = w.solutions[i].weakest;
                }
                res.bestWeakest = w.solutions[bestI].weakest;
                res.runnerUpWeakest = runnerUp;
                res.why = "ambiguous_paths";
                // One path, or one path that dominates everything else by a
                // clear margin. Anything closer than that is a repeat the reads
                // cannot separate, and guessing there is how a gap becomes a
                // misassembly.
                if (w.solutions.size() == 1 ||
                    static_cast<double>(w.solutions[bestI].weakest) >=
                        kDominanceRatio * static_cast<double>(runnerUp)) {
                    // fix 9: a truncated search saw only a prefix of the paths, so "one path"
                    // and "dominates the rest" are unproven. Under the strict flag that is
                    // ambiguity, not a closure (and the ladder does not step down after it).
                    if (w.truncated && strictBudget) {
                        std::string proven;
                        uint16_t provenBest = 0, provenRunnerUp = 0, proofFloor = 0;
                        if (proveTruncated &&
                            proveAtDominanceFloor(seed, target, expect, maxLen, floors[f], w.solutions[bestI].weakest,
                                                  proven, provenBest, provenRunnerUp, proofFloor) &&
                            !(kc < k && !retryFillOk(seed, target, proven))) {
                            fillOut = proven;
                            res.closed = true;
                            res.floor = proofFloor;
                            res.bestWeakest = provenBest;
                            res.runnerUpWeakest = provenRunnerUp;
                            res.why = "truncated_search_proven_at_dominance_floor";
                            if (!quiet) ++nProofClosed;
                        } else {
                            res.refusedTruncated = true;
                            res.why = "truncated_search_strict_budget";
                            if (!quiet) ++nTruncRefused;
                        }
                    } else if (kc < k && !retryFillOk(seed, target, w.solutions[bestI].seq)) {
                        // TESSERACT_GAPFILL_MULTIK: a shorter word is shared by more copies of a
                        // repeat; a retry closure at any floor must pass the floor-1 vote and locus
                        // check. Unchecked, the k=25/21 retries on an 8x Acinetobacter library wrote 7 fills with
                        // 2-3 substitutions in 15 bases that every remapped read contradicts.
                        ++nMultiKVetoed;
                        res.why = "shorter_k_retry_vetoed";
                    } else {
                        fillOut = w.solutions[bestI].seq;
                        res.closed = true;
                        res.why = w.solutions.size() == 1 ? "single_path" : "dominant_path";
                        if (w.truncated) if (!quiet) ++nTruncAccepted;
                        if (res.capped) if (!quiet) ++nCappedAccepted;
                    }
                }
                break;
            }
            if (floor1 && !res.closed && res.solutions == 0 && lowestTried > 1) {
                Walker w{local, kc, target, static_cast<uint32_t>(kc), maxLen, 1, 0, {}};
                path.clear();
                w.walk(seed, path, kCountCeil);
                if (!quiet) ++nSearches;
                if (!quiet) ++nFloor1Tried;
                res.solutions = w.solutions.size();
                res.expansions = w.expansions;
                res.totalExpansions += w.expansions;
                res.truncated = w.truncated;
                res.capped = w.solutions.size() >= kMaxSolutions;
                if (w.solutions.size() == 1 && !w.truncated && w.solutions[0].seq.size() <= kFloor1MaxFill) {
                    const std::string& f = w.solutions[0].seq;
                    const size_t ks = static_cast<size_t>(kc);
                    const std::string core = kmerToString(seed, kc) + f + kmerToString(target, kc);
                    if (!floor1VoteOk(core, ks, ks + f.size())) {
                        if (!quiet) ++nFloor1Vetoed;
                    } else if (!floor1LocusOk(core, f.size())) {
                        if (!quiet) ++nFloor1Unthreaded;
                    } else {
                        fillOut = f;
                        res.closed = true;
                        res.floor = 1;
                        res.bestWeakest = w.solutions[0].weakest;
                        res.runnerUpWeakest = 0;
                        res.why = "floor1_single_path";
                        if (!quiet) ++nFloor1Closed;
                    }
                }
            }
            return res;
        };

        for (;;) {
            const size_t g = cursor.fetch_add(1);
            if (g >= gaps.size()) break;
            const Gap& gp = gaps[g];
            const std::string& s = contigs[gp.contig];
            curGap = g;
            voteBuilt = false;
            // Too few reads is no evidence; absurdly many means the flank is
            // itself repetitive and the pool is a mixture of loci, where a
            // "unique" path would be an artefact of the abundance floor.
            if (ledgerOn) gapAudit[g].reads = bucket[g].size();
            if (bucket[g].size() < 4 || bucket[g].size() > kMaxRecruits) {
                ++nThinPool;
                leftAs[g] = kLeftThin;
                if (ledgerOn) gapAudit[g].why = bucket[g].size() < 4 ? "pool_too_thin" : "pool_saturated";
                continue;
            }

            // One attempt at word length kAt: count the pool, read the anchors, run the ladder and the
            // back-off. False when an anchor could not be read (the release counts that as no path).
            auto attempt = [&](int kAt, LadderResult& relOut) -> bool {
                kc = kAt;
                local.counts.clear();
                uint64_t recruitedBases = 0;
                size_t skippedHere = 0;
                for (uint32_t r : bucket[g]) {
                    recruitedBases += reads.length(r);
                    auto count = [&](const Kmer& km, uint32_t) {
                        uint16_t& c = local.counts[km];
                        if (c < kCountCeil) ++c;
                    };
                    if (hadInputN(r)) {
                        // fix 27: an input N read as 'A' is a base no read observed; restart the
                        // window there instead. Correction never masks such a read, so its
                        // ambiguous positions are exactly its input Ns.
                        const uint32_t len = reads.length(r);
                        size_t emitted = 0;
                        forEachKmer(reads, r, kc, [&](const Kmer& km, uint32_t p) { ++emitted; count(km, p); });
                        const size_t windows = len >= static_cast<uint32_t>(kc)
                                                   ? static_cast<size_t>(len) - static_cast<size_t>(kc) + 1 : 0;
                        skippedHere += windows - emitted;
                    } else {
                        forEachKmerRaw(reads, r, kc, count);
                    }
                }
                if (!quiet) nKmersSkippedInputN += skippedHere;

                // Abundance floor for the local graph. The reads here cover roughly
                // 2*flank + gap bases, so their depth is knowable, and an error
                // k-mer sits far below it. Reads from a repeat copy elsewhere in
                // the genome also land in this pool, which is exactly why the floor
                // must scale rather than sit at a constant 2.
                const double span = static_cast<double>(2 * flank + gp.len);
                const double depth = span > 0 ? static_cast<double>(recruitedBases) / span : 0;
                // D1 (resolver-6): the floor that follows the local depth all the way up (bounded
                // only by the counter ceiling) is a SECOND opinion, never the deciding one. The
                // pool holds reads recruited from other copies of the flanks, so a high floor can
                // drop the real lower allele and make an ambiguous gap look unique. The release
                // floor (cap 12) decides as before; with D1 a closure stands only when the search
                // at the D1 floor spells the very same fill.
                const uint16_t minCount = static_cast<uint16_t>(std::max(2.0, std::min(12.0, depth * 0.12)));
                const uint16_t minCountD1 = static_cast<uint16_t>(
                    std::max(2.0, std::min(static_cast<double>(kCountCeil), depth * 0.12)));
                // True when the D1-floor search agrees with the closure `filled` found at the release floor.
                auto d1Agrees = [&](const Kmer& sd, const Kmer& tg, uint32_t expect, uint32_t maxLen, const std::string& filled) {
                    if (!localFloor || minCountD1 <= minCount) return true;
                    std::string other;
                    const bool wasQuiet = quiet;
                    quiet = true;
                    const LadderResult r = ladder(sd, tg, expect, maxLen, minCountD1, other);
                    quiet = wasQuiet;
                    return r.closed && other == filled;
                };

                bool ok = false;
                const Kmer seed = stringToKmer(
                    s.substr(gp.start - static_cast<size_t>(kc), static_cast<size_t>(kc)), kc, ok);
                if (!ok) return false;
                const Kmer target = stringToKmer(
                    s.substr(gp.start + gp.len, static_cast<size_t>(kc)), kc, ok);
                if (!ok) return false;

                // An anchor missing from the pool its own flank recruited means the
                // recruitment or the floor is wrong, not the data; worth counting
                // separately from a gap nothing spans.
                const bool seedLow = local.at(seed, kc) < minCount;
                const bool targetLow = local.at(target, kc) < minCount;
                if (seedLow) if (!quiet) ++nSeedGone;
                if (targetLow) if (!quiet) ++nTargetGone;
                if (!quiet) dbgDepth += static_cast<size_t>(depth);
                if (!quiet) dbgFloor += localFloor ? minCountD1 : minCount;

                if (debug && g < 12) {
                    char buf[256];
                    int off = std::snprintf(buf, sizeof(buf),
                        "      [gf] gap%u len=%u reads=%zu depth=%.0f floor=%u seedNext=",
                        static_cast<unsigned>(g), gp.len, bucket[g].size(), depth,
                        static_cast<unsigned>(minCount));
                    for (int b = 0; b < 4; ++b)
                        off += std::snprintf(buf + off, sizeof(buf) - off, "%u,",
                                             static_cast<unsigned>(local.at(pushBack(seed, b, kc), kc)));
                    std::snprintf(buf + off, sizeof(buf) - off, " seedCnt=%u tgtCnt=%u",
                                  static_cast<unsigned>(local.at(seed, kc)),
                                  static_cast<unsigned>(local.at(target, kc)));
                    std::fprintf(stderr, "%s\n", buf);
                }

                ctxContig = &s;
                ctxSeedPos = gp.start - static_cast<size_t>(kc);
                ctxTargetPos = gp.start + gp.len;
                relOut = ladder(
                    seed, target, gp.len,
                    gp.len + static_cast<uint32_t>(kSlackBases) + static_cast<uint32_t>(kc), minCount, fill[g]);
                if (relOut.closed &&
                    !d1Agrees(seed, target, gp.len,
                              gp.len + static_cast<uint32_t>(kSlackBases) + static_cast<uint32_t>(kc), fill[g])) {
                    relOut.closed = false;
                    relOut.why = "d1_floor_disagrees";
                    fill[g].clear();
                }
                if (relOut.truncated) if (!quiet) ++nTruncated;
                if (relOut.capped) if (!quiet) ++nCapped;
                if (relOut.closed) {
                    closed[g] = 1;
                    repStart[g] = gp.start;
                    repLen[g] = gp.len;
                }

                // fix 11 (TESSERACT_FIX_GAPFILL_BACKOFF=<B>): tried only where the release anchors
                // left the gap open and an anchor is below the floor, so every release closure
                // stays exactly as it was. A flank tip the reads were already thinning out over
                // is often spelled by a couple of reads only; when it is not what the deeper
                // reads spell, no walk from it reaches the other side. The moved anchor is a
                // supported flank k-mer at most B bases from the gap, inside the recruited flank
                // window and never across an N. Branch points -- a supported k-mer with a
                // supported successor that leaves the contig -- are tried first, nearest first,
                // then the other supported k-mers: the first supported k-mer is often where the
                // tip joins a paralog, and a walk from there follows the paralog. A closure
                // re-spells the stepped-over tip bases from the same local reads, with the ladder
                // and the dominance rule unchanged; the first closure wins.
                const bool unspannedTry = backoffUnspanned && !seedLow && !targetLow && relOut.solutions == 0;
                if (!closed[g] && unspannedTry && backoff > 0 && !relOut.refusedTruncated) if (!quiet) ++nUnspannedTried;
                if (!closed[g] && backoff > 0 && !relOut.refusedTruncated && (seedLow || targetLow || unspannedTry)) {
                    const size_t ls = gp.start > static_cast<uint32_t>(flank)
                                          ? gp.start - static_cast<uint32_t>(flank) : 0;
                    const size_t re = std::min(s.size(), static_cast<size_t>(gp.start + gp.len + flank));
                    const size_t seedPos0 = gp.start - static_cast<size_t>(kc);
                    const size_t targetPos0 = gp.start + gp.len;
                    struct Anchor { size_t pos; Kmer km; bool branch; };
                    auto order = [](std::vector<Anchor>& v) {
                        std::stable_sort(v.begin(), v.end(), [](const Anchor& a, const Anchor& b) {
                            return a.branch && !b.branch;
                        });
                        if (v.size() > kBackoffCandidatesPerSide) v.resize(kBackoffCandidatesPerSide);
                    };
                    std::vector<Anchor> seedC, targetC;
                    if (seedLow || unspannedTry) {
                        for (int j = 1; j <= backoff; ++j) {
                            if (seedPos0 < static_cast<size_t>(j)) break;
                            const size_t pos = seedPos0 - static_cast<size_t>(j);
                            if (pos < ls || baseCode(s[pos]) < 0) break;
                            bool okk = false;
                            const Kmer km = stringToKmer(s.substr(pos, static_cast<size_t>(kc)), kc, okk);
                            if (!okk) break;
                            if (local.at(km, kc) < minCount) continue;
                            const int next = baseCode(s[pos + static_cast<size_t>(kc)]);
                            bool branch = false;
                            for (int b = 0; b < 4 && !branch; ++b)
                                if (b != next && local.at(pushBack(km, b, kc), kc) >= minCount) branch = true;
                            seedC.push_back({pos, km, branch});
                        }
                        order(seedC);
                    }
                    if (targetLow || unspannedTry) {
                        for (int j = 1; j <= backoff; ++j) {
                            const size_t pos = targetPos0 + static_cast<size_t>(j);
                            if (pos + static_cast<size_t>(kc) > re) break;
                            if (baseCode(s[pos + static_cast<size_t>(kc) - 1]) < 0) break;
                            bool okk = false;
                            const Kmer km = stringToKmer(s.substr(pos, static_cast<size_t>(kc)), kc, okk);
                            if (!okk) break;
                            if (local.at(km, kc) < minCount) continue;
                            const int prev = baseCode(s[pos - 1]);
                            bool branch = false;
                            for (int b = 0; b < 4 && !branch; ++b)
                                if (b != prev && local.at(pushFront(km, b, kc), kc) >= minCount) branch = true;
                            targetC.push_back({pos, km, branch});
                        }
                        order(targetC);
                    }
                    if (!seedC.empty()) if (!quiet) ++nSeedBackedOff;
                    if (!targetC.empty()) if (!quiet) ++nTargetBackedOff;

                    struct Attempt { size_t seedPos; Kmer seed; size_t targetPos; Kmer target; };
                    std::vector<Attempt> attempts;
                    for (const Anchor& a : seedC) attempts.push_back({a.pos, a.km, targetPos0, target});
                    for (const Anchor& a : targetC) attempts.push_back({seedPos0, seed, a.pos, a.km});
                    if (!seedC.empty() && !targetC.empty())
                        attempts.push_back({seedC.front().pos, seedC.front().km, targetC.front().pos,
                                            targetC.front().km});
                    long long spent = 0;
                    for (const Attempt& at : attempts) {
                        if (spent > kBackoffExpansionBudget) break;
                        const uint32_t shiftL = static_cast<uint32_t>(seedPos0 - at.seedPos);
                        const uint32_t shiftR = static_cast<uint32_t>(at.targetPos - targetPos0);
                        const uint32_t expect = gp.len + shiftL + shiftR;
                        if (!quiet) ++nAttempts;
                        ctxSeedPos = at.seedPos;
                        ctxTargetPos = at.targetPos;
                        const LadderResult r = ladder(
                            at.seed, at.target, expect,
                            expect + static_cast<uint32_t>(kSlackBases) + static_cast<uint32_t>(kc),
                            minCount, fill[g]);
                        spent += r.totalExpansions;
                        if (r.closed &&
                            !d1Agrees(at.seed, at.target, expect,
                                      expect + static_cast<uint32_t>(kSlackBases) + static_cast<uint32_t>(kc), fill[g])) {
                            fill[g].clear();
                            continue;
                        }
                        if (r.closed) {
                            closed[g] = 1;
                            repStart[g] = static_cast<uint32_t>(at.seedPos) + static_cast<uint32_t>(kc);
                            repLen[g] = expect;
                            backedOff[g] = relOut.solutions > 0 ? 1 : (relOut.expansions > kMaxExpansions ? 3 : 2);
                            if (unspannedTry) if (!quiet) ++nUnspannedClosed;
                            break;
                        }
                        // A strict-budget refusal is ambiguity; no other anchor overrides it.
                        if (r.refusedTruncated) break;
                    }
                }
                return true;
            };
            LadderResult rel;
            if (!attempt(k, rel)) {
                ++nNoPath;
                leftAs[g] = kLeftNoPath;
                if (ledgerOn) gapAudit[g].why = "anchor_unreadable";
                continue;
            }
            if (!relOf.empty()) relOf[g] = rel;
            if (ledgerOn) {
                // The release attempt's deciding search; a later closure (anchor back-off,
                // shorter word, overlap join) renames the outcome below.
                GapAudit& ga = gapAudit[g];
                ga.floor = rel.floor;
                ga.bestWeakest = rel.bestWeakest;
                ga.runnerUpWeakest = rel.runnerUpWeakest;
                ga.solutions = rel.solutions;
                ga.expansions = rel.expansions;
                ga.why = rel.closed ? rel.why : (closed[g] ? "closed_after_anchor_backoff" : rel.why);
            }
            // TESSERACT_GAPFILL_MULTIK: a gap the k-word ladder and back-off left open is tried again
            // at 25 and 21. On 19 A. baumannii isolates at 8-20x, 183 pair-linked gaps of <= 500 bases
            // that SPAdes spans had an unbroken chain of raw-read 31-mers across them in 91 cases,
            // of 25-mers in 132 and of 21-mers in 146: at thin coverage the reads overlapping inside
            // the hole often overlap by less than 31 bases. Each shorter attempt runs the same
            // ladder, dominance rule, floor-1 vote and locus check; the release attempt and its
            // counters are unchanged, and the gap is counted as the release attempt left it.
            if (multiK && !closed[g]) {
                for (const int kAlt : {25, 21}) {
                    if (kAlt >= k) continue;
                    LadderResult r2;
                    ++nMultiKTried;
                    quiet = true;
                    const bool ran = attempt(kAlt, r2);
                    quiet = false;
                    if (ran && closed[g]) {
                        ++nMultiKClosed;
                        if (ledgerOn) gapAudit[g].why = "closed_at_shorter_word";
                        break;
                    }
                }
                kc = k;
            }
            // TESSERACT_GAPFILL_OVERLAP: a pair-linked gap whose two sides in fact overlap cannot be
            // walked (the target k-mer lies behind the seed), and the exact-overlap closers miss it
            // when one side carries an error inside the overlap. On 19 A. baumannii isolates at
            // 8-20x, 80 linked gaps SPAdes spans were such overlaps: 52 with 1-5 edits, mostly one
            // indel beside a homopolymer near a contig tip. The suffix of the left side and the
            // prefix of the right are aligned (banded, kOvlBand indels); the join needs an overlap
            // of >= kOvlMin bases, exact below kOvlExactBelow (the layout has often already cut
            // k-1 bases off one side, leaving 20-40 overlapping bases) and otherwise with at most
            // 1 + overlap/kOvlPerEdit edits, and no other overlap
            // length within kOvlUnique edits of it (a tandem repeat offers several). Each block of
            // disagreement is spelled as the recruited reads spell it (the higher minimum 21-mer
            // count across the block); a tie or no read support leaves the gap open.
            if (overlapJoin && !closed[g]) {
                ++nOvlTried;
                const size_t rBeg = gp.start + gp.len;
                size_t lClean = 0, rClean = 0;
                const size_t W = static_cast<size_t>(flank);
                while (lClean < W && lClean < gp.start && baseCode(s[gp.start - 1 - lClean]) >= 0) ++lClean;
                while (rClean < W && rBeg + rClean < s.size() && baseCode(s[rBeg + rClean]) >= 0) ++rClean;
                const int D = kOvlBand;
                const int BW = 2 * D + 1;
                const int INF = 1 << 28;
                std::vector<int> dp, best(lClean + 1, INF), bestJ(lClean + 1, -1);
                auto align = [&](size_t a, std::vector<int>& cell) -> void {
                    const size_t ylen = std::min(rClean, a + static_cast<size_t>(D));
                    cell.assign((a + 1) * static_cast<size_t>(BW), INF);
                    auto at = [&](size_t i, long j) -> int& { return cell[i * BW + static_cast<size_t>(j - static_cast<long>(i) + D)]; };
                    for (size_t i = 0; i <= a; ++i) {
                        for (long j = static_cast<long>(i) - D; j <= static_cast<long>(i) + D; ++j) {
                            if (j < 0 || j > static_cast<long>(ylen)) continue;
                            if (i == 0) { at(0, j) = static_cast<int>(j); continue; }
                            int v = INF;
                            if (j == 0) v = static_cast<int>(i);
                            else {
                                const char x = s[gp.start - a + i - 1], y = s[rBeg + static_cast<size_t>(j) - 1];
                                if (j - 1 >= static_cast<long>(i) - 1 - D) v = std::min(v, at(i - 1, j - 1) + (x != y));
                                if (j - 1 >= static_cast<long>(i) - D) v = std::min(v, at(i, j - 1) + 1);
                            }
                            if (j <= static_cast<long>(i) - 1 + D) v = std::min(v, at(i - 1, j) + 1);
                            at(i, j) = v;
                        }
                    }
                };
                for (size_t a = kOvlMin; a <= lClean; ++a) {
                    if (a > rClean + static_cast<size_t>(D)) break;
                    align(a, dp);
                    const size_t ylen = std::min(rClean, a + static_cast<size_t>(D));
                    for (long j = static_cast<long>(a) - D; j <= static_cast<long>(a) + D; ++j) {
                        if (j < 0 || j > static_cast<long>(ylen)) continue;
                        const int v = dp[a * BW + static_cast<size_t>(j - static_cast<long>(a) + D)];
                        if (v < best[a]) { best[a] = v; bestJ[a] = static_cast<int>(j); }
                    }
                }
                size_t aStar = 0;
                for (size_t a = kOvlMin; a <= lClean; ++a)
                    if (best[a] < INF && (aStar == 0 || best[a] < best[aStar] || (best[a] == best[aStar] && a > aStar))) aStar = a;
                bool ok = aStar > 0 && best[aStar] <= (aStar < kOvlExactBelow ? 0 : 1 + static_cast<int>(aStar / kOvlPerEdit));
                if (ok) {
                    for (size_t a = kOvlMin; a <= lClean && ok; ++a)
                        if ((a + 2 * D < aStar || a > aStar + 2 * D) && best[a] <= best[aStar] + kOvlUnique) ok = false;
                    if (!ok) ++nOvlAmbiguous;
                }
                if (ok) {
                    // traceback of the chosen alignment into columns (x, y; '-' for a gap)
                    align(aStar, dp);
                    auto at = [&](size_t i, long j) -> int { return dp[i * BW + static_cast<size_t>(j - static_cast<long>(i) + D)]; };
                    std::string cx, cy;
                    size_t i = aStar; long j = bestJ[aStar];
                    while (i > 0 || j > 0) {
                        const int v = at(i, j);
                        if (i > 0 && j > 0 && j - 1 >= static_cast<long>(i) - 1 - D &&
                            at(i - 1, j - 1) + (s[gp.start - aStar + i - 1] != s[rBeg + static_cast<size_t>(j) - 1]) == v) {
                            cx += s[gp.start - aStar + i - 1]; cy += s[rBeg + static_cast<size_t>(j) - 1]; --i; --j;
                        } else if (j > 0 && j - 1 >= static_cast<long>(i) - D && at(i, j - 1) + 1 == v) {
                            cx += '-'; cy += s[rBeg + static_cast<size_t>(j) - 1]; --j;
                        } else {
                            cx += s[gp.start - aStar + i - 1]; cy += '-'; --i;
                        }
                    }
                    std::reverse(cx.begin(), cx.end());
                    std::reverse(cy.begin(), cy.end());
                    // 21-mer counts of the recruited reads
                    std::unordered_map<Kmer, uint16_t, KmerHasher> c21;
                    for (uint32_t r : bucket[g]) {
                        auto count = [&](const Kmer& km, uint32_t) { uint16_t& c = c21[km]; if (c < kCountCeil) ++c; };
                        if (hadInputN(r)) forEachKmer(reads, r, kOvlVoteK, count);
                        else forEachKmerRaw(reads, r, kOvlVoteK, count);
                    }
                    auto minCount = [&](const std::string& t) -> uint16_t {
                        uint16_t m = UINT16_MAX;
                        for (size_t p = 0; p + kOvlVoteK <= t.size(); ++p) {
                            bool okk = false;
                            const Kmer km = stringToKmer(t.substr(p, kOvlVoteK), kOvlVoteK, okk);
                            if (!okk) return 0;
                            auto it = c21.find(canonical(km, kOvlVoteK));
                            m = std::min<uint16_t>(m, it == c21.end() ? 0 : it->second);
                        }
                        return m == UINT16_MAX ? 0 : m;
                    };
                    // blocks of disagreeing columns, merged when fewer than kOvlVoteK columns apart
                    std::vector<std::pair<size_t, size_t>> blocks;
                    for (size_t c = 0; c < cx.size(); ++c) {
                        if (cx[c] == cy[c]) continue;
                        if (!blocks.empty() && c - blocks.back().second < static_cast<size_t>(kOvlVoteK)) blocks.back().second = c + 1;
                        else blocks.push_back({c, c + 1});
                    }
                    const std::string pre = s.substr(gp.start - aStar - std::min<size_t>(gp.start - aStar, kOvlVoteK), std::min<size_t>(gp.start - aStar, kOvlVoteK));
                    const size_t yEnd = rBeg + static_cast<size_t>(bestJ[aStar]);
                    const std::string post = s.substr(yEnd, std::min<size_t>(s.size() - yEnd, kOvlVoteK));
                    std::string out = pre;   // consensus so far, with a context prefix that is cut off later
                    size_t c = 0;
                    for (const auto& bk : blocks) {
                        for (; c < bk.first; ++c) out += cx[c];
                        std::string vx, vy;
                        for (size_t q = bk.first; q < bk.second; ++q) { if (cx[q] != '-') vx += cx[q]; if (cy[q] != '-') vy += cy[q]; }
                        std::string after;
                        for (size_t q = bk.second; q < cx.size() && after.size() < static_cast<size_t>(kOvlVoteK) - 1; ++q) after += cx[q] == '-' ? cy[q] : cx[q];
                        if (after.size() < static_cast<size_t>(kOvlVoteK) - 1) after += post.substr(0, kOvlVoteK - 1 - after.size());
                        const std::string before = out.substr(out.size() - std::min<size_t>(out.size(), kOvlVoteK - 1));
                        const uint16_t sx = minCount(before + vx + after), sy = minCount(before + vy + after);
                        if (sx == sy || std::max(sx, sy) == 0) { ok = false; ++nOvlTie; break; }
                        out += sx > sy ? vx : vy;
                        c = bk.second;
                    }
                    if (ok) {
                        for (; c < cx.size(); ++c) out += cx[c] == '-' ? cy[c] : cx[c];
                        // columns outside blocks match, so '-' cannot occur there; drop the context prefix
                        fill[g] = out.substr(pre.size());
                        repStart[g] = static_cast<uint32_t>(gp.start - aStar);
                        repLen[g] = static_cast<uint32_t>(aStar + gp.len + static_cast<size_t>(bestJ[aStar]));
                        closed[g] = 1;
                        ovlJoined[g] = 1;
                        backedOff[g] = rel.solutions > 0 ? 1 : 2;   // so a clash with a release closure drops this one
                        ++nOvlJoined;
                        nOvlEdits += static_cast<size_t>(best[aStar]);
                        if (ledgerOn) gapAudit[g].why = "overlap_join";
                    }
                }
            }

            if (!closed[g]) {
                leftAs[g] = rel.solutions > 0 ? kLeftAmbiguous : rel.expansions > kMaxExpansions ? kLeftBudget : kLeftNoPath;
                if (rel.solutions > 0) ++nAmbiguous;
                else {
                    ++nNoPath;
                    if (rel.expansions > kMaxExpansions) ++nBudget;
                }
            }
        }
    };
    {
        WorkerPool pool;
        pool.reserve(static_cast<size_t>(threads));
        for (int t = 0; t < threads; ++t) pool.emplace_back(solve, t);
        for (auto& th : pool) th.join();
    }
    // ---- R2: GT and DC (src/gapfill_thread.h) ---------------------------------------------
    struct ThreadRow {
        size_t gap = 0;
        gapthread::Verdict v;
        double flankDepth = 0;
        bool clash = false;
        uint16_t floor = 0;
        int expansions = 0, expansionsAtOne = 0;
        bool truncated = false, truncatedAtOne = false;
        bool applied = false;
    };
    struct DomRow {
        size_t gap = 0;
        double best = 0, runnerUp = 0;
        bool releaseClosed = false, calibratedClosed = false;
    };
    std::vector<ThreadRow> threadRows;
    std::vector<DomRow> domRows;
    gapthread::Calibration threadCal;
    int threadW = 0;
    if (!relOf.empty()) {
        std::vector<size_t> gtGaps, dcGaps;
        for (size_t g = 0; g < gaps.size(); ++g) {
            const LadderResult& r = relOf[g];
            const bool refused = std::strcmp(r.why, "ambiguous_paths") == 0 ||
                                 std::strcmp(r.why, "truncated_search_strict_budget") == 0;
            if (threadMode != 0 && !closed[g] && refused) gtGaps.push_back(g);
            if (domCal && r.solutions >= 2) dcGaps.push_back(g);
        }
        // The pool of one gap as the release attempt counts it, and its W-mers (reads containing each).
        auto countPool = [&](const std::vector<uint32_t>& pool, int kAt, gapthread::Counts& out) {
            out.clear();
            for (uint32_t r : pool) {
                auto count = [&](const Kmer& km, uint32_t) {
                    uint16_t& c = out[km];
                    if (c < kCountCeil) ++c;
                };
                if (hadInputN(r)) forEachKmer(reads, r, kAt, count);
                else forEachKmerRaw(reads, r, kAt, count);
            }
        };
        auto countWords = [&](const std::vector<uint32_t>& pool, int W, gapthread::Counts& out) {
            out.clear();
            std::vector<Kmer> seen;
            for (uint32_t r : pool) {
                seen.clear();
                auto add = [&](const Kmer& km, uint32_t) { seen.push_back(km); };
                if (hadInputN(r)) forEachKmer(reads, r, W, add);
                else forEachKmerRaw(reads, r, W, add);
                ::steady::sort(seen.begin(), seen.end());
                seen.erase(std::unique(seen.begin(), seen.end()), seen.end());
                for (const Kmer& km : seen) {
                    uint16_t& c = out[km];
                    if (c < kCountCeil) ++c;
                }
            }
        };
        // The pool depth of a gap's flanks, as the depth certificate of gapthread::certify() reads
        // it: the largest of three medians of pool counts of flank k-mers -- over the part of the
        // left flank a thread path must spell (its last W bases), over that part of the right
        // flank (its first W + k bases), and over both whole flanks. Another copy that shares
        // only the bases next to the gap raises the first two, one that shares the flanks raises
        // the third. Only k-mers that recruit are read (a k-mer that `gapOf` says is shared between
        // gaps or controls recruits nothing, and its count is not a depth); 0 when fewer than
        // half of the k-mers of any of the three can be read. The controls are measured the same way.
        auto flankDepthOf = [&](const Local& loc, const std::string& L, const std::string& R, int W,
                                const auto& gapOf) -> double {       // gapOf(k-mer) as flankGap()
            auto median = [&](const std::vector<std::pair<const std::string*, std::pair<size_t, size_t>>>& parts) -> double {
                std::vector<uint16_t> seen;
                size_t total = 0;
                for (const auto& part : parts) {
                    const std::string& side = *part.first;
                    Kmer fwd = 0, rc = 0;
                    int valid = 0;
                    for (size_t p = part.second.first; p < part.second.second && p < side.size(); ++p) {
                        const int b = baseCode(side[p]);
                        if (b < 0) { valid = 0; continue; }
                        fwd = pushBack(fwd, b, k);
                        rc = pushFrontRc(rc, b, k);
                        if (++valid < k) continue;
                        ++total;
                        const uint32_t* gap = gapOf(fwd < rc ? fwd : rc);
                        if (gap && *gap == kAmbiguousGap) continue;
                        seen.push_back(loc.at(fwd, k));
                    }
                }
                if (seen.empty() || 2 * seen.size() < total) return 0.0;
                std::nth_element(seen.begin(), seen.begin() + static_cast<std::ptrdiff_t>(seen.size() / 2), seen.end());
                return static_cast<double>(seen[seen.size() / 2]);
            };
            const size_t nearL = static_cast<size_t>(std::max(W, k)), nearR = static_cast<size_t>(std::max(W, k) + k);
            const double left = median({{&L, {L.size() > nearL ? L.size() - nearL : 0, L.size()}}});
            const double right = median({{&R, {0, nearR}}});
            const double both = median({{&L, {0, L.size()}}, {&R, {0, R.size()}}});
            if (!(left > 0) || !(right > 0) || !(both > 0)) return 0.0;
            return std::max(both, std::max(left, right));
        };
        if (!gtGaps.empty() || !dcGaps.empty()) {
            // The thread word: the assembly k, at most 2/3 of the median read length of the pools in question.
            std::vector<uint32_t> lens;
            {
                std::vector<uint8_t> in(gaps.size(), 0);
                for (size_t g : gtGaps) in[g] = 1;
                for (size_t g : dcGaps) in[g] = 1;
                for (size_t g = 0; g < gaps.size(); ++g)
                    if (in[g]) for (uint32_t r : bucket[g]) lens.push_back(reads.length(r));
            }
            int medianLen = 0;
            if (!lens.empty()) {
                std::nth_element(lens.begin(), lens.begin() + static_cast<std::ptrdiff_t>(lens.size() / 2), lens.end());
                medianLen = static_cast<int>(lens[lens.size() / 2]);
            }
            threadW = gapthread::wordLength(threadCtx ? threadCtx->assemblyK : 0, medianLen, k);

            // The calibration: one virtual gap per control window, flank | gap | flank from its
            // start, the gap lengths cycling. Recruitment, pool limits, counts and the walk are
            // the release's; the walk runs at floor 2, where false paths appear.
            std::vector<gapthread::ControlGap> ctl;
            std::unordered_map<Kmer, uint32_t, KmerHasher> cIndex;
            if (threadCtx && !threadCtx->controls.empty()) {
                const std::vector<std::string>& wins = threadCtx->controls;
                const size_t fl = static_cast<size_t>(flank);
                ctl.resize(wins.size());
                std::vector<int> vlen(wins.size(), -1);
                auto indexControl = [&](const std::string& s, size_t from, size_t to, uint32_t id) {
                    Kmer fwd = 0, rc = 0;
                    int valid = 0;
                    for (size_t p = from; p < to; ++p) {
                        const int b = baseCode(s[p]);
                        if (b < 0) { valid = 0; continue; }
                        fwd = pushBack(fwd, b, k);
                        rc = pushFrontRc(rc, b, k);
                        if (++valid < k) continue;
                        const Kmer canon = fwd < rc ? fwd : rc;
                        auto it = cIndex.find(canon);
                        if (it == cIndex.end()) cIndex.emplace(canon, id);
                        else if (it->second != id) it->second = kAmbiguousGap;
                    }
                };
                for (size_t i = 0; i < wins.size(); ++i) {
                    const size_t G = static_cast<size_t>(gapthread::kVirtualGapLengths[i % 4]);
                    if (wins[i].size() < 2 * fl + G) continue;
                    vlen[i] = static_cast<int>(G);
                    indexControl(wins[i], 0, fl, static_cast<uint32_t>(i));
                    indexControl(wins[i], fl + G, 2 * fl + G, static_cast<uint32_t>(i));
                }
                std::vector<std::vector<uint32_t>> cbucket(wins.size());
                {
                    std::vector<std::vector<std::vector<uint32_t>>> local(
                        static_cast<size_t>(threads), std::vector<std::vector<uint32_t>>(wins.size()));
                    const bool paired = reads.paired();
                    auto worker = [&](int tid) {
                        auto& mine = local[static_cast<size_t>(tid)];
                        for (size_t r = static_cast<size_t>(tid); r < reads.size(); r += static_cast<size_t>(threads)) {
                            uint32_t hit = kAmbiguousGap;
                            bool conflict = false;
                            auto probe = [&](const Kmer& km, uint32_t) {
                                if (conflict) return;
                                auto it = cIndex.find(km);
                                if (it == cIndex.end() || it->second == kAmbiguousGap) return;
                                if (hit == kAmbiguousGap) hit = it->second;
                                else if (hit != it->second) conflict = true;
                            };
                            if (hadInputN(r)) forEachKmer(reads, r, k, probe);
                            else forEachKmerRaw(reads, r, k, probe);
                            if (conflict || hit == kAmbiguousGap) continue;
                            mine[hit].push_back(static_cast<uint32_t>(r));
                            if (paired && reads.hasMate(r)) mine[hit].push_back(static_cast<uint32_t>(reads.mateOf(r)));
                        }
                    };
                    WorkerPool pool;
                    pool.reserve(static_cast<size_t>(threads));
                    for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
                    for (auto& th : pool) th.join();
                    for (size_t i = 0; i < wins.size(); ++i) {
                        for (int t = 0; t < threads; ++t) {
                            auto& v = local[static_cast<size_t>(t)][i];
                            cbucket[i].insert(cbucket[i].end(), v.begin(), v.end());
                        }
                        ::steady::sort(cbucket[i].begin(), cbucket[i].end());
                        cbucket[i].erase(std::unique(cbucket[i].begin(), cbucket[i].end()), cbucket[i].end());
                    }
                }
                std::atomic<size_t> next{0};
                auto calWorker = [&](int) {
                    Local loc;
                    gapthread::Counts words;
                    std::string path;
                    for (;;) {
                        const size_t i = next.fetch_add(1);
                        if (i >= wins.size()) break;
                        if (vlen[i] < 0) continue;
                        const std::vector<uint32_t>& pool = cbucket[i];
                        if (pool.size() < 4 || pool.size() > kMaxRecruits) continue;
                        const size_t G = static_cast<size_t>(vlen[i]);
                        const std::string L = wins[i].substr(0, fl), T = wins[i].substr(fl, G), R = wins[i].substr(fl + G, fl);
                        bool ok = false;
                        const Kmer seed = stringToKmer(L.substr(L.size() - static_cast<size_t>(k)), k, ok);
                        if (!ok) continue;
                        const Kmer target = stringToKmer(R.substr(0, static_cast<size_t>(k)), k, ok);
                        if (!ok) continue;
                        gapthread::ControlGap& c = ctl[i];
                        c.usable = true;
                        c.gapLen = static_cast<int>(G);
                        countPool(pool, k, loc.counts);
                        c.flankDepth = flankDepthOf(loc, L, R, threadW, [&](const Kmer& km) -> const uint32_t* {
                            const auto it = cIndex.find(km); return it == cIndex.end() ? nullptr : &it->second; });
                        if (threadW > 0) countWords(pool, threadW, words);
                        // The true path: every k-mer that touches the virtual gap or a junction.
                        {
                            const std::string seg = wins[i].substr(fl - static_cast<size_t>(k) + 1, G + 2 * static_cast<size_t>(k) - 1);
                            uint16_t weakest = UINT16_MAX;
                            Kmer fwd = 0;
                            int valid = 0;
                            for (const char ch : seg) {
                                const int b = baseCode(ch);
                                if (b < 0) { weakest = 0; break; }
                                fwd = pushBack(fwd, b, k);
                                if (++valid < k) continue;
                                weakest = std::min(weakest, loc.at(fwd, k));
                            }
                            c.trueWeakest = weakest == UINT16_MAX ? 0 : weakest;
                            c.trueWeakestWord = threadW > 0 ? gapthread::weakestWord(words, threadW, k, L, T, R) : 0;
                        }
                        Walker w{loc, k, target, static_cast<uint32_t>(k),
                                 static_cast<uint32_t>(G) + static_cast<uint32_t>(kSlackBases) + static_cast<uint32_t>(k),
                                 static_cast<uint16_t>(2), 0, {}};
                        path.clear();
                        w.walk(seed, path, kCountCeil);
                        for (const Solution& sol : w.solutions) {
                            if (sol.seq == T) { c.truePathFound = true; continue; }
                            c.falseWeakest.push_back(sol.weakest);
                            c.falseWeakestWord.push_back(
                                threadW > 0 ? gapthread::weakestWord(words, threadW, k, L, sol.seq, R) : static_cast<uint16_t>(0));
                        }
                    }
                };
                WorkerPool pool;
                pool.reserve(static_cast<size_t>(threads));
                for (int t = 0; t < threads; ++t) pool.emplace_back(calWorker, t);
                for (auto& th : pool) th.join();
            }
            threadCal = gapthread::calibrate(ctl);
            int trueFound = 0;
            for (const gapthread::ControlGap& c : ctl) trueFound += c.usable && c.truePathFound ? 1 : 0;
            std::fprintf(stderr,
                "[gapfill-thread-cal] thread=%d domcal=%d W=%d medianReadLen=%d assemblyK=%d controls=%d usable=%d "
                "truePathFound=%d falsePaths=%d falseThreaded=%d q=%.4f fW=%u basis=%s trueThreadless=%d "
                "trueWeakestWMedian=%.0f r99=%.2f n99=%.0f flankDepth=%.1f flankLogSd=%.3f flankControls=%d alpha=%g "
                "minControls=%d\n",
                threadMode, domCal ? 1 : 0, threadW, medianLen, threadCtx ? threadCtx->assemblyK : 0, threadCal.controls,
                threadCal.usable, trueFound, threadCal.falsePaths, threadCal.falseThreaded, threadCal.q,
                static_cast<unsigned>(threadCal.wordFloor), threadCal.prior ? "prior" : "controls", threadCal.trueThreadless,
                threadCal.trueWordMedian, threadCal.r99, threadCal.n99,
                threadCal.flankControls > 0 ? std::exp(threadCal.flankLogMean) : 0.0, threadCal.flankLogSd, threadCal.flankControls,
                gapthread::kAlpha, gapthread::kMinControls);
        }
        // GT, gap by gap in gap order.
        size_t nThreadClosed = 0, nThreadWould = 0;
        for (size_t g : gtGaps) {
            const Gap& gp = gaps[g];
            const std::string& s = contigs[gp.contig];
            ThreadRow row;
            row.gap = g;
            row.floor = relOf[g].floor;
            if (threadW > 0) {
                const size_t ls = gp.start > static_cast<uint32_t>(flank) ? gp.start - static_cast<uint32_t>(flank) : 0;
                const std::string left = s.substr(ls, gp.start - ls);
                const std::string right = s.substr(gp.start + gp.len, static_cast<size_t>(flank));
                Local loc;
                gapthread::Counts words;
                countPool(bucket[g], k, loc.counts);
                countWords(bucket[g], threadW, words);
                const uint32_t maxLen = gp.len + static_cast<uint32_t>(kSlackBases) + static_cast<uint32_t>(k);
                const gapthread::Search atFloor = gapthread::threadWalk(loc.counts, words, k, threadW, left, right, maxLen,
                                                                        row.floor, threadCal.wordFloor, kMaxExpansions, kMaxSolutions);
                // The single-read search runs at the lowest k-mer floor a path can be walked at:
                // the ladder's floor is a share of the pool's depth, and in a pool of several
                // copies it prunes a thinly covered true path before it can be a runner-up.
                const uint16_t floorOne = std::min(row.floor, gapthread::kSingleReadFloor);
                const gapthread::Search atOne = gapthread::threadWalk(loc.counts, words, k, threadW, left, right, maxLen,
                                                                      floorOne, 1, kMaxExpansions, kMaxSolutions);
                row.v = gapthread::decide(atFloor, atOne);
                // The second stage: are the flanks this locus's alone, and could the true path be hidden?
                row.flankDepth = flankDepthOf(loc, left, right, threadW, flankGap);
                gapthread::certify(row.v, threadCal, row.flankDepth);
                row.expansions = atFloor.expansions;
                row.expansionsAtOne = atOne.expansions;
                row.truncated = !atFloor.complete();
                row.truncatedAtOne = !atOne.complete();
            } else {
                row.v.reason = "no_thread_word";
            }
            const bool would = row.v.kind == gapthread::Verdict::WouldClose;
            if (would) ++nThreadWould;
            // A closure that would claim bases a neighbouring closure of the ladder (a back-off
            // closure replaces flank bases too) already holds is dropped: GT never undoes a
            // closure the release made. The test is cancelBackoffClashes()'s, against the nearest
            // closed gap on either side.
            if (would && threadMode == 1) {
                for (size_t p = g; p-- > 0 && gaps[p].contig == gp.contig;) {
                    if (!closed[p]) continue;
                    row.clash = static_cast<uint64_t>(gp.start) < static_cast<uint64_t>(repStart[p]) + repLen[p] + static_cast<uint64_t>(k);
                    break;
                }
                for (size_t q = g + 1; !row.clash && q < gaps.size() && gaps[q].contig == gp.contig; ++q) {
                    if (!closed[q]) continue;
                    row.clash = static_cast<uint64_t>(repStart[q]) < static_cast<uint64_t>(gp.start) + gp.len + static_cast<uint64_t>(k);
                    break;
                }
                if (row.clash) row.v.reason = "clashes_with_neighbouring_closure";
            }
            if (would && threadMode == 1 && !row.clash) {
                fill[g] = row.v.fill;
                closed[g] = 1;
                repStart[g] = gp.start;
                repLen[g] = gp.len;
                backedOff[g] = 0;
                nAmbiguous.fetch_sub(1);   // the release counted this gap as ambiguous
                if (ledgerOn) gapAudit[g].why = "closed_by_thread_word";
                row.applied = true;
                ++nThreadClosed;
            }
            std::fprintf(stderr,
                "[gapfill-thread] gap=%u:%u+%u release=%s floor=%u W=%d fW=%u solutions=%zu solutionsAt1=%zu expansions=%d "
                "expansionsAt1=%d incomplete=%d incompleteAt1=%d weakest31=%u weakestW=%u runnerUpW=%u fill=%zu reads=%zu "
                "flankDepth=%.0f pShared=%.5f pHidden=%.5f risk=%.5f verdict=%s reason=%s mode=%s\n",
                gp.contig, gp.start, gp.len, relOf[g].why, static_cast<unsigned>(row.floor), threadW,
                static_cast<unsigned>(threadCal.wordFloor), row.v.solutions, row.v.solutionsAtOne, row.expansions,
                row.expansionsAtOne, row.truncated ? 1 : 0, row.truncatedAtOne ? 1 : 0, static_cast<unsigned>(row.v.weakest),
                static_cast<unsigned>(row.v.weakestWord), static_cast<unsigned>(row.v.runnerUpWord), row.v.fill.size(),
                bucket[g].size(), row.flankDepth, row.v.pShared, row.v.pHidden, row.v.risk, row.v.name(), row.v.reason,
                threadMode == 1 ? "decide" : "audit");
            threadRows.push_back(std::move(row));
        }
        if (threadMode != 0)
            std::fprintf(stderr, "[gapfill-thread-result] mode=%d W=%d fW=%u basis=%s triggered=%zu wouldClose=%zu closed=%zu\n",
                         threadMode, threadW, static_cast<unsigned>(threadCal.wordFloor), threadCal.prior ? "prior" : "controls",
                         gtGaps.size(), nThreadWould, nThreadClosed);
        // DC: audit only.
        for (size_t g : dcGaps) {
            const LadderResult& r = relOf[g];
            DomRow row;
            row.gap = g;
            row.best = r.bestWeakest;
            row.runnerUp = r.runnerUpWeakest;
            row.releaseClosed = r.closed;
            row.calibratedClosed = gapthread::calibratedDominant(row.best, row.runnerUp, threadCal);
            std::fprintf(stderr,
                "[gapfill-domcal] gap=%u:%u+%u solutions=%zu floor=%u best=%.0f runnerUp=%.0f ratio=%.2f r99=%.2f n99=%.0f "
                "basis=%s release=%s releaseReason=%s calibrated=%s\n",
                gaps[g].contig, gaps[g].start, gaps[g].len, r.solutions, static_cast<unsigned>(r.floor), row.best, row.runnerUp,
                row.runnerUp > 0 ? row.best / row.runnerUp : 0.0, threadCal.r99, threadCal.n99,
                threadCal.prior ? "prior" : "controls", row.releaseClosed ? "closed" : "ambiguous", r.why,
                row.calibratedClosed ? "closed" : "ambiguous");
            domRows.push_back(row);
        }
        if (domCal) {
            size_t differ = 0;
            for (const DomRow& d : domRows) differ += d.releaseClosed != d.calibratedClosed ? 1 : 0;
            std::fprintf(stderr, "[gapfill-domcal-result] gaps=%zu differ=%zu r99=%.2f n99=%.0f basis=%s\n", domRows.size(), differ,
                         threadCal.r99, threadCal.n99, threadCal.prior ? "prior" : "controls");
        }
    }
    // ---- end R2 ----------------------------------------------------------------------------
    // TESSERACT_GAPFILL_COPY (gapfill_copy.h): every gap again, from its own fragments only.
    const int copyMode = static_cast<int>(env::integer("TESSERACT_GAPFILL_COPY", 0));
    if (copyMode != 0 && threadCtx) {
        std::vector<gapcopy::Place> places(gaps.size());
        for (size_t g = 0; g < gaps.size(); ++g) {
            places[g].contig = gaps[g].contig;
            places[g].start = gaps[g].start;
            places[g].len = gaps[g].len;
            if (check && runOf[g] < check->known.size()) {
                places[g].knownLeft = check->known[runOf[g]].left;
                places[g].knownRight = check->known[runOf[g]].right;
            }
        }
        gapcopy::Learned learned;
        gapcopy::Insert insert;
        insert.mean = threadCtx->insertMean;
        insert.sd = threadCtx->insertSd;
        const std::vector<gapcopy::Outcome> own = gapcopy::run(contigs, reads, places, threadCtx->copyControls, insert, threads, learned, threadCtx->spentFragments);
        size_t nOpen = 0, nClosed = 0, nSame = 0, nOther = 0, nClash = 0, nDoubted = 0;
        for (size_t g = 0; g < gaps.size(); ++g) {
            const gapcopy::Outcome& o = own[g];
            const gapcopy::Verdict& v = o.v;
            const Gap& gp = gaps[g];
            const char* did = "open";
            if (!closed[g]) ++nOpen;
            else if (!v.close && v.carried >= gapcopy::kMolecules && (v.other > gapcopy::kMaxRisk || v.second > gapcopy::kMaxRisk)) {
                did = "kept_doubted";      // the ladder's closure stands, but its own fragments show another one as well
                ++nDoubted;
            } else did = "kept";
            bool same = false;
            if (v.close && closed[g]) {
                // The closure above and this one, over the bases both replace.
                const std::string& s = contigs[gp.contig];
                const size_t from = std::min(repStart[g], o.repStart), to = std::max(repStart[g] + repLen[g], o.repStart + o.repLen);
                const std::string x = s.substr(from, repStart[g] - from) + fill[g] + s.substr(repStart[g] + repLen[g], to - repStart[g] - repLen[g]);
                const std::string y = s.substr(from, o.repStart - from) + o.bases + s.substr(o.repStart + o.repLen, to - o.repStart - o.repLen);
                same = x == y;
            }
            if (same) { ++nSame; did = "same"; }
            else if (v.close) {
                // The closure above took the deepest way between the flanks, whichever copy it belongs to. This one
                // comes from the fragments of this place and passed the library's own test: where they differ it stands.
                // A neighbour's closure may replace flank bases this one needs.
                bool clash = false;
                for (size_t p = g; p-- > 0 && gaps[p].contig == gp.contig;) {
                    if (!closed[p]) continue;
                    clash = static_cast<uint64_t>(o.repStart) < static_cast<uint64_t>(repStart[p]) + repLen[p] + static_cast<uint64_t>(k);
                    break;
                }
                for (size_t q = g + 1; !clash && q < gaps.size() && gaps[q].contig == gp.contig; ++q) {
                    if (!closed[q]) continue;
                    clash = static_cast<uint64_t>(repStart[q]) < static_cast<uint64_t>(o.repStart) + o.repLen + static_cast<uint64_t>(k);
                    break;
                }
                if (clash) { ++nClash; did = "clash"; }
                else {
                    if (closed[g]) { ++nOther; did = copyMode == 1 ? "replaced" : "would_replace"; }
                    else { ++nClosed; did = copyMode == 1 ? "closed" : "would_close"; }
                    if (copyMode == 1) {
                        if (!closed[g]) {          // the ladder counted this gap as open
                            if (leftAs[g] == kLeftThin) --nThinPool;
                            else if (leftAs[g] == kLeftAmbiguous) --nAmbiguous;
                            else if (leftAs[g] != kLeftNot) { --nNoPath; if (leftAs[g] == kLeftBudget) --nBudget; }
                        }
                        ownFill[g] = 1;
                        closed[g] = 1;
                        fill[g] = o.bases;
                        repStart[g] = o.repStart;
                        repLen[g] = o.repLen;
                        backedOff[g] = 0;
                        if (ledgerOn) gapAudit[g].why = "closed_by_own_fragments";
                    }
                }
            }
            std::fprintf(stderr, "[gapfill-copy] gap=%u:%u+%u did=%s why=%s gap_length=%d fragments=%zu word=%d floor=%d ways=%zu "
                         "carried=%d fresh=%d linked=%d across=%d contrary=%d unfit=%d/%d rival=%d wrong_bases=%.2f other=%.2e second=%.2e unseen=%.2e foreign=%.2e risk=%.2e "
                         "fill=%zu weak=%zu drop=%d+%d\n",
                         gp.contig, gp.start, gp.len, did, v.why, v.gap, v.locusFragments, v.word, v.floor, v.candidates, v.carried, v.fresh, v.linked, v.across,
                         v.contrary, v.unfit, v.informative, v.rival, v.wrongBases, v.other, v.second, v.unseen, v.foreign, v.risk, v.fill.size(),
                         static_cast<size_t>(std::count(v.weak.begin(), v.weak.end(), 1)), v.dropLeft, v.dropRight);
        }
        // Bases that one fragment holds, or that are disputed, are written in lower case, like those of a
        // one-fragment bridge. The marks are found again by the bases on either side, as they are written.
        size_t nMarked = 0, nUnmarked = 0;
        for (size_t g = 0; threadCtx->copyJunctions && g < gaps.size(); ++g) {
            const std::vector<uint8_t>& weak = own[g].weak;
            if (!ownFill[g] || std::find(weak.begin(), weak.end(), 1) == weak.end()) continue;
            constexpr size_t kMark = 60, kLeast = 31;
            const std::string& s = contigs[gaps[g].contig];
            const size_t at = repStart[g], end = at + repLen[g];
            size_t lo = at > kMark ? at - kMark : 0, hi = std::min(s.size(), end + kMark);
            if (g > 0 && gaps[g - 1].contig == gaps[g].contig)
                lo = std::max<size_t>(lo, closed[g - 1] ? repStart[g - 1] + repLen[g - 1] : gaps[g - 1].start + gaps[g - 1].len);
            if (g + 1 < gaps.size() && gaps[g + 1].contig == gaps[g].contig)
                hi = std::min<size_t>(hi, closed[g + 1] ? repStart[g + 1] : gaps[g + 1].start);
            if (lo + kLeast > at || end + kLeast > hi) { ++nUnmarked; continue; }
            dsingle::Junction j;
            j.left = s.substr(lo, at - lo);
            j.right = s.substr(end, hi - end);
            j.gap = own[g].bases;
            j.weak = weak;
            j.stage = "gapfill_copy";
            j.row = "one_fragment_or_disputed";
            threadCtx->copyJunctions->push_back(std::move(j));
            ++nMarked;
        }
        std::fprintf(stderr, "[gapfill-copy-result] mode=%d gaps=%zu open=%zu closed=%zu same=%zu replaced=%zu clash=%zu kept_doubted=%zu "
                     "marked=%zu unmarked=%zu %s\n", copyMode,
                     gaps.size(), nOpen, nClosed, nSame, nOther, nClash, nDoubted, nMarked, nUnmarked, learned.line.c_str());
    }
    // TESSERACT_WEAK_KMER (fill_check.h): a closure must not overwrite bases the graph had here,
    // unless the reads that show them are few enough to be damaged copies of what it writes, or
    // what it writes is no deeper than one replicon can be here.
    if (check && check->mode > 0) {
        size_t looked = 0, changed = 0, withdrawn = 0;
        for (size_t gi = 0; gi < gaps.size(); ++gi) {
            if (!closed[gi]) continue;
            ++looked;
            static const fillcheck::Known nothing;
            const fillcheck::Known& known = runOf[gi] < check->known.size() ? check->known[runOf[gi]] : nothing;
            const std::vector<fillcheck::Word> words =
                fillcheck::changedWords(contigs[gaps[gi].contig], gaps[gi].start, gaps[gi].len, repStart[gi], repLen[gi],
                                        fill[gi], known, k);
            if (words.empty()) continue;
            ++changed;
            struct Seen { int fragments = 0; size_t last = SIZE_MAX; };
            std::unordered_map<Kmer, Seen, KmerHasher> seen;
            bool okw = false;
            auto keyOf = [&](const std::string& w) { return canonical(stringToKmer(w, k, okw), k); };
            for (const fillcheck::Word& w : words) { seen[keyOf(w.was)]; seen[keyOf(w.now)]; }
            for (uint32_t r : bucket[gi]) {
                // One fragment counts once: overlapping mates spell the same molecule.
                const size_t frag = reads.hasMate(r) ? static_cast<size_t>(r) >> 1 : static_cast<size_t>(r) + reads.size();
                auto note = [&](const Kmer& km, uint32_t) {
                    auto it = seen.find(km);
                    if (it != seen.end() && it->second.last != frag) { it->second.last = frag; ++it->second.fragments; }
                };
                if (hadInputN(r)) forEachKmer(reads, r, k, note);
                else forEachKmerRaw(reads, r, k, note);
            }
            double least = 1.0, deeper = 1.0;   // of the word that refuses, else of the worst word
            bool refuse = false;
            int was = 0, now = 0, differ = 0;
            for (const fillcheck::Word& w : words) {
                const int a = seen[keyOf(w.was)].fragments, b = seen[keyOf(w.now)].fragments;
                const double t = fillcheck::damageTail(a, b, w.differ, check->errorRate);
                const double d = fillcheck::deeperTail(a, b);
                const bool foreign = t <= weakk::maxFalse() && d <= weakk::maxFalse();
                if ((foreign && !refuse) || (foreign == refuse && t < least)) {
                    least = t; deeper = d; was = a; now = b; differ = w.differ;
                }
                refuse = refuse || foreign;
            }
            std::fprintf(stderr, "[gapfill-check] mode=%d gap=%u:%u+%u fill=%zu trimmed=%u known=%zu words=%zu was=%d now=%d "
                         "differ=%d damage=%.2e deeper=%.2e verdict=%s\n", check->mode, gaps[gi].contig, gaps[gi].start, gaps[gi].len,
                         fill[gi].size(), repLen[gi] - gaps[gi].len, known.left.size() + known.right.size(), words.size(),
                         was, now, differ, least, deeper,
                         refuse ? "contradicts" : least <= weakk::maxFalse() ? "like_depth" : "damage");
            if (!refuse) continue;
            ++withdrawn;
            if (check->mode != 1) continue;
            if (check->tips)
                for (fillcheck::Tip& t : fillcheck::disputedTips(contigs[gaps[gi].contig], gaps[gi].contig, gaps[gi].start,
                                                                 gaps[gi].len, repStart[gi], repLen[gi], fill[gi], known))
                    check->tips->push_back(std::move(t));
            closed[gi] = 0;
            backedOff[gi] = 0;
            if (ovlJoined[gi]) { ovlJoined[gi] = 0; --nOvlJoined; }
            ++nAmbiguous;
            if (ledgerOn) gapAudit[gi].why = "closure_contradicts_assembled_bases";
        }
        std::fprintf(stderr, "[gapfill-check-result] mode=%d closures=%zu changing=%zu contradicting=%zu error_rate=%.2e\n",
                     check->mode, looked, changed, withdrawn, check->errorRate);
    }
    // A back-off closure replaces flank bases as well as Ns, so two gaps a few dozen bases
    // apart could claim the same bases. A dropped closure is counted as the release attempt
    // left that gap.
    if (backoff > 0) {
        std::vector<Replacement> reps(gaps.size());
        for (size_t gi = 0; gi < gaps.size(); ++gi) {
            reps[gi] = {gaps[gi].contig, repStart[gi], repLen[gi], backedOff[gi] != 0, closed[gi] != 0};
        }
        stats.backoffCancelled = cancelBackoffClashes(reps, k);
        for (size_t gi = 0; gi < gaps.size(); ++gi) {
            if (!closed[gi] || reps[gi].closed) continue;
            closed[gi] = 0;
            if (ledgerOn) gapAudit[gi].why = "backoff_closure_clashes_with_neighbour";
            if (ovlJoined[gi]) { ovlJoined[gi] = 0; --nOvlJoined; }
            if (backedOff[gi] == 1) ++nAmbiguous;
            else {
                ++nNoPath;
                if (backedOff[gi] == 3) ++nBudget;
            }
            backedOff[gi] = 0;
        }
    }
    stats.gapsAmbiguous = nAmbiguous.load();
    stats.gapsNoPath = nNoPath.load() + nThinPool.load();
    stats.gapsThinPool = nThinPool.load();
    stats.gapsOutOfBudget = nBudget.load();
    stats.seedBelowFloor = nSeedGone.load();
    stats.targetBelowFloor = nTargetGone.load();
    stats.gapsTruncated = nTruncated.load();
    stats.gapsTruncatedAccepted = nTruncAccepted.load();
    stats.gapsTruncatedRefused = nTruncRefused.load();
    stats.gapsCapped = nCapped.load();
    stats.gapsCappedAccepted = nCappedAccepted.load();
    stats.seedBackedOff = nSeedBackedOff.load();
    stats.targetBackedOff = nTargetBackedOff.load();
    stats.backoffAttempts = nAttempts.load();
    if (backoffUnspanned)   // printed only when the flag is on, so default logs are unchanged
        std::fprintf(stderr, "[gapfill-unspanned] enabled=1 tried=%zu closed=%zu\n",
                     nUnspannedTried.load(), nUnspannedClosed.load());
    if (floor1)
        std::fprintf(stderr, "[gapfill-floor1] enabled=1 maxFill=%zu voteK=%d tried=%zu closed=%zu vetoed=%zu "
                     "unthreaded=%zu\n",
                     kFloor1MaxFill, kFloor1VoteK, nFloor1Tried.load(), nFloor1Closed.load(),
                     nFloor1Vetoed.load(), nFloor1Unthreaded.load());
    if (overlapJoin)   // printed only when the flag is on
        std::fprintf(stderr, "[gapfill-overlap] enabled=1 minOverlap=%zu tried=%zu joined=%zu ambiguous=%zu tie=%zu edits=%zu\n",
                     kOvlMin, nOvlTried.load(), nOvlJoined.load(), nOvlAmbiguous.load(), nOvlTie.load(), nOvlEdits.load());
    if (multiK)   // printed only when the flag is on, so default logs are unchanged
        std::fprintf(stderr, "[gapfill-multik] enabled=1 ks=25,21 tried=%zu closed=%zu vetoed=%zu\n",
                     nMultiKTried.load(), nMultiKClosed.load(), nMultiKVetoed.load());
    if (localFloor)   // printed only when the flag is on
        std::fprintf(stderr, "[gapfill-localfloor] enabled=1 fraction=0.12 minFloor=2 cap=none role=second_opinion\n");
    if (proveTruncated)   // printed only when the flag is on
        std::fprintf(stderr, "[gapfill-prove] enabled=1 strictBudget=%d tried=%zu closed=%zu dominance=%.1f\n",
                     strictBudget ? 1 : 0, nProofTried.load(), nProofClosed.load(), kDominanceRatio);
    if (ledgerOn) {
        // M10: one row per gap. A gap has no graph node: from_node = to_node = the index of
        // the scaffold among the sequences given to the closer, from_end/to_end unset.
        // pairs_from = weakest k-mer count on the chosen path, rival_pairs = the runner-up
        // path's, thread_reads = reads recruited to the gap's pool; the split column carries
        // the gap's position and the deciding search's numbers.
        for (size_t gi = 0; gi < gaps.size(); ++gi) {
            const GapAudit& ga = gapAudit[gi];
            char detail[192];
            std::snprintf(detail, sizeof detail, "gap=%u+%u;fill=%zu;floor=%u;solutions=%zu;expansions=%d",
                          gaps[gi].start, gaps[gi].len, closed[gi] ? fill[gi].size() : static_cast<size_t>(0),
                          static_cast<unsigned>(ga.floor), ga.solutions, ga.expansions);
            // The gap has no unitig: its key is that of the k-mers either side of the Ns.
            const std::string& cs = contigs[gaps[gi].contig];
            const size_t kk = static_cast<size_t>(k);
            const size_t gs = gaps[gi].start, ge = static_cast<size_t>(gaps[gi].start) + gaps[gi].len;
            const std::string_view lk = gs >= kk && gs <= cs.size() ? std::string_view(cs).substr(gs - kk, kk) : std::string_view();
            const std::string_view rk = ge <= cs.size() ? std::string_view(cs).substr(ge, kk) : std::string_view();
            const uint64_t gkey = (!lk.empty() && !rk.empty()) ? ledger::key::flanks(lk, rk, k) : 0;
            ledger::join(k, "gapfill", gaps[gi].contig, -1, gaps[gi].contig, -1,
                         ga.bestWeakest > 0 ? static_cast<double>(ga.bestWeakest) : ledger::kNA, ledger::kNA, -1,
                         ga.solutions > 1 ? static_cast<double>(ga.runnerUpWeakest) : ledger::kNA,
                         static_cast<long long>(ga.reads), detail, closed[gi] ? "accept" : "refuse",
                         ga.why ? ga.why : "not_attempted", gkey);
            if (dmaudit::on()) {   // v1.8 SC: matrix audit, reads only
                dm::Features gf;
                gf.gap_kind = 2;   // gap_fill
                gf.len_bp = static_cast<double>(gaps[gi].len);
                if (ga.bestWeakest > 0) gf.fill_depth = static_cast<double>(ga.bestWeakest);
                if (ga.solutions > 1 && ga.bestWeakest > 0) gf.alt_ratio = static_cast<double>(ga.runnerUpWeakest) / ga.bestWeakest;
                else if (ga.solutions <= 1) gf.alt_ratio = 0.0;
                dmaudit::gap("gapfill", k, 0, gaps[gi].contig, -1, gaps[gi].contig, -1, gkey,
                             closed[gi] ? "accept" : "refuse", gf, [&]() {
                    dmaudit::ObjectSeq o;
                    o.a = gs > 150 ? cs.substr(gs - 150, 150) : cs.substr(0, gs);
                    o.b = ge < cs.size() ? cs.substr(ge, 150) : std::string();
                    return o;
                });
            }
        }
        // R2: one row per gap GT re-examined and per gap DC audited, after the gap rows.
        auto gapKey = [&](size_t gi) -> uint64_t {
            const std::string& cs = contigs[gaps[gi].contig];
            const size_t kk = static_cast<size_t>(k);
            const size_t gs = gaps[gi].start, ge = static_cast<size_t>(gaps[gi].start) + gaps[gi].len;
            const std::string_view lk = gs >= kk && gs <= cs.size() ? std::string_view(cs).substr(gs - kk, kk) : std::string_view();
            const std::string_view rk = ge <= cs.size() ? std::string_view(cs).substr(ge, kk) : std::string_view();
            return (!lk.empty() && !rk.empty()) ? ledger::key::flanks(lk, rk, k) : 0;
        };
        for (const ThreadRow& tr : threadRows) {
            const size_t gi = tr.gap;
            char detail[256], why[160];
            std::snprintf(detail, sizeof detail, "gap=%u+%u;fill=%zu;floor=%u;W=%d;fW=%u;solutions=%zu;solutionsAt1=%zu;"
                          "expansions=%d;weakest31=%u;weakestW=%u;runnerUpW=%u",
                          gaps[gi].start, gaps[gi].len, tr.v.fill.size(), static_cast<unsigned>(tr.floor), threadW,
                          static_cast<unsigned>(threadCal.wordFloor), tr.v.solutions, tr.v.solutionsAtOne, tr.expansions,
                          static_cast<unsigned>(tr.v.weakest), static_cast<unsigned>(tr.v.weakestWord),
                          static_cast<unsigned>(tr.v.runnerUpWord));
            std::snprintf(why, sizeof why, "gapfill_thread:%s;verdict=%s;mode=%s;basis=%s", tr.v.reason, tr.v.name(),
                          threadMode == 1 ? "decide" : "audit", threadCal.prior ? "prior" : "controls");
            const bool would = tr.v.kind == gapthread::Verdict::WouldClose;
            ledger::join(k, "gapfill_thread", gaps[gi].contig, -1, gaps[gi].contig, -1,
                         tr.v.weakestWord > 0 ? static_cast<double>(tr.v.weakestWord) : ledger::kNA, ledger::kNA, -1,
                         tr.v.solutionsAtOne > 0 || tr.v.solutions > 1 ? static_cast<double>(tr.v.runnerUpWord) : ledger::kNA,
                         static_cast<long long>(bucket[gi].size()), detail,
                         tr.applied ? "close" : would ? "would_close" : "refuse", why, gapKey(gi));
        }
        for (const DomRow& dr : domRows) {
            const size_t gi = dr.gap;
            char detail[192], why[128];
            std::snprintf(detail, sizeof detail, "gap=%u+%u;best=%.0f;runnerUp=%.0f;ratio=%.2f;r99=%.2f;n99=%.0f",
                          gaps[gi].start, gaps[gi].len, dr.best, dr.runnerUp, dr.runnerUp > 0 ? dr.best / dr.runnerUp : 0.0,
                          threadCal.r99, threadCal.n99);
            std::snprintf(why, sizeof why, "gapfill_domcal:release=%s;calibrated=%s;basis=%s", dr.releaseClosed ? "closed" : "ambiguous",
                          dr.calibratedClosed ? "closed" : "ambiguous", threadCal.prior ? "prior" : "controls");
            ledger::join(k, "gapfill_domcal", gaps[gi].contig, -1, gaps[gi].contig, -1, dr.best, ledger::kNA, -1, dr.runnerUp,
                         static_cast<long long>(bucket[gi].size()), detail, "audit", why, gapKey(gi));
        }
    }
    stats.kmersSkippedInputN = nKmersSkippedInputN.load();
    stats.searches = nSearches.load();
    const size_t nWorked = gaps.size() - nThinPool.load();
    stats.meanLocalDepth = nWorked ? static_cast<double>(dbgDepth.load()) / static_cast<double>(nWorked) : 0;
    stats.meanFloor = nWorked ? static_cast<double>(dbgFloor.load()) / static_cast<double>(nWorked) : 0;

    // ---- 5. splice -------------------------------------------------------
    // Right to left, so an edit never moves a gap that has not been done yet.
    for (size_t gi = gaps.size(); gi-- > 0;) {
        if (!closed[gi]) continue;
        Gap& gp = gaps[gi];
        contigs[gp.contig].replace(repStart[gi], repLen[gi], fill[gi]);
        ++stats.gapsClosed;
        stats.nBasesRemoved += gp.len;
        stats.basesInserted += fill[gi].size();
        if (backedOff[gi] && !ovlJoined[gi]) {
            stats.trimmedBp += repLen[gi] - gp.len;
            ++stats.closedAfterBackoff;
        }
        if (ownFill[gi]) stats.trimmedBp += repLen[gi] - gp.len;
    }

    stats.seconds = timer.elapsed();
    return stats;
}

}  // namespace ts
