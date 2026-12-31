// Emission-stage post-processing, factored out of Assembler::run so it can be tested:
// exact-containment dedup, the split of scaffolds into contigs at every N, the terminal
// dovetail trim, and the auxiliary AGP / GFA path records. With every TESSERACT_FIX_* switch
// off (TESSERACT_FIXES=0; since 1.4.0 the umbrella is on when unset) each function reproduces
// the release 1.3.0 behaviour exactly.
//
// emission fixes in here (the 1.4 defect list, 2026-09-25):
//   fix 37  dedup prefilter (output-neutral, unconditional)
//   fix 10  TESSERACT_FIX_BOUNDARY_SAFE_TRIM  -- one victim per physical overlap; keep k-1
//   fix 22  TESSERACT_FIX_TRIM_COPY_GUARD     -- copy-number-aware victim choice with evidence
//   fix 25  TESSERACT_FIX_SPLIT_POSTPROCESS   -- per-piece coverage/tag, 2k floor, dedup
//   fix 26  TESSERACT_FIX_AGP_GFA_V2          -- AGP/P-lines describe the written contigs
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "gfa.h"
#include "graph.h"
#include "report.h"
#include "resolve.h"
#include "seqio.h"

namespace ts {
namespace certainty { struct Site; }

// ---- terminal dovetails (moved unchanged from assembler.cpp) -------------------------------
struct Dovetail {
    size_t a = 0, b = 0;        // a's suffix meets b's prefix, in orientation `bRc`
    size_t len = 0;
    bool bRc = false;
    bool aRc = false;           // the match used rc(a)'s suffix, i.e. a's 5' end
};

std::vector<Dovetail> findTerminalDovetails(const std::vector<std::string>& seqs,
                                            size_t minOverlap, size_t window, int threads = 1);

// ---- fix 37: exact containment with an exact negative prefilter -------------------------------
struct DedupStats {
    size_t queried = 0;          // sequences tested against the kept text
    size_t exactSearches = 0;    // of them and of their reverse complements, how often the filter could not say no
    size_t dropped = 0;
    size_t droppedBases = 0;
};

// Longest first (ties by sequence), each sequence that occurs exactly, on either strand,
// inside the concatenation of the sequences kept before it is marked contained. Protected
// sequences are never dropped; `candidate`, when given, limits which may be dropped (the rest
// are kept and join the text). Identical decisions to the release loop: a window filter over
// every 32-byte window of the kept text only skips a find that cannot succeed, and strings shorter
// than a window are looked for all together, on `threads` threads.
std::vector<char> markContained(const std::vector<std::string>& seqs,
                                const std::vector<char>& protectedSeq,
                                const std::vector<char>* candidate, DedupStats* stats, int threads = 1);

// ---- the split at every N ------------------------------------------------------------------
struct EmitPiece {
    size_t scaffold = 0;          // index of the scaffold record it comes from
    size_t ordinal = 0;           // 0-based piece number inside that scaffold
    size_t piecesInScaffold = 1;
    size_t objBegin = 0, objEnd = 0;   // [begin, end) inside the scaffold, before trimming
    std::string seq;              // the record as written (after trimming)
    std::string tag;
    double cov = 0;
    std::string cutFrontSeq, cutBackSeq;   // bases the terminal trim removed, in piece orientation
    // Of a record that was left out because another one holds it, where that is known (certain_ends.h): the piece whose record that is (from the
    // number of pieces on: one of owncopy::Result::made), where the letters that the scaffold still shows stand in it, and on which strand.
    size_t heldIn = SIZE_MAX, heldAt = 0;
    bool heldTurned = false;
    uint8_t drop = 0;             // 0 written; 1 below the length floor, 2 exact duplicate (fix 25), 3 like 2, and its scaffold has gone (giveUpHeldTwice), 4 a shared piece that every owner has as its own copy: its scaffold stays but for the k - 1 letters that are the end of an arm, too (cutFrontSeq or cutBackSeq), and scaffolds.agp shows it in one of them
    std::string name;             // final contigs.fasta name, once assigned
    std::vector<uint64_t> walk;   // its own walk, when the scaffold has none (one_place.h)
    // TESSERACT_OWN_COPY (own_copy.h): letters contigs.fasta has before and behind `seq`, and the walks they come from. No scaffold has them.
    std::string ownFront, ownBack;
    std::vector<uint64_t> ownFrontWalk, ownBackWalk;
    bool ownExact = true;         // the walks spell them, but for N
    GapNotes gap;                 // what is known of the gap before it in the scaffold (gap_note.h: places counted back from objBegin)
    size_t length() const { return ownFront.size() + seq.size() + ownBack.size(); }   // of the record
};

// Release split: maximal non-N runs of every scaffold ('N' and 'n' both split). `gaps`: what is known of the gaps, by scaffold.
std::vector<EmitPiece> splitAtGaps(const std::vector<std::string>& scaffolds,
                                   const std::vector<std::string>& tags,
                                   const std::vector<double>& covs,
                                   const std::vector<GapNotes>& gaps = {});

// ---- scaffold paths cut at their gap steps -------------------------------------------------
struct PathSegment {
    std::vector<uint64_t> oriented;
    double covWeighted = 0;       // sum of unitig coverage x unitig length (the resolver's weighting)
    double covLength = 0;
};
std::vector<PathSegment> pathSegments(const GfaPath& path, const UnitigGraph& g);
// Spelling of a walk: first unitig whole, each next one after its (k-1) overlap.
std::string spellWalk(const std::vector<uint64_t>& oriented, const UnitigGraph& g);
// Which piece of `scaffold` each segment ended up in, found by locating each segment's
// spelled suffix (the part rendered whatever the gap-flank rule) in order. Empty on failure.
std::vector<size_t> mapSegmentsToPieces(const std::string& scaffold,
                                        const std::vector<PathSegment>& segs,
                                        const UnitigGraph& g);

// ---- fix 25 ------------------------------------------------------------------------------------
struct SplitPostStats {
    bool enabled = false;
    size_t pieces = 0, multiPieceScaffolds = 0;
    size_t droppedShort = 0, droppedShortBp = 0;
    size_t droppedDup = 0, droppedDupBp = 0;
    size_t circularTagsDropped = 0;
    size_t covRelabelled = 0, covFallback = 0;
};
// `paths[i]` is scaffold i's walk (empty when it has none); `graph` may be null. `minLen`: the shortest contig the user asked for
// (--min-contig), 0 when none was: every letter of a scaffold then stands in some record, and scaffolds.agp can name it.
void splitPostprocess(std::vector<EmitPiece>& pieces, const std::vector<std::string>& scaffolds,
                      const std::vector<GfaPath>& paths, const UnitigGraph* graph,
                      const std::vector<char>& protectedScaffold, size_t minLen,
                      SplitPostStats& st, int threads = 1);
void logSplitPost(const SplitPostStats& st);

// ---- fix 10 / fix 22: the terminal dovetail trim -------------------------------------------------
// Evidence about one contig end holding a terminal segment (fix 22 stage 2).
struct EndEvidence {
    size_t consistent = 0;     // pairs anchored in the unique flank whose mate lies in the segment where predicted
    size_t inconsistent = 0;   // pairs predicted wholly inside the contig whose mate is not found there
    double copyRatio = 0;      // read k-mer depth of the segment / depth of the unique flank (0 = unknown)
    bool supported() const { return consistent >= 3 && inconsistent * 5 <= consistent + inconsistent; }
    bool contradicted() const { return inconsistent >= 3 && inconsistent * 2 > consistent + inconsistent; }
};
struct EndQuery {
    size_t seq = 0;
    bool front = false;        // the segment is at the sequence's 5' end
    size_t segLen = 0;
};
using EndEvidenceFn = std::function<std::vector<EndEvidence>(const std::vector<EndQuery>&)>;

struct TrimConfig {
    size_t minOverlap = 0;       // release: max(--trim-overlap, finalK)
    int k = 0;                   // final k
    bool boundarySafe = false;   // fix 10
    bool copyGuard = false;      // fix 22
    int threads = 1;
};
struct TrimStats {
    size_t trimmed = 0, trimmedBases = 0;
    // fix 10
    size_t boundaryBpKept = 0, equalLenFlips = 0, skippedByBoundary = 0;
    // fix 22
    size_t components = 0, nonBipartite = 0, guardDiffers = 0, guardApplied = 0;
    size_t evidenceSwitched = 0, evidenceRefused = 0, endsRescued = 0, releaseCutsAvoided = 0;
};
// Trims `seqs` in place. cutFront/cutBack receive the bases removed at each end. With both
// switches off this is the release loop byte for byte. `evidence` is consulted only by the
// copy guard; without it (or with an unusable insert model) the guard keeps release decisions.
TrimStats trimTerminalOverlaps(std::vector<std::string>& seqs, const TrimConfig& cfg,
                               std::vector<size_t>& cutFront, std::vector<size_t>& cutBack,
                               const EndEvidenceFn* evidence);
void logTrimCounters(const TrimConfig& cfg, const TrimStats& st);
// Which of these pieces are named circles, in the given order: the order of the texts that go with them, not that of the list.
std::vector<char> circlesOf(const std::vector<EmitPiece>& pieces, const std::vector<size_t>& order);
// contigs.fasta holds no letters twice: the trim takes a repeat from one of two contigs, and a piece between two gaps that another record
// holds whole is no record (drop 2). Here the scaffolds give both up as well: at an outer end the letters go, and the gap that led to them,
// beside a gap they become part of the gap, so that the distance stays. Then a scaffold is its contigs and its gaps, and no base of
// a contig stands in scaffolds.agp twice. A piece whose letters no record shows any more, because a later step changed the one that did, stays.
// A shared piece that every owner has as its own copy (drop 4) goes in the same way when a record holds its text between its copies: a join over the piece
// (depth_floor.h) has written it there, and scaffolds.agp would name those letters twice. While only copies hold it, it stays but for the end of the arm.
// `shared`: such joins were made. Without them it stays in every case.
// `judged` and `sites` (base_certainty.h) speak of the same texts and follow. For records that no later step changes; the contigs keep their
// letters. Returns how many scaffolds changed; one of which nothing is left is empty (dropEmptyScaffolds).
size_t giveUpHeldTwice(std::vector<EmitPiece>& pieces, std::vector<std::string>& scaffolds, std::vector<std::string>& judged,
                       std::vector<certainty::Site>& sites, int threads = 1, bool shared = false);
// Takes the empty scaffolds out of the count: pieces and sites get the new numbers. Returns the scaffolds that stay, by their old numbers; the
// caller shortens with keepOnly() whatever else goes by scaffold, `scaffolds` too. The pieces keep their places in the list.
std::vector<size_t> dropEmptyScaffolds(std::vector<EmitPiece>& pieces, const std::vector<std::string>& scaffolds, std::vector<certainty::Site>& sites);
template <class T> void keepOnly(const std::vector<size_t>& kept, std::vector<T>& v) {
    size_t n = 0;
    for (const size_t i : kept) if (i < v.size()) { if (n != i) v[n] = std::move(v[i]); ++n; }
    v.erase(v.begin() + static_cast<std::ptrdiff_t>(n), v.end());
}

// Read-pair evidence for the copy guard (fix 22 stage 2): one pass over the reads.
std::vector<EndEvidence> gatherEndEvidence(const std::vector<std::string>& seqs,
                                           const std::vector<EndQuery>& queries,
                                           const SequenceStore& reads, const InsertModel& insert,
                                           int threads);

// ---- fix 26: AGP and GFA paths that describe contigs.fasta ------------------------------------
struct AgpGfaStats {
    bool enabled = false;
    size_t w = 0, wPartner = 0, wUnlisted = 0, nPaired = 0, nUnspecified = 0;
    size_t u = 0, unknownOther = 0, repeats = 0;    // gap rows of type U; of an unknown length that is not written as 100 N, so that they are of type N; of gap type repeat
    size_t pEmitted = 0, pDropped = 0;
};
// A gap row of scaffolds.agp: letters [from, to) of a scaffold.
struct GapRow {
    size_t scaffold = 0, from = 0, to = 0;
    bool counted = false;         // letters that a contig gave up or that nothing bears out: their number is certain
    GapNote note;                 // of the whole row, unless counted
    bool typeU() const { return !counted && note.kind == GapNote::Length::Unknown && to - from == static_cast<size_t>(kUnknownGapN); }
};
// The rows of the gap [from, to) before a piece: an unknown length that is written as kUnknownGapN N gets a row of its own, everything else beside it
// is one row of a known length.
std::vector<GapRow> gapRows(size_t scaffold, size_t from, size_t to, const GapNotes& notes);
// Writes scaffolds.agp: every scaffold tiled by W rows naming contigs.fasta records (and, for
// bases the trim or the dedup removed from a piece, the record that still holds them) and by gap rows: U where the
// length is not known, else N; gap type repeat where a repeat stands in it, else scaffold. The evidence is paired-ends, and `modelEvidence` for a gap
// of which nothing is recorded. `rows`: takes the gap rows. `madeNames`: of the records of own copies (EmitPiece::heldIn). Returns false on an I/O error.
bool writeAgpV2(const std::string& path, const std::vector<std::string>& scaffolds,
                const std::vector<std::string>& scaffoldNames, const std::vector<EmitPiece>& pieces,
                const std::string& modelEvidence, AgpGfaStats& st, std::string& error, int threads = 1, std::vector<GapRow>* rows = nullptr,
                const std::vector<std::string>& madeNames = {});
// Writes gaps.tsv: what is known of every gap row of scaffolds.agp, in the same order and with the same places. '-': not known.
// `called`: the name in contigs.fasta of the letters [from, to) of a piece.
bool writeGapTable(const std::string& path, const std::vector<GapRow>& rows, const std::vector<std::string>& scaffoldNames,
                   const std::vector<EmitPiece>& pieces, const UnitigGraph& graph,
                   const std::function<std::string(const std::string&, size_t, size_t)>& called, std::string& error, int threads = 1);
// One P-line per written contig whose own walk spells it exactly; the rest are dropped. A scaffold without a walk
// may hold pieces with one of their own.
std::vector<GfaPath> contigPathsV2(const std::vector<std::string>& scaffolds,
                                   const std::vector<GfaPath>& paths, const UnitigGraph& g,
                                   const std::vector<EmitPiece>& pieces, AgpGfaStats& st);
void logAgpGfa(const AgpGfaStats& st);

// ---- fix 17 -------------------------------------------------------------------------------------
// Fills rep.contigPieces/contigTotal/contigLargest/contigN50 from the records contigs.fasta
// holds, and rep.scaffoldGaps with the number of N-runs of any length in the scaffolds.
void computeContigStats(const std::vector<std::string>& records,
                        const std::vector<std::string>& scaffolds, AssemblyReport& rep);

}  // namespace ts
