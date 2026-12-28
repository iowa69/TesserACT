// The decision ledger (v1.8, PLAN rule M10): one row per decision the engine takes on a graph
// node or on a join, with the numbers the decision was taken on. It is what lets a rule be
// audited after the run -- which nodes a relative rule removed and against which competitor,
// which joins were accepted on how many pairs and what the best rival had -- and what the
// evaluation module reads to label a junction.
//
// Off by default. With TESSERACT_LEDGER unset or 0, open() creates no file, enabled() is false
// and every call below returns after one relaxed atomic load: nothing is formatted, nothing is
// locked. Build an expensive argument (a per-source split string) only under `if
// (ledger::enabled())`. The ledger never changes a decision: it is report-only by construction,
// and the outputs of a run are byte-identical with it on or off.
//
// With TESSERACT_LEDGER=1, open(outDir) writes <outDir>/decisions.tsv: one header line, then
// one tab-separated row per call, in call order. The file is fully buffered (1 MiB) and every
// writer takes one mutex, so calls are safe from any thread; rows written from a parallel
// region are whole, but their relative order then depends on scheduling (`seq` records the
// order they were written in). A field with no value is a single ".". Tabs and line breaks
// inside a text argument are written as spaces.
//
// Columns of decisions.tsv, in order (27). The 27th column (obj_key) and the rule histogram on the
// closing stderr line are an accepted v1.8 ledger-format change: the ledger is itself new in v1.8 and
// off by default, so no released output changes; a reader that counts 26 fields must read 27.
//
//   seq                   1-based row number, in the order the rows were written
//   type                  graph | join | note
//   k                     the rung's k-mer size (graph, join); "." for a note
//   -- graph rows: a decision of graph simplification on one unitig ---------------------------
//   round                 simplification round at this k, 1-based (0 = outside the round loop)
//   rule                  the rule that decided, e.g. tip, bubble, ec, ec_relative, local_weak,
//                         isolated, path_bulge (G1), spades_bulge; for a note row: the key
//   node                  unitig id in the graph AS IT WAS when the decision was taken. Ids are
//                         renumbered by every compaction (several times inside one round), so an
//                         id is comparable only between rows written by the same rule pass; it
//                         is NOT a key for joining rows to the final graph or to other rounds
//   len_bp                unitig length in bases
//   cov                   mean k-mer coverage of the unitig
//   competitor_cov        coverage it was judged against (best sibling, winning bubble arm,
//                         strongest neighbour, minimum of the kept path, ...)
//   ratio                 cov / competitor_cov as the rule computed it, or the threshold ratio
//                         the rule applied when it is not that quotient (say which in `reason`)
//   local_expected_depth  the expected single-copy depth at this unitig (the GC-aware or
//                         windowed value when the rule used one, else the genome-wide peak)
//   in_deg, out_deg       links at the unitig's start (end 0) and at its end (end 1)
//   -- join rows: a decision of the resolver, scaffolder, gap closer or dropout bridge -------
//   kind                  what proposed the join: pair, thread, lone, scaffold, gapclose,
//                         dropout, gapfill, prefix, ...
//   from_node, from_end   the unitig and end (0 = start, 1 = end) the join leaves
//   to_node, to_end       the unitig and end it enters
//   pairs_from            read pairs supporting the join counted from the `from` side
//   pairs_to              ... and counted from the `to` side
//   best_rival            the strongest competing destination of the same `from` end (unitig id)
//   rival_pairs           read pairs supporting that rival
//   thread_reads          reads (molecules) that thread the join exactly
//   per_source_split      the votes per evidence source, free text, e.g. "1204:14/0;1877:3/1"
//                         (source unitig : pairs for the join / pairs for the rival)
//   -- every row ----------------------------------------------------------------------------
//   decision              what was done: remove | keep | accept | refuse | defer, or a rule's
//                         own word; for a note row: "."
//   reason                the condition that decided, short and greppable, e.g.
//                         "cov<=0.2*path_min" or "rival_within_tie_ratio"; for a note row: the value
//   obj_key               (graph and join rows; "." when the call site gave none, and for notes) the
//                         stable identity of the decided object, an unsigned 64-bit number in
//                         decimal. Unlike `node` and from_node / to_node it survives the
//                         renumbering by compaction, so rows of different rounds, of different arms
//                         of a run, and of different runs of the same data can be joined on it:
//                         graph rows: a hash of the unitig's two canonical end k-mers and k
//                         (key::unitig); join rows: a hash of the two canonical k-mers at the joined
//                         ends and k (key::join), the same for a join and its reverse complement. The
//                         key contains the rung (k), so one object is one key per rung.
//
// Output size. TESSERACT_LEDGER_GZIP_BYTES=N (default unset = never): when decisions.tsv is larger
// than N bytes at close(), it is replaced by decisions.tsv.gz (gzip, same content, the plain file
// removed); close() reports the file that was left (lastPath()). decisions.summary.tsv is never
// compressed.
//
// A note row carries a run-level fact: type = note, rule = key, reason = value. The assembler
// writes the engine version and every v1.8 flag's effective value when it opens the ledger.
#pragma once

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace ts {
namespace ledger {

// The value for "not known / not applicable" in a numeric argument. Any negative or non-finite
// number, and any negative id, length, degree or count, is written as ".".
constexpr double kNA = -1.0;

namespace detail {
extern std::atomic<bool> gOn;
extern std::atomic<int> gSuspend;   // > 0: hypothetical work on a graph copy; nothing is written (Suspend)
void graphRow(int k, int round, std::string_view rule, long long nodeId, long long lenBp,
              double cov, double competitorCov, double ratio, double localExpectedDepth,
              int inDeg, int outDeg, std::string_view decision, std::string_view reason,
              std::uint64_t objKey);
void joinRow(int k, std::string_view kind, long long fromNode, int fromEnd, long long toNode,
             int toEnd, double pairsFrom, double pairsTo, long long bestRival, double rivalPairs,
             long long threadReads, std::string_view perSourceSplit, std::string_view decision,
             std::string_view reason, std::uint64_t objKey);
void noteRow(std::string_view key, std::string_view value);
}  // namespace detail

// True between a successful open() with TESSERACT_LEDGER=1 and close().
inline bool enabled() {
    return detail::gOn.load(std::memory_order_relaxed) && detail::gSuspend.load(std::memory_order_relaxed) == 0;
}

// While one of these lives, enabled() is false (and so is every ledger-gated audit): for work done on a
// COPY of a graph (the self-calibration ladder's what-if pops) that is not a decision of the run.
struct Suspend {
    Suspend() { detail::gSuspend.fetch_add(1, std::memory_order_relaxed); }
    ~Suspend() { detail::gSuspend.fetch_sub(1, std::memory_order_relaxed); }
    Suspend(const Suspend&) = delete;
    Suspend& operator=(const Suspend&) = delete;
};

// Starts the ledger of one run. Closes a ledger left open by an earlier run in this process,
// then, when TESSERACT_LEDGER=1, creates <outDir>/decisions.tsv (truncating an older one) and
// writes the header. Returns true when the ledger is now on. With the flag off it does nothing
// and returns false. A file that cannot be created is a warning on stderr (and in *error when
// given), not a failure of the run: the ledger stays off. Do not keep a ledger open across
// fork(): the child would flush the parent's buffered rows a second time.
bool open(const std::string& outDir, std::string* error = nullptr);

// One graph-simplification decision. See the column list above. By default (graph-3) every
// decision is counted in decisions.summary.tsv (k, round, rule, decision, reason, n_decisions,
// n_rows_written) but only informative ones become rows: non-removals, removals with ratio >=
// 0.1, unitigs >= 1 kb or >= 0.5 x local depth, and 1 in 128 of the rest (removals without a
// ratio included), up to 250000
// graph rows (TESSERACT_LEDGER_MAX_ROWS), then a 'truncated' note. TESSERACT_LEDGER_MODE=full
// writes every row. Join and note rows, and decision-matrix rows (rule "dm:..."), which follow
// TESSERACT_DM_LEDGER, are always written.
inline void graph(int k, int round, std::string_view rule, long long nodeId, long long lenBp,
                  double cov, double competitorCov, double ratio, double localExpectedDepth,
                  int inDeg, int outDeg, std::string_view decision, std::string_view reason,
                  std::uint64_t objKey = 0) {
    if (!enabled()) return;
    detail::graphRow(k, round, rule, nodeId, lenBp, cov, competitorCov, ratio, localExpectedDepth,
                     inDeg, outDeg, decision, reason, objKey);
}

// One join decision. See the column list above.
inline void join(int k, std::string_view kind, long long fromNode, int fromEnd, long long toNode,
                 int toEnd, double pairsFrom, double pairsTo, long long bestRival, double rivalPairs,
                 long long threadReads, std::string_view perSourceSplit, std::string_view decision,
                 std::string_view reason, std::uint64_t objKey = 0) {
    if (!enabled()) return;
    detail::joinRow(k, kind, fromNode, fromEnd, toNode, toEnd, pairsFrom, pairsTo, bestRival,
                    rivalPairs, threadReads, perSourceSplit, decision, reason, objKey);
}

// ---- stable object keys (the obj_key column) ---------------------------------------------------
//
// Pure functions of the sequences, independent of node ids, of the thread count and of the
// platform (FNV-1a over the canonical k-mers, finished with a 64-bit mixer). 0 is never returned
// (0 means "no key"). A canonical k-mer is the smaller of the k-mer and its reverse complement, so
// a unitig, a join and their reverse complements have one key.
namespace key {
// Canonical hash of one k-mer (any length; bases other than ACGT are hashed as written).
std::uint64_t kmer(std::string_view s);
// The k-mer at an end of a unitig sequence: end 0 = the first k bases, end 1 = the last k bases
// (the whole sequence when it is shorter than k).
std::string_view endKmer(std::string_view seq, int k, int end);
// A unitig: its two end k-mers (order does not matter) and the rung.
std::uint64_t unitig(std::string_view seq, int k);
// A join: the k-mer at each joined end (order does not matter) and the rung.
std::uint64_t join(std::string_view fromSeq, int fromEnd, std::string_view toSeq, int toEnd, int k);
// A gap in a contig: the canonical k-mer on each side of it and the rung. For the decisions that
// have no unitig (the scaffold gap filler).
std::uint64_t flanks(std::string_view left, std::string_view right, int k);
}  // namespace key

// One run-level fact.
inline void note(std::string_view key, std::string_view value) {
    if (!enabled()) return;
    detail::noteRow(key, value);
}

// ---- the join rows, in memory (read by the evaluation module, src/evaluate.h) ---------------
//
// While the ledger is on, every join row is also kept as it was handed to join(), so that the
// evaluation can say for each junction of a contig which decision made it and on what numbers,
// without reading decisions.tsv back. Nothing is kept when the ledger is off.
struct JoinRecord {
    std::size_t seq = 0;         // the row's `seq` in decisions.tsv
    int k = 0;
    std::string kind;
    long long fromNode = -1;
    int fromEnd = -1;
    long long toNode = -1;
    int toEnd = -1;
    double pairsFrom = kNA;
    double pairsTo = kNA;
    long long bestRival = -1;
    double rivalPairs = kNA;
    long long threadReads = -1;
    std::string perSourceSplit;
    std::string decision;
    std::string reason;
};
// At most this many join rows are kept in memory (the first ones); decisions.tsv has them all.
constexpr std::size_t kMaxJoinRecords = 1000000;
// A copy of the join rows written since open(), in the order written. Empty when the ledger is
// off or was closed.
std::vector<JoinRecord> joinRecords();
// Join rows written since open() that were not kept because the cap was reached.
std::size_t joinRecordsDropped();

// Rows written since open(), the header not counted (0 when off).
std::size_t rows();
// The file being written, "" when off.
std::string path();
// Pushes the buffered rows to the file. No-op when off.
void flush();
// Flushes and closes the file and turns the ledger off. Returns the rows written since open().
// Safe to call when off (returns 0) and safe to call twice. May compress the file (see above).
std::size_t close();

// Replaces the file `path` by `path`.gz (gzip). False, with the plain file kept, when it cannot.
bool compress(const std::string& path);

// What the last close() left behind (empty / 0 before any close; a second close() of a ledger
// that is already off leaves it as it was).
struct Closed {
    std::size_t rows = 0;
    std::string path;        // decisions.tsv or decisions.tsv.gz
    bool gzipped = false;
    std::size_t bytes = 0;   // size of that file
    std::string unwritten;   // the first file that could not be written whole, empty when all are
    // One line, "rule=decision:n,decision:n rule=..." for the 12 rules with the most decisions, then
    // "+N more": every decision counted, written as a row or not. A join row counts under
    // "join/<kind>", a note row not at all.
    std::string histogram;
};
const Closed& lastClosed();

// The header line of decisions.tsv, without the line break (for readers and tests).
const char* header();

}  // namespace ledger
}  // namespace ts
