// The compacted (unitig) de Bruijn graph and its simplification operations.
//
// The graph is bidirected: a unitig is a double-stranded sequence with two
// ends, and a link records which end of the neighbour it attaches to. Walking
// out of end 1 of u into a link {v, 0} means continuing through v forward;
// {v, 1} means continuing through v reverse-complemented. Every link is stored
// on both sides, so `u.ends[eu]` containing {v, ev} implies `v.ends[ev]`
// contains {u, eu}. Every operation below preserves that invariant.
#pragma once

#include <cstdint>
#include <set>
#include <string>
#include <vector>

#include "counter.h"
#include "graph_fix_flags.h"
#include "kmer.h"

namespace ts {
namespace save { struct Fields; }          // save_fields.h: writes the parts of a class to a save point and reads them back

namespace selfcal { class Rung; }   // v1.8 SC: src/selfcal.h

struct Link {
    uint32_t to = 0;
    uint8_t toEnd = 0;
    bool operator==(const Link& o) const { return to == o.to && toEnd == o.toEnd; }
};

struct Unitig {
    std::string seq;
    double coverage = 0;      // mean k-mer multiplicity along the unitig
    bool deleted = false;
    std::vector<Link> ends[2];   // ends[0] = 5' side, ends[1] = 3' side

    size_t length() const { return seq.size(); }
    size_t degree(int end) const { return ends[end].size(); }
};

std::string reverseComplement(const std::string& s);

// What one pass of the simplification schedule changed, for the run report.
struct SimplifyRoundStats {
    int round = 0;
    size_t tipsRemoved = 0;
    size_t bubblesPopped = 0;
    size_t chimerasRemoved = 0;
    size_t isolatedRemoved = 0;
    size_t lowDepthRemoved = 0;
    size_t deadEndsJoined = 0;
    size_t deadEnds = 0;
    size_t merged = 0;
    size_t unitigs = 0;
    size_t n50 = 0;
    size_t totalLength = 0;
};

// v1.8 (the port specification 5.1, 5.2, 5.4): what one queued pass did -- a pass that removes in a fixed
// priority order, re-tests each unitig when its turn comes, compresses the neighbourhood of
// every removal at once and puts the merged unitig back in the queue. For tests and the log.
struct QueuedPassStats {
    size_t candidates = 0;   // unitigs queued by the opening scan
    size_t requeued = 0;     // merged unitigs put back during the pass
    size_t removed = 0;
    size_t merged = 0;       // unitigs absorbed by the compression inside the pass
    size_t kept = 0;         // taken from the queue and not removable on the graph as it then stood
    size_t leftQueued = 0;   // connection pass: candidates above this round's bound, left for the next
};

// v1.8 (the port specification 5.6, 5.7): what the stage after gap closing did. `ran` is false, and the graph
// untouched, unless TESSERACT_SPADES_CLEANUP or TESSERACT_SPADES_ISOLATED_FINAL is on.
struct PostGapCloseStats {
    bool ran = false;
    int cleanupPasses = 0;
    size_t tipsRemoved = 0;
    size_t bubblesPopped = 0;
    size_t merged = 0;
    size_t isolatedRemoved = 0;
};

// ---- v1.8 WP-G part B (src/graph_bulge.cpp, src/graph_spades.cpp) ----
// What removeBulgesSpades does beyond the one-unitig alternative of the port specification 5.2.
struct BulgeOptions {
    bool paths = false;     // TESSERACT_SPADES_BULGE_PATHS (5.12): the alternative may be a path of unitigs
    bool project = false;   // TESSERACT_SPADES_BULGE_PROJECT (5.13): the removed coverage moves to the kept path
    bool guards = false;    // TESSERACT_BUBBLE_GUARDS: F7 + R7 (bubbleGuard below)
};

// One bubble as the guards see it. `srcFlanks` are the unitigs the arms hang on at the entry
// junction, `sinkFlanks` those at the exit junction (live unitigs, whichever strand).
struct BubbleGuardInput {
    double loserCov = 0;
    double winnerCov = 0;
    std::vector<uint32_t> srcFlanks;
    std::vector<uint32_t> sinkFlanks;
    bool relativeOnly = false;     // the pop rests on a relative ratio alone (no absolute cap passed)
    double ratio = 0;              // that ratio
    bool needSingleEdit = false;   // F7(a) applies to this rule
    bool singleEdit = true;        // the two arms are within one edit of each other
    bool raisedOnly = false;       // R7 tests the raised region alone (no loser >= 0.3 x winner); path bulges
};
struct BubbleGuardVerdict {
    bool block = false;
    const char* reason = "";       // "R7_copy_difference", "F7_not_single_edit", "F7_weaker_flank"
};

// What a path-bulge pass did (TESSERACT_PATH_BULGE, G1).
struct PathBulgeStats {
    size_t sources = 0;        // fork ends examined
    size_t bubbles = 0;        // superbubbles found within the limits
    size_t removedNodes = 0;
    size_t vetoed = 0;         // removals refused: dead end, collapsed core, guard
    size_t kept = 0;           // bubbles with nothing at or under the ratio
};

class UnitigGraph {
    friend struct save::Fields;
public:
    UnitigGraph() = default;

    // Builds the compacted graph from the solid k-mer set.
    static UnitigGraph build(const KmerTable& solid, int k, int threads);

    int k() const { return k_; }
    void setK(int k) { k_ = k; }

    std::vector<Unitig> nodes;

    // ---- structural maintenance ----
    // Merges maximal non-branching chains into single unitigs.
    size_t compact();
    // Physically drops deleted nodes and renumbers links.
    void removeDeleted();
    // Drops a node and unlinks it from its neighbours.
    void deleteNode(uint32_t u);
    // Verifies the bidirected invariant; returns a description of the first
    // violation found, or an empty string. Used by the test suite.
    std::string validate() const;

    // ---- simplification ----
    // Removes short dead-end branches whose coverage is low relative to the
    // alternative at the branch point.
    // Two rules, as SPAdes has. The relative one asks whether the junction offers a
    // better alternative; the absolute one asks only whether the tip is short and thin.
    //
    // TesserACT shipped only the relative rule, at a 3.5x length coefficient. SPAdes runs
    // both, and its second branch reaches 10x with no competitor requirement at all
    // (tip_clipper.hpp, condition "{ tc_lb 10., cb auto }"). A tip 250-850 bp long sitting
    // at 2-7x beside a competitor at 3x fails the relative test and survives forever, and
    // every survivor is a junction that blocks compaction -- which is to say, a contig
    // break. Pass absLen = 0 to get the old single-rule behaviour.
    size_t removeTips(size_t maxLen, double covRatio, size_t absLen = 0,
                      double absCovBound = 0.0);
    // Collapses pairs of near-identical parallel paths, keeping the better
    // supported one. `maxLoserCoverage` bounds how well covered the discarded
    // side may be: an error bubble has a clearly weak side, whereas two
    // genuinely diverged repeat copies carry comparable depth and collapsing
    // them would fuse distinct loci into one misassembled contig.
    // guards (TESSERACT_BUBBLE_GUARDS): bubbleGuard() is asked before every pop.
    size_t popBubbles(size_t maxLen, double minIdentity, double maxLoserCoverage = 0,
                      bool guards = false);
    // Drops low-coverage unitigs that connect otherwise well-supported regions
    // (the classic erroneous-connection pattern).
    // allLinks (TESSERACT_EC_ALL_LINKS, G3): every link of each end is tested for a surviving
    // alternative, not only the first, and a self-linked unitig is never cut.
    size_t removeErroneousConnections(double covThreshold, size_t maxLen, bool allLinks = false);
    // Drops isolated short low-coverage fragments.
    size_t removeIsolated(double covThreshold, size_t maxLen, const char* ledgerRule = "isolated");

    // How many of a unitig's two ends lead nowhere.
    int deadEnds(uint32_t u) const;
    // Net change in the graph's dead-end count if `u` were deleted: removing a
    // unitig closes its own loose ends but strands any neighbour that was
    // attached only through it. Negative means deleting tidies the graph.
    int deadEndChangeIfDeleted(uint32_t u) const;
    size_t totalDeadEnds() const;

    // Connected components, as lists of live unitig ids.
    std::vector<std::vector<uint32_t>> components() const;

    // Length-weighted median coverage of the longest `topN` unitigs in `ids`.
    // Anchoring on the longest rather than on every unitig is what stops a
    // swarm of short low-depth fragments from dragging the estimate down.
    double weightedMedianCoverage(const std::vector<uint32_t>& ids, size_t topN = 10) const;

    // Removes unitigs whose coverage falls below `fraction` of the local
    // median, judged both against the whole graph and against their own
    // connected component -- a low-copy plasmid is well below the global
    // median without being spurious, and only the component-relative test
    // tells the two apart. A unitig is kept regardless if deleting it would
    // strand its neighbours.
    size_t filterByReadDepth(double fraction);

    // Removes unitigs far weaker than the sequence they sit among.
    //
    // The abundance cutoff is chosen once, from the whole k-mer histogram, and
    // it cannot serve every replicon at once: a small multicopy plasmid carried
    // at twenty times the genome's median produces its own sequencing errors at
    // several-fold coverage, comfortably above a cutoff set for a 40x
    // chromosome. Those error k-mers become real unitigs and shatter the
    // plasmid -- one 2.5 kb replicon at 845x came out as fifty-seven tangled
    // pieces. Judged against its own neighbours rather than against the genome,
    // each of them is plainly spurious.
    // maxLen / deadEndGuard (TESSERACT_LOCAL_WEAK_GUARD, M9; 0 / false = 1.7.0): a unitig longer
    // than maxLen bases is kept, and so is one whose removal would leave a neighbour with a
    // dead end it did not have.
    size_t removeLocallyWeak(double fraction, double absoluteFloor, size_t maxLen = 0,
                             bool deadEndGuard = false);

    // Joins pairs of dead ends whose sequences overlap exactly.
    //
    // A de Bruijn graph breaks wherever a single k-mer is missing -- one
    // uncorrected error in a low-coverage stretch is enough -- and no decision
    // rule can repair that, because there is no edge to choose. The two
    // unitigs still overlap in sequence, though, so an exact overlap of at
    // least `minOverlap` between one's tail and another's head is evidence the
    // graph lost an edge that the reads support. Low-complexity overlaps are
    // refused: a run of a single base matches everywhere and means nothing.
    //
    // Returns the number of edges added.
    //
    // NOTE (1.4-dev, fix 36): despite `minOverlap`, only an overlap of exactly k-1 is ever
    // tested (a Link has no length of its own), requests above k-1 return at once, and on
    // a graph from build() no two dead ends can share an exact (k-1) overlap -- build()
    // links every such pair. simplify() therefore calls this only when a cheap exact count
    // finds a candidate pair; it remains available for hand-made graphs.
    size_t joinDeadEnds(size_t minOverlap);

    // SPAdes-style gap closing: bridge two dead ends that share an exact overlap of
    // [minIntersection, k-2] bases, inserting a new unitig carrying the bases between them.
    //
    // joinDeadEnds above can only take an overlap of exactly k-1 -- a zero-length gap --
    // because a Link has no length of its own. Measured over 36 panel graphs and roughly
    // ten thousand dead ends that condition is satisfied exactly ZERO times, so it never
    // fires. SPAdes refuses the zero gap outright and closes the range this cannot express:
    // gaps of 1..k-1-minIntersection bases, where the missing sequence is already carried
    // in both flanks' terminal overhangs. Over the same 36 graphs that range holds 1,096
    // closable pairs.
    //
    // The Link limitation is sidestepped rather than lifted: instead of shortening a link,
    // a bridge unitig is inserted whose sequence is (tail's last k-1) + (the missing bases),
    // so every link still splices exactly k-1 and mergeInto is untouched.
    //
    // `nominated` optionally restricts joins to oriented end-pairs some external evidence
    // has vouched for -- SPAdes requires two read pairs. nullptr means sequence alone, which
    // is how SPAdes behaves when no paired library is present.
    // requireUniqueCompatible enables experimental two-phase selection: nominate
    // all eligible partners first, then join only mutually unique compatible ends.
    // maxStub > 0 adds a second, stub-tolerant pass (TESSERACT_GAPCLOSE_STUB): a nominated pair
    // of dead ends still open after the exact pass may each shed up to maxStub terminal bases
    // (a coverage dropout typically leaves one of them ending in a 1-2 base error stub) and is
    // then bridged on an exact overlap of at least stubMinOverlap bases, provided each end has
    // exactly one such partner. Requires `nominated`; the shed bases leave the graph.
    // openUpTo > 0: two ends that share no more letters than this are not joined; `leftOpen` counts the pairs that otherwise would be.
    size_t closeGapsByOverlap(size_t minIntersection,
                              const std::set<std::pair<uint64_t, uint64_t>>* nominated,
                              size_t* pairsTested = nullptr,
                              bool requireUniqueCompatible = false,
                              size_t maxStub = 0,
                              size_t stubMinOverlap = 25,
                              size_t* stubJoins = nullptr,
                              size_t openUpTo = 0, size_t* leftOpen = nullptr);
    // Runs the full simplification schedule until it converges.
    // `bubbleCoverageLimit` is the fraction of mean coverage below which a
    // bubble side may be discarded; raising it collapses diverged repeat
    // copies too, which buys contiguity at the risk of misassembly.
    // errorThreshold: coverage below which an edge is error-level, fitted from the
    // rung's own k-mer histogram. 0 falls back to the fixed multiple of meanCoverage.
    void simplify(double meanCoverage, int readLength, bool verbose,
                  double bubbleCoverageLimit = 0.35, int maxRounds = 12,
                  std::vector<SimplifyRoundStats>* rounds = nullptr,
                  double errorThreshold = 0.0);

    // ---- v1.8 SPAdes ports (the port specification 5.1-5.8; src/graph_spades.cpp) ----
    // Every function below is reached from simplify() or the assembler only when its flag
    // (src/v18_flags.h) is on. With the flags off nothing here runs.
    //
    // The three queued passes share one mechanism: a min-heap whose key is fixed when a unitig
    // is pushed (ties broken by unitig id), each unitig re-tested against the full rule on the
    // graph as it stands when it is taken, and after each removal the former neighbour ends
    // merged at once (the neighbour keeps its id) with the merged unitig pushed back if it
    // qualifies. Unitig ids are stable inside a pass; deleted unitigs are dropped once, at
    // its end.

    // SPAdes MaxTipLength in k-mers for a unitig graph of k-mers (SPAdes K = k - 1):
    // max(round(min(K, RL/2) * coeff), RL), RL/2 an integer division, halves rounded up.
    // In bases a unitig of n k-mers is n + k - 1 long. (TESSERACT_SPADES_UNITS, 5.8)
    static size_t spadesLengthBound(int k, int readLength, double coeff);
    // SPAdes bulge length bound in k-mers: max(3K, K + 100) with K = k - 1.
    static size_t spadesBulgeMaxKmers(int k);

    // Tip clipping with the same two rules as removeTips (same arguments), plus:
    //   anyTrunks (TESSERACT_SPADES_TIP_TOPOLOGY, 5.3): the attached end may carry several
    //     links. A tip needs a sibling on every unitig it hangs on, so that clipping it strands
    //     none of them; a sibling that is itself one of those unitigs is a self-loop and is not
    //     a competitor.
    //   requeue (TESSERACT_SPADES_TIP_REQUEUE, 5.4): shortest first whatever the rule, as a
    //     queued pass, so nested tips resolve inside one call.
    size_t removeTipsSpades(size_t maxLen, double covRatio, size_t absLen, double absCovBound,
                            bool anyTrunks, bool requeue, QueuedPassStats* stats = nullptr);

    // SPAdes bulge removal with a one-unitig alternative (TESSERACT_SPADES_BULGE_RATIO, 5.2).
    // B is removed iff another unitig A hangs on every unitig B hangs on, at both ends and the
    // same way round, has a k-mer count within max(3, floor(0.1 * kmers(B))) of B's, is at
    // least `minIdentity` identical to B, and cov(B) <= ratio * cov(A). B is at most
    // spadesBulgeMaxKmers(k) k-mers and at most 1000x. Lowest coverage first, as a queued pass.
    // No absolute coverage cap is consulted. Returns the number removed.
    size_t removeBulgesSpades(double ratio, double minIdentity, QueuedPassStats* stats = nullptr,
                              const BulgeOptions& opt = BulgeOptions());

    // Erroneous connections in ascending coverage (TESSERACT_SPADES_EC_ORDER, 5.1), as a queued
    // pass. A connector is removed iff both ends are linked, every unitig it hangs on keeps
    // another link, it is at most maxLen bases, and cov <= bound. Candidates are queued up to
    // fullBound (the rung's bound at the end of the ramp); the first key above `bound` ends
    // the pass. relRatio > 0 adds TESSERACT_EC_RELATIVE's test (cov < relRatio x the weaker
    // junction's strongest sibling) under the same order; the pass then runs the queue out.
    size_t removeErroneousConnectionsOrdered(double bound, double fullBound, size_t maxLen,
                                             double relRatio = 0.0, QueuedPassStats* stats = nullptr);

    // Isolated unitigs of at most max(readLength, 150) k-mers, whatever their coverage
    // (TESSERACT_SPADES_ISOLATED_FINAL, 5.6). Called once per rung, after gap closing.
    // graph-1: also drops isolated unitigs below covBound (> 0) at any length, error-level islands.
    size_t removeIsolatedFinal(int readLength, double covBound = 0.0);
    // Coverage at or below which an isolated unitig is an error island: the fitted error bound
    // when there is one, else max(3, 0.1 x mean).
    static double isolatedErrorBound(double meanCoverage, double errorThreshold);

    // The stage after gap closing. TESSERACT_SPADES_CLEANUP (5.7): tips and bubbles again with
    // simplify()'s rules at their full values and no connection, isolated or locally-weak
    // removal -- two passes always, then until a pass removes nothing, ten at most. Then
    // TESSERACT_SPADES_ISOLATED_FINAL (5.6). Takes simplify()'s arguments. Does nothing, and
    // prints nothing, with both flags off.
    PostGapCloseStats simplifyAfterGapClose(double meanCoverage, int readLength, bool verbose,
                                            double bubbleCoverageLimit = 0.35,
                                            double errorThreshold = 0.0);

    // ---- v1.8 WP-G part B (src/graph_bulge.cpp) ----
    // G1 TESSERACT_PATH_BULGE: superbubble removal. A source end and a sink end with at most 30
    // unitigs between them, no tip and no cycle inside, every source-to-sink path within
    // max(3 bp, 5%) of the others in length and at most maxLen bases, and every path through a
    // removed unitig at least minIdentity identical to the kept one. The kept path is the one
    // with the largest minimum depth; an off-path unitig goes when its depth is at most
    // `ratio` x that minimum. Never created: a dead end (a unitig that would be left without a
    // link at either end keeps its stranding neighbours), and never removed: an exit of a
    // collapsed core (a unitig branching at both ends above 1.3 x expectedDepth). With
    // `guards` the F7/R7 tests of bubbleGuard() apply as well. Unitig ids are stable; the
    // caller compacts.
    size_t removePathBulges(double ratio, size_t maxLen, double minIdentity, double expectedDepth,
                            bool guards, PathBulgeStats* stats = nullptr, double baseRatio = -1.0);
    // v1.8 SC: baseRatio is the pass's own (release) ratio, the pops the strand rule does not have to justify; below 0 it
    // is `ratio`. This pass has no release rule beyond it, so the strand rule is the FULL rule here (ERROR up to the error
    // cap, UNDECIDED up to the undecided cap, REAL never), in additive mode too.

    // TESSERACT_BUBBLE_GUARDS. F7 (REGRESSION.md): a pop that rests on a relative ratio alone is
    // allowed for a single-edit bubble only (when needSingleEdit), and where a junction has two
    // or more strong entries (at least 0.3 x the strongest) the loser is judged against the
    // weaker of them. R7 (misassembly_patterns.md): a bubble whose arms both carry at least
    // 0.3 of the stronger arm, where the stronger arm is at least 1.3 x the depth of its own
    // (strong) flanking unitigs, is a copy difference and stays.
    BubbleGuardVerdict bubbleGuard(const BubbleGuardInput& in) const;

    // True when the two sequences differ by at most one substitution or one indel.
    static bool withinOneEdit(const std::string& a, const std::string& b);

    // ---- traversal helpers ----
    // Sequence of `u` in the given orientation (0 = forward, 1 = reverse).
    std::string oriented(uint32_t u, int orient) const;
    // Links leaving `u` when travelling in `orient`.
    const std::vector<Link>& exits(uint32_t u, int orient) const {
        return nodes[u].ends[orient == 0 ? 1 : 0];
    }
    // Orientation adopted after following a link.
    static int enterOrient(const Link& l) { return l.toEnd == 0 ? 0 : 1; }

    // ---- reporting ----
    size_t liveCount() const;
    size_t totalLength() const;
    size_t n50() const;
    double medianCoverage() const;
    void stats(const char* label, bool verbose) const;

    // Emits every unitig longer than `minLen` as a contig.
    void toContigs(size_t minLen, std::vector<std::string>& seqs,
                   std::vector<double>& covs) const;

    // ---- v1.8 SC (src/selfcal.h): strand-aware decisions ----
    // The rung's evidence table and model. nullptr (the default, and always with TESSERACT_SELFCAL,
    // TESSERACT_STRAND_BUBBLES / _TIPS / _EC unset) leaves every rule exactly as it was. The graph
    // does not own it; the assembler attaches it before a rung's simplification and detaches it
    // after the rung's cleanup.
    void setSelfcal(selfcal::Rung* r) { sc_ = r; }
    selfcal::Rung* selfcalRung() const { return sc_; }
    // >= 0 replaces TESSERACT_BUBBLE_RELATIVE inside popBubbles (the ladder of the report only).
    void setBubbleRelativeOverride(double r) { bubbleRelOverride_ = r; }
    // True when removing `removed` leaves unitig c with at least two live links at each of its
    // ends: the removal cannot merge two different copies through c (the core-veto bypass test).
    bool coreStaysBranching(uint32_t c, const std::vector<uint32_t>& removed) const;

    // fix 28 (1.4-dev, TESSERACT_FIX_HAIRPIN_KEEP=1, default off). A unitig end whose
    // terminal (k-1)-mer is a reverse-complement palindrome carries a hairpin: a link from
    // that end back to itself, made by build(). When compaction absorbs the node that
    // carries it, mergeInto used to drop it, and when the carrier absorbed its neighbour
    // instead the hairpin survived -- so node numbering decided the topology. With the fix
    // the hairpin moves onto the merged end, as the k-mers say it should. The flag is read
    // when the graph is constructed (per graph, not per process); the setter overrides it.
    void setKeepHairpins(bool on) { keepHairpins_ = on; }
    bool keepHairpins() const { return keepHairpins_; }
    size_t hairpinsKept() const { return hairpinsKept_; }        // moved onto a merged end
    size_t hairpinsDropped() const { return hairpinsDropped_; }  // lost (flag off)

private:
    void addLink(uint32_t u, int ue, uint32_t v, int ve);
    void unlink(uint32_t u, int ue, uint32_t v, int ve);
    bool mergeInto(uint32_t u, int ue);

    // v1.8 (src/graph_spades.cpp). simplify() and simplifyAfterGapClose() are the two entries
    // of simplifyRun(): the round loop, and its cleanup form after gap closing.
    void simplifyRun(double meanCoverage, int readLength, bool verbose, double bubbleCoverageLimit,
                     int maxRounds, std::vector<SimplifyRoundStats>* rounds, double errorThreshold,
                     bool cleanupPass);
    // Deletes u, then merges every non-branching pair at the ends it was attached to. `changed`
    // receives each unitig that absorbed a neighbour; `merged` counts the absorbed ones.
    void removeAndCompress(uint32_t u, std::vector<uint32_t>& changed, size_t& merged);
    // One decision-ledger row for unitig u as it stands (call before deleteNode). A no-op
    // unless the ledger is on.
    void ledgerRow(const char* rule, uint32_t u, double competitorCov, double ratio,
                   const char* decision, const char* reason) const;
    // What the ledger rows of the pass in progress carry; set by simplifyRun().
    // v1.8 SC: the decision-matrix audit of one graph decision (src/graph_dm.cpp, src/dm_audit.h).
    // Reads the graph and the ledger row's numbers, writes through dmaudit::decide, changes nothing.
    void dmAuditGraph(const char* rule, uint32_t u, double competitorCov, double ratio, const char* decision,
                      const std::string& reason, uint64_t objKey) const;
    int ledgerReadLen_ = 0;        // the read length simplify() was given (audit bounds); 0 = unknown
    int ledgerRound_ = 0;          // 0 = outside the round loop
    double ledgerDepth_ = -1.0;    // the genome-wide depth simplify() was given; < 0 = unknown
    bool ledgerCleanup_ = false;   // rows written by the cleanup after gap closing

    selfcal::Rung* sc_ = nullptr;          // v1.8 SC
    double bubbleRelOverride_ = -1.0;      // v1.8 SC ladder
    int k_ = 0;
    int threads_ = 1;                      // from build(); no result depends on it
    bool keepHairpins_ = fixflags::fixLevel("TESSERACT_FIX_HAIRPIN_KEEP") > 0;
    size_t hairpinsKept_ = 0;
    size_t hairpinsDropped_ = 0;
};

// Sequence identity between two strings, computed with banded edit distance.
// Returns a value in [0,1]. Used to decide whether two paths form a bubble.
double sequenceIdentity(const std::string& a, const std::string& b, int maxBand);

}  // namespace ts
