// The final evaluation module (v1.8, PLAN section 3): a reference-free statement about the
// assembly as written -- per internal junction of every contig, a read-disputed-site count and
// one integrity verdict -- for report.json, report.html and the runner's SUMMARY.txt.
//
// The assembler calls run() once per run, after contigs.fasta and assembly_graph.gfa are written
// and before report.json and report.html are; the two report writers read the Result. The same
// evaluator scores any contigs.fasta from the command line (`tesseract-asm evaluate`, cliMain
// below), so two assemblers can be compared with one yardstick.
//
//   layer G  junction inventory from the contig walks and the final graph   (needs nothing)
//   layer J  the join ledger rows of src/ledger.h, read from memory         (needs TESSERACT_LEDGER)
//   layer K  the k-mer self-check that already exists (src/p2_selfqa.cpp)   (as today)
//   layer R  raw read pairs mapped to the final contigs                     (needs a mapper)
//
// Off by default. With TESSERACT_EVALUATE unset or 0, run() returns a Result with ran = false
// immediately: no file is read or written, neither report gains a key or a section, and the
// run's outputs are the 1.7.0 path byte for byte. With TESSERACT_EVALUATE=1 the module is
// report-only: it never edits a contig, so contigs.fasta, scaffolds.* and the GFA are identical
// with it on or off. TESSERACT_EVAL_MAPPER names the mapper for layer R (a path to minimap2 or
// bwa; the runner sets it when one is on the PATH); without it the read audit is reported as
// "not run", never as passed. TESSERACT_EVAL_DEPTH is the read depth the audit samples to
// (default 125x, every Nth pair across the whole file; 0 = every read).
//
// WHAT A JUNCTION IS. A contig is a walk over unitigs of the final graph that overlap by k-1
// bases. Two kinds of row are tested, both as a window [start, end) of the contig:
//
//   link   two consecutive unitigs; the window is their (k-1)-base overlap. The base before the
//          window belongs to the first unitig only and the base after it to the second only, so
//          a read that matches the contig at both shows this adjacency.
//   core   an interior unitig with at least two links at both of its ends (in >= 2, out >= 2);
//          the window is the unitig. The contig pairs one of its entries with one of its exits,
//          and that pairing is what a misjoin across a collapsed repeat gets wrong: the base
//          before the window says which entry a read came from, the base after it which exit.
//
// THE READ TEST (layer R). Per read, at each edge of a window: OURS when the read is aligned
// `anchor` bases beyond the edge and matches the contig's distinguishing base there; ALT when it
// is clipped at the edge or carries another base at that position. Per window:
//
//   span S        reads that are OURS at both edges (one read crosses the whole window)
//   pair span PP  fragments (a read and its mate) that are OURS at both edges
//   PA, AP        fragments that are OURS at one edge and ALT at the other: a molecule that
//                 enters with the contig and leaves another way, or the reverse
//   clips C       reads that are ALT at an edge
//   control       S and PP expected at the local read depth from the run's own read-length and
//                 fragment-length distributions
//
// Verdicts (starting values of PLAN section 3 and review/v18/patterns/DECISION_MATRIX.md JOIN.0,
// all in Thresholds below; to be calibrated):
//
//   REFUTED     min(PA, AP) >= 3 and PP <= max(1, 0.12 x (PA + AP))                 (veto), or
//               a core with S = 0, PP = 0 and PA + AP >= 5 (fragments leave another way and
//               none crosses)                                                             , or
//               no support, C >= max(5, 0.25 x control) and C / (S + C) >= 0.4, where at least
//               10 spanning reads were expected                                          , or
//               a core with S = 0 and PP = 0, clips on both of its edges, where at least 5
//               spanning fragments were expected
//   VERIFIED    PP >= max(3, 0.1 x control), or S >= max(3, 0.1 x control) with
//               C / (S + C) <= 0.2 or S >= 0.3 x control
//   UNVERIFIED  neither. Expected on cores longer than the library's fragments: it is reported
//               and is not an error. The module cannot decide a join the library cannot span.
//
// Clip clusters away from every window edge are reported as rows of kind `clip` (a point no read
// crosses although reads were expected: REFUTED; otherwise ALT, an alternative continuation the
// graph does not carry) and `clipcore` (a stretch between a left and a right clip cluster that
// no read or fragment crosses although fragments were expected: REFUTED). They are how a contig
// without a walk -- and any foreign assembly -- is tested.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace ts {

class UnitigGraph;
struct GfaPath;
struct Library;
struct InsertModel;
struct AssemblyReport;

namespace evaluate {

// What the assembler hands over. Everything is read-only and outlives the call; a null pointer
// means "this run does not have it" (no GFA, no resolver, ...).
struct Input {
    std::string outDir;        // the run's output directory; evaluation*.tsv go here
    std::string contigsPath;   // contigs.fasta as written
    std::string gfaPath;       // assembly_graph.gfa as written; "" when no GFA was written
    // The records of contigs.fasta, in file order, exactly as written.
    const std::vector<std::string>* names = nullptr;
    const std::vector<std::string>* seqs = nullptr;
    // The P lines of the GFA as written: one walk of oriented unitigs per record that has one
    // (a record whose walk does not spell it exactly has none). Segment names in the GFA are
    // the unitig indices of `graph`.
    const std::vector<GfaPath>* paths = nullptr;
    const UnitigGraph* graph = nullptr;              // the final graph
    const std::vector<Library>* libraries = nullptr; // the raw read files, as given on the command line
    const InsertModel* insert = nullptr;             // the resolver's insert model; null if it did not run
    const AssemblyReport* report = nullptr;          // everything the run recorded so far
    int k = 0;                                       // the final rung's k
    int threads = 1;
    uint32_t maxReadLength = 0;
    // The GFA name of each unitig of `graph`, when it is not its index (a graph read back from
    // a GFA file by cliMain). Null: the names are the indices.
    const std::vector<std::string>* segmentNames = nullptr;
};

// What the report writers read. Default-constructed = "evaluation off".
struct Result {
    // False: TESSERACT_EVALUATE is off. Nothing below is meaningful, report.json gets no
    // "evaluation" key and report.html no "Evaluation" section.
    bool ran = false;

    // PASS | REVIEW | SUSPECT, or "" when no layer produced a verdict (no read audit: the
    // module never calls an assembly it could not check against the reads a pass).
    std::string verdict;

    // Layer R (read audit).
    bool readAudit = false;      // reads were mapped and audited
    std::string mapper;          // the mapper used or asked for; "" = none
    std::string readAuditNote;   // when readAudit is false: why, as one sentence for a WARN line
    double mappedPct = 0;        // reads mapped, percent
    double properPairPct = 0;    // read pairs mapped as proper pairs, percent

    // Junction verdicts (layers G, J and R together): the link and core rows.
    std::size_t junctions = 0;
    std::size_t verified = 0;
    std::size_t unverified = 0;
    std::size_t refuted = 0;

    std::size_t disputedSites = 0;            // read-disputed sites
    std::size_t readSupportedN50 = 0;         // N50 after cutting at every REFUTED row
    std::size_t readSupportedN50Strict = 0;   // ... and at every UNVERIFIED core as well

    // One line per finding: contig, coordinate, GFA segment ids, what was seen.
    std::vector<std::string> findings;
    // GFA segment names the findings point at, for the graph figure to mark.
    std::vector<std::string> highlightSegments;
    // Files written into outDir (evaluation.tsv, evaluation.contigs.tsv, ...), names only.
    std::vector<std::string> filesWritten;

    // The report.json "evaluation" value, a complete JSON object. "" = no key is written.
    std::string json;
    // The body of the report.html "Evaluation" section (the writer adds the section frame and
    // heading). "" = no section is written.
    std::string html;

    double seconds = 0;

    // ---- more of the same, for the report writers and the runner (all 0 when not measured) ----
    std::size_t links = 0, cores = 0;         // junctions = links + cores
    std::size_t sharedCores = 0;              // cores whose depth is the sum of two entries or exits
    std::size_t unverifiedCores = 0;          // UNVERIFIED rows of kind core
    std::size_t suspectCores = 0;             // ... of which crossed with clips on both edges and no span
    std::size_t breakpoints = 0;              // REFUTED rows of kind clip, clipcore and linkage
    bool linkageRan = false;                  // the linkage-break scan (layer L) ran
    std::size_t linkageStretches = 0;         // stretches of copy-distinguishing sites that were walked
    std::size_t linkageBreaks = 0;            // strict BREAK steps in stretches of odd parity (REFUTED rows)
    std::size_t linkageMosaics = 0;           // strict BREAK steps in stretches of even parity (ALT rows)
    std::size_t alternativeClusters = 0;      // ALT rows of kind clip
    std::size_t recordsWithPath = 0;
    std::size_t n50 = 0;                      // N50 of the records as written
    std::size_t disputedSnp = 0, disputedIndel = 0, disputedNearEnds = 0;
    std::size_t disputedClear = 0;            // sites where at least 80% of the reads carry another base
    std::size_t coverageDiscontinuities = 0;
    double sampledFraction = 0;               // share of the read pairs that were mapped
    double sampledDepth = 0;                  // mean depth of the mapped sample over the contigs
    double gcBias = 0;                        // depth at the 95th-percentile window GC over that at the median
    std::string gcCurve;                      // "30:0.45,32:0.59,..." (GC percent : depth factor)
    std::vector<std::string> verdictReasons;  // why the verdict is not PASS
    std::size_t multicopyRows = 0;            // REFUTED core, link and linkage rows demoted to MULTICOPY (contig at least multicopyRatio x single-copy depth)
    std::size_t refutedEvents = 0;            // REFUTED rows merged by contig and overlap: distinct loci
    std::size_t linkageUnmeasured = 0;        // steps of linkage stretches with no informative pairs (parity not measured there)
    double singleCopyDepth = 0;               // median depth of contigs of at least 20 kb (sampledDepth when there is none)

    // ---- v1.8 evaluation-completion fields (all 0 / false unless the flag of src/v18_flags.h is on) ----
    double linkageFraction = 0;               // share of the read pairs the linkage pass mapped (LINK_ALL: 1)
    std::size_t linkageParityUnknown = 0;     // PARITY_UNKNOWN rows: a strict break in a stretch with an unmeasured step
    std::size_t linkageFlagged = 0;           // FLAGGED rows: odd parity but not all R10 break conditions hold
    std::size_t compositeRows = 0;            // rows of kind composite and arm
    std::size_t events = 0;                   // EVENTS: loci (rows of one contig merged by overlap)
    std::size_t eventsRefuted = 0, eventsFlagged = 0;
    bool graphUsed = false;                   // a graph with walks was read: the link, core and composite rows exist
    std::size_t gcFitWindows = 0;             // windows the GC-against-depth fit used
    bool gcFitLong = false;                   // the fit was restricted to contigs of at least gcFitMinLength
};

// The numbers the verdicts are taken on. Defaults are the starting values of PLAN section 3
// (from the circle verifier, src/p2_emit.h:60-67) and of DECISION_MATRIX JOIN.0.
struct Thresholds {
    // geometry
    int anchor = 20;                 // bases a read must reach beyond a window edge (kJoinAnchor)
    int minAnchor = 5;               // ... lowered to this when the reads are short for the k
    int clipWindow = 3;              // a clip within this many bases of an edge counts (kClipWindow)
    int minClip = 5;                 // shortest clip counted (kMinClip)
    int anchorMismatches = 1;        // mismatches tolerated in an anchor beside the distinguishing base
    int flank = 200;                 // bases on each side whose depth is the local depth
    // VERIFIED
    double minSpan = 3;
    double spanControlFraction = 0.1;
    double maxClipFraction = 0.2;
    double strongSpanFraction = 0.3;
    double minPairSpan = 3;
    double pairControlFraction = 0.1;
    // REFUTED
    double minClipsRefute = 5;
    double clipControlFraction = 0.25;
    double minClipFractionRefute = 0.4;
    double minExpectedSpan = 10;     // the clip-fraction rule needs this many expected spanning reads
    double minExpectedPair = 5;      // the both-edges rule needs this many expected spanning fragments
    int minClipsPerEdge = 3;
    double vetoRatio = 0.12;         // JOIN.0: PP <= max(1, vetoRatio x (PA + AP))
    int vetoMinCross = 3;            // ... with min(PA, AP) >= this
    double vetoMinContradicting = 5; // a core with S = 0 and PP = 0 is refuted by PA + AP >= this
    // read-disputed sites
    int disputedMinDepth = 10;
    int pileupMinMapq = 20;
    int pileupMinBaseQ = 20;
    double disputedMinFraction = 0.5;
    double disputedClearFraction = 0.8;   // a "clear" site: the contig's base is carried by under 20% of the reads
    int endMargin = 100;             // a site or clip cluster this close to a contig end is "near an end"
    // clip clusters away from junctions
    int breakpointMinClips = 5;
    double breakpointMinDepthFraction = 0.10;
    // GC-against-depth curve and coverage discontinuities
    int gcWindow = 400;
    double depthStepRatio = 2.5;
    // integrity verdict
    double disputedPer100kb = 1.0;   // REVIEW above this many clear disputed sites per 100 kb away from ends (about QV 50)
    double minMappedPct = 95.0;
    double minCompleteness = 0.97;
    // linkage-break scan (layer L): copy-distinguishing sites and the molecules that link them
    int linkMinLength = 1000;        // contigs shorter than this are not scanned
    int linkSiteMinDepth = 20;       // a candidate site: depth, second base carried by >= linkSiteMinAlt reads and >= linkSiteFraction
    int linkSiteMinAlt = 5;
    double linkSiteFraction = 0.2;
    int linkGroupGap = 650;          // candidate sites closer than this form a stretch; sites farther apart are not linked by a fragment
    int linkPhaseMinDepth = 15;      // a phasing site: depth, and the other base carried by >= max(4, linkPhaseFraction x depth) reads
    double linkPhaseFraction = 0.15;
    int linkClipLength = 20;         // a clip counts as a clip pile site from this length
    int linkClipPile = 5;            // reads clipped within 3 bp of one point
    int linkNeighbours = 10;         // a site is tabulated with this many following sites
    int linkMinInformative = 8;      // templates informative for both sites for a chain step
    double linkBreakRatio = 0.12;    // BREAK: RR <= max(1, ratio x (RA + AR)) with RA + AR >= linkBreakMin
    int linkBreakMin = 6;
    int linkStrictMin = 5;           // strict BREAK: RA >= this and AR >= this (scaled by the sampled fraction, floor 3)
    int linkMinMapq = 10;            // reads below this MAPQ do not count in the linkage table
    // No phase call where depth exceeds this x the contig mean; 0 = off. Off by default: a misjoin
    // inside a contig sits at a collapsed repeat whose depth is locally about 2x, so the gate removed
    // real breaks. Multi-copy contigs are handled at contig level (multicopyRatio).
    double linkMaxDepthRatio = 0;
    // A contig whose mean depth is at least this x the single-copy depth is a multi-copy element
    // (a small plasmid whose copies differ): its REFUTED core, link and linkage rows become
    // MULTICOPY and are reported for review, not as breaks. 0 = off.
    double multicopyRatio = 2.0;
    std::size_t singleCopyMinLength = 20000;   // contigs at least this long give the single-copy depth
    // ---- v1.8 evaluation-completion numbers ----
    // census R10 (misassembly_patterns.md section 11): a linkage hit is a break (REFUTED) only when all hold
    double r10MinSkew = 0.2;         // min(RA, AR) >= this x max(RA, AR)
    int r10MinSide = 500;            // both sides of the break keep at least this many bases
    int r10LinkedRR = 3;             // a site pair straddling the break is linked: RR >= this ...
    double r10LinkedRatio = 0.3;     // ... and RA + AR <= this x RR
    // composite rows (arms, composite): the window may be this long at most, and spans this many cores at most
    std::size_t compositeMaxLength = 1200;
    int compositeMaxCores = 3;
    // pair-span dominance: a core is not VERIFIED by pairs alone unless PP >= this x max(PA, AP) (R2)
    double pairDominance = 3.0;
    // events: rows of one contig whose windows lie within this many bases of each other are one locus
    std::size_t eventGap = 200;
    // GC fit: contigs at least this long (evaluation-9)
    std::size_t gcFitMinLength = 20000;
};

struct Options {
    Thresholds thr;
    std::string mapper;        // program path or name; "" = no read audit
    double targetDepth = 125;  // sampled read depth; 0 = every read
    // Read the alignments from this SAM file (reads of a pair on consecutive lines, as a mapper
    // writes them) instead of running a mapper. For tests and for `tesseract-asm evaluate --sam`.
    std::string samPath;
    bool linkage = true;       // the linkage-break scan: a second mapping pass over the same read sample
    bool writeFiles = true;    // write evaluation*.tsv into Input::outDir
    bool verbose = true;       // the [evaluate] lines on stderr
    // ---- v1.8 evaluation-completion switches (src/v18_flags.h EvalRules); all off = the behaviour before them ----
    bool linkAll = false;        // evaluation-4: the linkage pass maps every read pair, with the unscaled break floors
    bool parityUnknown = false;  // evaluation-4: PARITY_UNKNOWN rows for a strict break in a stretch with an unmeasured step
    bool r10 = false;            // evaluation-4: REFUTED only when the census R10 break conditions hold, else FLAGGED
    bool arms = false;           // evaluation-5: bubble-arm composite junction rows; linkage and core/link rows reconciled
    bool composite = false;      // evaluation-6: composite core rows; a pair span must dominate PA and AP
    bool events = false;         // evaluation-7: rows merged into events (evaluation.events.tsv, summary, reports)
    bool graphNa = false;        // evaluation-8: refuted is "n/a" without a graph
    bool gcFitLong = false;      // evaluation-9: the GC fit uses contigs of at least Thresholds::gcFitMinLength
    // evaluation-8: a SPAdes assembly's contigs.paths, read against the graph given as --gfa / --fastg (cliMain)
    std::string spadesPaths;
    std::string fastgPath;
};

// The switches of Options set from the environment (TESSERACT_EVAL_*, src/v18_flags.h evalRules()).
void applyEvalRules(Options& opt);

// One row of evaluation.junctions.tsv.
struct Junction {
    std::size_t contig = 0;      // record index
    int index = 0;               // 1-based within the contig, by position
    std::string kind;            // link | core | clip | clipcore | linkage
    std::size_t start = 0, end = 0;   // the window [start, end), 0-based contig coordinates
    std::size_t cut = 0;         // where the read-supported N50 cuts the contig
    std::string segments;        // GFA segment ids with orientation: "a+,b-" or "p+,c-,n+"
    std::vector<std::string> segmentIds;   // the same without orientation
    // layer G
    bool core = false;
    int inDeg = 0, outDeg = 0;   // link: exits of the first unitig, entries of the second; core: its own
    std::size_t coreLen = 0;
    double depthPrev = 0, depthCore = 0, depthNext = 0;   // k-mer depth of the unitigs (GFA dp)
    double flowIn = 0, flowOut = 0;   // core: sum of entry (exit) depths over the core's depth
    std::string flow;            // core: shared | through | unclear; link: even | step
    // layer J
    bool hasJoin = false;
    std::string joinKind, joinSplit;
    double joinPairsFrom = -1, joinPairsTo = -1, joinRivalPairs = -1;
    long long joinThreadReads = -1;
    // layer R
    uint32_t span = 0, pairSpan = 0, pa = 0, ap = 0, aa = 0;
    uint32_t clipLeft = 0, clipRight = 0;   // reads that are ALT at the left / right edge
    double clipFraction = 0;     // C / (S + C), C = clipLeft + clipRight
    double controlSpan = 0, controlPair = 0;
    double depthLeft = 0, depthRight = 0;   // read depth of the flanks
    std::string verdict;         // VERIFIED | REFUTED | UNVERIFIED | ALT | MULTICOPY | FLAGGED | PARITY_UNKNOWN
    std::string note;            // why, short and greppable
    int event = 0;               // EVENTS: the event this row belongs to (0 = none)
};

// EVENTS: one locus, the rows of a contig whose windows overlap or lie within Thresholds::eventGap.
struct Event {
    int id = 0;
    std::size_t contig = 0;
    std::size_t start = 0, end = 0;
    std::size_t cut = 0;
    std::size_t rows = 0;
    std::string kinds;           // "core+linkage"
    std::string verdict;         // the strongest of the rows: REFUTED > FLAGGED > PARITY_UNKNOWN > MULTICOPY > ALT > UNVERIFIED
    std::string segments;
    uint32_t pp = 0, pa = 0, ap = 0;   // the evidence of the row that carries the verdict
    std::string note;            // the notes of the rows, joined with " | "
};

// One row of evaluation.disputed.tsv.
struct DisputedSite {
    std::size_t contig = 0;
    std::size_t pos = 0;         // 0-based
    std::string type;            // SNP | DEL | INS
    std::size_t length = 1;      // bases (DEL: the run of deleted contig bases)
    char ref = 'N';
    std::string alt;             // the reads' base; "-" for DEL; "+" for INS
    uint32_t depth = 0, altCount = 0;
    bool nearEnd = false;
    // The reads' base is carried by at least Thresholds::disputedClearFraction of them. A site
    // that is not clear is "mixed": typically two copies of a collapsed repeat that differ.
    bool clear = false;
};

// One row of evaluation.contigs.tsv.
struct ContigRow {
    std::string name;
    std::size_t length = 0;
    double gcPercent = 0;
    bool hasPath = false;
    std::size_t junctions = 0, cores = 0, verified = 0, unverified = 0, refuted = 0;
    std::size_t breakpoints = 0, alternatives = 0;
    std::size_t disputed = 0, disputedNearEnds = 0;
    std::size_t disputedClear = 0;   // clear sites away from the ends
    double meanDepth = 0, medianDepth = 0, gcResidual = 0;
    std::size_t lowDepthBases = 0, zeroDepthBases = 0;
    uint64_t reads = 0;
    double properPairPct = 0, mateElsewherePct = 0;
    std::size_t depthSteps = 0;
    std::string status;          // PASS | REVIEW | SUSPECT, "" without a read audit
};

// Everything behind a Result, row by row (the files are written from it).
struct Detail {
    std::vector<Junction> junctions;      // link and core rows, then clip and clipcore rows
    std::vector<DisputedSite> disputed;
    std::vector<ContigRow> contigs;
    std::vector<Event> events;            // EVENTS only
    std::vector<std::pair<std::string, std::string>> summary;   // evaluation.tsv, key and value
};

// Runs the evaluation, or returns Result() at once when TESSERACT_EVALUATE is off. Never fails
// the run: a layer that cannot run says so in the Result.
Result run(const Input& in);

// The module itself, with explicit options and without looking at TESSERACT_EVALUATE: what
// run() calls once the environment said yes. `detail`, when given, receives every row.
Result evaluateAssembly(const Input& in, const Options& opt, Detail* detail = nullptr);

// Layer G on its own: the link and core rows of every record that has a walk, in record order.
// `withPath`, when given, is set per record. No read is looked at.
std::vector<Junction> junctionInventory(const Input& in, std::vector<char>* withPath = nullptr);

// The same, with the composite rows (kind arm for `arms`, kind composite for `composite`).
std::vector<Junction> junctionInventory(const Input& in, bool arms, bool composite, const Thresholds& thr,
                                        std::vector<char>* withPath = nullptr);

// `tesseract-asm evaluate --contigs F [--gfa G] [-1 R1 -2 R2 | --12 F | -s F] -o DIR ...`:
// the evaluator on any contigs.fasta (argv[0] is "evaluate"). Returns the process exit status.
int cliMain(int argc, char** argv);

}  // namespace evaluate
}  // namespace ts
