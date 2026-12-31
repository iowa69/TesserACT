// Everything the run observed about itself, collected as it goes so the report
// can explain not just the final assembly but how each stage got there.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "correct.h"
#include "evaluate.h"
#include "gapfill.h"
#include "mappolish.h"
#include "organism_join.h"
#include "organism_layout.h"
#include "replicon.h"
#include "graph.h"
#include "polish.h"
#include "resolve.h"

namespace ts {

// One rung of the multi-k ladder.
struct KIteration {
    int k = 0;
    uint64_t totalKmers = 0;
    uint64_t distinctKmers = 0;
    uint64_t solidKmers = 0;
    uint32_t cutoff = 0;
    double peakCoverage = 0;
    // count -> distinct k-mers with that count, truncated for reporting.
    std::vector<uint64_t> countHistogram;

    size_t unitigsBuilt = 0;
    size_t lengthBuilt = 0;
    size_t n50Built = 0;
    size_t unitigsFinal = 0;
    size_t lengthFinal = 0;
    size_t n50Final = 0;
    double medianCoverage = 0;

    std::vector<SimplifyRoundStats> rounds;
    double countSeconds = 0;
    double graphSeconds = 0;
    double simplifySeconds = 0;
    size_t carryOverContigs = 0;
    size_t carryOverRescued = 0;   // k-mers admitted below the cutoff as trusted
    size_t gapsClosed = 0;         // dead-end pairs bridged by the gap closer
    size_t deadEndsBuilt = 0;      // dead ends in the raw graph, before any simplification
};

struct ContigRecord {
    size_t length = 0;
    double coverage = 0;
    double gcPercent = 0;
    size_t gapBases = 0;   // N runs introduced by scaffolding
};

// The whole run, in the order it happened.
// --cut-at-n (cut_at_n.h).
struct CutAtN {
    bool on = false;
    size_t contigs = 0, cut = 0, pieces = 0;          // contigs before; those with an N; written pieces of these
    size_t open = 0;                                  // N taken out
    size_t tooShort = 0, tooShortLetters = 0;         // pieces below the minimum length, left out
};

struct AssemblyReport {
    std::string version;
    std::string command;
    std::string startedAt;
    std::string mode;
    bool metagenome = false;         // asked for with --meta; written to report.json only then
    int threads = 0;
    double totalSeconds = 0;
    double peakMemoryBytes = 0;

    // input
    size_t reads = 0;
    uint64_t inputBases = 0;
    uint32_t maxReadLength = 0;
    uint64_t qualityTrimmedBases = 0;
    size_t   ladderRescued = 0;        // contigs recovered from a smaller rung
    uint64_t ladderRescuedBases = 0;
    bool paired = false;
    std::vector<std::string> inputFiles;

    // stages
    bool correctionRun = false;
    CorrectionStats correction;
    double correctionSeconds = 0;
    int correctionK = 0;

    std::vector<KIteration> iterations;

    bool resolveRun = false;
    ResolveStats resolve;
    double resolveSeconds = 0;
    std::vector<uint64_t> insertHistogram;   // index = fragment length

    bool gapFillRun = false;
    GapFillStats gapFill;

    // The organism model stage: which panel it consulted, what it joined,
    // and which accessions the model was built without.
    MapPolishStats mapPolish;
    bool organismRun = false;
    OrganismJoinStats organism;
    LayoutStats layout;
    RepliconAssignment replicons;
    std::string organismName;
    uint32_t organismGenomes = 0;
    uint32_t organismPlasmids = 0;
    std::vector<std::string> organismExcluded;

    bool polishRun = false;
    PolishStats polish;
    double polishSeconds = 0;

    // output
    std::vector<ContigRecord> contigs;   // the scaffolds; without a gap those are the contigs
    std::vector<std::pair<std::string, ContigRecord>> longest;   // the 50 longest records of contigs.fasta, name and letters as written
    size_t totalLength = 0;
    size_t n50 = 0, n90 = 0, l50 = 0;
    size_t largest = 0;
    double gcPercent = 0;
    double meanCoverage = 0;
    size_t gapBases = 0;
    size_t gfaSegments = 0;
    size_t gfaLinks = 0;

    // The contigs as written to contigs.fasta: split at every N, after the terminal-overlap trim
    // (and any split post-processing). Scaffolding raises n50/largest above these by asserting
    // an order across gaps; it adds no assembled sequence. Reporting only the scaffold figure is
    // how a layout change gets read as an assembly improvement, so both travel together
    // everywhere they are shown. (Release 1.3.0 counted the scaffolds split at runs of 10+ N,
    // before the trim; that described no written file -- emission fix 17.)
    size_t scaffoldGaps = 0;     // number of N-runs of any length (= the gaps of scaffolds.agp)
    size_t contigPieces = 0;     // contigs.fasta records
    size_t contigN50 = 0;
    size_t contigLargest = 0;
    size_t contigTotal = 0;      // bases in contigs.fasta (called bases; the records hold no N)
    CutAtN cutAtN;               // written to the reports only when it is on
    size_t byGene = 0;           // uncertain letters that a gene chose (gene_witness.h)
    size_t lookedAgain = 0, lookChanged = 0, lookFilled = 0;     // uncertain letters asked on the finished text (certainty::lookAgain); of them another letter, and a letter for an N
    size_t brokenGenes = 0;      // ... that would have broken a gene and are N (gene_veto.h)
    size_t trimmedOverlaps = 0;      // terminal repeat overlaps trimmed from the records
    size_t trimmedOverlapBases = 0;  // bases they removed

    // Organism Model 2.0 (C3): the report.json "om2" object, rendered by om2_output.cpp. Empty
    // unless an om2 flag ran (TESSERACT_OM2_OUTPUT, TESSERACT_OM2_AGP_EVIDENCE, detection),
    // and then no key is written: a flags-off report is the release's byte for byte.
    std::string om2Json;

    // Phase 2 (EVAL_PLAN_P2 s5.2): the report.json "p2" object -- one block for every W1 feature,
    // rendered by p2::p2BlockJson (emit-B) with emit-A's r2/r3/f5 members (p2::reportJsonMembers).
    // Every assembler run sets it; with every TESSERACT_P2_* flag off it holds only enabled=0 and
    // zero counters. `p2` is what report.html shows of it.
    std::string p2Json;
    struct P2Html {
        bool selfQa = false;
        bool alarm = false;
        std::string verdict;
        double completeness = 0, qvRead0 = 0;
        uint64_t missingGt10x = 0, missing3to10 = 0, spikeSolid = 0, spikeRef = 0;
        bool ends = false;
        size_t endRows = 0, endsAudited = 0, tipEnds = 0, tipBases = 0, lowercasedBases = 0;
        bool detect = false;
        std::string detectCall, detectBest;
        double detectBestScore = 0;
        bool provenance = false;
    } p2;

    // v1.8 evaluation (src/evaluate.h), filled by evaluate::run before the reports are written.
    // Default-constructed (ran = false) unless TESSERACT_EVALUATE=1, and then report.json has no
    // "evaluation" key and report.html no "Evaluation" section: a flags-off report is the
    // release's byte for byte.
    evaluate::Result evaluation;

    // v1.8 SC (src/selfcal.h): the "selfcal" object of report.json and the body of report.html's
    // "Self-calibration" section. Empty unless TESSERACT_SELFCAL / TESSERACT_STRAND_* ran, and then
    // no key and no section are written: a flags-off report is the release's byte for byte.
    std::string selfcalJson;
    std::string selfcalHtml;

    // v1.8 graph figure (src/report_graph.h): the body of report.html's "Assembly graph" section,
    // as report_graph::render returned it. Empty unless TESSERACT_GRAPH_FIGURE_CMD is set, and
    // then no section is written.
    std::string graphFigureHtml;
    // The repair of contigs that run from one place into another (src/mosaic_open.h), likewise: "mosaic", one line. Empty unless
    // TESSERACT_MOSAIC is 1 or 3.
    std::string readsJson;               // reads_place.h: where the reads were kept for the last steps, and why
    std::string mosaicJson;
    std::string mosaicHtml;
    std::string secondCopyJson, secondCopyHtml;
    // 1.9.2, the second layer (src/second_layer_apply.h): the "second_layer" object of report.json and one line of
    // report.html's checks. Empty unless TESSERACT_SECOND_LAYER is 1.
    std::string secondLayerJson;
    std::string secondLayerHtml;
    size_t secondLayerLinks = 0;
    std::string lastLinksJson;           // the last question to the known links (src/last_links.h): "last_links"; its sentence stands behind that of the layer
    // 1.9.2: the same section drawn by the browser (src/report_graph_view.h); shown before the figure.
    std::string graphViewHtml;

    // A run that went on from a save point (src/save_point.h): "continued", and a sentence. Empty for a run from the start.
    std::string continuedJson, continuedHtml;

    // Recomputes the derived summary fields from `contigs`.
    void finalize();
};

// Self-contained HTML: all CSS and JS inlined, no external requests.
bool writeHtmlReport(const std::string& path, const AssemblyReport& rep, std::string& error);
bool writeJsonReport(const std::string& path, const AssemblyReport& rep, std::string& error);

}  // namespace ts
