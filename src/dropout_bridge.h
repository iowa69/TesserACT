// Bridging facing dead ends across read-coverage dropouts (TESSERACT_DROPOUT_BRIDGE; default
// OFF in 1.4-dev, ON since 1.4.0 -- src/defaults.h; =0 turns it off; option package).
//
// A de Bruijn graph breaks wherever the reads are too thin for the k-mers to pass the
// solidity cutoff, even though individual reads still run straight across the thin
// stretch. Such a dropout leaves two dead ends facing each other with nothing in the
// graph to join them. This stage looks for reads that leave one dead end's terminal
// window and, further along the same read, enter another dead end's terminal window,
// and bridges the pair when enough independent fragments agree on the bases between.
//
// It runs once, on the final-rung simplified graph, before the paired-end resolver.
//
// Reads are examined THROUGH the error corrector's mask (raw bases), unlike the design's
// first draft: correctReads masks from wherever correction stalls to the read's end, so a
// read spanning a dropout almost always has the far flank masked. On the 2x301 sentinel a
// masked scan found 3 nominations from 25,804 anchor-hitting reads; the raw scan finds 188.
// Every inserted base is either a flank base already in the graph or a consensus base
// carried by at least `minReads` distinct fragments that hold unique anchors of both
// flanks. The bridge unitig follows closeGapsByOverlap's insertBridge convention.
#pragma once

#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

#include "dropout_single.h"
#include "graph.h"
#include "seqio.h"

namespace ts {

// OF: one decided pair, as printed in its "[dropout-single]" line.
struct SingleDecisionRow {
    uint32_t unitigA = 0, unitigB = 0;
    int endA = 0, endB = 0;
    size_t reads = 0;             // reads of the one fragment that cross
    size_t inserted = 0, weak = 0;
    size_t flankWeak = 0;         // flank bases the crossing read contradicts
    int support = 0;              // other reads leaving a tip that follow the bridge
    std::string gapBases;         // the inserted bases, a -> b
    dsingle::Candidate candidate;
    dsingle::Decision decision;
};

struct DropoutBridgeStats {
    int k = 0;
    uint32_t minReads = 0;
    double medianCoverage = 0;
    size_t deadEnds = 0;          // live unitig ends with no link
    size_t eligible = 0;          // dead ends passing length/coverage AND keeping >= 1 anchor
    size_t endsNoAnchor = 0;      // passed length/coverage but lost every anchor
    size_t anchors = 0;           // distinct window A-mers kept (unique in windows and graph)
    size_t anchorsDropped = 0;    // distinct window A-mers dropped (repeated)
    size_t readsHit = 0;          // reads with at least one anchor hit
    size_t maskedHits = 0;        // anchor hits whose 31 read bases include an EC-masked base
    size_t nominations = 0;       // read-level nominations (before any dedup)
    size_t pairsNominated = 0;    // distinct unordered end pairs with >= 1 nomination
    size_t refMinReads = 0;       // fewer than minReads distinct pair ids
    size_t refDup = 0;            // fewer than minReads distinct fragments after start dedup
    size_t refModal = 0;          // modal gap below 2/3 of fragments or below minReads
    size_t refConsensus = 0;      // some gap position below 2/3 agreement
    size_t refCompeting = 0;      // an end has another partner with >= 2 distinct pairs
    size_t refOverlap = 0;        // negative gap whose overlap disagrees between the flanks
    size_t refLowComplexity = 0;  // windows + consensus low-complexity
    size_t refSelf = 0;           // both ends on one unitig (circularising; not done in round 1)
    size_t bridged = 0;
    size_t overlapBridged = 0;    // bridged with gap < 0
    size_t bpAdded = 0;           // consensus bases inserted (sum of max(gap, 0))
    size_t rawGapVotes = 0;       // consensus votes of accepted bridges read through the EC mask
    size_t merged = 0;            // merges done by the post-bridge compact()
    double rssDeltaMb = 0;
    double seconds = 0;
    std::string error;            // non-empty only if the graph failed validate() afterwards
    bool enabled = false;         // 1.4-dev: false for the idle line a run without the flag prints
    // OF (TESSERACT_DROPOUT_SINGLE; src/dropout_single.h). Zero and empty when the flag is 0; none of
    // it is part of the counter line.
    int singleMode = 0;
    size_t singleCandidates = 0;  // end pairs that exactly one fragment nominates
    size_t singleApproved = 0;    // of those, the ones the decision joins (mode 2: would join)
    size_t singleBridged = 0;     // bridges made (mode 1); they are counted in `bridged` too
    std::vector<dsingle::Junction> singleJunctions;   // the bridges made, for the weak-base marking
    std::vector<SingleDecisionRow> singleDecisions;   // every decided pair, in the order of the log
    dsingle::Calibration singleCalibration;
    // the controls: cuts that one fragment crosses and how many the rule recovers; false one-fragment
    // nominations between control ends and how many the posterior would join
    size_t singleControlOnce = 0, singleControlRecovered = 0;
    size_t singleControlFalse = 0, singleControlFalseJoined = 0;
    double singleExpectedFalse = 0;   // expected false one-fragment nominations among all dead ends (upper bound)
};

// Bridges dropouts in `g` in place. `threads` workers scan the reads. `minReads` is the
// evidence floor (distinct pairs and distinct fragment starts). With `trace`, prints one
// "[dropoutbridge-join]" line per bridge and one "[dropoutbridge-refused]" line per end
// pair that reached minReads distinct pairs but was refused.
//
// OF (TESSERACT_DROPOUT_SINGLE = 1 decide, 2 audit; default 0): end pairs that exactly ONE fragment
// nominates are decided by dsingle::decide() on a calibration taken from the same read scan, and
// every decision is printed as a "[dropout-single] ..." line. Mode 2 prints and changes nothing.
//
// One fragment supports one join: while TESSERACT_SINGLE_GUARD or TESSERACT_TIPS acts (1), a fragment that
// crosses a join already made, or whose mates vouched for one, is no evidence for another. `spent` (may be
// null) takes the ids of these fragments, for the stages that follow (tip_overlap.h). A bridge that one
// fragment crosses and TIPS proposes needs SINGLE's tests as well while TESSERACT_SINGLE_GUARD acts.
DropoutBridgeStats bridgeDropouts(UnitigGraph& g, const SequenceStore& reads, int threads,
                                  uint32_t minReads, bool trace, std::set<uint64_t>* spent = nullptr);

// The single "[dropoutbridge] ..." counter line (no trailing newline). 1.4-dev: printed on
// every run (OBJECTIVE A2); a run without TESSERACT_DROPOUT_BRIDGE=1 prints the zero line with
// the trailing field enabled=0.
std::string formatDropoutBridgeStats(const DropoutBridgeStats& s);

}  // namespace ts
