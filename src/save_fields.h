// The parts of everything that a save point holds, by name (save_archive.h). Each list is counted by the compiler: a struct that got a new part
// stops the build here until the part is in its list. If the new part is one that no later step needs, it belongs in the list all the same.
#pragma once

#include "assembler.h"
#include "counter.h"
#include "deep_norm.h"
#include "dropout_single.h"
#include "evaluate.h"
#include "gap_note.h"
#include "gfa.h"
#include "graph.h"
#include "label_depth.h"
#include "report.h"
#include "save_archive.h"
#include "save_point.h"
#include "selfcal.h"
#include "seqio.h"

namespace ts { namespace save {

struct Fields {
    template <class T> struct Always : std::false_type {};
    template <class A, class T> static void of(A&, T&) { static_assert(Always<T>::value, "this type has no list of its parts here"); }

    // ---- the head ----
    template <class A> static void of(A& a, InputFile& x) { TS_PARTS(a, x, (role)(path)(size)(content)); }
    template <class A> static void of(A& a, Switch& x) { TS_PARTS(a, x, (name)(set)(value)); }
    template <class A> static void of(A& a, Engine& x) { TS_PARTS(a, x, (version)(sources)(commit)); }
    template <class A> static void of(A& a, Stretch& x) { TS_PARTS(a, x, (upTo)(engine)(seconds)); }
    template <class A> static void of(A& a, Head& x) { TS_PARTS(a, x, (point)(startedAt)(command)(stretches)(seconds)(metagenome)(files)(options)(asked)(learned)(set)(known)); }
    template <class A> static void of(A& a, Program& x) { TS_PARTS(a, x, (fired)(stepsLeftOut)(peakMemory)(firstPeak)(said)); }

    // ---- reads ----
    template <class A> static void of(A& a, LoadStats& x) { TS_PARTS(a, x, (files)(records)(interRecordBlankLines)(dotSuffixMatePairs)); }
    template <class A> static void of(A& a, QualityTrim& x) { TS_PARTS(a, x, (enabled)(windowSize)(meanQuality)(phredOffset)); }
    template <class A> static void of(A& a, SequenceStore::Replaced& x) { TS_PARTS(a, x, (at)(change)); }
    // The letters as sequenced are in memory at a save point (Assembler::savePoint_).
    template <class A> static void of(A& a, SequenceStore& x) {
        TS_COUNTED(x, (data_)(ambiguous_)(offsets_)(totalBases_)(maxLen_)(paired_)(pairedReads_)(qtrim_)(trimmedBases_)(originalData_)(originalAmbiguous_)(originalQualities_)(qualityValues_)(qualityBits_)(originalsOnly_)(originalQualitiesRetained_)(originalsHidden_)(confident_)(loadStats_)(rememberInput_)(inputAmbiguous_)(replacedBases_)(laid_));
        if constexpr (A::does == Does::Measure || A::does == Does::Write) if (x.laid_) throw Failed("the letters as sequenced are in a file");
        TS_THINGS(a, x, (data_)(ambiguous_)(offsets_)(totalBases_)(maxLen_)(paired_)(pairedReads_)(qtrim_)(trimmedBases_)(originalData_)(originalAmbiguous_)(originalQualities_)(qualityValues_)(qualityBits_)(originalsOnly_)(originalQualitiesRetained_)(originalsHidden_)(confident_)(loadStats_)(rememberInput_)(inputAmbiguous_)(replacedBases_));
        if constexpr (A::does == Does::Read) x.laid_.reset();
    }
    template <class A> static void of(A& a, DeepHold::Run& x) { TS_PARTS(a, x, (read)(from)(to)); }
    template <class A> static void of(A& a, DeepHold& x) { TS_PARTS(a, x, (ids_)(marked_)); }

    // ---- words ----
    template <class A, class T> static void of(A& a, ZeroedArray<T>& x) {
        uint64_t n = x.size();
        a.part("size", n);
        if constexpr (A::does == Does::Read) {
            if (n > a.left() / sizeof(T)) throw Failed("a table is longer than its section");
            x = n ? ZeroedArray<T>(static_cast<size_t>(n)) : ZeroedArray<T>();
        }
        a.block(n ? &x[0] : nullptr, static_cast<size_t>(n));
    }
    // A table by reference points into the reads that it was made from; none is held at a save point.
    template <class A> static void of(A& a, KmerTable& x) {
        TS_COUNTED(x, (cells_)(cap_)(size_)(step_)(words_)(k_)(seed_)(byReference_)(text_)(bases_)(moreBases_)(more_));
        if constexpr (A::does == Does::Measure || A::does == Does::Write) if (x.byReference_ || x.text_) throw Failed("a table of words points into the reads");
        TS_THINGS(a, x, (cells_)(cap_)(size_)(step_)(words_)(k_)(seed_)(byReference_)(bases_)(moreBases_)(more_));
        if constexpr (A::does == Does::Read) x.text_ = nullptr;
    }
    template <class A> static void of(A& a, LabelDepth& x) { TS_PARTS(a, x, (k_)(graphK_)(weight_)(all_)(left_)(carried_)); }

    // ---- graph ----
    template <class A> static void of(A& a, Link& x) { TS_PARTS(a, x, (to)(toEnd)); }
    template <class A> static void of(A& a, Unitig& x) { TS_PARTS(a, x, (seq)(coverage)(deleted)(ends)); }
    // The strand table of a rung belongs to the ladder, which has let go of it.
    template <class A> static void of(A& a, UnitigGraph& x) {
        TS_COUNTED(x, (nodes)(ledgerReadLen_)(ledgerRound_)(ledgerDepth_)(ledgerCleanup_)(sc_)(bubbleRelOverride_)(k_)(threads_)(keepHairpins_)(hairpinsKept_)(hairpinsDropped_));
        if constexpr (A::does == Does::Measure || A::does == Does::Write) if (x.sc_) throw Failed("the graph still holds the strand table of a rung");
        TS_THINGS(a, x, (nodes)(ledgerReadLen_)(ledgerRound_)(ledgerDepth_)(ledgerCleanup_)(bubbleRelOverride_)(k_)(threads_)(keepHairpins_)(hairpinsKept_)(hairpinsDropped_));
        if constexpr (A::does == Does::Read) x.sc_ = nullptr;
    }
    template <class A> static void of(A& a, GfaPath& x) { TS_PARTS(a, x, (name)(oriented)(gaps)); }
    template <class A> static void of(A& a, GapNote& x) { TS_PARTS(a, x, (at)(length)(kind)(measured)(estimate)(spread)(repeat)(copies)); }
    template <class A> static void of(A& a, dsingle::Junction& x) { TS_PARTS(a, x, (left)(gap)(right)(weak)(weakLeft)(weakRight)(a)(b)(tell)(tellAt)(tipLeft)(tipRight)(overlap)(outLeft)(outRight)(oneReadLength)(stage)(row)(blank)(other)(wrong)(reads)(otherReads)); }

    // ---- report ----
    template <class A> static void of(A& a, SimplifyRoundStats& x) { TS_PARTS(a, x, (round)(tipsRemoved)(bubblesPopped)(chimerasRemoved)(isolatedRemoved)(lowDepthRemoved)(deadEndsJoined)(deadEnds)(merged)(unitigs)(n50)(totalLength)); }
    template <class A> static void of(A& a, CorrectionStats& x) { TS_PARTS(a, x, (readsExamined)(readsCorrected)(basesCorrected)(readsUncorrectable)(basesMasked)(ambiguousExtensions)(ambiguityMaskedBases)); }
    template <class A> static void of(A& a, InsertModel& x) { TS_PARTS(a, x, (mean)(stddev)(minPlausible)(maxPlausible)(observations)(usable)); }
    template <class A> static void of(A& a, LibGuardStats& x) { TS_PARTS(a, x, (enabled)(evaluated)(fired)(pairs)(sameUnitig)(inward)(outward)(dovetail)(sameStrand)(frObservations)(outwardFrac)(frFit)(outwardEvaluable)(reason)(deepVisible)(inputPairs)(thinnedPairs)(visibleTail)); }
    template <class A> static void of(A& a, ResolveStats& x) { TS_PARTS(a, x, (readsMapped)(pairsLinking)(distinctLinks)(pathsBuilt)(unitigsJoined)(scaffoldJoins)(gapBases)(insert)(theta)(repeatThreshold)(legacyMedian)(thetaEstimator)(thetaPopulation)(libGuard)); }
    template <class A> static void of(A& a, GapFillStats& x) { TS_PARTS(a, x, (gapsSeen)(gapsClosed)(gapsAmbiguous)(gapsNoPath)(gapsThinPool)(gapsOutOfBudget)(strictBudget)(gapsTruncated)(gapsTruncatedAccepted)(gapsTruncatedRefused)(gapsCapped)(gapsCappedAccepted)(searches)(seedBelowFloor)(targetBelowFloor)(backoff)(seedBackedOff)(targetBackedOff)(backoffAttempts)(closedAfterBackoff)(trimmedBp)(backoffCancelled)(skipInputN)(inputNProvenance)(readsInputN)(recruitedInputN)(kmersSkippedInputN)(meanLocalDepth)(meanFloor)(readsRecruited)(nBasesRemoved)(basesInserted)(seconds)); }
    template <class A> static void of(A& a, MapPolishStats& x) { TS_PARTS(a, x, (ran)(mapper)(reads)(alignedReads)(malformed)(positions)(substitutions)(deletions)(insertions)(meanDepth)(seconds)(error)); }
    template <class A> static void of(A& a, OrganismJoinStats& x) { TS_PARTS(a, x, (contigsIn)(contigsOut)(markersFound)(endsWithMarkers)(candidates)(joins)(chromosomeJoins)(plasmidJoins)(gapBases)(rejectedWeak)(rejectedNotMutual)(rejectedInconsistent)(rejectedInsertionSeq)(insertionSiteJoins)(rounds)(overlapMerges)(overlapUnconfirmed)); }
    template <class A> static void of(A& a, LayoutStats& x) { TS_PARTS(a, x, (run)(track)(trackMarkers)(sharedMarkers)(contigsIn)(contigsOut)(placed)(unplaced)(incoherent)(dropped)(scaffolds)(gapBases)(overlapMerges)(plasmidSkipped)); }
    template <class A> static void of(A& a, RepliconCall& x) { TS_PARTS(a, x, (cls)(group)(circular)(depthRatio)(basis)); }
    template <class A> static void of(A& a, RepliconAssignment& x) { TS_PARTS(a, x, (calls)(chromosomeContigs)(plasmidContigs)(unassignedContigs)(plasmidGroups)(circularContigs)(modalDepth)); }
    template <class A> static void of(A& a, QualityPolishStats& x) { TS_PARTS(a, x, (enabled)(provenanceAvailable)(originalBytes)(placementBytes)(candidateBytes)(candidatePositions)(alternateProposals)(extraChanges)(informativeFragmentSites)(uniformFragmentSites)(maxFragmentDepth)(eligibleObservations)(excludedOriginalAmbiguous)(excludedMasked)(excludedModified)(excludedMissingQuality)(uniformObservations)(cappedObservations)(belowDepth)(oneOrientation)(belowPosterior)(tied)(overflow)); }
    template <class A> static void of(A& a, PolishNStats& x) { TS_PARTS(a, x, (skipN)(positionsWithVotes)(wouldReplace)(replaced)(runs)(runsTouched)(runsFullyReplaced)); }
    template <class A> static void of(A& a, PolishStats& x) { TS_PARTS(a, x, (readsUsed)(basesChanged)(positionsCovered)(lowCoveragePositions)(meanDepth)(quality)(nRuns)); }
    template <class A> static void of(A& a, KIteration& x) { TS_PARTS(a, x, (k)(totalKmers)(distinctKmers)(solidKmers)(cutoff)(peakCoverage)(countHistogram)(unitigsBuilt)(lengthBuilt)(n50Built)(unitigsFinal)(lengthFinal)(n50Final)(medianCoverage)(rounds)(countSeconds)(graphSeconds)(simplifySeconds)(carryOverContigs)(carryOverRescued)(gapsClosed)(deadEndsBuilt)); }
    template <class A> static void of(A& a, ContigRecord& x) { TS_PARTS(a, x, (length)(coverage)(gcPercent)(gapBases)); }
    template <class A> static void of(A& a, CutAtN& x) { TS_PARTS(a, x, (on)(contigs)(cut)(pieces)(open)(tooShort)(tooShortLetters)); }
    template <class A> static void of(A& a, evaluate::Result& x) { TS_PARTS(a, x, (ran)(verdict)(readAudit)(mapper)(readAuditNote)(mappedPct)(properPairPct)(junctions)(verified)(unverified)(refuted)(disputedSites)(readSupportedN50)(readSupportedN50Strict)(findings)(highlightSegments)(filesWritten)(json)(html)(seconds)(links)(cores)(sharedCores)(unverifiedCores)(suspectCores)(breakpoints)(linkageRan)(linkageStretches)(linkageBreaks)(linkageMosaics)(alternativeClusters)(recordsWithPath)(n50)(disputedSnp)(disputedIndel)(disputedNearEnds)(disputedClear)(coverageDiscontinuities)(sampledFraction)(sampledDepth)(gcBias)(gcCurve)(verdictReasons)(multicopyRows)(refutedEvents)(linkageUnmeasured)(singleCopyDepth)(linkageFraction)(linkageParityUnknown)(linkageFlagged)(compositeRows)(events)(eventsRefuted)(eventsFlagged)(graphUsed)(gcFitWindows)(gcFitLong)); }
    template <class A> static void of(A& a, AssemblyReport::P2Html& x) { TS_PARTS(a, x, (selfQa)(alarm)(verdict)(completeness)(qvRead0)(missingGt10x)(missing3to10)(spikeSolid)(spikeRef)(ends)(endRows)(endsAudited)(tipEnds)(tipBases)(lowercasedBases)(detect)(detectCall)(detectBest)(detectBestScore)(provenance)); }
    template <class A> static void of(A& a, AssemblyReport& x) { TS_PARTS(a, x, (version)(command)(startedAt)(mode)(metagenome)(threads)(totalSeconds)(peakMemoryBytes)(reads)(inputBases)(maxReadLength)(qualityTrimmedBases)(ladderRescued)(ladderRescuedBases)(paired)(inputFiles)(correctionRun)(correction)(correctionSeconds)(correctionK)(iterations)(resolveRun)(resolve)(resolveSeconds)(insertHistogram)(gapFillRun)(gapFill)(mapPolish)(organismRun)(organism)(layout)(replicons)(organismName)(organismGenomes)(organismPlasmids)(organismExcluded)(polishRun)(polish)(polishSeconds)(contigs)(longest)(totalLength)(n50)(n90)(l50)(largest)(gcPercent)(meanCoverage)(gapBases)(gfaSegments)(gfaLinks)(scaffoldGaps)(contigPieces)(contigN50)(contigLargest)(contigTotal)(cutAtN)(byGene)(lookedAgain)(lookChanged)(lookFilled)(brokenGenes)(trimmedOverlaps)(trimmedOverlapBases)(om2Json)(p2Json)(p2)(evaluation)(selfcalJson)(selfcalHtml)(graphFigureHtml)(readsJson)(mosaicJson)(mosaicHtml)(secondCopyJson)(secondCopyHtml)(secondLayerJson)(secondLayerHtml)(secondLayerLinks)(lastLinksJson)(graphViewHtml)(continuedJson)(continuedHtml)); }

    // ---- the strand formula (selfcal.h): its report is a static object, read at the end of the run ----
    template <class A> static void of(A& a, v18::SelfcalFlags& x) { TS_PARTS(a, x, (selfcal)(bubbles)(tips)(ec)(absVeto)(additive)(cap)(floorRatio)(errRatio)(undRatio)(tipCap)(ecCap)(dumpDir)); }
    template <class A> static void of(A& a, selfcal::Model& x) { TS_PARTS(a, x, (fitted)(gate)(protect)(borderline)(gateWhy)(depth)(kappa)(eps)(longUnitigs)(realChunks)(realQ05)(shortUnitigs)(shortQ05)(realFloorShare)(errRealFrac)(modelAlpha)(falseErr)(falseErrUb)(falseErrHits)(partnerExcluded)(kappaArm)(gateObs)(realFpEmp)(oneStrandLoad)(pit05)(pit10)(sampleEligible)(errBand)(errCands)(errHit)(errExp)(bfReal)(bfError)); }
    template <class A> static void of(A& a, selfcal::SiteCounts& x) { TS_PARTS(a, x, (eval)(error)(real)(undecided)(popFloor)(popError)(popUndecided)(popAbs)(popRelease)(keepReal)(keepUndecided)(keepErrorAbove)(absPopOfReal)(absCutOfReal)(errPops)(errPopsLowKept)(coreBypass)(coreVeto)(strandClip)(strandKeep)); }
    template <class A> static void of(A& a, selfcal::RungSummary& x) { TS_PARTS(a, x, (k)(built)(tableEntries)(shift)(tableBytes)(readsScanned)(seconds)(model)(bubble)(tip)(ec)(alarm)(gateHistory)(undPopNoEvidence)(undPopLeaky)(undPopAmbiguous)(undKeptNoEvidence)(undKeptLeaky)); }
    template <class A> static void of(A& a, selfcal::Ladder& x) { TS_PARTS(a, x, (ran)(k)(ratios)(n50Strand)(n50Blind)(removedStrand)(removedBlind)(n50Start)); }
    template <class A> static void of(A& a, selfcal::Report& x) { TS_PARTS(a, x, (cfg)(enabled)(bases)(rungs)(ladder)); }

    // ---- the assembler itself ----
    template <class A> static void of(A& a, matejoin::Model& x) { TS_PARTS(a, x, (top)(length)(beyond)(wrong)(both)(apart)(meanWrong)(bad)(repeats)(period)(pairs)(middle)(usable)); }
    template <class A> static void of(A& a, MateWords& x) { TS_PARTS(a, x, (length_)(joined_)(model_)); }
    template <class A> static void of(A& a, weakk::ErrorRates& x) { TS_PARTS(a, x, (all)(confident)(other)(byQuality)(rawFalseShare)); }
    template <class A> static void of(A& a, ladder::ErrorModel& x) { TS_PARTS(a, x, (wrong)); }
    template <class A> static void of(A& a, ladder::Model& x) { TS_PARTS(a, x, (ready)(err)(eta)(stray)(chance)(repeatShare)(repeatRate)(accident)(crossing)(controls)(decoys)(controlVotes)(decoyVotes)(controlsKept)(decoysKept)); }
    template <class A> static void of(A& a, knots::Road& x) { TS_PARTS(a, x, (k)(from)(to)(text)(copies)(length)); }
    template <class A> static void of(A& a, LibraryQC& x) { TS_PARTS(a, x, (loaded)(source)(spectrumReliable)(spectrumK)(peakDepth)(genomeSize)(genomeSizeCore)(readDepth)(errorKmerFraction)(repeatFraction)(errorModelHasData)(errorRate)(insertUsable)(insertPeak)(insertMean)(insertSd)(insertP1)(insertP99)(insertObservations)(meanReadLength)); }
    template <class A> static void of(A& a, AssemblyStats& x) { TS_PARTS(a, x, (contigs)(totalLength)(n50)(largest)(meanCoverage)(gcPercent)(seconds)(kUsed)); }
    // Every member is counted, so that a new one is not forgotten; reads_, report_ and the tables of depths have sections of their own. Not written are
    // those that this run makes itself: what it was asked for (opt_, memoryAsked_, atStart_, before_, inputFiles_, the two of the developer batch) and what it reads from
    // files that are held against those of the first run (organismModel_, isPanel_); and those that only the ladder needs, which sets them itself (firstK_, linkMates_, linkOdds_, linksGiven_).
    template <class A> static void of(A& a, Assembler& x) {
        TS_COUNTED(x, (atStart_)(before_)(inputFiles_)(memoryNoted_)(basePeak_)(memoryAsked_)(seenThrice_)(mateWords_)(onceWords_)(weakErrorRates_)(baseK_)(finalK_)(firstK_)(linkMates_)(linkOdds_)(linksGiven_)(labelDepth_)(ownDepth_)(roads_)(ladderModel_)(ecBoundRatio_)(diagnosticBatchComplete_)(diagnosticForkChild_)(opt_)(qc_)(reads_)(organismModel_)(isPanel_)(stats_)(report_));
        TS_THINGS(a, x, (memoryNoted_)(basePeak_)(seenThrice_)(mateWords_)(onceWords_)(weakErrorRates_)(baseK_)(finalK_)(roads_)(ladderModel_)(ecBoundRatio_)(qc_)(stats_));
    }
    static void setThreads(UnitigGraph& x, int threads) { x.threads_ = threads; }           // no result depends on it (graph.h)
};

}}  // namespace ts::save
