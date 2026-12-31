// What the parts of Assembler::run() hand to each other.
//
// The run is cut where a save point can be written (save_point.h). A part behind a cut is a function of its own and sees nothing of what stood
// before it but the members of Assembler and the struct that it is given; so the compiler proves that the struct has everything. Whoever lets a
// later part use something new from an earlier one has to put it into the struct, and then it is in the file too (assembler_save.cpp).
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "assembler.h"
#include "base_certainty.h"
#include "deep_norm.h"
#include "dev_fork_batch.h"
#include "dropout_single.h"
#include "gap_note.h"
#include "gfa.h"
#include "om2_clonal.h"
#include "om2_close.h"
#include "om2_ledger.h"
#include "p2_emitb.h"
#include "p2_provenance.h"
#include "util.h"
#include "v18_flags.h"

namespace ts {

// Made at the start of every run, also of one that goes on from a save point: nothing of it is in the file.
struct Assembler::Begun {
    util::Timer& total;
    p2::EmitBState& p2state;
    p2::ProvenanceInput& p2provIn;
    p2::ProvenanceJob& p2prov;
    const v18::Hooks& v18hooks;
    dev::ForkBatch& diagnosticBatch;
    size_t& staleRemoved;
    std::function<void()> removeOldOutputs;
    struct Ledger { bool on; std::function<void()> close; } ledgerScope;
};

// What one part leaves to the next. The parts work on it in place, so that whoever holds an address in it keeps it.
// All of it is written at every point, also what is still empty there or not asked for any more: nobody can read what a point left out.
struct Assembler::Between {
    std::vector<int> ladder;
    std::vector<uint8_t> inputAmbiguousReads;         // reads with a letter that is no base, as they were sequenced
    bool reloadForTips = false;                       // the reads as sequenced were dropped, and TESSERACT_TIPS wants them again
    size_t thinnedPairs = 0;                          // pairs that TESSERACT_DEEP_NORM masked
    std::vector<uint32_t> thinned;                    // with deepHold: the reads that DEEP_VISIBLE hides
    DeepHold deepHold;
    std::vector<std::string> ladderReserve;           // long contigs of the smaller words, for what the last graph lost
    UnitigGraph graph;
    size_t minLen = 0;
    int finalK = 0;
    std::vector<std::string> seqs;
    std::vector<double> covs;
    std::vector<GfaPath> gfaPaths;
    std::vector<char> layoutMembers;
    std::vector<GapNotes> gapNotes;
    std::vector<dsingle::Junction> singleJunctions, genomeJunctions;

    // The reads in a file beside the results (held_pairs.h), if an earlier step has put them there. Not in the save point: where there are none, the last steps make their own.
    std::vector<std::shared_ptr<certainty::HeldPairs>> onDisk;

    save::Program program;                            // filled just before it is written, and put back by resume_()

    // The stages of Organism Model 2.0 are experimental and off. What they leave is not in the file: when one of them ran, there is no save point.
    std::unique_ptr<om2::SeamContext> om2seam;
    std::unique_ptr<om2::ClonalEngine> om2Clonal;
    om2::ClonalStats om2ClonalStats;
    om2::Ledger om2CloseLedger;
    std::vector<om2::RepeatVariant> om2Variants;
    om2::CloseStats om2CloseStats;
    bool om2Ran() const { return om2seam || om2Clonal || om2ClonalStats.enabled || om2CloseStats.enabled || !om2CloseLedger.j.empty() || !om2Variants.empty(); }
};

}  // namespace ts
