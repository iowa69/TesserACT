// TESSERACT_EVIDENCE (0 = off, default; 1 = act; 2 = log only): the evidence model (evidence.h) as a part of the stage for contig
// ends (end_stage.h). It is asked with the state that the solver for ends was asked with, about the ends that the solver leaves open.
//
// WHAT IT IS ASKED ABOUT   two contig ends behind which the graph has no way on: a hole of the library, a thin place. There the graph
//   cannot answer and the solver's bridge is the only step that could. Where the graph goes on behind an end the place is a fork
//   (a repeat, two strains), and the steps that read the graph keep the question: such a pair of ends is a rival in the model, never
//   a join. This border is the sample's own graph, not a depth.
// WHAT IT SEES   the end texts (the contig's last letters, and behind them the letters of the reads that hang over the end), every
//   overlap of two such texts, every pair with a mate before each of two ends, and the mates that should have crossed and did not.
//   A letter beyond an end counts when the reads make it sure at the price; where an uncertain letter is written small and not as N
//   (TESSERACT_SMALL_LETTERS, the rule of --meta) it counts as soon as it is more likely right than wrong. Reads that contradict
//   each other give N in both cases. A sample without a contig long enough to teach the library (end_state.h: 20,000 letters) is
//   asked with a library learned from its longest contigs.
//   And of every read that lies at one place and hangs over an asked end: the letters it holds on the contig, and whether it is cut
//   inside the contig as well. Such a read comes from a second place that shares only the letters between the cut and the end; from
//   them the model learns how much a molecule proves that reaches so many letters into a contig (evidence.h, STRETCH; log line
//   "[evidence] stretches").
// WHAT IT WRITES   into the answer of the solver, so that the stage carries it like the solver's own statements:
//   a JOIN where the letters between the two ends are known: the texts overlap. Letters on which the two texts differ are N;
//   a LINK where only pairs hold the two ends: they stand in one scaffold with N between, never in one contig.
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "end_state.h"

namespace ts {
namespace evidencestage {

int mode();
double price();                                               // what a wrong join costs, in ends left open (TESSERACT_EVIDENCE_PRICE)

struct Done {
    std::string idle;                    // why nothing was asked
    std::size_t ends = 0, open = 0;      // contig ends; those without a statement of the solver
    std::size_t left = 0;                // ends the caller said not to ask (`leave`)
    std::size_t dead = 0;                // of them: no way on in the graph
    std::size_t shown = 0, beyond = 0;   // open ends that reads hang over, and the letters they show beyond them
    std::size_t reads = 0, links = 0;    // reads within reach of an open end; pairs with a mate before each of two open ends
    std::size_t candidates = 0, pairs = 0;   // geometries; pairs of ends
    std::size_t third = 0, little = 0;   // overlaps whose letters a third end shows as well; whose letters lie over themselves
    std::size_t strange = 0;             // pairs across two ends with a read that is not at home on its contig, letter by letter
    std::size_t copies = 0, misread = 0; // overlaps with differing letters that speak for two copies; for misreadings
    std::size_t sure = 0;                // pairs of ends the model is sure of
    std::size_t fork = 0;                // of them: the graph goes on behind an end, left to the steps that read the graph
    std::size_t taken = 0;               // of them: an end that a surer one has
    std::size_t madeJoins = 0, madeLinks = 0;
    long long lettersShown = -1;         // letters only the `shown` texts hold; -1: the stage read the state's texts
    double seconds = 0;
};

double needs(const endstate::State& s);               // bytes that ask() takes beside the state

// Asks, logs, and with mode 1 puts its joins and links into `answer` in place of the two open ends.
// `leave`, per end: 1 = not asked. For a caller that reads a finished assembly: an end that a later step of the engine opened itself
// (a contig that ran from one place into another, mosaic.h) is a statement of the engine and no thin place. In the engine the stage
// runs before that step and needs none.
// `shown` (may be null): the texts of the same contigs, in the order and with the lengths of s.contigs, in which every letter that one
// molecule shows and none contradicts is a letter whatever its chance (certainty::kForEnds; the state's texts hold N where a letter is
// wrong more often than once in 100, and a thin end is one read deep). The stage takes the texts of its ends and the letters it compares
// reads with from them; places, hits, lengths and the graph stay those of the state. A letter of one read is evidence with its own
// chance: the model pays it with the letter error of the library and with its count of overlaps per length, made on these texts.
// Texts that do not fit the state (their number, a length, or a letter that the state knows otherwise) are not used, and the log says so.
Done ask(const endstate::State& s, endstate::Answer& answer, int mode, const std::vector<char>& leave = {}, int threads = 1,
         const std::vector<std::string>* shown = nullptr);

// The state has no library to ask with: no contig was long enough to teach one (end_state.h takes contigs of 20,000 letters on). A thin
// sample is then made once more with endstate::Learning::shortContigs, which learns from the longest contigs there are.
bool blind(const endstate::State& s);

}  // namespace evidencestage
}  // namespace ts
