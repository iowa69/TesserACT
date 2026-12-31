// The second layer, solver "local": what the finished contigs leave open is looked at once more, place by place.
//
// The first steps of the assembler decide with rules for a whole genome. A place where few reads stand fails them all, although the
// question there is much smaller: of all molecules only some twenty belong to the two ends, and each of them can lie only where the
// length of a molecule allows. So every open place is a small problem of its own:
//
//   molecules   All places of both mates are weighed by their letters and qualities; a molecule that is explained inside one contig, or
//               better somewhere else, says nothing here.
//   tips        Every contig end is drawn out by its own reads: those that hang over it, and mates that lie nowhere else, laid where
//               their letters AND the length of their molecule agree. Each column keeps the odds of its four letters.
//   distance    For two ends every distance is a hypothesis: the lengths of the molecules that tie them, the letters where the two drawn
//               out tips would lie on each other, and the molecules that should cross and do not. Letters of a stretch that repeats itself
//               fit at several distances and choose none of them.
//   strays      Against a claim stand molecules made of two pieces, at the rate this library shows, and every end the claim could name.
//   copies      The molecules can come from another place that looks like one of the two ends. Then their letters differ here and there
//               from those of the contig, more than reads do. How often that happens is learned from all claims of the sample.
//   repeats     A contig that the graph leaves at both ends and that has the depth of two can stand for several places. What is joined
//               through it needs molecules that reach over it. Ends with several claims: only molecules that reach beyond everything the
//               other claims can explain as copies decide.
//   rounds      Sure joins are made first; what they join is asked again as one piece, until nothing is added.
//   letters     The distance is written with its letters when one distance outweighs all others together 100 : 1, and a letter when it
//               is as sure as that; everything else is N. A run of N whose length is only estimated has ten or more.
//
// Agreed: a wrong join costs a hundred open places (certainty::kWrongCost). Learned from the sample: lengths of the molecules, errors by
// quality, stray molecules, how letters follow each other, how depth scatters, how often contigs stand for several places, how often
// molecules come from copies. Nothing depends on the number of threads.
#pragma once

#include "end_state.h"
#include "second_layer_join.h"

namespace ts {
namespace secondlayer {
namespace local {

Decided solve(const endstate::State& s, int threads);

}  // namespace local
}  // namespace secondlayer
}  // namespace ts
