#pragma once
// The rules this version applies without being asked ("one button").
//
// Every rule sits behind a TESSERACT_* flag whose built-in default is off, so that each can be tested
// alone. A release has to act on its own: apply() sets the flags of the chosen set, before anything
// reads them, for every flag the user has not set. TESSERACT_RULES selects the set:
//   alpha    (default) the rules of the table of this kind of sample
//   thin     those of alpha and the table of rules for thin places (thinTable): on trial for isolates, part of the table for metagenomes
//   release  none of them: the behaviour of the last release
// Two things that must not be mixed up:
//   thin places   are found in every genome; the rules for them judge place by place, in any sample
//   metagenomes   are another purpose with a program of its own, metatesseract, and a whole table of its own (metaTable). tesseract does not
//                 contain it: no measurement and no variable may turn an isolate into a metagenome.
// An explicit TESSERACT_X=... of the user always wins, also =0.
//   --mode        how far a contig may go (modeTable): conservative cuts where there is a doubt, bold goes on where the evidence is thin, for longer
//                 contigs with more errors in them. The table of the mode wins over the tables above. normal has none, and is what a run without --mode does.
#include <cstddef>

namespace ts { namespace rules {

struct Rule { const char* flag; const char* value; };

const Rule* table(std::size_t& count);              // one genome: src/isolate/isolate_rules.cpp, not in metatesseract
const Rule* thinTable(std::size_t& count);
const Rule* isolateMode(const char* mode);
const Rule* metaTable(std::size_t& count);          // a metagenome: src/meta/meta_rules.cpp, not in tesseract
const Rule* metaMode(const char* mode);
// Of "conservative" and "bold", for this kind of sample; no rule, and maybe no table, for every other word.
const Rule* modeTable(const char* mode, std::size_t& count, bool metagenome = false);
// How many rules of the table of a mode have the value of the table now: the others were set by hand.
std::size_t modeInForce(const char* mode, bool metagenome);
// Returns how many flags were set. Call once at the start of main(), before any thread exists.
std::size_t apply(bool metagenome = false, const char* mode = "normal");

}}  // namespace ts::rules
