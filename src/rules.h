#pragma once
// The rules this version applies without being asked ("one button").
//
// Every rule sits behind a TESSERACT_* flag whose built-in default is off, so that each can be tested
// alone. A release has to act on its own: apply() sets the flags of the chosen set, before anything
// reads them, for every flag the user has not set. TESSERACT_RULES selects the set:
//   alpha    (default) the rules of the table in rules.cpp
//   release  none of them: the behaviour of the last release
// An explicit TESSERACT_X=... of the user always wins, also =0.
#include <cstddef>

namespace ts { namespace rules {

struct Rule { const char* flag; const char* value; };

const Rule* table(std::size_t& count);
// Returns how many flags were set. Call once at the start of main(), before any thread exists.
std::size_t apply();

}}  // namespace ts::rules
