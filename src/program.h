// Which of the two programs this code is compiled for: tesseract (one isolate) or metatesseract (a metagenome).
//
// Most files know nothing of it and are compiled once. The few that hold a branch for one of the two are compiled for each program (BRANCHED in
// the Makefile), and a branch stands behind `if constexpr (kMeta)`: the other program does not contain it, and stays the same file when
// something is changed in it. tests/check_programs.py looks for what was forgotten.
//   isolate  kIsolate          tesseract-asm
//   meta     kMeta             metatesseract-asm
//   trial    both of them      tesseract-trial and the component tests: every rule can be tried on every sample, --meta asks for a metagenome
// The Makefile gives the constants to those files alone. Seen by one that is compiled once they would mean two things in one program.
#pragma once

#if !defined(TS_FOR_ISOLATES) || !defined(TS_FOR_METAGENOMES)
#error "program.h is for the files that are compiled for each program: add this one to BRANCHED in the Makefile"
#endif

namespace ts {
constexpr bool kIsolate = TS_FOR_ISOLATES != 0;
constexpr bool kMeta = TS_FOR_METAGENOMES != 0;
}  // namespace ts
