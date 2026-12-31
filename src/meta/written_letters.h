// The letters that writeBetter() has written (TESSERACT_BEST_LETTER, --meta): a row in base_certainty.tsv for each of them.
//
// Where the text had one letter and the reads show another, writeBetter() writes that one. Most of these letters are as sure as all others afterwards, and the judge
// has no row for them. But the graph still holds the old letter, so the contig differs from its path at a place of which the table says nothing.
// Between the first of these letters and the table the contigs are cut, joined and turned. So each letter is kept with the text beside it and found again by that.
// The table alone hears of it: no letter of any contig changes for what is done here.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "base_certainty.h"

namespace ts {
namespace certainty {

struct Rewritten {
    std::string left, right;                   // the text beside it, 48 letters at most
    char letter = 'N';
    uint32_t fragments = 0, calls = 0;         // when it was written: the molecules over it, the calls for it
    double wrong = 1;                          // ... and the chance that it is wrong
};
Rewritten rewritten(const std::string& text, size_t position, uint32_t fragments, uint32_t calls, double wrong);
// Where they stand in `records`, on either strand, in the order of the records: Site::rewritten, with the numbers of Rewritten. A letter is told by 31 letters: those on both
// sides, or, where the text was cut or changed on one side, those on the other. Of several such places the ones with most of the text beside it; if it is the same, all.
std::vector<Site> findRewritten(const std::vector<Rewritten>& letters, const std::vector<std::string>& records, int threads);
// Sites for those of the letters that have none in `sites`, for applyMask(). It only names them ("corrected") where two molecules or more lie there and the reads alone, without
// the letter in the text as evidence for itself, are as sure of it as of any other; the others are in doubt like all such letters, and small. On the 1 GB sample 188 of 1,480 were not
// that sure. The chance in the table holds: of the 1,292 others 1,208 can be compared with the truth and 6 are wrong (5.4 by their chances); those that one
// call shows are no worse (2 of 244). And in `sites` the rows of two genomes for which the wiring heard no
// read in the graph get what the judge hears there (addGenomeLetters()). Both are asked of the reads on `records` as they are, once. If that cannot be done, a letter has the
// numbers with which it was written, and the other rows stay without reads.
// A written letter that is in `sites` because no read lies there any more is small, with the same numbers. That of the graph is not put back, though most reads may show it: in a mixture
// they may be those of another strain. Where the truth is known (four phages) this happened twice, and each of the two letters was right once.
std::vector<Site> nameRewritten(const std::vector<Rewritten>& letters, std::vector<Site>& sites, const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads);

}  // namespace certainty
}  // namespace ts
