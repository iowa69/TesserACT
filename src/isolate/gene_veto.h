// A guess that breaks a gene is taken back (TESSERACT_GENE_VETO, on for isolates): the letter becomes N.
//
// Uncertain letters are written small, as the reads show them. Where such a letter makes a stop codon in the middle of a gene, whoever reads the genes
// finds a broken one. It is broken only if the letter is right, and a genome holds a handful of genes that are really broken, while thin places hold many
// misread letters. So the stop is weighed: how sure the reads are of its small letters, times what the genes of this sample say (gene_model.h, by the test
// of gene_witness.h on certain letters). Where the stop is likelier wrong than right, the most doubtful of its letters is N.
//
//   what it may do   take a small letter back. It never names another letter (gene_witness.h does), and never touches a letter in capitals, one of two
//                    real ones, or a length.
//   no limit by hand the odds of the reads come from the judgement of the letters, those of the gene from the sample; how often a gene goes on behind
//                    a stop is learned too. "Likelier wrong than right" is the only border.
//   one N a stop     is asked for the codon, not for the letter: up to three small letters make it, and one of them being wrong is enough.
//   not asked        lost starts and lost stops. The model cannot tell them: a wrong letter that took a stop away was found 3 times, a right one accused 6 times.
//   lengths          an N cannot say that a letter may not be there: a shifted frame is not its business.
//
// Finished runs with small letters, the letters against the finished genome. Three isolates at depth 8, where the rule was made: 53 N, 48 letters were wrong and
// 4 right, 3 of these beside a wrong one in the same codon; genes with a stop inside 65 to 29 of 11,000, exact genes 9,922 before and after. Two others
// at depth 8, looked at once: 7 N, 6 wrong; 5 to 2, exact genes 8,155 before and after.
// What it cannot see: a gene that is really broken, where the stop itself is in small letters. Of 19 real ones 16 would become N if their stop were contested, and 8
// if one read showed it and none spoke against it. In these samples they stand in capitals but for one.
#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "gene_witness.h"

namespace ts {
namespace genes {

struct Doubtful {                                // a small letter of a text, from 0
    size_t text = 0, at = 0;
    std::array<double, 4> chance{{0, 0, 0, 0}};  // of A, C, G, T by the reads
};
struct Broken {
    size_t letter = 0;                           // number of the Doubtful that is to be N
    double stop = 0;                             // odds that the stop codon is wrong, by all its small letters
    double reads = 0, gene = 0;                  // of this letter: the odds for it by the reads, those against it by the gene
};
struct Veto {
    Heard heard;                                 // what the genes were worth
    size_t asked = 0;                            // small letters that lie in a stop codon of any frame
    size_t stops = 0;                            // ... of one that the model sees in the middle of a gene, whatever the odds
    std::vector<Broken> broken;                  // by number of the letter
    double seconds = 0;
};
// texts: as they are to be shown, but in capitals; N where no letter is known. The result does not depend on the number of threads.
Veto veto(const std::vector<std::string>& texts, const std::vector<Doubtful>& small, int threads);

bool vetoes();                                   // TESSERACT_GENE_VETO
// The same for the places of a run: certainty::uncertainLetters() in certainty::shownText() (TESSERACT_SMALL_LETTERS=2), when all letters are final. The letters
// taken back have Site::gene 'n': applyMask() writes N, and a row "breaks_gene" with the letter and both odds. (certainty::leaveOpen() would lose the letter.)
// Not asked: letters that are small only because no read vouches for the end of the contig ("weak_end"). They are known when the contigs are written, and
// of the stops among them in the finished runs 3 were wrong and 19 right.
Veto takeBack(std::vector<certainty::Site>& sites, const std::vector<std::string>& records, int threads);
void log(const Veto& v);

}  // namespace genes
}  // namespace ts
