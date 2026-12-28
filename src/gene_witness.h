// Genes as a witness for a letter that the reads leave undecided (TESSERACT_GENE_WITNESS: 0 off, 1 stop codons only, 2 also codon use; 2 with --meta and with
// --uncertain-letters lower: a letter is written there in any case, and the likelier one is wanted. Where uncertain letters are N, nothing changes).
//
// One read says A, another says G, and nothing else covers the place. If one of the two letters would end a gene in its middle, it is almost always the
// misread one: a genome holds a handful of genes that are really broken, and thin places hold hundreds of misread letters. What a gene looks like is
// learned from the contigs of this sample (gene_model.h).
//
//   what it may do   weigh the letters that the reads show against each other. It adds no letter, no length, and is asked only where each of the two
//                    letters rests on one call: of two molecules, or of the two mates of one, which cannot both be right. A letter that the reads agree on, or that two molecules show, is not its business: a gene that is
//                    really broken shows in reads that agree, and there the model would vote for the whole gene nearly every time.
//   how sure         by a test on the sample itself: certain letters of contigs that taught nothing, another letter put beside each, with as much text on
//                    either side as the places asked have. The model's odds are scaled so that they hold there.
//   when silent      when that test shows no gain. Then nobody is asked, and the reason is told.
//   how many kinds   of gene are told apart (organisms): 1, 3, 9, 27, 81, for as long as the test gets better by more than chance.
//
//   codon use        is a weak witness: in thinned isolates it was right at 971 of 1,438 places where the reads were a coin (two of them, seen once: 441 of 675).
//                    Where a close genome of the sample has the other letter it is no help at all (36 right, 39 wrong), and the run cannot see that: at 7 of 334
//                    such places another contig shows one of the letters.
//   for a stop       it never speaks: that a gene should end here is a coin (62 % right where 80 % were stated), that it should not is not.
//
// Measured on 40,000 certain letters each, the odds of the reads played as they are at undecided places; letters changed to the right and to the wrong one
// where a stop codon would end a gene: metagenome of 28 Mb 285 and 7, isolate thinned to 8 reads 212 and 6. What the model adds to the plain length of the
// open frame: 270 and 18 against 228 and 24 in the metagenome (24 kinds; one kind 244 and 32), 228 and 21 against 197 and 25 in the isolate, votes for a stop included.
#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "base_certainty.h"

namespace ts {
namespace genes {

struct Place {
    size_t text = 0, at = 0;                     // a letter of a text, from 0
    std::array<char, 2> letters{{'N', 'N'}};     // the two that the reads show
};
struct Said {
    double odds = 0;                             // ln P(first letter) / P(second letter), by the genes alone; 0 = nothing said
    bool stop = false;                           // the other letter would end a gene in its middle
};
struct Proof {                                   // the test on certain letters
    size_t places = 0, right = 0;                // letters asked for; ... at which the true one was preferred
    double bits = 0;                             // gained per letter (1 = all that a choice between two can give)
    double least = 0;                            // ... at the least, two standard errors below
    double scale = 0;                            // what the model's odds are worth
    bool holds() const { return least > 0 && scale > 0; }
};
struct Heard {
    std::vector<Said> said;                      // by place
    Proof stops, codons;
    size_t letters = 0;                          // that taught
    size_t kinds = 0, recoded = 0;               // of gene; ... that read one of the three stop codons as an amino acid
    std::string silent;                          // why nobody was asked; empty: they were
};

// The result does not depend on the number of threads.
Heard hear(const std::vector<std::string>& texts, const std::vector<Place>& places, bool codonUse, int threads);

int mode();                                      // TESSERACT_GENE_WITNESS
struct Chosen {
    Heard heard;
    size_t stops = 0;                            // places at which one of the two letters would end a gene in its middle
    size_t byStop = 0, byCodon = 0;              // letters that changed
    double seconds = 0;
};
// Asks at the uncertain places of the records where two calls show one letter each, of two molecules or of the mates of one (nowhere else: not where a letter has two molecules, where two letters
// are real, or where the second layer or two close genomes wrote the letter). The odds of the reads and those of the gene together say which letter is the
// likelier one. Where that is another one than by the reads alone, Site::chance and Site::gene say so, and the letter that stands follows
// (certainty::likeliest()): small, as before. Of use only where uncertain letters are written small (certainty::smallLetters() 2).
Chosen choose(std::vector<certainty::Site>& sites, const std::vector<std::string>& records, bool codonUse, int threads);
void log(const Chosen& c, int mode);

}  // namespace genes
}  // namespace ts
