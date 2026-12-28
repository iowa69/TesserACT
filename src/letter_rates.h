// How often a letter of this library is wrong where the word before it is trusted, by its own quality class (Q30 or better, or
// not) and by the number of doubtful letters among those beside it: where a read turns to noise, one letter in five is wrong;
// in a clean stretch, one in 10,000. Learned from the reads and the table of trusted words; the width of "beside" too.
#pragma once

#include <cstdint>
#include <vector>

#include "counter.h"
#include "seqio.h"

namespace ts {

struct LetterRates {
    int width = 0;               // letters on either side that tell; 0 = the reads carry no qualities
    std::vector<double> rate;    // [doubtful itself][doubtful beside it]
    std::vector<double> doubtful[2];   // [right or wrong letter][doubtful beside it]: chance that the letter itself is doubtful
    double flat = 0;             // the rate where there are no qualities
    double mean = 0;             // over all letters

    void of(const SequenceStore& reads, size_t read, std::vector<double>& out) const;   // the rate of every letter of a read
    void own(const SequenceStore& reads, size_t read, std::vector<double>& ifRight, std::vector<double>& ifWrong) const;   // `doubtful`, for every letter
    double least() const;
    double most() const;
};

LetterRates learnLetters(const SequenceStore& reads, const KmerTable& solid, int k, int threads, double flat);

// TESSERACT_SHARED_ERRORS: some motifs make many reads err in the same way, and words that two or three reads share pass for
// true. Three things tell them from a second version of the place (a copy of a repeat, a strain), and how much each of them says
// is learned from the sample:
//  - the letters: a wrong one is doubtful more often than a right one in the same surroundings. The surroundings themselves do
//    not count: the reads of one version may be poorer than those of the other for reasons of their own;
//  - the directions: motifs mislead the reads of one direction, a version is read in both;
//  - the numbers: those of reads that err alike fall off steeply at any depth, second versions stand where they stand, a strain
//    at its own share of the depth. Where they stand is learned for every class of depth.
// A letter found wrong is written over by the one that more reads show. `lossRatio`: one true letter lost weighs as much as so
// many errors kept.
struct SharedErrors {
    size_t places = 0, wrong = 0, letters = 0;
    double chance = 0, hot = 0;  // how steeply the numbers of reads fall off: two that err alike by accident, and hot spots
    double oneWay = 0, joins = 0; // share of the hot spots that mislead one direction only, and of the reads of the other that join in
    double versions = 0;         // share of the places that are second versions
    double seconds = 0;
};
SharedErrors rewriteSharedErrors(SequenceStore& reads, const KmerTable& solid, int k, int threads, const LetterRates& letters, uint32_t floor = 2, double lossRatio = 100);

}  // namespace ts
