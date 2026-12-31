// TESSERACT_LINK_SHOWN (3 with --meta): a link of the graph that no read shows is held back in the ladder (carry_gate.h says when
// and why). Here: who shows a word, and what the log says of it.
#pragma once

#include <cstdint>
#include <vector>

#include "carry_gate.h"
#include "kmer.h"
#include "mate_words.h"
#include "seqio.h"

namespace ts { namespace links {

int mode();      // 0 off, 1 act, 2 count only, 3 act, and give back what the reads past the shared letters speak for (link_odds.h)
inline bool acts(int mode) { return mode == 1 || mode == 3; }

// Which of `words` (canonical, sorted, each once, `length` letters) stand in one of the texts, as the counter of words reads them.
std::vector<uint8_t> standIn(const SequenceStore& texts, const std::vector<Kmer>& words, int length, int threads);

// The answer that the gate asks for: 1 = a read holds the word, 2 = only the molecule of two mates that overlap, 0 = nothing does.
std::vector<uint8_t> shown(const SequenceStore& reads, const MateWords& mates, const std::vector<Kmer>& words, int length, int threads);

// Which links stand in one of the texts, with a letter on either side of the shared ones.
std::vector<uint8_t> across(const SequenceStore& texts, const std::vector<LinkText>& links, int threads);

// One line for the step from the word length before to k, and one for every number of shared letters that occurs.
void log(const CarryGateStats& s, int k, int first, bool acts);

}}  // namespace ts::links
