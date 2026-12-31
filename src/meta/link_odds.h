// TESSERACT_LINK_SHOWN=3: which of the links that nobody shows are given back (carry_gate.h holds them back, link_shown.h asks who shows them).
//
// A link that no read shows has few reads that say anything about it. Some do: those that hold a whole word of one side, the shared letters
// at its end, and go on past them. At a right link such a read has a wrong letter there, or it would show the link: behind that letter it
// goes on like the joined text, and its quality says how likely the letter is wrong. At a wrong link it goes on as another text does, that of
// a relative or an unrelated one: with another letter first, or the two would share more, and then as like or unlike as the two are. For the
// molecules of a link together:
//
//   S = ln P(letters past the shared ones | the joined text, errors as the qualities say) - ln P(the same letters | another text)
//
// and S = 0 where no read goes past. S only puts the links in an order; what it is worth is learned from the sample:
//
//   another text   differs in 3/4 of its letters, or 3/8, 3/16, ... : the share of each kind is learned from the false examples
//   right links    stretches of the same step that were read as little, but whose flanks share more letters than the first word length, and
//                  whose link a read or a molecule of two mates shows
//   false links    two ends of contigs that share the letters of a fork of the first graph, where the reads lead at least one of them
//                  into another contig. Both ends obey the rule of the links that are asked: no way out is shown twice.
//                  Forks where no read goes on from either end cannot be told from right links. How many there are follows from those with
//                  one such end and those with none, as the two ends know nothing of each other
//   how many of those that are asked are false: what makes the mixture of both kinds fit their S best
//
// A right link in this order never becomes less likely as S grows, and that is all that is assumed of the two distributions. The bar goes down
// from the highest S as long as the next stretch of links, taken alone, has odds of at least the price of a wrong join
// (TESSERACT_EVIDENCE_PRICE). Every count of false examples has one added that was not seen: with few examples nothing reaches the price, and
// all links stay held back.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "carry_gate.h"
#include "ladder_learn.h"
#include "mate_words.h"
#include "seqio.h"

namespace ts { namespace linkodds {

constexpr size_t kKinds = 8;                     // other texts: they differ in 3/4 of the letters, and half as many each time

// What one molecule shows past the shared letters of a link.
struct Past {
    uint32_t text = 0;
    uint8_t side = 0;                            // 0: it comes from the left
    uint16_t same = 0, other = 0;                // letters behind the first one, like the joined text and not
    double joined = 0;                           // ln P(all these letters | the joined text)
    double first = 0;                            // ln P(the first letter | another text): there it is one of the three others, or the link would share more
};
// `word`: letters of the word that ties a read to its side; so many letters past the shared ones are looked at. In the order of the texts.
std::vector<Past> past(const SequenceStore& reads, const MateWords& mates, const std::vector<LinkText>& texts, int word, const ladder::ErrorModel& err, int threads);

struct Likeness {
    std::array<double, kKinds> share;            // of the other texts, by kind
    Likeness() { share.fill(1.0 / kKinds); }
    static double differs(size_t kind);
    double unrelated() const { return share[0]; }
    double ofRelatives() const;                  // how many of their letters are alike, on average
    double lnOther(const Past* from, const Past* to) const;   // ln P(what the molecules of one link show | another text): two texts meet there, and are alike in one way
};
Likeness likeness(const std::vector<Past>& atFalseLinks);     // in the order of the texts, as past() gives them

// S of every text.
std::vector<double> weigh(size_t texts, const std::vector<Past>& all, const Likeness& like);

// The links from one value of S on, up to the next step.
struct Step { double from = 0, right = 0, wrong = 0, odds = 0; };
struct Model {
    bool learned = false;                        // there were examples; whether they are enough, `bar` says
    int word = 0;
    ladder::ErrorModel err;
    Likeness like;
    size_t right = 0, wrong = 0, asked = 0;      // examples, and the links whose S told how many are false
    double unseen = 0;                           // false examples that no read tells from right ones
    double falseShare = 0.5;                     // of those that are asked
    double price = 0;
    std::vector<Step> steps;                     // from low to high S
    double bar = 0;                              // given back from here on; infinite: none
    bool gives(double s) const { return learned && s >= bar; }
};
// Fills everything behind `like` from the S of the examples and of the links that are asked.
void setBar(Model& m, const std::vector<double>& right, const std::vector<double>& wrong, double unseen, const std::vector<double>& asked, double price);

// The answer to the gate (LinkQuestion::weigh) at the step to words of k letters. The model is learned by the first call that brings examples
// and holds for all steps. `price`: TESSERACT_EVIDENCE_PRICE as set for the run.
std::vector<uint8_t> giveBack(const SequenceStore& reads, const MateWords& mates, const LinkExamples& e, int k, double price, Model& m, int threads, bool verbose);

}}  // namespace ts::linkodds
