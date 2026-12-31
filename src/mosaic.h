// Two texts meet inside a contig (TESSERACT_MOSAIC, default 0; 1 = act, 2 = log only, 3 = act, and open guesses too).
//
// Two places of the genome share a stretch W: A W X and Y W R. When the reads are thin the graph loses single arms. If it
// loses X and Y, one way through W is left, the graph has no branch there any more, and every later step sees one clean
// contig A W R that exists nowhere. No depth and no graph rule can tell; the molecules can. Those from the two places are
// still there: some hold the contig's letters up to W and other ones behind it, some hold other letters before W and the
// contig's behind it, and none holds the contig's on both sides.
//
// This is asked at every place of every finished contig. The reads are laid on the contigs once more, with their qualities.
// A site is a letter that molecules show in place of the contig's, or the point where the rest of a read no longer fits. At
// a cut between two sites count the molecules that LEAVE (contig before, other text behind), that COME (other text before,
// contig behind) and that TIE (contig on both sides). Only sites that tell these two texts apart are used. A place is a
// mosaic when each of the first two cannot be strangers, 100 to 1, and all together speak 100 to 1 against the contig:
//   * how often a pair ties what does not belong together is counted inside the long contigs of this sample;
//   * so is how often a right place has no molecule across a width like this one;
//   * so is how thin the sample gets: an arm of depth 1 is no copy of the genome when the thinnest places have 20;
//   * molecules that tie the sides although leaving and coming ones are real too (three copies) keep the contig, unless
//     they are as few as strangers would be.
// A thin place without another text is no mosaic and stays.
//
// What is done. Two such places that follow each other, with only single letters between them: the contig has the letters of
// the other copy there, and gets those of its own molecules. Everywhere else the contig is opened; W stays with one side and
// no letter is lost. It stands behind the last joining steps of the assembly, whose joins are asked like every other letter, and before
// the second layer, which may use the ends; a join of the second layer that makes a mosaic is refused (mosaic_open.h, late_steps.h).
//
// Guesses (3). W may be wider than the molecules: none of them ties the sides, either way. When the other text is seen at both ends of
// W, by as many molecules as a copy of the genome has, and W is as deep as two copies, nothing shows that the contig's way through W is
// the right one, and nothing shows that it is wrong.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "base_certainty.h"
#include "one_place.h"

namespace ts {
namespace mosaic {

constexpr double kSure = 6.6438561897747;                  // bits: 100 to 1, what a wrong join costs against an open end

int mode();                                                // 0 = off, 1 = act, 2 = log only, 3 = act, guesses too

struct Library {                                           // learned from the sample
    std::vector<double> wrong;                             // P(wrong letter | quality)
    std::vector<double> insert;                            // pairs of each length
    std::vector<double> thin;                              // share of the places in contigs that no more than n mates cover
    std::vector<double> bare;                              // by width / 16: share of the places whose two sides, that far apart, no molecule ties
    std::vector<std::pair<double, double>> stray;          // stretches of 128, 256, ... bases: depth in units of the contig's that one in a hundred stays under, and is over
    double slip = 0;                                       // how often a letter of good quality is one certain wrong one
    double usual = 1;                                      // mates on a base; half of the bases lie in contigs of this depth or less
    double strange = 0;                                    // share of pairs inside long contigs that tie what does not belong together
    int reach = 0, median = 0;
    size_t pairs = 0;
};

struct Letter { int pos; char letter; bool wall; };        // what molecules show in place of the contig's; wall: from here on nothing fits

struct Place {                                             // between the letters q and p of a contig
    int contig = 0, q = 0, p = 0;
    int tie = 0, leave = 0, come = 0, other = 0;           // molecules
    double tieBits = 0, leaveBits = 0, comeBits = 0;       // against each being strangers or false letters
    int seenBefore = 0, seenBehind = 0;                    // the most molecules that show one letter of the other text
    double odds = 0;                                       // bits
    double depth = 0;                                      // > 0: a guess; depth of the stretch, in units of its contig's
    std::vector<Letter> before, behind;                    // the other text on both sides
};

struct Bond { int contig; int pos[2]; char letter[2]; };   // two neighbouring letters of another text, on the same molecules

struct Answer { Library lib; std::vector<Place> places; std::vector<Bond> bonds; std::string idle; };   // bonds: of contigs with two places or more

// Every place with molecules that leave and others that come, whatever the odds. `open` starts the pairs from the beginning.
Answer ask(const std::vector<std::string>& contigs, const std::function<oneplace::PairSource()>& open, int threads, bool guesses = false);

// The places that are mosaics; of those that overlap the narrowest.
std::vector<Place> shown(const std::vector<Place>& all);

// Rewrites the contig between two places that follow each other, where the other text is one and the same (bonds lead from the first
// to the second) and differs in single letters only. Returns the number of letters changed; 0: not such a pair.
int rewrite(std::string& contig, const Place& a, const Place& b, const std::vector<Bond>& bonds);

// Where a contig is opened: the first letter of the right part. -1: a part would be shorter than `least`.
int cutAt(const Place& m, int length, int least);

struct Cut { size_t contig, at; Place place; };            // at: the first letter of the right part, as the contig was before
struct Rewrite { size_t contig, from, to, letters; };      // letters of [from, to] changed

struct Done {
    size_t places = 0, opened = 0, rewritten = 0, letters = 0, left = 0;
    std::vector<size_t> origin;
    std::vector<Cut> cuts;
    std::vector<Rewrite> rewrites;
    std::vector<Place> untied;                             // not opened: no molecule ties the two sides, others leave and come, and the odds are for two texts, but not 100 to 1
    int reach = 0;                                         // length of a molecule
    std::string idle;                                      // why nothing was asked
};

// Letters [from, to) of a contig that another step has proven to be one molecule, and how sure it is (depth_floor.h). A place inside is a mosaic only
// when the molecules say so against that, too: its odds have to be higher by so many bits.
struct Held { int contig = 0, from = 0, to = 0; double bits = 0; };

// The whole step on contigs. In modes 1 and 3 new contigs are added behind the old ones; origin: for every contig, the one it was part of.
Done run(std::vector<std::string>& contigs, size_t least, const std::vector<certainty::Library>& libraries, int threads, int mode, const std::vector<Held>& held = {});

}  // namespace mosaic
}  // namespace ts
