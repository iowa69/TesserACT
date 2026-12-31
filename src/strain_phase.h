// TESSERACT_STRAIN_PHASE: two genomes that share most of their sequence, followed through the shared pieces.
//
// In the graph of a mixture two close relatives are a chain: a piece both hold, two arms where they
// differ, the next piece both hold, and so on. Read pairs tie the arms on either side of a piece only while
// the piece is shorter than a fragment. The depth says the rest: the deeper genome is the deeper arm at every place.
// One arm of some hundred letters is a poor witness, so the whole chain is asked together: which arm belongs to which
// genome, at every place, with the pairs and the depths as evidence (a hidden Markov model, solved exactly).
//
// A piece may hold more than two paths, copies of a repeat or a third genome; then nothing is said. How often that is so is learned from the
// pieces short enough for templates, and with it how much more often where one arm is much deeper than the other: one copy here and many there.
//
// Nothing is fixed for the sample. The two depths of a chain are unknowns that are summed over, and they may drift along
// the chain; how far two depths of one genome spread, and how often a shared piece holds something other than two
// genomes, is learned from the chains themselves.
#pragma once

#include <cstddef>
#include <vector>

namespace ts {
namespace strainphase {

// The two arms between two shared pieces (or before the first, after the last). The order of the arms is the caller's.
struct Side {
    double depth[2] = {0, 0};     // depth of the genome on it: word depth, or by templates (core_wiring.h, `lostArms`)
    double reads[2] = {0, 0};     // independent reads behind one unit of depth: readsBehind(), or the templates a genome of depth one
                                  // would give; 0: the arm has no word of its own and says nothing
};
// A shared piece between two sides: templates that tie arm 0 to arm 0 and 1 to 1, and those that tie 0 to 1 and 1 to 0.
// `forked`: how many of the four arms fork again at their far end (0, 1, 2 for two or more). Such an arm may itself be shared, and
// then more than two paths run through the piece although the depths add up. How often is learned for each kind.
// `unseen`: the chance that a third path would have left no template although it is there, if the pieces go on straight [0] or
// crossed [1]: an arm without a word of its own shows nothing, and the pair seen beside it proves nothing about it. 0 = it would show.
// `expected`: templates the two genomes should have left if they go straight [0] or crossed [1]; where none are seen although many should
// be, no genome goes through as the depths suggest. 0 = not known, which says nothing.
// `against`: how much likelier, as a logarithm, the templates between the arms and the inside of the piece are if one of the arms does not go in
// (notInside). 0: they all go in, or nobody knows.
struct Site { double same = 0, swapped = 0; int forked = 0; double unseen[2] = {0, 0}; double expected[2] = {0, 0}; double against = 0; };
struct Chain {
    std::vector<Side> sides;      // one more than the sites
    std::vector<Site> sites;
};
constexpr int kKinds = 3;
// Everything here is learned from the sample's own chains by learn(); the values below only start the search.
struct Model {
    double spread = 0.05;                     // squared relative spread of the depth of one genome between two places
    double drift = 0.02;                      // chance per place that a depth moves by one step of the grid
    double odd = 0.02;                        // arms whose depth has nothing to do with the two genomes
    double noise = 0.02;                      // templates that tie the wrong arms
    double mixed[kKinds] = {0.5, 0.5, 0.5};   // how often a piece is not simply two genomes passing through, by kind of place, where its arms are equally deep
    double uneven = 0;                        // and how much more often the more unequal they are: log odds per natural logarithm of deeper over thinner
    bool unequal = true;                      // TESSERACT_STRAIN_UNEQUAL: whether unequal arms are asked at all; false: one share for all pieces of a kind
    double even = 0;                          // how evenly templates fall over the places (shape of a gamma-Poisson count); 0: not known
    size_t sites = 0;
    double evidence = 0;                      // log chance of the data under these values
};
struct Verdict { double same = 0, swapped = 0, mixed = 1; };   // sums to one

// One arm of a piece: `seen` templates hold it and the inside of the piece, `due` would if its genome went on in there, `noise` of them if it does
// not. How much likelier they are if it does not, as a logarithm; never below 0: that one arm goes in is no proof that two genomes pass.
double notInside(double seen, double due, double noise, double even);

// Independent reads per unit of mean depth over n words, when a read holds r words in a row.
double readsBehind(double n, double r);

// The values under which the sample's own chains are most probable. The share of mixed pieces is learned from the
// templates alone: depths that add up are no proof against a third path.
// Site::against is not learned from: it speaks for its own place and says nothing about how often a third path passes the others.
// `even`: known from places where one genome alone passes (the wiring step's own windows); with 0 the number of templates is not judged.
Model learn(const std::vector<Chain>& chains, int threads, double even = 0, bool unequal = true);
std::vector<std::vector<Verdict>> solve(const std::vector<Chain>& chains, const Model& m, int threads);

// Two places of a chain whose pairing is sure although what lies between them is not: the order of the pieces is
// known there, only some letters are not. Both genomes go on from side `from` to side `to`; the arms of the sides in
// between are taken as they most likely are, and the letters in which they differ must be left open (N).
struct Bridge {
    size_t from = 0, to = 0;
    std::vector<char> swapped;    // for each site from .. to - 1: arm 0 goes on in arm 1
    std::vector<double> wrong;    // for each side between: how likely its two arms do not belong as they are taken
    double sure = 0;
};
// `open[j]`: letters left open when side j lies inside a bridge, negative when it must not. The chosen bridges leave the
// fewest ends, and among those the fewest open letters.
std::vector<std::vector<Bridge>> bridges(const std::vector<Chain>& chains, const Model& m, const std::vector<std::vector<double>>& open,
                                         double bar, int threads);

}  // namespace strainphase
}  // namespace ts
