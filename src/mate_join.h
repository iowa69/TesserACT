// Mates that overlap (TESSERACT_MATE_JOIN): the two reads of a pair whose fragment is shorter than both reads together are one molecule
// read to its full length. This part finds the length of that fragment, by odds. Everything it weighs with is learned from the pairs of
// the sample itself, by expectation and maximisation:
//
//   lengths   how often a fragment has each length; what lies beyond both reads together is one number;
//   letters   how often a letter of each quality is wrong, from the letters that two joined mates show twice;
//   bad       how often a true overlap differs more than the qualities say, by how much it differs;
//   repeats   how often the two mates resemble each other at a length that is not theirs, by how much they differ: two copies of a repeat.
//             It happens beside the true length, whether that can be seen or not, and at any distance from it. So a pair with a clear overlap
//             that fits a second time at another length is what teaches it. From single overlaps it could not be told: where the lengths of a
//             sample spread widely, a repeat at any length and a fragment of any length look the same;
//   periods   how often the end of a read repeats what stands a few letters before it.
//
// For every length: the letters that would stand on each other, weighed against chance with the letters of this pair. The best length is
// taken when all other explanations together (another length, none, a repeat, a period that lets the array go on for another turn) have
// less than one hundredth of its weight: a wrong join is worth a hundred that are missed.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace ts {
namespace matejoin {

constexpr double kWrongCost = 100.0;     // as for every other join of this program

// One pair as it lies on the fragment: `a` the first read, `b` the second one turned. Letters 0..3, -1 unknown; qualities 0..63.
struct Mates { std::vector<int8_t> a, b; std::vector<uint8_t> qa, qb; };

constexpr int kKinds = 5;                 // how much two texts differ beyond the qualities: classes, their weights are learned
extern const double kDiffer[kKinds];

struct Model {
    int top = 0;                          // longest fragment that two reads can show
    std::vector<double> length;           // [1 .. top]
    double beyond = 0.5;                  // share of the longer ones
    double wrong[64];                     // by quality
    std::vector<float> both;              // [64 * 64] ln of the chance that two equal letters of these qualities are right
    std::vector<float> apart;             // [64 * 64 * kKinds] two different letters against chance, a quarter of each letter
    double meanWrong = 0;
    double bad[kKinds];                   // share of the true overlaps in each class, adds up to 1
    double repeats[kKinds];               // pairs that have one in each class, for one length
    double period = 0;                    // ends of reads, for one period
    size_t pairs = 0;                     // it was learned from
    int middle = 0;                       // median of the lengths that can be seen
    bool usable = false;                  // enough overlaps to learn from
    void prepare();                       // `both` and `apart`, after `wrong` has changed
};

struct Join {
    int length = 0;                       // of the fragment; 0 = no overlap is likely at all
    double wrong = 1;                     // probability that this is not its length
    int overlap = 0, differ = 0;          // letters that both show, and those that contradict each other
    bool sure() const { return length > 0 && wrong * (1 + kWrongCost) < 1; }
};

// `get(i, out)` gives pair i of n; called from several threads.
Model learn(size_t n, const std::function<void(size_t, Mates&)>& get, int threads);
Join judge(const Mates& p, const Model& m);

}  // namespace matejoin
}  // namespace ts
