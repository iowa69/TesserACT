// May a stretch of sequence be several copies collapsed into one? Shared by the joins of dead ends
// (gap_posterior.cpp) and of chain ends (resolve_odds.cpp).
//
// A repeat whose copies are collapsed can be entered from one copy and left into the other: every single
// join is true and the chain is false. So a stretch is passed through only when its depth against its
// neighbour excludes a second copy. The boundary between one and two copies is their middle on the ratio scale,
// sqrt(2). Two things blur the ratio: counting noise, and the real variation of depth along a molecule (GC,
// replication, library). The second is measured on the library's own long sequences, at the lengths of the
// two stretches. Without that measurement nothing is excluded.
#pragma once

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace ts {
namespace copytest {

constexpr int kTile = 250;        // bases of the smallest block

// Variance of the log depth ratio of two adjacent blocks of kTile * 2^i bases, beyond counting noise.
// Upper 95 % limits.
struct Spread {
    std::vector<double> variance;
    bool usable() const { return !variance.empty(); }
    // For two stretches of these lengths: the largest value from the shorter length to the longer one, since
    // neighbouring short blocks can agree where the depth drifts over a longer way.
    double at(double bases, double neighbourBases) const;
};

// tracks[i] = fragments that start on each successive tile of one long sequence. A fragment is counted once.
Spread measure(const std::vector<std::vector<std::uint32_t>>& tracks);

// True unless the counts exclude it at the price of a wrong join (100 : 1). `fragments` start on `bases`.
bool mayBeSeveralCopies(double fragments, double bases, double neighbourFragments, double neighbourBases, const Spread& s);

// mayBeSeveralCopies() for a search that asks it of many thousand stretches. The counting limit is a bisection over a beta
// function and depends on the two counts alone: it is worked out once for every two counts that come up. For one thread at a time.
class CopyLimits {
public:
    explicit CopyLimits(const Spread& s) : spread_(s) {}
    bool mayBeSeveralCopies(double fragments, double bases, double neighbourFragments, double neighbourBases);
private:
    const Spread& spread_;
    std::unordered_map<std::uint64_t, double> known_;
};

// True when the counts show it: deeper than the neighbour beyond doubt (100 : 1; a sequence
// is compared at several lengths, so a weaker limit would raise many false alarms), and nearer to two copies than to one.
bool looksLikeSeveralCopies(double fragments, double bases, double neighbourFragments, double neighbourBases, const Spread& s);

// Does a sequence begin with a collapsed repeat? tiles = fragments starting on each tile, from the end in
// question inwards. Every leading stretch of 2^i tiles is compared with the four times longer one behind it. The first
// and the last `skip` tiles are left out: next to a dead end fragments that would leave the sequence are missing.
bool beginsWithRepeat(const std::vector<std::uint32_t>& tiles, size_t skip, const Spread& s);

// Bases on which a whole fragment can start in a stretch of `length` that none crosses: E[max(0, length - f)]. A short
// stretch between two dropouts holds fewer fragments than its depth says; counted over all its bases,
// two copies would look like one.
double roomForFragments(double length, const std::vector<double>& fragmentPdf);

}  // namespace copytest
}  // namespace ts
