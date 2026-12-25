// TC (TESSERACT_TANDEM_COUNT): fragment lengths across tandem loops. The model and what a decision takes from
// it are described at PairSpan in tandem_cert.h; this is the pass over the reads that fills it.
#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <vector>

#include "tandem_cert.h"

namespace ts {
namespace tandem {

constexpr int kSpanSeed = 31;            // a mate is placed by a word of this length that the graph holds once
constexpr int kSpanReach = 1600;         // longest fragment considered; also the flank indexed on either side
constexpr size_t kSpanJoins = 256;       // hidden known joins
constexpr int kMinSpanJoins = 100;       // fewer hidden joins cannot show a tail below kFitP: (1 + 0) / (1 + 99) = kFitP

// What the hidden joins of the library show, shared by all loci.
struct SpanLibrary {
    std::shared_ptr<const std::vector<double>> length;       // f[0..kSpanReach], sums to 1, > 0 everywhere
    std::vector<std::vector<std::array<int, 2>>> joins;      // per window of 2 * kSpanReach bases: distinct (start, end) of its fragments
    std::vector<double> depth;                               // depth of the window's unitig over the single-copy depth
    size_t fragments = 0;                                    // fragments behind f
    double stray = 0;                                        // share of fragments whose mates do not belong together
    double beyond = 0;                                       // share of fragments longer than kSpanReach
    double shift = 0;                                        // localShift() of the hidden joins
    double readLength = 0;
};

// f from observed lengths: smoothed at the width the sample supports, mixed with `stray` of anything.
std::vector<double> lengthDistribution(const std::vector<int>& lengths, double stray);

// How far (bases) the mean fragment length of a stretch of the genome lies from the library's, at the two-sided
// tail alpha: the spread of the window means beyond what their finite counts explain. 0 with fewer than two.
double localShift(const std::vector<std::vector<std::array<int, 2>>>& joins, double alpha);

// Fills in what the library says about one locus: s.ae, repeat, period, maxA, maxE are given; `scale` is the
// locus' depth over the single-copy depth. s.have stays false, and the lengths then have no say, with fewer than
// minJoins hidden joins, where no core(1) lies within reach, or in a library with more than alpha / 2 of its
// fragments beyond the reach: what is not modelled has to stay rarer than the errors a decision allows.
void calibrateSpan(const SpanLibrary& lib, double scale, double alpha, int minJoins, PairSpan& s);

// One pass over the reads: the library's hidden joins, and one PairSpan per locus.
SpanLibrary collectSpans(const UnitigGraph& graph, const SequenceStore& reads, const std::vector<Locus>& loci,
                         const std::vector<uint8_t>& singleCopy, double theta, int threads, std::vector<PairSpan>& spans);

}  // namespace tandem
}  // namespace ts
