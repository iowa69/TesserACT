// TesserACT v1.8, TESSERACT_SPADES_EC_BOUND (review/v18/spades/PORT_SPEC.md 5.9): the
// erroneous-connection bound fitted from a reads-only k-mer histogram, with the guard SPAdes
// does not have.
//
// What SPAdes does (kmer_coverage_model.cpp, read from its log lines: valley, fitted mean,
// "Preliminary threshold", "Threshold adjusted to"): finds the valley of the k-mer histogram,
// fits an error + single-copy mixture, takes as preliminary threshold the first multiplicity
// from the valley at which the error posterior is under 0.05, and clamps it:
//
//     bound = min(valley + floor(mean - valley) / 2, max(valley, preliminary))   if valley < mean
//     bound = valley                                                              otherwise
//
// The six isolate values in spades.log (E. coli library 1) reproduce exactly from (valley, mean,
// preliminary): (7, 138.751, 84) -> 72, (6, 131.447, 88) -> 68, (6, 69.3785, 8) -> 8,
// (8, 54.4751, 11) -> 11, (35, 94.5303, 85) -> 64, (32, 79.4333, 80) -> 55.
//
// The model here is a geometric error component plus a discretised normal single-copy
// component, fitted by EM on the histogram below 1.6 x the coverage peak (copies of a repeat
// sit above that and are not part of the single-copy component). It is not SPAdes' own
// mixture (which also has multi-copy components); the clamp, the valley and the posterior
// rule are theirs.
//
// The guard: SPAdes' own fit returned 8 and 11 at K55 and K77 on E. coli library 1 at a true depth near
// 100 (fitted means 69 and 54). A fit whose mean is outside [kGuardLo, kGuardHi] x the
// reference depth is not used, and the bound falls back to the previous rung's bound/depth
// ratio times this rung's depth (or the 1.7.0 clamp on the first rung). The window is a first
// value, to be calibrated on the validation arms.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace ts {
namespace ecfit {

constexpr double kGuardLo = 0.75;
constexpr double kGuardHi = 1.33;

struct Fit {
    bool ok = false;           // the mixture was fitted and is internally consistent
    size_t valley = 0;
    double mean = 0, sd = 0;
    double errorShare = 0;     // mixture weight of the error component
    size_t preliminary = 0;    // first multiplicity from the valley with error posterior < 0.05
    double bound = 0;          // the clamp of the three numbers above (0 when !ok)
    const char* why = "";      // why it is not ok
};

// First local minimum of the 3-bin smoothed histogram (not the global minimum below the peak).
// 0 when the histogram has none.
size_t valleyOf(const std::vector<uint64_t>& hist);

// The clamp (see above).
double clampBound(size_t valley, double mean, size_t preliminary);

// Fits the mixture. `peak` is the coverage peak the histogram's own reader found (reads only).
Fit fit(const std::vector<uint64_t>& hist, double peak);

// True when fit.mean lies within [kGuardLo, kGuardHi] x reference (reference > 0).
bool plausible(const Fit& f, double reference);

// The bound to use. `reference` is the depth to judge the fit by (the projected peak when
// there is one, else the reads-only peak); `prevRatio` is the previous rung's bound/reference
// (0 = none); `fallback` is the 1.7.0 clamp of this rung. `used` receives one of
// "fit", "previous_ratio", "clamp_1.7".
double chooseBound(const Fit& f, double reference, double prevRatio, double fallback,
                   const char** used);

}  // namespace ecfit
}  // namespace ts
