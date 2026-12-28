// How deep a genome is at the end of a long unitig, from templates counted all along it (used by core_wiring for TESSERACT_LOST_ARMS).
//
// The templates at the end itself are the best witnesses and few; those far out are many, and the genome may be another depth there.
// So the unitig is walked towards its end, look after look, and what was known fades with every letter walked: the variance of a depth
// grows with the way (growth from the origin), and at any letter the depth may be another one altogether (a second piece shared with
// something else). How fast it fades, how often it breaks and how much a single look spreads is learned from the sample's own arms.
#pragma once

#include <cstddef>
#include <vector>

namespace ts {
namespace armdepth {

struct Look { double at = 0, held = 0, unit = 0; };   // place on the unitig, templates seen, templates a genome of depth one would give
struct Along {
    double spread = 0;         // squared relative spread of a single look
    double drift = 0;          // squared relative change of the depth per letter
    double breaks = 0;         // breaks of the depth per letter
    double range = 0;          // natural logarithm of the deepest over the thinnest look
    size_t looks = 0;          // looks that follow another one on the same unitig: what the values were learned from
    double evidence = 0;       // log chance of those looks under the values
};
// Templates and what a genome of depth one would give, each weighed by what it says about the end: held / unit is the depth, held the weight.
struct Depth { double held = 0, unit = 0; };

// The values under which the looks are most probable. Fewer than two looks on every arm: nothing is learned, and nothing is asked.
Along learn(const std::vector<std::vector<Look>>& arms, int threads);
// `looks` in the order in which the unitig is walked; the last one lies at the end that is asked for.
Depth atEnd(const std::vector<Look>& looks, const Along& m, double* evidence = nullptr);
// The two ends of one arm as one witness: no templates twice, and where the ends differ the answer is as wide as they are apart.
Depth either(const Depth& a, const Depth& b);

}  // namespace armdepth
}  // namespace ts
