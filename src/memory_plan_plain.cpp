// The forecast for one genome (TESSERACT_LEAN = 0), as it was in commit 1b3b65a: what is warned of and refused there, and which room the reads get, stays as it was.
#include "memory_plan.h"

#include <algorithm>
#include <cstdio>

namespace ts {
namespace memplan {
namespace plain {

namespace {

constexpr double kGB = 1073741824.0;
constexpr double kOff = 1.25;            // a forecast may be too high by this much
constexpr double kSite = 128;            // bytes of a certainty::Site then; 72 today, and the figure stays, so that nothing is refused or warned of otherwise

}  // namespace

double lastSteps(double letters, double reads, double bases, double single) {
    const double index = 11 * letters;                                                 // WordPlaces
    const double calls = std::min(0.7 * kGB, 4 * bases);                               // of the letters that are judged; more only below the peak of the steps before (callRoom)
    const double judging = index + 21 * letters + 28 * reads + calls;                  // base_certainty.cpp with thin_places.cpp: 9 bytes of counts, 4 of doubt, 24 for a judged letter
    const double ends = 14 * letters + bases / 2 + 40 * reads;                         // end_state.cpp: contigs and segments, the molecules near an end
    const double lists = 2.1 * kSite * single;                       // held twice while they are judged again
    return 1e8 + std::max(judging, ends) + lists;                                      // one_place.cpp and copy_bases.cpp stay below these
}

std::vector<Step> forecast(const Sample& s) {
    const double program = 4e7 + 5e6 * s.threads;
    const double ladder = program + s.store + s.early;
    const double after = program + s.store - s.bases / 8;                              // the marks of the letters that the graph confirms are gone
    const double counting = std::min(1.2 * kGB, 1.8 * s.bases) + 8 * s.counted + 4 * s.twice;      // counter.cpp: runs that are being sorted, sealed shards
    const double correcting = 11.4 * s.counted + 21 * s.twice;                         // the table of all words, and those trusted with their neighbours
    return {{"correction", ladder + std::max(counting, correcting)},
            {"ladder", ladder + 42 * s.words},
            {"repeats", after + 1e8 + 24 * s.words + 160 * s.reads},
            {"last steps", after + 18 * s.letters + lastSteps(s.letters, s.reads, s.bases, s.thrice)}};      // without the reads as text: they are kept only where there is room
}

size_t roomForReads(double letters, double reads, double bases, long long now, long long peak, long long total, long long free, double single) {
    const double top = std::max(static_cast<double>(peak), static_cast<double>(total) / 2), steps = lastSteps(letters, reads, bases, single);
    double left = top - static_cast<double>(now) - steps;
    if (free > 0) left = std::min(left, 0.9 * static_cast<double>(free) - kAbove * steps);
    return left > 0 ? static_cast<size_t>(left) : 0;
}

Verdict judge(const std::vector<Step>& steps, long long limit, bool asked, long long available) {
    const Step most = largest(steps);
    Verdict v;
    v.tooMuch = (limit > 0 && most.bytes > static_cast<double>(limit)) || (available > 0 && most.bytes > static_cast<double>(available));
    v.stop = asked && limit > 0 && most.bytes > kOff * static_cast<double>(limit);
    char text[512];
    std::string each;
    for (const Step& s : steps) {
        std::snprintf(text, sizeof(text), "%s%s %.1f GB", each.empty() ? "" : ", ", s.name, s.bytes / kGB);
        each += text;
    }
    std::snprintf(text, sizeof(text), "[memory] %s: this run will need about %.1f GB at its largest (%s); allowed %.1f GB, free for it %.1f GB", v.tooMuch ? "WARNING" : "forecast",
                  most.bytes / kGB, each.c_str(), static_cast<double>(limit) / kGB, static_cast<double>(available) / kGB);
    v.line = text;
    if (v.tooMuch) v.line += ". It may be stopped or become very slow: close other programs, take a computer with more memory, or give fewer reads";
    return v;
}

}  // namespace plain
}  // namespace memplan
}  // namespace ts
