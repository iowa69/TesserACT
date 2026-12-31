// How often each repair behind a switch changed something in this run: every one of them says so in the log, so that a run with several of them
// on tells which did what. Counting changes nothing in the assembly. Some can only say how often a question was put otherwise; whether the answer
// is another one takes a second run. Of those a zero proves that nothing changed, any other number proves nothing.
#pragma once
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace ts {
namespace fired {

enum Rule : size_t { MosaicRim, MosaicMirror, RingProofRoutes, RingTied, OddsRivalSum, ScaffoldClasses, LayerLawGap, LayerTrimBoth, LayerAllReads, LayerForeign, LayerGapMates, LayerGrow, LayerEndPieces, LayerSecond, LayerConfirm, LayerDoubtOnce, LayerOutvoted, BridgeAllReads, RelatedEnds, DeepThinPath, OwnLoop, ShortErrors, ErrorIslands, BareOverlapOpen, CrossedJoins, JoinNobodys, kRules };

// From any thread. `where`, if given, is written to the log at once: [rule-fired] TESSERACT_... where
void add(Rule rule, size_t times = 1, const std::string& where = {});
size_t count(Rule rule);
// [rules] TESSERACT_...=count decided|asked (what is counted) for every rule that is switched on; nothing when all are off.
void log();
// All counts with the rule and what it counts, for a save point; and the counts of the run that is continued. A rule that is not known here is left out.
std::vector<std::pair<std::string, uint64_t>> kept();
void restore(const std::vector<std::pair<std::string, uint64_t>>& counts);

}  // namespace fired
}  // namespace ts
