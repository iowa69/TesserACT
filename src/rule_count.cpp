// See rule_count.h.
#include "rule_count.h"

#include <array>
#include <atomic>
#include <cstdio>

#include "envflags.h"
#include "program.h"

namespace ts {
namespace fired {

namespace {
struct Name { const char* flag; bool decided; const char* counted; };   // decided: something is written otherwise; if not, only a question was put otherwise. No name: a rule of the other program
constexpr std::array<Name, kRules> kNames{{
    {"TESSERACT_MOSAIC_RIM", false, "passes in which the share of stray pairs was counted nearer to the ends"},
    {"TESSERACT_MOSAIC_MIRROR", true, "cuts at which the molecules from behind turned the answer"},
    {"TESSERACT_RING_PROOF_ROUTES", true, "circles in which another turn was found"},
    {"TESSERACT_RING_TIED", true, "circles written linear"},
    {"TESSERACT_ODDS_RIVAL_SUM", true, "joins that the odds alone would have allowed before and do not now, or the other way round"},
    {kMeta ? "TESSERACT_SCAFFOLD_CLASSES" : nullptr, true, "links that the odds with one rate for the whole sample allow and those by class do not, or the other way round"},
    {"TESSERACT_LAYER_LAW_GAP", false, "joins asked with another distance"},
    {"TESSERACT_LAYER_TRIM_BOTH", false, "joins with letters given up at the first contig"},
    {"TESSERACT_LAYER_ALL_READS", false, "samples in which the reads far from the ends were counted too"},
    {"TESSERACT_LAYER_FOREIGN", false, "reads that no longer contradict a join"},
    {"TESSERACT_LAYER_GAP_MATES", false, "mates laid behind an end, those of the trials with them"},
    {"TESSERACT_LAYER_GROW", true, "open contig ends that grew"},
    {"TESSERACT_LAYER_END_PIECES", true, "contig ends that took a short piece with them"},
    {"TESSERACT_LAYER_SECOND", true, "joins and links left open for a second neighbour that nobody has seen"},
    {"TESSERACT_LAYER_CONFIRM", true, "joins that only a solver that does not name them itself confirms"},
    {"TESSERACT_LAYER_DOUBT_ONCE", false, "times a pair of ends became sure enough for the odds"},
    {"TESSERACT_LAYER_OUTVOTED", true, "joins that the trial leaves open for a second neighbour or an open order, and both others name"},
    {"TESSERACT_BRIDGE_ALL_READS", false, "samples in which the share of poor reads was counted over all reads"},
    {kMeta ? "TESSERACT_RELATED_ENDS" : nullptr, true, "pairs of ends in one_place that lost odds: their shared letters differ, or a relative explains them as well"},
    {"TESSERACT_DEEP_THIN_PATH", true, "cores left whole for a third path that was overlooked before"},
    {"TESSERACT_OWN_LOOP", false, "places where a unitig's own next copy had a say"},
    {"TESSERACT_SHORT_ERRORS", true, "short pieces judged misread"},
    {"TESSERACT_ERROR_ISLANDS", true, "loose pieces taken out of the graph"},
    {kMeta ? "TESSERACT_BARE_OVERLAP_OPEN" : nullptr, true, "joins and links of one_place left open because they rest on letters that two ends share"},
    {"TESSERACT_CROSSED_JOINS", true, "joins of the solver for ends whose length the reads across them set right or leave open"},
    {"TESSERACT_CROSSED_JOINS", true, "open letters of a join that no read shows in the joined text and no way through the graph has: N"},
}};
std::array<std::atomic<size_t>, kRules> counts{};
}  // namespace

void add(Rule rule, size_t times, const std::string& where) {
    if (!times) return;
    counts[rule] += times;
    if (!where.empty()) std::fprintf(stderr, "[rule-fired] %s %s\n", kNames[rule].flag, where.c_str());
}
size_t count(Rule rule) { return counts[rule]; }
void log() {
    for (size_t r = 0; r < kRules; ++r)
        if (kNames[r].flag && env::on(kNames[r].flag, false)) std::fprintf(stderr, "[rules] %s=%zu %s (%s)\n", kNames[r].flag, counts[r].load(), kNames[r].decided ? "decided" : "asked", kNames[r].counted);
}
std::vector<std::pair<std::string, uint64_t>> kept() {
    std::vector<std::pair<std::string, uint64_t>> all;
    for (size_t r = 0; r < kRules; ++r) if (kNames[r].flag) all.emplace_back(std::string(kNames[r].flag) + ": " + kNames[r].counted, counts[r].load());
    return all;
}
void restore(const std::vector<std::pair<std::string, uint64_t>>& from) {
    for (size_t r = 0; r < kRules; ++r) {
        if (!kNames[r].flag) continue;
        const std::string name = std::string(kNames[r].flag) + ": " + kNames[r].counted;
        for (const auto& f : from) if (f.first == name) counts[r] = static_cast<size_t>(f.second);
    }
}

}  // namespace fired
}  // namespace ts
