// See rules.h.
#include "rules.h"
#include "envflags.h"

#include <cstdlib>
#include <cstring>

namespace ts { namespace rules {

namespace {
const Rule kAlpha[] = {
    {"TESSERACT_BASE_CERTAINTY", "1"},
    {"TESSERACT_CHAIN_RIVAL", "1"},
    {"TESSERACT_CIRCLE_LR", "1"},
    {"TESSERACT_COPY_BASES", "1"},
    {"TESSERACT_CORE_WIRING", "1"},
    {"TESSERACT_DEEP_PASS", "1"},
    {"TESSERACT_DEEP_VISIBLE", "1"},
    {"TESSERACT_DROPOUT_SINGLE", "1"},
    {"TESSERACT_END_SOLVER", "1"},
    {"TESSERACT_GAPFILL_COPY", "1"},
    {"TESSERACT_GAPFILL_THREAD_WORD", "1"},
    {"TESSERACT_GAP_POSTERIOR", "1"},
    {"TESSERACT_LABEL_READS_ONLY", "0"},
    {"TESSERACT_LADDER_LEARN", "1"},
    {"TESSERACT_LAST_JOINS", "1"},
    {"TESSERACT_LOOP_RIVAL", "0"},
    {"TESSERACT_MOSAIC", "1"},
    {"TESSERACT_ONE_PLACE", "1"},
    {"TESSERACT_POLISH_LOCUS", "1"},
    {"TESSERACT_REPEAT_JOINT", "1"},
    {"TESSERACT_REPLICON_TRUE_DEPTH", "0"},
    {"TESSERACT_RING_PROOF", "1"},
    {"TESSERACT_ROUTE_SOLVER", "1"},
    {"TESSERACT_SCAFFOLD_ODDS", "1"},
    {"TESSERACT_SECOND_LAYER", "1"},
    {"TESSERACT_SHORT_PIECES", "1"},
    {"TESSERACT_SINGLE_GUARD", "1"},
    {"TESSERACT_TANDEM_CERT", "1"},
    {"TESSERACT_TANDEM_CONTRARY", "1"},
    {"TESSERACT_TANDEM_COUNT", "1"},
    {"TESSERACT_THIN_ORGANISM", "1"},
    {"TESSERACT_TIPS", "1"},
    {"TESSERACT_TIP_OVERLAP", "1"},
    {"TESSERACT_WEAK_KMER", "1"},
};
}  // namespace

const Rule* table(std::size_t& count) {
    count = sizeof(kAlpha) / sizeof(kAlpha[0]);
    return kAlpha;
}

std::size_t apply() {
    const char* set = env::text("TESSERACT_RULES");
    if (set && std::strcmp(set, "alpha") != 0) return 0;
    std::size_t n = 0, done = 0;
    const Rule* t = table(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (env::isSet(t[i].flag)) continue;
        if (::setenv(t[i].flag, t[i].value, 0) == 0) ++done;
    }
    return done;
}

}}  // namespace ts::rules
