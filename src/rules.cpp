// See rules.h. The tables are in src/isolate/isolate_rules.cpp and src/meta/meta_rules.cpp.
#include "rules.h"
#include "envflags.h"
#include "program.h"

#include <cstdlib>
#include <cstring>

namespace ts { namespace rules {

namespace {
std::size_t applyTable(const Rule* t, std::size_t n) {
    std::size_t done = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (env::isSet(t[i].flag)) continue;
        if (::setenv(t[i].flag, t[i].value, 0) == 0) ++done;
    }
    return done;
}
}  // namespace

const Rule* modeTable(const char* mode, std::size_t& count, bool metagenome) {
    const Rule* t = nullptr;
    if constexpr (kMeta) if (metagenome) t = metaMode(mode);
    if constexpr (kIsolate) if (!metagenome) t = isolateMode(mode);
    for (count = 0; t && t[count].flag; ++count) {}
    return t;
}

std::size_t modeInForce(const char* mode, bool metagenome) {
    std::size_t n = 0, done = 0;
    const Rule* t = modeTable(mode, n, metagenome);
    if (n == 0) return 0;
    for (const env::SetVariable& v : env::setVariables())        // a rule may be of any kind, and the readers of env ask for one kind each
        for (std::size_t i = 0; i < n; ++i) done += v.name == t[i].flag && v.value == t[i].value;
    return done;
}

std::size_t apply(bool metagenome, const char* mode) {
    const char* set = env::text("TESSERACT_RULES");
    const bool thin = set && std::strcmp(set, "thin") == 0;
    if (set && !thin && std::strcmp(set, "alpha") != 0) return 0;
    std::size_t n = 0, done = 0;
    const Rule* o = modeTable(mode, n, metagenome);   // first: what is set here is not set again below
    done += applyTable(o, n);
    if constexpr (kMeta) if (metagenome) {
        const Rule* m = metaTable(n);
        return done + applyTable(m, n);
    }
    if constexpr (kIsolate) {
        if (thin) {
            const Rule* p = thinTable(n);
            done += applyTable(p, n);
        }
        const Rule* t = table(n);
        done += applyTable(t, n);
    }
    return done;
}

}}  // namespace ts::rules
