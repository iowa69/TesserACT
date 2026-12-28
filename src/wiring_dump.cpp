#include "wiring_dump.h"

#include <cstdio>

namespace ts {
namespace wiringdump {

bool write(const std::string& prefix, const UnitigGraph& g, const SequenceStore& reads, double letterError, std::string& error) {
    const std::string graphFile = prefix + ".before.gfa", readFile = prefix + ".reads";
    auto closed = [&](std::FILE* f, const std::string& name) {
        const bool bad = std::ferror(f) != 0;
        if (std::fclose(f) == 0 && !bad) return true;
        error = "TESSERACT_WIRING_DUMP: could not write " + name;
        return false;
    };
    std::FILE* f = std::fopen(graphFile.c_str(), "w");
    if (!f) { error = "TESSERACT_WIRING_DUMP: could not write " + graphFile; return false; }
    std::fprintf(f, "H\tk\t%d\nW\tletter_error\t%.17g\n", g.k(), letterError);
    for (size_t u = 0; u < g.nodes.size(); ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted) continue;
        std::fprintf(f, "S\t%zu\t%s\t%.17g\n", u, U.seq.c_str(), U.coverage);
        for (int e = 0; e < 2; ++e) for (const Link& l : U.ends[e]) std::fprintf(f, "E\t%zu\t%d\t%u\t%d\n", u, e, l.to, static_cast<int>(l.toEnd));
    }
    if (!closed(f, graphFile)) return false;
    f = std::fopen(readFile.c_str(), "w");
    if (!f) { error = "TESSERACT_WIRING_DUMP: could not write " + readFile; return false; }
    std::fprintf(f, "%zu %zu\n", reads.size(), reads.pairedReads());
    std::string s;
    for (size_t r = 0; r < reads.size(); ++r) {
        s.clear();
        for (uint32_t q = 0; q < reads.length(r); ++q) s += (reads.baseAt(r, q) < 0 ? "acgt" : "ACGT")[reads.rawBaseAt(r, q)];
        s += '\n';
        std::fputs(s.c_str(), f);
    }
    return closed(f, readFile);
}

}  // namespace wiringdump
}  // namespace ts
