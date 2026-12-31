// TESSERACT_PLASMID_BY_CIRCLE (p2_emit.h): in a mixture only a proven circle is written with the name _plas. Names change, letters and records do not.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "one_place.h"
#include "p2_emit.h"
#include "test_env.h"

using namespace ts;
namespace {
int failures = 0;
void check(bool ok, const std::string& what) { std::printf("  %s  %s\n", ok ? "PASS" : "FAIL", what.c_str()); if (!ok) ++failures; }
struct Set { std::vector<EmitPiece> pieces; std::vector<std::string> tags, names; std::vector<size_t> blocks; std::vector<int> phases; std::vector<GfaPath> paths; };
Set drawn() {
    // As the engine orders them: chromosome, plasmids by group, plasmids without a group, the rest.
    const std::vector<std::pair<std::string, size_t>> at = {{"_chr", 900}, {"_plas_1_circular", 40}, {"_plas_2", 700}, {"_plas_2", 300}, {"_plas_12_circular", 60}, {"_plas", 80}, {"_plas_circular", 50},
                                                            {"_unk", 500}, {"_unk_circular", 90}, {"_spikein", 54}, {"_unk", 30}};
    const std::vector<size_t> block = {0, 1, 2, 2, 12, 13, 13, 14, 14, 14, 14};
    Set x;
    for (size_t s = 0; s < at.size(); ++s) {
        EmitPiece p;
        p.scaffold = s;
        p.seq = std::string(at[s].second, "ACGT"[s % 4]);
        p.tag = at[s].first;
        x.pieces.push_back(p);
        x.tags.push_back(p.tag);
        x.names.push_back("NODE_" + std::to_string(s + 1) + "_length_" + std::to_string(p.seq.size()) + "_cov_5.0000" + p.tag);
        x.blocks.push_back(block[s]);
        x.phases.push_back(s == 0 ? 0 : 1);
        GfaPath g;
        g.name = x.names.back();
        x.paths.push_back(g);
    }
    return x;
}
}  // namespace

int main() {
    testenv::clearTesseractEnv();
    {
        Set x = drawn();
        const Set was = drawn();
        const p2::PlasmidNames n = p2::nameByCircle(x.pieces, x.tags, x.names, x.blocks, x.paths);
        check(n.circles + n.renamed == 0 && x.tags == was.tags && x.names == was.names && x.blocks == was.blocks && p2::writtenTag("_plas_2") == "_plas_2", "switch 0: every name stays");
    }
    ::setenv("TESSERACT_PLASMID_BY_CIRCLE", "1", 1);
    check(p2::writtenTag("_plas_7") == "_unk" && p2::writtenTag("_plas") == "_unk", "depth alone is no plasmid");
    check(p2::writtenTag("_plas_7_circular") == "_plas_circular" && p2::writtenTag("_plas_circular") == "_plas_circular", "a proven circle is, without a group");
    check(p2::writtenTag("_unk_circular") == "_unk_circular" && p2::writtenTag("_chr") == "_chr" && p2::writtenTag("_spikein") == "_spikein" && p2::writtenTag("").empty(), "no contig becomes a plasmid by it, nothing else changes");
    Set x = drawn();
    const Set was = drawn();
    const p2::PlasmidNames n = p2::nameByCircle(x.pieces, x.tags, x.names, x.blocks, x.paths);
    check(n.circles == 3 && n.renamed == 3, "counted: " + std::to_string(n.circles) + " circles, " + std::to_string(n.renamed) + " renamed");
    bool letters = true, agree = true;
    for (size_t s = 0; s < x.pieces.size(); ++s) {
        letters = letters && x.pieces[s].seq == was.pieces[s].seq && x.pieces[s].scaffold == was.pieces[s].scaffold;
        const std::string want = "NODE_" + std::to_string(s + 1) + "_length_" + std::to_string(was.pieces[s].seq.size()) + "_cov_5.0000" + p2::writtenTag(was.tags[s]);
        agree = agree && x.names[s] == want && x.paths[s].name == want && x.tags[s] == x.pieces[s].tag;
    }
    check(letters, "no letter and no place changes");
    check(agree, "scaffolds, pieces and paths of the graph have the same name");
    const std::vector<size_t> order = oneplace::fileOrder(x.pieces, x.blocks, x.phases, nullptr);
    std::vector<size_t> all = order;
    std::sort(all.begin(), all.end());
    bool each = all.size() == x.pieces.size(), longest = true;
    for (size_t i = 0; i < all.size(); ++i) each = each && all[i] == i;
    const auto kind = [&](size_t i) { return x.tags[order[i]].compare(0, 5, "_plas") == 0 ? 1 : x.tags[order[i]] == "_chr" ? 0 : 2; };
    for (size_t i = 1; i < order.size(); ++i) longest = longest && kind(i - 1) <= kind(i) && (kind(i - 1) != kind(i) || x.pieces[order[i - 1]].seq.size() >= x.pieces[order[i]].seq.size());
    check(each && longest, "the file: every record once, circles before the rest, the longest first");
    std::printf("test_plasmid_names: %s (%d failures)\n", failures ? "FAILED" : "ALL PASSED", failures);
    return failures ? 1 : 0;
}
