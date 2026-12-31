// See last_links.h.
#include "last_links.h"

#include <algorithm>
#include <set>

#include "envflags.h"
#include "link_tips.h"
#include "util.h"

namespace ts {
namespace lastlinks {

using secondlayer::Books;
using secondlayer::Decided;
using secondlayer::Join;

int mode() { return static_cast<int>(env::integer("TESSERACT_LAST_LINKS", 0)); }

std::vector<std::pair<int, int>> tied(const oneplace::Records& r) {
    std::vector<std::pair<int, int>> t;
    int number = -1;
    const EmitPiece* last = nullptr;
    for (const EmitPiece& p : *r.pieces) {
        if (p.drop) { last = nullptr; continue; }             // it stands between them, and is not written
        ++number;
        if (last && last->scaffold == p.scaffold && last->cutBackSeq.empty() && p.cutFrontSeq.empty()) t.push_back({2 * number - 1, 2 * number});
        last = &p;
    }
    return t;
}

namespace {

Decided asked(const oneplace::Written& now, const oneplace::Records& r, const std::vector<certainty::Library>& libraries, int threads, bool fresh) {
    Decided d;
    const auto pairs = tied(r);
    if (pairs.empty()) { d.quiet = "no two contigs are known to be neighbours"; return d; }
    std::set<int> taken;
    if (fresh) {                                              // the solvers of the second layer, on the texts as they are now
        const std::set<std::pair<int, int>> known(pairs.begin(), pairs.end());
        d = secondlayer::voter()(now, r, libraries, threads);
        const auto unknown = [&](const Join& j) { return !known.count(std::minmax(j.a, j.b)); };
        for (const Join& j : d.joins) if (unknown(j)) { taken.insert(j.a); taken.insert(j.b); }      // not to be made without a link, but it speaks against the known neighbour
        d.joins.erase(std::remove_if(d.joins.begin(), d.joins.end(), unknown), d.joins.end());
        d.links.clear();
        d.grown.clear();
        d.log.erase(std::remove_if(d.log.begin(), d.log.end(), [](const std::string& l) { return l.rfind("place ", 0) == 0; }), d.log.end());      // told by the layer already
        for (Join& j : d.joins) { taken.insert(j.a); taken.insert(j.b); j.reason = std::string(secondlayer::kLastLinks) + ", " + j.reason; }
    }
    std::vector<std::pair<int, int>> rest;
    for (const auto& x : pairs) if (!taken.count(x.first) && !taken.count(x.second)) rest.push_back(x);
    Decided t = tips::solve(now, r, rest, libraries, threads);
    d.log.push_back("known_links=" + std::to_string(pairs.size()) + " joined_by_the_solvers=" + std::to_string(d.joins.size()) + " by_both_tips=" + std::to_string(t.joins.size()));
    d.joins.insert(d.joins.end(), t.joins.begin(), t.joins.end());
    d.log.insert(d.log.end(), t.log.begin(), t.log.end());
    return d;
}

}  // namespace

Books run(oneplace::Records& r, const std::vector<std::string>& pieces, const std::vector<certainty::Library>& libraries, int threads, int mode, oneplace::Applied& before, bool fresh) {
    return secondlayer::run(r, pieces, libraries, threads, mode, before,
                            {"last-links", [fresh](const oneplace::Written& now, const oneplace::Records& rec, const std::vector<certainty::Library>& files, int n) { return asked(now, rec, files, n, fresh); }});
}

std::string html(const Books& b) {
    if (b.mode != 1 || !b.wrote()) return "";
    return " Pairs of neighbours whose distance alone was known were asked once more, on their grown ends: " + util::commify(static_cast<long long>(b.joins)) + " of these gaps are closed now (rule=last_links or rule=last_overlap in p2_edits.tsv).";
}

}  // namespace lastlinks
}  // namespace ts
