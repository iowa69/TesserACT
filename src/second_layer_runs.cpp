// See second_layer_runs.h.
#include "second_layer_runs.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>

#include "envflags.h"
#include "one_place.h"

namespace ts {
namespace secondlayer {

namespace {
int byChance() {                        // letters that fit by chance behind a place: so many only once in a hundred times
    int n = 0;
    while (std::pow(4.0, n) < oneplace::kLossRatio) ++n;
    return n;
}
}  // namespace

// A read that miscounts a run stands on its contig twice, a letter or two apart: one part of it before the run, the other behind.
std::vector<double> miscountedRuns(const endstate::State& s) {
    using endstate::Fragment;
    using endstate::Hit;
    using std::string;
    std::vector<double> seen(s.lib.readMax + 1, 0), wrong(s.lib.readMax + 1, 0);
    const int longest = s.lib.readMax;
    for (const Fragment& f : s.fragments)
        for (int m = 0; m < 2 && !f.copy; ++m) {
            const int k = s.onContigs(f, m);
            if (!k) continue;
            const Hit* h = s.hit(f, m);
            const string& q = s.contigs[h[0].target].seq;
            const int n = static_cast<int>(q.size());
            int at = -1;
            for (int j = 1; j < k && at < 0; ++j)
                if (h[j].target == h[0].target && h[j].rev == h[0].rev && h[j].pos != h[0].pos && std::abs(h[j].pos - h[0].pos) <= 2 && (h[j].from < h[0].from || h[j].to > h[0].to))
                    at = h[0].pos + (h[j].from < h[0].from ? h[0].from : h[0].to);
            int far = 0;                                    // the longest run near the place where the two parts meet is the one to blame
            for (int x = std::max(0, h[0].pos + h[0].from), end = std::min(n, h[0].pos + h[0].to); x < end;) {
                int y = x + 1;
                while (y < n && q[y] == q[x]) ++y;
                if (q[x] != 'N' && x > h[0].pos + h[0].from && y < end) seen[std::min(longest, y - x)] += 1;
                x = y;
            }
            if (at < 0) continue;
            const int near = byChance();
            for (int x = std::max(0, at - near), end = std::min(n, at + near + 1); x < end;) {
                while (x > 0 && q[x - 1] == q[x]) --x;
                int y = x + 1;
                while (y < n && q[y] == q[x]) ++y;
                if (q[x] != 'N') far = std::max(far, y - x);
                x = y;
            }
            if (far) { seen[std::min(longest, far)] += 1; wrong[std::min(longest, far)] += 1; }
        }
    if (env::on("TESSERACT_LAYER_ALL_READS", false))         // every read that miscounts is among the fragments, of the others only a few: here are the rest
        for (size_t l = 1; l < s.lib.quietRuns.size(); ++l) seen[std::min<size_t>(static_cast<size_t>(longest), l)] += static_cast<double>(s.lib.quietRuns[l]) * s.lib.unique();
    std::vector<double> miscount(longest + 1, 0);
    if (!env::on("TESSERACT_LAYER_ALL_READS", false)) {
        for (int l = 1; l <= longest; ++l) miscount[l] = std::max(miscount[l - 1], (wrong[l] + 1) / (seen[l] + 2));    // a longer run is never easier
        return miscount;
    }
    // A longer run is never easier. Where the counts say so they are counts of the same thing, and speak together: a length of which the sample has
    // few runs takes the value of the longer ones, which have more to say, and never that of the shorter ones. The longest of all stay unknown.
    struct Block { int from; double wrong, seen; double rate() const { return (wrong + 1) / (seen + 2); } };
    std::vector<Block> blocks;
    for (int l = 1; l <= longest; ++l) {
        blocks.push_back({l, wrong[l], seen[l]});
        while (blocks.size() > 1 && blocks[blocks.size() - 2].rate() >= blocks.back().rate()) {
            const Block b = blocks.back();
            blocks.pop_back();
            blocks.back().wrong += b.wrong;
            blocks.back().seen += b.seen;
        }
    }
    for (size_t i = 0; i < blocks.size(); ++i)
        for (int l = blocks[i].from, end = i + 1 < blocks.size() ? blocks[i + 1].from : longest + 1; l < end; ++l) miscount[l] = blocks[i].rate();
    return miscount;
}

}  // namespace secondlayer
}  // namespace ts
