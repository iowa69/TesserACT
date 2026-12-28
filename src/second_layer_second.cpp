// See second_layer_second.h.
#include "second_layer_second.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <unordered_map>

#include "one_place.h"
#include "second_layer_say.h"

namespace ts {
namespace secondlayer {

using endstate::Fragment;
using endstate::Hit;
using endstate::State;
using std::string;
using std::vector;

namespace {
int lookedAt(const Hit& h) { return 2 * h.target + (h.rev ? 0 : 1); }        // the end that a mate at this place looks out of
struct Way { int a = -1, b = -1, overlap = 0, molecules = 0; double expected = 0; };

struct Asker {
    const State& s;
    double starts = 0;                               // molecules that begin at one letter of a stretch that the genome has once
    vector<double> law;                              // share of the molecules of each length
    explicit Asker(const State& state) : s(state) {
        vector<float> depth;                         // the middle one of all windows: each contig counts as much as it is long
        for (const auto& c : s.contigs) if (!c.closed) depth.insert(depth.end(), c.depth[0].begin(), c.depth[0].end());
        if (!depth.empty()) {
            std::nth_element(depth.begin(), depth.begin() + static_cast<long>(depth.size() / 2), depth.end());
            starts = depth[depth.size() / 2] / (2.0 * std::max(1, s.lib.readMax));
        }
        const size_t n = std::min(s.lib.insert.size(), static_cast<size_t>(s.lib.reach) + 1);
        double sum = 0;
        for (size_t i = 0; i < n; ++i) sum += s.lib.insert[i];
        for (size_t i = 0; i < n; ++i) law.push_back(s.lib.insert[i] / std::max(1.0, sum));
    }
    // Letters from the first one of the mate to the end that it looks out of.
    int before(const Fragment& f, int m, const Hit& h) const { return h.rev ? h.pos + s.reads.length(f.id, m) : s.length(lookedAt(h)) - h.pos; }
    bool alone(const Fragment& f, int m) const {     // no other place fits about as well as the best one
        if (!s.onContigs(f, m)) return false;
        const Hit* h = s.hit(f, m);
        for (int i = 1; i < f.n[m]; ++i) {
            if (!s.isContig(h[i]) && s.segments[h[i].target - s.contigs.size()].inContigs > 0) continue;               // the same place, as the graph tells it
            if (h[i].target == h->target && h[i].rev == h->rev && std::abs(h[i].pos - h->pos) <= 2) continue;          // the same place, a letter miscounted
            if (score(h[i]) >= score(*h) - 12) return false;
        }
        return true;
    }
    // Molecules with a mate that is alone before end e, and the other one behind end p, `gap` letters further on.
    int out(int e, int p, int gap) const {
        int n = 0;
        for (const uint32_t k : s.atEnd[static_cast<size_t>(e)]) {
            const Fragment& f = s.fragments[k];
            bool leads = false;
            for (int m = 0; m < 2 && !leads && !f.copy; ++m) {
                if (!alone(f, m) || lookedAt(*s.hit(f, m)) != e) continue;
                const int u = before(f, m, *s.hit(f, m));
                for (int i = 0; u > 0 && i < s.onContigs(f, 1 - m) && !leads; ++i) {
                    const Hit& h = s.hit(f, 1 - m)[i];
                    leads = lookedAt(h) == p && score(h) >= endstate::kSeen && u + gap + before(f, 1 - m, h) <= s.lib.reach;
                }
            }
            n += leads;
        }
        return n;
    }
    int between(int a, int b, int gap) const { return std::max(out(a, b, gap), out(b, a, gap)); }
    // So many should be there, had the two ends no other neighbours.
    double expected(int a, int b, int gap) const {
        double places = 0;
        for (int l = 1; l < static_cast<int>(law.size()); ++l) {                                                       // of the first letter, so that both mates can be found
            const int from = std::max(endstate::kSeen, l - gap - s.length(b)), to = std::min(s.length(a), l - gap - endstate::kSeen);
            if (to >= from) places += law[static_cast<size_t>(l)] * (to - from + 1);
        }
        return places * starts;
    }
};

vector<Way> ways(const Asker& A) {
    const State& s = A.s;
    vector<int> open;
    for (int e = 0; e < s.ends(); ++e) if (!s.contigs[static_cast<size_t>(e >> 1)].closed) open.push_back(e);
    const int longest = s.lib.readMax;
    int least = 1;
    while (std::pow(4.0, least) < oneplace::kLossRatio * static_cast<double>(open.size()) * static_cast<double>(open.size()) * longest) ++least;
    std::unordered_map<string, vector<int>> begins;
    for (const int e : open) if (s.length(e) >= least) begins[endstate::rc(s.leave(e, least))].push_back(e);
    vector<Way> r;
    for (const int a : open) {
        const string tail = s.leave(a, longest);
        std::set<int> met;
        for (size_t i = 0; i + static_cast<size_t>(least) <= tail.size(); ++i) {                                       // the longest overlap first
            const auto f = begins.find(tail.substr(i, static_cast<size_t>(least)));
            if (f == begins.end()) continue;
            const int n = static_cast<int>(tail.size() - i);
            for (const int b : f->second) {
                if (b <= a || (b >> 1) == (a >> 1) || met.count(b) || s.length(b) <= n || endstate::rc(s.leave(b, n)) != tail.substr(i)) continue;
                met.insert(b);
                r.push_back({a, b, n, A.between(a, b, -n), A.expected(a, b, -n)});
            }
        }
    }
    return r;
}
// How many of these pairs are neighbours at all? One of them without a molecule may be one that has too few of them.
double neighbours(const vector<Way>& w) {
    vector<double> none;                             // of a neighbour, over all shares that it can have
    for (const Way& x : w) none.push_back(x.expected > 1e-9 ? (1 - std::exp(-x.expected)) / x.expected : 1);
    double share = 0.5;
    for (int round = 0; round < 200; ++round) {
        double sum = 1, all = 2;
        for (size_t i = 0; i < w.size(); ++i, ++all) sum += w[i].molecules ? 1 : share * none[i] / (share * none[i] + 1 - share);
        share = sum / all;
    }
    return share;
}
}  // namespace

vector<Second> seconds(const State& s, const vector<Join>& joins, string* learned) {
    const Asker A(s);
    const vector<Way> all = ways(A);
    const double share = neighbours(all);
    if (learned) *learned = say("learned ends_with_the_same_letters=%zu of_them_neighbours=%.3f", all.size(), share);
    vector<Second> r;
    for (const Join& j : joins) {
        Second z;
        z.molecules = A.between(j.a, j.b, j.gap);
        double none = 1;                             // of the other ways is the main one
        const double n = z.molecules, missed = share / (n + 1) / (share / (n + 1) + 1 - share), main = std::pow(0.5, n + 1);
        for (const Way& w : all) {
            const bool a = w.a == j.a || w.b == j.a, b = w.a == j.b || w.b == j.b;
            if (a == b) continue;                    // this very pair, or another place
            ++z.ways;
            none *= 1 - missed * main;
        }
        z.p = 1 - none;
        r.push_back(z);
    }
    return r;
}

}  // namespace secondlayer
}  // namespace ts
