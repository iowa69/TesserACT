#include "gapfill_copy.h"
#include "kmer.h"
#include "steady_sort.h"
#include "word_places.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <unordered_map>
#include <unordered_set>

namespace ts {
namespace gapcopy {
using secondlayer::parallel;
namespace {

__extension__ typedef unsigned __int128 Word;   // up to 63 bases
struct Mix {
    size_t operator()(Word w) const {
        uint64_t x = static_cast<uint64_t>(w) ^ (static_cast<uint64_t>(w >> 64) * 0xD6E8FEB86659FD93ull);
        x ^= x >> 31; x *= 0x9E3779B97F4A7C15ull; x ^= x >> 29; x *= 0xBF58476D1CE4E5B9ull;
        return static_cast<size_t>(x ^ (x >> 32));
    }
};
inline int code(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1; }
// A masked read base (lower case) reads as the base it is.
inline int codeAny(char c) { return code(c >= 'a' ? static_cast<char>(c - 32) : c); }

// Every word of `k` bases; with `masked` the masked bases of a read count as read.
template <class Fn> void words(const std::string& s, int k, bool masked, Fn&& fn) {
    const Word mask = (static_cast<Word>(1) << (2 * k)) - 1;
    Word w = 0;
    int valid = 0;
    for (size_t p = 0; p < s.size(); ++p) {
        const int c = masked ? codeAny(s[p]) : code(s[p]);
        if (c < 0) { valid = 0; continue; }
        w = ((w << 2) | static_cast<Word>(c)) & mask;
        if (++valid >= k) fn(p + 1 - static_cast<size_t>(k), w);
    }
}
std::string rc(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        const char b = s[s.size() - 1 - i];
        const int c = codeAny(b);
        if (c >= 0) r[i] = (b >= 'a' ? "tgca" : "TGCA")[c];
    }
    return r;
}

constexpr long kNone = -1000000;
constexpr int kTip = 40;          // flank bases next to the gap that a read may contradict
constexpr int kStep = 8;          // a read carries a step when it holds this many bases on both sides
constexpr size_t kMaxPaths = 400;
constexpr double kTipWrong = 0.01, kFlankWrong = 1e-5;   // chance that an assembled base is wrong: in the last kTip bases, further in
constexpr double kForeign = 1e-6; // prior chance of sequence from elsewhere that leaves both flanks and comes back to them
constexpr double kSecond = 0.1;   // prior chance that a second sequence lies behind the same flanks

// One read of a locus fragment, turned the way the scaffold runs.
struct Laid {
    std::string s;
    int frag = 0;
    uint32_t origin = 0;                      // index of the fragment in Site::fragments
    bool spent = false;
    long atLeft = kNone, atRight = kNone;     // its start in the left / right flank, by its own once-words
    // A read without such a word: where its mate says the fragment starts (left flank) or ends (right).
    long startLeft = kNone, endRight = kNone;
    bool floating() const { return atLeft == kNone && atRight == kNone; }
};

bool fitsFlank(const std::string& s, long at, const std::string& flank, bool left) {
    int bad = 0, n = 0;
    const long F = static_cast<long>(flank.size());
    const long from = std::max<long>(left ? 0 : kTip, at), to = std::min<long>(left ? F - kTip : F, at + static_cast<long>(s.size()));
    for (long p = from; p < to; ++p) {
        const char c = s[static_cast<size_t>(p - at)];
        if (code(c) < 0) continue;
        ++n;
        bad += c != flank[static_cast<size_t>(p)];
    }
    return bad <= 1 + n / 33;
}

std::vector<Laid> locusReads(const Site& site) {
    std::unordered_map<Word, int32_t, Mix> anchor;   // +p + 1 left, -(p + 1) right
    words(site.left, kAnchor, false, [&](size_t p, Word w) { if (p < site.leftOnce.size() && site.leftOnce[p]) anchor[w] = static_cast<int32_t>(p) + 1; });
    words(site.right, kAnchor, false, [&](size_t p, Word w) { if (p < site.rightOnce.size() && site.rightOnce[p]) anchor[w] = -static_cast<int32_t>(p) - 1; });
    std::vector<Laid> out;
    struct Place { long left = kNone, right = kNone; int strand = -1; };
    auto place = [&](const std::string f[2]) {
        Place best;
        int bestHits = 0;
        for (int o = 0; o < 2; ++o) {
            std::unordered_map<long, int> l, r;
            words(f[o], kAnchor, true, [&](size_t p, Word w) {
                auto it = anchor.find(w);
                if (it == anchor.end()) return;
                if (it->second > 0) ++l[it->second - 1 - static_cast<long>(p)];
                else ++r[-it->second - 1 - static_cast<long>(p)];
            });
            auto top = [&](const std::unordered_map<long, int>& v, const std::string& flank, bool left, int& hits) {
                long at = kNone;
                hits = 0;
                for (const auto& x : v) if (x.second > hits || (x.second == hits && x.first < at)) { hits = x.second; at = x.first; }
                if (at != kNone && !fitsFlank(f[o], at, flank, left)) { at = kNone; hits = 0; }
                return at;
            };
            int hl = 0, hr = 0;
            const long a = top(l, site.left, true, hl), b = top(r, site.right, false, hr);
            if (hl + hr > bestHits) { bestHits = hl + hr; best.left = a; best.right = b; best.strand = o; }
        }
        return best;
    };
    int id = 0;
    std::unordered_set<std::string> seen;   // the same molecule twice (duplicates) counts once
    auto keyOf = [](const Fragment& f) { return std::min(f.a.substr(0, 40) + "|" + f.b.substr(0, 40), f.b.substr(0, 40) + "|" + f.a.substr(0, 40)); };
    std::unordered_set<std::string> spent;  // a copy of a spent molecule is spent
    for (const Fragment& f : site.fragments) if (f.spent) spent.insert(keyOf(f));
    for (const Fragment& f : site.fragments) {
        std::string x[2] = {f.a, rc(f.a)}, y[2] = {f.b, rc(f.b)};
        const Place p = place(x), q = f.b.empty() ? Place() : place(y);
        if (p.strand < 0 && q.strand < 0) continue;
        const std::string key = keyOf(f);
        if (!seen.insert(key).second) continue;
        const int fid = id++;
        auto add = [&](const std::string z[2], const Place& own, const std::string mate[2], const Place& other) {
            Laid r;
            r.frag = fid;
            r.origin = static_cast<uint32_t>(&f - site.fragments.data());
            r.spent = !spent.empty() && spent.count(key) != 0;
            if (own.strand >= 0) { r.s = z[own.strand]; r.atLeft = own.left; r.atRight = own.right; }
            // A pair faces inwards: the mate of a forward read lies behind it on the other strand.
            if (other.strand == 0 && other.left != kNone) r.startLeft = other.left;
            if (other.strand == 1 && other.right != kNone) r.endRight = other.right + static_cast<long>(mate[0].size());
            if (own.strand < 0) {
                if (r.startLeft != kNone) r.s = z[1];
                else if (r.endRight != kNone) r.s = z[0];
                else return;                    // the mate looks away from the gap
            }
            out.push_back(std::move(r));
        };
        add(x, p, y, q);
        if (!f.b.empty()) add(y, q, x, p);
    }
    return out;
}

struct Node {
    int count = 0, last = -1;      // fragments that hold the word
    double cost = 1e30;            // of the best way from here to the target
    int next = -1;                 // the base it takes
};
using Graph = std::unordered_map<Word, Node, Mix>;

// The words of the locus and the best way from every one of them to the target: the one whose words are
// held by most fragments (a word of n fragments costs 1/n), the shorter one among equals.
struct Ways {
    Graph g;
    int k = 0;
    Word mask = 0, seed = 0, target = 0;

    void feed(const std::string& s, int id, bool masked) {
        words(s, k, masked, [&](size_t, Word w) { Node& n = g[w]; if (n.last != id) { n.last = id; ++n.count; } });
    }
    void settle() {
        using Item = std::pair<double, Word>;
        auto later = [](const Item& a, const Item& b) { return a.first > b.first || (a.first == b.first && a.second > b.second); };
        std::vector<Item> heap;
        auto it = g.find(target);
        if (it == g.end()) return;
        it->second.cost = 0;
        heap.push_back({0.0, target});
        while (!heap.empty()) {
            std::pop_heap(heap.begin(), heap.end(), later);
            const Item x = heap.back();
            heap.pop_back();
            const Node& n = g.find(x.second)->second;
            if (x.first > n.cost) continue;
            const double through = n.cost + 1.0 / n.count + 0.01;
            const int base = static_cast<int>(x.second & 3);
            for (Word b = 0; b < 4; ++b) {
                const Word p = (x.second >> 2) | (b << (2 * (k - 1)));
                auto q = g.find(p);
                if (q == g.end() || through >= q->second.cost) continue;
                q->second.cost = through;
                q->second.next = base;
                heap.push_back({through, p});
                std::push_heap(heap.begin(), heap.end(), later);
            }
        }
    }
    // The best way on from `w`, appended to `path`; false when there is none within `maxLen`.
    bool follow(Word w, std::string& path, size_t maxLen) const {
        while (true) {
            const Node& n = g.find(w)->second;
            if (w == target) return true;
            if (n.next < 0 || path.size() >= maxLen) return false;
            path.push_back("ACGT"[n.next]);
            w = ((w << 2) | static_cast<Word>(n.next)) & mask;
        }
    }
    // Every way that leaves `path` once, by a word that a fair share of the fragments holds, and goes on
    // the best way from there: the other copy, one lap more or less, the other base of an error.
    // False when there are more of them than fit the list: a rival may then be missing.
    bool leave(const std::string& path, size_t maxLen, std::vector<std::string>& out) const {
        Word w = seed;
        for (size_t i = 0; i <= path.size(); ++i) {
            const Word here = i < path.size() ? ((w << 2) | static_cast<Word>(code(path[i]))) & mask : 0;
            const auto own = i < path.size() ? g.find(here) : g.end();
            const int most = own == g.end() ? 1 : own->second.count;
            for (int b = 0; b < 4; ++b) {
                const Word n = ((w << 2) | static_cast<Word>(b)) & mask;
                if (i < path.size() && n == here) continue;
                auto it = g.find(n);
                if (it == g.end() || it->second.cost >= 1e30 || it->second.count * 8 < most) continue;
                std::string p = path.substr(0, i) + "ACGT"[b];
                if (follow(n, p, maxLen)) out.push_back(std::move(p));
                if (out.size() >= kMaxPaths) return false;
            }
            if (i < path.size()) w = here;
        }
        return true;
    }
};

struct Fit { long at = kNone; int bad = 0, doubt = 0, len = 0; double cost = 0, far = 0; };   // doubt: masked bases that differ

struct Candidate {
    std::string s;                 // left flank up to the walk, the walk, the rest of the right flank
    long rightAt = 0;              // where the right flank starts in it
    double cost = 0;
    double bases = 0;              // the same without the distances between the reads of a fragment
};

class Scorer {
public:
    Scorer(const Site& site, const Model& m, const std::vector<Laid>& reads) : m_(m), reads_(reads), site_(site) {
        mis_ = std::log(3.0 * (1 - m.error) / m.error);
        cap_ = std::log((1 - m.stray) / m.stray);
    }
    double cap() const { return cap_; }
    // Lays every read on the candidate; returns the summed cost of the fragments.
    double lay(const Candidate& c, std::vector<Fit>& fits, double* bases = nullptr) const {
        std::unordered_multimap<Word, int32_t, Mix> index;
        index.reserve(c.s.size() * 2);
        words(c.s, kSeed, false, [&](size_t p, Word w) { index.emplace(w, static_cast<int32_t>(p)); });
        fits.assign(reads_.size(), Fit());
        double total = 0, frag = 0, near = 0, alone = 0;
        for (size_t i = 0; i < reads_.size(); ++i) {
            const Laid& r = reads_[i];
            Fit& f = fits[i];
            f.cost = cap_;
            const long len = static_cast<long>(r.s.size());
            if (r.atLeft != kNone) f = at(c, r.s, r.atLeft);
            if (r.atRight != kNone) { const Fit g = at(c, r.s, c.rightAt + r.atRight); if (r.atLeft == kNone || g.cost > f.cost) f = g; }
            if (r.floating()) {
                std::unordered_map<long, int> votes;
                words(r.s, kSeed, true, [&](size_t p, Word w) {
                    auto e = index.equal_range(w);
                    for (auto it = e.first; it != e.second; ++it) ++votes[it->second - static_cast<long>(p)];
                });
                bool any = false;
                for (const auto& v : votes) {
                    Fit g = at(c, r.s, v.first);
                    if (g.at == kNone) continue;
                    g.far = distance(c, r, v.first, len);
                    g.cost += g.far;
                    if (!any || g.cost < f.cost || (g.cost == f.cost && g.at < f.at)) f = g;
                    any = true;
                }
            } else if (r.atRight != kNone && r.startLeft != kNone) {
                f.far = distance(c, r, c.rightAt + r.atRight, len);     // the fragment spans the gap
                f.cost += f.far;
            }
            if (i > 0 && reads_[i - 1].frag != r.frag) { total += std::min(cap_, frag); near += std::min(cap_, alone); frag = alone = 0; }
            frag += std::min(cap_, f.cost);
            alone += std::min(cap_, f.cost - f.far);
        }
        const double f = flanks(c);
        if (bases) *bases = near + std::min(cap_, alone) + f;
        return total + std::min(cap_, frag) + f;
    }

    double flanks(const Candidate& c) const { return flank(c, true) + flank(c, false); }

private:
    static constexpr int kSeed = 12;
    // The flanks are assembled sequence. A base there is wrong by itself rarely, near the end of a contig
    // more often (kTipWrong), and a contig can run into something else a few bases before it ends: the
    // cheaper of the two explanations is what a candidate pays for leaving a flank.
    double flank(const Candidate& c, bool left) const {
        const std::string& f = left ? site_.left : site_.right;
        const long F = static_cast<long>(f.size()), C = static_cast<long>(c.s.size());
        double sum = 0, best = 1e30;
        for (long depth = std::min<long>(F, 3 * kInside); depth > 0; --depth) {   // from inside towards the gap
            const long x = left ? F - depth : C - F + depth - 1;
            const char want = left ? f[static_cast<size_t>(F - depth)] : f[static_cast<size_t>(depth - 1)];
            if (x >= 0 && x < C && c.s[static_cast<size_t>(x)] == want) continue;
            best = std::min(best, sum - std::log(kTipWrong) + 0.05 * static_cast<double>(depth));
            sum += depth <= kTip ? -std::log(kTipWrong) : -std::log(kFlankWrong);
        }
        return std::min(best, sum);
    }
    Fit at(const Candidate& c, const std::string& s, long p) const {
        Fit f;
        f.at = p;
        const long from = std::max<long>(0, p), to = std::min<long>(static_cast<long>(c.s.size()), p + static_cast<long>(s.size()));
        for (long x = from; x < to; ++x) {
            const char b = s[static_cast<size_t>(x - p)];
            const char is = c.s[static_cast<size_t>(x)];
            if (b == is || b == is + 32) { ++f.len; continue; }
            if (code(b) < 0) { f.doubt += b != 'N'; continue; }
            ++f.len;
            ++f.bad;
        }
        if (f.len < 20) { f.at = kNone; f.cost = cap_; return f; }
        f.cost = f.bad * mis_ + f.doubt;
        return f;
    }
    double distance(const Candidate& c, const Laid& r, long p, long len) const {
        if (!m_.insert.usable()) return 0;
        double best = cap_;
        auto z = [&](double ins) {
            return ins < static_cast<double>(len) ? cap_ : std::min(cap_, m_.insert.at(ins));
        };
        if (r.startLeft != kNone) best = std::min(best, z(static_cast<double>(p + len - r.startLeft)));
        if (r.endRight != kNone) best = std::min(best, z(static_cast<double>(c.rightAt + r.endRight - p)));
        return best;
    }
    const Model& m_;
    const std::vector<Laid>& reads_;
    const Site& site_;
    double mis_ = 0, cap_ = 0;
};

// Posterior chance that `minor` of `minor + major` fragments show a second sequence and not strays at
// `rate`, times the chance that the second one is ours (its share).
double secondRisk(int minor, int major, double rate, double prior) {
    if (minor <= 0) return 0;
    const int n = minor + major;
    const double lp = std::lgamma(n + 1.0) - std::lgamma(minor + 1.0) - std::lgamma(major + 1.0) +
                      minor * std::log(rate) + major * std::log1p(-rate);
    const double two = prior / (n + 1.0), one = (1 - prior) * std::exp(lp);
    return two / (two + one) * (minor + 1.0) / (n + 2.0);
}

}  // namespace

namespace {

// The verdict on the best of `cand`; `cost` holds what each one costs.
Verdict judge(const Site& site, const Model& model, const std::vector<Laid>& reads, const Scorer& scorer,
              const std::vector<Candidate>& cand);

}  // namespace

double Insert::at(double d) const {
    if (cost.empty()) { const double z = (d - mean) / sd; return 0.5 * z * z; }
    if (d < 0 || d >= static_cast<double>(cost.size())) return 50;
    return cost[static_cast<size_t>(d)];
}

Insert measureInsert(const std::vector<Site>& sites, size_t first, const std::vector<std::string>& known, size_t n, const Insert& prior,
                     const Loader& load, int threads) {
    std::vector<double> seen(3000, 0);
    size_t used = 0;
    std::vector<std::vector<std::pair<size_t, long>>> found(n);      // of every window: the lengths, and the places each could have had
    parallel(n, threads, [&](size_t i) {
        const std::string& w = known[i];
        std::unordered_map<Word, long, Mix> at;
        words(w, kAnchor, false, [&](size_t p, Word x) { auto r = at.emplace(x, static_cast<long>(p)); if (!r.second) r.first->second = kNone; });
        auto place = [&](const std::string& s) {        // start of the read on the window, by its first known word
            long p0 = kNone;
            words(s, kAnchor, false, [&](size_t p, Word x) { if (p0 != kNone) return; auto it = at.find(x); if (it != at.end() && it->second != kNone) p0 = it->second - static_cast<long>(p); });
            return p0;
        };
        const std::vector<Fragment> loaded = load ? load(first + i) : std::vector<Fragment>();
        for (const Fragment& f : load ? loaded : sites[first + i].fragments) {
            if (f.b.empty()) continue;
            long s = place(f.a), e = place(rc(f.b));
            long len = static_cast<long>(f.b.size());
            if (s == kNone || e == kNone) { s = place(f.b); e = place(rc(f.a)); len = static_cast<long>(f.a.size()); }
            if (s == kNone || e == kNone) continue;
            const long d = e + len - s, room = static_cast<long>(w.size()) - d;
            if (d < len || d >= static_cast<long>(seen.size()) || room < 200) continue;
            found[i].push_back({static_cast<size_t>(d), room});
        }
    });
    for (const auto& window : found) for (const auto& [d, room] : window) { seen[d] += 1.0 / static_cast<double>(room); ++used; }
    if (used < 500) return prior;
    // A triangle of +-15 bases smooths the counts; one fragment in 10,000 may have any length.
    double all = 0, m1 = 0, m2 = 0, top = 0;
    std::vector<double> f(seen.size(), 0);
    constexpr long kWide = 15;
    for (size_t d = 0; d < seen.size(); ++d) {
        all += seen[d]; m1 += seen[d] * static_cast<double>(d); m2 += seen[d] * static_cast<double>(d) * static_cast<double>(d);
        if (seen[d] > 0)
            for (long x = -kWide; x <= kWide; ++x) {
                const long p = static_cast<long>(d) + x;
                if (p >= 0 && p < static_cast<long>(f.size())) f[static_cast<size_t>(p)] += seen[d] * static_cast<double>(kWide + 1 - std::labs(x)) / ((kWide + 1.0) * (kWide + 1.0));
            }
    }
    Insert r;
    r.mean = m1 / all;
    r.sd = std::sqrt(std::max(1.0, m2 / all - r.mean * r.mean));
    for (double& x : f) { x = x / all + 1e-4 / static_cast<double>(f.size()); top = std::max(top, x); }
    r.cost.resize(f.size());
    for (size_t d = 0; d < f.size(); ++d) r.cost[d] = std::log(top / f[d]);
    return r;
}

Verdict solve(const Site& site, const Model& model) {
    Verdict v;
    const long Ln = static_cast<long>(site.left.size()), Rn = static_cast<long>(site.right.size());
    if (Ln < 2 * kAnchor || Rn < 2 * kAnchor) { v.why = "short_flank"; return v; }
    const std::vector<Laid> reads = locusReads(site);
    v.locusFragments = reads.empty() ? 0 : static_cast<size_t>(reads.back().frag) + 1;
    if (v.locusFragments == 0) { v.why = "no_own_fragment"; return v; }
    v.why = "no_way";

    const double reach = model.insert.usable() ? model.insert.mean + 3 * model.insert.sd : 1000;
    const Scorer scorer(site, model, reads);
    std::vector<Candidate> cand;
    std::unordered_map<std::string, double> known;    // every way found so far and its cost
    // Long words first: they tell copies apart. Shorter ones, and the masked bases, only where the longer
    // ones leave the gap open; every way found before stays a rival.
    struct Step { int k; bool masked; };
    for (const Step& step : {Step{63, false}, Step{47, false}, Step{31, false}, Step{31, true}, Step{25, true}, Step{21, true}, Step{17, true}}) {
        const int k = step.k;
        const long S = std::min<long>(kInside, std::min(Ln, Rn) - k);
        if (S < 0) continue;
        Ways ways;
        ways.k = k;
        ways.mask = (static_cast<Word>(1) << (2 * k)) - 1;
        for (const Laid& r : reads) ways.feed(r.s, r.frag, step.masked);
        // The flanks are known sequence: a way may use their words where no own fragment holds them.
        ways.feed(site.left.substr(static_cast<size_t>(Ln - k - S)), 1 << 30, false);
        ways.feed(site.right.substr(0, static_cast<size_t>(S + k)), (1 << 30) + 1, false);
        words(site.left.substr(static_cast<size_t>(Ln - k - S), static_cast<size_t>(k)), k, false, [&](size_t, Word w) { ways.seed = w; });
        words(site.right.substr(static_cast<size_t>(S), static_cast<size_t>(k)), k, false, [&](size_t, Word w) { ways.target = w; });
        ways.settle();
        const size_t maxLen = static_cast<size_t>(2 * S + k + static_cast<long>(reach));
        std::string path;
        auto start = ways.g.find(ways.seed);
        if (start == ways.g.end() || start->second.cost >= 1e30 || !ways.follow(ways.seed, path, maxLen)) continue;
        // From the best way by depth to the best by likelihood: all ways that differ once, then again from
        // the best of them.
        std::string at = path;
        bool all = true;
        for (int round = 0; round < 8; ++round) {
            std::vector<std::string> next{at};
            all = ways.leave(at, maxLen, next) && all;
            double least = 1e30;
            std::string best = at;
            for (const std::string& p : next) {
                Candidate c;
                // p ends with the target word; it starts behind the seed word.
                c.s = site.left.substr(0, static_cast<size_t>(Ln - S)) + p + site.right.substr(static_cast<size_t>(S + k));
                c.rightAt = static_cast<long>(c.s.size()) - Rn;
                const auto had = known.find(c.s);
                if (had != known.end()) {
                    if (had->second < least) { least = had->second; best = p; }
                    continue;
                }
                std::vector<Fit> fits;
                c.cost = scorer.lay(c, fits, &c.bases);
                if (c.cost < least) { least = c.cost; best = p; }
                known.emplace(c.s, c.cost);
                cand.push_back(std::move(c));
            }
            if (best == at) break;
            at = best;
        }
        Verdict now = judge(site, model, reads, scorer, cand);
        if (now.close && !all) { now.close = false; now.why = "too_many_ways"; }
        // Reads that meet by a short word can do so by accident: the words on both sides of the gap that
        // could meet, times the chance that two of them agree, at the composition found here.
        if (k < kAnchor) {
            double n[4] = {1, 1, 1, 1};
            const std::string near = site.left.substr(site.left.size() - kAnchor) + now.fill + site.right.substr(0, kAnchor);
            for (char b : near) n[code(b)] += 1;
            const double sum = n[0] + n[1] + n[2] + n[3];
            double q = 0;
            for (double x : n) q += x / sum * x / sum;
            const double side = 50.0 * now.informative;
            now.unseen = std::min(1.0, now.unseen + side * side * std::pow(q, k));
            now.risk = std::min(1.0, now.other + now.second + now.unseen + now.foreign);
            if (now.close && now.risk > kMaxRisk) { now.close = false; now.why = "short_overlap"; }
        }
        if (v.candidates == 0 || now.risk < v.risk) { const size_t f = v.locusFragments; v = now; v.locusFragments = f; v.word = k; v.floor = step.masked ? 0 : 1; }
        v.candidates = cand.size();
        if (v.close) return v;
    }
    return v;
}

namespace {

Verdict judge(const Site& site, const Model& model, const std::vector<Laid>& reads, const Scorer& scorer,
              const std::vector<Candidate>& cand) {
    Verdict v;
    const long Ln = static_cast<long>(site.left.size()), Rn = static_cast<long>(site.right.size());
    std::vector<Fit> fits;
    v.candidates = cand.size();
    size_t best = 0;
    for (size_t i = 1; i < cand.size(); ++i)
        if (cand[i].cost < cand[best].cost || (cand[i].cost == cand[best].cost && cand[i].s < cand[best].s)) best = i;
    const Candidate& c = cand[best];
    scorer.lay(c, fits);
    // Another length is another structure: it counts against the closure. The same length with other bases
    // leaves the join as it is and makes those bases doubtful.
    double rest = 0, structure = 0;
    for (size_t i = 0; i < cand.size(); ++i) {
        if (i == best) continue;
        const double w = std::exp(cand[best].cost - cand[i].cost);
        rest += w;
        if (cand[i].s.size() != c.s.size()) structure += w;
    }
    v.other = structure / (1 + rest);
    // The distances alone do not choose between two lengths: they come from one law for the whole library,
    // and a fragment inside a tandem array fits it at more than one lap. The bases must say it too.
    double byBases = 0;
    for (size_t i = 0; i < cand.size(); ++i)
        if (cand[i].s.size() != c.s.size()) byBases += std::exp(std::min(0.0, c.bases - cand[i].bases));
    v.other = std::max(v.other, byBases / (1 + byBases));
    std::vector<double> doubt(c.s.size(), 0);
    for (size_t i = 0; i < cand.size(); ++i) {
        const double w = std::exp(cand[best].cost - cand[i].cost) / (1 + rest);
        if (i == best || cand[i].s.size() != c.s.size() || w < 1e-6) continue;
        for (size_t x = 0; x < c.s.size(); ++x) if (c.s[x] != cand[i].s[x]) doubt[x] += w;
    }

    // ---- what carries it, and what speaks against it
    const long C = static_cast<long>(c.s.size()), zl = std::min(Ln, c.rightAt), zr = std::max(Ln, c.rightAt);
    v.gap = static_cast<int>(c.rightAt - Ln);
    // One flank ends inside the other or before it: there is no place between them to look at.
    if (c.rightAt < 0 || C < std::max(Ln, c.rightAt)) { v.why = "flank_inside_flank"; return v; }
    std::vector<int> carry(static_cast<size_t>(C) + 1, 0), lastCarry(static_cast<size_t>(C) + 1, -1);
    std::vector<int> fresh(static_cast<size_t>(C) + 1, 0);        // carriers that support no other join
    std::vector<int> own(static_cast<size_t>(C), 0), lastOwn(static_cast<size_t>(C), -1);
    std::vector<double> miss(static_cast<size_t>(C) + 1, 0);      // log chance that all carriers are strays
    std::vector<int> altBy(static_cast<size_t>(C) * 4, 0), lastAlt(static_cast<size_t>(C) * 4, -1);
    const double lStray = std::log(model.stray);
    int unfitFrag = -1, seenFrag = -1;
    std::vector<uint8_t> tied(static_cast<size_t>(reads.back().frag) + 1, 0);   // 1 left flank, 2 right flank, 4 one read over it all, 8 spent
    // Words of the fragments that fit nowhere, and how many of these fragments share one: strays differ
    // from each other, a second sequence behind the same flank repeats itself.
    std::unordered_map<Word, std::pair<int, int>, Mix> rivals;
    for (size_t i = 0; i < reads.size(); ++i) {
        const Laid& r = reads[i];
        const Fit& f = fits[i];
        const bool good = f.at != kNone && f.bad <= 2 + f.len / 33;
        const long len = static_cast<long>(r.s.size());
        const bool touches = f.at == kNone ? r.floating() : f.at < zr + kStep && f.at + len > zl - kStep;
        if (touches) {
            if (seenFrag != r.frag) { seenFrag = r.frag; ++v.informative; }
            if (!good) {
                if (unfitFrag != r.frag) { unfitFrag = r.frag; ++v.unfit; }
                words(r.s, kAnchor, false, [&](size_t, Word w) {
                    auto& n = rivals.emplace(w, std::make_pair(0, -1)).first->second;
                    if (n.second != r.frag) { n.second = r.frag; ++n.first; }
                });
            }
        }
        if (!good) continue;
        const long from = std::max<long>(0, f.at), to = std::min<long>(C, f.at + len);
        for (long p = from; p < to; ++p) {
            const size_t x = static_cast<size_t>(p);
            const int b = codeAny(r.s[static_cast<size_t>(p - f.at)]);
            if (b < 0) continue;
            const bool sure = code(r.s[static_cast<size_t>(p - f.at)]) >= 0;
            if (!sure && "ACGT"[b] != c.s[x]) continue;
            if ("ACGT"[b] == c.s[x]) { if (lastOwn[x] != r.frag) { lastOwn[x] = r.frag; ++own[x]; } }
            else if (lastAlt[4 * x + static_cast<size_t>(b)] != r.frag) { lastAlt[4 * x + static_cast<size_t>(b)] = r.frag; ++altBy[4 * x + static_cast<size_t>(b)]; }
        }
        tied[static_cast<size_t>(r.frag)] |= static_cast<uint8_t>((r.atLeft != kNone ? 1 : 0) | (r.atRight != kNone ? 2 : 0) |
                                                                  (f.at <= zl - kStep && f.at + len >= zr + kStep ? 4 : 0));
        bool carries = false;
        for (long p = from + kStep; p <= to - kStep; ++p) {
            const size_t x = static_cast<size_t>(p);
            if (lastCarry[x] != r.frag) { lastCarry[x] = r.frag; ++carry[x]; miss[x] += lStray; fresh[x] += !r.spent; }
            carries = carries || (p >= zl && p <= zr);
        }
        if (r.spent) tied[static_cast<size_t>(r.frag)] |= 8;
        else if (carries && (v.support.empty() || v.support.back() != r.origin)) v.support.push_back(r.origin);
    }
    int linkedFresh = 0;
    for (uint8_t t : tied) { v.linked += (t & 3) == 3; v.across += (t & 4) != 0; linkedFresh += (t & 11) == 3; }
    v.carried = v.fresh = 1 << 30;
    v.unseen = 0;
    for (long p = zl; p <= zr; ++p) {
        const size_t x = static_cast<size_t>(p);
        v.carried = std::min(v.carried, carry[x]);
        v.fresh = std::min(v.fresh, fresh[x]);
        v.unseen = std::max(v.unseen, carry[x] == 0 ? 1.0 : std::exp(miss[x]));
    }
    words(c.s, kAnchor, false, [&](size_t, Word w) { rivals.erase(w); });
    for (const auto& x : rivals) v.rival = std::max(v.rival, x.second.first);
    v.second = v.rival == 0 ? 0 : secondRisk(v.rival, v.informative - v.unfit, v.rival == 1 ? model.stray : model.stray / 2, kSecond);
    for (long p = std::max<long>(0, zl - kTip); p < std::min<long>(C, zr + kTip); ++p) {
        const size_t x = static_cast<size_t>(p);
        for (size_t b = 0; b < 4; ++b) {
            const int a = altBy[4 * x + b];
            if (a == 0) continue;
            v.contrary = std::max(v.contrary, a);
            doubt[x] += secondRisk(a, own[x], model.error / 3 + model.stray / 10, kSecond);
        }
    }
    v.foreign = kForeign / (kForeign + std::exp(-scorer.flanks(c)));
    v.risk = std::min(1.0, v.other + v.second + v.unseen + v.foreign);

    // ---- the closure: what changes between the flanks
    long keepL = 0, keepR = 0;
    while (keepL < std::min(Ln, C) && c.s[static_cast<size_t>(keepL)] == site.left[static_cast<size_t>(keepL)]) ++keepL;
    while (keepR < std::min(Rn, C) && c.s[static_cast<size_t>(C - 1 - keepR)] == site.right[static_cast<size_t>(Rn - 1 - keepR)]) ++keepR;
    if (keepL + keepR > C) keepR = C - keepL;       // an overlap is written once, with the left flank
    v.dropLeft = static_cast<int>(Ln - keepL);
    v.dropRight = static_cast<int>(Rn - keepR);
    v.fill = c.s.substr(static_cast<size_t>(keepL), static_cast<size_t>(C - keepL - keepR));
    v.weak.assign(v.fill.size(), 0);
    for (size_t x = static_cast<size_t>(std::min(keepL, zl)); x < static_cast<size_t>(std::max(C - keepR, zr)); ++x) v.wrongBases += std::min(1.0, doubt[x]);
    for (size_t i = 0; i < v.fill.size(); ++i) {
        const size_t x = static_cast<size_t>(keepL) + i;
        v.weak[i] = own[x] < 2 || doubt[x] > kMaxRisk;
    }
    v.close = v.risk <= kMaxRisk && v.wrongBases <= 0.5;
    // The risk above knows strays, not a molecule that lost a stretch: a single one looks like a perfect bridge.
    // And reads that meet between the flanks do not say that these two flanks belong together: at least one
    // fragment must be tied to both.
    const char* alone = !v.close ? nullptr : v.carried < kMolecules ? "one_fragment" : v.linked == 0 ? "flanks_not_linked"
                      : v.fresh < kMolecules || linkedFresh == 0 ? "fragment_spent" : nullptr;
    if (alone) v.close = false;
    v.why = alone ? alone : v.close ? "own_fragments" : v.carried == 0 ? "not_carried" : v.other > kMaxRisk ? "other_length" : v.second > kMaxRisk ? "second_sequence"
          : v.foreign > kMaxRisk ? "leaves_the_flanks" : v.unseen > kMaxRisk ? "thin" : v.risk > kMaxRisk ? "doubts_add_up" : "bases_open";
    return v;
}

}  // namespace

namespace {

// The assembly's own words, by their hashes: how often a word occurs in it.
struct Seen { uint64_t word; bool operator<(const Seen&) const { return false; } };
class Census : public WordTable<Seen> {
public:
    Census(const std::vector<std::string>& contigs, const std::vector<std::string>& more, int threads) {
        size_t total = 0;
        for (const auto* v : {&contigs, &more}) for (const std::string& s : *v) total += s.size();
        make(contigs.size() + more.size(), total, threads, [&](size_t i, const auto& take) {
            each(i < contigs.size() ? contigs[i] : more[i - contigs.size()], [&](size_t, uint64_t h) { take(Seen{h}); }); });
    }
    template <class Fn> static void each(const std::string& s, Fn&& fn) {
        Kmer fwd = 0, back = 0;
        int valid = 0;
        for (size_t p = 0; p < s.size(); ++p) {
            const int c = code(s[p]);
            if (c < 0) { valid = 0; continue; }
            fwd = pushBack(fwd, c, kAnchor);
            back = pushFrontRc(back, c, kAnchor);
            if (++valid >= kAnchor) fn(p + 1 - static_cast<size_t>(kAnchor), kmerHash(fwd < back ? fwd : back));
        }
    }
    size_t count(uint64_t h) const {
        const auto r = find(h);
        return static_cast<size_t>(r.second - r.first);
    }
};

// Places inside the scaffolds where the sequence next to a gap would occur elsewhere too: the test on
// single-copy sequence says nothing about these. Spread evenly, `n` at most.
std::vector<std::pair<uint32_t, uint32_t>> repeatPlaces(const std::vector<std::string>& contigs, const Census& census, size_t n, int threads) {
    std::vector<std::pair<uint32_t, uint32_t>> all, out;
    const size_t room = kFlankMax + static_cast<size_t>(kControlGap);
    std::vector<std::vector<uint32_t>> found(contigs.size());
    parallel(contigs.size(), threads, [&](size_t c) {
        const std::string& s = contigs[c];
        if (s.size() < 2 * room) return;
        std::vector<uint8_t> many(s.size(), 0);
        Census::each(s, [&](size_t p, uint64_t h) { many[p] = census.count(h) > 1; });
        std::vector<uint32_t> gap(s.size() + 1, 0);       // Ns so far
        for (size_t p = 0; p < s.size(); ++p) gap[p + 1] = gap[p] + (code(s[p]) < 0);
        for (size_t p = room; p + room < s.size(); ++p)
            if (many[p] && !many[p - 1] && gap[p + room] == gap[p - room]) { found[c].push_back(static_cast<uint32_t>(p)); p += 200; }
            else if (many[p - 1] && !many[p] && gap[p + room] == gap[p - room]) { found[c].push_back(static_cast<uint32_t>(p)); p += 200; }
    });
    for (uint32_t c = 0; c < contigs.size(); ++c) for (const uint32_t p : found[c]) all.emplace_back(c, p);
    if (all.size() <= n) return all;
    for (size_t i = 0; i < n; ++i) out.push_back(all[i * all.size() / n]);
    return out;
}

// Masked bases are the corrector's doubt, not the sequencer's: they are kept in lower case.
std::string readText(const SequenceStore& reads, size_t r) {
    std::string s(reads.length(r), 'N');
    for (uint32_t p = 0; p < s.size(); ++p) {
        const char c = "ACGT"[reads.rawBaseAt(r, p) & 3];
        s[p] = reads.baseAt(r, p) < 0 ? static_cast<char>(c + 32) : c;
    }
    return s;
}

}  // namespace

bool atRepeat(const Site& site) {
    auto many = [](const std::vector<uint8_t>& once, bool left) {
        const size_t k = static_cast<size_t>(kAnchor), n = once.size() >= k ? once.size() - k + 1 : 0;
        for (size_t i = 0; i < std::min(n, static_cast<size_t>(kInside)); ++i)
            if (!once[left ? n - 1 - i : i]) return true;
        return false;
    };
    return many(site.leftOnce, true) || many(site.rightOnce, false);
}

void learn(const std::vector<Site>& sites, size_t first, const std::vector<std::string>& known, size_t plain, const Insert& insert,
           int threads, Learned& learned, const Loader& load) {
    auto siteAt = [&](size_t i) { Site t = sites[first + i]; if (load) t.fragments = load(first + i); return t; };
    learned.model.insert = measureInsert(sites, first, known, plain, insert, load, threads);
    learned.controls = static_cast<int>(known.size());
    // Errors and strays: every fragment of a single-copy window laid on the window itself. The priors
    // (the model's own values) weigh as much as 50 fragments and 5000 bases.
    struct Seen { long bases = 0, bad = 0; int fragments = 0, unfit = 0; };
    std::vector<Seen> seen(plain);
    const Model prior = learned.model;
    parallel(plain, threads, [&](size_t i) {
        const Site t = siteAt(i);
        const std::vector<Laid> reads = locusReads(t);
        const Scorer scorer(t, prior, reads);
        Candidate c;
        c.s = known[i];
        c.rightAt = static_cast<long>(c.s.size()) - static_cast<long>(t.right.size());
        std::vector<Fit> fits;
        scorer.lay(c, fits);
        int frag = -1, bad = -1;
        for (size_t r = 0; r < reads.size(); ++r) {
            const Fit& f = fits[r];
            if (!reads[r].floating() && !(f.at < c.rightAt + kStep && f.at + static_cast<long>(reads[r].s.size()) > c.rightAt - kStep)) continue;
            if (frag != reads[r].frag) { frag = reads[r].frag; ++seen[i].fragments; }
            if (f.at == kNone || f.bad > 2 + f.len / 33) { if (bad != reads[r].frag) { bad = reads[r].frag; ++seen[i].unfit; } }
            else { seen[i].bases += f.len; seen[i].bad += f.bad; }
        }
    });
    double bases = 5000, bad = 5000 * prior.error, fragments = 50, unfit = 50 * prior.stray;
    for (const Seen& x : seen) { bases += static_cast<double>(x.bases); bad += static_cast<double>(x.bad); fragments += x.fragments; unfit += x.unfit; }
    learned.model.error = std::max(1e-4, bad / bases);
    learned.model.stray = std::min(0.3, std::max(1e-3, unfit / fragments));
    // The whole decision on the known gaps: with all their fragments, with as few as a dropout leaves, and
    // (single-copy windows with bases between the flanks) without the reads over it: nothing shows
    // what lies there, so it must stay open.
    struct Try { bool tried = false, closed = false, wrong = false, bases = false, repeat = false; int carried = 0; };
    std::vector<Try> tries(known.size() * 3);
    parallel(tries.size(), threads, [&](size_t j) {
        const size_t i = j / 3, kind = j % 3;
        const long gap = static_cast<long>(known[i].size()) - static_cast<long>(sites[first + i].left.size() + sites[first + i].right.size());
        if (kind == 2 && (i >= plain || gap <= 0)) return;
        Site t = siteAt(i);
        Try& y = tries[j];
        y.tried = true;
        y.repeat = atRepeat(t);
        if (kind == 1) {
            // Thinned to about 1.5 reads over every base of the gap, by a fixed rule of the place in the list.
            size_t reach = 0;
            for (const Fragment& f : t.fragments) reach += f.a.size() + f.b.size();
            const double depth = static_cast<double>(reach) / static_cast<double>(t.left.size() + t.right.size() + 1);
            const double keep = std::min(1.0, (2.0 + static_cast<double>(i % 5)) / std::max(1.0, depth));
            std::vector<Fragment> some;
            uint64_t h = 1469598103934665603ull + i;
            for (Fragment& f : t.fragments) {
                h = mix64(h + 0x9E3779B97F4A7C15ull);
                if (static_cast<double>(h >> 11) * 0x1.0p-53 < keep) some.push_back(std::move(f));
            }
            t.fragments = std::move(some);
        } else if (kind == 2) {
            // Out goes every fragment with a read that holds a word over any base of the gap.
            constexpr int kOver = 17;
            const size_t at = t.left.size();
            const std::string over = known[i].substr(at + 1 - static_cast<size_t>(kOver), static_cast<size_t>(gap) + 2 * static_cast<size_t>(kOver) - 2);
            std::unordered_set<Word, Mix> bad;
            words(over, kOver, false, [&](size_t, Word w) { bad.insert(w); });
            words(rc(over), kOver, false, [&](size_t, Word w) { bad.insert(w); });
            auto holds = [&](const std::string& r) { bool hit = false; words(r, kOver, true, [&](size_t, Word w) { hit = hit || bad.count(w) != 0; }); return hit; };
            t.fragments.erase(std::remove_if(t.fragments.begin(), t.fragments.end(), [&](const Fragment& f) { return holds(f.a) || holds(f.b); }), t.fragments.end());
        }
        const Verdict v = solve(t, learned.model);
        y.carried = v.carried;
        if (!v.close) return;
        y.closed = true;
        const std::string got = t.left.substr(0, t.left.size() - static_cast<size_t>(v.dropLeft)) + v.fill + t.right.substr(static_cast<size_t>(v.dropRight));
        if (got == known[i]) return;
        if (got.size() != known[i].size()) { y.wrong = true; return; }
        // The right length: a wrong base counts when it is not marked.
        const size_t from = t.left.size() - static_cast<size_t>(v.dropLeft);
        for (size_t p = 0; p < got.size(); ++p)
            if (got[p] != known[i][p] && !(p >= from && p - from < v.weak.size() && v.weak[p - from])) y.bases = true;
    });
    // Where thin ends and full depth begins in this library: the number of carrying fragments that tells the
    // closures of the two kinds apart best.
    {
        std::vector<int> full, few;
        for (size_t j = 0; j < tries.size(); ++j) if (tries[j].closed && j % 3 != 2) (j % 3 ? few : full).push_back(tries[j].carried);
        ::steady::sort(full.begin(), full.end());
        ::steady::sort(few.begin(), few.end());
        long best = -1;
        for (int c : few) {
            const long good = (std::upper_bound(few.begin(), few.end(), c) - few.begin()) + (full.end() - std::upper_bound(full.begin(), full.end(), c));
            if (good > best) { best = good; learned.thin = c; }
        }
    }
    int part[2][2][3] = {};                    // [at a repeat][thinned], for the log
    for (size_t i = 0; i < known.size(); ++i) {
        bool in[2][2] = {}, err[2][2] = {};    // a window counts once in a class
        for (size_t kind = 0; kind < 2; ++kind) {
            const Try& y = tries[3 * i + kind];
            int* p = part[i >= plain][kind];
            p[0] += y.closed;
            p[1] += y.wrong;
            p[2] += y.bases;
            if (!y.closed) continue;
            in[y.carried <= learned.thin][y.repeat] = true;
            if (y.wrong || y.bases) err[y.carried <= learned.thin][y.repeat] = true;
        }
        for (int d = 0; d < 2; ++d) for (int r = 0; r < 2; ++r) { learned.closed[d][r] += in[d][r]; learned.erred[d][r] += err[d][r]; }
        learned.holes += tries[3 * i + 2].tried;
        learned.holesClosed += tries[3 * i + 2].closed && (tries[3 * i + 2].wrong || tries[3 * i + 2].bases);
    }
    // As sure as the rule asks: an error rate of at most 1/101 (Jeffreys' prior), which takes 50 known gaps without
    // an error. Thin and full depth never speak for each other. A class with fewer known gaps of its own starts
    // from the common rate of its depth, at the weight of those 50.
    const bool holesOk = (learned.holesClosed + 0.5) / (learned.holes + 1.0) <= kMaxRisk;
    for (int d = 0; d < 2; ++d) {
        const int n = learned.closed[d][0] + learned.closed[d][1], bad = learned.erred[d][0] + learned.erred[d][1];
        const double rate = (bad + 0.5) / (n + 1.0);
        constexpr double kOwn = 0.5 / kMaxRisk;
        for (int r = 0; r < 2; ++r) {
            const double c = learned.closed[d][r], e = learned.erred[d][r];
            const double own = c + 1 >= kOwn ? (e + 0.5) / (c + 1) : (e + kOwn * rate) / (c + kOwn);
            learned.pass[d][r] = holesOk && n + 1 >= kOwn && own <= kMaxRisk;
            learned.trusted = learned.trusted || learned.pass[d][r];
        }
        learned.judged += n;
        learned.wrong += bad;
    }
    learned.right = learned.judged - learned.wrong;
    char line[700];
    std::snprintf(line, sizeof line, "error=%.5f stray=%.4f insert=%.0f+-%.0f controls=%zu+%zu single_copy=%d/%d/%d thinned=%d/%d/%d at_repeats=%d/%d/%d "
                  "thinned=%d/%d/%d (closed/wrong length/wrong bases) thin_up_to=%d class_full=%d/%d:%d class_full_repeat=%d/%d:%d class_thin=%d/%d:%d "
                  "class_thin_repeat=%d/%d:%d (closed/wrong:used) no_reads_over_the_gap=%d/%d (tried/closed) trusted=%d", learned.model.error,
                  learned.model.stray, learned.model.insert.mean, learned.model.insert.sd,
                  plain, known.size() - plain, part[0][0][0], part[0][0][1], part[0][0][2], part[0][1][0], part[0][1][1], part[0][1][2],
                  part[1][0][0], part[1][0][1], part[1][0][2], part[1][1][0], part[1][1][1], part[1][1][2], learned.thin,
                  learned.closed[0][0], learned.erred[0][0], learned.pass[0][0] ? 1 : 0, learned.closed[0][1], learned.erred[0][1], learned.pass[0][1] ? 1 : 0,
                  learned.closed[1][0], learned.erred[1][0], learned.pass[1][0] ? 1 : 0, learned.closed[1][1], learned.erred[1][1], learned.pass[1][1] ? 1 : 0,
                  learned.holes, learned.holesClosed, learned.trusted ? 1 : 0);
    learned.line = line;
}

std::vector<Outcome> run(const std::vector<std::string>& contigs, const SequenceStore& reads, const std::vector<Place>& places,
                         const std::vector<std::string>& controls, const Insert& insert, int threads, Learned& learned,
                         const std::set<uint64_t>* spent) {
    std::vector<Site> sites;
    for (const Place& g : places) {
        const std::string& s = contigs[g.contig];
        Site t;
        size_t lb = g.start, re = static_cast<size_t>(g.start) + g.len;
        const size_t end = re;
        while (lb > 0 && s[lb - 1] != 'N' && g.start - lb < kFlankMax) --lb;
        while (re < s.size() && s[re] != 'N' && re - end < kFlankMax) ++re;
        t.left = s.substr(lb, g.start - lb) + g.knownLeft;
        t.right = g.knownRight + s.substr(end, re - end);
        t.expected = static_cast<int>(g.len) - static_cast<int>(g.knownLeft.size() + g.knownRight.size());
        sites.push_back(std::move(t));
    }
    // ---- controls: gaps cut into sequence that is known, single-copy windows and places at repeats
    std::vector<std::string> aside;
    for (const Place& g : places) {        // the bases left out next to a gap are part of the assembly
        const std::string& s = contigs[g.contig];
        const size_t k1 = static_cast<size_t>(kAnchor) - 1, l = std::min<size_t>(g.start, k1);
        if (!g.knownLeft.empty()) aside.push_back(s.substr(g.start - l, l) + g.knownLeft);
        if (!g.knownRight.empty()) aside.push_back(g.knownRight + s.substr(static_cast<size_t>(g.start) + g.len, k1));
    }
    auto census = std::make_unique<Census>(contigs, aside, threads);
    std::vector<std::string> known(controls);
    const size_t nPlain = known.size();
    for (const auto& p : repeatPlaces(contigs, *census, kControls, threads)) {
        const size_t room = kFlankMax + static_cast<size_t>(kControlGap) / 2;
        known.push_back(contigs[p.first].substr(p.second - room, 2 * room));
    }
    constexpr int kGaps[6] = {-90, 7, 60, -25, 130, 200};
    for (size_t i = 0; i < known.size(); ++i) {
        const std::string& w = known[i];
        const int gap = kGaps[i % 6];
        Site t;
        const size_t a = (w.size() - static_cast<size_t>(std::max(0, gap))) / 2;
        t.left = w.substr(0, a);
        t.right = w.substr(static_cast<size_t>(static_cast<long>(a) + gap));
        t.expected = gap;
        sites.push_back(std::move(t));
    }
    // ---- which flank words occur once in the assembly
    std::vector<std::vector<uint64_t>> onceWords(sites.size());
    parallel(sites.size(), threads, [&](size_t i) {
        Site& t = sites[i];
        auto note = [&](const std::string& s, std::vector<uint8_t>& once) {
            once.assign(s.size(), 0);
            Census::each(s, [&](size_t p, uint64_t h) { if (census->count(h) == 1) { once[p] = 1; onceWords[i].push_back(h); } });
        };
        note(t.left, t.leftOnce);
        note(t.right, t.rightOnce);
    });
    census.reset();
    struct Here { uint64_t word; uint32_t site; bool operator<(const Here& o) const { return site < o.site; } };
    WordTable<Here> where;
    {
        size_t total = 0;
        for (const auto& v : onceWords) total += v.size();
        where.make(sites.size(), total, threads, [&](size_t i, const auto& take) { for (const uint64_t h : onceWords[i]) take(Here{h, static_cast<uint32_t>(i)}); });
        std::vector<std::vector<uint64_t>>().swap(onceWords);
    }
    // ---- the fragments of every site: their numbers only, the reads are written out where a site is worked on
    std::vector<std::vector<uint32_t>> fragmentsOf(sites.size());      // the first read of a pair
    {
        const size_t T = static_cast<size_t>(std::max(1, threads));
        std::vector<std::vector<std::pair<uint32_t, uint32_t>>> got(T);
        parallel(T, threads, [&](size_t t) {
            std::vector<uint64_t> words;
            for (size_t r = t; r < reads.size(); r += T) {
                uint32_t last = UINT32_MAX;
                words.clear();
                forEachKmerRaw(reads, r, kAnchor, [&](const Kmer& w, uint32_t) { words.push_back(kmerHash(w)); });
                for (int stage = 0; stage < 2; ++stage) for (const uint64_t w : words) where.ahead(w, stage);
                for (const uint64_t w : words) {
                    for (auto [x, end] = where.find(w); x != end; ++x)
                        if (x->site != last) { last = x->site; got[t].emplace_back(last, static_cast<uint32_t>(reads.hasMate(r) ? r & ~static_cast<size_t>(1) : r)); }
                }
            }
        });
        for (auto& v : got) { for (const auto& [site, r] : v) fragmentsOf[site].push_back(r); std::vector<std::pair<uint32_t, uint32_t>>().swap(v); }
        parallel(sites.size(), threads, [&](size_t i) {
            std::vector<uint32_t>& v = fragmentsOf[i];
            ::steady::sort(v.begin(), v.end());
            v.erase(std::unique(v.begin(), v.end()), v.end());
        });
    }
    // Pair ids as in dropout_bridge.cpp. The known gaps are hidden places, not joins: nothing is spent there.
    std::set<uint64_t> ledger;
    if (spent) ledger = *spent;
    const size_t paired = reads.pairedReads();
    auto idOf = [&](uint32_t r) { return r < paired ? static_cast<uint64_t>(r >> 1) : static_cast<uint64_t>(paired / 2 + (r - paired)); };
    const Loader load = [&](size_t site) {
        std::vector<Fragment> v;
        for (const uint32_t r : fragmentsOf[site]) {
            Fragment f;
            f.a = readText(reads, r);
            if (reads.hasMate(r)) f.b = readText(reads, r + 1);
            f.spent = site < places.size() && ledger.count(idOf(r)) != 0;
            v.push_back(std::move(f));
        }
        return v;
    };
    learn(sites, places.size(), known, nPlain, insert, threads, learned, load);
    std::vector<Outcome> out(places.size());
    auto decide = [&](size_t i) {
        Site t = sites[i];
        t.fragments = load(i);
        Verdict& v = out[i].v;
        v = solve(t, learned.model);
        if (v.close && !learned.uses(v, t)) { v.close = false; v.why = "library_test_failed"; }
    };
    parallel(places.size(), threads, decide);
    // One fragment supports one join: in order, a closure whose fragments closed an earlier gap is judged again without them.
    for (size_t i = 0; spent && i < places.size(); ++i) {
        auto ids = [&]() {
            std::vector<uint64_t> v;
            for (uint32_t x : out[i].v.support) v.push_back(idOf(fragmentsOf[i][x]));
            return v;
        };
        if (!out[i].v.close) continue;
        std::vector<uint64_t> mine = ids();
        if (std::any_of(mine.begin(), mine.end(), [&](uint64_t x) { return ledger.count(x) != 0; })) {
            decide(i);
            if (!out[i].v.close) continue;
            mine = ids();
        }
        ledger.insert(mine.begin(), mine.end());
    }
    for (size_t i = 0; i < places.size(); ++i) {
        const Place& g = places[i];
        Outcome& o = out[i];
        if (!o.v.close) continue;
        const size_t kl = g.knownLeft.size(), kr = g.knownRight.size();
        const size_t dl = static_cast<size_t>(o.v.dropLeft), dr = static_cast<size_t>(o.v.dropRight);
        const std::string pre = dl < kl ? g.knownLeft.substr(0, kl - dl) : "", post = dr < kr ? g.knownRight.substr(dr) : "";
        const uint32_t cutL = static_cast<uint32_t>(dl > kl ? dl - kl : 0), cutR = static_cast<uint32_t>(dr > kr ? dr - kr : 0);
        o.repStart = g.start - cutL;
        o.repLen = g.len + cutL + cutR;
        o.bases = pre + o.v.fill + post;
        o.weak.assign(pre.size(), 0);
        o.weak.insert(o.weak.end(), o.v.weak.begin(), o.v.weak.end());
        o.weak.resize(o.bases.size(), 0);
    }
    return out;
}

}  // namespace gapcopy
}  // namespace ts
