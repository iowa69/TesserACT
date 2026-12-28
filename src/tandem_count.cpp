#include "tandem_count.h"
#include "worker_pool.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <thread>
#include <unordered_map>

#include "graph.h"
#include "seqio.h"
#include "steady_sort.h"

namespace ts {
namespace tandem {
namespace {

// The tables of one layout: log f, and Z(core) = sum over a in [seed, maxA], e in [seed, maxE] of f(a + core + e).
class Layout {
public:
    explicit Layout(const PairSpan& s) : s_(s), logf_(s.length->size()) {
        const std::vector<double>& f = *s.length;
        for (size_t x = 0; x < f.size(); ++x) logf_[x] = std::log(f[x]);
        background_ = *std::min_element(f.begin(), f.end());
        const int na = s.maxA - kSpanSeed + 1, ne = s.maxE - kSpanSeed + 1;
        if (na > 0 && ne > 0) {
            ways_.assign(static_cast<size_t>(na + ne - 1), 0.0);
            for (int i = 0; i < na + ne - 1; ++i)
                ways_[static_cast<size_t>(i)] = std::min({i + 1, na, ne, na + ne - 1 - i});
        }
        z1_ = z(s.repeat + s.period);
    }
    // Beyond the reach both terms use the background density: no count gains by pushing fragments out of the table.
    double logLength(int x) const { return x >= 0 && x < static_cast<int>(logf_.size()) ? logf_[static_cast<size_t>(x)] : std::log(background_); }
    double z(int core) const {
        const std::vector<double>& f = *s_.length;
        double sum = 0;
        for (size_t i = 0; i < ways_.size(); ++i) {
            const size_t x = static_cast<size_t>(std::max(0, core)) + 2 * static_cast<size_t>(kSpanSeed) + i;
            sum += ways_[i] * (x < f.size() ? f[x] : background_);
        }
        return sum;
    }
    // The part of log L that depends on the count: C pairs seen, Z(core) of them possible.
    double countTerm(double zCore, size_t C) const {
        return -(s_.shape + static_cast<double>(C)) * std::log(s_.shape / std::max(s_.mean, 1e-9) + zCore / std::max(z1_, 1e-300));
    }
    double lengths(const std::vector<std::array<int, 2>>& ae, int core) const {
        double sum = 0;
        for (const auto& p : ae) sum += logLength(p[0] + core + p[1]);
        return sum;
    }
    double z1() const { return z1_; }

private:
    const PairSpan& s_;
    std::vector<double> logf_, ways_;
    double z1_ = 0, background_ = 0;
};

constexpr int kFreeStep = 20;   // spacing of the free core lengths; far below the spread of any library

std::vector<double> freeZ(const Layout& y) {
    std::vector<double> z;
    for (int core = 0; core + 2 * kSpanSeed <= kSpanReach; core += kFreeStep) z.push_back(y.z(core));
    return z;
}
double freeGain(const Layout& y, const std::vector<double>& z, const std::vector<std::array<int, 2>>& ae, int core) {
    const double own = y.lengths(ae, core) + y.countTerm(y.z(core), ae.size());
    double best = own;
    for (size_t i = 0; i < z.size(); ++i)
        best = std::max(best, y.lengths(ae, static_cast<int>(i) * kFreeStep) + y.countTerm(z[i], ae.size()));
    return best - own;
}
// log odds of core `to` over core `from` without the one fragment that favours `to` most.
double gainWithoutLoudest(const Layout& y, const std::vector<std::array<int, 2>>& ae, int from, int to) {
    if (ae.empty()) return y.countTerm(y.z(to), 0) - y.countTerm(y.z(from), 0);
    double sum = 0, loudest = 0;
    for (const auto& p : ae) {
        const double d = y.logLength(p[0] + to + p[1]) - y.logLength(p[0] + from + p[1]);
        sum += d;
        loudest = std::max(loudest, d);
    }
    const size_t C = ae.size() - (loudest > 0 ? 1 : 0);
    return sum - loudest + y.countTerm(y.z(to), C) - y.countTerm(y.z(from), C);
}

// The largest log odds of a free core over `core`, each without the fragment that favours the free one most.
double freeGainWithoutLoudest(const Layout& y, const std::vector<std::array<int, 2>>& ae, int core) {
    double best = 0;
    if (ae.size() >= 2)
        for (int to = 0; to + 2 * kSpanSeed <= kSpanReach; to += kFreeStep) best = std::max(best, gainWithoutLoudest(y, ae, core, to));
    return best;
}

}  // namespace

std::vector<double> pairLogLikelihood(const PairSpan& s, int maxCopies) {
    std::vector<double> out(static_cast<size_t>(maxCopies) + 1, 0.0);
    if (!s.have || !s.length) return out;
    const Layout y(s);
    for (int n = 0; n <= maxCopies; ++n) {
        const int core = s.repeat + n * s.period;
        out[static_cast<size_t>(n)] = y.lengths(s.ae, core) + y.countTerm(y.z(core), s.ae.size());
    }
    return out;
}

std::vector<double> pairOddsWithoutLoudest(const PairSpan& s, int best, int maxCopies, int shift) {
    std::vector<double> out(static_cast<size_t>(maxCopies) + 1, 0.0);
    if (!s.have || !s.length) return out;
    const Layout y(s);
    const int to = s.repeat + best * s.period - shift;
    for (int n = 0; n <= maxCopies; ++n) {
        const int from = s.repeat + n * s.period - shift;
        const double all = y.lengths(s.ae, to) + y.countTerm(y.z(to), s.ae.size()) - y.lengths(s.ae, from) - y.countTerm(y.z(from), s.ae.size());
        out[static_cast<size_t>(n)] = std::min(all, gainWithoutLoudest(y, s.ae, from, to));
    }
    return out;
}

double pairFreeGain(const PairSpan& s, int core) {
    if (!s.have || !s.length) return 0;
    const Layout y(s);
    return freeGain(y, freeZ(y), s.ae, core);
}

double pairFreeGainWithoutLoudest(const PairSpan& s, int core) {
    if (!s.have || !s.length) return 0;
    return freeGainWithoutLoudest(Layout(s), s.ae, core);
}

std::vector<double> lengthDistribution(const std::vector<int>& lengths, double stray) {
    const size_t n = static_cast<size_t>(kSpanReach) + 1;
    std::vector<double> raw(n, 0.0), f(n, 0.0);
    double N = 0, mean = 0, var = 0;
    for (const int x : lengths) if (x > 0 && x < static_cast<int>(n)) { raw[static_cast<size_t>(x)] += 1; N += 1; mean += x; }
    if (N < 1) return {};
    mean /= N;
    for (size_t x = 0; x < n; ++x) var += raw[x] * (static_cast<double>(x) - mean) * (static_cast<double>(x) - mean) / N;
    // A box of the normal-reference half-width.
    const int h = std::max(1, static_cast<int>(std::lround(1.06 * std::sqrt(var) * std::pow(N, -0.2))));
    std::vector<double> sum(n + 1, 0.0);
    for (size_t x = 0; x < n; ++x) sum[x + 1] = sum[x] + raw[x];
    for (int x = 0; x < static_cast<int>(n); ++x) {
        const int lo = std::max(0, x - h), hi = std::min(static_cast<int>(n) - 1, x + h);
        f[static_cast<size_t>(x)] = (sum[static_cast<size_t>(hi) + 1] - sum[static_cast<size_t>(lo)]) / (hi - lo + 1);
    }
    double total = 0;
    for (const double v : f) total += v;
    const double eps = std::min(0.5, std::max(stray, 1.0 / (N + 1.0)));
    for (double& v : f) v = (1.0 - eps) * v / total + eps / static_cast<double>(n);
    return f;
}

double localShift(const std::vector<std::vector<std::array<int, 2>>>& joins, double alpha) {
    // Windows with the number, mean and variance of their fragment lengths; only starts that see every length.
    struct Window { double n, mean, var; };
    std::vector<Window> w;
    double all = 0, mean = 0;
    for (const auto& j : joins) {
        double n = 0, sum = 0, sq = 0;
        for (const auto& p : j) {
            const double x = p[1] - p[0];
            if (p[0] >= kSpanReach || x > kSpanReach) continue;
            n += 1; sum += x; sq += x * x;
        }
        if (n < 2) continue;
        w.push_back({n, sum / n, (sq - sum * sum / n) / (n - 1)});
        all += n;
        mean += sum;
    }
    if (w.size() < 2) return 0;
    mean /= all;
    // Method of moments (DerSimonian and Laird) with the pooled variance of a single length.
    double pooled = 0, q = 0, squares = 0;
    for (const Window& x : w) { pooled += (x.n - 1) * x.var; squares += x.n * x.n; }
    pooled /= all - static_cast<double>(w.size());
    for (const Window& x : w) q += x.n * (x.mean - mean) * (x.mean - mean);
    const double excess = q - pooled * static_cast<double>(w.size() - 1), scale = all - squares / all;
    if (!(excess > 0) || !(scale > 0)) return 0;
    // The two-sided normal quantile of alpha, by bisection of erfc.
    double lo = 0, hi = 40;
    for (int i = 0; i < 100; ++i) { const double z = 0.5 * (lo + hi); (std::erfc(z / std::sqrt(2.0)) > alpha ? lo : hi) = z; }
    return lo * std::sqrt(excess / scale);
}

void calibrateSpan(const SpanLibrary& lib, double scale, double alpha, int minJoins, PairSpan& s) {
    s.have = false;
    s.length = lib.length;
    const int core = s.repeat + s.period;
    if (!lib.length || lib.length->empty() || core + 2 * kSpanSeed >= kSpanReach || s.maxA < kSpanSeed || s.maxE < kSpanSeed) return;
    if (lib.beyond > 0.5 * alpha) return;
    s.shift = static_cast<int>(std::lround(lib.shift));
    // The hidden joins: core(1) bases in the middle of each window.
    std::vector<std::vector<std::array<int, 2>>> joins;
    std::vector<double> counts;
    for (size_t j = 0; j < lib.joins.size(); ++j) {
        const int from = kSpanReach - core / 2, to = from + core;
        std::vector<std::array<int, 2>> ae;
        for (const auto& p : lib.joins[j]) {
            const int a = from - p[0], e = p[1] - to;
            if (a >= kSpanSeed && e >= kSpanSeed && a <= s.maxA && e <= s.maxE) ae.push_back({a, e});
        }
        counts.push_back(static_cast<double>(ae.size()) / (lib.depth[j] > 0 ? lib.depth[j] : 1.0));
        joins.push_back(std::move(ae));
    }
    s.joins = static_cast<int>(joins.size());
    if (s.joins < std::max(2, minJoins)) return;
    double mean = 0, var = 0;
    for (const double c : counts) mean += c;
    mean /= static_cast<double>(counts.size());
    for (const double c : counts) var += (c - mean) * (c - mean);
    var /= static_cast<double>(counts.size() - 1);
    mean = std::max(mean, 0.5 / (static_cast<double>(counts.size()) + 1.0));
    s.shape = var > mean ? mean * mean / (var - mean) : kMaxRateShape;
    s.shape = std::min(kMaxRateShape, std::max(kMinRateShape, s.shape));
    s.mean = mean;
    const Layout y(s);
    if (!(y.z1() > 0)) return;
    const std::vector<double> z = freeZ(y);
    std::vector<double> wrong;
    s.freeGain.clear();
    s.freeGainWithoutLoudest.clear();
    for (size_t j = 0; j < joins.size(); ++j) {
        // A hidden join is judged at its own depth (Layout reads s.mean where it is used), the locus at `scale`.
        const auto& ae = joins[j];
        s.mean = mean * (lib.depth[j] > 0 ? lib.depth[j] : 1.0);
        wrong.push_back(std::max(gainWithoutLoudest(y, ae, core, core + s.period), gainWithoutLoudest(y, ae, core, core - s.period)));
        s.freeGain.push_back(freeGain(y, z, ae, core));
        s.freeGainWithoutLoudest.push_back(freeGainWithoutLoudest(y, ae, core));
    }
    ::steady::sort(s.freeGain.begin(), s.freeGain.end());
    ::steady::sort(s.freeGainWithoutLoudest.begin(), s.freeGainWithoutLoudest.end());
    ::steady::sort(wrong.begin(), wrong.end(), [](double a, double b) { return a > b; });
    const double worst = wrong[std::min(wrong.size() - 1, static_cast<size_t>(alpha * static_cast<double>(wrong.size())))];
    const double bar = std::log((1.0 - alpha) / alpha);
    s.weight = worst > bar ? bar / worst : 1.0;
    s.mean = mean * (scale > 0 ? scale : 1.0);
    s.have = true;
}

SpanLibrary collectSpans(const UnitigGraph& g, const SequenceStore& reads, const std::vector<Locus>& loci,
                         const std::vector<uint8_t>& singleCopy, double theta, int threads, std::vector<PairSpan>& spans) {
    SpanLibrary lib;
    spans.assign(loci.size(), PairSpan{});
    const int k = g.k(), ov = k - 1;
    if (loci.empty() || !reads.paired() || k < 2) return lib;
    lib.readLength = static_cast<double>(reads.totalBases()) / static_cast<double>(std::max<size_t>(1, reads.size()));

    // What is indexed: the inner part of every flank (its k - 1 bases at either end belong to a neighbour as
    // well), and the windows of the hidden joins. Positions are those of the oriented unitig, or of the window.
    struct Item { std::string seq; int from, to; };   // words that lie in [from, to)
    std::vector<Item> items;
    for (size_t i = 0; i < loci.size(); ++i) {
        const Locus& l = loci[i];
        for (const uint64_t x : {l.A, l.E}) {
            Item it;
            it.seq = g.oriented(static_cast<uint32_t>(x >> 1), static_cast<int>(x & 1));
            const int len = static_cast<int>(it.seq.size());
            it.from = ov;
            it.to = len - ov;
            if (x == l.A) it.from = std::max(it.from, len - ov - kSpanReach); else it.to = std::min(it.to, ov + kSpanReach);
            items.push_back(std::move(it));
        }
        PairSpan& s = spans[i];
        const int lenR = static_cast<int>(g.nodes[static_cast<uint32_t>(l.R >> 1)].seq.size());
        const int lenB = static_cast<int>(g.nodes[static_cast<uint32_t>(l.B >> 1)].seq.size());
        s.repeat = lenR;
        s.period = lenR + lenB - 2 * ov;
        auto reach = [&](const Item& it) {
            if (it.to - it.from < kSpanSeed) return 0;   // no word of its own: no mate can be placed here
            return std::min(kSpanReach, it.to - it.from - kSpanSeed + static_cast<int>(std::lround(lib.readLength)));
        };
        s.maxA = reach(items[2 * i]);
        s.maxE = reach(items[2 * i + 1]);
    }
    const size_t firstWindow = items.size(), W = 2 * static_cast<size_t>(kSpanReach);
    uint64_t live = 0;
    for (const Unitig& u : g.nodes) if (!u.deleted) live += u.seq.size();
    std::pair<uint32_t, uint32_t> last{0, 0};
    for (const auto& slot : controlSlots(g, singleCopy, W, kSpanJoins)) {
        // The slots come in order; one that overlaps the last would show the same fragments again.
        if (items.size() > firstWindow && slot.first == last.first && slot.second < last.second + W) continue;
        last = slot;
        items.push_back({g.nodes[slot.first].seq.substr(slot.second, W), 0, static_cast<int>(W)});
        lib.depth.push_back(theta > 0 ? g.nodes[slot.first].coverage / theta : 1.0);
    }
    const size_t nWindows = items.size() - firstWindow;
    lib.joins.assign(nWindows, {});
    if (nWindows == 0) return lib;

    // Words of the items, as spelled there; dropped when the graph holds the word, on either strand, more than once.
    struct Place { uint32_t item; int32_t pos; };
    struct Word { uint32_t seen = 0; std::vector<Place> at; };
    std::unordered_map<uint64_t, Word> index;   // key: the smaller of the word and its reverse complement
    const uint64_t mask = (uint64_t{1} << (2 * kSpanSeed)) - 1;
    auto eachWord = [&](size_t len, const auto& base, const auto& fn) {   // fn(position of the word, canonical, word is canonical)
        uint64_t f = 0, r = 0;
        int valid = 0;
        for (size_t i = 0; i < len; ++i) {
            const int c = base(i);
            if (c < 0) { valid = 0; continue; }
            f = ((f << 2) | static_cast<uint64_t>(c)) & mask;
            r = (r >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kSpanSeed - 1)));
            if (++valid >= kSpanSeed && !fn(static_cast<int>(i) + 1 - kSpanSeed, std::min(f, r), f <= r)) return;
        }
    };
    for (size_t i = 0; i < items.size(); ++i)
        eachWord(items[i].seq.size(), [&](size_t p) { return baseCode(items[i].seq[p]); }, [&](int p, uint64_t w, bool same) {
            // `pos` keeps the strand: ~p when the item spells the reverse complement of the key.
            if (p >= items[i].from && p + kSpanSeed <= items[i].to) index[w].at.push_back({static_cast<uint32_t>(i), same ? p : ~p});
            return true;
        });
    std::vector<uint64_t> bloom(size_t{1} << 18, 0);   // 2^24 bits: most reads touch no item
    auto bit = [&](uint64_t w) { return (w * 0x9E3779B97F4A7C15ULL) >> 40; };
    for (const auto& x : index) { const uint64_t b = bit(x.first); bloom[b >> 6] |= uint64_t{1} << (b & 63); }
    auto find = [&](uint64_t w) {
        const uint64_t b = bit(w);
        return (bloom[b >> 6] >> (b & 63)) & 1 ? index.find(w) : index.end();
    };
    for (const Unitig& u : g.nodes)
        if (!u.deleted)
            eachWord(u.seq.size(), [&](size_t p) { return baseCode(u.seq[p]); }, [&](int, uint64_t w, bool) {
                const auto it = find(w);
                if (it != index.end()) ++it->second.seen;
                return true;
            });
    for (auto it = index.begin(); it != index.end();) it = it->second.seen > 1 ? index.erase(it) : std::next(it);

    // Every read: where its outer end lies on each item it touches (the first word decides).
    struct Hit { uint32_t item; bool forward; int end; };
    const size_t nPairs = reads.pairCount(), T = static_cast<size_t>(std::max(1, threads));
    struct Local { std::vector<std::array<int, 3>> spans, joins; size_t placed = 0, stray = 0; };
    std::vector<Local> local(T);
    auto worker = [&](size_t t) {
        std::vector<Hit> h[2];
        auto scan = [&](size_t read, std::vector<Hit>& out) {
            out.clear();
            eachWord(reads.length(read), [&](size_t p) { return reads.baseAt(read, static_cast<uint32_t>(p)); }, [&](int p, uint64_t w, bool same) {
                const auto it = find(w);
                if (it == index.end()) return true;
                for (const Place& at : it->second.at) {
                    bool known = false;
                    for (const Hit& x : out) known = known || x.item == at.item;
                    if (known) continue;
                    const bool itemSame = at.pos >= 0;
                    const int q = itemSame ? at.pos : ~at.pos;
                    out.push_back(itemSame == same ? Hit{at.item, true, q - p} : Hit{at.item, false, q + kSpanSeed + p});
                }
                return true;
            });
        };
        for (size_t pair = nPairs * t / T; pair < nPairs * (t + 1) / T; ++pair) {
            scan(2 * pair, h[0]);
            if (h[0].empty()) continue;
            scan(2 * pair + 1, h[1]);
            for (int m = 0; m < 2; ++m)
                for (const Hit& x : h[m]) {
                    if (!x.forward) continue;
                    if (x.item < firstWindow) {   // entry flank forward, exit flank reverse
                        if (x.item % 2) continue;
                        for (const Hit& y : h[1 - m])
                            if (!y.forward && y.item == x.item + 1)
                                local[t].spans.push_back({static_cast<int>(x.item / 2), static_cast<int>(items[x.item].seq.size()) - ov - x.end, y.end - ov});
                        continue;
                    }
                    const int w = static_cast<int>(x.item - firstWindow);
                    bool here = false, elsewhere = false;
                    for (const Hit& y : h[1 - m]) {
                        if (y.item < firstWindow) continue;
                        if (y.item == x.item && !y.forward && y.end > x.end) { here = true; local[t].joins.push_back({w, x.end, y.end}); }
                        else elsewhere = true;
                    }
                    // From the first half of a window every mate within reach lies in the window.
                    if (x.end >= kSpanReach) continue;
                    if (here || elsewhere) ++local[t].placed;
                    if (!here && elsewhere) ++local[t].stray;
                }
        }
    };
    WorkerPool pool;
    for (size_t t = 0; t < T; ++t) pool.emplace_back(worker, t);
    for (auto& th : pool) th.join();

    // Copies of one molecule count once: distinct ends only. Sorted, so the threads leave no trace.
    std::vector<std::array<int, 3>> all, joins;
    size_t placed = 0, stray = 0;
    for (Local& l : local) {
        all.insert(all.end(), l.spans.begin(), l.spans.end());
        joins.insert(joins.end(), l.joins.begin(), l.joins.end());
        placed += l.placed;
        stray += l.stray;
    }
    for (auto* v : {&all, &joins}) { ::steady::sort(v->begin(), v->end()); v->erase(std::unique(v->begin(), v->end()), v->end()); }
    for (const auto& x : all) {
        PairSpan& s = spans[static_cast<size_t>(x[0])];
        if (x[1] >= kSpanSeed && x[2] >= kSpanSeed && x[1] <= s.maxA && x[2] <= s.maxE) s.ae.push_back({x[1], x[2]});
    }
    std::vector<int> lengths;
    double longer = 0;
    for (const auto& x : joins) {
        lib.joins[static_cast<size_t>(x[0])].push_back({x[1], x[2]});
        // Only fragments that start where every length up to the reach stays inside the window.
        const int len = x[2] - x[1];
        if (x[1] < kSpanReach && len <= kSpanReach) lengths.push_back(len);
        // A longer one is seen from the first 2 * kSpanReach - len starts only, and stands for those that are not.
        // The last eighth, where one fragment would stand for more than eight, is left out.
        if (x[1] < kSpanReach && len > kSpanReach && len <= 2 * kSpanReach - kSpanReach / 8)
            longer += static_cast<double>(kSpanReach) / static_cast<double>(2 * kSpanReach - len);
    }
    // A mate that belongs elsewhere is seen only when that place is indexed too.
    const double share = std::min(1.0, static_cast<double>(nWindows * W) / static_cast<double>(std::max<uint64_t>(1, live)));
    lib.stray = (static_cast<double>(stray) / share + 0.5) / (static_cast<double>(placed) + 1.0);
    lib.fragments = lengths.size();
    lib.beyond = longer / std::max(1.0, longer + static_cast<double>(lengths.size()));
    lib.shift = localShift(lib.joins, kAlpha);
    lib.length = std::make_shared<const std::vector<double>>(lengthDistribution(lengths, lib.stray));
    return lib;
}

}  // namespace tandem
}  // namespace ts
