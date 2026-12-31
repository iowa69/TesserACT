// See second_layer_trial.h.
#include "second_layer_trial.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>

#include "envflags.h"
#include "p2_kmer.h"
#include "rule_count.h"
#include "second_layer_say.h"
#include "steady_sort.h"

namespace ts {
namespace secondlayer {
namespace trial {

using endstate::code;
using endstate::Fragment;
using endstate::Hit;
using endstate::mix;
using endstate::State;
using std::string;
using std::vector;

const char* signName(int i) {
    static const char* const n[kSigns] = {"dirt", "twin", "region_dirt", "region_twin", "depth", "short", "misfit", "indirect", "weak", "letters_only"};
    return n[i];
}

namespace {

constexpr double kProven = 1 / (1 + oneplace::kLossRatio);   // what is wrong with less than this is written
const double kBar = std::log10(oneplace::kLossRatio);
constexpr int kWord = 23;                 // a read is placed by a word of this length (end_state.cpp): less of it on a contig is not seen
constexpr int kOpenGap = 10;              // N where a width is not known: fewer would be read as single unknown letters (the rule of the databases)
constexpr int kBin = endstate::kWindow;
constexpr uint64_t kRounds = 5;            // trials at most: only time stands against more
constexpr size_t kCuts = 20 * static_cast<size_t>(oneplace::kLossRatio);   // cuts of a trial: a rate of 1 in 100 is then seen 20 times

double median(vector<double> v) {
    if (v.empty()) return 0;
    std::nth_element(v.begin(), v.begin() + static_cast<long>(v.size() / 2), v.end());
    return v[v.size() / 2];
}
double sum10(double a, double b) {        // log10(10^a + 10^b)
    if (a < b) std::swap(a, b);
    return a + std::log10(1 + std::pow(10.0, b - a));
}
struct Dice {                             // the same row of numbers on every machine
    uint64_t s;
    explicit Dice(uint64_t seed) : s(seed) {}
    double roll() { s += 0x9e3779b97f4a7c15ULL; return static_cast<double>(mix(s) >> 11) * (1.0 / 9007199254740992.0); }
    size_t upTo(size_t n) { return std::min(n - 1, static_cast<size_t>(roll() * static_cast<double>(n))); }
};

// ---- one mate at one place ------------------------------------------------------------------------------------------------------------------
struct Fit { const Hit* h = nullptr; double weight = 0, dirt = 0; int lo = 0, hi = 0; };   // [lo, hi) of the read, as it lies, is on the contig
Fit fit(const uint8_t* raw, int n, const Hit& h, const string& c, const Law& law) {
    Fit f;
    f.h = &h;
    f.lo = std::max(0, -h.pos);
    f.hi = std::min(n, static_cast<int>(c.size()) - h.pos);
    for (int i = f.lo; i < f.hi; ++i) {
        const uint8_t r = raw[h.rev ? n - 1 - i : i];
        const int g = code(c[h.pos + i]);
        if (!r || g > 3) continue;
        const int b = h.rev ? 3 - (r & 3) : r & 3, q = r >> 2;
        if (b == g) f.weight += law.good[q];
        else { f.weight += law.bad[q]; f.dirt += law.good[q] - law.bad[q]; }
    }
    return f;
}
struct Mate {                              // where a mate stands
    bool placed = false;
    Fit f;
    double p = 0, twin = 0;
    int end = -1, u = 0;                   // the end it looks out of, and how far that is from its first base
};
// Two places of one read that are the two sides of one junction: it leaves the first contig where that ends and lies on the second from
// its beginning on. `n`: length of the read.
bool acrossJunction(const Fit& a, const Fit& b, int n) {
    auto span = [&](const Fit& f) { return f.h->rev ? std::make_pair(n - f.hi, n - f.lo) : std::make_pair(f.lo, f.hi); };   // on the read as sequenced
    auto x = span(a), y = span(b);
    if (x.first > y.first) std::swap(x, y);
    return x.first == 0 && x.second < n && y.first > 0 && y.second == n;
}
Mate stand(const State& s, const Fragment& f, int m, const Law& law, double places) {
    Mate r;
    const uint8_t* raw = s.reads.raw(f.id, m);
    const int n = s.reads.length(f.id, m), k = s.onContigs(f, m);
    if (!raw || !k) return r;
    const Hit* h = s.hit(f, m);
    vector<Fit> v;
    for (int i = 0; i < k; ++i) v.push_back(fit(raw, n, h[i], s.contigs[h[i].target].seq, law));
    std::stable_sort(v.begin(), v.end(), [](const Fit& a, const Fit& b) { return a.weight > b.weight; });
    r.f = v[0];
    if (r.f.weight <= 0) return r;
    double rest = places * std::pow(10.0, -r.f.weight);      // it may stand anywhere by chance
    for (size_t i = 1; i < v.size(); ++i) {
        if (acrossJunction(v[0], v[i], n)) continue;
        rest += std::pow(10.0, std::max(-30.0, v[i].weight - r.f.weight));
        r.twin = std::max(r.twin, v[i].weight / r.f.weight);
    }
    r.p = 1 / (1 + rest);
    r.placed = true;
    const Hit& b = *r.f.h;
    const int size = static_cast<int>(s.contigs[b.target].seq.size());
    r.end = 2 * b.target + (b.rev ? 0 : 1);
    r.u = b.rev ? b.pos + n : size - b.pos;
    return r;
}
// Both mates in one contig, facing each other at a usual distance.
bool plain(const Mate& a, const Mate& b, const State& s, const Law& law) {
    if ((a.end ^ b.end) != 1) return false;
    const int t = a.u + b.u - s.length(a.end);
    return t > 0 && t <= law.reach + law.reach / 2;
}

}  // namespace

// ---- the library ------------------------------------------------------------------------------------------------------------------------------
Law learnLaw(const State& s) {
    Law l;
    const endstate::Library& L = s.lib;
    double seen = 0, wrong = 0, all = 0, bases = 0;
    for (int q = 0; q < 64; ++q) { seen += static_cast<double>(L.seenQ[q]); wrong += static_cast<double>(L.wrongQ[q]); }
    const double mean = (wrong + 1) / (seen + oneplace::kLossRatio);
    for (int q = 0; q < 64; ++q) {
        const double e = (static_cast<double>(L.wrongQ[q]) + oneplace::kLossRatio * mean) / (static_cast<double>(L.seenQ[q]) + oneplace::kLossRatio);
        l.error[q] = std::min(0.7, std::max(1e-4, e));
        l.good[q] = static_cast<float>(std::log10(4 * (1 - l.error[q])));
        l.bad[q] = static_cast<float>(std::log10(4 * l.error[q] / 3));
    }
    for (const double x : L.insert) all += x;
    l.reach = L.reach;
    if (all < oneplace::kLossRatio || l.reach <= kWord) return l;
    // the lengths, smoothed: the fewer pairs, the wider
    const int n = std::min(static_cast<int>(L.insert.size()), 2 * l.reach);
    const double wide = std::max(3.0, 0.45 * L.insertMedian / std::pow(all, 0.2));
    const int w = static_cast<int>(3 * wide);
    vector<double> kernel;
    for (int i = -w; i <= w; ++i) kernel.push_back(std::exp(-0.5 * i * i / (wide * wide)));
    l.length.assign(static_cast<size_t>(n), 0);
    double total = 0;
    for (int i = 0; i < n; ++i)
        if (L.insert[i] > 0)
            for (int j = std::max(0, i - w); j <= std::min(n - 1, i + w); ++j) { const double x = L.insert[i] * kernel[j - i + w]; l.length[j] += x; total += x; }
    for (double& x : l.length) x = 0.999 * x / total + 0.001 / n;
    for (const double x : l.length) l.logLength.push_back(static_cast<float>(std::log10(x)));
    for (const auto& c : s.contigs) bases += static_cast<double>(c.seq.size());
    l.perBase = static_cast<double>(L.pairs) / std::max(1.0, bases);
    vector<double> depth, lengths, dirt;
    for (const auto& c : s.contigs) for (size_t i = 1; i + 1 < c.depth[0].size(); ++i) depth.push_back(c.depth[0][i]);
    if (depth.empty()) for (const auto& c : s.contigs) for (const float d : c.depth[0]) depth.push_back(d);
    l.depth = std::max(1e-3, median(depth));
    double deep = 0;
    for (const auto& c : s.contigs) deep += 2.0 * std::max(0, static_cast<int>(c.seq.size()) - l.reach);
    for (const Fragment& f : s.fragments) {
        if (f.copy) continue;
        const Mate a = stand(s, f, 0, l, 2 * bases), b = stand(s, f, 1, l, 2 * bases);
        if (!a.placed || !b.placed || std::min(a.p, b.p) < 1 - kProven) continue;
        if (plain(a, b, s, l)) {
            for (const Mate* m : {&a, &b}) dirt.push_back(m->f.dirt);
            for (const int m : {0, 1}) lengths.push_back(s.reads.length(f.id, m));
        } else if (a.u > l.reach && b.u > l.reach) ++l.strays;      // both far from the end they look at: nothing but false
    }
    if (dirt.empty() || deep <= 0) return l;
    l.readLength = static_cast<int>(median(lengths));
    const size_t at = std::min(dirt.size() - 1, static_cast<size_t>((1 - kProven) * static_cast<double>(dirt.size())));
    std::nth_element(dirt.begin(), dirt.begin() + static_cast<long>(at), dirt.end());
    l.dirt = dirt[at];
    l.falsePair = (static_cast<double>(l.strays) + 0.5) / (deep * deep / 2);
    l.usable = true;
    return l;
}

// ---- what is seen at the ends -------------------------------------------------------------------------------------------------------------------
namespace {
// A read that stands on no contig while its mate looks out of an end: it lies behind the end, as far as the lengths of the molecules say.
struct Behind { uint32_t id; int mate, u; };
using Weights = vector<std::array<double, 4>>;
// Lays such reads where their letters and that length leave no other place: first on what hangs over the end, then on those laid before.
void layMates(const State& s, const Law& law, int e, const vector<Behind>& behind, Weights& letters, Beyond& to) {
    const string& c = s.contigs[e >> 1].seq;
    const int size = static_cast<int>(c.size());
    auto known = [&](int p) { const int b = code((e & 1) ? c[size + p] : c[-1 - p]); return b > 3 || (e & 1) ? b : 3 - b; };     // of the contig, outwards; p < 0
    vector<char> done(behind.size(), 0);
    for (bool more = true; more;) {
        more = false;
        const int have = static_cast<int>(letters.size());
        Weights now(letters);
        for (auto& w : now) {
            const double top = *std::max_element(w.begin(), w.end());
            double sum = 0;
            for (double& x : w) sum += x = std::pow(10.0, x - top);
            for (double& x : w) x /= sum;
        }
        vector<std::pair<size_t, int>> sure;             // read; place of its letter that is nearest to the end
        for (size_t i = 0; i < behind.size(); ++i) {
            if (done[i]) continue;
            const uint8_t* raw = s.reads.raw(behind[i].id, behind[i].mate);
            const int n = s.reads.length(behind[i].id, behind[i].mate), u = behind[i].u;
            if (!raw || n <= 0) { done[i] = 1; continue; }
            const auto outwards = [&](int j) { const uint8_t y = raw[n - 1 - j]; return y ? static_cast<uint8_t>((y & ~3) | (3 - (y & 3))) : y; };
            double all = 0, best = -1e300, spoken = 0;
            int at = 0;
            for (int first = std::max(1 - n, 1 - size); u + first + n < static_cast<int>(law.logLength.size()); ++first) {
                if (u + first + n <= 0) continue;
                double w = 0;
                for (int j = 0; j < n && first + j < have; ++j) {
                    const uint8_t y = outwards(j);
                    if (!y) continue;
                    const int p = first + j, q = y >> 2, b = y & 3;
                    if (p < 0) { const int k = known(p); if (k < 4) w += k == b ? law.good[q] : law.bad[q]; continue; }
                    double same = 0;
                    for (int o = 0; o < 4; ++o) same += now[p][o] * (o == b ? 1 - law.error[q] : law.error[q] / 3);
                    w += std::log10(4 * same);
                }
                const double v = w + law.logLength[u + first + n];
                if (v > best) { all = all * std::pow(10.0, std::max(-300.0, best - v)) + 1; best = v; at = first; spoken = w; }
                else all += std::pow(10.0, v - best);
            }
            if (best > -1e299 && spoken > 0 && 1 / all > 1 - kProven) sure.push_back({i, at});
        }
        for (const auto& x : sure) {
            const Behind& r = behind[x.first];
            const uint8_t* raw = s.reads.raw(r.id, r.mate);
            const int n = s.reads.length(r.id, r.mate), end = x.second + n;
            done[x.first] = 1;
            if (end <= 0) continue;
            if (static_cast<int>(letters.size()) < end) { letters.resize(static_cast<size_t>(end), {{0, 0, 0, 0}}); more = true; }
            vector<uint8_t> told(static_cast<size_t>(end), 0);
            for (int p = std::max(0, x.second); p < end; ++p) {
                const uint8_t y = raw[n - 1 - (p - x.second)];
                if (!y) continue;
                const int b = 3 - (y & 3);
                for (int o = 0; o < 4; ++o) letters[static_cast<size_t>(p)][o] += o == b ? law.good[y >> 2] : law.bad[y >> 2];
                told[static_cast<size_t>(p)] = static_cast<uint8_t>((y & ~3) | b);
            }
            to.mates.push_back(std::move(told));
            fired::add(fired::LayerGapMates);
        }
    }
}
}  // namespace
World look(const State& s, const Law& law, const std::function<bool(const Fragment&)>& hidden) {
    World w;
    double bases = 0;
    for (const auto& c : s.contigs) { w.seq.push_back(c.seq); w.closed.push_back(c.closed); bases += static_cast<double>(c.seq.size()); }
    const int bins = law.reach / kBin + 1;
    w.at.resize(w.ends());
    w.beyond.resize(w.ends());
    for (int e = 0; e < w.ends(); ++e) w.tip.emplace_back(static_cast<size_t>(std::min(law.readLength, w.length(e))), std::array<float, 4>{{0, 0, 0, 0}});
    w.region.resize(w.ends());
    w.out.assign(w.ends(), vector<float>(static_cast<size_t>(bins), 0));
    vector<vector<std::array<double, 4>>> letters(w.ends());
    const bool gapMates = env::on("TESSERACT_LAYER_GAP_MATES", false);
    vector<vector<Behind>> behind(gapMates ? w.ends() : 0);
    for (const Fragment& f : s.fragments) {
        if (f.copy || (hidden && hidden(f))) continue;
        Mate m[2] = {stand(s, f, 0, law, 2 * bases), stand(s, f, 1, law, 2 * bases)};
        for (int k = 0; k < 2 && gapMates; ++k)
            if (m[k].placed && m[k].p >= 1 - kProven && m[k].f.dirt <= law.dirt && m[k].u <= law.reach && !s.onContigs(f, 1 - k)) behind[m[k].end].push_back({f.id, 1 - k, m[k].u});
        for (int k = 0; k < 2; ++k) {
            const Mate& x = m[k];
            if (!x.placed) continue;
            const Hit& h = *x.f.h;
            const int n = s.reads.length(f.id, k), c = h.target, size = static_cast<int>(s.contigs[c].seq.size());
            for (const int side : {0, 1}) {
                if ((side ? size - h.pos - x.f.lo : h.pos + x.f.hi) > law.reach) continue;
                Region& r = w.region[2 * c + side];
                ++r.reads;
                r.twin += x.twin > 0.5;                       // another place explains more than half of it
                r.dirt += static_cast<float>(std::min(x.f.dirt, 2 * law.dirt));
            }
            if (x.p <= 0.5) continue;
            if (x.u <= law.reach) ++w.out[x.end][x.u / kBin];
            if (x.f.dirt > law.dirt || x.p < 1 - kProven) continue;
            const uint8_t* raw = s.reads.raw(f.id, k);
            for (const int side : {0, 1}) {
                auto& T = w.tip[2 * c + side];
                for (int i = x.f.lo; i < x.f.hi; ++i) {
                    const int in = side ? size - 1 - h.pos - i : h.pos + i;
                    const uint8_t y = raw[h.rev ? n - 1 - i : i];
                    if (in >= static_cast<int>(T.size()) || !y) continue;
                    int b = h.rev ? 3 - (y & 3) : y & 3;
                    if (!side) b = 3 - b;
                    for (int o = 0; o < 4; ++o) T[in][o] += o == b ? law.good[y >> 2] : law.bad[y >> 2];
                }
                const int over = side ? h.pos + n - size : -h.pos;     // letters that hang over this end
                if (over <= 0) continue;
                auto& L = letters[2 * c + side];
                if (static_cast<int>(L.size()) < over) L.resize(over, {{0, 0, 0, 0}});
                vector<uint8_t> told(static_cast<size_t>(over), 0);
                for (int i = 0; i < over; ++i) {
                    const int at = side ? size - h.pos + i : -h.pos - 1 - i;    // in the read as it lies
                    const uint8_t y = raw[h.rev ? n - 1 - at : at];
                    if (!y) continue;
                    int b = h.rev ? 3 - (y & 3) : y & 3;
                    if (!side) b = 3 - b;                              // outwards from the left end is the other strand
                    for (int o = 0; o < 4; ++o) L[i][o] += o == b ? law.good[y >> 2] : law.bad[y >> 2];
                    told[i] = static_cast<uint8_t>((y & ~3) | b);
                }
                w.beyond[2 * c + side].reads.push_back(std::move(told));
            }
        }
        if (!m[0].placed || !m[1].placed || plain(m[0], m[1], s, law)) continue;
        Link l;
        l.a = m[0].end; l.b = m[1].end; l.u = m[0].u; l.v = m[1].u;
        l.p = static_cast<float>(m[0].p * m[1].p);
        l.dirt = static_cast<float>(std::max(m[0].f.dirt, m[1].f.dirt));
        l.twin = static_cast<float>(std::max(m[0].twin, m[1].twin));
        l.id = f.id;
        w.at[l.a].push_back(static_cast<int>(w.links.size()));
        if (l.b != l.a) w.at[l.b].push_back(static_cast<int>(w.links.size()));
        w.links.push_back(l);
    }
    for (int e = 0; e < static_cast<int>(behind.size()); ++e)
        if (!w.closed[e >> 1] && !behind[e].empty()) layMates(s, law, e, behind[e], letters[e], w.beyond[e]);
    for (int e = 0; e < w.ends(); ++e) {
        Beyond& b = w.beyond[e];
        for (const auto& L : letters[e]) {
            const double top = *std::max_element(L.begin(), L.end());
            double sum = 0;
            std::array<float, 4> p{};
            for (int o = 0; o < 4; ++o) sum += std::pow(10.0, L[o] - top);
            for (int o = 0; o < 4; ++o) p[o] = static_cast<float>(std::pow(10.0, L[o] - top) / sum);
            b.p.push_back(p);
        }
        Region& r = w.region[e];
        r.twin /= static_cast<float>(r.reads + 1);
        r.dirt /= static_cast<float>(r.reads + 1);
        const auto& d = s.contigs[e >> 1].depth[e & 1];              // without the last window: every open end is thin there
        double sum = 0;
        size_t n = 0;
        for (size_t i = d.size() > 1 ? 1 : 0; i < d.size() && i <= static_cast<size_t>(bins); ++i, ++n) sum += d[i];
        r.depth = static_cast<float>(n ? sum / static_cast<double>(n) / law.depth : 1);
    }
    return w;
}

// ---- the trial ------------------------------------------------------------------------------------------------------------------------------
// Pieces as long as the real contigs (longer than three molecules is long), gaps as `gaps` says (from -readLength on), until there are
// enough cuts. The longest contigs, a tenth of all bases, stay whole: they teach the lengths of the pairs in the new state too.
Trial cutOpen(const vector<string>& contigs, const vector<char>& closed, const Law& law, const vector<double>& gaps, size_t cuts, uint64_t seed) {
    Trial t;
    Dice dice(mix(contigs.size()) + seed);
    vector<int> order(contigs.size()), pool;
    std::iota(order.begin(), order.end(), 0);
    size_t bases = 0, whole = 0;
    for (size_t i = 0; i < contigs.size(); ++i) {
        bases += contigs[i].size();
        if (!(i < closed.size() && closed[i])) pool.push_back(std::min(static_cast<int>(contigs[i].size()), 3 * law.reach));
    }
    vector<char> keep(contigs.size(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return contigs[a].size() > contigs[b].size(); });
    for (const int i : order) { if (10 * whole >= bases) break; keep[i] = 1; whole += contigs[i].size(); }
    for (size_t i = order.size(); i > 1; --i) std::swap(order[i - 1], order[dice.upTo(i)]);
    vector<double> upTo(gaps.size());
    std::partial_sum(gaps.begin(), gaps.end(), upTo.begin());
    vector<vector<Piece>> parts(contigs.size());
    for (const int i : order) {
        const int n = static_cast<int>(contigs[i].size());
        int p = 0;
        while (!keep[i] && t.cuts < cuts && !pool.empty()) {
            const int a = pool[dice.upTo(pool.size())];
            const size_t g = static_cast<size_t>(std::lower_bound(upTo.begin(), upTo.end(), dice.roll() * upTo.back()) - upTo.begin());
            const int d = static_cast<int>(std::min(g, gaps.size() - 1)) - law.readLength, next = p + a + d;
            if (next + 2 * kWord >= n || a + d < kWord) break;
            parts[i].push_back({i, p, p + a});
            p = next;
            ++t.cuts;
        }
        parts[i].push_back({i, p, n});
    }
    for (const auto& v : parts) for (const Piece& q : v) { t.pieces.push_back(q); t.seq.push_back(contigs[q.contig].substr(q.from, q.to - q.from)); }
    return t;
}

namespace {

enum class Known { Right, Wrong, Open };
struct Key {                               // the answers of the trial
    const Trial& t;
    int reach;
    vector<int> size;                      // of the contigs
    Key(const Trial& trial, int r, const vector<string>& contigs) : t(trial), reach(r) { for (const string& c : contigs) size.push_back(static_cast<int>(c.size())); }
    bool cut(int e) const {                // an end made by the trial
        const Piece& p = t.pieces[e >> 1];
        return (e & 1) ? p.to < size[p.contig] : p.from > 0;
    }
    // how far the contig goes on behind this end
    int on(int e) const { const Piece& p = t.pieces[e >> 1]; return (e & 1) ? size[p.contig] - p.to : p.from; }
    Known ask(int x, int y, int* gap = nullptr) const {
        const Piece &a = t.pieces[x >> 1], &b = t.pieces[y >> 1];
        if (a.contig == b.contig && ((x ^ y) & 1)) {
            const int d = (x & 1) ? b.from - a.to : a.from - b.to;
            if (((x & 1) ? (y >> 1) > (x >> 1) : (y >> 1) < (x >> 1)) && d <= reach) { if (gap) *gap = d; return Known::Right; }
        }
        // whoever has a contig of the first layer before him for longer than a molecule has no other neighbour
        return on(x) > reach || on(y) > reach ? Known::Wrong : Known::Open;
    }
};
// The molecules that cross a cut are hidden, and the others thinned as they are at the open ends of this sample: every cut end takes one
// of those as its model.
struct Hidden {
    vector<char> of;
    size_t crossing = 0, thinned = 0;
    Hidden(const State& s, const Trial& t, const Key& key, const World& real, const Law& law) {
        of.assign(s.fragments.size(), 0);
        const int bins = law.reach / kBin + 1;
        vector<int> open;
        vector<double> usual(static_cast<size_t>(bins), 0), n(static_cast<size_t>(bins), 0);
        for (int e = 0; e < real.ends(); ++e) if (!real.closed[e >> 1]) open.push_back(e);
        const double expect = law.perBase * kBin;
        for (const int e : open)
            for (int b = 0; b < bins && (b + 1) * kBin <= real.length(e); ++b) { usual[b] += real.out[e][b] / expect; ++n[b]; }
        for (int b = 0; b < bins; ++b) usual[b] = (usual[b] + 1) / (n[b] + 1);
        Dice dice(s.fragments.size());
        vector<int> model(static_cast<size_t>(s.ends()), -1);
        for (int e = 0; e < s.ends(); ++e) if (key.cut(e) && !open.empty()) model[e] = open[dice.upTo(open.size())];
        double bases = 0;
        for (const auto& c : s.contigs) bases += static_cast<double>(c.seq.size());
        for (size_t i = 0; i < s.fragments.size(); ++i) {
            const Fragment& f = s.fragments[i];
            if (f.copy) continue;
            for (int m = 0; m < 2 && !of[i]; ++m) {
                const Mate x = stand(s, f, m, law, 2 * bases);
                if (!x.placed) continue;
                const Hit& h = *x.f.h;
                const int k = h.target, len = s.reads.length(f.id, m), size = static_cast<int>(s.contigs[k].seq.size());
                if (key.cut(2 * k + 1)) {
                    const int gap = t.pieces[k + 1].from - t.pieces[k].to;
                    of[i] |= h.pos + len > size + std::max(0, gap) && h.pos < size + std::min(0, gap);
                }
                if (key.cut(2 * k)) {
                    const int gap = t.pieces[k].from - t.pieces[k - 1].to;
                    of[i] |= h.pos < -std::max(0, gap) && h.pos + len > -std::min(0, gap);
                }
                crossing += of[i];
                if (of[i] || x.u > law.reach || model[x.end] < 0) continue;
                const int b = x.u / kBin, e = model[x.end];
                const double part = std::min(1.0, std::max(0.0, static_cast<double>(real.length(e) - b * kBin) / kBin));
                const double share = (real.out[e][b] + usual[b]) / (expect * part + 1);
                Dice d(mix(f.id * 2ULL + m) ^ static_cast<uint64_t>(x.end));
                if (d.roll() >= share) { of[i] = 1; ++thinned; }
            }
        }
    }
};

void write(Pairing& j, const World& w, const Law& law, double foreign);
// ---- joining ----------------------------------------------------------------------------------------------------------------------------------
struct Seen { int u, v, link; };                    // a link as two ends of chains see it
struct Claim { int x, y, gap; double letters; };    // two ends whose hanging letters say the same
struct Where { double score = -1e300, mean = 0, spread = 0, letters = 0, sure = 0; int best = 0, least = 0; };

class Layout {
public:
    Layout(const World& w, const Law& law, const vector<double>& gapLaw, const Key* key, bool falseOnly);
    // Joins as long as `wrong` of a join is below `bar`. Without a judge every join that has no better rival is made.
    void run(const std::function<double(Pairing&)>& judge, double bar);
    vector<Pairing> made, left;
    // by end: 1 = joined, 2 = more than one neighbour, or in an order that is open; 0 = nothing seen
    vector<char> seen() const {
        vector<char> r(static_cast<size_t>(w.ends()), 0);
        for (const Pairing& j : left) if (j.score >= kBar) r[j.x] = r[j.y] = 2;
        for (const Pairing& j : made) r[j.x] = r[j.y] = 1;
        return r;
    }
    vector<double> learnGaps(const vector<Pairing>& joins) const;     // the law of the gaps, from all joins at once
    double overlap(int x, int y, int d, bool* against = nullptr) const;   // `against`: some of the letters speak against this place

private:
    const World& w;
    const Law& law;
    const vector<double>& gapLaw;                   // share of each gap, from -readLength on
    vector<double> logGap, ramp;                    // ramp[z]: sum over lengths s of max(0, s - z) * share
    vector<char> use;                               // links that are looked at
    vector<Claim> claims;
    vector<vector<int>> claimAt;
    const Key* key;
    bool falseOnly;
    // chains of contigs; an end of a chain is 2 * chain + side
    struct Step { int contig; bool turned; int join; };
    vector<vector<Step>> path;
    vector<int> size;
    vector<int> owner, add;                         // by contig end: the end of the chain it looks out of; letters between
    vector<vector<int>> member;                     // by end of a chain: contig ends that look out of it
    int outer(int X) const { const Step& p = (X & 1) ? path[X >> 1].back() : path[X >> 1].front(); return 2 * p.contig + (((X & 1) != 0) != p.turned ? 1 : 0); }
    std::map<int, vector<Seen>> neighbours(int X) const;
    double rampAt(int z) const { return z < 0 ? ramp[0] - z : z < static_cast<int>(ramp.size()) ? ramp[z] : 0.0; }
    double visible(int d, int lx, int ly) const;
    double misfit(const vector<Seen>& v, int d, int lx, int ly) const;
    // log10 share of a gap; the letters over two ends can agree at a gap that no pair reaches across
    double gapOdds(int gap) const { const int g = gap + law.readLength; return g >= 0 && g < static_cast<int>(logGap.size()) ? logGap[static_cast<size_t>(g)] : -12.0; }
    float lengthAt(int t) const { return t > 0 && t < static_cast<int>(law.logLength.size()) ? law.logLength[t] : -9.f; }
    vector<double> places(const vector<Seen>& v, int x, int y, int lx, int ly, bool letters) const;
    Where where(const vector<Seen>& v, int x, int y, int lx, int ly) const;
    double order(const vector<Seen>& xy, const vector<Seen>& xz, const vector<Seen>& yz, const vector<Seen>& zy, int ly, int lz) const;
    bool weigh(int X, int Y, const vector<std::map<int, vector<Seen>>>& near, Pairing& j) const;
    void merge(int X, int Y, const Pairing& j, int number);
    void findClaims();
    // What was worked out once: the letters of two ends on top of each other, by gap; two chains against each other, as long as neither grew.
    const vector<float>& overlaps(int x, int y) const;
    double repeats(int e, int unit) const;
    mutable std::unordered_map<uint64_t, vector<float>> laid;
    mutable std::set<uint64_t> rows;                // ends between which a row of repeats lies
    mutable std::unordered_map<uint64_t, std::pair<uint64_t, Where>> known;
    vector<uint32_t> grown;                         // by chain
};

Layout::Layout(const World& world, const Law& l, const vector<double>& gaps, const Key* k, bool onlyFalse)
    : w(world), law(l), gapLaw(gaps), key(k), falseOnly(onlyFalse) {
    for (const double g : gapLaw) logGap.push_back(std::log10(std::max(1e-12, g)));
    ramp.assign(law.length.size() + 1, 0);
    double tail = 0;
    for (size_t z = law.length.size(); z-- > 0;) { ramp[z] = ramp[z + 1] + tail; tail += law.length[z]; }
    // ramp[z] = sum_{s > z} (s - z) * share: from z + 1 to z every longer length gains one
    for (const Link& x : w.links) use.push_back(!key || !falseOnly || key->ask(x.a, x.b) == Known::Wrong);
    const int n = static_cast<int>(w.seq.size());
    for (int i = 0; i < n; ++i) { path.push_back({{i, false, -1}}); grown.push_back(0); size.push_back(static_cast<int>(w.seq[i].size())); }
    for (int e = 0; e < 2 * n; ++e) { owner.push_back(e); add.push_back(0); member.push_back({e}); }
    claimAt.resize(2 * static_cast<size_t>(n));
    findClaims();
}

// log10 odds of "the same letters" against "any letters" where the two sides of a gap of d bases lie on top of each other.
double Layout::overlap(int x, int y, int d, bool* against) const {
    const auto &bx = w.beyond[x].p, &by = w.beyond[y].p;
    const string &sx = w.seq[x >> 1], &sy = w.seq[y >> 1];
    const int hx = static_cast<int>(bx.size()), hy = static_cast<int>(by.size()), lx = static_cast<int>(sx.size()), ly = static_cast<int>(sy.size());
    const double sure = 1 - *std::min_element(law.error.begin(), law.error.end());
    double t[4] = {0, 0, 0, 0};                    // by who speaks: contig and contig, x beyond its end, y beyond its end, both beyond
    for (int p = std::max(-lx, d - hy); p < std::min(hx, d + ly); ++p) {
        int cx = -1, cy = -1;                      // a contig says it, or the letters that hang over
        if (p < 0) { cx = code((x & 1) ? sx[lx + p] : sx[-1 - p]); if (cx > 3) continue; if (!(x & 1)) cx = 3 - cx; }
        const int q = p - d;                       // position in y, inwards; negative: beyond its end
        if (q >= 0) { cy = code((y & 1) ? sy[ly - 1 - q] : sy[q]); if (cy > 3) continue; if (y & 1) cy = 3 - cy; }
        double same = 0;
        for (int b = 0; b < 4; ++b) {
            const double px = cx >= 0 ? (cx == b ? sure : (1 - sure) / 3) : bx[p][b], py = cy >= 0 ? (cy == b ? sure : (1 - sure) / 3) : by[-1 - q][3 - b];
            same += px * py;
        }
        t[(cx < 0) + 2 * (cy < 0)] += std::log10(4 * same);
    }
    // All reads beyond an end may be wrong together: at a hairpin the machine writes nonsense, and a chimera ends in letters of elsewhere. So
    // much for a place as they say, against it none says more than the agreed number.
    if (against) *against = std::min({t[1], t[2], t[3]}) < -kBar;
    return t[0] + std::max(t[1], -kBar) + std::max(t[2], -kBar) + std::max(t[3], -kBar);
}

const vector<float>& Layout::overlaps(int x, int y) const {
    vector<float>& r = laid[static_cast<uint64_t>(x) << 32 | static_cast<uint32_t>(y)];
    if (r.empty())
        for (int d = -law.readLength; d < std::max(1 - law.readLength, static_cast<int>(w.beyond[x].p.size() + w.beyond[y].p.size())); ++d) r.push_back(static_cast<float>(overlap(x, y, d)));
    else return r;
    // Two gaps at which the letters agree, and an end that repeats itself at just this distance: a row of repeats. One unit less always lies
    // on top of each other for longer, so the letters say nothing about their number: all of these gaps get what the weakest of them has, and
    // none is ever called sure.
    const float chance = static_cast<float>(std::log10(static_cast<double>(logGap.size())) + kBar);
    const size_t best = static_cast<size_t>(std::max_element(r.begin(), r.end()) - r.begin());
    vector<size_t> same;
    float least = r[best];
    for (size_t i = 0; i < r.size() && r[best] >= chance; ++i) {
        if (i == best || r[i] < chance) continue;
        const int unit = static_cast<int>(i > best ? i - best : best - i);
        if (std::max(repeats(x, unit), repeats(y, unit)) < chance) continue;
        same.push_back(i);
        least = std::min(least, r[i]);
    }
    for (const size_t i : same) r[i] = least;
    if (!same.empty()) { r[best] = least; rows.insert(static_cast<uint64_t>(x) << 32 | static_cast<uint32_t>(y)); }
    return r;
}

// log10 odds that the letters around an end say the same again `unit` letters further on, in the part where they do so best.
double Layout::repeats(int e, int unit) const {
    const auto& b = w.beyond[e].p;
    const string& s = w.seq[e >> 1];
    const int n = static_cast<int>(s.size()), over = static_cast<int>(b.size()), first = -std::min(n, 2 * law.readLength);
    const double wrong = *std::min_element(law.error.begin(), law.error.end());
    auto at = [&](int p, int o) {
        if (p >= 0) return static_cast<double>(b[p][o]);
        int c = code((e & 1) ? s[n + p] : s[-1 - p]);
        if (c > 3) return 0.25;
        if (!(e & 1)) c = 3 - c;
        return c == o ? 1 - wrong : wrong / 3;
    };
    double run = 0, top = 0;
    for (int p = first; p + unit < over; ++p) {
        double same = 0;
        for (int o = 0; o < 4; ++o) same += at(p, o) * at(p + unit, o);
        run = std::max(0.0, run + std::log10(std::max(1e-4, 4 * same)));
        top = std::max(top, run);
    }
    return top;
}

// Pairs of ends whose letters agree by more than chance among all ends does, found by shared words.
void Layout::findClaims() {
    const double need = std::log10(static_cast<double>(w.ends())) + kBar;
    const int k = std::max(6, std::min(15, static_cast<int>(need / std::log10(4.0)))), tail = std::min(law.readLength, 3 * k);
    // the letters around an end, outwards: the last of the contig, then what hangs over
    auto around = [&](int e) {
        const string& s = w.seq[e >> 1];
        const int n = static_cast<int>(s.size());
        vector<uint8_t> r;
        for (int i = std::min(tail, n); i > 0; --i) { const int c = code((e & 1) ? s[n - i] : s[i - 1]); r.push_back(static_cast<uint8_t>(c > 3 ? 4 : (e & 1) ? c : 3 - c)); }
        for (const auto& p : w.beyond[e].p) { const int b = static_cast<int>(std::max_element(p.begin(), p.end()) - p.begin()); r.push_back(static_cast<uint8_t>(p[b] > 0.5f ? b : 4)); }
        return r;
    };
    struct Word { uint32_t word; int end, at; };          // at: position of its first letter, 0 = the first beyond the end
    vector<Word> in, out;
    for (int e = 0; e < w.ends(); ++e) {
        if (w.closed[e >> 1]) continue;
        const vector<uint8_t> r = around(e);
        const int first = -std::min(tail, w.length(e)), n = static_cast<int>(r.size());
        for (int i = 0; i + k <= n; ++i) {
            uint32_t f = 0, b = 0;
            bool good = true;
            for (int j = 0; j < k; ++j) { good &= r[i + j] < 4; f = f << 2 | (r[i + j] & 3u); b = b << 2 | (3u - (r[i + k - 1 - j] & 3u)); }
            if (!good) continue;
            out.push_back({f, e, first + i});
            in.push_back({b, e, first + i + k - 1});      // read inwards it begins with the last letter
        }
    }
    ::steady::sort(in.begin(), in.end(), [](const Word& a, const Word& b) { return std::tie(a.word, a.end, a.at) < std::tie(b.word, b.end, b.at); });
    vector<std::array<int, 3>> found;
    for (const Word& o : out)
        for (auto i = std::lower_bound(in.begin(), in.end(), o.word, [](const Word& a, uint32_t v) { return a.word < v; }); i != in.end() && i->word == o.word; ++i) {
            if (i->end <= o.end) continue;                // each pair of ends once
            const int d = o.at + i->at + 1;               // both speak of the same letter: position o.at from x is position -1 - i->at inside y
            if (d < -law.readLength) continue;
            found.push_back({{o.end, i->end, d}});
        }
    ::steady::sort(found.begin(), found.end());
    found.erase(std::unique(found.begin(), found.end()), found.end());
    for (size_t i = 0; i < found.size();) {
        Claim best{found[i][0], found[i][1], 0, -1e300};
        double top = -1e300;
        for (; i < found.size() && found[i][0] == best.x && found[i][1] == best.y; ++i) {
            const int d = found[i][2];
            const double o = overlap(best.x, best.y, d), t = o + gapOdds(d);
            if (t > top) { top = t; best.gap = d; best.letters = o; }
        }
        if (top < need) continue;
        if (key && falseOnly && key->ask(best.x, best.y) != Known::Wrong) continue;
        claimAt[best.x].push_back(static_cast<int>(claims.size()));
        claimAt[best.y].push_back(static_cast<int>(claims.size()));
        claims.push_back(best);
    }
}

// All links of a chain's end that a neighbour could explain, by the end of the other chain.
std::map<int, vector<Seen>> Layout::neighbours(int X) const {
    std::map<int, vector<Seen>> r;
    for (const int e : member[X])
        for (const int i : w.at[e]) {
            const Link& l = w.links[i];
            if (!use[i] || l.p <= 0.5f) continue;
            for (int k = 0; k < 2; ++k) {
                if ((k ? l.b : l.a) != e || (k && l.a == l.b)) continue;
                const int other = k ? l.a : l.b, u = (k ? l.v : l.u) + add[e], v = (k ? l.u : l.v) + add[other], Y = owner[other];
                if (Y == (X ^ 1)) { const int t = u + v - size[X >> 1]; if (t > 0 && t <= law.reach + law.reach / 2) continue; }   // plain by now
                if (u + v - law.readLength <= law.reach) r[Y].push_back({u, v, i});
            }
        }
    return r;
}

// How many ways a pair has to be seen across a gap of d bases: its two mates lie on the two sides, and no read crosses.
double Layout::visible(int d, int lx, int ly) const {
    const int m = std::max(kWord, law.readLength - d);
    lx = std::max(lx, m + 1);
    ly = std::max(ly, m + 1);
    return std::max(1e-9, rampAt(2 * m + d) - rampAt(m + lx + d) - rampAt(m + ly + d) + rampAt(lx + ly + d));
}

// How much less likely the lengths of these pairs are than such lengths usually are, in standard deviations.
double Layout::misfit(const vector<Seen>& v, int d, int lx, int ly) const {
    const int m = std::max(kWord, law.readLength - d), n = static_cast<int>(law.length.size());
    double w = 0, a = 0, b = 0, got = 0;
    for (int s = std::max(1, 2 * m + d); s < n; ++s) {
        const double ways = (s - 2 * m - d + 1) - std::max(0, s - m - std::max(lx, m + 1) - d) - std::max(0, s - m - std::max(ly, m + 1) - d);
        if (ways <= 0) continue;
        const double p = law.length[s] * ways;
        w += p; a += p * law.logLength[s]; b += p * law.logLength[s] * law.logLength[s];
    }
    if (w <= 0) return 0;
    a /= w;
    const double sd = std::sqrt(std::max(1e-6, b / w - a * a));
    for (const Seen& s : v) got += lengthAt(s.u + s.v + d);
    return (static_cast<double>(v.size()) * a - got) / (sd * std::sqrt(static_cast<double>(v.size())));
}

vector<double> Layout::places(const vector<Seen>& v, int x, int y, int lx, int ly, bool letters) const {
    vector<double> r(logGap);
    const int n = static_cast<int>(r.size());
    static const vector<float> nothing;
    const vector<float>& laidOut = letters ? overlaps(x, y) : nothing;
    for (int g = 0; g < n; ++g) {
        const int d = g - law.readLength;
        for (const Seen& s : v) r[g] += lengthAt(s.u + s.v + d);
        if (g < static_cast<int>(laidOut.size())) r[g] += laidOut[g];
    }
    if (!v.empty()) for (int g = 0; g < n; ++g) r[g] -= static_cast<double>(v.size()) * std::log10(visible(g - law.readLength, lx, ly));
    return r;
}

Where Layout::where(const vector<Seen>& v, int x, int y, int lx, int ly) const {
    auto& memory = known[static_cast<uint64_t>(x) << 32 | static_cast<uint32_t>(y)];
    const uint64_t stamp = (static_cast<uint64_t>(grown[owner[x] >> 1]) << 32 | grown[owner[y] >> 1]) + 1;
    if (memory.first == stamp) return memory.second;
    Where r;
    const vector<double> t = places(v, x, y, lx, ly, true);
    const int n = static_cast<int>(t.size());
    int best = 0;
    for (int g = 1; g < n; ++g) if (t[g] > t[best]) best = g;
    double sum = 0, m = 0, m2 = 0, chance = -1e300;
    const double pair = std::log10(law.perBase / law.falsePair);
    for (int g = 0; g < n; ++g) {
        const double p = std::pow(10.0, t[g] - t[best]), d = g - law.readLength;
        sum += p; m += p * d; m2 += p * d * d;
        // against chance count the links themselves, not their share among those that can be seen
        if (t[g] > t[best] - 9) chance = sum10(chance, t[g] + static_cast<double>(v.size()) * (std::log10(visible(static_cast<int>(d), lx, ly)) + pair));
    }
    r.best = best - law.readLength;
    r.mean = m / sum;
    r.spread = std::sqrt(std::max(0.0, m2 / sum - r.mean * r.mean));
    r.sure = rows.count(static_cast<uint64_t>(x) << 32 | static_cast<uint32_t>(y)) ? 0 : 1 / sum;
    double below = 0;                                 // the gap is smaller than `least` with less than kProven
    for (int g = 0; g < n; ++g) { below += std::pow(10.0, t[g] - t[best]) / sum; if (below >= kProven) { r.least = g - law.readLength; break; } }
    bool against = false;
    r.letters = overlap(x, y, r.best, &against);
    if (against) r.sure = 0;                          // it may be the place, but its letters do not prove it
    r.score = chance - std::log10(static_cast<double>(w.ends()));
    memory = {stamp, r};
    return r;
}

// log10 odds that y stands before z behind x, against z before y.
double Layout::order(const vector<Seen>& xy, const vector<Seen>& xz, const vector<Seen>& yz, const vector<Seen>& zy, int ly, int lz) const {
    const int step = std::max(1, law.reach / 100), n = static_cast<int>(logGap.size());
    auto one = [&](const vector<Seen>& near, const vector<Seen>& far, const vector<Seen>& next, int len) {
        double total = -1e300;
        // What the pairs say depends on one distance alone, so each sum is worked out once: with adapters in the reads almost every two ends
        // have pairs in common, and there are thousands of them.
        const int steps = (n + step - 1) / step;
        vector<double> farAt(static_cast<size_t>(2 * steps)), nextAt(static_cast<size_t>(steps));
        for (int i = 0; i < 2 * steps; ++i) for (const Seen& s : far) farAt[static_cast<size_t>(i)] += lengthAt(s.u + s.v + i * step - 2 * law.readLength + len);
        for (int i = 0; i < steps; ++i) for (const Seen& s : next) nextAt[static_cast<size_t>(i)] += lengthAt(s.u + s.v + i * step - law.readLength);
        for (int g = 0; g < n; g += step) {
            const int d = g - law.readLength;
            double a = logGap[g];
            for (const Seen& s : near) a += lengthAt(s.u + s.v + d);
            if (a < total - 6) continue;
            double inner = -1e300;
            for (int h = 0; h < n; h += step) {
                const double b = logGap[h] + farAt[static_cast<size_t>((g + h) / step)] + nextAt[static_cast<size_t>(h / step)];
                if (b > inner - 6) inner = sum10(inner, b);
            }
            total = sum10(total, a + inner);
        }
        return total;
    };
    return one(xy, xz, yz, ly) - one(xz, xy, zy, lz);
}

bool Layout::weigh(int X, int Y, const vector<std::map<int, vector<Seen>>>& near, Pairing& j) const {
    const std::map<int, vector<Seen>> &nx = near[X], &ny = near[Y];
    const int x = outer(X), y = outer(Y);
    if (w.closed[x >> 1] || w.closed[y >> 1]) return false;
    const auto it = nx.find(Y);
    const vector<Seen> v = it == nx.end() ? vector<Seen>() : it->second;
    const Where a = where(v, x, y, size[X >> 1], size[Y >> 1]);
    j.x = x; j.y = y;
    j.links = static_cast<int>(v.size());
    j.score = a.score;
    j.letters = a.letters;
    j.gap = a.sure > 1 - barRisk() ? a.best : static_cast<int>(std::lround(a.mean));
    j.spread = a.sure > 1 - barRisk() ? 0 : std::max(1.0, a.spread);
    j.sure = a.sure;
    j.least = a.least;
    double rival = 0;
    int direct = 0;
    Signs& s = j.signs;
    s.fill(0);
    double dirt = 1e9, twin = 1e9;
    for (const Seen& l : v) {
        const Link& k = w.links[l.link];
        dirt = std::min(dirt, static_cast<double>(k.dirt));
        twin = std::min(twin, static_cast<double>(k.twin));
        direct += (k.a == x && k.b == y) || (k.a == y && k.b == x);
    }
    // what else the two ends say: it must fit behind the partner
    for (int side = 0; side < 2; ++side) {
        const auto &mine = side ? ny : nx;
        const int U = side ? Y : X, W = side ? X : Y, lw = size[W >> 1];
        for (const auto& z : mine) {
            if (z.first == W) continue;
            int bad = 0;
            const bool own = (z.first >> 1) == (X >> 1) || (z.first >> 1) == (Y >> 1);
            for (const Seen& l : z.second) bad += own || l.u + l.v + j.gap + lw - law.readLength > law.reach;
            if (bad) {
                j.against += bad;
                rival = std::max(rival, where(z.second, outer(U), outer(z.first), size[U >> 1], size[z.first >> 1]).score);
                continue;
            }
            if (!v.empty() && j.open.empty() && j.score >= std::log10(bar())) {   // otherwise the answer is known
                static const vector<Seen> nothing;
                const std::map<int, vector<Seen>> &behindW = near[W ^ 1], &behindZ = near[z.first ^ 1];
                const auto p = behindW.find(z.first), q = behindZ.find(W);
                vector<Seen> own2;
                if (side) for (const Seen& l : v) own2.push_back({l.v, l.u, l.link});
                const double o = order(side ? own2 : v, z.second, p == behindW.end() ? nothing : p->second, q == behindZ.end() ? nothing : q->second, lw, size[z.first >> 1]);
                if (o < std::log10(bar())) j.open = "the order is open";
            }
        }
        for (const int c : claimAt[outer(U)]) {
            const Claim& k = claims[c];
            const int o = k.x == outer(U) ? k.y : k.x;
            if (o == outer(W) || outer(owner[o]) != o || (owner[o] >> 1) == (U >> 1)) continue;
            const double t = k.letters + gapOdds(k.gap) - std::log10(static_cast<double>(w.ends()));
            rival = std::max(rival, t);
        }
    }
    s[0] = v.empty() ? 0 : dirt;
    s[1] = v.empty() ? 0 : twin;
    s[2] = std::max(w.region[x].dirt, w.region[y].dirt);
    s[3] = std::max(w.region[x].twin, w.region[y].twin);
    s[4] = std::max(w.region[x].depth, w.region[y].depth);
    s[5] = -std::log10(static_cast<double>(std::min(std::min(w.length(x), w.length(y)), law.reach)));
    s[6] = v.empty() ? 0 : misfit(v, a.best, size[X >> 1], size[Y >> 1]);
    s[7] = v.empty() ? -1 : -std::min(direct, 3);
    s[8] = -j.score;
    s[9] = v.empty();
    if (j.spread == 0 && j.gap < 0 && std::min(w.length(x), w.length(y)) < 3 * -j.gap) {
        Pairing t = j;                                    // a short contig cannot give the same letters away twice
        write(t, w, law, 0);
        if (t.trim) j.open = "the letters disagree";
    }
    const bool fits = j.open != "the letters disagree";
    if (j.score < std::log10(bar())) j.open = "chance";
    else if (rival >= std::log10(bar())) j.open = "two neighbours";
    j.torn = fits && (j.open == "two neighbours" || j.open == "the order is open");
    return true;
}

void Layout::merge(int X, int Y, const Pairing& j, int number) {
    const int A = X >> 1, B = Y >> 1;
    auto turn = [](vector<Step>& p) {
        std::reverse(p.begin(), p.end());
        for (size_t i = p.size(); i-- > 1;) p[i].join = p[i - 1].join;      // the join before a step was the one behind it
        for (Step& s : p) s.turned = !s.turned;
        p[0].join = -1;
    };
    if (!(X & 1)) turn(path[A]);
    if (Y & 1) turn(path[B]);
    path[B][0].join = number;
    path[A].insert(path[A].end(), path[B].begin(), path[B].end());
    path[B].clear();
    const int la = size[A], lb = size[B];
    vector<int> right, left;
    auto take = [&](int from, int more, vector<int>& to, int end) { for (const int e : member[from]) { owner[e] = end; add[e] += more; to.push_back(e); } member[from].clear(); };
    const int mx = X, mX = X ^ 1, my = Y, mY = Y ^ 1;
    take(mx, j.gap + lb, right, 2 * A + 1);
    take(mY, 0, right, 2 * A + 1);
    take(mX, 0, left, 2 * A);
    take(my, j.gap + la, left, 2 * A);
    member[2 * A + 1] = right;
    member[2 * A] = left;
    size[A] = la + lb + j.gap;
    ++grown[A];
}

void Layout::run(const std::function<double(Pairing&)>& judge, double bar) {
    while (true) {
        const int E = static_cast<int>(member.size());
        vector<std::map<int, vector<Seen>>> near(static_cast<size_t>(E));
        for (int X = 0; X < E; ++X) if (!path[X >> 1].empty()) near[X] = neighbours(X);
        struct Try { Pairing j; int X, Y; };
        vector<Try> all;
        for (int X = 0; X < E; ++X) {
            if (path[X >> 1].empty()) continue;
            vector<int> to;
            for (const auto& z : near[X]) to.push_back(z.first);
            for (const int c : claimAt[outer(X)]) {
                const int o = claims[c].x == outer(X) ? claims[c].y : claims[c].x, Y = owner[o];
                if (outer(Y) == o) to.push_back(Y);
            }
            ::steady::sort(to.begin(), to.end());
            to.erase(std::unique(to.begin(), to.end()), to.end());
            for (const int Y : to) {
                if (Y <= X || (Y >> 1) == (X >> 1)) continue;
                Try t;
                t.X = X; t.Y = Y;
                if (!weigh(X, Y, near, t.j)) continue;
                t.j.wrong = judge ? judge(t.j) : 0;
                if (t.j.open.empty() && t.j.wrong >= bar) t.j.open = "not sure enough";
                all.push_back(t);
            }
        }
        std::stable_sort(all.begin(), all.end(), [](const Try& a, const Try& b) {
            if (a.j.open.empty() != b.j.open.empty()) return a.j.open.empty();
            if (a.j.wrong != b.j.wrong) return a.j.wrong < b.j.wrong;
            if (a.j.against != b.j.against) return a.j.against < b.j.against;
            return a.j.score > b.j.score;
        });
        vector<char> busy(path.size(), 0);
        size_t done = 0;
        for (Try& t : all) {
            if (!t.j.open.empty()) break;
            if (busy[t.X >> 1] || busy[t.Y >> 1]) continue;
            busy[t.X >> 1] = busy[t.Y >> 1] = 1;
            merge(t.X, t.Y, t.j, static_cast<int>(made.size()));
            made.push_back(t.j);
            ++done;
        }
        if (!done) { for (Try& t : all) left.push_back(t.j); return; }
    }
}

vector<double> Layout::learnGaps(const vector<Pairing>& joins) const {
    const size_t n = gapLaw.size();
    vector<vector<double>> each;
    vector<double> flat(n, 1.0 / static_cast<double>(n)), g(flat);
    for (const Pairing& j : joins) {
        vector<Seen> v;
        for (const int i : w.at[j.x]) {
            const Link& l = w.links[i];
            if (use[i] && l.p > 0.5f && ((l.a == j.x && l.b == j.y) || (l.a == j.y && l.b == j.x))) v.push_back({l.a == j.x ? l.u : l.v, l.a == j.x ? l.v : l.u, i});
        }
        if (v.empty() && j.letters <= 0) continue;
        vector<double> t = places(v, j.x, j.y, w.length(j.x), w.length(j.y), true);
        const double top = *std::max_element(t.begin(), t.end());
        for (size_t i = 0; i < n; ++i) t[i] = std::pow(10.0, t[i] - top) / std::max(1e-12, gapLaw[i]);
        each.push_back(std::move(t));
    }
    if (each.empty()) return flat;
    const double wide = std::max(1.0, 0.1 * law.readLength);
    const int w3 = static_cast<int>(3 * wide);
    for (int round = 0; round < 30; ++round) {
        vector<double> sum(n, 0), smooth(n, 0);
        for (const auto& t : each) {
            double all = 0;
            for (size_t i = 0; i < n; ++i) all += t[i] * g[i];
            if (all > 0) for (size_t i = 0; i < n; ++i) sum[i] += t[i] * g[i] / all;
        }
        double all = 0;
        for (int i = 0; i < static_cast<int>(n); ++i) {
            double k = 0;
            for (int j = std::max(0, i - w3); j <= std::min(static_cast<int>(n) - 1, i + w3); ++j) { const double e = std::exp(-0.5 * (i - j) * (i - j) / (wide * wide)); smooth[i] += e * sum[j]; k += e; }
            smooth[i] = smooth[i] / k + 1.0 / static_cast<double>(n);        // one join of any width
            all += smooth[i];
        }
        for (size_t i = 0; i < n; ++i) g[i] = smooth[i] / all;
    }
    return g;
}

}  // namespace

// ---- what evidence is worth ------------------------------------------------------------------------------------------------------------------
namespace {
// How rarely a right join looks as bad as this: -log10 of the share.
double strange(const vector<double>& ranks, double v) {
    const auto n = static_cast<double>(ranks.size());
    const auto worse = static_cast<double>(ranks.end() - std::lower_bound(ranks.begin(), ranks.end(), v));
    return -std::log10((worse + 1) / (n + 1));
}
}  // namespace

void Teacher::learn(const vector<Signs>& a, const vector<Signs>& b, bool bothWays) {
    ranks.assign(kSigns, {});
    weight.assign(kSigns, 0);
    base = std::log((static_cast<double>(b.size()) + 0.5) / (static_cast<double>(a.size()) + 0.5));
    for (int k = 0; k < kSigns; ++k) {
        for (const Signs& s : a) ranks[k].push_back(s[k]);
        ::steady::sort(ranks[k].begin(), ranks[k].end());
    }
    if (a.empty() || b.empty()) return;
    const double even = base;                      // both sets count as much as the smaller one while the weights are sought
    base = 0;
    const double small = static_cast<double>(std::min(a.size(), b.size()));
    vector<Signs> z;
    vector<double> y, c;
    for (const bool second : {false, true})
        for (const Signs& s : second ? b : a) {
            Signs t{};
            for (int k = 0; k < kSigns; ++k) t[k] = strange(ranks[k], s[k]);
            z.push_back(t);
            y.push_back(second);
            c.push_back(small / static_cast<double>((second ? b : a).size()));
        }
    // Newton's steps
    for (int round = 0; round < 100; ++round) {
        std::array<std::array<double, kSigns + 2>, kSigns + 1> m{};
        for (size_t i = 0; i < z.size(); ++i) {
            double t = base;
            for (int k = 0; k < kSigns; ++k) t += weight[k] * z[i][k];
            const double p = 1 / (1 + std::exp(-t)), h = c[i] * std::max(1e-9, p * (1 - p)), g = c[i] * (y[i] - p);
            for (int e = 0; e <= kSigns; ++e) {
                const double ze = e < kSigns ? z[i][e] : 1;
                m[e][kSigns + 1] += g * ze;
                for (int f = 0; f <= kSigns; ++f) m[e][f] += h * ze * (f < kSigns ? z[i][f] : 1);
            }
        }
        for (int e = 0; e < kSigns; ++e) { m[e][e] += 1; m[e][kSigns + 1] -= weight[e]; }
        m[kSigns][kSigns] += 1e-6;
        for (int e = 0; e < kSigns; ++e)
            if (!bothWays && weight[e] <= 0 && m[e][kSigns + 1] <= 0) { for (int f = 0; f <= kSigns; ++f) m[e][f] = m[f][e] = 0; m[e][e] = 1; m[e][kSigns + 1] = 0; }
        for (int e = 0; e <= kSigns; ++e) {
            int p = e;
            for (int r = e + 1; r <= kSigns; ++r) if (std::fabs(m[r][e]) > std::fabs(m[p][e])) p = r;
            std::swap(m[e], m[p]);
            for (int r = 0; r <= kSigns; ++r) {
                if (r == e || m[e][e] == 0) continue;
                const double q = m[r][e] / m[e][e];
                for (int f = e; f <= kSigns + 1; ++f) m[r][f] -= q * m[e][f];
            }
        }
        double moved = 0;
        for (int e = 0; e <= kSigns; ++e) {
            const double d = m[e][e] == 0 ? 0 : m[e][kSigns + 1] / m[e][e];
            double& v = e < kSigns ? weight[e] : base;
            const double before = v;
            v += std::max(-1.0, std::min(1.0, d));
            if (e < kSigns && !bothWays) v = std::max(0.0, v);
            moved = std::max(moved, std::fabs(v - before));
        }
        if (moved < 1e-6) break;
    }
    base += even;
}

double Teacher::odds(const Signs& s) const {
    double t = base;
    for (int k = 0; k < static_cast<int>(weight.size()); ++k) if (!ranks[k].empty()) t += weight[k] * strange(ranks[k], s[k]);
    return t;
}

// ---- the letters of a gap ---------------------------------------------------------------------------------------------------------------------
namespace {
// The share of reads whose letters beyond an end are not those that follow there: two that hang over the same joined end say different things.
double learnForeign(const vector<Pairing>& joins, const World& w, const Law& law) {
    const size_t least = static_cast<size_t>(std::ceil(2 * kBar / std::log10(4.0)));    // so many letters tell the same from another
    double pairs = 0, differ = 0;
    for (const Pairing& j : joins)
        for (const int e : {j.x, j.y}) {
            vector<const vector<uint8_t>*> r;
            for (const auto& x : w.beyond[e].reads) if (x.size() >= least) r.push_back(&x);
            for (size_t i = 1; i < r.size(); ++i) {
                double same = 0;
                for (size_t k = 0; k < std::min(r[i - 1]->size(), r[i]->size()); ++k) {
                    const uint8_t a = (*r[i - 1])[k], b = (*r[i])[k];
                    if (!a || !b) continue;
                    const double wrong = law.error[a >> 2] + law.error[b >> 2];
                    same += (a & 3) == (b & 3) ? std::log10(4 * std::max(0.25, 1 - wrong)) : std::log10(4 * std::min(0.75, wrong) / 3);
                }
                ++pairs;
                differ += same < 0;
            }
        }
    return std::min(0.5, (differ + 0.5) / (pairs + 1) / 2);              // one of the two is wrong
}

// The letters beyond an end, outwards, that are proven although every read may be a foreign one there.
string proven(const Beyond& b, const Law& law, double foreign) {
    string r;
    for (size_t i = 0; i < b.p.size(); ++i) {
        std::array<double, 4> p{{1, 1, 1, 1}};
        for (const auto* list : {&b.reads, &b.mates})
        for (const auto& x : *list) {
            if (x.size() <= i || !x[i]) continue;
            const double e = law.error[x[i] >> 2];
            for (int o = 0; o < 4; ++o) p[o] *= (1 - foreign) * (o == (x[i] & 3) ? 1 - e : e / 3) + foreign / 4;
            const double top = *std::max_element(p.begin(), p.end());
            for (double& v : p) v /= top;
        }
        const size_t o = static_cast<size_t>(std::max_element(p.begin(), p.end()) - p.begin());
        r += 1 - p[o] / (p[0] + p[1] + p[2] + p[3]) < kProven ? "ACGT"[o] : 'N';
    }
    return r;
}

// Fills j.text: a letter where it is wrong with less than kProven, else N.
void write(Pairing& j, const World& w, const Law& law, double foreign) {
    const auto &bx = w.beyond[j.x].p, &by = w.beyond[j.y].p;
    j.text.clear();
    j.cut = j.trim = 0;
    auto letter = [&](const std::array<double, 4>& p) {
        int b = 0;
        double sum = 0;
        for (int o = 0; o < 4; ++o) { sum += p[o]; if (p[o] > p[b]) b = o; }
        return sum > 0 && 1 - p[b] / sum < kProven ? "ACGT"[b] : 'N';
    };
    if (j.spread == 0 && j.gap <= 0) {
        j.cut = -j.gap;
        const string x = (j.x & 1) ? w.seq[j.x >> 1] : endstate::rc(w.seq[j.x >> 1]), y = (j.y & 1) ? endstate::rc(w.seq[j.y >> 1]) : w.seq[j.y >> 1];
        const size_t n = static_cast<size_t>(j.cut);
        if (n > std::min(x.size(), y.size())) return;
        string both = y.substr(0, n);                         // the two ends lie on top of each other: where they differ the reads of both decide
        for (size_t i = 0; i < n; ++i) {
            const char o = x[x.size() - n + i];
            if (both[i] == o) continue;
            j.trim = j.cut;
            const auto &tx = w.tip[j.x], &ty = w.tip[j.y];
            if (both[i] == 'N' || o == 'N') { if (o != 'N') both[i] = o; continue; }
            std::array<double, 4> p{{0, 0, 0, 0}};
            for (int b = 0; b < 4; ++b) p[b] = (n - 1 - i < tx.size() ? tx[n - 1 - i][b] : 0) + (i < ty.size() ? ty[i][3 - b] : 0);
            const double top = *std::max_element(p.begin(), p.end());
            for (double& v : p) v = std::pow(10.0, v - top);
            both[i] = letter(p);
        }
        if (j.trim) j.text = both;
        return;
    }
    if (j.spread == 0) {
        for (int i = 0; i < j.gap; ++i) {
            std::array<double, 4> p{{1, 1, 1, 1}};
            if (i < static_cast<int>(bx.size())) for (int o = 0; o < 4; ++o) p[o] *= bx[i][o];
            const int k = j.gap - 1 - i;
            if (k < static_cast<int>(by.size())) for (int o = 0; o < 4; ++o) p[o] *= by[k][3 - o];
            j.text += letter(p);
        }
        return;
    }
    // The width is not proven: no more letters than surely fit in, and N for the rest.
    string a = proven(w.beyond[j.x], law, foreign), b = proven(w.beyond[j.y], law, foreign);
    for (char& o : b) o = endstate::comp(o);
    const size_t room = static_cast<size_t>(std::max(0, j.least));
    while (a.size() + b.size() > room) (a.size() > b.size() ? a : b).pop_back();
    while (!a.empty() && a.back() == 'N') a.pop_back();
    while (!b.empty() && b.back() == 'N') b.pop_back();
    std::reverse(b.begin(), b.end());
    j.text = a + string(static_cast<size_t>(std::max(kOpenGap, j.gap - static_cast<int>(a.size() + b.size()))), 'N') + b;
}
}  // namespace

// ---- all of it ----------------------------------------------------------------------------------------------------------------------------------
Answer ask(const vector<string>& contigs, const vector<char>& closed, const std::function<oneplace::PairSource()>& open, int threads, const endstate::Learning& way) {
    Answer a;
    const oneplace::Graph none;
    World real;
    {
        const State s = endstate::makeState(contigs, closed, none, open, threads, way);
        a.law = learnLaw(s);
        if (!a.law.usable) { a.idle = "too few pairs inside the longest contigs to know their lengths"; return a; }
        real = look(s, a.law);
    }
    const Law& law = a.law;
    Lesson& t = a.lesson;
    // the gaps of this sample, from the joins that nobody has judged yet
    const vector<double> flat(static_cast<size_t>(law.readLength + law.reach), 1.0 / (law.readLength + law.reach));
    vector<double> gaps;
    { Layout l(real, law, flat, nullptr, false); l.run({}, 1); gaps = l.learnGaps(l.made); }
    { double sum = 0; while (sum < 0.5 && t.medianGap < static_cast<int>(gaps.size())) sum += gaps[t.medianGap++]; t.medianGap -= law.readLength + 1; }
    // What the ends look like at which nothing is seen, and those that are joined: at the open places, and in the trial.
    struct Ends { vector<Signs> empty, joined; } openEnds, cutEnds;
    vector<Signs> good, bad, astray;                  // right ones; false evidence; wrong though it is not false: a neighbour skipped, or the next but one
    vector<Pairing> blind;
    auto endSigns = [&](const World& w, int e) {
        Signs s{};
        s[2] = w.region[e].dirt; s[3] = w.region[e].twin; s[4] = w.region[e].depth;
        s[5] = -std::log10(static_cast<double>(std::min(w.length(e), law.reach)));
        return s;
    };
    {
        Layout l(real, law, gaps, nullptr, false);
        l.run({}, 1);
        const vector<char> seen = l.seen();
        for (int e = 0; e < real.ends(); ++e) {
            if (real.closed[e >> 1]) continue;
            ++t.openEnds;
            if (seen[e] < 2) (seen[e] ? openEnds.joined : openEnds.empty).push_back(endSigns(real, e));
        }
        blind = l.made;
        t.seen = blind.size();
    }
    for (uint64_t round = 0; round < kRounds && bad.size() < static_cast<size_t>(oneplace::kLossRatio); ++round) {
        const Trial trial = cutOpen(contigs, closed, law, gaps, kCuts, round);
        ++t.rounds;
        t.pieces += trial.pieces.size();
        t.cuts += trial.cuts;
        const State s = endstate::makeState(trial.seq, {}, none, open, threads, way);
        const Key key(trial, law.reach, contigs);
        const Hidden h(s, trial, key, real, law);
        t.hidden += h.crossing;
        t.thinned += h.thinned;
        const World w = look(s, law, [&](const Fragment& f) { return h.of[&f - s.fragments.data()] != 0; });
        std::set<std::pair<int, int>> falseOnes;
        for (const bool falseOnly : {true, false}) {
            Layout l(w, law, gaps, &key, falseOnly);
            l.run({}, 1);
            if (falseOnly) {
                const vector<char> seen = l.seen();
                for (int e = 0; e < w.ends(); ++e) if (key.cut(e) && key.on(e) > law.reach) { ++t.ends; if (!seen[e]) cutEnds.empty.push_back(endSigns(w, e)); }
            }
            for (const Pairing& j : l.made) {
                int g = 0;
                const Known k = key.ask(j.x, j.y, &g);
                if (k == Known::Open) continue;
                if (falseOnly) { if (k == Known::Wrong) { ++t.falseOnes; bad.push_back(j.signs); falseOnes.insert(std::minmax(j.x, j.y)); } continue; }
                ++(k == Known::Right ? t.right : t.wrong);
                if (k == Known::Wrong && !falseOnes.count(std::minmax(j.x, j.y))) astray.push_back(j.signs);
                if (k == Known::Right && j.spread == 0) {
                    ++t.widths;
                    if (j.gap != g) ++t.widthsWrong;
                    else if (g > 0) {
                        Pairing told = j;
                        write(told, w, law, 0);
                        const Piece &p = trial.pieces[j.x >> 1], &q = trial.pieces[j.y >> 1];
                        const string truth = (j.x & 1) ? contigs[p.contig].substr(p.to, g) : p2::reverseComplement(contigs[p.contig].substr(q.to, g));
                        for (int i = 0; i < g; ++i) if (told.text[i] != 'N' && code(truth[i]) < 4) { ++t.letters; t.lettersWrong += told.text[i] != truth[i]; }
                    }
                }
                if (k == Known::Right) { good.push_back(j.signs); for (const int e : {j.x, j.y}) cutEnds.joined.push_back(endSigns(w, e)); }
            }
        }
    }
    if (good.empty() || cutEnds.empty.empty()) { t.idle = "no known place could be asked"; return a; }
    // One more, that looks like the best: what was not seen is not impossible.
    Signs best = good[0];
    for (const Signs& s : good) for (int k = 0; k < kSigns; ++k) best[k] = std::min(best[k], s[k]);
    bad.push_back(best);
    Teacher teach, order, atOpen, atCut;
    teach.learn(good, bad, false);
    teach.base += std::log(1 + 1 / std::sqrt(static_cast<double>(bad.size())));      // a count is not better known than this
    order.learn(good, astray, false);
    t.astray = astray.size();
    // Cut ends are not like open ones. False evidence makes a join only where the true neighbour is not seen (else there are two); so the odds
    // of the trial are corrected by how much more often nothing is seen at open ends of this kind than at cut ones, against joined ones.
    atOpen.learn(openEnds.joined, openEnds.empty, true);
    atCut.learn(cutEnds.joined, cutEnds.empty, true);
    t.empty = openEnds.empty.size();
    t.weight = teach.weight;
    t.order = order.weight;
    t.place = atOpen.weight;
    auto harder = [&](int e) { const Signs s = endSigns(real, e); return std::exp(atOpen.odds(s) - atCut.odds(s)); };
    auto judge = [&](Pairing& j) {
        const double o = std::exp(teach.odds(j.signs)) * (harder(j.x) + harder(j.y)) / 2 + std::exp(order.odds(j.signs));
        return o / (1 + o);
    };
    for (Pairing& j : blind) { j.wrong = judge(j); t.expected += j.wrong; }
    Layout l(real, law, gaps, nullptr, false);
    l.run(judge, barRisk());
    t.foreign = learnForeign(l.made, real, law);
    // The trial also says whether widths and letters that are called sure are: if not, none is written.
    auto holds = [](size_t wrong, size_t all, double risk) { return (static_cast<double>(wrong) + 0.5) / (static_cast<double>(all) + 1) < risk; };
    const bool sure = holds(t.widthsWrong, t.widths, barRisk()) && holds(t.lettersWrong, t.letters, kProven);
    for (Pairing& j : l.made) {
        if (!sure) { j.spread = std::max(1.0, j.spread); j.least = 0; }
        write(j, real, law, t.foreign);
    }
    a.joins = l.made;
    a.joins.insert(a.joins.end(), l.left.begin(), l.left.end());
    return a;
}

Decided solve(const vector<string>& contigs, const vector<char>& closed, const std::function<oneplace::PairSource()>& open, int threads, const endstate::Learning& way) {
    const Answer a = ask(contigs, closed, open, threads, way);
    Decided r;
    r.idle = a.idle;
    if (!r.idle.empty()) return r;
    const Law& l = a.law;
    const Lesson& t = a.lesson;
    r.log.push_back(say("learned library reach=%d read=%d pairs_per_base=%.4g false_pairs=%ld per_place=%.3g depth=%.1f dirt=%.2f median_gap=%d", l.reach, l.readLength, l.perBase, l.strays, l.falsePair, l.depth, l.dirt, t.medianGap));
    r.log.push_back(say("learned trial rounds=%zu pieces=%zu cuts=%zu crossing_hidden=%zu thinned=%zu right=%zu wrong=%zu false_evidence=%zu of %zu ends other=%zu", t.rounds, t.pieces, t.cuts, t.hidden, t.thinned, t.right,
                        t.wrong, t.falseOnes, t.ends, t.astray));
    r.idle = t.idle;
    if (!r.idle.empty()) return r;
    r.log.push_back(say("learned trial widths_called_sure=%zu wrong=%zu letters_written=%zu wrong=%zu", t.widths, t.widthsWrong, t.letters, t.lettersWrong));
    r.log.push_back(say("learned open_ends=%zu nothing_seen=%zu joins_seen=%zu false_ones_expected=%.2f foreign_tails=%.4f", t.openEnds, t.empty, t.seen, t.expected, t.foreign));
    auto weights = [&](const char* what, const vector<double>& v) {
        string x = string("learned ") + what;
        for (size_t k = 0; k < v.size(); ++k) x += say(" %s=%.2f", signName(static_cast<int>(k)), v[k]);
        r.log.push_back(x);
    };
    weights("signs_of_false_evidence", t.weight);
    weights("signs_of_a_wrong_order", t.order);
    weights("open_ends_without_a_neighbour", t.place);
    auto end = [&](int e) { return std::to_string((e >> 1) + 1) + ((e & 1) ? ":R" : ":L"); };
    for (const Pairing& j : a.joins) {
        string x = say("place a=%s b=%s gap=%d spread=%.0f links=%d against=%d letters=%.1f score=%.1f wrong=%.2g", end(j.x).c_str(), end(j.y).c_str(), j.gap, j.spread, j.links, j.against, j.letters, j.score, j.wrong);
        for (int k = 0; k < kSigns; ++k) x += say(" %s=%.2f", signName(k), j.signs[k]);
        r.log.push_back(x + " -> " + (j.open.empty() ? j.spread == 0 ? "joined" : "linked" : "open: " + j.open));
        if (!j.open.empty() && !j.torn) continue;
        Join m;
        m.a = j.x;
        m.b = j.y;
        m.gap = j.gap;
        m.exact = j.spread == 0;
        m.spread = j.spread;
        if (j.torn) { r.torn.push_back(std::move(m)); continue; }
        m.p = 1 - j.wrong;
        if (m.exact) { m.trimA = j.trim; m.trimB = j.cut; m.text = j.text; m.pGap = j.sure; }
        (m.exact ? r.joins : r.links).push_back(std::move(m));
    }
    // A sample can be too thin or too foul for any place to be sure. Then nothing is joined, and this line says why.
    double least = 1;
    for (const Pairing& j : a.joins) least = std::min(least, j.wrong);
    r.log.push_back(say("sum places=%zu sure=%zu surest_is_wrong_with=%.2g allowed=%.2g%s", a.joins.size(), r.joins.size() + r.links.size(), least, barRisk(),
                        r.joins.empty() && r.links.empty() ? ": no place is sure enough, nothing is joined" : ""));
    return r;
}

}  // namespace trial
}  // namespace secondlayer
}  // namespace ts
