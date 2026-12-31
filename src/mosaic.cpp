// See mosaic.h.
#include "mosaic.h"
#include "steady_sort.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <future>
#include <map>
#include <unordered_map>
#include <unordered_set>

#include "envflags.h"
#include "rule_count.h"
#include "second_layer_parallel.h"
#include "util.h"

namespace ts {
namespace mosaic {

using std::string;
using std::vector;

int mode() { return static_cast<int>(env::integer("TESSERACT_MOSAIC", 0)); }

namespace {

constexpr int kFar = 5000;       // no pair is longer
constexpr int kWord = 21;        // of a read, that finds its places
constexpr int kStep = 7;         // between two words
constexpr int kMany = 400;       // places of one word
constexpr int kPlaces = 12;      // places of one pair
constexpr double kWall = 10;     // bits against the rest of a read before it counts as not fitting
constexpr double kSpeaks = 4;    // bits a molecule needs on each side to be counted at all
constexpr int kNarrow = 128;     // the narrowest stretch whose depth is asked
constexpr double kTop = 20;      // bits, the most one letter says

inline int code(char c) {
    switch (c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1; case 'G': case 'g': return 2; case 'T': case 't': return 3; default: return 4; }
}
inline uint64_t mix(uint64_t x) {
    x ^= x >> 31; x *= 0x7fb5d329728ea185ULL; x ^= x >> 27; x *= 0x81dadef4bc2dd44dULL; return x ^ x >> 33;
}

using secondlayer::parallel;

// ---- where a read stands ----------------------------------------------------------------------------------

struct Bits { double hit[64], miss[64]; };                  // log2 of P(letter | the contig's letter) / 0.25, by quality

struct Hit {
    int target, pos;                                        // the read's first letter on the contig; may lie outside
    int from, to;                                           // the part of the read that fits
    uint8_t rev;
    float fit, left, right;                                 // bits: of that part; against the rest before and behind it
};

struct Index {
    vector<uint8_t> text;                                   // all contigs, 5 behind each
    vector<uint32_t> start, block, head, at, tag;

    Index(const vector<string>& contigs, int threads) {
        start.push_back(0);
        for (const string& s : contigs) start.push_back(static_cast<uint32_t>(start.back() + s.size() + 1));
        text.resize(start.back());
        parallel(contigs.size(), threads, [&](size_t c) {
            uint8_t* t = text.data() + start[c];
            for (char x : contigs[c]) *t++ = static_cast<uint8_t>(code(x));
            *t = 5;
        });
        block.resize(text.size() / 256 + 2);
        uint32_t j = 0;
        for (size_t b = 0; b < block.size(); ++b) { while (j + 2 < start.size() && start[j + 1] <= b * 256) ++j; block[b] = j; }
        constexpr uint32_t kHeads = 1u << 22;
        head.assign(kHeads + 1, 0);
        const uint32_t parts = static_cast<uint32_t>(std::max(1, threads));
        for (int turn = 0; turn < 2; ++turn) {              // every thread goes along the whole text for its own share of the words
            parallel(parts, threads, [&](size_t part) {
                const uint32_t from = static_cast<uint32_t>(kHeads * uint64_t{part} / parts), to = static_cast<uint32_t>(kHeads * uint64_t{part + 1} / parts);
                uint64_t k = 0;
                int good = 0;
                for (size_t i = 0; i < text.size(); ++i) {
                    if (text[i] > 3) { good = 0; continue; }
                    k = (k << 2 | text[i]) & ((1ULL << 2 * kWord) - 1);
                    if (++good < kWord) continue;
                    const uint64_t h = mix(k);
                    const uint32_t b = static_cast<uint32_t>(h >> 42);
                    if (b < from || b >= to) continue;
                    if (!turn) { ++head[b + 1]; continue; }
                    at[head[b]] = static_cast<uint32_t>(i + 1 - kWord);
                    tag[head[b]++] = static_cast<uint32_t>(h);
                }
            });
            if (!turn) {
                for (size_t b = 0; b + 1 < head.size(); ++b) head[b + 1] += head[b];
                at.resize(head.back());
                tag.resize(head.back());
            } else {
                for (size_t b = head.size() - 1; b; --b) head[b] = head[b - 1];
                head[0] = 0;
            }
        }
    }
    int target(uint32_t g) const { uint32_t j = block[g / 256]; while (start[j + 1] <= g) ++j; return static_cast<int>(j); }
    int length(int t) const { return static_cast<int>(start[t + 1] - 1 - start[t]); }
    template <class F> void find(const uint8_t* q, F f) const {
        uint64_t k = 0;
        for (int i = 0; i < kWord; ++i) { if (q[i] > 3) return; k = k << 2 | q[i]; }
        const uint64_t h = mix(k);
        const uint32_t b = static_cast<uint32_t>(h >> 42);
        int n = 0;
        for (uint32_t i = head[b]; i < head[b + 1]; ++i) if (tag[i] == static_cast<uint32_t>(h)) { if (++n > kMany) return; f(at[i]); }
    }
};

struct Read { vector<uint8_t> base[2], qual[2]; int n = 0; };   // on both strands

void lay(const string& s, const string& q, Read& r) {
    r.n = static_cast<int>(s.size());
    for (int x = 0; x < 2; ++x) { r.base[x].resize(r.n); r.qual[x].resize(r.n); }
    for (int i = 0; i < r.n; ++i) {
        const int c = code(s[i]), k = i < static_cast<int>(q.size()) ? std::max(1, std::min(63, q[i] - 33)) : 20;
        r.base[0][i] = static_cast<uint8_t>(c);
        r.base[1][r.n - 1 - i] = static_cast<uint8_t>(c > 3 ? 4 : 3 - c);
        r.qual[0][i] = r.qual[1][r.n - 1 - i] = static_cast<uint8_t>(k);
    }
}

// Without gaps: a read of a text with a letter more or less fits up to there, and that is what is asked.
void place(const Index& X, const Bits& B, const Read& r, vector<Hit>& out) {
    out.clear();
    if (r.n < kWord) return;
    vector<int64_t> d;
    for (int s = 0; s < 2; ++s) {
        d.clear();
        for (int w = 0;; w += kStep) {
            w = std::min(w, r.n - kWord);
            X.find(r.base[s].data() + w, [&](uint32_t g) { d.push_back((static_cast<int64_t>(X.target(g)) << 40) + g - w + 100000); });
            if (w >= r.n - kWord) break;
        }
        ::steady::sort(d.begin(), d.end());
        d.erase(std::unique(d.begin(), d.end()), d.end());
        for (const int64_t x : d) {
            const int t = static_cast<int>(x >> 40);
            const int64_t g = (x & ((1LL << 40) - 1)) - 100000, p = g - X.start[t];
            const int lo = static_cast<int>(std::max<int64_t>(0, -p)), hi = static_cast<int>(std::min<int64_t>(r.n, X.length(t) - p));
            double best = 0, sum = 0, all = 0, before = 0, bestBefore = 0;
            int from = lo, bestFrom = lo, bestTo = lo;
            for (int i = lo; i < hi; ++i) {
                const uint8_t a = r.base[s][i], b = X.text[g + i];
                if (a > 3 || b > 3) continue;
                if (sum <= 0) { sum = 0; from = i; before = all; }
                const double v = a == b ? B.hit[r.qual[s][i]] : B.miss[r.qual[s][i]];
                sum += v;
                all += v;
                if (sum > best) { best = sum; bestFrom = from; bestTo = i + 1; bestBefore = before; }
            }
            if (best < 2 * kWord - 4) continue;             // less than the word that led here
            Hit h;
            h.target = t; h.pos = static_cast<int>(p); h.from = bestFrom; h.to = bestTo; h.rev = static_cast<uint8_t>(s);
            h.fit = static_cast<float>(best); h.left = static_cast<float>(-bestBefore); h.right = static_cast<float>(-(all - bestBefore - best));
            out.push_back(h);
        }
    }
    ::steady::sort(out.begin(), out.end(), [](const Hit& a, const Hit& b) {
        return a.fit != b.fit ? a.fit > b.fit : a.target != b.target ? a.target < b.target : a.pos != b.pos ? a.pos < b.pos : a.rev < b.rev;
    });
}

struct Frame { int i, j; double v; };                       // place i of the first mate and j of the other, -1: none; bits

vector<Frame> frames(const vector<Hit>* h, const Read* r, int reach) {
    vector<Frame> f;
    const size_t n0 = std::min<size_t>(200, h[0].size()), n1 = std::min<size_t>(200, h[1].size());
    for (size_t a = 0; a < n0; ++a)
        for (size_t b = 0; b < n1; ++b) {
            const Hit &x = h[0][a], &y = h[1][b];
            if (x.target != y.target || x.rev == y.rev) continue;
            const Hit &fwd = x.rev ? y : x, &back = x.rev ? x : y;
            const int insert = back.pos + (x.rev ? r[0].n : r[1].n) - fwd.pos;
            if (insert < 20 || insert > reach || back.pos + back.to < fwd.pos + fwd.from) continue;
            f.push_back({static_cast<int>(a), static_cast<int>(b), static_cast<double>(x.fit) + y.fit + 8});   // that they face each other at a fitting distance is no chance
        }
    for (size_t a = 0; a < std::min<size_t>(n0, kPlaces); ++a) f.push_back({static_cast<int>(a), -1, h[0][a].fit});
    for (size_t b = 0; b < std::min<size_t>(n1, kPlaces); ++b) f.push_back({-1, static_cast<int>(b), h[1][b].fit});
    std::stable_sort(f.begin(), f.end(), [](const Frame& a, const Frame& b) { return a.v > b.v; });
    return f;
}

// ---- molecules on a contig ----------------------------------------------------------------------------------

struct Diff { int pos; uint8_t letter, bits; };

struct Molecule {                                           // [0]: the mate that reads along the contig, [1]: the one that reads back
    int a[2] = {0, 0}, b[2] = {0, 0};                       // the parts that fit; empty: does not stand here
    int wallL[2] = {-1, -1}, wallR[2] = {-1, -1};           // the first letter before and behind them, where the rest does not fit
    uint8_t letterL[2] = {4, 4}, letterR[2] = {4, 4};       // what the read shows there
    uint8_t lostL = 0, lostR = 0;                           // the other mate fits nowhere near; it should stand on this side
    uint32_t diff = 0;                                      // single letters that differ: first those of [0], then of [1]
    uint16_t n0 = 0, n = 0;
    uint64_t name = 0;                                      // the same for copies of one molecule
    bool has(int t) const { return b[t] > a[t]; }
    int start() const { return has(0) ? (has(1) ? std::min(a[0], a[1]) : a[0]) : a[1]; }
    int end() const { return has(0) ? (has(1) ? std::max(b[0], b[1]) : b[0]) : b[1]; }
};

struct Found { vector<std::pair<int, Molecule>> molecules; vector<Diff> diffs; };

struct Tally { double seen[64] = {}, wrong[64] = {}, asked = 0, strange = 0; vector<int> inserts; };
constexpr int kRims = 4;                                    // how far from the ends of the contigs: 2500, 1250, ...

uint64_t nameOf(const Read* r) {
    uint64_t v[2] = {0, 0};
    for (int m = 0; m < 2; ++m) for (int k = 0; k < std::min(20, r[m].n); ++k) v[m] = v[m] * 5 + r[m].base[0][k];
    return mix(std::min(v[0], v[1])) ^ mix(std::max(v[0], v[1]) + 77);
}

// Pairs well inside long contigs, with one clear place: letters that are wrong, the lengths, and pairs that tie what does not belong together.
void teach(const Index& X, const Read* r, const vector<Hit>* h, const vector<Frame>& f, int rim, Tally& t) {
    auto clear = [&](int m) { return !h[m].empty() && (h[m].size() < 2 || h[m][1].fit < h[m][0].fit - kTop); };
    auto inside = [&](int m) { return h[m][0].pos >= 2 * rim && h[m][0].pos + r[m].n <= X.length(h[m][0].target) - 2 * rim; };
    auto rest = [&](const Hit& x) { return x.left + x.right; };
    // Strange is every pair that its contig does not explain, also one that stands together and whose letters stop fitting. Where contigs hold
    // the reads of several copies there are many of these, and a few molecules that leave or come say less there.
    const Frame& best = f[0];
    const bool pair = best.i >= 0 && best.j >= 0;
    if (clear(0) && clear(1) && inside(0) && inside(1)) { ++t.asked; if (!pair || rest(h[0][0]) > kTop || rest(h[1][0]) > kTop) ++t.strange; }
    if (!pair || (f.size() > 1 && f[1].i >= 0 && f[1].j >= 0 && f[1].v > best.v - kTop)) return;
    const Hit* z[2] = {&h[0][best.i], &h[1][best.j]};
    const int length = X.length(z[0]->target), p = std::min(z[0]->pos, z[1]->pos);
    if (p < rim || p > length - 2 * rim || rest(*z[0]) + rest(*z[1]) > kWall) return;
    t.inserts.push_back(z[0]->rev ? z[0]->pos + r[0].n - z[1]->pos : z[1]->pos + r[1].n - z[0]->pos);
    for (int m = 0; m < 2; ++m)
        for (int k = z[m]->from; k < z[m]->to; ++k) {
            const uint8_t a = r[m].base[z[m]->rev][k], b = X.text[X.start[z[m]->target] + z[m]->pos + k];
            if (a > 3 || b > 3) continue;
            const int q = r[m].qual[z[m]->rev][k];
            t.seen[q] += 1;
            t.wrong[q] += a != b;
        }
}

void settle(const Index& X, const Bits& B, const Read* r, const vector<Hit>* h, const vector<Frame>& f, Found& out) {
    const uint64_t name = nameOf(r);
    bool pair = false;                                      // the mates stand together somewhere
    for (const Frame& x : f) if (x.v > f[0].v - kWall && x.i >= 0 && x.j >= 0) pair = true;
    int kept = 0;
    for (const Frame& x : f) {
        const bool both = x.i >= 0 && x.j >= 0;
        if (kept >= kPlaces) break;
        if (pair ? (!both || x.v < f[0].v - kWall) : (both || x.v < h[x.i >= 0 ? 0 : 1][0].fit - kWall)) continue;
        ++kept;
        Molecule m;
        m.name = name;
        m.diff = static_cast<uint32_t>(out.diffs.size());
        const Hit* z[2] = {x.i >= 0 ? &h[0][x.i] : nullptr, x.j >= 0 ? &h[1][x.j] : nullptr};
        int c = -1;
        for (int s = 0; s < 2; ++s) {
            for (int w = 0; w < 2; ++w) {
                if (!z[w] || z[w]->rev != s) continue;
                const Hit &H = *z[w], *other = z[1 - w];
                c = H.target;
                m.a[s] = H.pos + H.from;
                m.b[s] = H.pos + H.to;
                for (int k = H.from; k < H.to; ++k) {
                    const uint8_t a = r[w].base[s][k], b = X.text[X.start[c] + H.pos + k];
                    const int q = r[w].qual[s][k];
                    if (a < 4 && b < 4 && a != b) out.diffs.push_back({H.pos + k, a, static_cast<uint8_t>(std::min(60.0, B.hit[q] - B.miss[q]))});
                }
                const int l = m.a[s] - 1, e = m.b[s];       // behind the far end of the molecule stands adapter
                if (H.left >= kWall && l >= 0 && !(s == 1 && other && l <= other->pos + other->from)) { m.wallL[s] = l; m.letterL[s] = r[w].base[s][H.from - 1]; }
                if (H.right >= kWall && e < X.length(c) && !(s == 0 && other && e >= other->pos + other->to - 1)) { m.wallR[s] = e; m.letterR[s] = r[w].base[s][H.to]; }
            }
            if (!s) m.n0 = static_cast<uint16_t>(out.diffs.size() - m.diff);
        }
        if (!both) {
            const int w = x.i >= 0 ? 0 : 1;
            if (r[1 - w].n >= kWord) (z[w]->rev ? m.lostL : m.lostR) = 1;
        }
        m.n = static_cast<uint16_t>(out.diffs.size() - m.diff);
        out.molecules.push_back({c, m});
    }
}

struct Laid { vector<vector<Molecule>> molecules; vector<vector<Diff>> diffs; };   // by contig

bool layAll(const vector<string>& contigs, const std::function<oneplace::PairSource()>& open, int threads, Library& L, Laid& out) {
    const Index X(contigs, threads);
    Bits B;
    L.wrong.resize(64);
    for (int q = 0; q < 64; ++q) L.wrong[q] = std::pow(10, -q / 10.0);
    auto setBits = [&] {
        for (int q = 0; q < 64; ++q) {
            const double e = std::min(0.74, std::max(1e-5, L.wrong[q]));
            B.hit[q] = std::log2((1 - e) / 0.25);
            B.miss[q] = std::log2(e / 3 / 0.25);
        }
    };
    setBits();
    L.insert.assign(kFar + 1, 0);
    out.molecules.resize(contigs.size());
    out.diffs.resize(contigs.size());
    constexpr size_t kBatch = 1 << 15, kPart = 256;
    vector<oneplace::Pair> batch(kBatch), later(kBatch);
    for (int round = 0; round < 2; ++round) {               // the first pairs teach, then all are laid
        const oneplace::PairSource next = open();
        if (!next) return false;
        vector<Found> got(kBatch / kPart);
        vector<std::array<Tally, kRims>> taught(got.size());
        const auto fill = [&](vector<oneplace::Pair>& to) { size_t n = 0; while (n < kBatch && next(to[n])) ++n; return n; };
        size_t total = 0;
        for (size_t n = fill(batch); n > 0;) {
            total += n;
            std::future<size_t> ahead;                      // the next pairs are read while these are laid
            if (n == kBatch && (round || total < (1u << 18))) ahead = std::async(std::launch::async | std::launch::deferred, [&] { return fill(later); });
            parallel((n + kPart - 1) / kPart, threads, [&](size_t w) {
                Read r[2];
                vector<Hit> h[2];
                got[w].molecules.clear();
                got[w].diffs.clear();
                for (size_t i = w * kPart; i < std::min(n, (w + 1) * kPart); ++i) {
                    for (int m = 0; m < 2; ++m) { lay(batch[i].seq[m], batch[i].qual[m], r[m]); place(X, B, r[m], h[m]); }
                    if (h[0].empty() && h[1].empty()) continue;
                    const vector<Frame> f = frames(h, r, round ? L.reach : kFar);
                    if (round) settle(X, B, r, h, f, got[w]);
                    else for (int e = 0; e < kRims; ++e) teach(X, r, h, f, (kFar / 2) >> e, taught[w][e]);
                }
            });
            if (round)
                for (size_t w = 0; w < (n + kPart - 1) / kPart; ++w)
                    for (auto& x : got[w].molecules) {
                        vector<Diff>& D = out.diffs[x.first];
                        const auto from = got[w].diffs.begin() + x.second.diff;
                        x.second.diff = static_cast<uint32_t>(D.size());
                        D.insert(D.end(), from, from + x.second.n);
                        out.molecules[x.first].push_back(x.second);
                    }
            n = ahead.valid() ? ahead.get() : 0;
            batch.swap(later);
        }
        if (round) { L.pairs = total; break; }
        // As far from the ends as the contigs allow: nearer to them long pairs are missed.
        // TESSERACT_MOSAIC_RIM: where the longest contig has between three and four rims pairs show their length there, but none is asked whether
        // it ties strangers: `strange` keeps its start value of one half, and no molecule says more than one bit. Nearer to the ends there are
        // more pairs to ask, and what can go wrong there, a mate beyond the end, only adds strangers. So a share that is lower nearer to the
        // ends, by more than chance (upper 95 % limit), is nearer to the truth.
        const bool everyRim = env::on("TESSERACT_MOSAIC_RIM", false);
        bool learned = false;
        for (int e = 0; e < kRims && !learned; ++e) {
            double pairs = 0, sum = 0, asked = 2, strange = 1;
            std::fill(L.insert.begin(), L.insert.end(), 0);
            for (const auto& t : taught) { for (int x : t[e].inserts) { ++L.insert[x]; ++pairs; } asked += t[e].asked; strange += t[e].strange; }
            if (pairs < 1000) continue;
            L.median = L.reach = 0;
            for (size_t i = 0; i < L.insert.size(); ++i) {
                sum += L.insert[i];
                if (!L.median && sum >= pairs / 2) L.median = static_cast<int>(i);
                if (sum <= 0.995 * pairs) L.reach = static_cast<int>(i) + 1;
            }
            if (L.reach > kFar >> e) break;
            L.strange = strange / asked;
            for (int i = e + 1; everyRim && i < kRims; ++i) {
                double n = 0, s = 0;
                for (const auto& t : taught) { n += t[i].asked; s += t[i].strange; }
                if ((s + 1.645 * std::sqrt(s + 1) + 1.355) / n < L.strange) L.strange = (s + 1) / (n + 2);
            }
            if (L.strange < strange / asked)
                fired::add(fired::MosaicRim, 1, "rim=" + std::to_string((kFar / 2) >> e) + " asked_there=" + std::to_string(std::lround(asked - 2)) + " share_before=" + std::to_string(strange / asked) + " share=" + std::to_string(L.strange));
            for (int q = 0; q < 64; ++q) {
                double seen = 10, wrong = 10 * L.wrong[q];
                for (const auto& t : taught) { seen += t[e].seen[q]; wrong += t[e].wrong[q]; }
                L.wrong[q] = wrong / seen;
            }
            double letters = 1, slips = 0;
            for (int q = 0; q < 64; ++q) {
                if (std::log2(3 * (1 - L.wrong[q]) / std::max(1e-9, L.wrong[q])) < kSure) continue;
                double seen = 0;
                for (const auto& t : taught) seen += t[e].seen[q];
                letters += seen;
                slips += seen * L.wrong[q];
            }
            L.slip = slips / letters / 3;
            learned = true;
        }
        if (!learned) return false;
        setBits();
    }
    parallel(contigs.size(), threads, [&](size_t c) {       // each molecule once
        vector<Molecule>& M = out.molecules[c];
        std::stable_sort(M.begin(), M.end(), [](const Molecule& a, const Molecule& b) {
            return a.start() != b.start() ? a.start() < b.start() : a.end() != b.end() ? a.end() < b.end() : a.name < b.name;
        });
        std::unordered_set<uint64_t> seen;
        size_t n = 0;
        for (const Molecule& m : M) if (seen.insert(m.name * 31 + static_cast<uint64_t>(m.start())).second) M[n++] = m;
        M.resize(n);
    });
    return true;
}

vector<int> coverOf(const vector<Molecule>& M, int length) {     // mates on every base
    vector<int> d(static_cast<size_t>(length) + 1, 0);
    for (const Molecule& m : M) for (int t = 0; t < 2; ++t) if (m.has(t)) { ++d[m.a[t]]; --d[m.b[t]]; }
    for (int i = 0; i < length; ++i) d[i + 1] += d[i];
    d.pop_back();
    return d;
}

double middle(vector<int> v) {
    if (v.empty()) return 0;
    std::nth_element(v.begin(), v.begin() + static_cast<long>(v.size() / 2), v.end());
    return v[v.size() / 2];
}

// How thin the sample gets inside the contigs, how often no molecule ties two bases w apart, and how far the depth of a stretch
// strays from that of its contig.
void depths(const vector<string>& contigs, const Laid& laid, Library& L) {
    vector<double> n(256, 0);
    double all = 0;
    const int bins = L.reach / 16 + 1, step = 101;
    vector<double> none(bins, 0);
    vector<vector<double>> stray(7);
    vector<std::pair<double, double>> deep;                 // depth and length of the contigs
    double places = 0;
    for (size_t c = 0; c < contigs.size(); ++c) {
        const int len = static_cast<int>(contigs[c].size()), edge = std::min(kWord, len / 4);
        const vector<Molecule>& M = laid.molecules[c];
        const vector<int> cover = coverOf(M, len);
        for (int i = edge; i < len - edge; ++i) { ++n[std::min(cover[i], 255)]; ++all; }
        const double usual = std::max(1.0, middle(cover));
        deep.push_back({usual, static_cast<double>(len)});
        if (len < 2 * L.reach) continue;
        vector<double> sums(1, 0);
        for (const int x : cover) sums.push_back(sums.back() + x);
        for (size_t w = 0; w < stray.size(); ++w)
            for (int i = L.reach, wide = kNarrow << w; i + wide < len - L.reach; i += step) stray[w].push_back((sums[i + wide] - sums[i]) / wide / usual);
        const int k = (len - 2 * L.reach) / step + 1;
        vector<char> tie(static_cast<size_t>(k) * bins, 0);
        for (const Molecule& m : M)
            for (int t = 0; t < 2; ++t) {
                if (!m.has(t)) continue;
                for (int i = std::max(0, (m.a[t] - L.reach + step - 1) / step); i < k && L.reach + i * step < m.b[t]; ++i) {
                    const int p = L.reach + i * step;
                    if (p < m.a[t]) continue;
                    for (int u = 0; u < 2; ++u)
                        if (m.has(u)) for (int w = std::max(0, (m.a[u] - p + 15) / 16); w < bins && p + 16 * w < m.b[u]; ++w) tie[static_cast<size_t>(i) * bins + w] = 1;
                }
            }
        places += k;
        for (int i = 0; i < k; ++i) for (int w = 0; w < bins; ++w) none[w] += !tie[static_cast<size_t>(i) * bins + w];
    }
    ::steady::sort(deep.begin(), deep.end());
    double length = 0, upTo = 0;
    for (const auto& x : deep) length += x.second;
    for (size_t i = 0; i < deep.size() && upTo < length / 2; ++i) { upTo += deep[i].second; L.usual = deep[i].first; }
    L.bare.resize(bins);
    for (int w = 0; w < bins; ++w) L.bare[w] = (none[w] + 1) / (places + 1);
    for (vector<double>& v : stray) {                       // one in a hundred is thinner than the first, one in a hundred deeper than the second
        if (v.size() < 1000) break;
        ::steady::sort(v.begin(), v.end());
        L.stray.push_back({v[v.size() / 100], v[v.size() - 1 - v.size() / 100]});
    }
    L.thin.resize(256);
    double sum = 0;
    for (int i = 0; i < 256; ++i) { sum += n[i]; L.thin[i] = (sum + 1) / (all + 1); }
}

// ---- the question -------------------------------------------------------------------------------------------

enum Kind : int { kLetter = 0, kJoins = 1, kLeaves = 2 };  // one letter; nothing before it fits; nothing from it on fits
struct Site { int pos, kind; uint8_t letter; int n; };
struct Call { int site; float v; };                         // bits: > 0 the contig's text, < 0 the other

// At least n where `mean` are expected.
double chance(int n, double mean) {
    double term = std::exp(-mean), sum = 0;
    if (term <= 0) return 1;
    for (int k = 1; k <= n; ++k) term *= mean / k;
    for (int k = n + 1; term > sum * 1e-9; ++k) { sum += term; term *= mean / k; }
    return std::min(1.0, sum);
}

// How many molecules have to show the same other letter before it is asked about: more than one for every time that the sequence stands in the
// genome, and so many that false letters alone reach that number at no more than one place in a hundred. Two, at the depths of a genome; on a
// plasmid that is there a thousand times every letter is wrong somewhere, and the question would never end.
int enough(double depth, const Library& L) {
    int n = 1;
    while (n < depth && chance(n, depth * L.slip) > 0.01) ++n;
    return std::max({2, n, static_cast<int>(depth / std::max(1.0, L.usual)) + 1});
}

vector<Site> sitesOf(const vector<Molecule>& M, const vector<Diff>& D, int least) {
    std::map<std::array<int, 3>, std::unordered_set<uint64_t>> seen;
    for (const Molecule& m : M) {
        for (int k = 0; k < m.n; ++k) { const Diff& d = D[m.diff + k]; if (d.bits >= kSure) seen[{d.pos, kLetter, d.letter}].insert(m.name); }
        for (int t = 0; t < 2; ++t) {
            if (m.wallL[t] >= 0 && m.letterL[t] < 4) seen[{m.wallL[t], kJoins, m.letterL[t]}].insert(m.name);
            if (m.wallR[t] >= 0 && m.letterR[t] < 4) seen[{m.wallR[t], kLeaves, m.letterR[t]}].insert(m.name);
        }
    }
    vector<Site> S;
    for (const auto& x : seen) {
        std::unordered_set<uint64_t> all = x.second;
        for (int k = 0; k < 3; ++k) { const auto it = seen.find({x.first[0], k, x.first[2]}); if (it != seen.end()) all.insert(it->second.begin(), it->second.end()); }
        if (static_cast<int>(all.size()) >= (x.first[1] == kLetter ? least : least - 1)) S.push_back({x.first[0], x.first[1], static_cast<uint8_t>(x.first[2]), static_cast<int>(all.size())});
    }
    return S;
}

// By base: how many sites before it speak against "nothing leaves here" ([kLeaves]) or "nothing joins here" ([kJoins]).
using Before = std::array<vector<int>, 3>;
Before before(const vector<Site>& S, int length) {
    Before n;
    for (const int kind : {kJoins, kLeaves}) {
        n[kind].assign(static_cast<size_t>(length) + 2, 0);
        for (const Site& x : S) if (x.kind != kind && (x.kind == kLetter || x.n > 1)) ++n[kind][x.pos + 1];
        for (size_t i = 1; i < n[kind].size(); ++i) n[kind][i] += n[kind][i - 1];
    }
    return n;
}

// What a molecule says at each site.
vector<Call> callsOf(const Molecule& m, const vector<Diff>& D, const vector<Site>& S, const Before& upTo, const Library& L, const vector<double>& longer, int length) {
    vector<Call> out;
    auto tail = [&](int d) { return d <= 0 ? 1.0 : d > kFar ? 0.0 : longer[d]; };      // share of molecules longer than d
    const size_t first = std::lower_bound(S.begin(), S.end(), m.start() - L.reach, [](const Site& a, int p) { return a.pos < p; }) - S.begin();
    const int last = m.end() + L.reach;
    const bool two = m.has(0) && m.has(1), tied = two && m.wallR[0] < 0 && m.wallL[1] < 0;
    // Mates on both sides of a place where the other text leaves or joins speak for the contig, unless that text fits again between them.
    auto quiet = [&](int from, int to, int kind) {
        from = std::max(0, std::min(from, length));
        to = std::max(from - 1, std::min(to, length));
        return upTo[kind][to + 1] == upTo[kind][from];
    };
    for (size_t i = first; i < S.size() && S[i].pos <= last; ++i) {
        const Site& x = S[i];
        double v = 0;
        bool read = false;
        for (int t = 0; t < 2; ++t) {
            if (!m.has(t)) continue;
            if (m.a[t] <= x.pos && x.pos < m.b[t]) {
                read = true;
                bool other = false;
                for (int k = t ? m.n0 : 0; k < (t ? m.n : m.n0); ++k) {
                    const Diff& d = D[m.diff + k];
                    if (d.pos != x.pos) continue;
                    other = true;
                    if (d.letter == x.letter && d.bits >= kSure) v -= d.bits;
                }
                // Where a letter is lost or added the other text stops fitting from the left a little later than it starts to fit from
                // the right. A mate that stops at one of the two says nothing about the other.
                const bool same = (x.kind == kLeaves && m.wallL[t] >= 0 && x.pos - m.wallL[t] <= kWord) || (x.kind == kJoins && m.wallR[t] >= 0 && m.wallR[t] - x.pos <= kWord);
                if (!other && !same) v += 8;
            }
            if (m.wallL[t] == x.pos) { read = true; if (m.letterL[t] == x.letter) v -= kWall; }
            if (m.wallR[t] == x.pos) { read = true; if (m.letterR[t] == x.letter) v -= kWall; }
        }
        // Not read there. A mate that fits nowhere near lies behind the site, or beyond the end of the contig, or is a stranger.
        if (!read && x.kind == kLeaves && m.has(0) && m.b[0] <= x.pos) {
            if (tied && m.a[1] > x.pos) v = quiet(x.pos, m.a[1], kLeaves) ? kTop : 0;
            else if (two && m.wallR[0] < 0 && m.wallL[1] >= x.pos) v = -kSure;
            else if (m.lostR) v = std::min(0.0, std::log2((L.strange + tail(length - m.a[0])) / std::max(1e-9, tail(x.pos + kWord - m.a[0]))));
        }
        if (!read && x.kind == kJoins && m.has(1) && m.a[1] > x.pos) {
            if (tied && m.b[0] <= x.pos) v = quiet(m.b[0], x.pos, kJoins) ? kTop : 0;
            else if (two && m.wallL[1] < 0 && m.wallR[0] >= 0 && m.wallR[0] <= x.pos) v = -kSure;
            else if (m.lostL) v = std::min(0.0, std::log2((L.strange + tail(m.b[1])) / std::max(1e-9, tail(m.b[1] - x.pos - 1 + kWord))));
        }
        if (v != 0) out.push_back({static_cast<int>(i), static_cast<float>(std::max(-kTop, std::min(kTop, v)))});
    }
    return out;
}

// Bits for "two texts meet here" against "the contig is right".
double weigh(const Place& k, const Library& L) {
    const double arms = std::log2(L.thin[std::min(255, k.seenBefore)]) + std::log2(L.thin[std::min(255, k.seenBehind)]);
    // Right, and one side's molecules are strangers: then its own should tie the two sides.
    const double silent = k.tie ? 0 : -std::log2(L.bare[std::min<size_t>(L.bare.size() - 1, (k.p - k.q) / 16)]);
    double v = std::min(k.leaveBits, k.comeBits);
    v = std::min(v, v + silent + arms);
    // Right, and both others are real, a third copy: then its own are as many as those of the thinner one. Otherwise those that tie the sides are strangers.
    if (k.tie) {
        const double copy = std::min(k.leave, k.come), strangers = L.strange * (k.leave + k.come + k.tie);
        v = std::min(v, copy <= strangers ? -99.0 : (copy - strangers) / std::log(2.0) - k.tie * std::log2(copy / strangers));
    }
    return v;
}

// Wider than the molecules: none of them ties the two sides, either way. The other text is there all the same: at both sites molecules
// show another letter, as many as a copy of the genome has at its thin places, and the stretch between holds the reads of two copies, as
// deep as one in a hundred stretches of one copy are and no thinner than one in a hundred of two. The way the contig takes is then a guess.
void blind(int c, const vector<Site>& S, const vector<vector<Call>>& calls, const vector<int>& cover, const Library& L, vector<Place>& out) {
    if (L.stray.empty()) return;
    vector<int> real;
    for (int i = 0; i < static_cast<int>(S.size()); ++i)
        if (S[i].n > 1 && std::log2(L.thin[std::min(255, S[i].n)]) >= -kSure) real.push_back(i);
    const int length = static_cast<int>(cover.size());
    for (size_t j = 0; j + 1 < real.size(); ++j) {
        const Site &q = S[real[j]], &p = S[real[j + 1]];
        const int wide = p.pos - q.pos;
        if (wide < kNarrow || length - wide < L.reach) continue;
        bool shared = true;                                 // the other text goes on behind q and comes from before p
        for (const int i : real) if ((S[i].pos == q.pos && S[i].kind == kLeaves) || (S[i].pos == p.pos && S[i].kind == kJoins)) shared = false;
        if (!shared) continue;
        double in = 0;
        vector<int> beside;
        for (int i = 0; i < length; ++i) { if (i > q.pos && i < p.pos) in += cover[i]; else beside.push_back(cover[i]); }
        size_t w = 0;
        while (w + 1 < L.stray.size() && (kNarrow << (w + 1)) <= wide) ++w;
        const double ratio = in / (wide - 1) / std::max(1.0, middle(beside));
        if (ratio < L.stray[w].second || ratio / 2 < L.stray[w].first) continue;
        vector<char> tells(S.size(), 0);
        for (const int i : real) tells[i] = 1;
        int n[4] = {0, 0, 0, 0};
        for (const vector<Call>& v : calls) {
            double l = 0, r = 0;
            for (const Call& k : v) if (tells[k.site]) (k.site <= real[j] ? l : r) += k.v;
            if (std::fabs(l) >= kSpeaks && std::fabs(r) >= kSpeaks) ++n[l > 0 ? (r > 0 ? 0 : 1) : (r > 0 ? 2 : 3)];
        }
        if (n[0] + n[3]) continue;
        Place k;
        k.contig = c; k.q = q.pos; k.p = p.pos;
        k.leave = n[1]; k.come = n[2];
        k.seenBefore = q.n; k.seenBehind = p.n;
        k.odds = kSure;
        k.depth = ratio;
        k.before.push_back({q.pos, "ACGT"[q.letter], q.kind != kLetter});
        k.behind.push_back({p.pos, "ACGT"[p.letter], p.kind != kLetter});
        out.push_back(std::move(k));
    }
}

void askContig(int c, int length, const vector<Molecule>& M, const vector<Diff>& D, const Library& L, const vector<double>& longer, bool guesses, vector<Place>& out, vector<Bond>& bonds) {
    const vector<Site> S = sitesOf(M, D, enough(middle(coverOf(M, length)), L));
    const int nS = static_cast<int>(S.size());
    if (nS < 2) return;
    const Before upTo = before(S, length);
    const int beyond = env::on("TESSERACT_MOSAIC_MIRROR", false) ? L.reach : 0;
    const double asked = 3.0 * std::min(length, 2 * L.reach);   // letters that are not the contig's, where molecules at one place reach
    vector<vector<Call>> calls(M.size());
    vector<char> leaves(nS + 1, 0), comes(nS + 1, 0);       // a molecule of that kind crosses the cut before this site
    for (size_t w = 0; w < M.size(); ++w) {
        calls[w] = callsOf(M[w], D, S, upTo, L, longer, length);
        double l = 0, sum = 0;
        for (const Call& k : calls[w]) sum += k.v;
        for (size_t k = 0; k + 1 < calls[w].size(); ++k) {
            l += calls[w][k].v;
            const double r = sum - l;
            if (std::fabs(l) < kSpeaks || std::fabs(r) < kSpeaks || (l > 0) == (r > 0)) continue;
            for (int x = calls[w][k].site + 1; x <= calls[w][k + 1].site; ++x) (l > 0 ? leaves : comes)[x] = 1;
        }
    }
    for (int x = 1; x < nS; ++x) {
        if (!leaves[x] || !comes[x] || S[x].pos == S[x - 1].pos) continue;
        // TESSERACT_MOSAIC_MIRROR: a molecule that comes, with only the mate behind the cut on this contig, may start behind it: heard as far as
        // the first letter of a molecule can lie from there, as those that leave are, whose other mate is not here either.
        const size_t w0 = std::lower_bound(M.begin(), M.end(), S[x - 1].pos - 2 * L.reach, [](const Molecule& m, int p) { return m.start() < p; }) - M.begin();
        // Sites tell the two texts apart when the molecules that come show the other letter there (before the cut), or those that leave (behind it):
        // more of them than show the contig's, or more than false letters explain (of several other copies one alone may have it).
        const auto look = [&](int behind, bool& farther, Place& k) {   // farther: a molecule was heard only because of the switch
            vector<char> tells(nS, 1);
            int n[4], q = -1, p = -1;                            // 0 tie, 1 leave, 2 come, 3 the other text on both sides
            double bits[4];
            bool alive = true;
            for (int turn = 0; turn < 4 && alive; ++turn) {
                vector<char> next(nS, 0);
                vector<std::array<int, 2>> shows(nS, {0, 0});   // molecules with the contig's letter, with the other one
                std::unordered_map<uint64_t, std::pair<int, double>> vote;
                for (size_t w = w0; w < M.size() && M[w].start() <= S[x].pos + behind; ++w) {
                    double l = 0, r = 0;
                    for (const Call& k : calls[w]) if (tells[k.site]) (k.site < x ? l : r) += k.v;
                    if (std::fabs(l) < kSpeaks || std::fabs(r) < kSpeaks) continue;
                    const int kind = l > 0 ? (r > 0 ? 0 : 1) : (r > 0 ? 2 : 3);
                    const auto it = vote.find(M[w].name);
                    if (it != vote.end()) { if (it->second.first != kind) it->second.first = -1; continue; }   // it stands twice near here and says two things: nothing
                    vote[M[w].name] = {kind, -std::log2(std::min(1.0, std::exp2(-std::fabs(l)) + std::exp2(-std::fabs(r)) + L.strange))};
                    farther = farther || M[w].start() > S[x].pos;
                    if (kind == 1 || kind == 2)
                        for (const Call& k : calls[w]) if ((k.site >= x) == (kind == 1) && std::fabs(k.v) >= kSpeaks) ++shows[k.site][k.v < 0];
                }
                for (int i = 0; i < nS; ++i) next[i] = shows[i][1] > shows[i][0] || (shows[i][1] && chance(shows[i][1], (shows[i][0] + shows[i][1]) * L.slip) * asked < 0.01);
                for (int i = 0; i < 4; ++i) { n[i] = 0; bits[i] = 0; }
                for (const auto& y : vote) if (y.second.first >= 0) { ++n[y.second.first]; bits[y.second.first] += y.second.second; }
                q = p = -1;
                for (int i = x - 1; i >= 0 && q < 0; --i) if (next[i]) q = i;
                for (int i = x; i < nS && p < 0; ++i) if (next[i]) p = i;
                alive = n[1] && n[2] && q >= 0 && p >= 0;
                if (next == tells) break;
                tells.swap(next);
            }
            if (!alive) return false;
            k.contig = c; k.q = S[q].pos; k.p = S[p].pos;
            k.tie = n[0]; k.leave = n[1]; k.come = n[2]; k.other = n[3];
            k.tieBits = bits[0]; k.leaveBits = bits[1]; k.comeBits = bits[2];
            for (int i = 0; i < nS; ++i) {
                if (!tells[i]) continue;
                int& most = i < x ? k.seenBefore : k.seenBehind;
                most = std::max(most, S[i].n);
                (i < x ? k.before : k.behind).push_back({S[i].pos, "ACGT"[S[i].letter], S[i].kind != kLetter});
            }
            k.odds = weigh(k, L);
            return true;
        };
        bool farther = false, none = false;
        Place k, narrow;
        const bool there = look(beyond, farther, k);
        if (farther && (there && k.odds >= kSure) != (look(0, none, narrow) && narrow.odds >= kSure))
            fired::add(fired::MosaicMirror, 1, "contig=" + std::to_string(c + 1) + " length=" + std::to_string(length) + " cut=" + std::to_string(S[x].pos) + " odds_before=" + std::to_string(narrow.odds) + " odds=" + std::to_string(k.odds));
        if (!there) continue;
        if (!out.empty() && out.back().contig == c && out.back().q == k.q && out.back().p == k.p) { if (k.odds > out.back().odds) out.back() = std::move(k); }
        else out.push_back(std::move(k));
    }
    if (guesses) blind(c, S, calls, coverOf(M, length), L, out);
    std::stable_sort(out.begin(), out.end(), [](const Place& a, const Place& b) { return a.q != b.q ? a.q < b.q : a.p < b.p; });
    if (out.size() < 2) return;
    // Neighbouring sites whose other letters stand on the same molecules, more often than one of them beside the contig's.
    std::map<std::pair<int, int>, std::array<int, 2>> pairs;
    for (const vector<Call>& v : calls) {
        const Call* last = nullptr;
        for (const Call& k : v) {
            if (S[k.site].kind != kLetter || std::fabs(k.v) < kSure) continue;
            if (last && S[last->site].pos < S[k.site].pos && (last->v < 0 || k.v < 0)) ++pairs[{last->site, k.site}][(last->v < 0) == (k.v < 0)];
            last = &k;
        }
    }
    for (const auto& x : pairs)
        if (x.second[1] > x.second[0]) bonds.push_back({c, {S[x.first.first].pos, S[x.first.second].pos}, {"ACGT"[S[x.first.first].letter], "ACGT"[S[x.first.second].letter]}});
}

}  // namespace

Answer ask(const vector<string>& contigs, const std::function<oneplace::PairSource()>& open, int threads, bool guesses) {
    Answer A;
    if (contigs.empty()) { A.idle = "no contigs"; return A; }
    Laid laid;
    if (!layAll(contigs, open, threads, A.lib, laid)) { A.idle = "too few pairs inside contigs"; return A; }
    depths(contigs, laid, A.lib);
    vector<double> longer(kFar + 2, 0);
    double all = 0;
    for (const double x : A.lib.insert) all += x;
    for (int i = kFar; i >= 0; --i) longer[i] = longer[i + 1] + A.lib.insert[i] / all;
    vector<vector<Place>> found(contigs.size());
    vector<vector<Bond>> bonds(contigs.size());
    parallel(contigs.size(), threads, [&](size_t c) {
        askContig(static_cast<int>(c), static_cast<int>(contigs[c].size()), laid.molecules[c], laid.diffs[c], A.lib, longer, guesses, found[c], bonds[c]);
    });
    for (auto& f : found) A.places.insert(A.places.end(), f.begin(), f.end());
    for (auto& b : bonds) A.bonds.insert(A.bonds.end(), b.begin(), b.end());
    return A;
}

// The narrowest first: between its two sites the texts meet, and a wider one leaves letters of the other text on the wrong side.
vector<Place> shown(const vector<Place>& all) {
    vector<const Place*> order;
    for (const Place& k : all) if (k.odds >= kSure) order.push_back(&k);
    std::stable_sort(order.begin(), order.end(), [](const Place* a, const Place* b) { return a->p - a->q != b->p - b->q ? a->p - a->q < b->p - b->q : a->odds > b->odds; });
    vector<Place> out;
    for (const Place* k : order) {
        bool free = true;
        for (const Place& o : out) if (o.contig == k->contig && k->q < o.p && o.q < k->p) free = false;
        if (free) out.push_back(*k);
    }
    ::steady::sort(out.begin(), out.end(), [](const Place& a, const Place& b) { return a.contig != b.contig ? a.contig < b.contig : a.q < b.q; });
    return out;
}

int rewrite(string& contig, const Place& a, const Place& b, const vector<Bond>& bonds) {
    if (a.contig != b.contig || a.p > b.q) return 0;
    std::map<int, char> letters, goal;
    auto take = [&](const vector<Letter>& v, std::map<int, char>& to) {
        for (const Letter& x : v) if (x.pos >= a.p && x.pos <= b.q && !x.wall) to[x.pos] = x.letter;
        for (const Letter& x : v)                           // a read that ends just behind a single letter stops at it
            if (x.pos >= a.p && x.pos <= b.q && x.wall) { const auto it = to.find(x.pos); if (it == to.end() || it->second != x.letter) return false; }
        return true;
    };
    if (!take(a.behind, letters) || !take(b.before, goal)) return 0;
    for (bool more = true; more;) {                         // from the letters behind the first place along the molecules
        more = false;
        for (const Bond& x : bonds) {
            if (x.contig != a.contig || x.pos[0] < a.p || x.pos[1] > b.q) continue;
            for (int t = 0; t < 2; ++t) {
                const auto it = letters.find(x.pos[t]);
                if (it != letters.end() && it->second == x.letter[t]) more |= letters.insert({x.pos[1 - t], x.letter[1 - t]}).second;
            }
        }
    }
    int met = 0;
    for (const auto& x : goal) {
        const auto it = letters.insert(x);
        if (!it.second) { if (it.first->second != x.second) return 0; ++met; }
    }
    if (!met) return 0;
    for (const auto& x : letters) contig[x.first] = x.second;
    return static_cast<int>(letters.size());
}

int cutAt(const Place& m, int length, int least) {
    const int lo = std::max(m.q + 1, least), hi = std::min(m.p, length - least);
    return lo > hi ? -1 : m.leave >= m.come ? hi : lo;
}

Done run(vector<string>& contigs, size_t least, const vector<certainty::Library>& libraries, int threads, int mode, const vector<Held>& held) {
    util::Timer time;
    Done d;
    for (size_t i = 0; i < contigs.size(); ++i) d.origin.push_back(i);
    if (mode == 0 || contigs.empty()) return d;
    auto open = [&] { return oneplace::readPairs(libraries); };
    Answer A = ask(contigs, open, threads, mode == 3);
    d.reach = A.lib.reach;
    d.idle = A.idle;
    if (!A.idle.empty()) { std::fprintf(stderr, "[mosaic] mode=%d idle=%s\n", mode, A.idle.c_str()); return d; }
    std::map<int, vector<Held>> heldIn;
    for (const Held& h : held) heldIn[h.contig].push_back(h);
    const auto proven = [&](const Place& k) {                 // what was proven before of the place, in bits
        double bits = 0;
        if (const auto of = heldIn.find(k.contig); of != heldIn.end()) for (const Held& h : of->second) if (k.q >= h.from && k.p < h.to) bits = std::max(bits, h.bits);
        return bits;
    };
    size_t kept = 0, inProven = 0;
    if (!held.empty())                                        // it weighs against the odds of a place inside
        for (Place& k : A.places) {
            const double bits = proven(k);
            kept += k.odds >= kSure && k.odds - bits < kSure;
            k.odds -= bits;
        }
    const auto loose = [](const Place& k) { return !k.tie && k.leave && k.come && k.odds > 0 && k.odds < kSure; };
    for (const Place& k : A.places) if (loose(k)) d.untied.push_back(k);
    vector<Place> M = shown(A.places);
    d.places = M.size();
    auto say = [&](const Place& k, const char* what) {
        std::fprintf(stderr, "[mosaic] %s contig=%d length=%zu from=%d to=%d leave=%d come=%d tie=%d other=%d bits=%.0f/%.0f/%.0f seen=%d/%d depth=%.2f odds=%.1f\n", what, k.contig + 1,
                     contigs[k.contig].size(), k.q + 1, k.p + 1, k.leave, k.come, k.tie, k.other, k.leaveBits, k.comeBits, k.tieBits, k.seenBefore, k.seenBehind, k.depth, k.odds);
        if (const double bits = held.empty() ? 0 : proven(k); bits > 0) std::fprintf(stderr, "[mosaic] %s contig=%d from=%d to=%d lies in a proven stretch, bits=%.1f\n", what, k.contig + 1, k.q + 1, k.p + 1, bits);
    };
    if (mode == 2) for (const Place& k : M) say(k, "place");
    if (mode != 2 && !M.empty()) {
        // letters of the other copy between two places
        struct Trial { int contig, from, to, letters; };
        vector<Trial> trials;
        vector<string> now = contigs;
        for (size_t i = 0; i + 1 < M.size(); ++i) {
            const int n = rewrite(now[M[i].contig], M[i], M[i + 1], A.bonds);
            if (!n) continue;
            trials.push_back({M[i].contig, M[i].q, M[i + 1].p, n});
            ++i;
        }
        if (!trials.empty()) {
            const Answer again = ask(now, open, threads, mode == 3);   // the new text has to stand on its own molecules, whatever was proven of the old one
            const vector<Place> rest = shown(again.places);
            vector<char> changed(contigs.size(), 0);
            vector<Trial> refused;
            for (const Trial& t : trials) {
                bool clean = again.idle.empty();
                for (const Place& k : rest) if (k.contig == t.contig && k.q < t.to && t.from < k.p) clean = false;
                std::fprintf(stderr, "[mosaic] %s contig=%d from=%d to=%d letters=%d\n", clean ? "rewrite" : "no_rewrite", t.contig + 1, t.from + 1, t.to + 1, t.letters);
                if (!clean) { refused.push_back(t); continue; }
                changed[static_cast<size_t>(t.contig)] = 1;
                for (int i = t.from; i <= t.to; ++i) contigs[t.contig][i] = now[t.contig][i];
                ++d.rewritten;
                d.letters += static_cast<size_t>(t.letters);
                d.rewrites.push_back({static_cast<size_t>(t.contig), static_cast<size_t>(t.from), static_cast<size_t>(t.to), static_cast<size_t>(t.letters)});
                M.erase(std::remove_if(M.begin(), M.end(), [&](const Place& k) { return k.contig == t.contig && k.q >= t.from && k.p <= t.to; }), M.end());
            }
            // The loose places of a contig with new letters are those of its new text; where a trial was refused, the old letters stand and the
            // first answer holds.
            const auto old = [&](const Place& k) { return std::any_of(refused.begin(), refused.end(), [&](const Trial& t) { return k.contig == t.contig && k.q < t.to && t.from < k.p; }); };
            d.untied.erase(std::remove_if(d.untied.begin(), d.untied.end(), [&](const Place& k) { return changed[static_cast<size_t>(k.contig)] && !old(k); }), d.untied.end());
            for (const Place& k : again.places) if (changed[static_cast<size_t>(k.contig)] && loose(k) && !old(k)) d.untied.push_back(k);
        }
        for (size_t i = M.size(); i-- > 0;) {               // from the back, so that places keep their numbers
            string& s = contigs[M[i].contig];
            const int at = cutAt(M[i], static_cast<int>(s.size()), static_cast<int>(std::max<size_t>(1, least)));
            say(M[i], at < 0 ? "left" : "open");
            if (at < 0) { ++d.left; continue; }
            inProven += !held.empty() && proven(M[i]) > 0;
            string tail = s.substr(at);
            s.resize(at);
            contigs.push_back(std::move(tail));
            d.origin.push_back(static_cast<size_t>(M[i].contig));
            d.cuts.push_back({static_cast<size_t>(M[i].contig), static_cast<size_t>(at), M[i]});
            ++d.opened;
        }
    }
    if (!held.empty()) std::fprintf(stderr, "[mosaic] stretches proven before=%zu places in them that stay for it=%zu opened all the same=%zu\n", held.size(), kept, inProven);
    std::fprintf(stderr, "[mosaic] mode=%d contigs=%zu pairs=%zu insert=%d reach=%d strange=%.2e asked=%zu places=%zu opened=%zu rewritten=%zu letters=%zu left=%zu seconds=%.1f\n", mode,
                 d.origin.size() - d.opened, A.lib.pairs, A.lib.median, A.lib.reach, A.lib.strange, A.places.size(), d.places, d.opened, d.rewritten, d.letters, d.left, time.elapsed());
    return d;
}

}  // namespace mosaic
}  // namespace ts
