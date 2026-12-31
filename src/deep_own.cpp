#include "deep_own.h"
#include "steady_sort.h"
#include "worker_pool.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <thread>

#include "kmer.h"
#include "seqio.h"

namespace ts {
namespace {
constexpr double kOdds = 1.0 / 101.0;          // the project's 100:1
int letter(const Kmer& w, int fromEnd) { return static_cast<int>((w.w[fromEnd >> 5] >> (2 * (fromEnd & 31))) & 3); }
}

double negativeBinomial(double c, double m, double r) {
    return std::exp(std::lgamma(c + r) - std::lgamma(r) - std::lgamma(c + 1) + r * std::log(r / (r + m)) + c * std::log(m / (r + m)));
}
double OneCopy::at(double c) const { return negativeBinomial(c, mean, spread); }
double OneCopy::atLeast(uint32_t c) const {
    double below = 0;
    for (uint32_t i = 0; i < c; ++i) below += at(i);
    return std::max(0.0, 1.0 - below);
}

OneCopy fitOneCopy(const std::vector<uint64_t>& h) {
    OneCopy out;
    if (h.size() < 8) return out;
    const size_t last = h.size() - 1;          // the top bucket is a floor, not a count
    size_t v = 1;
    while (v + 1 < last && h[v + 1] < h[v]) ++v;
    size_t mode = v;
    for (size_t c = v; c < last; ++c) if (h[c] > h[mode]) mode = c;
    const size_t lo = std::max<size_t>(2, v), hi = std::min(last - 1, static_cast<size_t>(1.6 * static_cast<double>(mode)) + 1);
    if (mode <= v || hi < lo + 2) return out;
    double best = -1e300;
    for (int i = 1; i < 60; ++i) for (double r : {2., 3., 4., 6., 8., 12., 16., 24., 40., 80., 200., 1000.}) {
        const double m = static_cast<double>(mode) * (0.6 + 0.02 * i) + 0.3;
        double mass = 0, seen = 0, ll = 0;
        for (size_t c = lo; c <= hi; ++c) mass += negativeBinomial(static_cast<double>(c), m, r);
        if (!(mass > 0)) continue;
        for (size_t c = lo; c <= hi; ++c) {
            seen += static_cast<double>(h[c]);
            ll += static_cast<double>(h[c]) * std::log(std::max(1e-300, negativeBinomial(static_cast<double>(c), m, r) / mass));
        }
        if (ll > best) { best = ll; out.mean = m; out.spread = r; out.words = seen / mass; }
    }
    return out;
}

DeepPieces findDeepPieces(const KmerTable& words, const std::vector<uint64_t>& histogram, int k, uint32_t maxReadLength) {
    DeepPieces d;
    d.k = k;
    d.one = fitOneCopy(histogram);
    if (!d.one.ok()) return d;
    {
        double below = 0;
        uint32_t c = 0;
        for (; below < kOdds; ++c) below += d.one.at(c);
        d.exitFrom = std::max<uint32_t>(1, c - 1);          // P(X <= exitFrom) >= 1/101
        for (; 1.0 - below > kOdds; ++c) below += d.one.at(c);
        d.deepFrom = c;                                      // P(X >= deepFrom) <= 1/101
    }
    std::vector<Kmer> deep;
    words.forEach([&](const Kmer& w, uint32_t n) { if (n >= d.deepFrom) deep.push_back(w); });
    ::steady::sort(deep.begin(), deep.end());
    if (deep.empty()) return d;
    KmerTable index(deep.size());
    for (size_t i = 0; i < deep.size(); ++i) index.put(deep[i], static_cast<uint32_t>(i + 1));
    std::vector<uint32_t> up(deep.size());
    std::iota(up.begin(), up.end(), 0u);
    auto root = [&](uint32_t x) { while (up[x] != x) x = up[x] = up[up[x]]; return x; };
    auto join = [&](uint32_t a, uint32_t b) { a = root(a); b = root(b); if (a != b) up[std::max(a, b)] = std::min(a, b); };

    struct Exit { uint32_t from; uint32_t flow; };
    std::vector<Exit> exits;
    // From a word next to a deep one along the deepest continuation, until a deep word (its index), the end (-1) or a read length (-2).
    auto follow = [&](Kmer w) -> int64_t {
        for (uint32_t step = 0; step < maxReadLength; ++step) {
            Kmer next = 0;
            uint32_t most = 0;
            for (int c = 0; c < 4; ++c) {
                const Kmer x = pushBack(w, c, k);
                const uint32_t n = words.get(canonical(x, k));
                if (n > most) { most = n; next = x; }
            }
            if (most == 0) return -1;
            if (most >= d.deepFrom) return static_cast<int64_t>(index.get(canonical(next, k))) - 1;
            w = next;
        }
        return -2;
    };
    for (uint32_t i = 0; i < deep.size(); ++i) {
        for (int side = 0; side < 2; ++side) {
            const Kmer w = side == 0 ? deep[i] : reverseComplement(deep[i], k);
            for (int c = 0; c < 4; ++c) {
                const Kmer x = pushBack(w, c, k), cx = canonical(x, k);
                const uint32_t n = words.get(cx);
                if (n == 0) continue;
                if (n >= d.deepFrom) { join(i, index.get(cx) - 1); continue; }
                const int64_t to = follow(x);
                if (to == -2) exits.push_back({i, n});
                else if (to >= 0 && n >= d.exitFrom) join(i, static_cast<uint32_t>(to));   // fewer reads: a chimera, not a way
            }
        }
    }
    std::vector<uint32_t> number(deep.size(), 0);
    for (uint32_t i = 0; i < deep.size(); ++i) {
        const uint32_t r = root(i);
        if (number[r] == 0) { d.list.emplace_back(); number[r] = static_cast<uint32_t>(d.list.size()); }
        ++d.list[number[r] - 1].words;
    }
    for (const Exit& e : exits) {
        DeepMolecule& m = d.list[number[root(e.from)] - 1];
        if (e.flow >= d.exitFrom) { ++m.exits; m.exitFlow += e.flow; }
        else m.weakExit = std::max<double>(m.weakExit, e.flow);
    }
    std::vector<uint32_t> count(deep.size());
    for (uint32_t i = 0; i < deep.size(); ++i) count[i] = words.get(deep[i]);
    // The ways on from `w` (oriented), and the deepest of them.
    struct Ways { uint32_t n[4]; int best = 0, ways = 0; };
    auto waysOn = [&](const Kmer& w) {
        Ways y;
        for (int c = 0; c < 4; ++c) {
            y.n[c] = words.get(canonical(pushBack(w, c, k), k));
            y.ways += y.n[c] > 0;
            if (y.n[c] > y.n[y.best]) y.best = c;
        }
        return y;
    };
    // Deep words on a side branch: from the shallower way at a fork on, until the arms meet or for k words. The depth of a piece is
    // that of the others.
    std::vector<uint8_t> aside(deep.size(), 0);
    for (uint32_t i = 0; i < deep.size(); ++i) {
        for (int side = 0; side < 2; ++side) {
            const Kmer w = side == 0 ? deep[i] : reverseComplement(deep[i], k);
            const Ways fork = waysOn(w);
            for (int c = 0; c < 4 && fork.ways > 1; ++c) {
                if (c == fork.best) continue;
                Kmer x = pushBack(w, c, k);
                for (int step = 0; step < k && words.get(canonical(x, k)) > 0; ++step) {
                    const Ways back = waysOn(reverseComplement(x, k));
                    if (step > 0 && back.n[back.best] > 2 * fork.n[c] && back.ways > 1) break;
                    if (const uint32_t at = index.get(canonical(x, k))) aside[at - 1] = 1;
                    x = pushBack(x, waysOn(x).best, k);
                }
            }
        }
    }
    std::vector<uint32_t> order;
    for (uint32_t i = 0; i < deep.size(); ++i) if (!aside[i]) order.push_back(i);
    ::steady::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        const uint32_t x = number[root(a)], y = number[root(b)];
        return x != y ? x < y : (count[a] != count[b] ? count[a] < count[b] : a < b);
    });
    for (size_t a = 0; a < order.size();) {
        const uint32_t p = number[root(order[a])];
        size_t e = a;
        while (e < order.size() && number[root(order[e])] == p) ++e;
        DeepMolecule& m = d.list[p - 1];
        m.depth = count[order[a + (e - a) / 2]];
        m.shallow = count[order[a + static_cast<size_t>(static_cast<double>(e - a) * kOdds)]];
        for (size_t i = a; i < e; ++i) {
            const uint32_t n = count[order[i]];
            if (m.counts.empty() || m.counts.back().first != n) m.counts.push_back({n, 0});
            ++m.counts.back().second;
        }
        a = e;
    }
    // Is there another way out of, or into, one of the k words from x on?
    auto disturbed = [&](Kmer x) {
        for (int step = 0; step < k; ++step) {
            const Ways on = waysOn(x);
            if (on.ways > 1 || (step > 0 && waysOn(reverseComplement(x, k)).ways > 1)) return true;
            if (on.ways == 0) return false;       // a blind end: the tip rule compares it with its neighbour
            x = pushBack(x, on.best, k);
        }
        return false;
    };
    d.piece.reserve(deep.size());
    for (uint32_t i = 0; i < deep.size(); ++i) {
        const uint32_t p = number[root(i)];
        d.piece.put(deep[i], p);
        DeepMolecule& m = d.list[p - 1];
        if (!m.own() || aside[i]) continue;
        for (int side = 0; side < 2; ++side) {
            const Kmer w = side == 0 ? deep[i] : reverseComplement(deep[i], k);
            const Ways fork = waysOn(w);
            for (int c = 0; c < 4 && fork.ways > 1; ++c)
                if (fork.n[c] > 0 && c != fork.best)
                    m.branches.push_back({static_cast<float>(fork.n[c]), disturbed(pushBack(w, c, k)) || disturbed(pushBack(w, fork.best, k))});
        }
    }
    return d;
}

double expectedBreaks(const DeepMolecule& m, const OneCopy& one, const GraphLimits& g, int k, double keep) {
    const double plain = std::max(g.bubble * one.mean, g.floor);
    const double nested = std::max({g.connector * one.mean, g.floor, std::min(g.weak * m.depth * keep, g.weakBelow * one.mean)});
    double breaks = 0;
    for (const DeepMolecule::Branch& b : m.branches) {
        const double limit = b.nested ? nested : plain;
        if (keep >= 1) { breaks += b.count > limit ? 0.5 : 0; continue; }
        const double mean = b.count * keep;    // P(more reads than the limit)
        double below = 0, term = std::exp(-mean);
        for (int c = 0; c <= static_cast<int>(limit); ++c) { below += term; term *= mean / (c + 1); }
        breaks += 0.5 * std::max(0.0, 1.0 - below);
    }
    // A word below two reads is not there: a floor of 2 breaks 2 N(2) / (L - k + 1) times (assembler.cpp, depth flow).
    double twice = 0;
    for (const auto& c : m.counts) twice += c.second * negativeBinomial(2, c.first * keep, one.spread);
    return breaks + 2 * twice / std::max(1.0, g.readLength - k + 1);
}

void chooseKeep(DeepMolecule& m, const OneCopy& one, const GraphLimits& g, int k) {
    m.keep = 1;
    m.breaksNow = m.breaksThen = expectedBreaks(m, one, g, k, 1);
    // Shorter than a read: no molecule that was sequenced, but letters that many reads share (poly-G, an adapter).
    if (m.breaksNow < 1 || !(m.shallow > one.mean) || static_cast<double>(m.words) < g.readLength) return;
    double best = m.breaksNow, at = 1;
    for (double f = 1; f * m.shallow >= one.mean; f *= 0.95) {
        const double b = expectedBreaks(m, one, g, k, f);
        if (b < best) { best = b; at = f; }
    }
    m.breaksThen = best;
    if (m.breaksNow - best >= 1) m.keep = at;
}

OwnReads::OwnReads(const DeepPieces& d, const KmerTable& longWords, const KmerTable& shortWords) : short_(shortWords) {
    const int k = d.k;
    auto each = [&](const Kmer& w, auto&& fn) {
        for (int at = 0; at + kWord <= k; ++at) {
            Kmer s = 0;
            for (int i = 0; i < kWord; ++i) s = pushBack(s, letter(w, k - 1 - at - i), kWord);
            fn(canonical(s, kWord));
        }
    };
    // The molecule with its side branches: a side path leaves it and comes back or ends within a read.
    KmerTable side;
    std::vector<std::pair<Kmer, uint32_t>> next;
    d.piece.forEach([&](const Kmer& w, uint32_t p) { if (d.list[p - 1].keep < 1) next.push_back({w, p}); });
    ::steady::sort(next.begin(), next.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    for (size_t i = 0; i < next.size(); ++i) {
        const auto [w, p] = next[i];
        each(w, [&](const Kmer& s) { in_.put(s, p); });
        for (int dir = 0; dir < 2; ++dir) {
            const Kmer o = dir == 0 ? w : reverseComplement(w, k);
            for (int c = 0; c < 4; ++c) {
                const Kmer x = canonical(pushBack(o, c, k), k);
                if (longWords.get(x) == 0 || d.piece.get(x) != 0 || side.get(x) != 0) continue;
                side.put(x, p);
                next.push_back({x, p});
            }
        }
    }
    longWords.forEach([&](const Kmer& w, uint32_t) {
        if (const uint32_t p = d.piece.get(w); p ? d.list[p - 1].keep < 1 : side.get(w) != 0) return;
        bool like = false;
        for (int dir = 0; dir < 2 && !like; ++dir) {
            Kmer s = 0;
            for (int i = 0; i < kWord; ++i) s = pushBack(s, dir == 0 ? letter(w, k - 1 - i) : letter(w, kWord - 1 - i), kWord);
            like = in_.get(canonical(s, kWord)) != 0;
        }
        if (like) each(w, [&](const Kmer& s) { if (in_.get(s) == 0) out_.put(s, 1); });
    });
}

uint32_t OwnReads::of(const SequenceStore& reads, size_t r) const {
    const uint32_t len = reads.length(r);
    Kmer f = 0;
    int run = 0;
    uint32_t id = 0;
    size_t in = 0, known = 0;
    long lead = 0;
    for (uint32_t i = 0; i < len; ++i) {
        const int c = reads.baseAt(r, i);
        if (c < 0) { run = 0; continue; }
        f = pushBack(f, c, kWord);
        if (++run < kWord) continue;
        const Kmer w = canonical(f, kWord);
        if (out_.get(w) != 0) return 0;
        const uint32_t p = in_.get(w);
        if (p) {                               // two molecules may share short words: the one most of the read speaks for
            if (lead == 0) id = p;
            lead += p == id ? 1 : -1;
            ++in; ++known;
        }
        else if (short_.get(w) != 0) ++known;
    }
    return 2 * in > known ? id : 0;
}

DeepOwnStats deepOwnSelect(const SequenceStore& reads, const DeepPieces& d, const KmerTable& longWords, const KmerTable& shortWords,
                           int threads, std::vector<uint32_t>& leaveOut, std::vector<uint8_t>& taken) {
    DeepOwnStats s;
    s.pieces = d.list.size();
    for (const DeepMolecule& m : d.list) { s.own += m.own(); s.thinned += m.keep < 1; }
    if (s.thinned == 0) return s;
    const OwnReads own(d, longWords, shortWords);
    const size_t n = reads.size();
    std::vector<uint32_t> of(n, 0);
    const size_t T = static_cast<size_t>(std::max(1, threads));
    WorkerPool pool;
    for (size_t t = 0; t < T; ++t) pool.emplace_back([&, t] { for (size_t r = t; r < n; r += T) of[r] = own.of(reads, r); });
    for (auto& th : pool) th.join();
    taken.assign(n, 0);
    for (size_t r = 0; r < n; ++r) {
        const bool paired = reads.hasMate(r);
        if (paired && (r & 1)) continue;       // decided once per pair, at the even mate
        const size_t mate = paired ? reads.mateOf(r) : r;
        if (of[r] == 0 && of[mate] == 0) continue;
        // The molecule has no way out, so a pair that leads out of it is a chimera: thinned like the others, or its share would grow.
        double keep = 0;
        if (of[r]) keep = d.list[of[r] - 1].keep;
        if (of[mate]) keep = std::max(keep, d.list[of[mate] - 1].keep);
        taken[r] = taken[mate] = 1;
        ++s.pairs;
        const double u = static_cast<double>(mix64(static_cast<uint64_t>(paired ? r / 2 : r) ^ 0x5a17f1c3ULL) >> 11) / 9007199254740992.0;
        if (u < keep) continue;
        ++s.left;
        leaveOut.push_back(static_cast<uint32_t>(r));
        if (paired) leaveOut.push_back(static_cast<uint32_t>(mate));
    }
    return s;
}

void deepFlow(const SequenceStore& reads, bool act, const std::vector<int>& ladder, int shortK, const KmerTable& shortWords,
              const std::vector<uint64_t>& shortHistogram, const GraphLimits& g, int threads, long long maxMemoryBytes,
              std::vector<uint32_t>& leaveOut, std::vector<uint32_t>& own) {
    own.clear();
    std::vector<int> ks = ladder;
    ::steady::sort(ks.rbegin(), ks.rend());
    KmerTable counted;
    const KmerTable* words = nullptr;
    DeepPieces d;
    for (const int k : ks) {
        if (k >= static_cast<int>(reads.maxReadLength())) continue;
        words = &shortWords;
        if (k == shortK) {
            d = findDeepPieces(shortWords, shortHistogram, k, reads.maxReadLength());
        } else {
            KmerCounter c(k, threads);
            c.setMemoryLimit(maxMemoryBytes);
            c.count(reads, {}, 0);
            if (c.exceededMemory()) continue;
            counted.clear();
            c.extractSolid(0, counted);
            words = &counted;
            d = findDeepPieces(counted, c.stats().histogram, k, reads.maxReadLength());
        }
        if (d.one.ok() && d.exitFrom >= 2) break;   // one copy is told from none
    }
    if (!words || !d.one.ok()) {
        std::fprintf(stderr, "  [deep-flow] act=%d k=0 pieces=0 own=0 thinned=0 pairs=0 left_out=0\n", act ? 1 : 0);
        return;
    }
    for (DeepMolecule& m : d.list) {
        if (!m.own()) continue;
        chooseKeep(m, d.one, g, d.k);
        if (m.keep < 1 || m.words >= g.readLength)
            std::fprintf(stderr, "  [deep-flow] molecule words=%zu depth=%.0f copies=%.1f branches=%zu weak_exit=%.0f breaks_now=%.1f breaks_then=%.2f keep=%.4f depth_then=%.0f\n",
                         m.words, m.depth, m.depth / d.one.mean, m.branches.size() / 2, m.weakExit, m.breaksNow, m.breaksThen, m.keep, m.keep * m.depth);
    }
    std::vector<uint8_t> taken;
    const DeepOwnStats s = deepOwnSelect(reads, d, *words, shortWords, threads, own, taken);
    std::fprintf(stderr, "  [deep-flow] act=%d k=%d one_copy=%.1f spread=%.0f deep_from=%u exit_from=%u pieces=%zu own=%zu thinned=%zu pairs=%zu left_out=%zu\n",
                 act ? 1 : 0, d.k, d.one.mean, d.one.spread, d.deepFrom, d.exitFrom, s.pieces, s.own, s.thinned, s.pairs, s.left);
    if (!act || s.thinned == 0) { own.clear(); return; }
    ::steady::sort(own.begin(), own.end());
    leaveOut.erase(std::remove_if(leaveOut.begin(), leaveOut.end(), [&](uint32_t r) { return taken[r] != 0; }), leaveOut.end());
    leaveOut.insert(leaveOut.end(), own.begin(), own.end());
    ::steady::sort(leaveOut.begin(), leaveOut.end());
}

}  // namespace ts
