// See mate_words.h.
#include "mate_words.h"

#include <algorithm>
#include <atomic>
#include <cstdio>

#include "util.h"
#include "worker_pool.h"

namespace ts {
namespace {

// A pair as it lies on its fragment; quality 0 for all when none was kept: they are then learned as one class.
void lay(const SequenceStore& reads, size_t pair, matejoin::Mates& out) {
    const size_t r = 2 * pair;
    const bool known = reads.hasSequencedQualities();
    const uint32_t A = reads.length(r), B = reads.length(r + 1);
    out.a.resize(A);
    out.qa.assign(A, 0);
    out.b.resize(B);
    out.qb.assign(B, 0);
    auto quality = [&](size_t read, uint32_t p) { return static_cast<uint8_t>(known ? std::min(63, std::max(0, reads.sequencedQualityAt(read, p))) : 0); };
    for (uint32_t p = 0; p < A; ++p) { out.a[p] = static_cast<int8_t>(reads.baseAt(r, p)); out.qa[p] = quality(r, p); }
    for (uint32_t p = 0; p < B; ++p) {
        const int c = reads.baseAt(r + 1, B - 1 - p);
        out.b[p] = static_cast<int8_t>(c < 0 ? -1 : 3 - c);
        out.qb[p] = quality(r + 1, B - 1 - p);
    }
}

// How likely the letter of a read is wrong, as learned for its quality: one that the corrector put there rests on other reads and stands above
// every quality. Without qualities all letters are alike.
double doubt(const SequenceStore& reads, const matejoin::Model& m, size_t read, uint32_t p) {
    if (!reads.hasSequencedQualities()) return 1;
    const int was = reads.sequencedBaseAt(read, p);
    return was >= 0 && was != reads.baseAt(read, p) ? 0 : m.wrong[std::min(63, std::max(0, reads.sequencedQualityAt(read, p)))];
}

// fn(block) for every block of pairs, by several threads.
constexpr size_t kBlock = 4096;
template <typename Fn>
void overBlocks(size_t pairs, int threads, Fn&& fn) {
    const size_t blocks = (pairs + kBlock - 1) / kBlock;
    std::atomic<size_t> next{0};
    auto work = [&](int) { for (size_t b; (b = next.fetch_add(1)) < blocks;) fn(b); };
    WorkerPool pool;
    for (int i = 1; i < threads; ++i) pool.emplace_back(work, i);
    work(0);
    for (auto& w : pool) w.join();
}

}  // namespace

void MateWords::find(const SequenceStore& reads, int threads) {
    util::Timer t;
    constexpr size_t kLearn = 60000;      // pairs, evenly spread
    const size_t n = reads.pairCount(), some = std::min(n, kLearn);
    length_.clear();
    joined_ = 0;
    model_ = matejoin::learn(some, [&](size_t i, matejoin::Mates& out) { lay(reads, n / some * i, out); }, threads);
    double expected = 0;
    if (model_.usable) {
        length_.assign(n, 0);
        std::vector<double> wrong((n + kBlock - 1) / kBlock, 0);
        std::atomic<size_t> sure{0};
        overBlocks(n, threads, [&](size_t b) {
            static thread_local matejoin::Mates p;
            size_t mine = 0;
            for (size_t i = b * kBlock; i < std::min(n, (b + 1) * kBlock); ++i) {
                lay(reads, i, p);
                const matejoin::Join j = matejoin::judge(p, model_);
                if (!j.sure() || j.length > UINT16_MAX) continue;
                length_[i] = static_cast<uint16_t>(j.length);
                wrong[b] += j.wrong;
                ++mine;
            }
            sure += mine;
        });
        joined_ = sure.load();
        for (const double w : wrong) expected += w;
    }
    std::fprintf(stderr, "[mate-join] pairs=%zu learned_from=%zu usable=%d longer_than_both_reads=%.3f median_of_the_others=%d wrong_letters=%.5f repeats=%.2e periods=%.2e joined=%zu expected_wrong=%.1f %.1fs\n",
                 n, some, model_.usable ? 1 : 0, model_.beyond, model_.middle, model_.meanWrong, model_.repeats[0] * model_.top, model_.period * model_.top, joined_, expected, t.elapsed());
}

MateWords::Settled MateWords::settle(SequenceStore& reads, int threads) const {
    Settled s;
    if (!any()) return s;
    struct Change { size_t read; uint32_t at; int8_t base; };
    const size_t n = length_.size();
    std::vector<std::vector<Change>> changes((n + kBlock - 1) / kBlock);
    std::vector<Settled> part(changes.size());
    overBlocks(n, threads, [&](size_t b) {
        for (size_t i = b * kBlock; i < std::min(n, (b + 1) * kBlock); ++i) {
            const int f = length_[i];
            if (!f) continue;
            const size_t r = 2 * i;
            const int A = static_cast<int>(reads.length(r)), B = static_cast<int>(reads.length(r + 1));
            for (int q = std::max(0, f - B); q < std::min(A, f); ++q) {
                const uint32_t u = static_cast<uint32_t>(q), v = static_cast<uint32_t>(f - 1 - q);
                const int x = reads.baseAt(r, u), c = reads.baseAt(r + 1, v), y = c < 0 ? -1 : 3 - c;
                if (x == y) continue;
                if (x >= 0 && y >= 0) {
                    const double dx = doubt(reads, model_, r, u), dy = doubt(reads, model_, r + 1, v);
                    if (dx == dy) { ++part[b].open; continue; }
                    ++part[b].changed;
                    if (dx < dy) changes[b].push_back({r + 1, v, static_cast<int8_t>(3 - x)});
                    else changes[b].push_back({r, u, static_cast<int8_t>(y)});
                } else {
                    ++part[b].givenBack;
                    if (y < 0) changes[b].push_back({r + 1, v, static_cast<int8_t>(3 - x)});
                    else changes[b].push_back({r, u, static_cast<int8_t>(y)});
                }
            }
        }
    });
    for (size_t b = 0; b < changes.size(); ++b) {
        for (const Change& c : changes[b]) reads.setBase(c.read, c.at, c.base);
        s.givenBack += part[b].givenBack;
        s.changed += part[b].changed;
        s.open += part[b].open;
    }
    return s;
}

bool MateWords::whole(const SequenceStore& reads, size_t pair, int k, Whole& out) const {
    const int f = lengthOf(pair);
    if (f < k) return false;
    const size_t r = 2 * pair;
    const int A = static_cast<int>(reads.length(r)), start = f - static_cast<int>(reads.length(r + 1));       // of the second read
    if (start <= 0 || A >= f || A <= start || k <= A - start + 1) return false;       // one read holds it all, no overlap, or no word is missing
    out.first = A;
    out.second = start;
    out.text.resize(static_cast<size_t>(f));
    for (int q = 0; q < f; ++q) {
        const int x = q < A ? reads.baseAt(r, static_cast<uint32_t>(q)) : -1;
        const int c = q >= start ? reads.baseAt(r + 1, static_cast<uint32_t>(f - 1 - q)) : -1, y = c < 0 ? -1 : 3 - c;
        int is = x < 0 ? y : x;
        if (x >= 0 && y >= 0 && x != y) {
            const double u = doubt(reads, model_, r, static_cast<uint32_t>(q)), v = doubt(reads, model_, r + 1, static_cast<uint32_t>(f - 1 - q));
            is = u < v ? x : v < u ? y : -1;
        }
        out.text[static_cast<size_t>(q)] = static_cast<int8_t>(is);
    }
    return true;
}

SequenceStore MateWords::texts(const SequenceStore& reads, int k, int threads) const {
    SequenceStore out;
    if (!any()) return out;
    const size_t n = length_.size();
    // The stretch of pair i on its fragment, [from, to); false when nothing is missing or a letter of the overlap is not known.
    struct Piece { int from = 0, to = 0; };
    auto pieceOf = [&](size_t i, Piece& p, Whole& w) {
        if (!whole(reads, i, k, w)) return false;
        for (int q = w.second; q < w.first; ++q) if (w.text[static_cast<size_t>(q)] < 0) return false;
        p.from = w.second;
        p.to = w.first;
        while (p.from > std::max(0, w.first - k + 1) && w.text[static_cast<size_t>(p.from) - 1] >= 0) --p.from;
        while (p.to < std::min(static_cast<int>(w.text.size()), w.second - 1 + k) && w.text[static_cast<size_t>(p.to)] >= 0) ++p.to;
        return p.to - p.from >= k;
    };
    const size_t blocks = (n + kBlock - 1) / kBlock;
    std::vector<uint8_t> has(n, 0);
    std::vector<uint32_t> longs(n, 0);
    std::vector<size_t> before(blocks + 1, 0);
    overBlocks(n, threads, [&](size_t b) {
        size_t mine = 0;
        Whole w;
        for (size_t i = b * kBlock; i < std::min(n, (b + 1) * kBlock); ++i) {
            Piece p;
            if (pieceOf(i, p, w)) longs[b * kBlock + mine++] = static_cast<uint32_t>(p.to - p.from), has[i] = 1;
        }
        before[b + 1] = mine;
    });
    size_t total = 0;                                  // the lengths, moved together
    for (size_t b = 0; b < blocks; ++b) {
        const size_t mine = before[b + 1];
        std::copy_n(longs.begin() + static_cast<long>(b * kBlock), mine, longs.begin() + static_cast<long>(total));
        before[b] = total;
        total += mine;
    }
    longs.resize(total);
    out.makeRoom(longs);
    std::vector<uint32_t>().swap(longs);
    overBlocks(n, threads, [&](size_t b) {
        Whole w;
        size_t at = before[b];
        for (size_t i = b * kBlock; i < std::min(n, (b + 1) * kBlock); ++i) {
            if (!has[i]) continue;
            Piece p;
            pieceOf(i, p, w);
            out.put(at++, std::vector<int8_t>(w.text.begin() + p.from, w.text.begin() + p.to));
        }
    });
    return out;
}

}  // namespace ts
