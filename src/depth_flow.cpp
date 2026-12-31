#include "depth_flow.h"
#include "steady_sort.h"
#include "worker_pool.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
#include <thread>

#include "base_certainty.h"
#include "kmer.h"

namespace ts {
namespace depthflow {

using certainty::kWrongCost;

double negativeBinomial(double c, double m, double r) {
    return std::exp(std::lgamma(c + r) - std::lgamma(r) - std::lgamma(c + 1) + r * std::log(r / (r + m)) + c * std::log(m / (r + m)));
}

Fit fit(const std::vector<uint64_t>& h) {
    Fit out;
    if (h.size() < 8) return out;
    const size_t last = h.size() - 1;      // the top bucket is a floor, not a count
    // From two: the mates of one molecule overlap and count a word twice, right or wrong, so a climb from one to two is no mode.
    size_t v = 2;
    while (v + 1 < last && h[v + 1] < h[v]) ++v;
    // The mode by what the words of a count weigh together, as in KmerCounter::chooseCutoff: errors that several reads share are
    // many words of few reads.
    size_t mode = v;
    for (size_t c = v; c < last; ++c) if (static_cast<double>(h[c]) * static_cast<double>(c) > static_cast<double>(h[mode]) * static_cast<double>(mode)) mode = c;
    // In the valley as many words may be errors as not; one count further they have fallen by a large factor, and the genome's have risen.
    const size_t lo = v + 1, hi = std::min(last - 1, static_cast<size_t>(1.6 * static_cast<double>(mode)) + 1);
    if (mode <= v || hi < lo + 2) return out;
    out.valley = static_cast<uint32_t>(v);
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
        if (ll <= best) continue;
        best = ll;
        out.mean = m;
        out.spread = r;
        out.places = seen / mass;
        // No more of the genome's words can be there than words were seen.
        out.once = std::min(static_cast<double>(h[1]), out.places * negativeBinomial(1, m, r));
        out.twice = std::min(static_cast<double>(h[2]), out.places * negativeBinomial(2, m, r));
    }
    out.usable = out.places > 0;
    return out;
}

double gluedReads(const SequenceStore& reads, const KmerTable& solid, int k, int threads) {
    // Beside a glued point the count falls from that of the place to one at once. Where coverage just runs thin it falls by one read
    // at a time: from two.
    constexpr uint32_t kSeveral = 3;
    std::atomic<size_t> next{0}, found{0};
    auto worker = [&] {
        size_t mine = 0;
        for (;;) {
            const size_t from = next.fetch_add(4096);
            if (from >= reads.size()) break;
            for (size_t rd = from; rd < std::min(reads.size(), from + 4096); ++rd) {
                const int len = static_cast<int>(reads.length(rd));
                Kmer x = 0;
                int run = 0, gone = 0;
                uint32_t before = 0;          // count of the last solid word before the gap
                bool hit = false;
                for (int p = 0; p < len && !hit; ++p) {
                    const int c = reads.baseAt(rd, static_cast<uint32_t>(p));
                    if (c < 0) { run = 0; x = 0; before = 0; gone = 0; continue; }
                    x = pushBack(x, c, k);
                    if (++run < k) continue;
                    const uint32_t n = solid.get(canonical(x, k));
                    if (n == 0) { ++gone; continue; }
                    hit = gone > 0 && gone < k && before >= kSeveral && n >= kSeveral;
                    before = n;
                    gone = 0;
                }
                mine += hit;
            }
        }
        found += mine;
    };
    WorkerPool pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(worker);
    worker();
    for (auto& th : pool) th.join();
    return static_cast<double>(found.load());
}

Bridges bridgedPlaces(const SequenceStore& reads, const KmerTable& solid, int k, uint32_t valley, int threads) {
    // Away from the place the sequence comes back to the depth of this genome within the length of a read. Traces of other DNA, and
    // single molecules whose mates overlap, never do.
    const int reach = static_cast<int>(reads.totalBases() / std::max<size_t>(1, reads.size()));
    auto genome = [&](Kmer word, bool forward) {
        for (int step = 0; step <= reach; ++step) {
            if (solid.get(canonical(word, k)) > valley) return true;
            Kmer next = 0;
            uint32_t most = 0;
            for (int b = 0; b < 4; ++b) {
                const Kmer y = forward ? pushBack(word, b, k) : pushFront(word, b, k);
                if (const uint32_t n = solid.get(canonical(y, k)); n > most) { most = n; next = y; }
            }
            if (most == 0) return false;
            word = next;
        }
        return false;
    };
    std::atomic<size_t> next{0};
    using Way = std::pair<uint64_t, int>;                // the two words, and the bases between them
    std::vector<std::vector<Way>> parts(static_cast<size_t>(std::max(1, threads)));
    auto worker = [&](std::vector<Way>& mine) {
        for (;;) {
            const size_t from = next.fetch_add(4096);
            if (from >= reads.size()) break;
            for (size_t rd = from; rd < std::min(reads.size(), from + 4096); ++rd) {
                const int len = static_cast<int>(reads.length(rd));
                Kmer x = 0, start = 0;
                int run = 0, left = 0;                   // where the word `start` ends
                bool was = false, open = false;          // the word before is solid; a way from `start` that only this read shows
                for (int p = 0; p < len; ++p) {
                    const int c = reads.baseAt(rd, static_cast<uint32_t>(p));
                    if (c < 0) { run = 0; x = 0; was = open = false; continue; }
                    const Kmer before = x;
                    x = pushBack(x, c, k);
                    if (++run < k) continue;
                    if (solid.contains(canonical(x, k))) {
                        if (open) {
                            const int own = reads.baseAt(rd, static_cast<uint32_t>(p - k));   // the base before this word
                            bool other = false;
                            for (int b = 0; b < 4 && !other; ++b) other = b != own && solid.contains(canonical(pushFront(x, b, k), k));
                            const uint64_t s = kmerHash(canonical(start, k)), e = kmerHash(canonical(x, k));
                            if (!other && genome(start, false) && genome(x, true)) mine.push_back({(s ^ e) + 0x9e3779b97f4a7c15ULL * (s + e), std::max(0, p - k - left)});   // the same from either strand
                        }
                        was = true;
                        open = false;
                        continue;
                    }
                    if (was) {
                        open = true;
                        start = before;
                        left = p - 1;
                        for (int b = 0; b < 4 && open; ++b) open = b == c || !solid.contains(canonical(pushBack(before, b, k), k));
                    }
                    was = false;
                }
            }
        }
    };
    WorkerPool pool;
    for (size_t t = 1; t < parts.size(); ++t) pool.emplace_back(worker, std::ref(parts[t]));
    worker(parts[0]);
    for (auto& th : pool) th.join();
    std::vector<Way> all;
    for (const auto& p : parts) all.insert(all.end(), p.begin(), p.end());
    ::steady::sort(all.begin(), all.end());
    Bridges out{0, 0};
    for (size_t i = 0; i < all.size(); ++i) if (i == 0 || all[i].first != all[i - 1].first) { ++out.places; out.bases += all[i].second; }
    return out;
}

Forecast weigh(const Fit& w, double readLength, int k, const weakk::ErrorRates& rates, double glued, const Bridges& bridged) {
    Forecast f;
    f.bridged = bridged;
    f.words = w;
    const double words = readLength - k + 1;
    if (!w.usable || words <= 1) return f;
    f.breaksTwo = 2 * w.twice / words;
    f.breaksOne = w.once / words;
    f.single = w.places * negativeBinomial(1, w.mean * readLength / words, w.spread);
    double healed = f.breaksTwo - f.breaksOne;
    if (bridged.places >= 0) {
        healed = std::max(0.0, std::min(healed, bridged.places));
        f.single = std::min(f.single, bridged.places > 0 ? bridged.bases * healed / bridged.places : 0.0);
    }
    // Two classes of calls where the reads carry qualities (weak_kmer.h): `other` is the share that makes up the rate of all.
    double share = 0, sure = rates.all;
    if (rates.byQuality && rates.other > rates.confident) {
        sure = rates.confident;
        share = std::min(1.0, std::max(0.0, (rates.all - rates.confident) / (rates.other - rates.confident)));
    }
    for (const auto& [part, rate] : {std::pair<double, double>{1.0 - share, sure}, {share, rates.other}}) {
        if (part <= 0) continue;
        if (rate * (1.0 + kWrongCost) > 1.0) f.open += part * f.single; else f.letters += part * rate * f.single;
    }
    // A glued read is found where both pieces lie among three reads and more; the chance that a read lies there, and that it lies alone.
    const double seen = w.mean * w.places, several = 1.0 - (w.once + 2 * w.twice) / seen, alone = w.once / seen;
    if (several <= 0) return f;            // nothing stands in three reads: such reads cannot be told, so their number is not known
    f.gluedReads = glued / (several * several);
    f.glued = f.gluedReads * alone;
    f.worth = healed - kWrongCost * (f.letters + f.glued);
    f.start = f.worth >= 1.0;
    return f;
}

Forecast forecast(const std::vector<uint64_t>& histogram, const SequenceStore& reads, const KmerTable& solid, int k, const weakk::ErrorRates& rates, int threads) {
    const double length = static_cast<double>(reads.totalBases()) / static_cast<double>(std::max<size_t>(1, reads.size()));
    const Fit words = fit(histogram);
    Forecast f = weigh(words, length, k, rates, 0);
    // Costs only lower it: a library with nothing to heal is not read again.
    if (f.start) f = weigh(words, length, k, rates, gluedReads(reads, solid, k, threads), bridgedPlaces(reads, solid, k, words.valley, threads));
    return f;
}

void log(const Forecast& f, long long mode, int onceWords) {
    std::fprintf(stderr, "  [depth-flow] mode=%lld words_per_place=%.1f spread=%.0f real_once=%.0f real_twice=%.0f breaks_floor2=%.1f breaks_floor1=%.1f bridged=%.0f bridged_bases=%.0f single_bases=%.0f "
                         "wrong_letters=%.2f open_letters=%.0f glued_reads=%.0f glued_alone=%.2f worth=%.1f once_words=%d\n",
                 mode, f.words.mean, f.words.spread, f.words.once, f.words.twice, f.breaksTwo, f.breaksOne, f.bridged.places, f.bridged.bases, f.single, f.letters, f.open, f.gluedReads, f.glued, f.worth, onceWords);
}

}  // namespace depthflow
}  // namespace ts
