// See last_witness.h.
#include "last_witness.h"
#include "steady_sort.h"
#include "worker_pool.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <thread>

#include "kmer.h"

namespace ts {
namespace {

struct Crossing {
    uint32_t read = 0, first = 0;    // the last whole word before the hidden letters begins at `first`
    uint32_t own = 0, shown = 0;
    double doubt = 0;                // -log of the chance that all the read's own letters are right
    std::vector<int8_t> letters;     // from `first` to the end of the first whole word behind
};

enum class Place { Known, Open, Elsewhere };

// The words over the hidden letters: all there, or missing between two words that end there in every read, or not.
template <class Seen> Place look(const std::vector<int8_t>& s, int k, const Seen& seen) {
    Kmer x{};
    for (int i = 0; i < k; ++i) x = pushBack(x, s[static_cast<size_t>(i)], k);
    bool was = true, all = true;                        // the first and the last word are words of the read itself
    for (size_t i = static_cast<size_t>(k); i < s.size(); ++i) {
        const Kmer y = pushBack(x, s[i], k);
        const bool is = seen(y);
        if (was && !is) { for (int c = 0; c < 4; ++c) if (seen(pushBack(x, c, k))) return Place::Elsewhere; }
        if (!was && is) { for (int c = 0; c < 4; ++c) if (seen(pushFront(y, c, k))) return Place::Elsewhere; }
        all = all && is;
        was = is;
        x = y;
    }
    return all ? Place::Known : Place::Open;
}

}  // namespace

LastWitness giveBackLastWitness(SequenceStore& reads, const std::vector<HiddenStretch>& hidden, const KmerTable& seen, int k,
                                int threads, const std::function<void(size_t, std::vector<double>&)>& wrong) {
    LastWitness out;
    const auto began = std::chrono::steady_clock::now();
    if (hidden.empty() || seen.size() == 0) return out;
    std::vector<HiddenStretch> h(hidden);
    ::steady::sort(h.begin(), h.end(), [](const HiddenStretch& a, const HiddenStretch& b) { return a.read != b.read ? a.read < b.read : a.from < b.from; });
    std::vector<size_t> starts;                         // first stretch of every read
    for (size_t i = 0; i < h.size(); ++i) if (!i || h[i].read != h[i - 1].read) starts.push_back(i);
    starts.push_back(h.size());
    const auto inReads = [&](const Kmer& x) { return seen.contains(canonical(x, k)); };

    // 1. Every stretch for itself, beside what the reads show now.
    threads = std::max(1, threads);
    std::vector<std::vector<Crossing>> found(static_cast<size_t>(threads));
    std::vector<LastWitness> counts(static_cast<size_t>(threads));
    auto work = [&](int tid) {
        LastWitness& n = counts[static_cast<size_t>(tid)];
        std::vector<int8_t> code, own, left, right;
        std::vector<double> rate;
        for (size_t g = static_cast<size_t>(tid); g + 1 < starts.size(); g += static_cast<size_t>(threads)) {
            const uint32_t r = h[starts[g]].read;
            const int len = static_cast<int>(reads.length(r));
            code.assign(static_cast<size_t>(len), -1);
            own.assign(static_cast<size_t>(len), -1);
            for (int p = 0; p < len; ++p) code[static_cast<size_t>(p)] = own[static_cast<size_t>(p)] = static_cast<int8_t>(reads.baseAt(r, static_cast<uint32_t>(p)));
            for (size_t i = starts[g]; i < starts[g + 1]; ++i)
                for (uint32_t p = h[i].from; p < std::min(h[i].to, static_cast<uint32_t>(len)); ++p) own[p] = static_cast<int8_t>(reads.rawBaseAt(r, p));
            rate.clear();
            int run = 0, last = -1;                     // letters without a gap up to here; begin of the last whole word
            for (int p = 0; p < len; ++p) {
                run = code[static_cast<size_t>(p)] < 0 ? 0 : run + 1;
                if (run < k) continue;
                const int word = p - k + 1, before = last;
                last = word;
                if (before < 0 || word == before + 1) continue;
                const int a = before + k, b = word - 1;     // the letters between the two words
                bool ours = false;
                for (int q = a; q <= b; ++q) ours = ours || (code[static_cast<size_t>(q)] < 0 && own[static_cast<size_t>(q)] >= 0);
                if (!ours) continue;
                ++n.stretches;
                // What do other reads show for each hidden letter, coming from either side?
                auto walk = [&](std::vector<int8_t>& says, bool forward) {
                    says.assign(static_cast<size_t>(b - a + 1), -1);
                    Kmer x{};
                    for (int i = 0; i < k; ++i) x = pushBack(x, code[static_cast<size_t>((forward ? before : word) + i)], k);
                    for (int q = forward ? a : b; q >= a && q <= b; q += forward ? 1 : -1) {
                        const size_t at = static_cast<size_t>(q);
                        int c = code[at];
                        if (c < 0) {
                            int shown = 0, one = -1;
                            for (int y = 0; y < 4; ++y) if (inReads(forward ? pushBack(x, y, k) : pushFront(x, y, k))) { ++shown; one = y; if (y == own[at]) { one = y; shown = 1; break; } }
                            if (shown == 1) says[static_cast<size_t>(q - a)] = static_cast<int8_t>(c = one);
                            else c = own[at];
                            if (c < 0) break;
                        }
                        x = forward ? pushBack(x, c, k) : pushFront(x, c, k);
                    }
                };
                walk(left, true);
                walk(right, false);
                Crossing c;
                c.read = r;
                c.first = static_cast<uint32_t>(before);
                c.letters.assign(code.begin() + before, code.begin() + word + k);
                bool differ = false, unread = false;
                for (int q = a; q <= b; ++q) {
                    int8_t& letter = c.letters[static_cast<size_t>(q - before)];
                    if (letter >= 0) continue;
                    const int8_t l = left[static_cast<size_t>(q - a)], t = right[static_cast<size_t>(q - a)], mine = own[static_cast<size_t>(q)];
                    if (l >= 0 && t >= 0 && l != t) { differ = true; break; }
                    if (l >= 0 || t >= 0) { letter = std::max(l, t); ++c.shown; continue; }
                    if (mine < 0) { unread = true; break; }
                    letter = mine;
                    ++c.own;
                    if (rate.empty()) wrong(r, rate);
                    const double e = static_cast<size_t>(q) < rate.size() ? rate[static_cast<size_t>(q)] : 0.0;
                    c.doubt -= std::log1p(-std::min(e, 0.999999));
                }
                if (differ) { ++n.elsewhere; continue; }
                if (unread) { ++n.unread; continue; }
                const Place place = look(c.letters, k, inReads);
                if (place == Place::Known) ++n.known;
                else if (place == Place::Elsewhere) ++n.elsewhere;
                else found[static_cast<size_t>(tid)].push_back(std::move(c));
            }
        }
    };
    WorkerPool pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(work, t);
    work(0);
    for (auto& t : pool) t.join();
    for (const LastWitness& n : counts) { out.stretches += n.stretches; out.known += n.known; out.elsewhere += n.elsewhere; out.unread += n.unread; }

    // 2. The least doubtful first; each one stands beside those already given back. What says the same as they do is given back too.
    std::vector<Crossing> all;
    for (auto& v : found) { for (Crossing& c : v) all.push_back(std::move(c)); std::vector<Crossing>().swap(v); }
    ::steady::sort(all.begin(), all.end(), [](const Crossing& a, const Crossing& b) { return a.doubt != b.doubt ? a.doubt < b.doubt : a.read != b.read ? a.read < b.read : a.first < b.first; });
    size_t words = 0;
    for (const Crossing& c : all) words += c.letters.size() - static_cast<size_t>(k) - 1;
    KmerTable added(words);
    const auto now = [&](const Kmer& x) { const Kmer y = canonical(x, k); return seen.contains(y) || added.contains(y); };
    for (const Crossing& c : all) {
        if (look(c.letters, k, now) == Place::Elsewhere) { ++out.taken; continue; }
        Kmer x{};
        for (size_t i = 0; i < c.letters.size(); ++i) {
            x = pushBack(x, c.letters[i], k);
            if (i + 1 >= static_cast<size_t>(k)) if (const Kmer y = canonical(x, k); !seen.contains(y)) added.put(y, 1);
            const uint32_t p = c.first + static_cast<uint32_t>(i);
            if (reads.baseAt(c.read, p) >= 0) continue;
            if (reads.rawBaseAt(c.read, p) == c.letters[i]) reads.unmaskRange(c.read, p, p + 1); else reads.setBase(c.read, p, c.letters[i]);
        }
        ++out.given;
        out.own += c.own;
        out.shown += c.shown;
    }
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
    return out;
}

}  // namespace ts
