// What the steps after the last k share: work handed out by item, and flat tables of words in place of hash maps of vectors.
// What any of it returns depends on the input alone, not on the number of threads.
#pragma once
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <memory>
#include <vector>

#include "graph.h"
#include "kmer.h"
#include "word_places.h"
#include "worker_pool.h"

namespace ts {

// one(i) for every i < n, the lowest free i first, on `threads` threads. What one(i) writes must depend on i alone, or be a sum.
template <class Fn> void shareOut(size_t n, int threads, Fn&& one) {
    std::atomic<size_t> next{0};
    auto run = [&] { for (size_t i; (i = next.fetch_add(1)) < n;) one(i); };
    WorkerPool pool;
    for (size_t t = 1; t < std::min(static_cast<size_t>(std::max(1, threads)), n); ++t) if (!pool.start(run)) break;
    run();
    pool.join();
}

// Unitigs [group[q], group[q + 1]) of about equal length together, a few groups per thread.
inline std::vector<size_t> unitigGroups(const UnitigGraph& g, int threads) {
    std::vector<size_t> group{0};
    size_t total = 0, held = 0;
    for (const Unitig& u : g.nodes) if (!u.deleted) total += u.seq.size();
    for (size_t u = 0; u < g.nodes.size(); ++u) {
        if (!g.nodes[u].deleted) held += g.nodes[u].seq.size();
        if (held * static_cast<size_t>(std::max(1, threads)) * 4 >= total || u + 1 == g.nodes.size()) { group.push_back(u + 1); held = 0; }
    }
    return group;
}

// one(u) for every live unitig.
template <class Fn> void eachUnitig(const UnitigGraph& g, int threads, Fn&& one) {
    const std::vector<size_t> group = unitigGroups(g, threads);
    shareOut(group.size() - 1, threads, [&](size_t q) {
        for (size_t u = group[q]; u < group[q + 1]; ++u) if (!g.nodes[u].deleted) one(static_cast<uint32_t>(u));
    });
}

// From a key to the values given for it, in the order they were given.
template <class Key, class Value> class ValuesOf {
public:
    struct Item { Key key; Value value; };
    ValuesOf() = default;
    explicit ValuesOf(const std::vector<Item>& given, int threads = 1)
        : ValuesOf(given.size(), threads, [&](auto&& give) { for (const Item& i : given) give(i.key, i.value); }) {}
    // `all(give)` calls give(key, value) for every item, at most `most`, in the same order each time it is called.
    template <class All> ValuesOf(size_t most, int threads, const All& all) {
        while ((size_t{1} << bits_) < 2 * most && bits_ < 31) ++bits_;
        const size_t buckets = size_t{1} << bits_, parts = static_cast<size_t>(std::max(1, threads));
        head_.assign(buckets + 2, 0);
        // Every thread goes through all items and takes those of its own buckets.
        auto pass = [&](auto&& take) {
            shareOut(parts, threads, [&](size_t p) {
                const size_t from = buckets * p / parts, to = buckets * (p + 1) / parts;
                all([&](Key key, const Value& value) { const size_t b = bucket(key); if (b >= from && b < to) take(b, key, value); });
            });
        };
        pass([&](size_t b, Key, const Value&) { ++head_[b + 2]; });
        for (size_t b = 2; b < head_.size(); ++b) head_[b] += head_[b - 1];
        items_.resize(head_.back());
        pass([&](size_t b, Key key, const Value& value) { items_[head_[b + 1]++] = {key, value}; });   // ends as the begin of b + 1
    }
    bool empty() const { return items_.empty(); }
    template <class Fn> void each(Key key, Fn&& fn) const {
        if (items_.empty()) return;
        const size_t b = bucket(key);
        for (uint32_t i = head_[b]; i < head_[b + 1]; ++i) if (items_[i].key == key) fn(items_[i].value);
    }
    // fn(value) for the values of all these keys, key by key. A table is larger than any cache: what a read asks for is fetched together.
    template <class Fn> void eachOf(const std::vector<Key>& keys, Fn&& fn) const {
        if (items_.empty()) return;
        for (const Key key : keys) __builtin_prefetch(&head_[bucket(key)]);
        for (const Key key : keys) if (const size_t b = bucket(key); head_[b] < head_[b + 1]) __builtin_prefetch(&items_[head_[b]]);
        for (const Key key : keys) each(key, fn);
    }

private:
    size_t bucket(Key key) const { const uint64_t x = key; return static_cast<size_t>(((x ^ (x >> 31)) * 0x9E3779B97F4A7C15ull) >> (64 - bits_)); }
    std::vector<Item> items_;
    std::vector<uint32_t> head_;   // where each bucket begins
    int bits_ = 1;
};

// A number for each key, at most `most` keys; no key is UINT64_MAX.
class NumberOf {
public:
    static constexpr uint32_t kNew = UINT32_MAX;
    explicit NumberOf(size_t most) {
        while ((size_t{1} << bits_) < 2 * most) ++bits_;
        key_.assign(size_t{1} << bits_, UINT64_MAX);
        number_.assign(size_t{1} << bits_, kNew);
    }
    uint32_t& operator[](uint64_t key) {   // kNew the first time
        size_t i = static_cast<size_t>(((key ^ (key >> 31)) * 0x9E3779B97F4A7C15ull) >> (64 - bits_));
        while (key_[i] != UINT64_MAX && key_[i] != key) i = (i + 1) & (key_.size() - 1);
        key_[i] = key;
        return number_[i];
    }

private:
    std::vector<uint64_t> key_;
    std::vector<uint32_t> number_;
    int bits_ = 1;
};

// Every canonical word of k <= 31 bases that stands at ONE place of the live graph, and that place: what puts a read on a unitig.
// With `shortest`, of its unitigs of that length and more.
class UniqueWords {
public:
    static constexpr uint64_t kNone = WordPlaces::kNone;
    UniqueWords() = default;
    UniqueWords(const UnitigGraph& g, int k, int threads, size_t shortest = 0) {
        if (k < 1 || k > 31) return;
        std::vector<const std::string*> texts;
        for (size_t u = 0; u < g.nodes.size(); ++u) {
            if (g.nodes[u].deleted || g.nodes[u].seq.size() < shortest) continue;
            texts.push_back(&g.nodes[u].seq);
            unitig_.push_back(static_cast<uint32_t>(u));
        }
        words_ = WordPlaces(texts, k, threads);
    }

    // (unitig << 33) | (where it starts << 1) | (1: the word is the other strand's), or kNone.
    uint64_t find(uint64_t word) const { return onUnitig(words_.only(word)); }
    void ahead(uint64_t word, int stage) const { words_.ahead(word, stage); }        // see WordPlaces
    bool empty() const { return words_.size() == 0; }
    // fn(i, find(words[i])) for each of them, in their order. The table is larger than any cache: what a read asks for is fetched together.
    template <class Fn> void findAll(const std::vector<uint64_t>& words, Fn&& fn) const {
        for (int stage = 0; stage < 2; ++stage) for (const uint64_t w : words) words_.ahead(w, stage);
        for (size_t i = 0; i < words.size(); ++i) fn(i, find(words[i]));
    }
    // The places of all words that have one, in no order that means anything.
    template <class Fn> void eachPlace(Fn&& fn) const { words_.eachOnly([&](uint64_t place) { fn(onUnitig(place)); }); }

private:
    uint64_t onUnitig(uint64_t place) const {
        return place == kNone ? kNone : static_cast<uint64_t>(unitig_[place >> 33]) << 33 | (place & ((uint64_t{1} << 33) - 1));
    }
    WordPlaces words_;
    std::vector<uint32_t> unitig_;        // of the texts of words_
};

}  // namespace ts
