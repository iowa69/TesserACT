// WordPlaces: where the words of k letters (31 at most) stand in the records or unitigs, the one table of all steps that place reads.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "kmer.h"
#include "second_layer_parallel.h"
#include "steady_sort.h"

namespace ts {

// Entries with a `word`, in the order of words and, for one word, of <. Made in parts on all threads; the same for any number of them.
template <class Entry>
class WordTable {
public:
    size_t size() const { return size_; }
    const Entry* begin() const { return entries_.get(); }     // the entries of one word stand together
    const Entry* end() const { return entries_.get() + size_; }
    std::pair<const Entry*, const Entry*> find(uint64_t word) const {
        if (size_ == 0) return {nullptr, nullptr};
        const size_t b = bucket(word);
        const Entry *first = entries_.get() + first_[b], *last = entries_.get() + first_[b + 1];
        const Entry* e = std::lower_bound(first, last, word, [](const Entry& x, uint64_t w) { return x.word < w; });
        const Entry* end = e;
        while (end != last && end->word == word && end - e < 4) ++end;
        if (end - e == 4) end = std::upper_bound(end, last, word, [](uint64_t w, const Entry& x) { return w < x.word; });
        return {e, end};
    }
    // For who asks for several words: ahead(w, 0) for all of them, ahead(w, 1) for all, then find(). What they need comes from memory together.
    void ahead(uint64_t word, int stage) const {
        if (size_ == 0) return;
        const uint32_t* const first = &first_[bucket(word)];
        if (stage == 0) __builtin_prefetch(first); else __builtin_prefetch(entries_.get() + *first);
    }
    // each(part, take) hands every entry of a part to take(entry). It is called twice for each part; `most` entries in all, less than 2^32.
    template <class Each> void make(size_t parts, size_t most, int threads, const Each& each) {
        bits_ = 8;
        while (bits_ < 26 && (size_t{4} << bits_) < most) ++bits_;
        // Counted two buckets ahead, so that placing the entries turns the counts into the beginnings.
        const size_t buckets = size_t{1} << bits_;
        first_.assign(buckets + 2, 0);
        secondlayer::parallel(parts, threads, [&](size_t i) { each(i, [&](const Entry& e) { __atomic_fetch_add(&first_[bucket(e.word) + 2], 1u, __ATOMIC_RELAXED); }); });
        for (size_t b = 2; b < first_.size(); ++b) first_[b] += first_[b - 1];
        size_ = first_.back();
        entries_.reset(new Entry[size_]);
        secondlayer::parallel(parts, threads, [&](size_t i) { each(i, [&](const Entry& e) { entries_[__atomic_fetch_add(&first_[bucket(e.word) + 1], 1u, __ATOMIC_RELAXED)] = e; }); });
        constexpr size_t kBlock = 4096;
        secondlayer::parallel((buckets + kBlock - 1) / kBlock, threads, [&](size_t i) {
            for (size_t b = i * kBlock; b < std::min(buckets, (i + 1) * kBlock); ++b)
                ::steady::sort(entries_.get() + first_[b], entries_.get() + first_[b + 1], [](const Entry& x, const Entry& y) { return x.word != y.word ? x.word < y.word : x < y; });
        });
    }

private:
    size_t bucket(uint64_t word) const { return static_cast<size_t>((word * 0x9E3779B97F4A7C15ULL) >> (64 - bits_)); }

    int bits_ = 8;
    size_t size_ = 0;
    std::unique_ptr<Entry[]> entries_;
    std::vector<uint32_t> first_;
};

// The words of k letters of some texts, each the smaller of itself and its reverse complement, with their places:
// text << 33 | position << 1 | strand (0: the word as written is the smaller). 10 bytes for a word: it is scrambled one to one, its
// first bits say in which bucket it stands, and the entry holds the other bits, then the position counted through all texts, then the
// strand. The places of a word are found in ascending order.
class WordPlaces {
public:
    static constexpr uint64_t kNone = UINT64_MAX;

    WordPlaces() = default;
    WordPlaces(const std::vector<const std::string*>& records, int k, int threads) { fill(records, k, threads); }
    WordPlaces(const std::vector<std::string>& records, int k, int threads) {
        std::vector<const std::string*> all;
        for (const std::string& r : records) all.push_back(&r);
        fill(all, k, threads);
    }

    // Appends a letter to a word and to its reverse complement.
    static void push(uint64_t& f, uint64_t& r, int b, int k) {
        f = ((f << 2) | static_cast<uint64_t>(b)) & ((uint64_t{1} << (2 * k)) - 1);
        r = (r >> 2) | (static_cast<uint64_t>(3 - b) << (2 * (k - 1)));
    }

    // The places of a word, one after the other: *at is one of them.
    class At {
    public:
        At(const WordPlaces* of, size_t i) : of_(of), i_(i) {}
        uint64_t operator*() const { return of_->where(i_); }
        At& operator++() { ++i_; return *this; }
        bool operator!=(const At& o) const { return i_ != o.i_; }
        bool operator==(const At& o) const { return i_ == o.i_; }
        size_t index() const { return i_; }                    // among all places, 0 .. size() - 1
        std::ptrdiff_t operator-(const At& o) const { return static_cast<std::ptrdiff_t>(i_) - static_cast<std::ptrdiff_t>(o.i_); }
    private:
        const WordPlaces* of_;
        size_t i_;
    };
    size_t size() const { return size_; }
    At at(size_t index) const { return At(this, index); }
    size_t bytes() const { return size_ * sizeof(uint64_t) + first_.capacity() * sizeof(uint32_t); }
    std::pair<At, At> find(uint64_t word) const {
        if (size_ == 0 || (word & ~mask_) != 0) return {At(this, 0), At(this, 0)};
        const uint64_t s = scramble(word), b = s >> rest_, tail = s & ((uint64_t{1} << rest_) - 1);
        size_t i = first_[b], end = first_[b + 1];
        if (end - i > 16) i = static_cast<size_t>(std::lower_bound(entries_.get() + i, entries_.get() + end, tail << low_) - entries_.get());
        else while (i < end && entries_[i] >> low_ < tail) ++i;
        size_t to = i;
        while (to < end && to - i < 16 && entries_[to] >> low_ == tail) ++to;
        if (to - i == 16) to = static_cast<size_t>(std::upper_bound(entries_.get() + to, entries_.get() + end, tail << low_ | ((uint64_t{1} << low_) - 1)) - entries_.get());
        return {At(this, i), At(this, to)};
    }
    // As in WordTable.
    void ahead(uint64_t word, int stage) const {
        if (size_ == 0 || (word & ~mask_) != 0) return;
        const uint32_t* const first = &first_[scramble(word) >> rest_];
        if (stage == 0) __builtin_prefetch(first); else __builtin_prefetch(entries_.get() + *first);
    }
    // The place of a word that stands once, or kNone.
    uint64_t only(uint64_t word) const {
        const auto at = find(word);
        return at.second - at.first == 1 ? *at.first : kNone;
    }
    // The places of all words that stand once, in no order that means anything.
    template <class Fn> void eachOnly(Fn&& fn) const { eachWord([&](size_t i, size_t j) { if (j == i + 1) fn(where(i)); }); }
    // fn(i, j) for every word: its places are those of index i .. j - 1.
    template <class Fn> void eachWord(Fn&& fn) const { eachWord(0, buckets(), fn); }
    // The same for some of the buckets, so that threads can share them.
    size_t buckets() const { return first_.empty() ? 0 : first_.size() - 1; }
    template <class Fn> void eachWord(size_t from, size_t to, Fn&& fn) const {
        for (size_t b = from; b < to; ++b)
            for (size_t i = first_[b], end = first_[b + 1], j; i < end; i = j) {
                for (j = i + 1; j < end && entries_[j] >> low_ == entries_[i] >> low_;) ++j;
                fn(i, j);
            }
    }

private:
    static constexpr int kStep = 9;                  // letters, as a power of two, from one mark of textAt_ to the next
    static int bitsOf(uint64_t x) { int n = 0; while (x) { ++n; x >>= 1; } return n; }

    // One to one on the words of k letters; every letter moves the first bits.
    uint64_t scramble(uint64_t w) const { return ((w ^ (w >> half_)) * 0x9E3779B97F4A7C15ULL) & mask_; }
    uint64_t where(size_t i) const {
        const uint64_t e = entries_[i] & ((uint64_t{1} << low_) - 1), at = e >> 1;
        size_t t = textAt_[at >> kStep];
        while (begin_[t + 1] <= at) ++t;
        return static_cast<uint64_t>(t) << 33 | (at - begin_[t]) << 1 | (e & 1);
    }

    void fill(const std::vector<const std::string*>& texts, int k, int threads) {
        const size_t length = static_cast<size_t>(k);
        constexpr size_t kPart = 1u << 16;                     // words that one thread takes at a time
        struct Part { size_t text, from; };
        std::vector<Part> parts;
        size_t most = 0;
        begin_.assign(1, 0);
        for (size_t t = 0; t < texts.size(); ++t) {
            const size_t words = texts[t]->size() < length ? 0 : texts[t]->size() - length + 1;
            for (size_t from = 0; from < words; from += kPart) parts.push_back({t, from});
            most += words;
            begin_.push_back(begin_.back() + texts[t]->size());
        }
        textAt_.clear();
        for (size_t t = 0; t < texts.size(); ++t)
            while (static_cast<uint64_t>(textAt_.size()) << kStep < begin_[t + 1]) textAt_.push_back(static_cast<uint32_t>(t));

        mask_ = (uint64_t{1} << (2 * k)) - 1;
        half_ = k;
        low_ = bitsOf(begin_.back()) + 1;
        int bits = 8;
        while (bits < 31 && (size_t{2} << bits) < most) ++bits;
        bits = std::min(std::max(bits, 2 * k + low_ - 64), 2 * k);     // what the entry has no room for goes into the number of the bucket
        rest_ = 2 * k - bits;
        auto each = [&](size_t i, const auto& take) {
            const std::string& s = *texts[parts[i].text];
            const uint64_t before = begin_[parts[i].text];
            uint64_t f = 0, r = 0;
            size_t valid = 0;
            for (size_t p = parts[i].from, end = std::min(s.size(), p + kPart + length - 1); p < end; ++p) {
                const int b = baseCode(s[p]);
                if (b < 0) { valid = 0; continue; }
                push(f, r, b, k);
                if (++valid >= length) take(scramble(std::min(f, r)), (before + p + 1 - length) << 1 | (f <= r ? 0u : 1u));
            }
        };
        // Counted two buckets ahead, so that placing the entries turns the counts into the beginnings.
        const size_t buckets = size_t{1} << bits;
        first_.assign(buckets + 2, 0);
        secondlayer::parallel(parts.size(), threads, [&](size_t i) { each(i, [&](uint64_t s, uint64_t) { __atomic_fetch_add(&first_[(s >> rest_) + 2], 1u, __ATOMIC_RELAXED); }); });
        for (size_t b = 2; b < first_.size(); ++b) first_[b] += first_[b - 1];
        size_ = first_.back();
        entries_.reset(new uint64_t[size_]);
        const uint64_t tail = (uint64_t{1} << rest_) - 1;
        secondlayer::parallel(parts.size(), threads, [&](size_t i) { each(i, [&](uint64_t s, uint64_t at) {
            entries_[__atomic_fetch_add(&first_[(s >> rest_) + 1], 1u, __ATOMIC_RELAXED)] = (s & tail) << low_ | at; }); });
        constexpr size_t kBlock = 4096;
        secondlayer::parallel((buckets + kBlock - 1) / kBlock, threads, [&](size_t i) {
            for (size_t b = i * kBlock; b < std::min(buckets, (i + 1) * kBlock); ++b)
                if (first_[b + 1] - first_[b] > 1) ::steady::sort(entries_.get() + first_[b], entries_.get() + first_[b + 1]);
        });
        first_.pop_back();
    }

    uint64_t mask_ = 0;
    int half_ = 1, low_ = 1, rest_ = 0;              // rest_: bits of a scrambled word beyond its bucket; low_: bits of a place and strand
    size_t size_ = 0;
    std::unique_ptr<uint64_t[]> entries_;
    std::vector<uint32_t> first_;                    // where each bucket begins
    std::vector<uint64_t> begin_;                    // where each text begins in the count through all of them
    std::vector<uint32_t> textAt_;                   // the text of every 512th letter
};

}  // namespace ts
