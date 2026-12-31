#include "p2_kmer.h"

#include <algorithm>
#include <stdexcept>

#include "second_layer_parallel.h"

namespace ts {
namespace p2 {

uint64_t canon31At(const std::string& s, size_t pos) {
    if (pos + kK > s.size()) return UINT64_MAX;
    uint64_t fw = 0, rv = 0;
    constexpr int shift = 2 * (kK - 1);
    for (int i = 0; i < kK; ++i) {
        const int c = baseCode2(s[pos + static_cast<size_t>(i)]);
        if (c < 0) return UINT64_MAX;
        fw = ((fw << 2) | static_cast<uint64_t>(c)) & kKMask;
        rv = (rv >> 2) | (static_cast<uint64_t>(3 - c) << shift);
    }
    return fw < rv ? fw : rv;
}

std::string reverseComplement(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) {
        switch (c) {
            case 'A': c = 'T'; break;
            case 'C': c = 'G'; break;
            case 'G': c = 'C'; break;
            case 'T': c = 'A'; break;
            case 'a': c = 't'; break;
            case 'c': c = 'g'; break;
            case 'g': c = 'c'; break;
            case 't': c = 'a'; break;
            default: break;
        }
    }
    return r;
}

// ---- FixedCountTable ---------------------------------------------------------------------------

void FixedCountTable::expect(size_t most) {
    keys_.assign(most + most / 2 + 2, 0);
    mask_ = n_ = 0;
}

void FixedCountTable::addKey(uint64_t canon) {
    if (keys_.empty()) { pending_.push_back(canon); return; }
    const uint64_t key = canon + 1;
    size_t i = firstOf(mix64(canon));
    for (size_t left = keys_.size(); left > 0; --left) {
        uint64_t there = __atomic_load_n(&keys_[i], __ATOMIC_RELAXED);
        if (!there && __atomic_compare_exchange_n(&keys_[i], &there, key, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) return;
        if (there == key) return;
        if (++i == keys_.size()) i = 0;
    }
    throw std::length_error("FixedCountTable: more keys than expected");
}

size_t FixedCountTable::slotOfH(uint64_t canon, uint64_t h) const {
    size_t i = firstOf(h);
    while (keys_[i] && keys_[i] != canon + 1) if (++i == keys_.size()) i = 0;
    return i;
}

void FixedCountTable::clearCounts() {
    counts_.reset(new std::atomic<uint32_t>[keys_.size()]);
    for (size_t i = 0; i < keys_.size(); ++i) counts_[i].store(0, std::memory_order_relaxed);
}

void FixedCountTable::freeze(bool filter, int threads) {
    if (filter) filter_.assign((size_t(1) << 24) / 64, 0);
    else filter_.clear();
    constexpr size_t kPart = size_t(1) << 16;
    if (!keys_.empty()) {                                   // expect()
        clearCounts();
        std::atomic<size_t> distinct{0};
        secondlayer::parallel((keys_.size() + kPart - 1) / kPart, threads, [&](size_t part) {
            size_t here = 0;
            for (size_t i = part * kPart; i < std::min(keys_.size(), (part + 1) * kPart); ++i) {
                if (!keys_[i]) continue;
                ++here;
                const uint64_t h = mix64(keys_[i] - 1);
                if (filter) __atomic_fetch_or(&filter_[h >> 46], 1ULL << ((h >> 40) & 63), __ATOMIC_RELAXED);
            }
            distinct += here;
        });
        n_ = distinct;
        frozen_ = true;
        return;
    }
    size_t cap = 16;
    while (cap < pending_.size() * 2 + 16) cap <<= 1;
    keys_.assign(cap, 0);
    clearCounts();
    mask_ = cap - 1;
    // Which slot a key gets depends on the threads; what the table answers does not.
    std::atomic<size_t> distinct{0};
    secondlayer::parallel((pending_.size() + kPart - 1) / kPart, threads, [&](size_t part) {
        size_t fresh = 0;
        for (size_t j = part * kPart; j < std::min(pending_.size(), (part + 1) * kPart); ++j) {
            const uint64_t key = pending_[j] + 1, h = mix64(pending_[j]);
            for (size_t i = static_cast<size_t>(h) & mask_;; i = (i + 1) & mask_) {
                uint64_t there = __atomic_load_n(&keys_[i], __ATOMIC_RELAXED);
                if (!there && __atomic_compare_exchange_n(&keys_[i], &there, key, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) { ++fresh; break; }
                if (there == key) break;
            }
            if (filter) __atomic_fetch_or(&filter_[h >> 46], 1ULL << ((h >> 40) & 63), __ATOMIC_RELAXED);
        }
        distinct += fresh;
    });
    n_ = distinct;
    pending_.clear();
    pending_.shrink_to_fit();
    frozen_ = true;
}

void FixedCountTable::resetCounts() {
    for (size_t i = 0; i < keys_.size(); ++i) counts_[i].store(0, std::memory_order_relaxed);
}

bool FixedCountTable::contains(uint64_t canon) const {
    if (!frozen_ || keys_.empty()) return false;
    return keys_[slotOf(canon)] != 0;
}

void FixedCountTable::hitHashed(uint64_t canon, uint64_t h) {
    if (!frozen_ || n_ == 0) return;
    if (!filter_.empty()) {
        const uint64_t top = h >> 40;
        if (!((filter_[top >> 6] >> (top & 63)) & 1ULL)) return;
    }
    const size_t i = slotOfH(canon, h);
    if (!keys_[i]) return;
    uint32_t cur = counts_[i].load(std::memory_order_relaxed);
    while (cur != UINT32_MAX &&
           !counts_[i].compare_exchange_weak(cur, cur + 1, std::memory_order_relaxed)) {
    }
}

void FixedCountTable::hitSerial(uint64_t canon) {
    if (!frozen_ || n_ == 0) return;
    const size_t i = slotOf(canon);
    if (!keys_[i]) return;
    const uint32_t cur = counts_[i].load(std::memory_order_relaxed);
    if (cur != UINT32_MAX) counts_[i].store(cur + 1, std::memory_order_relaxed);
}

uint32_t FixedCountTable::count(uint64_t canon) const {
    if (!frozen_ || n_ == 0) return 0;
    const size_t i = slotOf(canon);
    return keys_[i] ? counts_[i].load(std::memory_order_relaxed) : 0;
}

// ---- ShardedCountTable -------------------------------------------------------------------------

ShardedCountTable::ShardedCountTable() : shards_(kShards) {
    for (Shard& s : shards_) {
        s.slots.assign(size_t(1) << 14, Slot{0, 0, 0, 0});
        s.mask = s.slots.size() - 1;
    }
}

void ShardedCountTable::grow(Shard& s) {
    std::vector<Slot> old;
    old.swap(s.slots);
    s.slots.assign(old.size() * 2, Slot{0, 0, 0, 0});
    s.mask = s.slots.size() - 1;
    for (const Slot& x : old) {
        if (!x.key) continue;
        size_t i = slotHash(x.key - 1) & s.mask;
        while (s.slots[i].key) i = (i + 1) & s.mask;
        s.slots[i] = x;
    }
}

ShardedCountTable::Slot& ShardedCountTable::insert(Shard& s, uint64_t canon) {
    if ((s.n + 1) * 10 > s.slots.size() * 7) grow(s);
    size_t i = slotHash(canon) & s.mask;
    while (s.slots[i].key && s.slots[i].key != canon + 1) i = (i + 1) & s.mask;
    if (!s.slots[i].key) { s.slots[i].key = canon + 1; ++s.n; }
    return s.slots[i];
}

void ShardedCountTable::keepSmall(size_t most, uint64_t first) {
    small_ = true;
    most_ = most > 0 ? most : SIZE_MAX;
    sample_ = first_ = first;
    for (Shard& s : shards_) {
        std::vector<Slot>().swap(s.slots);
        s.keys.assign(size_t(1) << 12, 0);
        s.counts.assign(s.keys.size(), 0);
    }
}

uint32_t ShardedCountTable::readsAt(const Shard& s, size_t i) {
    const uint32_t c = s.counts[i] & kReads;
    const auto it = c < kReads ? s.more.end() : s.more.find(s.keys[i]);
    return it == s.more.end() ? c : static_cast<uint32_t>(std::min<uint64_t>(UINT32_MAX, c + it->second.first));
}

uint16_t ShardedCountTable::copiesAt(const Shard& s, size_t i) {
    const uint32_t c = s.counts[i] >> kReadBits;
    const auto it = c < kCopies ? s.more.end() : s.more.find(s.keys[i]);
    return static_cast<uint16_t>(it == s.more.end() ? c : std::min<uint64_t>(65535, c + it->second.second));
}

// Where the word is, or the empty place that it would get: there is always an empty one.
size_t ShardedCountTable::placeOf(const Shard& s, uint64_t canon) {
    size_t i = partOf(mix64(canon) << kShardBits, s.keys.size());
    while (s.keys[i] && s.keys[i] != canon + 1) if (++i == s.keys.size()) i = 0;
    return i;
}

bool ShardedCountTable::rebuild(Shard& s, size_t places) {
    Shard to;
    try {
        to.keys.assign(places, 0);
        to.counts.assign(places, 0);
    } catch (const std::bad_alloc&) {
        return false;
    }
    const uint64_t one = sample_;
    for (size_t i = 0; i < s.keys.size(); ++i) {
        if (!s.keys[i]) continue;
        if (!sqaSampled(s.keys[i] - 1, one)) { s.more.erase(s.keys[i]); continue; }
        const size_t at = placeOf(to, s.keys[i] - 1);
        to.keys[at] = s.keys[i];
        to.counts[at] = s.counts[i];
        ++to.n;
    }
    words_ -= s.n - to.n;
    s.n = to.n;
    s.keys.swap(to.keys);
    s.counts.swap(to.counts);
    return true;
}

void ShardedCountTable::giveUp() {
    gone_ = true;                                      // whoever holds a shard still adds to it, and nobody after that
    for (Shard& s : shards_) {
        const std::lock_guard<std::mutex> lock(s.m);
        s.n = 0;
        std::vector<uint64_t>().swap(s.keys);
        std::vector<uint32_t>().swap(s.counts);
        s.more.clear();
    }
}

void ShardedCountTable::thin() {
    const std::lock_guard<std::mutex> only(thinning_);
    while (!gone_ && words_ > most_) {
        if (sample_ >= kMostSample) return giveUp();
        sample_ = 2 * sample_;                         // who takes a shard from here on adds none of the words that go
        for (size_t x = 0; x < kShards; ++x) {
            Shard& s = shards_[x];
            std::unique_lock<std::mutex> lock(s.m);
            if (gone_) return;
            size_t stay = 0;
            for (const uint64_t key : s.keys) stay += key && sqaSampled(key - 1, sample_);
            if (rebuild(s, stay + stay / 2 + 1024)) continue;
            lock.unlock();
            return giveUp();
        }
    }
}

void ShardedCountTable::addSmall(size_t shard, const uint64_t* keys, size_t n, bool ofRead) {
    Shard& s = shards_[shard];
    bool little = false, full = false;                 // no memory for a longer table; and no place left in this one
    {
        const std::lock_guard<std::mutex> lock(s.m);
        if (gone_) return;
        const uint64_t one = sample_;
        size_t fresh = 0;
        try {
            for (size_t j = 0; j < n; ++j) {
                if (one > first_ && !sqaSampled(keys[j], one)) continue;
                size_t i = placeOf(s, keys[j]);
                if (!s.keys[i]) {
                    if ((s.n + 1) * 10 > s.keys.size() * 7 && !little) {
                        words_ += fresh;
                        fresh = 0;
                        const std::lock_guard<std::mutex> alone(growing_);
                        little = !rebuild(s, s.keys.size() + s.keys.size() / 8);
                        i = placeOf(s, keys[j]);
                    }
                    if (s.n + 2 > s.keys.size()) { full = true; break; }
                    s.keys[i] = keys[j] + 1;
                    ++s.n;
                    ++fresh;
                }
                uint32_t& c = s.counts[i];
                if (ofRead) { if ((c & kReads) < kReads) ++c; else ++s.more[s.keys[i]].first; }
                else if ((c >> kReadBits) < kCopies) c += 1u << kReadBits;
                else ++s.more[s.keys[i]].second;
            }
        } catch (const std::bad_alloc&) {
            full = true;
        }
        words_ += fresh;
    }
    if (full) return giveUp();
    if (little) most_ = std::min<size_t>(most_, words_ - words_ / 4);
    if (words_ > most_) thin();
}

void ShardedCountTable::addAssemblyBatch(size_t shard, const uint64_t* keys, size_t n) {
    if (small_) return addSmall(shard, keys, n, false);
    Shard& s = shards_[shard];
    std::lock_guard<std::mutex> lock(s.m);
    for (size_t j = 0; j < n; ++j) {
        Slot& x = insert(s, keys[j]);
        if (x.ac < 65535) ++x.ac;
    }
}

void ShardedCountTable::addReadBatch(size_t shard, const uint64_t* keys, size_t n) {
    if (small_) return addSmall(shard, keys, n, true);
    Shard& s = shards_[shard];
    std::lock_guard<std::mutex> lock(s.m);
    for (size_t j = 0; j < n; ++j) {
        Slot& x = insert(s, keys[j]);
        if (x.rc != UINT32_MAX) ++x.rc;
    }
}

size_t ShardedCountTable::distinct() const {
    size_t n = 0;
    for (const Shard& s : shards_) n += s.n;
    return n;
}

size_t ShardedCountTable::memoryBytes() const {
    size_t n = 0;
    for (const Shard& s : shards_) n += s.slots.capacity() * sizeof(Slot) + s.keys.capacity() * 8 + s.counts.capacity() * 4 + s.more.size() * 48;
    return n;
}

uint32_t ShardedCountTable::readCount(uint64_t canon) const {
    const Shard& s = shards_[shardOf(canon)];
    if (small_) {
        const size_t at = s.keys.empty() ? 0 : placeOf(s, canon);
        return s.keys.empty() || !s.keys[at] ? 0 : readsAt(s, at);
    }
    size_t i = slotHash(canon) & s.mask;
    while (s.slots[i].key && s.slots[i].key != canon + 1) i = (i + 1) & s.mask;
    return s.slots[i].key ? s.slots[i].rc : 0;
}

}  // namespace p2
}  // namespace ts
