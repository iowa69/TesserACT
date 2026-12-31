// Counters that all threads add to.
#pragma once

#include <cstddef>
#include <cstdint>
#include <mutex>
#include <unordered_map>
#include <vector>

namespace ts {

// One byte each: most counts at a letter or a word are small. Where one passes 255, the 1024 counters around it get a second
// byte, and of the few that pass 65,535 the rest is kept apart: they count on. What was added can be taken away again, also while others add.
class Counters {
public:
    explicit Counters(size_t n) : low_(n, 0), second_((n + kBlock - 1) / kBlock, nullptr) {}
    ~Counters() { for (const uint8_t* p : second_) delete[] p; }
    Counters(const Counters&) = delete;
    Counters& operator=(const Counters&) = delete;

    void add(size_t i) {
        if (__atomic_fetch_add(&low_[i], uint8_t{1}, __ATOMIC_RELAXED) != UINT8_MAX) return;
        if (__atomic_fetch_add(&second(i), uint8_t{1}, __ATOMIC_RELAXED) != UINT8_MAX) return;
        std::lock_guard<std::mutex> l(guard_);
        ++high_[i];
    }
    // Each byte counts round and hands on when it passes its end, up or down, so the order in which threads add and take away does not matter.
    void take(size_t i) {
        if (__atomic_fetch_sub(&low_[i], uint8_t{1}, __ATOMIC_RELAXED) != 0) return;
        if (__atomic_fetch_sub(&second(i), uint8_t{1}, __ATOMIC_RELAXED) != 0) return;
        std::lock_guard<std::mutex> l(guard_);
        --high_[i];
    }
    // The counters i .. i + 7, i a multiple of eight, one byte each from the lowest up; false where one of them may be over 255.
    bool eight(size_t i, uint64_t& out) const {
        if (second_[i / kBlock]) return false;
        out = 0;
        for (size_t b = 0; b < 8; ++b) out |= static_cast<uint64_t>(low_[i + b]) << (8 * b);
        return true;
    }
    uint32_t operator[](size_t i) const {       // when all have been added
        const uint8_t* block = second_[i / kBlock];
        if (!block) return low_[i];
        const uint32_t two = low_[i] | static_cast<uint32_t>(block[i % kBlock]) << 8;
        if (high_.empty()) return two;
        const auto h = high_.find(i);
        return two + (h == high_.end() ? 0u : h->second << 16);
    }

    void prefetch(size_t i) const { __builtin_prefetch(&low_[i]); }

    void clear() {                              // none left
        std::vector<uint8_t>().swap(low_);
        for (const uint8_t* p : second_) delete[] p;
        std::vector<uint8_t*>().swap(second_);
        high_.clear();
    }

private:
    static constexpr size_t kBlock = 1024;
    uint8_t& second(size_t i) {
        uint8_t* block = __atomic_load_n(&second_[i / kBlock], __ATOMIC_ACQUIRE);
        if (!block) {
            uint8_t* own = new uint8_t[kBlock]();
            if (__atomic_compare_exchange_n(&second_[i / kBlock], &block, own, false, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) block = own;
            else delete[] own;                  // another thread was first: `block` is its block now
        }
        return block[i % kBlock];
    }
    std::vector<uint8_t> low_;
    std::vector<uint8_t*> second_;
    std::unordered_map<size_t, uint32_t> high_;
    std::mutex guard_;
};

}  // namespace ts
