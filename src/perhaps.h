// Perhaps: says of a word that it is certainly not among those given, or that it may be. A look into a table is far away in memory;
// most words of most reads need none.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace ts {

class Perhaps {
public:
    // 2 to 4 bytes for a word: one word in a hundred that is not among them, at most, passes too.
    explicit Perhaps(size_t words) { while ((size_t{1} << bits_) < 16 * words) ++bits_; at_.assign(size_t{1} << (bits_ - 6), 0); }
    void add(uint64_t w) { for (const uint64_t b : {first(w), second(w)}) __atomic_fetch_or(&at_[b >> 6], uint64_t{1} << (b & 63), __ATOMIC_RELAXED); }   // from any thread
    bool has(uint64_t w) const { return holds(first(w)) && holds(second(w)); }
    // For who asks for several words: what they need comes from memory together.
    void ahead(uint64_t w) const { __builtin_prefetch(&at_[first(w) >> 6]); }

private:
    uint64_t first(uint64_t w) const { return (w * 0x9E3779B97F4A7C15ULL) >> (64 - bits_); }
    uint64_t second(uint64_t w) const { return ((w ^ (w >> 29)) * 0xBF58476D1CE4E5B9ULL) >> (64 - bits_); }
    bool holds(uint64_t b) const { return at_[b >> 6] >> (b & 63) & 1; }
    int bits_ = 12;
    std::vector<uint64_t> at_;
};

}  // namespace ts
