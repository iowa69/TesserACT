// Random draws that are the same with every C++ library.
//
// The standard fixes what std::mt19937 gives, but not what std::shuffle and the distributions make of it: the same
// seed learned another model on a Mac than on Linux, and with GCC before 11 another than after. These functions give
// the numbers that GCC's library gives since version 11, so results made there do not change.
#pragma once

#include <cmath>
#include <cstdint>
#include <random>
#include <utility>
#include <vector>

namespace ts {
namespace steady {

// [0, 1)
inline double uniform(std::mt19937& g) {
    const double low = static_cast<double>(g()), high = static_cast<double>(g());   // in this order
    const double x = (low + high * 4294967296.0) / 18446744073709551616.0;
    return x < 1.0 ? x : std::nextafter(1.0, 0.0);
}

// Mean 0, spread 1 (Marsaglia's polar method: two numbers at a time, the second is kept for the next call).
class Normal {
public:
    double operator()(std::mt19937& g) {
        if (kept_) { kept_ = false; return next_; }
        double x, y, r;
        do {
            x = 2.0 * uniform(g) - 1.0;
            y = 2.0 * uniform(g) - 1.0;
            r = x * x + y * y;
        } while (r > 1.0 || r == 0.0);
        const double scale = std::sqrt(-2 * std::log(r) / r);
        next_ = x * scale;
        kept_ = true;
        return y * scale;
    }

private:
    bool kept_ = false;
    double next_ = 0;
};

// 0 ... n-1, n at most 2^32 - 1 (Lemire's method).
inline uint32_t below(std::mt19937& g, uint32_t n) {
    uint64_t product = static_cast<uint64_t>(static_cast<uint32_t>(g())) * n;
    if (static_cast<uint32_t>(product) < n) {
        const uint32_t least = static_cast<uint32_t>(-n) % n;
        while (static_cast<uint32_t>(product) < least) product = static_cast<uint64_t>(static_cast<uint32_t>(g())) * n;
    }
    return static_cast<uint32_t>(product >> 32);
}

// Fewer than 65,536 elements: two places from one draw.
template <class T>
void shuffle(std::vector<T>& v, std::mt19937& g) {
    const size_t n = v.size();
    if (n < 2) return;
    if (n > 65535) {
        for (size_t i = 1; i < n; ++i) std::swap(v[i], v[below(g, static_cast<uint32_t>(i + 1))]);
        return;
    }
    size_t i = 1;
    if (n % 2 == 0) { std::swap(v[1], v[below(g, 2)]); i = 2; }
    while (i < n) {
        const uint32_t a = static_cast<uint32_t>(i + 1), b = a + 1, both = below(g, a * b);
        std::swap(v[i], v[both / b]); ++i;
        std::swap(v[i], v[both % b]); ++i;
    }
}

}  // namespace steady
}  // namespace ts
