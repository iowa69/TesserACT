// Random draws for the tests, the same with every C++ library.
//
// The standard does not say which numbers its distributions give, so the same seed simulated other reads on a Mac than
// on Linux, and a test that sits near a threshold passed on one and failed on the other. The names and calls are those
// of <random>. The numbers are those of GCC's library since version 11, except those of poisson for a mean of 12 or more.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <random>
#include <vector>

namespace draws {

inline double canonical(std::mt19937& g) {
    const double low = static_cast<double>(g()), high = static_cast<double>(g());
    const double x = (low + high * 4294967296.0) / 18446744073709551616.0;
    return x < 1.0 ? x : std::nextafter(1.0, 0.0);
}
inline double canonical(std::mt19937_64& g) {
    const double x = static_cast<double>(g()) / 18446744073709551616.0;
    return x < 1.0 ? x : std::nextafter(1.0, 0.0);
}

// 0 ... n-1 (Lemire's method, with the width of the generator).
inline uint64_t below(std::mt19937& g, uint64_t n) {      // n < 2^32
    const uint32_t m = static_cast<uint32_t>(n);
    uint64_t product = static_cast<uint64_t>(static_cast<uint32_t>(g())) * m;
    if (static_cast<uint32_t>(product) < m) {
        const uint32_t least = static_cast<uint32_t>(-m) % m;
        while (static_cast<uint32_t>(product) < least) product = static_cast<uint64_t>(static_cast<uint32_t>(g())) * m;
    }
    return product >> 32;
}
__extension__ typedef unsigned __int128 Wide;
inline uint64_t below(std::mt19937_64& g, uint64_t n) {
    Wide product = static_cast<Wide>(static_cast<uint64_t>(g())) * n;
    if (static_cast<uint64_t>(product) < n) {
        const uint64_t least = (0 - n) % n;
        while (static_cast<uint64_t>(product) < least) product = static_cast<Wide>(static_cast<uint64_t>(g())) * n;
    }
    return static_cast<uint64_t>(product >> 64);
}

template <class T = double>
class uniform_real_distribution {
public:
    explicit uniform_real_distribution(T a = 0, T b = 1) : a_(a), b_(b) {}
    template <class G> T operator()(G& g) { return canonical(g) * (b_ - a_) + a_; }
private:
    T a_, b_;
};

template <class T = int>
class uniform_int_distribution {
public:
    uniform_int_distribution(T a, T b) : a_(a), b_(b) {}
    template <class G> T operator()(G& g) { return static_cast<T>(a_ + static_cast<T>(below(g, static_cast<uint64_t>(b_ - a_) + 1))); }
private:
    T a_, b_;
};

template <class T = double>
class normal_distribution {      // Marsaglia's polar method
public:
    explicit normal_distribution(T mean = 0, T spread = 1) : mean_(mean), spread_(spread) {}
    void reset() { kept_ = false; }
    template <class G> T operator()(G& g) {
        if (kept_) { kept_ = false; return next_ * spread_ + mean_; }
        double x, y, r;
        do {
            x = 2.0 * canonical(g) - 1.0;
            y = 2.0 * canonical(g) - 1.0;
            r = x * x + y * y;
        } while (r > 1.0 || r == 0.0);
        const double scale = std::sqrt(-2 * std::log(r) / r);
        next_ = x * scale;
        kept_ = true;
        return y * scale * spread_ + mean_;
    }
private:
    T mean_, spread_;
    bool kept_ = false;
    double next_ = 0;
};

template <class T = double>
class lognormal_distribution {
public:
    explicit lognormal_distribution(T mean = 0, T spread = 1) : mean_(mean), spread_(spread) {}
    template <class G> T operator()(G& g) { return std::exp(spread_ * z_(g) + mean_); }
private:
    T mean_, spread_;
    normal_distribution<T> z_;
};

template <class T = double>
class gamma_distribution {       // Marsaglia and Tsang
public:
    explicit gamma_distribution(T shape = 1, T scale = 1) : shape_(shape), scale_(scale) {}
    template <class G> T operator()(G& g) {
        const double raised = shape_ < 1 ? shape_ + 1 : shape_, d = raised - 1.0 / 3.0, c = 1.0 / std::sqrt(9.0 * d);
        double x, v, u;
        do {
            do { x = z_(g); v = 1.0 + c * x; } while (v <= 0.0);
            v = v * v * v;
            u = canonical(g);
        } while (u > 1.0 - 0.0331 * x * x * x * x && std::log(u) > 0.5 * x * x + d * (1.0 - v + std::log(v)));
        if (shape_ >= 1) return d * v * scale_;
        do u = canonical(g); while (u == 0.0);
        return std::pow(u, 1.0 / shape_) * d * v * scale_;
    }
private:
    T shape_, scale_;
    normal_distribution<double> z_;
};

template <class T = int>
class poisson_distribution {     // Knuth's product; a large mean is the sum of several small ones
public:
    explicit poisson_distribution(double mean = 1) : mean_(mean) {}
    template <class G> T operator()(G& g) {
        const int parts = mean_ < 12 ? 1 : static_cast<int>(std::ceil(mean_ / 10));
        const double limit = std::exp(-mean_ / parts);
        T n = 0;
        for (int i = 0; i < parts; ++i) {
            double product = 1;
            T k = -1;
            do { product *= canonical(g); ++k; } while (product > limit);
            n += k;
        }
        return n;
    }
private:
    double mean_;
};

template <class T = double>
class exponential_distribution {
public:
    explicit exponential_distribution(T rate = 1) : rate_(rate) {}
    template <class G> T operator()(G& g) { return -std::log(1 - canonical(g)) / rate_; }
private:
    T rate_;
};

template <class T = int>
class binomial_distribution {    // waiting times (Devroye): for a share of at most one half and a mean below 8
public:
    binomial_distribution(T n, double share) : n_(n), end_(-std::log(1 - share)) {}
    template <class G> T operator()(G& g) {
        double sum = 0;
        for (T k = 0; k < n_; ++k) if ((sum += -std::log(1 - canonical(g)) / (n_ - k)) > end_) return k;
        return n_;
    }
private:
    T n_;
    double end_;
};

template <class T = int>
class discrete_distribution {
public:
    template <class I> discrete_distribution(I from, I to) : upTo_(from, to) {
        double sum = 0, run = 0;
        for (double w : upTo_) sum += w;
        for (double& w : upTo_) { run += w / sum; w = run; }
        if (!upTo_.empty()) upTo_.back() = 1.0;
    }
    template <class G> T operator()(G& g) {
        if (upTo_.size() < 2) return 0;
        return static_cast<T>(std::lower_bound(upTo_.begin(), upTo_.end(), canonical(g)) - upTo_.begin());
    }
private:
    std::vector<double> upTo_;
};

template <class I, class G>
void shuffle(I from, I to, G& g) {
    const uint64_t n = static_cast<uint64_t>(to - from);
    using D = typename std::iterator_traits<I>::difference_type;
    auto turn = [&](uint64_t i, uint64_t j) { std::iter_swap(from + static_cast<D>(i), from + static_cast<D>(j)); };
    if (n < 2) return;
    const uint64_t largest = static_cast<uint64_t>(G::max());
    if (largest / n < n) {
        for (uint64_t i = 1; i < n; ++i) turn(i, below(g, i + 1));
        return;
    }
    uint64_t i = 1;                 // two places from one draw
    if (n % 2 == 0) { turn(1, below(g, 2)); i = 2; }
    while (i < n) {
        const uint64_t b = i + 2, both = below(g, (i + 1) * b);
        turn(i, both / b); ++i;
        turn(i, both % b); ++i;
    }
}

}  // namespace draws
