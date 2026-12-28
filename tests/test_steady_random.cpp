// src/steady_random.h: the same draws with every C++ library.
#include <cstdio>
#include <algorithm>
#include <numeric>
#include <string>

#include "steady_draws.h"
#include "steady_random.h"

namespace {
int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) { ++checks; if (!ok) { ++failures; std::printf("FAIL: %s\n", what.c_str()); } }
}

#if defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE >= 11
template <class G, class A, class B>
bool alike(unsigned seed, A a, B b, int n = 50000) {
    G g(seed), h(seed);
    for (int i = 0; i < n; ++i) if (a(g) != b(h)) return false;
    return g == h;
}
template <class G>
void testDraws(const char* name) {
    const std::string of = std::string(", ") + name;
    const std::vector<double> w = {3, 0.5, 0, 9, 1, 1, 20};
    for (unsigned seed : {1u, 7u, 12345u}) {
        expect(alike<G>(seed, draws::uniform_real_distribution<double>(-2, 5), std::uniform_real_distribution<double>(-2, 5)), "uniform" + of);
        expect(alike<G>(seed, draws::normal_distribution<double>(350, 40), std::normal_distribution<double>(350, 40)), "normal" + of);
        expect(alike<G>(seed, draws::lognormal_distribution<double>(-0.1, 0.25), std::lognormal_distribution<double>(-0.1, 0.25)), "lognormal" + of);
        for (double shape : {0.4, 1.0, 6.0, 20.0})
            expect(alike<G>(seed, draws::gamma_distribution<double>(shape, 1 / shape), std::gamma_distribution<double>(shape, 1 / shape)), "gamma " + std::to_string(shape) + of);
        expect(alike<G>(seed, draws::exponential_distribution<double>(0.01), std::exponential_distribution<double>(0.01)), "exponential" + of);
        for (int n : {1, 12, 99, 1000})
            expect(alike<G>(seed, draws::binomial_distribution<int>(n, 0.005), std::binomial_distribution<int>(n, 0.005)), "binomial " + std::to_string(n) + of);
        for (double mean : {0.01, 1.0, 11.9})
            expect(alike<G>(seed, draws::poisson_distribution<int>(mean), std::poisson_distribution<int>(mean)), "poisson " + std::to_string(mean) + of);
        expect(alike<G>(seed, draws::discrete_distribution<size_t>(w.begin(), w.end()), std::discrete_distribution<size_t>(w.begin(), w.end())), "discrete" + of);
        for (size_t n : {size_t(1), size_t(2), size_t(1000), size_t(5000000)})
            expect(alike<G>(seed, draws::uniform_int_distribution<size_t>(3, 2 + n), std::uniform_int_distribution<size_t>(3, 2 + n)), "integers " + std::to_string(n) + of);
        for (size_t n : {0, 1, 2, 5, 100, 65535, 65536, 70001}) {
            G g(seed), h(seed);
            std::vector<int> a(n), b;
            std::iota(a.begin(), a.end(), 0); b = a;
            draws::shuffle(a.begin(), a.end(), g); std::shuffle(b.begin(), b.end(), h);
            expect(a == b && g == h, "shuffle " + std::to_string(n) + of);
        }
    }
}
#endif

int main() {
    // The numbers themselves, noted with GCC 15.
    {
        std::mt19937 g(12345);
        const double a = ts::steady::uniform(g), b = ts::steady::uniform(g);
        ts::steady::Normal z;
        const double c = z(g), d = z(g);
        std::vector<int> v(10), w(9);
        std::iota(v.begin(), v.end(), 0); std::iota(w.begin(), w.end(), 0);
        ts::steady::shuffle(v, g); ts::steady::shuffle(w, g);
        std::string s;
        for (int x : v) s += std::to_string(x);
        s += " ";
        for (int x : w) s += std::to_string(x);
        char buf[200];
        std::snprintf(buf, sizeof buf, "%.12f %.12f %.12f %.12f %s", a, b, c, d, s.c_str());
        expect(std::string(buf) == "0.890154713283 0.130707294055 0.595091166157 0.041834029147 0517238964 503427618", std::string("noted numbers: ") + buf);
    }
    for (double mean : {12.0, 40.0, 333.0}) {
        std::mt19937 g(5);
        draws::poisson_distribution<int> d(mean);
        double sum = 0, square = 0;
        const int n = 40000;
        for (int i = 0; i < n; ++i) { const double x = d(g); sum += x; square += x * x; }
        const double m = sum / n, v = square / n - m * m;
        expect(std::fabs(m - mean) < 4 * std::sqrt(mean / n) && std::fabs(v / mean - 1) < 0.05, "poisson has its mean and spread, " + std::to_string(mean));
    }
#if defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE >= 11
    testDraws<std::mt19937>("32 bits");
    testDraws<std::mt19937_64>("64 bits");
    // Where results were made so far, nothing changes.
    for (unsigned seed : {1u, 12345u, 99u}) {
        std::mt19937 g(seed), h(seed);
        std::uniform_real_distribution<double> u; std::normal_distribution<double> n; ts::steady::Normal z;
        bool same = true;
        for (int i = 0; i < 200000; ++i) same = same && ts::steady::uniform(g) == u(h) && z(g) == n(h);
        expect(same && g == h, "uniform and normal as in GCC's library, seed " + std::to_string(seed));
        for (size_t size : {0, 1, 2, 3, 4, 5, 17, 100, 1001, 65534, 65535, 65536, 65537, 100000}) {
            std::vector<int> a(size), b;
            std::iota(a.begin(), a.end(), 0); b = a;
            ts::steady::shuffle(a, g); std::shuffle(b.begin(), b.end(), h);
            expect(a == b && g == h, "shuffle as in GCC's library, " + std::to_string(size) + " elements");
        }
    }
#endif
    std::printf("steady_random: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
