// src/steady_sort.h: equal items in the same order with every C++ library, and in the order of GCC's library.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "steady_sort.h"

namespace {
int checks = 0, failures = 0;
void expect(bool ok, const std::string& what) { ++checks; if (!ok) { ++failures; std::printf("FAIL: %s\n", what.c_str()); } }

struct Item { uint32_t key, id; };
bool byKey(const Item& a, const Item& b) { return a.key < b.key; }

// Every kind of input that makes a quick sort go another way.
std::vector<Item> input(int kind, uint32_t n, uint32_t keys, std::mt19937& g) {
    std::vector<Item> v(n);
    for (uint32_t i = 0; i < n; ++i) {
        uint32_t k = 0;
        switch (kind) {
            case 0: k = g() % keys; break;                              // any order, many equals when keys is small
            case 1: k = i / std::max(1u, n / keys); break;              // sorted
            case 2: k = (n - i) / std::max(1u, n / keys); break;        // backwards
            case 3: k = std::min(i, n - i); break;                      // up and down
            default: k = i % keys; break;                               // saw
        }
        v[i] = {k, i};
    }
    return v;
}

// McIlroy's opponent: answers the comparisons so that the splitting degenerates and the heap sort has to take over.
struct Opponent {
    std::vector<int> value; int solid = 0, candidate = 0;
    explicit Opponent(int n) : value(size_t(n), n) {}
    bool less(int x, int y) {
        const int gas = int(value.size());
        if (value[size_t(x)] == gas && value[size_t(y)] == gas) value[size_t(x == candidate ? x : y)] = solid++;
        if (value[size_t(x)] == gas) candidate = x; else if (value[size_t(y)] == gas) candidate = y;
        return value[size_t(x)] < value[size_t(y)];
    }
};

uint64_t sum(const std::vector<Item>& v) { uint64_t h = 1469598103934665603ULL; for (const Item& x : v) { h ^= x.id; h *= 1099511628211ULL; } return h; }
}  // namespace

int main() {
    std::mt19937 g(11);
    uint64_t all = 0;
    for (int kind = 0; kind < 5; ++kind)
        for (uint32_t n : {0u, 1u, 2u, 3u, 5u, 15u, 16u, 17u, 18u, 31u, 33u, 64u, 100u, 999u, 5000u, 70000u})
            for (uint32_t keys : {1u, 2u, 7u, 100u, 1000000u}) {
                std::vector<Item> a = input(kind, n, keys, g), b = a;
                steady::sort(a.begin(), a.end(), byKey);
                expect(std::is_sorted(a.begin(), a.end(), byKey), "sorted");
                std::vector<char> seen(n, 0); bool once = true;
                for (const Item& x : a) { once = once && b[x.id].key == x.key && !seen[x.id]; seen[x.id] = 1; }
                expect(once, "every item once");
                all = all * 31 + sum(a);
#if defined(_GLIBCXX_RELEASE)
                std::sort(b.begin(), b.end(), byKey);
                bool same = true;
                for (uint32_t i = 0; i < n; ++i) same = same && a[i].id == b[i].id;
                expect(same, "as GCC's library: kind " + std::to_string(kind) + ", " + std::to_string(n) + " items, " + std::to_string(keys) + " keys");
#endif
            }
    // The worst case, once with all keys different and once with four neighbours made equal.
    for (int n : {100, 3000, 20000}) for (int equal : {1, 4}) {
        Opponent o(n);
        std::vector<int> p(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) p[size_t(i)] = i;
        steady::sort(p.begin(), p.end(), [&](int x, int y) { return o.less(x, y); });
        std::vector<Item> a(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) a[size_t(i)] = {uint32_t(o.value[size_t(i)] / equal), uint32_t(i)};
        std::vector<Item> b = a;
        long asked = 0;
        steady::sort(a.begin(), a.end(), [&](const Item& x, const Item& y) { ++asked; return byKey(x, y); });
        expect(std::is_sorted(a.begin(), a.end(), byKey), "sorted, worst case");
        expect(asked < 80L * n, "worst case stays fast: " + std::to_string(asked) + " comparisons for " + std::to_string(n));
        all = all * 31 + sum(a);
#if defined(_GLIBCXX_RELEASE)
        std::sort(b.begin(), b.end(), byKey);
        bool same = true;
        for (int i = 0; i < n; ++i) same = same && a[size_t(i)].id == b[size_t(i)].id;
        expect(same, "as GCC's library, worst case " + std::to_string(n));
#endif
    }
    std::vector<int> plain;
    for (int i = 0; i < 300; ++i) plain.push_back((i * 37) % 101);
    steady::sort(plain.begin(), plain.end());
    expect(std::is_sorted(plain.begin(), plain.end()), "without a comparison of its own");
    // Items that can only be moved.
    std::vector<std::unique_ptr<int>> m;
    for (int i = 0; i < 300; ++i) m.push_back(std::make_unique<int>((i * 37) % 101));
    steady::sort(m.begin(), m.end(), [](const std::unique_ptr<int>& a, const std::unique_ptr<int>& b) { return *a < *b; });
    expect(std::is_sorted(m.begin(), m.end(), [](const auto& a, const auto& b) { return *a < *b; }), "items that can only be moved");
    // The same number on every system: the order of the equals is part of it.
    expect(all == 6522920916203887334ULL, "the order of equals is the fixed one: " + std::to_string(all));
    std::printf("%d checks, %d failures\n", checks, failures);
    return failures != 0;
}
