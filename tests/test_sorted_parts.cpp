// sortedParts (src/sorted_parts.h) against one sort of everything, and ValuesOf::eachOf (src/word_tables.h) against each(), for any number of threads.
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "perhaps.h"
#include "second_layer_parallel.h"
#include "sorted_parts.h"
#include "word_tables.h"

using namespace ts;

namespace {

int checks = 0, failed = 0;
void expect(bool ok, const std::string& what) {
    ++checks;
    if (!ok) { ++failed; std::printf("FAIL %s\n", what.c_str()); }
}

void sorted() {
    std::mt19937 rng(3);
    for (const size_t n : {0u, 1u, 100u, 4095u, 4096u, 60000u}) for (const unsigned kinds : {1u, 7u, 1000000u}) {
        std::vector<int> all;
        for (size_t i = 0; i < n; ++i) all.push_back(static_cast<int>(rng() % kinds));
        std::vector<int> want = all, one;
        ::steady::sort(want.begin(), want.end());
        for (const int x : want) if (one.empty() || one.back() != x) one.push_back(x);
        for (const int threads : {1, 3, 8}) for (const size_t lists : {1u, 3u, 8u}) for (const bool once : {false, true}) {
            std::vector<std::vector<int>> parts(lists);
            for (const int x : all) parts[rng() % lists].push_back(x);
            expect(sortedParts(parts, threads, [](int a, int b) { return a < b; }, once) == (once ? one : want),
                   std::to_string(n) + " items of " + std::to_string(kinds) + " kinds, " + std::to_string(threads) + " threads, " + std::to_string(lists) + " lists" + (once ? ", once" : ""));
        }
    }
}

void values() {
    std::mt19937 rng(4);
    std::vector<ValuesOf<uint64_t, int>::Item> items;
    for (int i = 0; i < 20000; ++i) items.push_back({rng() % 9000, i});
    for (const int threads : {1, 4}) {
        const ValuesOf<uint64_t, int> table(items, threads);
        std::vector<uint64_t> keys;
        for (int i = 0; i < 5000; ++i) keys.push_back(rng() % 12000);
        std::vector<int> one, all;
        for (const uint64_t k : keys) table.each(k, [&](int v) { one.push_back(v); });
        table.eachOf(keys, [&](int v) { all.push_back(v); });
        expect(!one.empty() && one == all, "all keys at once give the values of each");
    }
    const ValuesOf<uint64_t, int> none;
    none.eachOf({1, 2, 3}, [&](int) { expect(false, "an empty table holds nothing"); });
}

// A word that was given is never denied, whichever thread gave it, and few others pass.
void sieve() {
    std::mt19937_64 rng(5);
    for (const size_t n : {0u, 1u, 3000u, 100000u}) {
        std::vector<uint64_t> words(n);
        for (uint64_t& w : words) w = rng() >> 2;
        Perhaps those(n);
        secondlayer::parallel(n, 8, [&](size_t i) { those.add(words[i]); });
        bool all = true;
        for (const uint64_t w : words) all = all && those.has(w);
        expect(all, std::to_string(n) + " words, none denied");
        size_t others = 0;
        for (int i = 0; i < 100000; ++i) others += those.has(rng() >> 2);
        expect(others <= 2000, std::to_string(n) + " words, others that pass: " + std::to_string(others) + " of 100000");
    }
}

}  // namespace

int main() {
    sorted();
    values();
    sieve();
    std::printf("sorted parts: %d checks, %d failed\n", checks, failed);
    return failed ? 1 : 0;
}
