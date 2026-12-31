// Work shared out among threads so that the result does not depend on their number: by item, every result in its own place.
#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <exception>
#include <mutex>
#include <vector>

#include "steady_sort.h"
#include "worker_pool.h"

namespace ts {
namespace shares {

// fn(i) for i in [0, n), on `threads` threads. What fn writes must depend on i alone.
template <class Fn>
void parallel(size_t n, int threads, Fn fn) {
    std::atomic<size_t> next{0};
    std::exception_ptr failed;
    std::mutex m;
    auto work = [&] {
        try {
            for (size_t i; (i = next.fetch_add(1)) < n;) fn(i);
        } catch (...) {
            std::lock_guard<std::mutex> l(m);
            if (!failed) failed = std::current_exception();
            next = n;
        }
    };
    WorkerPool pool;                             // a thread that is not granted is done without: the others take its items
    for (int t = 1; t < threads && static_cast<size_t>(t) < n; ++t) if (!pool.start(work)) break;
    work();
    pool.join();
    if (failed) std::rethrow_exception(failed);
}

// What each(text, emit) names of all texts (of these lengths), in 256 parts, each of them sorted; part(item) says which. Items that compare
// equal must be equal. The texts are read twice, so that nothing is held twice. Returns where the parts begin in `out`, and the end.
template <class T, class Each, class Part, class Less>
std::vector<size_t> inParts(const std::vector<size_t>& lengths, int threads, std::vector<T>& out, Each each, Part part, Less less) {
    constexpr size_t kParts = 256;
    std::vector<size_t> group{0};                             // neighbours with about the same number of bases in all
    size_t total = 0, sum = 0;
    for (const size_t l : lengths) total += l;
    for (size_t i = 0; i < lengths.size(); ++i)
        if ((sum += lengths[i]) > total / (4 * static_cast<size_t>(threads)) || i + 1 == lengths.size()) { group.push_back(i + 1); sum = 0; }
    std::vector<std::array<size_t, kParts>> at(group.size() - 1);
    parallel(at.size(), threads, [&](size_t g) {
        std::array<size_t, kParts> n{};
        for (size_t i = group[g]; i < group[g + 1]; ++i) each(i, [&](const T& x) { ++n[part(x)]; });
        at[g] = n;
    });
    std::vector<size_t> begin{0};
    size_t n = 0;
    for (size_t p = 0; p < kParts; ++p) {
        for (auto& a : at) { const size_t k = a[p]; a[p] = n; n += k; }
        begin.push_back(n);
    }
    out.resize(n);
    parallel(at.size(), threads, [&](size_t g) {
        std::array<size_t, kParts> to = at[g];
        for (size_t i = group[g]; i < group[g + 1]; ++i) each(i, [&](const T& x) { out[to[part(x)]++] = x; });
    });
    parallel(kParts, threads, [&](size_t p) {
        ::steady::sort(out.begin() + static_cast<std::ptrdiff_t>(begin[p]), out.begin() + static_cast<std::ptrdiff_t>(begin[p + 1]), less);
    });
    return begin;
}

}  // namespace shares
}  // namespace ts
