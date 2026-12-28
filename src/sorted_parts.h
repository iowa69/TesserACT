// What several threads have gathered, each in a list of its own, as one sorted list. For orders in which items that compare equal
// are the same in everything that is asked later: then the result depends on the items alone, not on who found them.
#pragma once

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

#include "second_layer_parallel.h"
#include "steady_sort.h"

namespace ts {

// The parts are used up. With `once`, one of each kind of equals. Never holds more than the items twice, and with `once` each part is first
// rid of its own equals: where many reads tell of few places, little is left.
template <class T, class Less>
std::vector<T> sortedParts(std::vector<std::vector<T>>& parts, int threads, Less less, bool once = false) {
    const auto same = [&](const T& a, const T& b) { return !less(a, b); };         // of neighbours in order
    secondlayer::parallel(parts.size(), threads, [&](size_t p) {
        std::vector<T>& mine = parts[p];
        ::steady::sort(mine.begin(), mine.end(), less);
        if (!once) return;
        mine.erase(std::unique(mine.begin(), mine.end(), same), mine.end());
        mine.shrink_to_fit();
    });
    size_t n = 0;
    for (const auto& p : parts) n += p.size();
    // The borders between the pieces that are put together at a time: from an even spread of the items.
    const size_t pieces = threads > 1 && n >= 4096 ? static_cast<size_t>(threads) * 4 : 1;
    std::vector<T> some;
    const size_t step = std::max<size_t>(1, n / (pieces * 32));
    size_t at = 0;
    if (pieces > 1) for (const auto& p : parts) for (const T& x : p) if (at++ % step == 0) some.push_back(x);
    ::steady::sort(some.begin(), some.end(), less);
    std::vector<std::vector<size_t>> begin(pieces + 1, std::vector<size_t>(parts.size(), 0));       // of a piece in every part
    std::vector<size_t> from(pieces + 1, 0);                                                        // and in all
    for (size_t i = 1; i <= pieces; ++i) for (size_t p = 0; p < parts.size(); ++p) {
        begin[i][p] = i == pieces ? parts[p].size() : static_cast<size_t>(std::lower_bound(parts[p].begin(), parts[p].end(), some[some.size() * i / pieces], less) - parts[p].begin());
        from[i] += begin[i][p];
    }
    std::vector<T> out(n);
    std::vector<size_t> left(pieces, 0);
    secondlayer::parallel(pieces, threads, [&](size_t i) {
        const auto first = out.begin() + static_cast<std::ptrdiff_t>(from[i]);
        auto to = first;
        for (size_t p = 0; p < parts.size(); ++p)
            to = std::move(parts[p].begin() + static_cast<std::ptrdiff_t>(begin[i][p]), parts[p].begin() + static_cast<std::ptrdiff_t>(begin[i + 1][p]), to);
        ::steady::sort(first, to, less);
        left[i] = static_cast<size_t>((once ? std::unique(first, to, same) : to) - first);
    });
    std::vector<std::vector<T>>(parts.size()).swap(parts);
    if (!once) return out;
    auto to = out.begin();
    for (size_t i = 0; i < pieces; ++i) {
        const auto first = out.begin() + static_cast<std::ptrdiff_t>(from[i]);
        to = to == first ? first + static_cast<std::ptrdiff_t>(left[i]) : std::move(first, first + static_cast<std::ptrdiff_t>(left[i]), to);
    }
    out.erase(to, out.end());
    return out;
}

}  // namespace ts
