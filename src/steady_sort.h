// Sorting that gives the same result with every C++ library.
//
// The standard says nothing about the order of items that compare equal, and the libraries differ: with a comparison by length
// alone, GCC's library and Apple's put two ends of one length in different orders, another end is removed first, and the
// assembly of the same reads differs between Linux and a Mac. steady::sort fixes the order of equals for good. It is the usual
// introsort (median of three, insertion sort below 17 items, heap sort when the splitting degenerates) with every step pinned
// down so that equals come out as they do with GCC's library: on Linux nothing changes. tests/test_steady_sort.cpp holds it to that.
#pragma once
#include <functional>
#include <iterator>
#include <utility>

namespace steady {
namespace sort_detail {
constexpr long kSmall = 16;

template <class It, class Less>
void sinkInto(It first, long hole, long top, typename std::iterator_traits<It>::value_type v, Less& less) {
    for (long up = (hole - 1) / 2; hole > top && less(first[up], v); up = (hole - 1) / 2) { first[hole] = std::move(first[up]); hole = up; }
    first[hole] = std::move(v);
}

template <class It, class Less>
void settle(It first, long hole, long n, typename std::iterator_traits<It>::value_type v, Less& less) {
    const long top = hole;
    long child = hole;
    while (child < (n - 1) / 2) {
        child = 2 * (child + 1);
        if (less(first[child], first[child - 1])) --child;
        first[hole] = std::move(first[child]);
        hole = child;
    }
    if (n % 2 == 0 && child == (n - 2) / 2) { child = 2 * child + 1; first[hole] = std::move(first[child]); hole = child; }
    sinkInto(first, hole, top, std::move(v), less);
}

template <class It, class Less>
void heapSort(It first, long n, Less& less) {
    if (n < 2) return;
    for (long at = (n - 2) / 2; at >= 0; --at) { auto v = std::move(first[at]); settle(first, at, n, std::move(v), less); }
    for (long end = n - 1; end > 0; --end) { auto v = std::move(first[end]); first[end] = std::move(first[0]); settle(first, 0, end, std::move(v), less); }
}

// Something not after *at is known to stand before it.
template <class It, class Less>
void slideBack(It at, Less& less) {
    auto v = std::move(*at);
    for (It before = at - 1; less(v, *before); --before) { *at = std::move(*before); at = before; }
    *at = std::move(v);
}

template <class It, class Less>
void insertionSort(It first, It last, Less& less) {
    if (first == last) return;
    for (It at = first + 1; at != last; ++at) {
        if (!less(*at, *first)) { slideBack(at, less); continue; }
        auto v = std::move(*at);
        for (It to = at; to != first; --to) *to = std::move(*(to - 1));
        *first = std::move(v);
    }
}

// Puts the median of three to the front and splits the rest by it.
template <class It, class Less>
It split(It first, It last, Less& less) {
    using std::swap;
    It a = first + 1, b = first + (last - first) / 2, c = last - 1;
    It median = less(*a, *b) ? (less(*b, *c) ? b : less(*a, *c) ? c : a) : (less(*a, *c) ? a : less(*b, *c) ? c : b);
    swap(*first, *median);
    It lo = first + 1, hi = last;
    for (;;) {
        while (less(*lo, *first)) ++lo;
        --hi;
        while (less(*first, *hi)) --hi;
        if (!(lo < hi)) return lo;
        swap(*lo, *hi);
        ++lo;
    }
}

template <class It, class Less>
void coarse(It first, It last, long depth, Less& less) {
    while (last - first > kSmall) {
        if (depth-- == 0) { heapSort(first, static_cast<long>(last - first), less); return; }
        It cut = split(first, last, less);
        coarse(cut, last, depth, less);
        last = cut;
    }
}
}  // namespace sort_detail

template <class It, class Less>
void sort(It first, It last, Less less) {
    const long n = static_cast<long>(last - first);
    if (n < 2) return;
    long lg = 0;
    for (long x = n; x > 1; x >>= 1) ++lg;
    sort_detail::coarse(first, last, 2 * lg, less);
    if (n <= sort_detail::kSmall) { sort_detail::insertionSort(first, last, less); return; }
    sort_detail::insertionSort(first, first + sort_detail::kSmall, less);
    for (It at = first + sort_detail::kSmall; at != last; ++at) sort_detail::slideBack(at, less);
}

template <class It>
void sort(It first, It last) { steady::sort(first, last, std::less<>()); }
}  // namespace steady
