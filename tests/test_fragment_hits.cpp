// FragmentHits against the plain loop over all places it stands for.
#include "../src/fragment_hits.h"

#include <cstdio>
#include <random>
#include <vector>

using ts::FragmentHits;

namespace {
int checks = 0, failed = 0;
void check(bool ok, const char* what) { ++checks; if (!ok) { ++failed; std::printf("FAILED: %s\n", what); } }

constexpr int kEdge = 30;
int holds(const std::vector<int>& words, int from, int len) {
    int n = 0;
    for (int w : words) n += w >= from && w < from + len - kEdge;
    return n;
}
int plain(const std::vector<int>& A, const std::vector<int>& B, int r1, int r2, int len, int hitsA, int hitsB) {
    const int lo = std::min(A.front(), B.front()), hi = std::max(A.back(), B.back()) + 1;
    int good = 0;
    for (int s = lo - len; s < hi; s += 4) {
        const int e = s + len - r2;
        good += holds(A, s, r1) + (r2 ? holds(A, e, r2) : 0) >= hitsA && holds(B, s, r1) + (r2 ? holds(B, e, r2) : 0) >= hitsB;
    }
    return good;
}
}  // namespace

int main() {
    std::mt19937 r(5);
    auto of = [&](int a, int b) { return std::uniform_int_distribution<int>(a, b)(r); };
    auto label = [&](int from, int n) {                       // whole, with holes, or a few words
        std::vector<int> v;
        const int keep = of(0, 3);
        for (int x = 0; x < n; ++x) if (keep == 0 || of(0, 3) >= keep) v.push_back(from + x);
        if (v.empty()) v.push_back(from);
        return v;
    };
    int wrong = 0, wide = 0, seen = 0;
    for (int i = 0; i < 400; ++i) {
        const int longest = i % 3 == 0 ? 160 : 1200;
        const std::vector<int> A = label(of(-700, 300), of(1, i % 2 ? 40 : 400)), B = i % 5 ? label(of(-700, 300), of(1, 300)) : A;
        check(FragmentHits<int16_t>::fits(A, B, longest), "short labels fit");
        const FragmentHits<int16_t> hits(A, B, kEdge, longest);
        const FragmentHits<int32_t> same(A, B, kEdge, longest);
        for (int q = 0; q < 12; ++q) {
            const int len = q ? of(1, longest) : longest, r1 = of(1, std::min(len, 160)), r2 = q % 4 ? of(1, std::min(len, 160)) : 0;
            const int hitsA = of(1, 3), hitsB = of(0, 2), n = plain(A, B, r1, r2, len, hitsA, hitsB);
            seen += n > 0;
            wrong += hits.places(r1, r2, len, hitsA, hitsB) != n;
            wide += same.places(r1, r2, len, hitsA, hitsB) != n;
        }
    }
    check(wrong == 0, "16 bits: every number is that of the plain loop");
    check(wide == 0, "32 bits: every number is that of the plain loop");
    check(seen > 1500, "most of them are not 0");

    std::vector<int> big;
    for (int x = 0; x < 20000; ++x) big.push_back(x);
    check(!FragmentHits<int16_t>::fits(big, big, 500), "20000 words are too many for 16 bits");
    check(!FragmentHits<int16_t>::fits({0}, {70000}, 500), "70000 letters are too far for 16 bits");
    check(FragmentHits<int32_t>(big, big, kEdge, 40000).places(40000, 0, 40000, 19000, 0) == plain(big, big, 40000, 0, 40000, 19000, 0), "32 bits: a read of 40000 letters");

    std::printf("test_fragment_hits: %d checks, %d failed\n", checks, failed);
    return failed != 0;
}
