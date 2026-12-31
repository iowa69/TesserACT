// At how many places a fragment holds enough words of two labels: what the expected number of templates is summed from (core_wiring.cpp),
// asked millions of times in a metagenome.
#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace ts {

// Two labels, A and B, given by where their words start, in rising order and none of them empty. A fragment of `len` letters shows its first r1
// and its last r2; a read of r letters from x on holds the words that start in [x, x + r - edge).
// Count: int16_t where fits() says so, eight places at once; otherwise int32_t.
template <class Count> class FragmentHits {
public:
    static constexpr int kStep = 4;      // the fragments looked at begin at lo - len, lo - len + kStep, ..., below hi, for words in [lo, hi)

    // `longest`: no r1, r2 or len asked for is longer.
    static bool fits(const std::vector<int>& A, const std::vector<int>& B, int longest) {
        constexpr int64_t kMost = 16000;       // two reads together stay below 2^15
        const int64_t span = static_cast<int64_t>(std::max(A.back(), B.back())) - std::min(A.front(), B.front());
        return static_cast<int64_t>(std::max(A.size(), B.size())) < kMost && (span + longest) / kStep < kMost;
    }
    FragmentHits(const std::vector<int>& A, const std::vector<int>& B, int edge, int longest)
        : lo_(std::min(A.front(), B.front())), size_(std::max(A.back(), B.back()) + 1 - lo_), first_(A.front() - lo_), last_(A.back() - lo_),
          edge_(edge), pad_((longest + edge) / kStep + 2), row_(size_ / kStep + 2 + 2 * pad_) {
        fill(A, a_);
        fill(B, b_);
    }

    // The places where it holds hitsA words of A or more, and hitsB of B or more. hitsA >= 1.
    int places(int r1, int r2, int len, int hitsA, int hitsB) const {
        const int s1 = std::max(r1 - edge_, 0), s2 = std::max(r2 - edge_, 0), end = (size_ + len + kStep - 1) / kStep;
        // Fragment j begins at kStep j - len, its second read at kStep j - r2. Only where one of them can hold a word of A is anything counted:
        // the two reads of a long fragment are far apart.
        int from1 = std::clamp((first_ - s1 + len) / kStep, 0, end), to1 = std::clamp((last_ + len) / kStep + 1, from1, end);
        int from2 = std::clamp((first_ - s2 + r2) / kStep, 0, end), to2 = std::clamp((last_ + r2) / kStep + 1, from2, end);
        if (r2 == 0) from2 = to2 = to1;
        if (from2 < from1) { std::swap(from1, from2); std::swap(to1, to2); }
        if (from2 <= to1) { to1 = std::max(to1, to2); from2 = to2 = to1; }
        const Count *a = a_.data(), *b = b_.data();
        const std::ptrdiff_t at[4] = {place(-len), place(-len + s1), place(-r2), place(-r2 + s2)};
        return count(a, b, at, from1, to1, hitsA, hitsB) + count(a, b, at, from2, to2, hitsA, hitsB);
    }

private:
    // t[place(x) + j] = how many words start before lo + x + kStep j.
    std::ptrdiff_t place(int x) const {
        const int up = x + pad_ * kStep;         // not below 0
        return static_cast<std::ptrdiff_t>(row_) * (up % kStep) + up / kStep;
    }
    void fill(const std::vector<int>& words, std::vector<Count>& t) const {
        t.assign(static_cast<size_t>(row_) * kStep, 0);
        size_t w = 0;
        for (int x = 0; x < size_; ++x) {
            while (w < words.size() && words[w] - lo_ < x) ++w;
            t[static_cast<size_t>(place(x))] = static_cast<Count>(w);
        }
        for (int x = size_; x < size_ + kStep; ++x)
            std::fill(t.begin() + place(x), t.begin() + static_cast<std::ptrdiff_t>(row_) * (x % kStep + 1), static_cast<Count>(words.size()));
    }
    static int count(const Count* a, const Count* b, const std::ptrdiff_t (&at)[4], int from, int to, int hitsA, int hitsB) {
        const Count *a0 = a + at[0], *a1 = a + at[1], *a2 = a + at[2], *a3 = a + at[3], *b0 = b + at[0], *b1 = b + at[1], *b2 = b + at[2], *b3 = b + at[3];
        const Count needA = static_cast<Count>(hitsA), needB = static_cast<Count>(hitsB);
        Count good = 0;
        for (int j = from; j < to; ++j) {
            const Count x = static_cast<Count>(a1[j] - a0[j] + a3[j] - a2[j]), y = static_cast<Count>(b1[j] - b0[j] + b3[j] - b2[j]);
            good = static_cast<Count>(good + ((x >= needA) & (y >= needB)));
        }
        return good;
    }

    int lo_, size_, first_, last_, edge_, pad_, row_;
    std::vector<Count> a_, b_;
};

}  // namespace ts
