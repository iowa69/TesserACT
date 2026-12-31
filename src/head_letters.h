// The first letters of many contigs as bits, to be laid beside a read 64 letters at once. In a metagenome every word of twelve letters stands
// at the beginnings of dozens of contigs by chance; most of these places are seen to be wrong here, before a letter is weighed.
#pragma once
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace ts {

// A text as three rows of bits, a block of three words for 64 letters: the letter (two rows), and whether a difference there counts.
struct LetterBits {
    static constexpr size_t kRows = 3;
    static size_t size(size_t letters) { return kRows * ((letters + 63) / 64 + 1); }      // one empty block behind the last one, see row()

    // counts(i): not where the letter is unknown or may be misread. Letters other than A, C, G and T never count. `out` is all 0.
    template <class Counts> static void fill(const std::string& s, size_t letters, uint64_t* out, const Counts& counts) {
        for (size_t i = 0; i < letters && i < s.size(); ++i) {
            const int c = s[i] == 'A' ? 0 : s[i] == 'C' ? 1 : s[i] == 'G' ? 2 : s[i] == 'T' ? 3 : -1;
            if (c < 0 || !counts(i)) continue;
            uint64_t* const block = out + kRows * (i / 64);
            block[0] |= static_cast<uint64_t>(c & 1) << (i % 64);
            block[1] |= static_cast<uint64_t>(c >> 1) << (i % 64);
            block[2] |= uint64_t{1} << (i % 64);
        }
    }

    // Among `n` letters from a[from] and from b[at] on: how many differ where both count. It stops when there are more than `most`.
    static int differ(const uint64_t* a, int from, const uint64_t* b, int at, int n, int most) {
        int seen = 0;
        for (int i = 0; i < n && seen <= most; i += 64) {
            uint64_t d = (row(a, from + i, 0) ^ row(b, at + i, 0)) | (row(a, from + i, 1) ^ row(b, at + i, 1));
            d &= row(a, from + i, 2) & row(b, at + i, 2);
            if (n - i < 64) d &= (uint64_t{1} << (n - i)) - 1;
            seen += ones(d);
        }
        return seen;
    }

private:
    static uint64_t row(const uint64_t* w, int at, size_t r) {      // 64 letters from place `at` on
        const uint64_t* const p = w + kRows * static_cast<size_t>(at / 64) + r;
        return p[0] >> (at % 64) | p[kRows] << 1 << (63 - at % 64);
    }
    static int ones(uint64_t x) {                                   // no call and no instruction that an old processor lacks
        x -= x >> 1 & 0x5555555555555555ULL;
        x = (x & 0x3333333333333333ULL) + (x >> 2 & 0x3333333333333333ULL);
        return static_cast<int>(((x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL) * 0x0101010101010101ULL >> 56);
    }
};

// The first `letters` letters of each text.
class HeadLetters {
public:
    HeadLetters() = default;
    template <class TextOf, class Parallel> HeadLetters(size_t texts, size_t letters, const TextOf& textOf, const Parallel& parallel)
        : letters_(letters), stride_(LetterBits::size(letters)), bits_(texts * stride_, 0) {
        parallel(texts, [&](size_t y) { LetterBits::fill(textOf(y), letters_, bits_.data() + y * stride_, [](size_t) { return true; }); });
    }
    void ahead(size_t y, int at) const {
        if (at >= static_cast<int>(letters_)) return;
        const uint64_t* const p = bits_.data() + y * stride_ + LetterBits::kRows * static_cast<size_t>(at / 64);
        __builtin_prefetch(p);
        __builtin_prefetch(p + 2 * LetterBits::kRows - 1);
    }
    // Do more than `most` of these `n` letters differ, read[from ..] and text y[at ..]? Only what is stored of y is looked at.
    bool moreThan(int most, const std::vector<uint64_t>& read, int from, size_t y, int at, int n) const {
        const int known = static_cast<int>(letters_) - at;
        return LetterBits::differ(read.data(), from, bits_.data() + y * stride_, at, n < known ? n : known, most) > most;
    }

private:
    size_t letters_ = 0, stride_ = 0;
    std::vector<uint64_t> bits_;
};

}  // namespace ts
