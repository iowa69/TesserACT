#include "texts_away.h"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>

#include "memory_plan.h"
#include "one_place.h"
#include "reads_place.h"
#include "util.h"

namespace ts {

namespace {
constexpr size_t kLongTexts = size_t{1} << 24;
size_t lettersFrom = kLongTexts;              // packTextsFrom()

inline int codeOf(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4; }
const std::array<uint8_t, 256>& codes() {
    static const std::array<uint8_t, 256> t = [] {
        std::array<uint8_t, 256> x{};
        for (size_t c = 0; c < 256; ++c) x[c] = static_cast<uint8_t>(codeOf(static_cast<char>(c)));
        return x;
    }();
    return t;
}
const std::array<std::array<char, 4>, 256>& fours() {
    static const std::array<std::array<char, 4>, 256> t = [] {
        std::array<std::array<char, 4>, 256> x{};
        for (size_t b = 0; b < 256; ++b) for (size_t i = 0; i < 4; ++i) x[b][i] = "ACGT"[b >> (2 * i) & 3];
        return x;
    }();
    return t;
}
}  // namespace

bool longTexts(size_t letters) { return letters >= lettersFrom && memplan::lean(); }
void packTextsFrom(size_t letters) { lettersFrom = letters ? letters : kLongTexts; }

std::vector<const std::string*> PackedTexts::each(const std::vector<std::string>& texts) {
    std::vector<const std::string*> p;
    p.reserve(texts.size());
    for (const std::string& s : texts) p.push_back(&s);
    return p;
}

PackedTexts::PackedTexts(const std::vector<const std::string*>& texts) {
    size_t words = 0;
    for (const std::string* s : texts) words += (s->size() + 31) / 32;
    words_.assign(words, 0);
    from_.reserve(texts.size());
    length_.reserve(texts.size());
    otherFrom_.reserve(texts.size() + 1);
    const std::array<uint8_t, 256>& code = codes();
    size_t word = 0;
    for (const std::string* s : texts) {
        from_.push_back(word);
        length_.push_back(s->size());
        otherFrom_.push_back(others_.size());
        const size_t first = others_.size();
        for (size_t i = 0; i < s->size(); i += 32, ++word) {
            uint64_t w = 0;
            const size_t n = std::min<size_t>(32, s->size() - i);
            for (size_t j = 0; j < n; ++j) {
                const char c = (*s)[i + j];
                const uint8_t x = code[static_cast<uint8_t>(c)];
                if (x < 4) { w |= static_cast<uint64_t>(x) << (2 * j); continue; }
                if (others_.size() > first && others_.back().letter == c && others_.back().at + others_.back().run == i + j && others_.back().run != UINT32_MAX) ++others_.back().run;
                else others_.push_back({i + j, 1, c});
            }
            words_[word] = w;
        }
    }
    otherFrom_.push_back(others_.size());
}

std::string PackedTexts::at(size_t i) const {
    const size_t n = length_[i];
    std::string s(n, 'A');
    const std::array<std::array<char, 4>, 256>& four = fours();
    const uint64_t* w = words_.data() + from_[i];
    for (size_t p = 0; p < n; p += 32, ++w) {
        uint64_t x = *w;
        size_t j = p;
        const size_t end = std::min(n, p + 32);
        for (; j + 4 <= end; j += 4, x >>= 8) std::memcpy(&s[j], four[x & 255].data(), 4);
        for (size_t k = 0; j < end; ++j, ++k) s[j] = four[x & 255][k];
    }
    for (size_t o = otherFrom_[i]; o < otherFrom_[i + 1]; ++o) std::memset(&s[others_[o].at], others_[o].letter, others_[o].run);
    return s;
}

std::vector<std::string> PackedTexts::all() const {
    std::vector<std::string> v;
    v.reserve(size());
    for (size_t i = 0; i < size(); ++i) v.push_back(at(i));
    return v;
}

void TextsAway::lay(std::vector<std::string*> texts) {
    back();
    size_t letters = 0;
    for (const std::string* s : texts) letters += s->size();
    if (!longTexts(letters)) return;
    try { packed_ = PackedTexts(std::vector<const std::string*>(texts.begin(), texts.end())); } catch (const std::bad_alloc&) { packed_ = PackedTexts(); return; }
    for (std::string* s : texts) std::string().swap(*s);
    texts_ = std::move(texts);
    util::giveBackMemory();
}

void TextsAway::back() {
    size_t i = 0;
    for (int time = 0; i < texts_.size(); ++time) {
        try { for (; i < texts_.size(); ++i) *texts_[i] = packed_.at(i); break; } catch (const std::bad_alloc&) {}
        if (time == 0) { util::giveBackMemory(); continue; }
        if (time == 1 && readsplace::letGo()) continue;
        const std::string& saved = util::saved();
        std::fprintf(stderr, "error: not enough memory: letters of the contigs that were packed for a step cannot be unpacked again; %.0f MB were in use at most. The run ends here. %s%s\n",
                     static_cast<double>(util::peakMemoryBytes()) / 1048576.0, saved.empty() ? "No contigs have been written yet" : "The contigs as they were before the steps that were still running are in ",
                     saved.c_str());
        std::fflush(stderr);
        std::_Exit(1);
    }
    forget();
}

std::vector<std::string*> textsOf(std::vector<std::string>& texts) {
    std::vector<std::string*> t;
    for (std::string& s : texts) t.push_back(&s);
    return t;
}

std::vector<std::string*> textsOf(const oneplace::Records& r, int which) {
    std::vector<std::string*> t;
    if ((which & kScaffolds) && r.scaffolds) for (std::string& s : *r.scaffolds) t.push_back(&s);
    if ((which & kJudged) && r.judged) for (std::string& s : *r.judged) t.push_back(&s);
    if ((which & kPieces) && r.pieces) for (EmitPiece& p : *r.pieces) t.push_back(&p.seq);
    return t;
}

}  // namespace ts
