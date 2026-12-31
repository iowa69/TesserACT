#include "held_pairs.h"

#include <zlib.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include <dirent.h>
#include <unistd.h>

#include "second_layer_parallel.h"

namespace ts {
namespace certainty {

namespace {

// At the beginning of a packed piece; the words, the other letters, the lengths and the values follow in this order.
struct Head { uint64_t words, letterWords, others, lengths, values, bits; };
constexpr size_t kHead = sizeof(Head) / sizeof(uint64_t);
size_t wordsFor(size_t bytes) { return (bytes + sizeof(uint64_t) - 1) / sizeof(uint64_t); }

[[noreturn]] void lost(const char* why) {
    std::fprintf(stderr, "error: the packed reads of the last steps cannot be read back from the disk of the output folder: %s. The run ends here, for it would go on with wrong or missing reads. "
                         "Check that disk, and start again in another folder, or with more memory, where the reads are not put on the disk\n", why);
    std::fflush(stderr);
    std::_Exit(1);                                // from any thread, and past every step that would go on without this one
}

}  // namespace

std::vector<uint64_t> packReads(const std::string& text, const std::vector<uint32_t>& lengths) {
    size_t letters = 0;
    for (const uint32_t n : lengths) letters += n;
    std::array<int, 256> code;
    code.fill(-1);
    size_t at = 0;
    for (const uint32_t n : lengths) {            // the qualities that occur, in the order of their letters
        for (size_t i = at + n + 1; i < at + 2 * size_t{n} + 1; ++i) code[static_cast<unsigned char>(text[i])] = 0;
        at += 2 * size_t{n} + 2;
    }
    std::string values;
    for (size_t c = 0; c < code.size(); ++c) if (code[c] == 0) { code[c] = static_cast<int>(values.size()); values.push_back(static_cast<char>(c)); }
    size_t bits = 0;
    while (size_t{1} << bits < values.size()) ++bits;
    const bool even = std::all_of(lengths.begin(), lengths.end(), [&](uint32_t n) { return n == lengths[0]; });
    std::vector<uint64_t> others;
    const size_t letterWords = (letters + 31) / 32, nWords = letterWords + (letters * bits + 63) / 64, nLengths = even ? std::min<size_t>(1, lengths.size()) : lengths.size();
    std::vector<uint64_t> out(kHead + nWords, 0);
    uint64_t* const words = out.data() + kHead;
    size_t letter = 0, bit = letterWords * 64;
    at = 0;
    for (const uint32_t n : lengths) {
        for (size_t i = 0; i < n; ++i, ++letter) {
            const char given = text[at + i], c = given >= 'a' && given <= 'z' ? static_cast<char>(given - 'a' + 'A') : given;   // as File of copy_bases.cpp reads it
            const uint64_t b = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4;
            if (b == 4) others.push_back(static_cast<uint64_t>(letter) << 8 | static_cast<unsigned char>(c));
            else words[letter / 32] |= b << (2 * (letter % 32));
        }
        for (size_t i = 0; i < n && bits > 0; ++i, bit += bits) {
            const uint64_t v = static_cast<uint64_t>(code[static_cast<unsigned char>(text[at + n + 1 + i])]);
            words[bit / 64] |= v << (bit % 64);
            if (bit % 64 + bits > 64) words[bit / 64 + 1] |= v >> (64 - bit % 64);
        }
        at += 2 * size_t{n} + 2;
    }
    const Head head = {nWords, letterWords, others.size(), nLengths, values.size(), bits};
    std::memcpy(out.data(), &head, sizeof(head));
    const size_t behind = out.size() + others.size(), whole = behind + wordsFor(nLengths * sizeof(uint32_t)) + wordsFor(values.size());
    out.reserve(whole);
    out.insert(out.end(), others.begin(), others.end());
    out.resize(whole, 0);
    if (nLengths) std::memcpy(out.data() + behind, lengths.data(), nLengths * sizeof(uint32_t));
    if (!values.empty()) std::memcpy(out.data() + behind + wordsFor(nLengths * sizeof(uint32_t)), values.data(), values.size());
    return out;
}

PackedReader::PackedReader(const uint64_t* packed) {
    Head h;
    std::memcpy(&h, packed, sizeof(h));
    words_ = packed + kHead;
    others_ = words_ + h.words;
    lengths_ = reinterpret_cast<const uint32_t*>(others_ + h.others);
    values_ = reinterpret_cast<const char*>(others_ + h.others + wordsFor(h.lengths * sizeof(uint32_t)));
    nWords_ = h.words;
    nLengths_ = h.lengths;
    nOthers_ = h.others;
    nValues_ = h.values;
    bits_ = h.bits;
    quality_ = h.letterWords * 64;
}

size_t PackedReader::next(std::string& text) {
    const size_t n = lengths_[nLengths_ == 1 ? 0 : read_], bits = bits_;
    ++read_;
    text.resize(2 * n + 1);
    char* out = &text[0];
    const auto from = [&](size_t bit) {              // the 64 bits from this one on
        const size_t w = bit / 64, off = bit % 64;
        return off == 0 ? words_[w] : words_[w] >> off | (w + 1 < nWords_ ? words_[w + 1] << (64 - off) : 0);
    };
    static const std::array<std::array<char, 4>, 256> four = [] {
        std::array<std::array<char, 4>, 256> t{};
        for (size_t x = 0; x < 256; ++x) for (size_t i = 0; i < 4; ++i) t[x][i] = "ACGT"[x >> (2 * i) & 3];
        return t;
    }();
    for (size_t i = 0; i < n; i += 32) {
        uint64_t w = from(2 * (letter_ + i));
        size_t j = i;
        const size_t end = std::min(n, i + 32);
        for (; j + 4 <= end; j += 4, w >>= 8) std::memcpy(out + j, four[w & 255].data(), 4);
        for (size_t x = 0; j < end; ++j, ++x) out[j] = four[w & 255][x];
    }
    for (; other_ < nOthers_ && (others_[other_] >> 8) < letter_ + n; ++other_) out[(others_[other_] >> 8) - letter_] = static_cast<char>(others_[other_] & 0xFF);
    letter_ += n;
    out[n] = '\n';
    out += n + 1;
    if (bits == 0) { std::fill(out, out + n, nValues_ == 0 ? '\n' : values_[0]); return n; }
    const uint64_t mask = (uint64_t{1} << bits) - 1;
    for (size_t i = 0, some = 64 / bits; i < n; i += some) {
        uint64_t w = from(quality_ + i * bits);
        for (size_t j = i; j < std::min(n, i + some); ++j, w >>= bits) out[j] = values_[w & mask];
    }
    quality_ += n * bits;
    return n;
}

HeldPairs::~HeldPairs() { letGo(); }

void HeldPairs::letGo() {
    for (auto& b : blocks_) std::vector<Block>().swap(b);
    file_.close();
    end_ = 0;
    gone_ = true;
}

bool HeldPairs::write(Block& b) {
    b.size = b.words.size();
    b.at = __atomic_fetch_add(&end_, b.size, __ATOMIC_RELAXED);
    b.sum = NamelessFile::sumOf(b.words.data(), b.size);
    if (!file_.write(b.words.data(), b.words.size(), b.at)) return false;
    std::vector<uint64_t>().swap(b.words);
    return true;
}

const uint64_t* HeldPairs::packed(size_t mate, size_t block, std::vector<uint64_t>& own) const {
    const Block& b = blocks_[mate][block];
    if (!file_.isOpen()) return b.words.data();
    own.resize(b.size);
    const char* why = file_.read(own.data(), b.size, b.at);
    if (!why && NamelessFile::sumOf(own.data(), own.size()) != b.sum) why = "other bytes came back than were written";
    if (why) {
        file_.forgetName();
        lost(why);
    }
    return own.data();
}

bool HeldPairs::intoFile(const std::string& folder) {
    if (gone_) return false;
    if (inFile()) return true;
    if (!file_.open(folder)) return false;
    // A block leaves the memory when all are written: a disk that fills up on the way costs nothing but the time.
    end_ = 0;
    for (auto& mate : blocks_)
        for (Block& b : mate) {
            b.size = b.words.size();
            b.at = end_;
            b.sum = NamelessFile::sumOf(b.words.data(), b.size);
            end_ += b.size;
            if (file_.write(b.words.data(), b.words.size(), b.at)) continue;
            file_.close();
            return false;
        }
    for (auto& mate : blocks_) for (Block& b : mate) std::vector<uint64_t>().swap(b.words);
    return true;
}

size_t removeLeftOver(const std::string& folder, std::vector<std::string>& stay) {
    const std::string kName = NamelessFile::kName;
    std::vector<std::string> names;
    if (DIR* d = ::opendir(folder.empty() ? "." : folder.c_str())) {
        while (const dirent* e = ::readdir(d)) if (std::string(e->d_name).compare(0, kName.size(), kName) == 0 && std::strlen(e->d_name) == kName.size() + 6) names.push_back((folder.empty() ? "." : folder) + "/" + e->d_name);
        ::closedir(d);
    }
    size_t n = 0;
    for (const std::string& name : names) if (::unlink(name.c_str()) == 0) ++n; else stay.push_back(name);
    return n;
}

std::shared_ptr<HeldPairs> HeldPairs::read(const std::string& r1, const std::string& r2, size_t most) {
    auto out = std::make_shared<HeldPairs>();
    return out->take(r1, r2, most) ? out : nullptr;
}

std::shared_ptr<HeldPairs> HeldPairs::readIntoFile(const std::string& r1, const std::string& r2, size_t most, const std::string& folder) {
    auto out = std::make_shared<HeldPairs>();
    return out->file_.open(folder) && out->take(r1, r2, most) ? out : nullptr;
}

bool HeldPairs::take(const std::string& r1, const std::string& r2, size_t most) {
    std::atomic<size_t> bytes{0};
    size_t reads[2] = {0, 0};
    bool plain[2] = {false, false};
    secondlayer::parallel(2, 2, [&](size_t m) {
        const std::unique_ptr<gzFile_s, int (*)(gzFile)> g(gzopen((m ? r2 : r1).c_str(), "rb"), gzclose);
        if (!g) return;
        gzbuffer(g.get(), 1u << 20);
        std::vector<Block>& blocks = blocks_[m];
        std::string block;                        // not packed yet: letters, line end, qualities, line end of each read
        std::vector<uint32_t> lengths;
        bool written = true;
        const auto pack = [&] {
            if (lengths.empty()) return;
            blocks.emplace_back();
            blocks.back().words = packReads(block, lengths);
            bytes += blocks.back().words.size() * sizeof(uint64_t);
            if (inFile()) written = write(blocks.back());
            block.clear();
            lengths.clear();
        };
        std::vector<char> text((1u << 20) + 1);
        size_t have = 0;                          // the beginning of a record that goes on in the next piece
        for (bool last = false; !last;) {
            const int n = gzread(g.get(), text.data() + have, static_cast<unsigned>(text.size() - 1 - have));
            if (n < 0) return;
            have += static_cast<size_t>(n);
            last = n == 0;
            if (last && have > 0 && text[have - 1] != '\n') text[have++] = '\n';
            size_t at = 0;
            for (;;) {
                size_t line[5] = {at, 0, 0, 0, 0};
                size_t l = 0;
                for (; l < 4; ++l) {
                    const char* end = static_cast<const char*>(std::memchr(text.data() + line[l], '\n', have - line[l]));
                    if (!end) break;
                    line[l + 1] = static_cast<size_t>(end - text.data()) + 1;
                    if (line[l + 1] - line[l] > 1 && end[-1] == '\r') return;
                }
                if (l < 4) break;
                const size_t letters = line[2] - line[1];         // with the line end
                if (text[at] != '@' || line[4] - line[3] != letters) return;
                ++reads[m];
                block.append(text.data() + line[1], letters).append(text.data() + line[3], letters);
                lengths.push_back(static_cast<uint32_t>(letters - 1));
                if (lengths.size() == kBlock) { pack(); if (!written || bytes > most) return; }
                at = line[4];
            }
            if (at == 0 && have == text.size() - 1) return;       // a record longer than the buffer
            std::memmove(text.data(), text.data() + at, have - at);
            have -= at;
        }
        pack();
        int error = 0;
        gzerror(g.get(), &error);
        plain[m] = written && have == 0 && (error == Z_OK || error == Z_STREAM_END);
    });
    if (!plain[0] || !plain[1] || reads[0] != reads[1] || bytes > most) return false;
    pairs_ = reads[0];
    bytes_ = bytes;
    return true;
}

}  // namespace certainty
}  // namespace ts
