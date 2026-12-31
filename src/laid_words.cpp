#include "laid_words.h"

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstdlib>

#include "nameless_file.h"

namespace ts {

namespace {
constexpr size_t kBlock = size_t{1} << 15;
struct Window { uint64_t id = 0, block = 0; std::vector<uint64_t> words; };
Window& window(size_t list) { thread_local Window w[LaidWords::kLists]; return w[list]; }
std::atomic<uint64_t> lists{0};               // laid so far
}  // namespace

LaidWords::LaidWords() : file_(new NamelessFile()) {}
LaidWords::~LaidWords() = default;

uint64_t LaidWords::word(size_t list, uint64_t i) const {
    const Window& w = window(list);
    if (w.id != id_ || w.block != i / kBlock) read(list, i / kBlock);
    return w.words[i % kBlock];
}

std::shared_ptr<const LaidWords> LaidWords::lay(const std::vector<uint64_t>* const (&from)[kLists], const std::string& folder) {
    auto out = std::make_shared<LaidWords>();
    if (!out->file_->open(folder)) return nullptr;
    uint64_t at = 0;
    for (size_t l = 0; l < kLists; ++l) {
        const std::vector<uint64_t>& v = *from[l];
        out->at_[l] = at;
        out->size_[l] = v.size();
        for (size_t i = 0; i < v.size(); i += kBlock) {
            const size_t n = std::min(kBlock, v.size() - i);
            out->sums_[l].push_back(NamelessFile::sumOf(v.data() + i, n));
            if (!out->file_->write(v.data() + i, n, at + i)) return nullptr;
        }
        at += v.size();
    }
    out->id_ = ++lists;
    return out;
}

void LaidWords::read(size_t list, uint64_t block) const {
    Window& w = window(list);
    w.id = 0;
    const uint64_t from = block * kBlock;
    w.words.resize(kBlock);
    const size_t n = from < size_[list] ? static_cast<size_t>(std::min<uint64_t>(kBlock, size_[list] - from)) : 0;
    const char* why = n ? file_->read(w.words.data(), n, at_[list] + from) : "a word behind the end was asked for";
    if (!why && NamelessFile::sumOf(w.words.data(), n) != sums_[list][block]) why = "other bytes came back than were written";
    if (why) {
        file_->forgetName();
        std::fprintf(stderr, "error: the reads as sequenced cannot be read back from the disk of the output folder: %s. The run ends here, for it would go on with wrong letters. Check that disk, and "
                             "start again in another folder, or with more memory, where the reads are not put on the disk\n", why);
        std::fflush(stderr);
        std::_Exit(1);                            // from any thread
    }
    w.id = id_;
    w.block = block;
}

std::vector<uint64_t> LaidWords::all(size_t list) const {
    std::vector<uint64_t> v(size_[list]);
    for (uint64_t i = 0; i < v.size(); i += kBlock) {
        read(list, i / kBlock);
        const std::vector<uint64_t>& words = window(list).words;
        std::copy(words.begin(), words.begin() + static_cast<std::ptrdiff_t>(std::min<uint64_t>(kBlock, v.size() - i)), v.begin() + static_cast<std::ptrdiff_t>(i));
    }
    return v;
}

}  // namespace ts
