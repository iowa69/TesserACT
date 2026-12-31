// The reads of a library, packed once and kept for the steps that go through all of them again and again: in memory, or in one file beside the
// results where memory is short. Whoever reads them does not see which: the letters and their order are the same, and the same as in the files.
#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "nameless_file.h"

namespace ts {
namespace certainty {

// The reads of a block of one file, packed without loss into one piece of memory: two bits for a letter and a list of those that are not A, C, G or T;
// for a quality as many bits as the block has different ones ask for, two where the machine gave four values, six for forty.
// text: the letters and a line end, the qualities and a line end, of each read. Lower case comes back as upper case.
std::vector<uint64_t> packReads(const std::string& text, const std::vector<uint32_t>& lengths);
// Writes out the reads of such a piece from the first one on: next(text) gives n and puts n letters, a line end and n qualities into `text`.
class PackedReader {
public:
    explicit PackedReader(const uint64_t* packed);
    size_t next(std::string& text);
private:
    const uint64_t* words_;                       // all letters, then all qualities
    const uint32_t* lengths_;                     // one if all reads are of the same length
    const uint64_t* others_;                      // the letters that are not A, C, G or T: which one << 8 | what it is
    const char* values_;                          // the qualities that occur
    size_t nWords_, nLengths_, nOthers_, nValues_, bits_;
    size_t read_ = 0, letter_ = 0, other_ = 0, quality_;       // what comes next; quality_ in bits
};

// The letters (capitals, whatever the file has) and qualities of a pair of read files: a gz file is unpacked by one thread, and the steps on the
// finished records go through all reads some forty times.
class HeldPairs {
public:
    static constexpr size_t kBlock = 2048;        // pairs that are taken together
    // Null when the reads need more than `most` bytes or are not plain: four lines to a record, as many qualities as letters, as many
    // reads in one file as in the other. A step then reads the files itself.
    static std::shared_ptr<HeldPairs> read(const std::string& r1, const std::string& r2, size_t most);
    // The same into a file in `folder`, and not into memory. This and intoFile() are the only ways to a file, and reads_place.cpp alone goes them.
    static std::shared_ptr<HeldPairs> readIntoFile(const std::string& r1, const std::string& r2, size_t most, const std::string& folder);
    HeldPairs() = default;
    ~HeldPairs();
    HeldPairs(const HeldPairs&) = delete;
    HeldPairs& operator=(const HeldPairs&) = delete;
    size_t pairs() const { return pairs_; }
    size_t bytes() const { return bytes_; }       // packed, wherever they are
    bool inFile() const { return file_.isOpen(); }
    bool gone() const { return gone_; }           // let go: the read files are the only place
    // Between two steps, never while somebody reads. Everybody who has this library goes on without knowing.
    bool intoFile(const std::string& folder);     // out of the memory; false: the file cannot be written, and nothing has changed
    void letGo();
    // Calls take(mate, text, n) for the first `count` pairs of a block, in their order: n letters, a line end, n qualities.
    template <class Take> void each(size_t block, size_t count, const Take& take) const {
        std::vector<uint64_t> own[2];
        PackedReader from[2] = {PackedReader(packed(0, block, own[0])), PackedReader(packed(1, block, own[1]))};
        std::string text;
        for (size_t i = 0; i < count; ++i) for (size_t m = 0; m < 2; ++m) { const size_t n = from[m].next(text); take(m, text.data(), n); }
    }
private:
    struct Block { std::vector<uint64_t> words; uint64_t at = 0, size = 0, sum = 0; };       // in the file: `size` words from word `at` on, and what they add up to
    // From a file: into `own`. What the disk does not give back as it was written ends the program, with a sentence: many steps go on without what
    // fails in them, and a read that is missing or wrong must not come out as a letter.
    const uint64_t* packed(size_t mate, size_t block, std::vector<uint64_t>& own) const;
    bool take(const std::string& r1, const std::string& r2, size_t most);       // into the file, if one is open
    bool write(Block& b);                         // from memory into the file; from several threads at a time
    std::vector<Block> blocks_[2];                // of the first and of the second reads
    size_t pairs_ = 0, bytes_ = 0;
    NamelessFile file_;
    uint64_t end_ = 0;                            // of the file, in words; blocks take their place in it atomically
    bool gone_ = false;
};

// Files of packed reads that a run which was killed left in this folder, where the disk keeps the name of an open file or the end came just then. For
// whoever holds the folder. Returns how many were removed; `stay`: the names of those that cannot be.
size_t removeLeftOver(const std::string& folder, std::vector<std::string>& stay);

}  // namespace certainty
}  // namespace ts
