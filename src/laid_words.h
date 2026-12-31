// Long lists of words that are only gone through in order, and a few times in a whole run, in a file beside the results (--meta). The letters and the qualities of the
// reads as sequenced are such lists: the judge of the ladder alone asks for them, and in a sample of 5 Gb they are 3.6 GB that lay beside the tables of every rung.
#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace ts {

class NamelessFile;

class LaidWords {
public:
    LaidWords();
    static constexpr size_t kLists = 3;
    // Null where they cannot be written there.
    static std::shared_ptr<const LaidWords> lay(const std::vector<uint64_t>* const (&lists)[kLists], const std::string& folder);
    ~LaidWords();
    // Word i of a list, from any thread. Each keeps the last block that it has read of every list, so words are asked for more or less in order. What the disk does not give
    // back as it was written ends the program, with a sentence: the run would go on with other letters.
    uint64_t word(size_t list, uint64_t i) const;
    std::vector<uint64_t> all(size_t list) const;
    size_t bytes() const { return (size_[0] + size_[1] + size_[2]) * sizeof(uint64_t); }
private:
    void read(size_t list, uint64_t block) const;
    std::unique_ptr<NamelessFile> file_;
    uint64_t id_ = 0;                             // no two in one program have the same: a thread may still have the window of an earlier one
    uint64_t at_[kLists] = {0, 0, 0}, size_[kLists] = {0, 0, 0};
    std::vector<uint64_t> sums_[kLists];          // of every block
};

}  // namespace ts
