// The letters of records while nobody reads them (--meta). The same letters stand in the scaffolds, in the list of the judge, in the pieces and in every copy of the
// records that a late step works on: a byte for each letter, a dozen times. Laid away a letter takes two bits, and what is not A, C, G or T a row of 16 bytes
// for each run of it. What comes back is what was laid away, letter for letter, small ones and N too.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace ts {
namespace oneplace { struct Records; }

class PackedTexts {
public:
    PackedTexts() = default;
    // Of these texts, in this order.
    explicit PackedTexts(const std::vector<const std::string*>& texts);
    explicit PackedTexts(const std::vector<std::string>& texts) : PackedTexts(each(texts)) {}
    size_t size() const { return length_.size(); }
    std::string at(size_t i) const;           // from any thread
    std::vector<std::string> all() const;
    size_t bytes() const { return words_.capacity() * sizeof(uint64_t) + (from_.capacity() + length_.capacity() + otherFrom_.capacity()) * sizeof(size_t) + others_.capacity() * sizeof(Other); }
private:
    static std::vector<const std::string*> each(const std::vector<std::string>& texts);
    struct Other { size_t at; uint32_t run; char letter; };
    std::vector<uint64_t> words_;             // every text begins with a word of its own
    std::vector<size_t> from_, length_, otherFrom_;
    std::vector<Other> others_;               // of each text: the runs of one letter that is not A, C, G or T
};

// Takes texts away for as long as this lives or until back(). Few letters stay where they are, and so do all where there is no room to pack them.
class TextsAway {
public:
    TextsAway() = default;
    explicit TextsAway(std::vector<std::string*> texts) { lay(std::move(texts)); }
    TextsAway(const TextsAway&) = delete;
    TextsAway& operator=(const TextsAway&) = delete;
    ~TextsAway() { back(); }
    void lay(std::vector<std::string*> texts);        // neither the texts nor what holds them may move until they are back
    void back();                                      // without memory for them, not even after the reads that are kept have gone, the run ends here with a sentence
    void forget() { texts_.clear(); packed_ = PackedTexts(); }      // nobody wants them any more
    bool away() const { return !texts_.empty(); }
private:
    std::vector<std::string*> texts_;
    PackedTexts packed_;
};

bool longTexts(size_t letters);               // so many are packed (--meta)
void packTextsFrom(size_t letters);           // how many it takes; for the tests. 0: as at the start, 16 million

// The letters that these records hold: the scaffolds, those the judge looked at, and the pieces.
enum TextsOf { kScaffolds = 1, kJudged = 2, kPieces = 4, kAllTexts = 7 };
std::vector<std::string*> textsOf(const oneplace::Records& r, int which = kAllTexts);
std::vector<std::string*> textsOf(std::vector<std::string>& texts);

}  // namespace ts
