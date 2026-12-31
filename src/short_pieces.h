// Pieces of the final graph that are too short for a contig record, but hold a base that no record shows.
//
// A record of contigs.fasta has at least 2k bases. A repeat with several close copies can fall apart into pieces
// shorter than that: they stand in assembly_graph.gfa only, and whoever searches the contigs for a gene or a
// plasmid type does not find what the sample holds. TESSERACT_SHORT_PIECES=1 writes them behind the contigs,
// marked `_short`. No other record changes, and none of them is part of a scaffold.
//
// A piece is written when it shows kWord new words in a row: that is one base, or more, that is new. Fewer are
// only the seam between two records. Longest first; what a written piece shows is not new any more.
//
// TESSERACT_LONE_PIECES=1 adds the records that one molecule made from end to end (thin_places.h, `alone`). Among the contigs
// they are left out: in the sample of one organism a foreign read or an adapter looks the same. In a sample of many organisms a foreign
// read is a thin organism, and a genome or plasmid read once has nothing else. Pieces below two word lengths are written whoever
// shows them, so between those and the first record of two molecules the letters of whole fragments were missing. They stand
// behind the contigs like the others, in small letters, and only where the user wants to see letters that one read shows
// (--uncertain-letters). No contig, scaffold or join changes.
#pragma once

#include <algorithm>
#include <cstdint>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "memory_plan.h"
#include "p2_kmer.h"
#include "second_layer_parallel.h"
#include "steady_sort.h"

namespace ts { namespace shortpieces {

constexpr int kWord = 31;

struct Lone {                              // the records that one molecule made
    std::vector<std::string> text;
    std::vector<double> depth;
    void add(std::string record, double d) {
        if (record.empty()) return;
        known.insert(record);
        text.push_back(std::move(record));
        depth.push_back(d);
    }
    bool holds(const std::string& record) const { return known.count(record) != 0; }
private:
    std::unordered_set<std::string> known;
};

inline std::string small(std::string s) {  // as one read shows it; N stays N
    for (char& c : s) if (c == 'A' || c == 'C' || c == 'G' || c == 'T') c = static_cast<char>(c | 32);
    return s;
}

// Calls f(word) for every word of kWord bases, the same for both strands; a letter other than ACGT breaks the row
// and calls none(). Lower case counts as the base.
template <class F, class G>
void eachWord(const std::string& s, F f, G none) {
    const uint64_t mask = (uint64_t{1} << (2 * kWord)) - 1;
    uint64_t a = 0, b = 0;
    int n = 0;
    for (const char c : s) {
        int x;
        switch (c) {
            case 'A': case 'a': x = 0; break;
            case 'C': case 'c': x = 1; break;
            case 'G': case 'g': x = 2; break;
            case 'T': case 't': x = 3; break;
            default: n = 0; a = b = 0; none(); continue;
        }
        a = ((a << 2) | static_cast<uint64_t>(x)) & mask;
        b = (b >> 2) | (static_cast<uint64_t>(3 - x) << (2 * (kWord - 1)));
        if (++n >= kWord) f(std::min(a, b));
    }
}

// The most words that these texts have, and what a table of them takes that expects as many (FixedCountTable::expect).
inline size_t wordsIn(const std::vector<std::string>& texts) {
    size_t n = 0;
    for (const std::string& s : texts) if (s.size() >= static_cast<size_t>(kWord)) n += s.size() + 1 - static_cast<size_t>(kWord);
    return n;
}
constexpr double kWordBytes = 18;

// The pieces to write, longest first. `skip` (may be empty) marks pieces that a record already walks through:
// where such a record differs from the graph, it was corrected on purpose.
inline std::vector<size_t> missing(const std::vector<std::string>& records, const std::vector<std::string>& pieces,
                                   const std::vector<char>& skip, int threads = 1) {
    const auto nothing = [] {};
    std::vector<size_t> order;
    for (size_t i = 0; i < pieces.size(); ++i) if (i >= skip.size() || !skip[i]) order.push_back(i);
    ::steady::sort(order.begin(), order.end(), [&](size_t x, size_t y) {
        if (pieces[x].size() != pieces[y].size()) return pieces[x].size() > pieces[y].size();
        if (pieces[x] != pieces[y]) return pieces[x] < pieces[y];
        return x < y;
    });
    // Only the words of the pieces are ever looked up: a count above 0 says that a record, or a piece written so far, shows the word.
    static_assert(kWord == p2::kK, "the table holds words of another length");
    p2::FixedCountTable shown;
    if (memplan::lean()) {
        shown.expect(wordsIn(pieces));
        secondlayer::parallel(order.size(), threads, [&](size_t j) { eachWord(pieces[order[j]], [&](uint64_t w) { shown.addKey(w); }, nothing); });
    } else for (const size_t i : order) eachWord(pieces[i], [&](uint64_t w) { shown.addKey(w); }, nothing);
    shown.freeze(true, threads);
    secondlayer::parallel(records.size(), threads, [&](size_t r) { eachWord(records[r], [&](uint64_t w) { shown.hit(w); }, nothing); });
    std::vector<size_t> out;
    for (const size_t i : order) {
        int run = 0, best = 0;
        eachWord(pieces[i], [&](uint64_t w) {
            run = shown.count(w) ? 0 : run + 1;
            best = std::max(best, run);
        }, [&] { run = 0; });
        if (best < kWord) continue;
        out.push_back(i);
        eachWord(pieces[i], [&](uint64_t w) { shown.hitSerial(w); }, nothing);
    }
    return out;
}

}}  // namespace ts::shortpieces
