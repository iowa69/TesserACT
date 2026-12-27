// Pieces of the final graph that are too short for a contig record, but hold a base that no record shows.
//
// A record of contigs.fasta has at least 2k bases. A repeat with several close copies can fall apart into pieces
// shorter than that: they stand in assembly_graph.gfa only, and whoever searches the contigs for a gene or a
// plasmid type does not find what the sample holds. TESSERACT_SHORT_PIECES=1 writes them behind the contigs,
// marked `_short`. No other record changes, and none of them is part of a scaffold.
//
// A piece is written when it shows kWord new words in a row: that is one base, or more, that is new. Fewer are
// only the seam between two records. Longest first; what a written piece shows is not new any more.
#pragma once

#include <algorithm>
#include <cstdint>
#include <string>
#include <vector>
#include "steady_sort.h"

namespace ts { namespace shortpieces {

constexpr int kWord = 31;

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

// The pieces to write, longest first. `skip` (may be empty) marks pieces that a record already walks through:
// where such a record differs from the graph, it was corrected on purpose.
inline std::vector<size_t> missing(const std::vector<std::string>& records, const std::vector<std::string>& pieces,
                                   const std::vector<char>& skip) {
    std::vector<uint64_t> have;
    size_t total = 0;
    for (const std::string& s : records) total += s.size();
    have.reserve(total);
    const auto nothing = [] {};
    for (const std::string& s : records) eachWord(s, [&](uint64_t w) { have.push_back(w); }, nothing);
    ::steady::sort(have.begin(), have.end());
    have.erase(std::unique(have.begin(), have.end()), have.end());
    std::vector<size_t> order;
    for (size_t i = 0; i < pieces.size(); ++i) if (i >= skip.size() || !skip[i]) order.push_back(i);
    ::steady::sort(order.begin(), order.end(), [&](size_t x, size_t y) {
        if (pieces[x].size() != pieces[y].size()) return pieces[x].size() > pieces[y].size();
        if (pieces[x] != pieces[y]) return pieces[x] < pieces[y];
        return x < y;
    });
    std::vector<uint64_t> added;                              // sorted; the words of the pieces written so far
    std::vector<size_t> out;
    for (const size_t i : order) {
        int run = 0, best = 0;
        std::vector<uint64_t> own;
        eachWord(pieces[i], [&](uint64_t w) {
            const bool known = std::binary_search(have.begin(), have.end(), w) || std::binary_search(added.begin(), added.end(), w);
            run = known ? 0 : run + 1;
            best = std::max(best, run);
            own.push_back(w);
        }, [&] { run = 0; });
        if (best < kWord) continue;
        out.push_back(i);
        added.insert(added.end(), own.begin(), own.end());
        ::steady::sort(added.begin(), added.end());
        added.erase(std::unique(added.begin(), added.end()), added.end());
    }
    return out;
}

}}  // namespace ts::shortpieces
