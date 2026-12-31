// A second organism that stands thinly beside the sequenced one: DNA of another species in the tube, at a small
// part of the depth. Its pieces are no part of the genome. TESSERACT_THIN_ORGANISM=1 writes them to
// thin_contigs.fasta instead of contigs.fasta. Nothing is deleted, and a clean sample is not touched at all.
//
// A plasmid that not every cell carries is thin too, and it must not leave the assembly. So three things have to
// come together before any record moves:
//   1. Thin parts. A part is a connected piece of the graph; it is thin when every unitig in it lies below kThin of
//      the main depth. A thin stretch of the genome hangs together with the rest and is no thin part.
//   2. No whole molecule. A part without a loose end is a closed molecule, however thin. It stays, and so does a part
//      that holds a record called plasmid or circular.
//   3. More than plasmids can explain. The thin parts together hold at least kShare of the bases of the genome, in at
//      least kParts separate parts. Otherwise there is no proof of a second organism, and everything stays.
// The main depth is the depth at which half of all record bases lie. Were the thin organism the larger half, the main
// depth would be its own and nothing would move: the rule fails towards keeping.
#pragma once

#include "short_pieces.h"
#include "steady_sort.h"

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace ts { namespace thinorganism {

constexpr double kThin = 0.20;     // a plasmid in three of ten cells (0.3) stays above the line with room for chance
constexpr double kShare = 0.10;
constexpr size_t kParts = 100;

struct Piece {                     // a unitig of the final graph
    const std::string* seq = nullptr;
    double depth = 0;
    bool gone = false;
    bool looseEnd = false;         // one of its two ends has no link
    std::vector<uint32_t> next;    // linked unitigs, either end
};

struct Record {                    // a contig or scaffold about to be written
    const std::string* seq = nullptr;
    double depth = 0;
    bool gone = false;             // is not written anyway
    bool named = false;            // called plasmid or circular
    std::vector<uint32_t> walk;    // its unitigs; empty when unknown
};

struct Result {
    bool certain = false;          // a second organism is proven; `move` and `foreign` are set only then
    double mainDepth = 0;
    double thinDepth = 0;          // the same middle depth of the thin records
    size_t parts = 0;              // thin parts that hold a thin record
    size_t records = 0, bases = 0; // the thin records
    size_t mainBases = 0;          // all others
    std::vector<char> move;        // per record
    std::vector<char> foreign;     // per piece: in a thin part
};

// The depth at which half of the bases lie.
inline double middleDepth(std::vector<std::pair<double, size_t>> v) {
    ::steady::sort(v.begin(), v.end());
    size_t all = 0, sum = 0;
    for (const auto& x : v) all += x.second;
    for (const auto& x : v) { sum += x.second; if (2 * sum >= all) return x.first; }
    return 0;
}

inline Result judge(const std::vector<Record>& records, const std::vector<Piece>& pieces) {
    Result r;
    r.move.assign(records.size(), 0);
    r.foreign.assign(pieces.size(), 0);
    std::vector<std::pair<double, size_t>> all;
    for (const Record& c : records) if (!c.gone && c.seq) all.emplace_back(c.depth, c.seq->size());
    r.mainDepth = middleDepth(all);
    const double line = kThin * r.mainDepth;

    std::vector<uint32_t> up(pieces.size());
    std::iota(up.begin(), up.end(), 0u);
    const auto top = [&](uint32_t x) { while (up[x] != x) x = up[x] = up[up[x]]; return x; };
    for (uint32_t i = 0; i < pieces.size(); ++i) {
        if (pieces[i].gone) continue;
        for (const uint32_t j : pieces[i].next) if (j < pieces.size() && !pieces[j].gone) up[top(i)] = top(j);
    }
    std::vector<char> stays(pieces.size(), 0), loose(pieces.size(), 0);   // per part, at its top
    for (uint32_t i = 0; i < pieces.size(); ++i) {
        if (pieces[i].gone) continue;
        if (!(pieces[i].depth < line)) stays[top(i)] = 1;
        if (pieces[i].looseEnd) loose[top(i)] = 1;
    }
    for (const Record& c : records) if (!c.gone && (c.named || !(c.depth < line)))
        for (const uint32_t u : c.walk) if (u < pieces.size()) stays[top(u)] = 1;
    const auto thin = [&](uint32_t u) { const uint32_t t = top(u); return !pieces[u].gone && !stays[t] && loose[t]; };

    // A thin record without a walk belongs where its words stand.
    std::vector<std::pair<uint64_t, uint32_t>> words;
    for (uint32_t i = 0; i < records.size(); ++i) {
        const Record& c = records[i];
        if (c.gone || c.named || !c.seq || !c.walk.empty() || !(c.depth < line)) continue;
        shortpieces::eachWord(*c.seq, [&](uint64_t w) { words.emplace_back(w, i); }, [] {});
    }
    ::steady::sort(words.begin(), words.end());
    std::vector<char> inThin(records.size(), 0), elsewhere(records.size(), 0);
    std::vector<uint32_t> partOf(records.size(), 0);
    if (!words.empty())
        for (uint32_t u = 0; u < pieces.size(); ++u) {
            if (pieces[u].gone || !pieces[u].seq) continue;
            const bool t = thin(u);
            shortpieces::eachWord(*pieces[u].seq, [&](uint64_t w) {
                for (auto it = std::lower_bound(words.begin(), words.end(), std::make_pair(w, uint32_t{0}));
                     it != words.end() && it->first == w; ++it) {
                    if (t) { inThin[it->second] = 1; partOf[it->second] = top(u); }
                    else elsewhere[it->second] = 1;
                }
            }, [] {});
        }

    std::vector<uint32_t> parts;
    std::vector<std::pair<double, size_t>> thinOnes;
    for (uint32_t i = 0; i < records.size(); ++i) {
        const Record& c = records[i];
        if (c.gone || !c.seq) continue;
        bool go = !c.named && c.depth < line;
        if (go && c.walk.empty()) go = inThin[i] && !elsewhere[i];
        for (const uint32_t u : c.walk) go = go && u < pieces.size() && thin(u);
        if (!go) { r.mainBases += c.seq->size(); continue; }
        r.move[i] = 1;
        ++r.records;
        r.bases += c.seq->size();
        parts.push_back(c.walk.empty() ? partOf[i] : top(c.walk[0]));
        thinOnes.emplace_back(c.depth, c.seq->size());
    }
    ::steady::sort(parts.begin(), parts.end());
    r.parts = static_cast<size_t>(std::unique(parts.begin(), parts.end()) - parts.begin());
    r.thinDepth = middleDepth(thinOnes);
    r.certain = r.parts >= kParts && static_cast<double>(r.bases) >= kShare * static_cast<double>(r.mainBases);
    if (!r.certain) { std::fill(r.move.begin(), r.move.end(), 0); return r; }
    for (uint32_t u = 0; u < pieces.size(); ++u) r.foreign[u] = thin(u) ? 1 : 0;
    return r;
}

}}  // namespace ts::thinorganism
