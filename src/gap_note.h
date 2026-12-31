// What is known of a gap of a scaffold: how long it is, and what stands in it. Whoever leaves the gap writes it down (resolve.cpp, one_place.cpp), and it
// travels with the N to scaffolds.agp and gaps.tsv. The number of N does not tell it: an unknown length is written as kUnknownGapN, an estimate can be
// 100 as well, and later steps turn letters beside a gap into N.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace ts {

// The length of every gap of unknown size (AGP 2.1: "A length of 100 must be used for all U type gaps").
constexpr int kUnknownGapN = 100;

struct GapNote {
    enum class Length { Unrecorded, Estimated, Unknown, Overlap };   // Overlap: the two sides share letters, nothing is missing between them
    size_t at = 0;              // of its first N: the place in the sequence; in EmitPiece::gap the number of letters from there to the piece
    size_t length = 0;          // its N
    Length kind = Length::Unrecorded;
    bool measured = false;      // `estimate` is set: letters between the two sides as the molecules across say; negative: they overlap
    int estimate = 0;
    double spread = 0;          // its standard deviation; 0: not known
    int repeat = -1;            // the segment of the graph that the way across leads through and that has several ways in and out; -1: none known
    double copies = 0;          // its depth in depths of the two segments beside the gap
};
using GapNotes = std::vector<GapNote>;

// Those of the letters [from, to) alone.
inline GapNotes notesWithin(const GapNotes& all, size_t from, size_t to) {
    GapNotes out;
    for (GapNote n : all) if (n.at >= from && n.at + n.length <= to) { n.at -= from; out.push_back(n); }
    return out;
}

// EmitPiece::gap, read from the other side of a gap of `size` letters.
inline GapNotes notesTurned(GapNotes v, size_t size) {
    for (GapNote& n : v) n.at = size + n.length - n.at;
    std::reverse(v.begin(), v.end());
    return v;
}

// A gap of `size` letters as one: what is known of its parts, the other letters counted.
inline GapNote notesTogether(const GapNotes& v, size_t size) {
    GapNote one;
    one.at = one.length = size;
    one.kind = v.empty() ? GapNote::Length::Unrecorded : v[0].kind;
    one.measured = !v.empty();
    size_t known = 0;
    double square = 0;
    bool spread = true;
    for (const GapNote& n : v) {
        if (n.kind == GapNote::Length::Unrecorded || one.kind == GapNote::Length::Unrecorded) one.kind = GapNote::Length::Unrecorded;
        else if (n.kind == GapNote::Length::Unknown || one.kind == GapNote::Length::Unknown) one.kind = GapNote::Length::Unknown;
        else if (n.kind == GapNote::Length::Estimated) one.kind = n.kind;
        if (n.kind != GapNote::Length::Overlap) {              // else not a letter is missing: its N only parts the two sides
            one.measured = one.measured && n.measured;
            one.estimate += n.estimate;
            spread = spread && n.spread > 0;
            square += n.spread * n.spread;
        }
        known += n.length;
        if (n.repeat >= 0) { one.repeat = n.repeat; one.copies = n.copies; }
    }
    one.estimate = one.measured ? one.estimate + static_cast<int>(size - std::min(size, known)) : 0;
    one.spread = one.measured && spread ? std::sqrt(square) : 0;
    return one;
}

// The runs of N of a sequence, [from, to).
inline std::vector<std::pair<size_t, size_t>> runsOfN(const std::string& s) {
    std::vector<std::pair<size_t, size_t>> runs;
    for (size_t i = s.find('N'); i != std::string::npos; i = s.find('N', i)) {
        const size_t e = std::min(s.find_first_not_of('N', i), s.size());
        runs.push_back({i, e});
        i = e;
    }
    return runs;
}

// The sequence was written anew with the same gaps (`before`: their runs until then): the notes go with their runs. If the runs no longer pair up,
// all that is left to say is that there are gaps.
inline void notesFollow(GapNotes& v, const std::vector<std::pair<size_t, size_t>>& before, const std::string& now) {
    const std::vector<std::pair<size_t, size_t>> runs = runsOfN(now);
    bool same = runs.size() == before.size();
    for (size_t r = 0; same && r < runs.size(); ++r) same = runs[r].second - runs[r].first == before[r].second - before[r].first;
    if (!same) {
        v.clear();
        for (const auto& r : runs) { GapNote n; n.at = r.first; n.length = r.second - r.first; v.push_back(n); }
        return;
    }
    for (GapNote& n : v)
        for (size_t r = 0; r < runs.size(); ++r)
            if (n.at >= before[r].first && n.at < before[r].second) { n.at = n.at - before[r].first + runs[r].first; break; }
}

}  // namespace ts
