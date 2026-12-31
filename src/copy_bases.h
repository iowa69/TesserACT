// Which letter does THIS copy of a repeat have? (TESSERACT_COPY_BASES)
//
// Where two copies differ in one base, reads of both lie on the record, and the letter of the other copy may
// have been written. A fragment decides only when something in it belongs to this copy alone. So the record is
// walked inwards from sequence that the genome holds once, one two-letter column after the other:
//   - a fragment is heard at a column when it also touches the unique flank or a column settled before, and
//     shows the settled letters at all of those it touches;
//   - the letter this copy has must then turn up as often as this copy is deep, for the distance that a
//     fragment has to span. Fragments of a further copy that shares the settled letters may add any
//     number of any letter; they can hide the answer, but not replace the missing own fragments;
//   - a column that is settled, with the written letter or with another one, carries the walk on. One that is not
//     settled is passed over, and carries nothing.
// The widest fragments are heard first, since they exclude most of the other copies. The walk is made from the left
// and from the right. A base counts as wrong when one walk refutes it and the other does not defend it.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <vector>

#include "base_certainty.h"
#include "steady_sort.h"

namespace ts {
namespace copybases {

struct Letter { int32_t position; uint8_t base; bool reverse; };
struct Fragment {                    // one placement of a fragment on the record
    int32_t from[2] = {0, 0}, to[2] = {0, 0};   // the stretch of each mate; empty = not on the record
    std::vector<Letter> letters;     // at the two-letter columns, by position
};
struct Column { int32_t position; uint8_t written; };

struct Law {                         // of this library
    double shape = 6;                // depth along a molecule: gamma with this shape around its mean
    double foreign = 0.5;            // share of columns at which further copies are heard
    std::vector<double> share;       // of the fragments over a column, those that span at least this far to one side
    double at(size_t distance) const { return share.empty() ? 1.0 : distance < share.size() ? share[distance] : 0.0; }
};

// P(n fragments of this copy) when `mean` are expected.
inline double ownCount(double n, double mean, double shape) {
    if (mean <= 0) return n == 0 ? 1.0 : 0.0;
    return std::exp(std::lgamma(n + shape) - std::lgamma(shape) - std::lgamma(n + 1) + shape * std::log(shape / (shape + mean)) +
                    n * std::log(mean / (shape + mean)));
}
// P(n fragments that are not of this copy): none, or any number (scale-free, up to 1000).
inline double foreignCount(int n, double foreign) { return n == 0 ? 1.0 - foreign : foreign / (n * 7.485); }

// log10 P(counts | this copy has the first letter) - log10 P(counts | it has the second).
inline double odds(int first, int second, double mean, const Law& law) {
    if (first + second > 200) {      // a very deep place says no more than one of 200
        const double z = 200.0 / (first + second);
        const int a = static_cast<int>(std::lround(first * z)), b = static_cast<int>(std::lround(second * z));
        return odds(first ? std::max(a, 1) : 0, second ? std::max(b, 1) : 0, mean * z, law);
    }
    auto shows = [&](int own, int other) {
        double sum = 0;
        for (int k = 0; k <= own; ++k) sum += ownCount(k, mean, law.shape) * foreignCount(own - k, law.foreign);
        return std::max(sum * foreignCount(other, law.foreign), 1e-300);
    };
    return std::log10(shows(first, second)) - std::log10(shows(second, first));
}

struct Finding {
    double odds = 0;                 // log10, > 0: for the written letter
    uint8_t other = 0;               // the best other letter
    int written = 0, against = 0;    // fragments heard for each
    int strands[2] = {0, 0};         // those against, by read strand
    int span = 0;                    // they span at least this far
    double expected = 0;
    char state = '?';                // R: the written letter stands; W: refuted; ?: not settled
};

constexpr double kSettled = 2.5;     // log10 odds that settle a column for the walk (not for a change of the text)
constexpr double kStray = 0.03;      // fragments heard for a letter this copy does not have: misread or chimeric ones
constexpr double kPresent = 0.5;     // of the fragments expected from this copy must be heard, else it is not among them
inline bool stray(int few, int many) { return few <= std::max(1.0, kStray * many) && many >= 4 * few; }
constexpr double kReplace = 6;       // log10 odds that change the text
constexpr double kDefend = 1.0;      // log10 odds with which the other walk defends the written letter
constexpr int kTouch = 20;           // bases of unique sequence that anchor a fragment

// One walk. `unique[p]` = number of unique positions before p. `depth` = fragments over a column of this copy.
inline std::vector<Finding> walk(const std::vector<Column>& columns, const std::vector<Fragment>& fragments,
                                 const std::vector<int32_t>& unique, double depth, const Law& law, bool fromRight) {
    const size_t n = columns.size();
    std::vector<Finding> out(n);
    std::vector<uint8_t> own(n);
    std::vector<std::vector<uint32_t>> over(n);
    auto index = [&](int32_t p) {
        return static_cast<size_t>(std::lower_bound(columns.begin(), columns.end(), p, [](const Column& c, int32_t x) { return c.position < x; }) - columns.begin());
    };
    for (size_t j = 0; j < n; ++j) own[j] = columns[j].written;
    for (size_t f = 0; f < fragments.size(); ++f) for (const Letter& l : fragments[f].letters) over[index(l.position)].push_back(static_cast<uint32_t>(f));
    const int32_t length = static_cast<int32_t>(unique.size()) - 1;
    struct Heard { int32_t span; uint8_t base; bool reverse; };
    std::vector<Heard> heard;
    for (size_t step = 0; step < n; ++step) {
        const size_t j = fromRight ? n - 1 - step : step;
        const int32_t at = columns[j].position;
        heard.clear();
        for (uint32_t f : over[j]) {
            const Fragment& fr = fragments[f];
            Heard h{-1, 0, false};
            bool fits = true;
            size_t i = index(fr.letters.front().position);
            for (const Letter& l : fr.letters) {
                while (columns[i].position < l.position) ++i;
                if (i == j) { h.base = l.base; h.reverse = l.reverse; continue; }
                if ((l.position < at) == fromRight || out[i].state != 'R') continue;
                if (l.base != own[i]) { fits = false; break; }
                h.span = std::max(h.span, std::abs(l.position - at));
            }
            if (!fits) continue;
            for (int m = 0; m < 2; ++m) {
                const int32_t from = std::max(fr.from[m], fromRight ? at + 1 : 0), to = std::min(fr.to[m], fromRight ? length : at);
                if (to - from >= kTouch && unique[static_cast<size_t>(to)] - unique[static_cast<size_t>(from)] >= kTouch)
                    h.span = std::max(h.span, fromRight ? to - 1 - at : at - from);
            }
            if (h.span >= 0) heard.push_back(h);
        }
        ::steady::sort(heard.begin(), heard.end(), [](const Heard& a, const Heard& b) {
            return a.span != b.span ? a.span > b.span : a.base != b.base ? a.base < b.base : a.reverse < b.reverse;
        });
        Finding best;
        double most = 0, least = 0;
        int count[4] = {0, 0, 0, 0}, strand[4][2] = {{0, 0}, {0, 0}, {0, 0}, {0, 0}};
        for (size_t i = 0; i < heard.size();) {
            const int32_t span = heard[i].span;
            for (; i < heard.size() && heard[i].span == span; ++i) { ++count[heard[i].base]; ++strand[heard[i].base][heard[i].reverse]; }
            Finding f;
            f.written = count[own[j]];
            f.other = own[j] == 0 ? 1 : 0;
            for (uint8_t b = 0; b < 4; ++b) if (b != own[j] && count[b] > count[f.other]) f.other = b;
            f.against = count[f.other];
            f.strands[0] = strand[f.other][0]; f.strands[1] = strand[f.other][1];
            f.span = span;
            f.expected = depth * law.at(static_cast<size_t>(span));
            f.odds = odds(f.written, f.against, f.expected, law);
            // Depth alone does not settle a column: where both letters are heard, one of them may be this copy's.
            if (!stray(std::min(f.written, f.against), std::max(f.written, f.against))) continue;
            if (std::max(f.written, f.against) < kPresent * f.expected) continue;
            if (std::fabs(f.odds) > std::fabs(best.odds)) best = f;
            most = std::max(most, f.odds); least = std::min(least, f.odds);
        }
        if (most >= kSettled - 1 && least <= 1 - kSettled) best.state = '?';   // narrow and wide fragments disagree
        else if (best.odds >= kSettled && best.written >= 4) best.state = 'R';
        else if (best.odds <= -kSettled && best.against >= 4) best.state = 'W';
        out[j] = best;
    }
    return out;
}

struct Verdict {
    char state = '?';                // R, W, ? as above; X: the two walks contradict each other; N: W, and certain
    uint8_t letter = 0;              // what stands here when W
    Finding left, right;
    double odds = 0;                 // of the two walks together
    int home = 0, away = 0;          // fragments with the written letter that touch settled columns: they show the
};                                   // letters of the record there / at least one other

inline std::vector<Verdict> judge(const std::vector<Column>& columns, const std::vector<Fragment>& fragments,
                                  const std::vector<int32_t>& unique, double depth, const Law& law) {
    const std::vector<Finding> l = walk(columns, fragments, unique, depth, law, false), r = walk(columns, fragments, unique, depth, law, true);
    std::vector<Verdict> out(columns.size());
    for (size_t j = 0; j < columns.size(); ++j) {
        Verdict& v = out[j];
        v.left = l[j]; v.right = r[j]; v.letter = columns[j].written;
        const char a = l[j].state, b = r[j].state;
        if ((a == 'W' && b == 'R') || (a == 'R' && b == 'W') || (a == 'W' && b == 'W' && l[j].other != r[j].other)) v.state = 'X';
        else if (a == 'W' || b == 'W') { v.state = 'W'; v.letter = a == 'W' ? l[j].other : r[j].other; }
        else if (a == 'R' || b == 'R') v.state = 'R';
        if (v.state == 'W' && std::max(l[j].odds, r[j].odds) > kDefend) v.state = '?';
        v.odds = std::fabs(l[j].odds) > std::fabs(r[j].odds) ? l[j].odds : r[j].odds;
    }
    // Where do the fragments with the written letter come from? A letter of another copy brings its own neighbours along.
    std::vector<size_t> open;
    for (const Fragment& f : fragments) {
        bool touches = false, fits = true;
        open.clear();
        for (const Letter& x : f.letters) {
            const size_t j = static_cast<size_t>(std::lower_bound(columns.begin(), columns.end(), x.position, [](const Column& c, int32_t p) { return c.position < p; }) - columns.begin());
            if (out[j].state == 'R') { touches = true; fits &= x.base == columns[j].written; }
            else if (out[j].state == 'W' && x.base == columns[j].written) open.push_back(j);
        }
        if (touches) for (size_t j : open) ++(fits ? out[j].home : out[j].away);
    }
    for (Verdict& v : out) if (v.state == 'W' && v.odds <= -kReplace && v.away >= 4 && v.away >= 2 * v.home) v.state = 'N';
    return out;
}

// ---- copy_bases.cpp: the library placed on the finished records -----------------------------------------------

struct Change { size_t record = 0, position = 0; char from = 'N', to = 'N'; Verdict why; };   // in the order of the records
struct Stats {
    size_t pairs = 0, columns = 0, stands = 0, refuted = 0, clashes = 0, open = 0;
    int insertLow = 0, insertHigh = 0;
    double depth = 0, shape = 0, unique = 0, seconds = 0;
    std::string idle;                // why nothing was judged
};
int mode();                          // TESSERACT_COPY_BASES: 0 = off, 1 = act, 2 = audit
void holdPlacements(size_t bytes);   // for tests: how many of them run() keeps at a time (0: as it sees fit); what it finds does not depend on it
// Finds the letters of other copies in `records`. With `act` the letters of the own copy are written; lengths stay.
Stats run(std::vector<std::string>& records, const std::vector<certainty::Library>& libraries, int threads, bool act,
          std::vector<Change>& changes);
void log(const Stats& s, const std::vector<Change>& changes, bool act);

}  // namespace copybases
}  // namespace ts
