// What the solver of contig ends (end_solver.h) is asked with: the contigs as they are about to be written, the graph they came from, what
// the library says about itself, and every molecule near a contig end with ALL places of its two mates. makeState() makes it in memory.
//
// END       2 * contig = its left end, 2 * contig + 1 = its right end. leave(e, n): the last n bases before the end, read outwards.
// ORIENTED  2 * segment = as stored, 2 * segment + 1 = reverse complement. out[o]: what can follow o (they share `overlap` bases).
// JOIN      a -> b: walk out of end a, write `text`, walk into end b. First trimA bases are cut from end a and trimB from end b:
//             ... contig a minus trimA | text | contig b minus trimB ...
//           Two ends that overlap by 40 bases: trimB = 40, no text. All directions are "out of a, into b". N in the text: the copies
//           differ here and nothing tells which one this is.
// LINK      right neighbour, distance only estimated.
//
// The state is the same with every number of threads, and in every order and on either strand of the contigs (the numbers of the contigs
// aside): places that fit equally well are ordered by the bases of their contig, never by its number; the way of a contig is searched on
// the strand that its bases choose; and the depth windows are counted from both ends of a contig, so that the short window at the far end
// is the same one for whoever stands at this end.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "one_place.h"

namespace ts {
namespace endstate {

using std::string;
using std::vector;

constexpr int kWindow = 100;         // bases of a depth window
constexpr int kPlaces = 12;          // places kept of a mate on contigs, and as many on segments
constexpr int kSeen = 31;            // so long a part of a read is always found where it stands: any such part holds one of the words that look for places
constexpr int kRim5 = 5, kRim3 = 8;  // so many letters at the first and at the last end of a read need not fit: it still lies there as a whole

char comp(char c);
string rc(const string& s);
inline int code(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4; }
inline uint64_t mix(uint64_t x) {
    x ^= x >> 31;
    x *= 0x7fb5d329728ea185ULL;
    x ^= x >> 27;
    x *= 0x81dadef4bc2dd44dULL;
    x ^= x >> 33;
    return x;
}

// ---- the reads of the molecules near contig ends, as sequenced ---------------------------------------------------------------------
// One byte per base: 0 = N, else quality << 2 | base (A C G T = 0 1 2 3; quality 1..63, a quality of 0 or 1 reads as 1). Named by the
// number of the pair in the read files. Of the other molecules of the state only the lengths are known.
class Reads {
public:
    void add(uint32_t pair, const uint8_t* mate0, int length0, const uint8_t* mate1, int length1, bool bases);
    void reserve(size_t pairs, size_t molecules, size_t bases);
    bool has(uint32_t pair) const { return pair < slot_.size() && slot_[pair] > 0; }
    int length(uint32_t pair, int mate) const { return has(pair) ? entry(pair).length[mate] : 0; }
    // null when only the length is known
    const uint8_t* raw(uint32_t pair, int mate) const {
        if (!has(pair) || entry(pair).at == kNone) return nullptr;
        return data_.data() + entry(pair).at + (mate ? entry(pair).length[0] : 0);
    }
    size_t molecules() const { return entries_.size(); }
    size_t bytes() const { return data_.size(); }

private:
    static constexpr uint64_t kNone = ~0ULL;
    struct Entry { uint64_t at; uint16_t length[2]; };
    const Entry& entry(uint32_t pair) const { return entries_[slot_[pair] - 1]; }
    vector<uint32_t> slot_;          // pair -> entry + 1
    vector<Entry> entries_;
    vector<uint8_t> data_;
};

// ---- contigs and graph ----------------------------------------------------------------------------------------------------------------
struct Tile {
    int32_t seg = 0;                 // oriented segment
    int32_t at = 0;                  // contig position of its first base (may be negative)
    int32_t from = 0, to = 0;        // where both agree
};
struct Contig {
    string name, seq;                // N = this base is not certain
    bool closed = false;             // a finished circle, or the spike-in: has no open ends
    vector<Tile> tiles;              // its way through the graph, found again from its words. Can have holes (repaired bases)
    vector<float> depth[2];          // read depth of every kWindow bases, counted from the left end, and from the right end inwards
};
struct Segment {
    string seq;
    double depth = 0;                // as the graph knows it
    int32_t inContigs = 0;           // how often the contigs walk it. 0: a side road
};

// ---- where the reads lie --------------------------------------------------------------------------------------------------------------
// The read lies on the forward strand of its target (turned when rev): its first base there is at `pos` (negative: it hangs over). Only
// [from, to) of the read fits, with `diffs` other bases inside; the rest hangs over or does not fit. No insertions or deletions: a read
// across one shows two hits.
struct Hit {
    int32_t target = 0, pos = 0;     // target < contigs: contig; else contigs + segment
    int16_t from = 0, to = 0, diffs = 0;
    uint8_t rev = 0;
};
// How well a read lies at a place, and by how much two places may differ and still be equally good.
inline int score(const Hit& h) { return h.to - h.from - 4 * h.diffs; }
constexpr int kAsGood = 3;
struct Fragment {
    uint32_t id = 0;                 // number of the pair in the read files
    uint32_t hit0 = 0;               // hits[hit0 ...]: n[0] hits of mate 0, then n[1] of mate 1, the best first, contigs before segments
    uint8_t n[2] = {0, 0};
    uint8_t copy = 0;                // a duplicate of an earlier one (same first bases of both mates): the same witness
    uint8_t plain = 0;               // a proper pair inside one contig. Most of its kind are only counted: see Library::standsFor
};
struct Library {
    uint64_t pairs = 0;
    uint64_t plain = 0;              // proper pairs inside one contig, far from its ends: counted only
    uint64_t copies = 0, homeless = 0;   // duplicates; pairs of which no mate fits anywhere
    int32_t readMax = 0;
    int32_t insertMedian = 0, reach = 0;   // reach: 995 of 1000 proper pairs are not longer. "Near an end" means within reach
    double strayMate = 0;            // share of pairs with one mate deep inside a long contig whose other mate lies elsewhere
    vector<double> insert;           // number of plain pairs of each length (long contigs only, away from their ends)
    vector<uint64_t> seenQ, wrongQ;  // bases of plain reads by quality; those that differ from the contig
    // The reads of the pairs that are only counted, by length, and the runs of one letter that they show from end to end, by length. Who counts
    // in `fragments` how often reads err has all that err there, but of the good ones only those near an end: these are the others.
    vector<uint64_t> quietReads, quietRuns;
    uint64_t plainKept = 0;          // proper pairs among the fragments, without duplicates
    double standsFor(const Fragment& f) const { return f.plain && plainKept ? 1 + static_cast<double>(plain) * unique() / static_cast<double>(plainKept) : 1; }   // pairs of its kind
    double unique() const { return pairs ? 1 - static_cast<double>(copies) / static_cast<double>(pairs) : 1; }   // share that is no duplicate
};

struct State {
    int overlap = 0;                 // k - 1
    vector<Contig> contigs;
    vector<Segment> segments;
    vector<vector<int32_t>> out;     // by oriented segment
    Library lib;
    vector<Hit> hits;
    vector<Fragment> fragments;      // those that say something: near an end, on a side road, or not a plain pair
    vector<vector<uint32_t>> atEnd;  // by end: fragments with a mate within reach of it
    Reads reads;                     // bases of the fragments of atEnd

    int ends() const { return 2 * static_cast<int>(contigs.size()); }
    string endName(int e) const { return contigs[e >> 1].name + ((e & 1) ? ":R" : ":L"); }
    int length(int e) const { return static_cast<int>(contigs[e >> 1].seq.size()); }
    string leave(int e, int n) const;                         // the last n bases before the end, read outwards
    string enter(int e, int n) const { return rc(leave(e, n)); }   // the first n bases behind the end, read inwards
    string oriented(int o) const { return (o & 1) ? rc(segments[o >> 1].seq) : segments[o >> 1].seq; }
    bool isContig(const Hit& h) const { return h.target < static_cast<int>(contigs.size()); }
    const Hit* hit(const Fragment& f, int mate) const { return hits.data() + f.hit0 + (mate ? f.n[0] : 0); }
    int onContigs(const Fragment& f, int mate) const;         // how many of a mate's hits lie on contigs (they stand first)
    // Where the contig stops in the graph: the oriented segment that leaves through this end, and how many of its bases lie beyond the
    // contig's last base (negative: the contig goes on for so many bases that the graph does not have). seg -1: no word of the graph.
    struct Exit { int seg = -1; int beyond = 0; };
    Exit exit(int e) const;
    void indexEnds();                // makes atEnd
};

// ---- the answer -----------------------------------------------------------------------------------------------------------------------
struct Decision {
    enum Kind : int { Open = 0, Join = 1, Link = 2 };
    Kind kind = Open;
    int a = -1, b = -1;              // ends; b = -1 when open
    int trimA = 0, trimB = 0;
    string text;
    string guess;                    // the text with the better letter instead of N (empty: the same as text)
    bool offReads = false;           // the text was read off the reads that stand at the two ends: no way through the graph has it
    double p = 0;                    // probability that all of it is right
    double way = -1, letter = -1;    // TESSERACT_WHOLE_WAY: that a strain walks the whole way through the shared piece that the join closes; that the letters between two such pieces are its own. -1: not asked
    double length = 0, spread = 0;   // link: estimated bases between the two ends (negative: overlap) and its standard deviation
    string why;
    bool walked = false;             // a way through the graph: `walk`, the oriented segments strictly between the two that the contigs stop in
    vector<int> walk;
    vector<int> open;                // TESSERACT_WHOLE_WAY: the join is not claimed, but its text is: it is written, and then the contig is opened before these letters of `text` (its length: behind the last)
};
struct Answer {
    vector<Decision> d;
    void open(int e, const string& why = "");
    void link(int a, int b, double length, double spread, double p, const string& why = "");
};
int between(const Decision& x);      // bases between the two untrimmed ends

// The text for a way through the graph from end a to end b: `walk` = the oriented segments strictly between the two that the contigs stop
// in (may be empty when they are linked). False: a link is missing, or an end has no place in the graph.
bool byWalk(const State& s, int a, int b, const vector<int>& walk, Decision& x);

// ---- making the state ----------------------------------------------------------------------------------------------------------------
using oneplace::Graph;
using oneplace::Pair;
using oneplace::PairSource;

// What the state is made for. The end solver asks with the default and sees what it always saw; the second layer (second_layer.h) sets both.
struct Learning {
    // The library is learned from the longest contigs that hold half of all bases, however short they are. A long molecule fits into fewer places
    // of a short contig than a short molecule does: every length is counted by the places it had. Default: contigs of 20,000 bases on only, far
    // from their ends.
    bool shortContigs = false;
    // Pairs are numbered by what they say and not by their place in the files, so that the order of the reads does not matter.
    bool ownNumbers = false;
};

// `open` starts the reading of all pairs from the beginning; it is called twice and must give the same pairs both times. Throws what
// `open` and its sources throw, and std::bad_alloc.
State makeState(const vector<string>& contigs, const vector<char>& closed, const Graph& graph,
                const std::function<PairSource()>& open, int threads, const Learning& way = Learning());

}  // namespace endstate
}  // namespace ts
