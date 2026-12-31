#include "thin_places.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <mutex>
#include <tuple>

#include "envflags.h"
#include "kmer.h"
#include "reads_place.h"
#include "second_layer_parallel.h"
#include "steady_sort.h"
#include "word_places.h"

namespace ts {
namespace thinplaces {

using certainty::kWrongCost;
using certainty::Read;
using Spot = certainty::Place;

namespace {

constexpr double kMost = 1.0 / (1.0 + kWrongCost);      // a place, or a base, that is wrong more often than this is not kept
constexpr double kLongestRepeat = 16384;                // dropout_single.h
constexpr size_t kLeastCopy = 30;                       // what Placer finds: a stretch this long is not in a genome by chance

// Bases that one given place of an assembly of this size shows by chance less than once in kWrongCost.
int leastReach(double bases) { return static_cast<int>(std::ceil(std::log(2.0 * std::max(1.0, bases) * kWrongCost) / std::log(4.0))); }

struct Fragment {                                       // a molecule on a record; reads [from, aTo) and [bFrom, to), or one read: aTo = to
    uint32_t record = 0;
    int32_t from = 0, aTo = 0, bFrom = 0, to = 0;
    bool wholeFrom = false, wholeTo = false;            // it matches up to the end of the read (or of the record), no letter speaks against it
    auto key() const { return std::tie(record, from, to, aTo, bFrom); }
    bool operator<(const Fragment& o) const { return key() != o.key() ? key() < o.key() : std::tie(wholeFrom, wholeTo) > std::tie(o.wholeFrom, o.wholeTo); }
    bool operator==(const Fragment& o) const { return key() == o.key(); }
    bool reads(int32_t at) const { return (from < at && at < aTo) || (bFrom < at && at < to); }
};
struct Lost {                                           // a read whose mate is elsewhere
    uint32_t record = 0;
    int32_t outer = 0;                                  // its outer end: where the molecule begins
    bool right = false;                                 // it points to higher positions
    uint32_t mateRecord = 0;
    int32_t mateOuter = 0;
    bool mateRight = false;
    auto key() const { return std::tie(record, outer, right, mateRecord, mateOuter, mateRight); }
    bool operator<(const Lost& o) const { return key() < o.key(); }
    bool operator==(const Lost& o) const { return key() == o.key(); }
};

// The items of all parts by record, sorted, equal ones once: those of record r are first[r] .. first[r + 1].
template <class Item>
std::vector<Item> byRecord(std::vector<std::vector<Item>> parts, size_t records, int threads, std::vector<size_t>& first) {
    std::vector<size_t> at(records + 1, 0);
    for (const auto& part : parts) for (const Item& x : part) ++at[x.record + 1];
    for (size_t r = 0; r < records; ++r) at[r + 1] += at[r];
    std::vector<Item> all(at.back());
    std::vector<size_t> end(at.begin(), at.end() - 1);
    for (auto& part : parts) { for (const Item& x : part) all[end[x.record]++] = x; std::vector<Item>().swap(part); }
    const auto place = [&](size_t i) { return all.begin() + static_cast<long>(i); };
    secondlayer::parallel(records, threads, [&](size_t r) {
        ::steady::sort(place(at[r]), place(end[r]));
        end[r] = static_cast<size_t>(std::unique(place(at[r]), place(end[r])) - all.begin());
    });
    first.assign(records + 1, 0);
    for (size_t r = 0; r < records; ++r) {
        std::copy(place(at[r]), place(end[r]), place(first[r]));
        first[r + 1] = first[r] + (end[r] - at[r]);
    }
    all.resize(first.back());
    return all;
}

// fn(place of its first base, word) for every word of kLeastCopy bases: the smaller one of the word and its reverse complement.
template <class Fn>
void eachWord(const std::string& s, Fn fn) {
    constexpr int k = static_cast<int>(kLeastCopy);
    constexpr uint64_t mask = (uint64_t{1} << (2 * k)) - 1;
    uint64_t f = 0, r = 0;
    int run = 0;
    for (size_t p = 0; p < s.size(); ++p) {
        const int c = baseCode(s[p]);
        if (c < 0) { run = 0; continue; }
        f = (f << 2 | static_cast<uint64_t>(c)) & mask;
        r = r >> 2 | static_cast<uint64_t>(3 - c) << (2 * (k - 1));
        if (++run >= k) fn(p + 1 - static_cast<size_t>(k), std::min(f, r));
    }
}

struct Seen { uint64_t word; bool operator<(const Seen&) const { return false; } };

// Share of the words of n bases that stand more than once in the records, on either strand.
double standTwice(const std::vector<std::string>& records, int n, int threads) {
    constexpr uint64_t kBase = 0x9E3779B97F4A7C15ULL;
    uint64_t top = 1;
    for (int i = 1; i < n; ++i) top *= kBase;
    size_t bases = 0;
    for (const std::string& s : records) bases += s.size();
    WordTable<Seen> words;
    words.make(records.size(), bases, threads, [&](size_t record, const auto& take) {
        const std::string& s = records[record];
        // Polynomial hashes of a word and of its reverse complement; the inverse of kBase takes the low end off.
        uint64_t inverse = kBase;
        for (int i = 0; i < 6; ++i) inverse *= 2 - kBase * inverse;
        uint64_t f = 0, r = 0;
        int run = 0;
        for (size_t p = 0; p < s.size(); ++p) {
            const int c = baseCode(s[p]);
            if (c < 0) { run = 0; f = r = 0; continue; }
            if (run >= n) {
                const uint64_t old = static_cast<uint64_t>(baseCode(s[p - static_cast<size_t>(n)]));
                f -= (old + 1) * top;
                r = (r - (4 - old)) * inverse;
            }
            f = f * kBase + static_cast<uint64_t>(c) + 1;
            uint64_t place = 1;
            if (run >= n) place = top;
            else for (int i = 0; i < run; ++i) place *= kBase;
            r += static_cast<uint64_t>(4 - c) * place;
            if (++run >= n) take(Seen{std::min(f, r)});
        }
    });
    if (words.size() == 0) return 0;
    size_t twice = 0;
    for (const Seen* i = words.begin(); i != words.end();) {
        const Seen* e = i;
        while (e != words.end() && e->word == i->word) ++e;
        if (e - i > 1) twice += static_cast<size_t>(e - i);
        i = e;
    }
    return static_cast<double>(twice) / static_cast<double>(words.size());
}

}  // namespace

int mode() { return static_cast<int>(env::integer("TESSERACT_THIN_PLACES", 0)); }

Lengths lengthsOf(std::vector<int> inserts) {
    Lengths out;
    if (inserts.empty()) return out;
    ::steady::sort(inserts.begin(), inserts.end());
    const size_t cut = static_cast<size_t>(static_cast<double>(inserts.size()) / (2.0 * kWrongCost));
    out.low = inserts[cut];
    out.high = inserts[inserts.size() - 1 - cut];
    std::vector<double> n(static_cast<size_t>(out.high) + 2, 0);
    double all = 0;
    for (int i : inserts) if (i >= out.low && i <= out.high) { ++n[static_cast<size_t>(i)]; ++all; }
    out.tail.assign(n.size(), 0);
    double sum = 0;
    for (size_t x = n.size(); x-- > 0;) { sum += n[x]; out.tail[x] = sum / all; }
    return out;
}

Odds awayWeight(const Away& a, double shared, const Lengths& lengths, double stray) {
    // As written: a stray, or a fragment that leaves the record at its end. Where the mate then stands says nothing: an open end may
    // lie in a repeat, whose copies go on in many places.
    const double leaves = lengths.atLeast(a.room);
    // Wrong: the mate is not here whenever the fragment goes on behind what the copies share.
    const double gone = a.before ? lengths.atLeast(a.distance + shared) : lengths.atLeast(a.distance);
    // A read that stands in the shared bases and looks back comes from either copy, whether the place is right or wrong.
    if (!a.before && a.distance <= shared) {
        const double w = std::log((stray + 0.5 * gone) / (stray + leaves));
        return {w, std::max(0.0, w)};
    }
    return {std::log((stray + gone) / (stray + leaves)), 0.0};
}

Verdict weigh(const std::vector<Across>& across, const std::vector<Away>& away, const Lengths& lengths, double stray, double chimera,
              double chimeras, const std::vector<std::pair<int, double>>& twice) {
    Verdict best;
    // That a second molecule is glued at the same two places: no two of the chimeras seen share theirs.
    const double again = std::log1p(chimeras);
    const double readCost = -std::log(chimera) + again, pairCost = -std::log(stray) + again;
    // Share of the places whose copies agree over n bases or more: counted up to half a read, beyond that even on a scale of
    // logarithms up to the longest repeat (an rRNA operon, a composite transposon).
    auto atLeast = [&](double n) {
        if (twice.empty()) return 0.0;
        if (n <= twice.front().first) return twice.front().second;
        size_t i = 1;
        while (i < twice.size() && twice[i].first < n) ++i;
        if (i < twice.size()) return twice[i - 1].second + (twice[i].second - twice[i - 1].second) * (n - twice[i - 1].first) / (twice[i].first - twice[i - 1].first);
        const double last = twice.back().first;
        return twice.back().second * std::max(0.0, std::log(kLongestRepeat / n) / std::log(kLongestRepeat / last));
    };
    // What the evidence depends on changes at the reaches of the molecules, and slowly between them.
    std::vector<int> depths;
    for (const Across& x : across) depths.push_back(x.reach);
    if (!twice.empty()) for (double n = twice.front().first; n < 2.0 * lengths.high; n *= 1.25) depths.push_back(static_cast<int>(n));
    ::steady::sort(depths.begin(), depths.end());
    depths.erase(std::unique(depths.begin(), depths.end()), depths.end());
    depths.insert(depths.begin(), 0);
    double total = 0, most = -1, right = 1.0 - atLeast(0);
    for (size_t i = 0; i < depths.size(); ++i) {
        const int d = depths[i];
        const double mass = d == 0 ? 1.0 - atLeast(0) : atLeast(d) - (i + 1 < depths.size() ? atLeast(depths[i + 1]) : 0.0);
        if (!(mass > 0)) continue;
        double sum = std::log(mass), as = sum;          // wrong; right, but the bases behind the place stand elsewhere too
        for (const Away& a : away) { const Odds o = awayWeight(a, d, lengths, stray); sum += o.wrong; as += o.rightShared; }
        double made = 0;                                // the molecule that made the join is the reason why the place is asked
        for (const Across& x : across) {
            if (d > 0 && x.reach <= d) { sum -= std::log(2.0); as -= std::log(2.0); continue; }     // it ends in the shared bases: as often from the other copy
            const double cost = std::min(x.read ? readCost : pairCost, x.bases * std::log(4.0));       // or its few bases there agree by chance
            if (d == 0 && x.read) made = std::max(made, cost);
            sum -= cost;
        }
        sum += made;
        const double here = std::exp(std::min(300.0, sum));
        total += here;
        if (d > 0) right += std::exp(std::min(300.0, as));
        if (here > most) { most = here; best.shared = static_cast<size_t>(d); }
    }
    best.logOdds = std::log(std::max(total, 1e-300)) - std::log(right);
    return best;
}

Span outermost(const std::string& record, Span x, const std::vector<Span>& blank) {
    const auto open = [&](size_t at) {
        return baseCode(record[at]) < 0 || std::any_of(blank.begin(), blank.end(), [&](const Span& b) { return at >= b.from && at < b.to; });
    };
    while (x.from < x.to && open(x.from)) ++x.from;
    while (x.from < x.to && open(x.to - 1)) --x.to;
    return x;
}

namespace {
namespace {
// Which of `words` (sorted, each once: the smaller one of a word of kLeastCopy bases and its reverse complement) stand in a segment.
std::vector<uint8_t> inGraph(const std::vector<uint64_t>& words, const std::vector<const std::string*>& graph, int threads) {
    std::vector<uint8_t> found(words.size(), 0);
    if (words.empty()) return found;
    constexpr int kBits = 22;                                 // most words of the graph are none of these: one look at a table of bits says so
    const auto slot = [](uint64_t w) { return (w * 0x9E3779B97F4A7C15ULL) >> (64 - kBits); };
    std::vector<uint64_t> maybe(size_t{1} << (kBits - 6), 0);
    for (const uint64_t w : words) maybe[slot(w) >> 6] |= uint64_t{1} << (slot(w) & 63);
    std::vector<std::vector<size_t>> hits(graph.size());
    secondlayer::parallel(graph.size(), threads, [&](size_t i) {
        eachWord(*graph[i], [&](size_t, uint64_t w) {
            if (!(maybe[slot(w) >> 6] >> (slot(w) & 63) & 1)) return;
            const auto at = std::lower_bound(words.begin(), words.end(), w);
            if (at != words.end() && *at == w) hits[i].push_back(static_cast<size_t>(at - words.begin()));
        });
    });
    for (const auto& h : hits) for (const size_t i : h) found[i] = 1;
    return found;
}
}  // namespace
}  // namespace

Result run(const std::vector<std::string>& records, const std::vector<certainty::Library>& libraries, int threads, size_t minLength, Stats& st, certainty::Judgement* judged,
           const std::vector<const std::string*>* graph) {
    const auto began = std::chrono::steady_clock::now();
    readsplace::again(libraries, memplan::Work::Thin, "the thin places");
    Result out;
    out.keep.resize(records.size());
    out.blank.resize(records.size());
    out.alone.assign(records.size(), 0);
    for (size_t r = 0; r < records.size(); ++r) out.keep[r].push_back({0, records[r].size()});
    auto stop = [&](const char* why) {
        st.idle = why;
        st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
        return out;
    };
    double bases = 0;
    for (const std::string& r : records) bases += static_cast<double>(r.size());
    if (bases <= 0 || bases > UINT32_MAX || libraries.empty()) return stop("no-input");
    threads = std::max(1, threads);
    const certainty::Placer placer(records, threads);
    const int least = leastReach(bases);

    // ---- 1. every pair on the records ----------------------------------------------------------------
    auto facing = [](const Spot& a, int lenA, const Spot& b, int lenB) {      // fragment length, 0 when they do not face each other
        if (a.record != b.record || a.reverse == b.reverse) return 0;
        return std::max(0, a.reverse ? a.start + lenA - b.start : b.start + lenB - a.start); };
    std::vector<int> inserts;
    std::mutex guard;
    std::vector<std::vector<int>> found(static_cast<size_t>(threads));
    if (!certainty::eachPair(libraries, threads, 0, [&](size_t, const Read& a, const Read& b, int t) {
            std::vector<Spot> x, y;
            placer.places(a, x);
            if (x.size() != 1) return;
            placer.places(b, y);
            if (y.size() != 1) return;
            if (const int n = facing(x[0], static_cast<int>(a.seq.size()), y[0], static_cast<int>(b.seq.size())); n > 0) found[static_cast<size_t>(t)].push_back(n);
        })) return stop("reads-not-readable");
    for (auto& f : found) { inserts.insert(inserts.end(), f.begin(), f.end()); f.clear(); }
    const Lengths lengths = lengthsOf(std::move(inserts));
    if (lengths.high <= 0) return stop("no-pairs");
    st.insertLow = lengths.low;
    st.insertHigh = lengths.high;

    struct Mine { std::vector<Fragment> fragments; std::vector<Lost> lost; size_t reads = 0, placed = 0, chimeric = 0, inside = 0, stray = 0; double length = 0; };
    std::vector<Mine> parts(static_cast<size_t>(threads));
    if (!certainty::eachPair(libraries, threads, 0, [&](size_t, const Read& a, const Read& b, int t) {
            Mine& me = parts[static_cast<size_t>(t)];
            const Read* read[2] = {&a, &b};
            const int len[2] = {static_cast<int>(a.seq.size()), static_cast<int>(b.seq.size())};
            std::vector<Spot> at[2];
            for (int m = 0; m < 2; ++m) { if (len[m] == 0) continue; ++me.reads; me.length += len[m]; placer.places(*read[m], at[m]); }
            for (int m = 0; m < 2; ++m) {
                if (at[m].size() < 2 || at[1 - m].size() != 1) continue;
                size_t fits = 0, which = 0;
                for (size_t j = 0; j < at[m].size(); ++j) if (const int d = facing(at[m][j], len[m], at[1 - m][0], len[1 - m]); d >= lengths.low && d <= lengths.high) { ++fits; which = j; }
                if (fits == 1) { at[m][0] = at[m][which]; at[m].resize(1); }
            }
            const bool on[2] = {at[0].size() == 1, at[1].size() == 1};
            for (int m = 0; m < 2; ++m) {
                if (!on[m]) continue;
                ++me.placed;
                // What is left over of the read, on its own: a place elsewhere makes the molecule a chimera (or shows one that is written).
                const Spot& p = at[m][0];
                const int head = p.lo, back = len[m] - p.hi;
                if (std::max(head, back) < static_cast<int>(kLeastCopy)) continue;
                Read rest;
                const int from = head >= back ? 0 : p.hi, n = std::max(head, back);
                const size_t raw = static_cast<size_t>(p.reverse ? len[m] - from - n : from);
                rest.seq = read[m]->seq.substr(raw, static_cast<size_t>(n));
                if (!read[m]->qual.empty()) rest.qual = read[m]->qual.substr(raw, static_cast<size_t>(n));
                std::vector<Spot> other;
                placer.places(rest, other);
                if (other.size() == 1 && other[0].score >= static_cast<int>(kLeastCopy)) ++me.chimeric;
            }
            auto spanOf = [&](int m, int32_t& from, int32_t& to) { const Spot& p = at[m][0]; from = p.start + p.lo; to = p.start + p.hi; };
            auto endsAt = [&](uint32_t record, int64_t x) { return x < 0 || x >= static_cast<int64_t>(records[record].size()) || baseCode(records[record][static_cast<size_t>(x)]) < 0; };
            auto wholeFrom = [&](int m) { const Spot& p = at[m][0]; return p.lo == 0 || endsAt(p.record, static_cast<int64_t>(p.start) + p.lo - 1); };
            auto wholeTo = [&](int m) { const Spot& p = at[m][0]; return p.hi == len[m] || endsAt(p.record, static_cast<int64_t>(p.start) + p.hi); };
            auto single = [&](int m) { Fragment f; f.record = at[m][0].record; spanOf(m, f.from, f.to); f.aTo = f.to; f.bFrom = f.to; f.wholeFrom = wholeFrom(m); f.wholeTo = wholeTo(m); me.fragments.push_back(f); };
            if (!on[0] || !on[1]) { if (on[0]) single(0); if (on[1]) single(1); return; }
            const int n = facing(at[0][0], len[0], at[1][0], len[1]);
            const bool fits = n >= lengths.low && n <= lengths.high;
            auto roomOf = [&](int m) { const Spot& p = at[m][0]; const int64_t size = static_cast<int64_t>(records[p.record].size());
                return p.reverse ? static_cast<int64_t>(p.start) + len[m] : size - p.start; };
            for (int m = 0; m < 2; ++m) if (roomOf(m) > lengths.high) { ++me.inside; me.stray += !fits && !(n > 0 && n <= 2 * lengths.high); }
            if (fits) {
                Fragment f;
                f.record = at[0][0].record;
                const int l = at[0][0].reverse ? 1 : 0;
                spanOf(l, f.from, f.aTo);
                spanOf(1 - l, f.bFrom, f.to);
                f.wholeFrom = wholeFrom(l);
                f.wholeTo = wholeTo(f.aTo > f.to ? l : 1 - l);
                f.to = std::max(f.to, f.aTo);
                me.fragments.push_back(f);
                return;
            }
            single(0);
            single(1);
            if (n > 0 && n <= 2 * lengths.high) return;          // facing, of an unusual length: says nothing clear
            for (int m = 0; m < 2; ++m) {
                const Spot& p = at[m][0];
                const Spot& q = at[1 - m][0];
                Lost l;
                l.record = p.record; l.right = !p.reverse; l.outer = p.reverse ? p.start + len[m] : p.start;
                l.mateRecord = q.record; l.mateRight = !q.reverse; l.mateOuter = q.reverse ? q.start + len[1 - m] : q.start;
                me.lost.push_back(l);
            }
        })) return stop("reads-not-readable");
    double readBases = 0;
    std::vector<std::vector<Fragment>> fragmentParts;
    std::vector<std::vector<Lost>> lostParts;
    for (Mine& m : parts) {
        fragmentParts.push_back(std::move(m.fragments));
        lostParts.push_back(std::move(m.lost));
        st.reads += m.reads; st.placed += m.placed; st.chimeric += m.chimeric; st.pairsInside += m.inside; st.stray += m.stray; readBases += m.length;
        m = Mine();
    }
    std::vector<size_t> firstFragment, firstLost;
    const std::vector<Fragment> fragments = byRecord(std::move(fragmentParts), records.size(), threads, firstFragment);      // copies of one molecule are one
    const std::vector<Lost> lost = byRecord(std::move(lostParts), records.size(), threads, firstLost);
    if (st.pairsInside == 0) return stop("no-room-for-a-fragment");
    st.strayRate = (static_cast<double>(st.stray) + 0.5) / (static_cast<double>(st.pairsInside) + 1.0);
    st.chimeraRate = (static_cast<double>(st.chimeric) + 0.5) / (static_cast<double>(st.placed) + 1.0);
    std::vector<std::pair<int, double>> twice;
    for (int n = least; n <= std::max(least, static_cast<int>(readBases / std::max<size_t>(1, st.reads) / 2)); n += std::max(8, n / 2))
        twice.push_back({n, twice.empty() ? standTwice(records, n, threads) : std::min(twice.back().second, standTwice(records, n, threads))});

    // ---- 2. every place that a lost mate asks about --------------------------------------------------
    // The odds at `at` when the record ends at [from, to).
    struct Asked { std::vector<Across> across, mirrored; std::vector<Away> away, awayMirrored; };      // one for each thread
    auto ask = [&](Asked& mine, size_t r, int32_t from, int32_t to, int32_t at, int& molecules, int& reading) {
        auto& [across, mirrored, away, awayMirrored] = mine;
        across.clear(); mirrored.clear(); away.clear(); awayMirrored.clear();
        molecules = reading = 0;
        const auto fb = fragments.begin() + static_cast<long>(firstFragment[r]), fe = fragments.begin() + static_cast<long>(firstFragment[r + 1]);
        Fragment key; key.record = static_cast<uint32_t>(r); key.from = at - std::max(lengths.high, 1000);
        for (auto f = std::lower_bound(fb, fe, key); f != fe && f->from < at; ++f) {
            if (f->to <= at) continue;
            const bool reads = f->reads(at);
            const int before = at - f->from, behind = f->to - at;
            // Fewer bases on one side say less, but where every read goes on to its end they add up: at the end of a record all do.
            if ((before < least && !f->wholeFrom) || (behind < least && !f->wholeTo)) continue;
            reading += (f->from <= at - least && at + least <= f->aTo) || (f->bFrom <= at - least && at + least <= f->to);
            ++molecules;
            across.push_back({behind, reads, std::min(before, behind)});
            mirrored.push_back({before, reads, std::min(before, behind)});
        }
        const auto lb = lost.begin() + static_cast<long>(firstLost[r]), le = lost.begin() + static_cast<long>(firstLost[r + 1]);
        Lost low; low.record = static_cast<uint32_t>(r); low.outer = at - lengths.high;
        for (auto l = std::lower_bound(lb, le, low); l != le && l->outer <= at + lengths.high; ++l) {
            if (l->outer < from || l->outer > to) continue;
            const int distance = l->right ? at - l->outer : l->outer - at;
            if (distance < least) continue;
            Away a;
            a.distance = distance;
            a.room = l->right ? to - l->outer : l->outer - from;
            a.before = l->right;
            away.push_back(a);
            a.before = !a.before;
            awayMirrored.push_back(a);
        }
        // Two molecules read through it: any flow writes this place, and the resolver had its reasons. Only single ones are asked here.
        if (away.empty() || reading > 1) return Verdict{-1e9, 0};
        const Verdict v = weigh(across, away, lengths, st.strayRate, st.chimeraRate, static_cast<double>(st.chimeric), twice);
        const Verdict w = weigh(mirrored, awayMirrored, lengths, st.strayRate, st.chimeraRate, static_cast<double>(st.chimeric), twice);
        return v.logOdds >= w.logOdds ? v : w;
    };
    // Every position within a fragment's length of a lost mate, where bases stand on both sides.
    auto positions = [&](size_t r, int32_t from, int32_t to, const auto& fn) {
        int32_t next = from + 1;
        std::vector<std::pair<int32_t, int32_t>> spans;
        for (size_t i = firstLost[r]; i < firstLost[r + 1]; ++i) {
            const Lost& l = lost[i];
            if (l.right) spans.push_back({l.outer + least, l.outer + lengths.high}); else spans.push_back({l.outer - lengths.high, l.outer - least});
        }
        ::steady::sort(spans.begin(), spans.end());
        for (const auto& s : spans) for (next = std::max(next, s.first); next <= std::min(s.second, to - 1); ++next)
            if (baseCode(records[r][static_cast<size_t>(next)]) >= 0 && baseCode(records[r][static_cast<size_t>(next) - 1]) >= 0) fn(next);
    };
    const int32_t window = std::max(1, static_cast<int32_t>(std::lower_bound(lengths.tail.begin(), lengths.tail.end(), 0.5, [](double a, double b) { return a > b; }) - lengths.tail.begin()));   // the median fragment
    {
        std::vector<double> odds;
        std::vector<std::vector<double>> oddsOf(records.size());
        secondlayer::parallel(records.size(), threads, [&](size_t r) {
            Asked mine;
            std::vector<double> mean(records[r].size() / static_cast<size_t>(window) + 1, 0.0);
            positions(r, 0, static_cast<int32_t>(records[r].size()), [&](int32_t at) {
                int m = 0, n = 0;
                mean[static_cast<size_t>(at / window)] += std::exp(std::min(200.0, ask(mine, r, 0, static_cast<int32_t>(records[r].size()), at, m, n).logOdds)) / window;
            });
            // Places of single molecules without a lost mate: nothing speaks against them, and they are part of the count.
            std::vector<uint8_t> two(records[r].size() + 1, 0);
            for (size_t i = firstFragment[r]; i < firstFragment[r + 1]; ++i) {
                const Fragment& f = fragments[i];
                const auto pass = [&](int32_t from, int32_t to) { for (int32_t x = from + least; x + least <= to; ++x) if (x > 0 && x < static_cast<int32_t>(two.size())) two[static_cast<size_t>(x)] = static_cast<uint8_t>(std::min(2, two[static_cast<size_t>(x)] + 1)); };
                if (f.bFrom < f.aTo) pass(f.from, f.to); else { pass(f.from, f.aTo); pass(f.bFrom, f.to); }
            }
            for (size_t w = 0; w < mean.size(); ++w) {
                bool thin = false;
                for (size_t x = std::max<size_t>(static_cast<size_t>(least), w * static_cast<size_t>(window)); x < std::min(records[r].size() - std::min(records[r].size(), static_cast<size_t>(least)), (w + 1) * static_cast<size_t>(window)) && !thin; ++x)
                    thin = two[x] < 2 && baseCode(records[r][x]) >= 0;
                if (thin) oddsOf[r].push_back(mean[w]);
            }
        });
        for (const auto& o : oddsOf) odds.insert(odds.end(), o.begin(), o.end());
        st.windows = odds.size();
        st.share = certainty::learnShare(odds);
    }
    const double prior = std::log(st.share / (1.0 - st.share));
    std::vector<std::vector<size_t>> cuts(records.size());
    std::vector<std::vector<Place>> placesOf(records.size());
    secondlayer::parallel(records.size(), threads, [&](size_t r) {
        Asked mine;
        std::vector<Span> open{{0, records[r].size()}};
        while (!open.empty()) {
            const Span s = open.back();
            open.pop_back();
            Place best;
            double top = -1e300;
            int fewest = 0;
            std::vector<size_t> same;
            std::vector<std::pair<int32_t, double>> curve;
            const int32_t from = static_cast<int32_t>(s.from), to = static_cast<int32_t>(s.to);
            positions(r, from, to, [&](int32_t at) {
                int m = 0, n = 0;
                const Verdict v = ask(mine, r, from, to, at, m, n);
                curve.push_back({at, v.logOdds});
                if (v.logOdds < top - 1e-9 || (v.logOdds < top + 1e-9 && n > fewest)) return;
                if (v.logOdds > top + 1e-9 || n < fewest) same.clear();
                top = std::max(top, v.logOdds);
                fewest = n;
                same.push_back(static_cast<size_t>(at));
                best.logOdds = v.logOdds; best.shared = v.shared; best.across = m; best.away = static_cast<int>(mine.away.size());
            });
            if (same.empty()) continue;
            // The odds of a break somewhere in the stretch of one window around it.
            const int32_t middle = static_cast<int32_t>(same[same.size() / 2]);
            double mean = 0;
            for (const auto& [at, x] : curve) if (std::abs(at - middle) * 2 <= window) mean += std::exp(std::min(200.0, x)) / window;
            const double posterior = 1.0 / (1.0 + std::exp(-prior) / std::max(mean, 1e-300));
            // The share says how often places are wrong here; where a sample has few such places it is a guess, and a share over
            // 1 / (1 + kWrongCost) would cut every one of them unasked. The pairs of the place itself must speak against it, as
            // clearly as they must speak for a join.
            if (posterior <= kMost || best.logOdds < std::log(kWrongCost)) continue;
            best.record = r;
            best.at = same[same.size() / 2];
            best.wrong = posterior;
            placesOf[r].push_back(best);
            cuts[r].push_back(best.at);
            open.push_back({s.from, best.at});
            open.push_back({best.at, s.to});
        }
        ::steady::sort(cuts[r].begin(), cuts[r].end());
    });
    for (const auto& p : placesOf) out.places.insert(out.places.end(), p.begin(), p.end());
    st.cuts = out.places.size();

    // ---- 3. the ends ---------------------------------------------------------------------------------
    std::vector<certainty::Site> sites;
    std::vector<std::vector<float>> wrong;
    if (judged && judged->made) { sites.swap(judged->sites); wrong.swap(judged->wrong); }
    else certainty::run(records, libraries, threads, 2, sites, &wrong, &placer);
    const bool letters = wrong.size() == records.size();
    auto molecules = [&](size_t r, int32_t at, size_t most) {      // whose reads run through `at`, counted up to `most`
        size_t n = 0;
        Fragment key; key.record = static_cast<uint32_t>(r); key.from = at - std::max(lengths.high, 1000);
        for (auto f = std::lower_bound(fragments.begin() + static_cast<long>(firstFragment[r]), fragments.begin() + static_cast<long>(firstFragment[r + 1]), key);
             f != fragments.begin() + static_cast<long>(firstFragment[r + 1]) && f->from < at && n < most; ++f) n += f->reads(at);
        return n; };
    // The letters beside a cut that only molecules through the cut show, or none: [from, at) and [at, to). Of these the letters go, from the cut
    // outward, whose word up to there stands in no segment.
    struct Beside { uint32_t record; int32_t from, at, to; size_t goLeft = 0, goRight = 0; };
    std::vector<Beside> beside;
    std::vector<std::vector<std::array<size_t, 2>>> gone(graph ? records.size() : 0);         // of every cut of a record: letters on its left, on its right
    if (graph) {
        for (size_t r = 0; r < records.size(); ++r) {
            gone[r].assign(cuts[r].size(), {0, 0});
            for (const size_t c : cuts[r]) beside.push_back({static_cast<uint32_t>(r), 0, static_cast<int32_t>(c), 0});
        }
        std::vector<std::vector<uint64_t>> left(beside.size()), right(beside.size());         // the words, from the cut outward
        secondlayer::parallel(beside.size(), threads, [&](size_t i) {
            Beside& b = beside[i];
            const std::string& s = records[b.record];
            const auto& all = cuts[b.record];
            const auto here = std::lower_bound(all.begin(), all.end(), static_cast<size_t>(b.at));
            const int32_t first = here == all.begin() ? 0 : static_cast<int32_t>(*(here - 1)), last = here + 1 == all.end() ? static_cast<int32_t>(s.size()) : static_cast<int32_t>(*(here + 1));
            auto shown = [&](int32_t x) {                      // by a read that does not run through the cut
                Fragment key; key.record = b.record; key.from = x - std::max(lengths.high, 1000);
                for (auto f = std::lower_bound(fragments.begin() + static_cast<long>(firstFragment[b.record]), fragments.begin() + static_cast<long>(firstFragment[b.record + 1]), key);
                     f != fragments.begin() + static_cast<long>(firstFragment[b.record + 1]) && f->from <= x; ++f)
                    if ((x < f->aTo && !(f->from < b.at && b.at < f->aTo)) || (f->bFrom <= x && x < f->to && !(f->bFrom < b.at && b.at < f->to))) return true;
                return false; };
            for (b.from = b.at; b.from > first && b.at - b.from < lengths.high && baseCode(s[static_cast<size_t>(b.from) - 1]) >= 0 && !shown(b.from - 1);) --b.from;
            for (b.to = b.at; b.to < last && b.to - b.at < lengths.high && baseCode(s[static_cast<size_t>(b.to)]) >= 0 && !shown(b.to);) ++b.to;
            const int32_t k = static_cast<int32_t>(kLeastCopy);
            // The word that ends with a letter of the left side, that begins with one of the right side; none where the record has no room for it.
            const int32_t a = std::max(first, b.from - k + 1), z = std::min(last, b.to + k - 1);
            if (b.from < b.at) { left[i].assign(static_cast<size_t>(b.at - b.from), 0); eachWord(s.substr(static_cast<size_t>(a), static_cast<size_t>(b.at - a)), [&](size_t p, uint64_t w) {
                const int32_t x = a + static_cast<int32_t>(p) + k - 1; if (x >= b.from) left[i][static_cast<size_t>(b.at - 1 - x)] = w + 1; }); }
            if (b.at < b.to) { right[i].assign(static_cast<size_t>(b.to - b.at), 0); eachWord(s.substr(static_cast<size_t>(b.at), static_cast<size_t>(z - b.at)), [&](size_t p, uint64_t w) {
                if (p < right[i].size()) right[i][p] = w + 1; }); }
        });
        std::vector<uint64_t> words;
        for (const auto* side : {&left, &right}) for (const auto& list : *side) for (const uint64_t w : list) if (w) words.push_back(w - 1);
        ::steady::sort(words.begin(), words.end());
        words.erase(std::unique(words.begin(), words.end()), words.end());
        const std::vector<uint8_t> held = inGraph(words, *graph, threads);
        auto strange = [&](const std::vector<uint64_t>& list) {
            size_t n = 0;
            while (n < list.size() && list[n] && !held[static_cast<size_t>(std::lower_bound(words.begin(), words.end(), list[n] - 1) - words.begin())]) ++n;
            return n; };
        for (size_t i = 0; i < beside.size(); ++i) {
            const auto& all = cuts[beside[i].record];
            const size_t which = static_cast<size_t>(std::lower_bound(all.begin(), all.end(), static_cast<size_t>(beside[i].at)) - all.begin());
            const std::array<size_t, 2> go{strange(left[i]), strange(right[i])};
            gone[beside[i].record][which] = go;
            for (const size_t n : go) { st.fillEnds += n > 0; st.fillBases += n; }
        }
    }
    std::vector<Stats> ends(records.size());
    secondlayer::parallel(records.size(), threads, [&](size_t r) {
        const std::string& s = records[r];
        Stats& mine = ends[r];
        std::vector<Span> kept;
        size_t begin = 0, next = 0;
        const size_t real = cuts[r].size();                    // the last one is the end of the record
        cuts[r].push_back(s.size());
        for (const size_t at : cuts[r]) {
            const size_t cut = graph && next < real ? at - gone[r][next][0] : at, behind = graph && next < real ? at + gone[r][next][1] : at;
            ++next;
            if (cut <= begin) { begin = behind; continue; }    // the filling was all of it
            // The pieces between gaps; only the outer ends of [begin, cut) move, ends at a gap are blanked.
            Span whole{begin, cut};
            for (size_t p = begin; p < cut;) {
                if (baseCode(s[p]) < 0) { ++p; continue; }
                size_t e = p;
                while (e < cut && baseCode(s[e]) >= 0) ++e;
                size_t a = p, z = e;
                auto uncertain = [&](size_t x) { return letters && kWrongCost * wrong[r][x] > 1.0; };
                auto unknown = [&](size_t x) { return !letters || wrong[r][x] < 0; };
                for (int side = 0; side < 2; ++side) {
                    long sum = 0, lowest = 0;
                    size_t go = 0;
                    for (size_t i = 0; i < z - a && sum <= static_cast<long>(2 * lengths.high); ++i) {
                        const size_t x = side ? z - 1 - i : a + i;
                        sum += unknown(x) ? 0 : uncertain(x) ? -1 : 1;
                        if (sum < lowest) { lowest = sum; go = i + 1; }
                    }
                    if (go) { ++mine.tailEnds; mine.tailBases += go; (side ? z : a) = side ? z - go : a + go; }
                    if (z - a <= 2 * kLeastCopy) break;
                    // The end that one molecule alone shows, and its copies.
                    size_t alone = 0;
                    while (alone + 1 < z - a && molecules(r, static_cast<int32_t>(side ? z - alone - 1 : a + alone + 1), 2) < 2) ++alone;
                    if (alone < kLeastCopy) continue;
                    Read end;
                    const size_t n = std::min(alone, 2 * kLeastCopy);
                    end.seq = side ? s.substr(z - n, n) : s.substr(a, n);
                    std::vector<Spot> spots;
                    placer.places(end, spots);
                    size_t longest = 0;
                    for (const Spot& p2 : spots) {
                        const int64_t here = static_cast<int64_t>(side ? z - n : a);
                        if (p2.record == r && p2.start == here && !p2.reverse) continue;
                        const std::string& o = records[p2.record];
                        // Compare inward from the outermost base: x of the end is o[first + step * x].
                        const bool plus = (side == 0) == !p2.reverse;
                        const int64_t first = plus ? p2.start : static_cast<int64_t>(p2.start) + static_cast<int64_t>(n) - 1;
                        size_t x = 0;
                        for (; x < z - a; ++x) {
                            const int64_t q = plus ? first + static_cast<int64_t>(x) : first - static_cast<int64_t>(x);
                            if (q < 0 || q >= static_cast<int64_t>(o.size())) break;
                            const int c = baseCode(o[static_cast<size_t>(q)]), d = baseCode(s[side ? z - 1 - x : a + x]);
                            if (c < 0 || c != (p2.reverse ? 3 - d : d)) break;
                        }
                        const int64_t parting = plus ? first + static_cast<int64_t>(x) : first - static_cast<int64_t>(x);
                        const int64_t room = plus ? static_cast<int64_t>(o.size()) - parting : parting + 1;   // what the other record has where ours leaves it
                        // A few bases more are what two pieces share by chance where they were glued; a repeat goes on.
                        if (x >= kLeastCopy && x < alone + static_cast<size_t>(least) && room >= least) longest = std::max(longest, std::min(x, alone));
                    }
                    if (longest) { ++mine.copyEnds; mine.copyBases += longest; (side ? z : a) = side ? z - longest : a + longest; }
                }
                if (p == begin) whole.from = a; else if (a > p) out.blank[r].push_back({p, a});
                if (e == cut) whole.to = z; else if (z < e) out.blank[r].push_back({z, e});
                p = e;
            }
            whole = outermost(s, whole, out.blank[r]);        // a piece behind a gap may be gone from end to end, a cut may lie in a gap
            if (whole.to > whole.from) kept.push_back(whole);
            begin = behind;
        }
        if (kept.empty()) out.blank[r].clear();               // nothing would be left: the record stays as it is
        std::vector<Span> large;
        for (const Span& k : kept) if (k.to - k.from >= minLength) large.push_back(k);
        if (large.empty() && !kept.empty()) large.push_back(*std::max_element(kept.begin(), kept.end(), [](const Span& a, const Span& b) { return a.to - a.from < b.to - b.from; }));
        if (!large.empty()) out.keep[r] = large;
        // A record that one molecule made from end to end: nothing says that it belongs to the sample at all (a foreign read, an
        // adapter), and it joins nothing. Records whose reads fit elsewhere too have none placed on them, and stay.
        if (firstFragment[r + 1] - firstFragment[r] == 1) {
            const Fragment& f = fragments[firstFragment[r]];
            size_t bases = 0, shown = 0;
            for (int32_t x = 0; x < static_cast<int32_t>(s.size()); ++x)
                if (baseCode(s[static_cast<size_t>(x)]) >= 0) { ++bases; shown += (f.from <= x && x < f.aTo) || (f.bFrom <= x && x < f.to); }
            if (shown + 2 * static_cast<size_t>(least) >= bases) { out.alone[r] = 1; ++mine.aloneRecords; mine.aloneBases += s.size(); }
        }
    });
    for (const Stats& e : ends) {
        st.tailEnds += e.tailEnds; st.tailBases += e.tailBases; st.copyEnds += e.copyEnds; st.copyBases += e.copyBases;
        st.aloneRecords += e.aloneRecords; st.aloneBases += e.aloneBases;
    }
    st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
    return out;
}

namespace {
std::vector<std::string>& kept() { static std::vector<std::string> words; return words; }
}  // namespace

void remember(const std::vector<std::string>& records, const Result& r) {
    for (const Place& p : r.places) {
        const std::string& s = records[p.record];
        if (p.at < kLeastCopy || p.at + kLeastCopy > s.size()) continue;
        std::string word = s.substr(p.at - kLeastCopy, 2 * kLeastCopy), turned(word.rbegin(), word.rend());
        for (char& c : turned) if (const int b = baseCode(c); b >= 0) c = codeBase(3 - b);
        kept().push_back(std::move(word));
        kept().push_back(std::move(turned));
    }
}

bool contradicted(const std::string& joined) {
    for (const std::string& w : kept())
        for (size_t p = 0; p + w.size() <= joined.size(); ++p) {
            size_t i = 0, same = 0;
            for (; i < w.size(); ++i) {
                if (baseCode(joined[p + i]) < 0 || baseCode(w[i]) < 0) continue;
                if (joined[p + i] != w[i]) break;
                ++same;
            }
            if (i == w.size() && same >= kLeastCopy) return true;
        }
    return false;
}

bool remembers() { return !kept().empty(); }
void forget() { kept().clear(); }

void log(const Stats& s, const Result& r) {
    for (const Place& p : r.places)
        std::fprintf(stderr, "  [thin-place] record=%zu at=%zu wrong=%.4f log_odds=%.1f shared=%zu across=%d away=%d %s\n", p.record, p.at, p.wrong, p.logOdds,
                     p.shared, p.across, p.away, s.mode == 1 ? "cut" : "would-cut");
    std::fprintf(stderr, "[thin-places] mode=%d reads=%zu placed=%zu insert=%d-%d stray=%zu/%zu stray_rate=%.2e chimeric=%zu chimera_rate=%.2e places=%zu wrong_share=%.2e "
                         "cuts=%zu tails=%zu tail_bases=%zu copies=%zu copy_bases=%zu alone=%zu alone_bases=%zu fills=%zu fill_bases=%zu seconds=%.1f%s%s\n",
                 s.mode, s.reads, s.placed, s.insertLow, s.insertHigh, s.stray, s.pairsInside, s.strayRate, s.chimeric, s.chimeraRate, s.windows, s.share, s.cuts,
                 s.tailEnds, s.tailBases, s.copyEnds, s.copyBases, s.aloneRecords, s.aloneBases, s.fillEnds, s.fillBases, s.seconds, s.idle.empty() ? "" : " idle=", s.idle.c_str());
}

}  // namespace thinplaces
}  // namespace ts
