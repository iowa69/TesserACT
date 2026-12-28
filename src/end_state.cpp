// See end_state.h.
#include "end_state.h"
#include "shares.h"
#include "steady_sort.h"
#include "util.h"

#include <array>
#include <cmath>
#include <cstring>
#include <future>

namespace ts {
namespace endstate {

char comp(char c) { return c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N'; }
string rc(const string& s) {
    string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) r[s.size() - 1 - i] = comp(s[i]);
    return r;
}

// ---- the structure ----------------------------------------------------------------------------------------------------------------------

void Reads::add(uint32_t pair, const uint8_t* mate0, int length0, const uint8_t* mate1, int length1, bool bases) {
    if (pair >= slot_.size()) slot_.resize(std::max<size_t>(pair + size_t(1), slot_.size() + slot_.size() / 4), 0);
    entries_.push_back({bases ? data_.size() : kNone, {static_cast<uint16_t>(length0), static_cast<uint16_t>(length1)}});
    slot_[pair] = static_cast<uint32_t>(entries_.size());
    if (!bases) return;
    data_.insert(data_.end(), mate0, mate0 + length0);
    data_.insert(data_.end(), mate1, mate1 + length1);
}

void Reads::reserve(size_t pairs, size_t molecules, size_t bases) {
    slot_.reserve(pairs + pairs / 4 + 1);
    entries_.reserve(molecules);
    data_.reserve(bases);
}

string State::leave(int e, int n) const {
    const string& s = contigs[e >> 1].seq;
    n = std::max(0, std::min(n, static_cast<int>(s.size())));
    return (e & 1) ? s.substr(s.size() - n) : rc(s.substr(0, n));
}

int State::onContigs(const Fragment& f, int mate) const {
    const Hit* h = hit(f, mate);
    int k = 0;
    while (k < f.n[mate] && isContig(h[k])) ++k;
    return k;
}

State::Exit State::exit(int e) const {
    const Contig& c = contigs[e >> 1];
    if (c.tiles.empty()) return {};
    const Tile& t = (e & 1) ? c.tiles.back() : c.tiles.front();
    const int n = static_cast<int>(segments[t.seg >> 1].seq.size());
    return (e & 1) ? Exit{t.seg, t.at + n - static_cast<int>(c.seq.size())} : Exit{t.seg ^ 1, -t.at};
}

void State::indexEnds() {
    atEnd.assign(ends(), {});
    for (uint32_t i = 0; i < fragments.size(); ++i) {
        const Fragment& q = fragments[i];
        for (int k = 0; k < q.n[0] + q.n[1]; ++k) {
            const Hit& h = hits[q.hit0 + k];
            if (!isContig(h)) continue;
            const int n = static_cast<int>(contigs[h.target].seq.size());
            for (const int side : {0, 1}) {
                if (!(side ? h.pos + h.to > n - lib.reach : h.pos + h.from < lib.reach)) continue;
                vector<uint32_t>& v = atEnd[2 * h.target + side];
                if (v.empty() || v.back() != i) v.push_back(i);
            }
        }
    }
}

void Answer::open(int e, const string& why) {
    Decision x;
    x.a = e;
    x.why = why;
    d.push_back(x);
}

void Answer::link(int a, int b, double length, double spread, double p, const string& why) {
    Decision x;
    x.kind = Decision::Link;
    x.a = a;
    x.b = b;
    x.length = length;
    x.spread = spread;
    x.p = p;
    x.why = why;
    d.push_back(x);
}

int between(const Decision& x) {
    return x.kind == Decision::Link ? static_cast<int>(std::lround(x.length)) : static_cast<int>(x.text.size()) - x.trimA - x.trimB;
}

bool byWalk(const State& s, int a, int b, const vector<int>& walk, Decision& x) {
    const State::Exit A = s.exit(a), B = s.exit(b);
    if (A.seg < 0 || B.seg < 0) return false;
    vector<int> w{A.seg};
    w.insert(w.end(), walk.begin(), walk.end());
    w.push_back(B.seg ^ 1);
    string t = s.oriented(w[0]);
    for (size_t i = 1; i < w.size(); ++i) {
        const auto& o = s.out[w[i - 1]];
        if (std::find(o.begin(), o.end(), w[i]) == o.end()) return false;
        t += s.oriented(w[i]).substr(s.overlap);
    }
    const int na = static_cast<int>(s.segments[A.seg >> 1].seq.size()), nb = static_cast<int>(s.segments[B.seg >> 1].seq.size());
    int from = na - A.beyond, to = static_cast<int>(t.size()) - nb + B.beyond;   // where the two contigs stop in t
    x.kind = Decision::Join;
    x.a = a;
    x.b = b;
    x.trimA = x.trimB = 0;
    if (A.beyond < 0) { x.trimA = -A.beyond; from = na; }
    if (B.beyond < 0) { x.trimB = -B.beyond; to = static_cast<int>(t.size()) - nb; }
    if (to >= from) x.text = t.substr(from, to - from);
    else { x.text.clear(); x.trimB += from - to; }
    return true;
}

namespace {

constexpr int kFar = 5000;           // no pair that is longer than this is a plain one
constexpr int kLongContig = 20000;   // contigs that teach the library
constexpr int kInside = 3000;        // so far from their ends
constexpr int kLongestRead = 10000;  // not a short read: left out
constexpr size_t kBatch = 1 << 14;   // pairs mapped at a time; their text takes 26 MB, that of the next ones among it

using shares::parallel;


// Lays a read on contigs and segments: words of 23 bases, no insertions or deletions. Every place is kept that is about as good as the
// best or explains another part of the read.
class Mapper {
public:
    Mapper(const State& s, int threads);
    void map(const uint8_t* raw, int n, vector<Hit>& out) const;
    int length(int target) const { return static_cast<int>(start_[target + 1] - 1 - start_[target]); }
    const uint8_t* bases(int target) const { return text_.data() + start_[target]; }
    bool turned(int target) const { return turned_[target] != 0; }
    // f(target, position) for every place of the word at q
    template <class F> void find(const uint8_t* q, F f) const {
        each(q, [&](uint32_t g) { const int j = target(g); f(j, static_cast<int>(g - start_[j])); });
    }
    static constexpr int kWord = 23;
    static constexpr int kStep = 9;      // between two words of a read

private:
    static constexpr int kMany = 20000;   // a word that stands more often places nothing
    int target(uint32_t g) const {
        uint32_t j = block_[g / 256];
        while (start_[j + 1] <= g) ++j;
        return static_cast<int>(j);
    }
    template <class F> void each(const uint8_t* q, F f) const {
        uint64_t k = 0;
        for (int i = 0; i < kWord; ++i) {
            if (q[i] > 3) return;
            k = k << 2 | q[i];
        }
        const uint64_t h = mix(k);
        const uint32_t b = static_cast<uint32_t>(h >> 41);
        for (uint32_t i = head_[b]; i < head_[b + 1]; ++i) if (tag_[i] == static_cast<uint8_t>(h) && std::memcmp(text_.data() + pos_[i], q, kWord) == 0) f(pos_[i]);
    }
    int contigs_ = 0;
    vector<uint8_t> text_;               // all targets, 0..3, 4 = N, 5 between two of them
    vector<uint32_t> start_, block_;     // of the targets; the target at every 256th base
    vector<uint32_t> head_, pos_;        // the words
    vector<uint8_t> tag_;                // of their hash: nearly every other word of a bucket is told apart without a look at the text
    vector<uint32_t> rank_;              // of a target, by its bases alone
    vector<uint8_t> turned_;             // the reverse complement is the strand that its bases choose
};

Mapper::Mapper(const State& s, int threads) : contigs_(static_cast<int>(s.contigs.size())) {
    size_t letters = 1;
    for (const Contig& c : s.contigs) letters += c.seq.size() + 1;
    for (const Segment& g : s.segments) letters += g.seq.size() + 1;
    text_.reserve(letters);
    auto put = [&](const string& q) {
        start_.push_back(static_cast<uint32_t>(text_.size()));
        for (const char c : q) text_.push_back(static_cast<uint8_t>(code(c)));
        text_.push_back(5);
    };
    for (const Contig& c : s.contigs) put(c.seq);
    for (const Segment& g : s.segments) put(g.seq);
    start_.push_back(static_cast<uint32_t>(text_.size()));
    block_.resize(text_.size() / 256 + 2);
    uint32_t j = 0;
    for (size_t b = 0; b < block_.size(); ++b) {
        while (j + 2 < start_.size() && start_[j + 1] <= b * 256) ++j;
        block_[b] = j;
    }
    // The words lie in buckets by the first 23 bits of their hash, in a bucket in the order of the text. First they go into 256 parts by the
    // first 8 bits, every share of the text to its own places; then every part is laid into its buckets.
    constexpr size_t kParts = 256, kBuckets = size_t{1} << 15;
    const size_t share = text_.size() / (4 * static_cast<size_t>(threads)) + 1, shares = (text_.size() + share - 1) / share;
    auto words = [&](size_t part, auto f) {                    // f(place, hash) for those that begin in this share
        uint64_t k = 0;
        int good = 0;
        for (size_t i = part * share; i < std::min(text_.size(), (part + 1) * share + kWord - 1); ++i) {
            if (text_[i] > 3) { good = 0; continue; }
            k = (k << 2 | text_[i]) & ((1ULL << 2 * kWord) - 1);
            if (++good >= kWord) f(static_cast<uint32_t>(i + 1 - kWord), mix(k));
        }
    };
    vector<std::array<uint32_t, kParts>> to(shares);
    parallel(shares, threads, [&](size_t i) {
        std::array<uint32_t, kParts> count{};
        words(i, [&](uint32_t, uint64_t h) { ++count[h >> 56]; });
        to[i] = count;
    });
    vector<uint32_t> begin;
    uint32_t sum = 0;
    for (size_t p = 0; p < kParts; ++p) {
        begin.push_back(sum);
        for (auto& t : to) { const uint32_t c = t[p]; t[p] = sum; sum += c; }
    }
    begin.push_back(sum);
    pos_.resize(sum);
    tag_.resize(sum);
    vector<uint16_t> bucket(sum);                             // in its part
    parallel(shares, threads, [&](size_t i) {
        std::array<uint32_t, kParts> at = to[i];
        words(i, [&](uint32_t place, uint64_t h) {
            const uint32_t x = at[h >> 56]++;
            pos_[x] = place;
            tag_[x] = static_cast<uint8_t>(h);
            bucket[x] = static_cast<uint16_t>(h >> 41 & (kBuckets - 1));
        });
    });
    head_.assign(kParts * kBuckets + 1, sum);
    parallel(kParts, threads, [&](size_t p) {
        const vector<uint32_t> pos(pos_.begin() + begin[p], pos_.begin() + begin[p + 1]);
        const vector<uint8_t> tag(tag_.begin() + begin[p], tag_.begin() + begin[p + 1]);
        const uint16_t* b = bucket.data() + begin[p];
        vector<uint32_t> at(kBuckets, 0);
        for (size_t i = 0; i < pos.size(); ++i) ++at[b[i]];
        uint32_t from = begin[p];
        for (size_t k = 0; k < kBuckets; ++k) { const uint32_t c = at[k]; head_[p * kBuckets + k] = at[k] = from; from += c; }
        for (size_t i = 0; i < pos.size(); ++i) { const uint32_t x = at[b[i]]++; pos_[x] = pos[i]; tag_[x] = tag[i]; }
    });
    const size_t n = start_.size() - 1;                       // of the targets
    vector<uint64_t> key(n);
    turned_.resize(n);
    parallel(n, threads, [&](size_t t) {
        uint64_t h[2] = {1469598103934665603ULL, 1469598103934665603ULL};
        const uint8_t* b = text_.data() + start_[t];
        for (size_t i = 0, l = start_[t + 1] - 1 - start_[t]; i < l; ++i) {
            const uint8_t x = b[i], y = b[l - 1 - i];
            h[0] = (h[0] ^ x) * 1099511628211ULL;
            h[1] = (h[1] ^ (y > 3 ? 4 : 3 - y)) * 1099511628211ULL;
        }
        turned_[t] = h[1] < h[0];
        key[t] = std::min(h[0], h[1]);
    });
    vector<uint64_t> sorted = key;
    ::steady::sort(sorted.begin(), sorted.end());
    sorted.erase(std::unique(sorted.begin(), sorted.end()), sorted.end());
    for (const uint64_t k : key) rank_.push_back(static_cast<uint32_t>(std::lower_bound(sorted.begin(), sorted.end(), k) - sorted.begin()));
}

void Mapper::map(const uint8_t* raw, int n, vector<Hit>& out) const {
    out.clear();
    if (n < kWord) return;
    thread_local vector<uint8_t> q[2];
    thread_local vector<int64_t> diagonals;
    thread_local vector<Hit> all;
    for (auto& x : q) x.resize(n);
    for (int i = 0; i < n; ++i) {
        const uint8_t c = raw[i] ? raw[i] & 3 : 4;
        q[0][i] = c;
        q[1][n - 1 - i] = c > 3 ? 4 : static_cast<uint8_t>(3 - c);
    }
    all.clear();
    constexpr int64_t kShift = 100000;   // a diagonal can begin before its target
    for (int r = 0; r < 2; ++r) {
        diagonals.clear();
        for (int w = 0;; w += kStep) {                         // the same words of the read on either strand
            w = std::min(w, n - kWord);
            const int o = r ? n - kWord - w : w;
            const size_t mark = diagonals.size();
            each(q[r].data() + o, [&](uint32_t g) { diagonals.push_back((static_cast<int64_t>(target(g)) << 40) + g - o + kShift); });
            if (diagonals.size() - mark > static_cast<size_t>(kMany)) diagonals.resize(mark);
            if (w >= n - kWord) break;
        }
        ::steady::sort(diagonals.begin(), diagonals.end());
        diagonals.erase(std::unique(diagonals.begin(), diagonals.end()), diagonals.end());
        for (const int64_t x : diagonals) {
            const int t = static_cast<int>(x >> 40);
            const int64_t at = (x & ((1LL << 40) - 1)) - kShift, p = at - start_[t];
            const int lo = static_cast<int>(std::max<int64_t>(0, -p)), hi = static_cast<int>(std::min<int64_t>(n, length(t) - p));
            // the best stretch; of two the one that the read shows first, on either strand
            int best = 0, first = 0, last = 0, sum = 0, from = 0;
            for (int k = lo; k < hi; ++k) {
                const int i = r ? hi - 1 - (k - lo) : k;
                const uint8_t a = q[r][i], b = text_[at + i];
                if (a > 3 || b > 3) continue;
                if (sum <= 0) { sum = 0; from = i; }
                sum += a == b ? 1 : -3;
                if (sum > best) { best = sum; first = from; last = i; }
            }
            if (best < kWord) continue;
            const int bestFrom = std::min(first, last), bestTo = std::max(first, last) + 1;
            Hit h;
            h.target = t;
            h.pos = static_cast<int32_t>(p);
            h.from = static_cast<int16_t>(bestFrom);
            h.to = static_cast<int16_t>(bestTo);
            h.rev = static_cast<uint8_t>(r);
            for (int i = bestFrom; i < bestTo; ++i) {
                const uint8_t a = q[r][i], b = text_[at + i];
                h.diffs = static_cast<int16_t>(h.diffs + (a < 4 && b < 4 && a != b));
            }
            all.push_back(h);
        }
    }
    // Of two equally good places the one whose target comes first by its bases, not by its number.
    auto place = [&](const Hit& h) {
        const bool turn = turned_[h.target] != 0;
        return std::array<int64_t, 4>{{rank_[h.target], turn ? length(h.target) - h.pos - n : h.pos, (h.rev != 0) != turn, h.target}};
    };
    ::steady::sort(all.begin(), all.end(), [&](const Hit& a, const Hit& b) {
        const bool ca = a.target < contigs_, cb = b.target < contigs_;
        if (ca != cb) return ca;
        if (score(a) != score(b)) return score(a) > score(b);
        return place(a) < place(b);
    });
    thread_local vector<char> seen;
    for (size_t i = 0; i < all.size();) {                      // the contigs, then the segments
        const bool part = all[i].target < contigs_;
        const int best = score(all[i]);
        int kept = 0;
        seen.assign(n, 0);
        while (i < all.size() && (all[i].target < contigs_) == part) {
            // of equally good places none comes before the other: each is held against what the better ones explain
            const size_t first = out.size();
            const int now = score(all[i]);
            for (; i < all.size() && (all[i].target < contigs_) == part && score(all[i]) == now; ++i) {
                const Hit& h = all[i];
                int fresh = 0;
                for (int k = h.from; k < h.to; ++k) fresh += !seen[h.rev ? n - 1 - k : k];
                if ((now < best - 12 && fresh < 15) || kept >= kPlaces) continue;
                out.push_back(h);
                ++kept;
            }
            for (size_t k = first; k < out.size(); ++k)
                for (int b = out[k].from; b < out[k].to; ++b) seen[out[k].rev ? n - 1 - b : b] = 1;
        }
    }
}

// The way of a contig through the graph, from its words: a word of k bases stands in one segment only. Searched on the strand that the
// bases of the contig choose, so that a contig written the other way round has the same way.
void findWay(State& s, const Mapper& M, int c) {
    Contig& C = s.contigs[c];
    const int n = static_cast<int>(C.seq.size()), k = s.overlap + 1, nc = static_cast<int>(s.contigs.size());
    if (k < Mapper::kWord) return;
    vector<uint8_t> q[2];
    for (int i = 0; i < n; ++i) q[0].push_back(M.bases(c)[i]);
    for (int i = n; i-- > 0;) q[1].push_back(q[0][i] > 3 ? 4 : static_cast<uint8_t>(3 - q[0][i]));
    if (M.turned(c)) q[0].swap(q[1]);
    vector<Tile> way;
    for (int p = 0; p + k <= n;) {
        Tile t;
        bool have = false;
        for (int r = 0; r < 2 && !have; ++r) {
            const uint8_t* w = r ? q[1].data() + (n - p - k) : q[0].data() + p;
            M.find(w, [&](int target, int at) {
                const int length = target < nc ? 0 : M.length(target);
                if (have || at + k > length || std::memcmp(M.bases(target) + at, w, k) != 0) return;
                t.seg = 2 * (target - nc) + r;
                t.at = r ? p - (length - at - k) : p - at;
                have = true;
            });
        }
        if (!have) { ++p; continue; }
        // along the segment, over single other bases
        const int length = M.length(nc + (t.seg >> 1));
        const uint8_t* g = M.bases(nc + (t.seg >> 1));
        auto same = [&](int i) {
            const int x = i - t.at;
            const uint8_t b = (t.seg & 1) ? (g[length - 1 - x] > 3 ? 4 : static_cast<uint8_t>(3 - g[length - 1 - x])) : g[x];
            return b == q[0][i];
        };
        int sum = 0, top = 0;
        t.to = p + k;
        for (int i = p + k; i < std::min(n, t.at + length) && sum >= top - 40; ++i) {
            sum += same(i) ? 1 : -4;
            if (sum > top || (sum == top && same(i))) { top = sum; t.to = i + 1; }
        }
        t.from = p;
        sum = top = 0;
        for (int i = p - 1; i >= std::max(0, t.at) && sum >= top - 40; --i) {
            sum += same(i) ? 1 : -4;
            if (sum > top) { top = sum; t.from = i; }
        }
        if (!way.empty() && way.back().seg == t.seg && way.back().at == t.at) way.back().to = std::max(way.back().to, t.to);
        else way.push_back(t);
        p = std::max(p + 1, t.to - s.overlap);
    }
    if (M.turned(c)) {
        for (Tile& t : way) {
            t.at = n - t.at - static_cast<int>(s.segments[t.seg >> 1].seq.size());
            t.seg ^= 1;
            const int from = t.from;
            t.from = n - t.to;
            t.to = n - from;
        }
        std::reverse(way.begin(), way.end());
    }
    C.tiles = std::move(way);
}

// Some pairs, one byte per base as in Reads.
struct Batch {
    size_t first = 0, pairs = 0;         // number of its first pair
    vector<oneplace::Pair> text;         // as the source gives them
    vector<uint8_t> data;
    vector<size_t> at;                   // of both mates of every pair, and the end
    static constexpr size_t kPart = 256;
    const uint8_t* raw(size_t i, int m) const { return data.data() + at[2 * i + m]; }
    int length(size_t i, int m) const { return static_cast<int>(at[2 * i + m + 1] - at[2 * i + m]); }
    void write(size_t i) {               // from `text` to `data`
        const oneplace::Pair& p = text[i];
        for (int m = 0; m < 2; ++m) {
            uint8_t* to = data.data() + at[2 * i + m];
            for (size_t x = 0, n = static_cast<size_t>(length(i, m)); x < n; ++x) {
                const char c = p.seq[m][x];
                const int k = code(c >= 'a' && c <= 'z' ? static_cast<char>(c - 'a' + 'A') : c);
                const int q = x < p.qual[m].size() ? std::max(1, std::min(63, p.qual[m][x] - 33)) : 1;
                to[x] = k > 3 ? 0 : static_cast<uint8_t>(q << 2 | k);
            }
        }
    }
};

void fill(Batch& b, const PairSource& next, size_t first) {
    b.first = first;
    b.pairs = 0;
    b.at.assign(1, 0);
    b.text.resize(kBatch);
    while (b.pairs < kBatch && next(b.text[b.pairs])) {
        const oneplace::Pair& p = b.text[b.pairs++];
        const bool fits = p.seq[0].size() <= static_cast<size_t>(kLongestRead) && p.seq[1].size() <= static_cast<size_t>(kLongestRead);
        for (int m = 0; m < 2; ++m) b.at.push_back(b.at.back() + (fits ? p.seq[m].size() : 0));
    }
    b.data.resize(b.at.back());
}

// All pairs, some at a time: work(batch, i, hits of both mates, their numbers, result) on all threads, a result for each kPart pairs; then take(batch,
// result) for one after the other, in the order of the pairs. `skip` (by pair, may be empty): those that are not looked at.
template <class Result, class Work, class Take>
void eachPair(const Mapper& M, const PairSource& next, const vector<uint8_t>& skip, int threads, Work work, Take take) {
    Batch now, coming;
    fill(now, next, 0);
    while (now.pairs > 0) {
        std::future<void> reading = std::async(std::launch::async | std::launch::deferred, [&] { fill(coming, next, now.first + now.pairs); });
        try {
            vector<Result> results((now.pairs + Batch::kPart - 1) / Batch::kPart);
            parallel(results.size(), threads, [&](size_t w) {
                vector<Hit> h, both;
                for (size_t i = w * Batch::kPart; i < std::min(now.pairs, (w + 1) * Batch::kPart); ++i) {
                    if (now.first + i < skip.size() && skip[now.first + i]) continue;
                    now.write(i);
                    both.clear();
                    uint8_t n[2];
                    for (int m = 0; m < 2; ++m) {
                        h.clear();
                        M.map(now.raw(i, m), now.length(i, m), h);
                        n[m] = static_cast<uint8_t>(h.size());
                        both.insert(both.end(), h.begin(), h.end());
                    }
                    work(now, i, both.data(), n, results[w]);
                }
            });
            for (Result& x : results) take(now, x);
        } catch (...) {
            reading.wait();
            throw;
        }
        reading.get();
        std::swap(now, coming);
    }
}

// What the places of a pair say.
struct Look {
    const Hit* h[2];
    int n[2], length[2];
    int contigs[2] = {0, 0}, same[2] = {0, 0};   // places on contigs; those that are as good as the best
    bool plain = false;              // both mates in one place each, of one contig, facing each other; what does not fit is adapter
    int insert = 0, lo = 0, hi = 0;  // behind the other mate
    Look(const Batch& b, size_t i, const Hit* hits, const uint8_t* counts, int nc) {
        h[0] = hits;
        h[1] = hits + counts[0];
        for (int m = 0; m < 2; ++m) {
            n[m] = counts[m];
            length[m] = b.length(i, m);
            while (contigs[m] < n[m] && h[m][contigs[m]].target < nc) ++contigs[m];
            for (int j = 0; j < contigs[m]; ++j) same[m] += score(h[m][j]) >= score(h[m][0]) - kAsGood;
        }
        if (same[0] != 1 || same[1] != 1 || h[0][0].target != h[1][0].target || h[0][0].rev == h[1][0].rev) return;
        const int f = h[0][0].rev ? 1 : 0;
        const Hit &F = h[f][0], &R = h[1 - f][0];
        lo = F.pos + F.from;
        hi = R.pos + R.to;
        insert = R.pos + length[1 - f] - F.pos;
        plain = F.from <= kRim5 && length[1 - f] - R.to <= kRim5 && insert > 20 && insert <= kFar &&
                (length[f] - F.to <= kRim3 || F.pos + F.to >= hi - kRim3) && (R.from <= kRim3 || R.pos + R.from <= lo + kRim3);
    }
};

// Read depth in windows. A read with several equally good places is shared among them. Whole numbers, so that no order of adding matters.
class Windows {
public:
    explicit Windows(const State& s) {
        for (int side = 0; side < 2; ++side)
            for (const Contig& c : s.contigs) sum_[side].emplace_back((c.seq.size() + kWindow - 1) / kWindow, 0);
    }
    void add(const Hit& h, int length, int share) {
        const int64_t w = kUnit / share;
        cover(sum_[0][h.target], h.pos + h.from, h.pos + h.to, w);
        cover(sum_[1][h.target], length - h.pos - h.to, length - h.pos - h.from, w);
    }
    void write(State& s) const {
        for (int side = 0; side < 2; ++side)
            for (size_t c = 0; c < s.contigs.size(); ++c) {
                const int n = static_cast<int>(s.contigs[c].seq.size());
                vector<float>& d = s.contigs[c].depth[side];
                d.clear();
                for (size_t i = 0; i < sum_[side][c].size(); ++i) {
                    const double bases = std::min(kWindow, n - static_cast<int>(i) * kWindow);
                    d.push_back(static_cast<float>(static_cast<double>(sum_[side][c][i]) / static_cast<double>(kUnit) / bases));
                }
            }
    }

private:
    static constexpr int64_t kUnit = 1 << 24;
    static void cover(vector<int64_t>& v, int a, int b, int64_t w) {
        while (a < b) {
            const int e = std::min(b, (a / kWindow + 1) * kWindow);
            __atomic_fetch_add(&v[a / kWindow], w * (e - a), __ATOMIC_RELAXED);        // several threads at a time
            a = e;
        }
    }
    vector<vector<int64_t>> sum_[2];
};

// The contigs that teach the library, and the places in them.
class Teachers {
public:
    Teachers(const State& s, bool anyLength) : any_(anyLength), in_(s.contigs.size(), 0) {
        if (!any_) return;
        vector<int> size;
        double all = 0, sum = 0;
        for (const Contig& c : s.contigs) { size.push_back(static_cast<int>(c.seq.size())); all += size.back(); }
        vector<int> order(size);
        ::steady::sort(order.rbegin(), order.rend());
        for (const int n : order) { least_ = n; if ((sum += n) >= all / 2) break; }
        for (size_t c = 0; c < size.size(); ++c) in_[c] = size[c] >= least_;
    }
    bool teaches(int c, int length, int lo, int hi) const {
        return any_ ? in_[c] != 0 : length >= kLongContig && lo > kInside && hi < length - kInside;
    }
    // far enough from both ends to say that a mate should have been seen; with short contigs that is asked when the reach is known
    bool deep(int c, int length, int lo, int hi) const {
        return any_ ? in_[c] != 0 : length >= kLongContig && lo >= 2 * kInside && hi <= length - 2 * kInside;
    }
    // Every length by the share of places it had: a contig of n bases has n - l + 1 for a molecule of l. The sum stays the number of pairs seen.
    void correct(const State& s, vector<double>& insert) const {
        double before = 0, after = 0, most = 0;
        vector<double> places(insert.size(), 0);
        for (size_t c = 0; c < in_.size(); ++c) {
            if (!in_[c]) continue;
            const int n = static_cast<int>(s.contigs[c].seq.size());
            most += n;
            for (int l = 1; l < static_cast<int>(insert.size()) && l <= n; ++l) places[l] += n - l + 1;
        }
        for (size_t l = 0; l < insert.size(); ++l) {
            before += insert[l];
            if (insert[l] > 0) insert[l] *= most / std::max(1.0, places[l]);
            after += insert[l];
        }
        if (after > 0) for (double& x : insert) x *= before / after;
    }

private:
    bool any_;
    vector<char> in_;
    int least_ = 0;
};

}  // namespace

State makeState(const vector<string>& contigs, const vector<char>& closed, const Graph& graph,
                const std::function<PairSource()>& open, int threads, const Learning& way) {
    threads = std::max(1, std::min(threads, 256));
    util::giveBackMemory();
    State s;
    s.overlap = graph.overlap;
    for (size_t i = 0; i < contigs.size(); ++i) {
        Contig c;
        c.name = std::to_string(i + 1);
        c.seq = contigs[i];
        for (char& x : c.seq) {
            if (x >= 'a' && x <= 'z') x = static_cast<char>(x - 'a' + 'A');
            if (code(x) > 3) x = 'N';
        }
        c.closed = i < closed.size() && closed[i];
        s.contigs.push_back(std::move(c));
    }
    for (size_t i = 0; i < graph.seq.size(); ++i) {
        Segment g;
        g.seq = graph.seq[i];
        g.depth = graph.depth[i];
        s.segments.push_back(std::move(g));
    }
    s.out.assign(graph.out.begin(), graph.out.end());
    s.out.resize(2 * s.segments.size());
    const Mapper M(s, threads);
    const int nc = static_cast<int>(s.contigs.size());
    parallel(s.contigs.size(), threads, [&](size_t c) { findWay(s, M, static_cast<int>(c)); });
    for (const Contig& c : s.contigs)
        for (const Tile& t : c.tiles)
            if (2 * (t.to - t.from) >= static_cast<int>(s.segments[t.seg >> 1].seq.size())) ++s.segments[t.seg >> 1].inContigs;

    // First all pairs: lengths, errors, depth, duplicates; and which of them are plain and so far from every end that they say nothing.
    Library& L = s.lib;
    L.insert.assign(kFar + 1, 0);
    L.seenQ.assign(64, 0);
    L.wrongQ.assign(64, 0);
    Windows depth(s);
    vector<uint8_t> skip;
    vector<std::pair<uint64_t, uint32_t>> key;       // the first bases of both mates, in either order: the name of the molecule
    uint64_t stray = 0, strayOf = 0;
    size_t mostHits = 0, mostMolecules = 0, mostBases = 0;   // that the second time can keep
    const Teachers teachers(s, way.shortContigs);
    vector<uint64_t> strayAt, strayAtOf;             // with short contigs: by the way to the end the mate looks at
    vector<std::pair<uint64_t, uint32_t>> own;       // with numbers of our own: by all that a pair says
    if (way.shortContigs) { strayAt.assign(kFar + 1, 0); strayAtOf.assign(kFar + 1, 0); }
    // on a side road and as good there as on any contig
    auto onSide = [&](const Look& l) {
        for (int m = 0; m < 2; ++m)
            for (int j = l.contigs[m]; j < l.n[m]; ++j) {
                if (s.segments[l.h[m][j].target - nc].inContigs) continue;
                if (!l.contigs[m] || score(l.h[m][j]) >= score(l.h[m][0]) - kAsGood) return true;
            }
        return false;
    };
    auto nearEnd = [&](const Look& l, int reach) {
        for (int m = 0; m < 2; ++m)
            for (int j = 0; j < l.contigs[m]; ++j) {
                const Hit& x = l.h[m][j];
                if (x.pos + x.from < reach || x.pos + x.to > M.length(x.target) - reach) return true;
            }
        return false;
    };
    // What some pairs say, in the first pass and in the second. All of it is counted, or listed in the order of the pairs.
    struct First {
        vector<uint64_t> quietReads, quietRuns;
        size_t plain = 0, homeless = 0, mostHits = 0, mostMolecules = 0, mostBases = 0;
        int readMax = 0;
        vector<int> inserts;
        std::array<uint32_t, 64> seenQ{}, wrongQ{};
        uint64_t stray = 0, strayOf = 0;
        vector<std::pair<int, bool>> strayAt;        // with short contigs: the way to the end, and whether the mate was far away
        vector<std::pair<uint64_t, uint32_t>> own, key;
        vector<uint8_t> skip;
    };
    struct Second {
        struct Kept { size_t i; Fragment f; bool bases; };
        vector<Kept> kept;
        vector<Hit> hits;
        vector<uint64_t> quietReads, quietRuns;
        size_t plain = 0;
    };
    // A plain pair that is not kept: its reads, and the runs that they show from end to end.
    L.quietReads.assign(1, 0);
    L.quietRuns.assign(1, 0);
    static_assert(kSeen == Mapper::kWord + Mapper::kStep - 1, "so long a part of a read is always found");
    auto quiet = [&](const Look& l, auto& mine) {
        ++mine.plain;
        auto add = [](vector<uint64_t>& v, int at) { if (v.size() <= static_cast<size_t>(at)) v.resize(static_cast<size_t>(at) + 1, 0); ++v[static_cast<size_t>(at)]; };
        for (int m = 0; m < 2; ++m) {
            const Hit& x = l.h[m][0];
            const uint8_t* g = M.bases(x.target);
            const int end = x.pos + x.to;
            add(mine.quietReads, l.length[m]);
            for (int p = x.pos + x.from, q = p; p < end; p = q) {
                while (q < end && g[q] == g[p]) ++q;
                if (g[p] < 4 && p - x.pos - x.from >= kSeen && end - q >= kSeen) add(mine.quietRuns, q - p);     // a miscount is seen where both parts of the read are long enough to be placed
            }
        }
    };
    const auto addQuiet = [&](const auto& mine) {
        L.plain += mine.plain;
        const auto add = [](vector<uint64_t>& to, const vector<uint64_t>& v) { if (to.size() < v.size()) to.resize(v.size(), 0); for (size_t i = 0; i < v.size(); ++i) to[i] += v[i]; };
        add(L.quietReads, mine.quietReads);
        add(L.quietRuns, mine.quietRuns);
    };
    eachPair<First>(M, open(), {}, threads, [&](const Batch& b, size_t i, const Hit* hits, const uint8_t* n, First& mine) {
        const Look l(b, i, hits, n, nc);
        for (int m = 0; m < 2; ++m) {
            mine.readMax = std::max(mine.readMax, l.length[m]);
            for (int j = 0; j < l.contigs[m]; ++j)
                if (score(l.h[m][j]) >= score(l.h[m][0]) - kAsGood) depth.add(l.h[m][j], M.length(l.h[m][j].target), l.same[m]);
        }
        const size_t number = b.first + i;
        uint64_t all = number;
        if (way.ownNumbers) {
            all = 1469598103934665603ULL;
            for (int m = 0; m < 2; ++m) {
                const uint8_t* r = b.raw(i, m);
                for (int j = 0; j < l.length[m]; ++j) all = (all ^ r[j]) * 1099511628211ULL;
                all = mix(all + 1);
            }
            mine.own.push_back({all, static_cast<uint32_t>(number)});
        }
        if (l.plain) {
            const int length = M.length(l.h[0][0].target);
            if (teachers.teaches(l.h[0][0].target, length, l.lo, l.hi)) {
                mine.inserts.push_back(l.insert);
                if ((all & 7) == 0)
                    for (int m = 0; m < 2; ++m) {
                        const Hit& x = l.h[m][0];
                        const uint8_t *r = b.raw(i, m), *g = M.bases(x.target);
                        for (int j = x.from; j < x.to; ++j) {
                            const uint8_t y = r[x.rev ? l.length[m] - 1 - j : j], z = g[x.pos + j];
                            if (!y || z > 3) continue;
                            ++mine.seenQ[y >> 2];
                            mine.wrongQ[y >> 2] += (x.rev ? 3 - (y & 3) : y & 3) != z;
                        }
                    }
            }
        }
        uint64_t e[2];
        for (int m = 0; m < 2; ++m) {
            const uint8_t* r = b.raw(i, m);
            e[m] = 1469598103934665603ULL;
            for (int j = 0; j < 28; ++j) e[m] = (e[m] ^ (j < l.length[m] && r[j] ? (r[j] & 3u) : 7u)) * 1099511628211ULL;
            e[m] = mix(e[m]);
        }
        mine.key.push_back({mix(e[0] + e[1]), static_cast<uint32_t>(number)});
        for (int m = 0; m < 2; ++m) {
            if (l.same[m] != 1 || score(l.h[m][0]) < l.length[m] - 12) continue;
            const Hit& x = l.h[m][0];
            const int length = M.length(x.target), o = 1 - m;
            const int room = std::min(kFar, std::max(0, x.rev ? x.pos + l.length[m] : length - x.pos));
            if (!teachers.deep(x.target, length, x.pos + x.from, x.pos + x.to)) continue;
            if (!l.contigs[o] || score(l.h[o][0]) < 40) continue;
            ++mine.strayOf;
            bool near = false;
            for (int j = 0; j < l.contigs[o]; ++j) {
                const Hit& y = l.h[o][j];
                near = near || (y.target == x.target && std::abs(2 * (y.pos - x.pos) + l.length[o] - l.length[m]) < 2 * kFar);
            }
            mine.stray += !near;
            if (way.shortContigs) mine.strayAt.push_back({room, !near});
        }
        if (!l.n[0] && !l.n[1]) { ++mine.homeless; mine.skip.push_back(1); return; }
        const bool silent = l.plain && !nearEnd(l, kFar) && !onSide(l);
        if (silent) quiet(l, mine);
        mine.skip.push_back(silent);
        if (silent) return;
        ++mine.mostMolecules;
        mine.mostHits += static_cast<size_t>(l.n[0] + l.n[1]);
        if (nearEnd(l, kFar)) mine.mostBases += static_cast<size_t>(l.length[0] + l.length[1]);
    }, [&](const Batch&, const First& mine) {
        L.pairs += mine.skip.size();
        L.homeless += mine.homeless;
        L.readMax = std::max(L.readMax, mine.readMax);
        addQuiet(mine);
        for (const int x : mine.inserts) ++L.insert[x];
        for (size_t q = 0; q < 64; ++q) { L.seenQ[q] += mine.seenQ[q]; L.wrongQ[q] += mine.wrongQ[q]; }
        stray += mine.stray;
        strayOf += mine.strayOf;
        for (const auto& [room, far] : mine.strayAt) { ++strayAtOf[room]; strayAt[room] += far; }
        own.insert(own.end(), mine.own.begin(), mine.own.end());
        key.insert(key.end(), mine.key.begin(), mine.key.end());
        skip.insert(skip.end(), mine.skip.begin(), mine.skip.end());
        mostMolecules += mine.mostMolecules;
        mostHits += mine.mostHits;
        mostBases += mine.mostBases;
    });
    depth.write(s);
    if (way.shortContigs) teachers.correct(s, L.insert);
    L.strayMate = strayOf ? static_cast<double>(stray) / static_cast<double>(strayOf) : 0;
    double all = 0, sum = 0;
    for (const double x : L.insert) all += x;
    for (size_t i = 0; i < L.insert.size(); ++i) {
        sum += L.insert[i];
        if (!L.insertMedian && sum >= all / 2) L.insertMedian = static_cast<int32_t>(i);
        if (sum >= 0.995 * all) { L.reach = static_cast<int32_t>(i); break; }
    }
    if (way.shortContigs) {                       // only a mate whose partner has room before the end of the contig can tell
        stray = strayOf = 0;
        for (int i = L.reach; i <= kFar; ++i) { stray += strayAt[i]; strayOf += strayAtOf[i]; }
        L.strayMate = strayOf ? static_cast<double>(stray) / static_cast<double>(strayOf) : 0;
    }
    vector<uint32_t> name;                           // of a pair: its place in the files, or among all pairs by what they say
    if (way.ownNumbers) {
        ::steady::sort(own.begin(), own.end());
        name.resize(own.size());
        for (size_t i = 0; i < own.size(); ++i) name[own[i].second] = static_cast<uint32_t>(i);
        vector<std::pair<uint64_t, uint32_t>>().swap(own);
        for (auto& k : key) k.second = name[k.second];
    }
    ::steady::sort(key.begin(), key.end());
    vector<uint8_t> copy(key.size(), 0);
    for (size_t i = 1; i < key.size(); ++i) if (key[i].first == key[i - 1].first) { copy[key[i].second] = 1; ++L.copies; }
    vector<std::pair<uint64_t, uint32_t>>().swap(key);

    // Then once more those that may say something, now that the reach is known. The room is asked for at once: what grows step by step is there
    // twice while it moves, and what is not used of it costs nothing.
    s.hits.reserve(mostHits);
    s.fragments.reserve(mostMolecules);
    s.reads.reserve(skip.size(), mostMolecules, mostBases);
    eachPair<Second>(M, open(), skip, threads, [&](const Batch& b, size_t i, const Hit* hits, const uint8_t* n, Second& mine) {
        const Look l(b, i, hits, n, nc);
        const bool near = nearEnd(l, L.reach);
        if (l.plain && !near && !onSide(l)) { quiet(l, mine); return; }
        Fragment f;
        f.id = name.empty() ? static_cast<uint32_t>(b.first + i) : name[b.first + i];
        f.copy = copy[f.id];
        f.plain = l.plain;
        for (int m = 0; m < 2; ++m) f.n[m] = static_cast<uint8_t>(l.n[m]);
        mine.hits.insert(mine.hits.end(), hits, hits + l.n[0] + l.n[1]);
        mine.kept.push_back({i, f, near && !f.copy});
    }, [&](const Batch& b, const Second& mine) {
        addQuiet(mine);
        uint32_t hit = static_cast<uint32_t>(s.hits.size());
        s.hits.insert(s.hits.end(), mine.hits.begin(), mine.hits.end());
        for (const Second::Kept& k : mine.kept) {
            Fragment f = k.f;
            f.hit0 = hit;
            hit += static_cast<uint32_t>(f.n[0]) + f.n[1];
            L.plainKept += f.plain && !f.copy;
            s.fragments.push_back(f);
            s.reads.add(f.id, b.raw(k.i, 0), b.length(k.i, 0), b.raw(k.i, 1), b.length(k.i, 1), k.bases);
        }
    });
    if (way.ownNumbers) ::steady::sort(s.fragments.begin(), s.fragments.end(), [](const Fragment& x, const Fragment& y) { return x.id < y.id; });
    s.indexEnds();
    return s;
}

}  // namespace endstate
}  // namespace ts
