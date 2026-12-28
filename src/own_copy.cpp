#include "own_copy.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <sstream>
#include <unordered_map>

#include "envflags.h"
#include "steady_sort.h"
#include "word_tables.h"

namespace ts {
namespace owncopy {

namespace {

using std::string;
using std::vector;

constexpr double kBar = 1.0 / 101;      // one wrong costs as much as a hundred missed

// ln P(n) of a count with this mean and gamma shape (shape 0: Poisson).
double logCount(double n, double mean, double shape) {
    if (!(mean > 0)) return n > 0 ? -1e300 : 0;
    if (!(shape > 0) || shape > 1e9) return n * std::log(mean) - mean - std::lgamma(n + 1);
    return std::lgamma(n + shape) - std::lgamma(shape) - std::lgamma(n + 1) + shape * std::log(shape / (shape + mean)) + n * std::log(mean / (shape + mean));
}
double add(double a, double b) { const double m = std::max(a, b); return m < -1e299 ? m : m + std::log(std::exp(a - m) + std::exp(b - m)); }

string flip(const string& s) { return reverseComplement(s); }
int code(char c) { return baseCode(c); }

// Calls f(end, forward, reverse) for every word of k letters in s; end = letters up to and with the word.
template <class F> void eachWord(const string& s, int k, F&& f) {
    Kmer a = 0, b = 0;
    int have = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        const int c = code(s[i]);
        if (c < 0) { have = 0; continue; }
        a = pushBack(a, c, k);
        b = pushFrontRc(b, c, k);
        if (++have >= k) f(i + 1, a, b);
    }
}
uint64_t keyOf(const Kmer& w) { const uint64_t h = kmerHash(w); return h == UINT64_MAX ? 0 : h; }

// A flat table from words (64-bit keys, never UINT64_MAX) to numbers from 0.
class Numbers {
public:
    explicit Numbers(size_t most = 1) { while ((size_t{1} << bits_) < 2 * most + 2) ++bits_; key_.assign(size_t{1} << bits_, UINT64_MAX); at_.assign(key_.size(), 0); }
    uint32_t give(uint64_t key) { const size_t i = slot(key); if (key_[i] != key) { key_[i] = key; at_[i] = n_++; } return at_[i]; }
    uint32_t find(uint64_t key) const { const size_t i = slot(key); return key_[i] == key ? at_[i] : UINT32_MAX; }
    size_t size() const { return n_; }
private:
    size_t slot(uint64_t key) const {
        size_t i = static_cast<size_t>((key * 0x9E3779B97F4A7C15ull) >> (64 - bits_));
        while (key_[i] != UINT64_MAX && key_[i] != key) i = (i + 1) & (key_.size() - 1);
        return i;
    }
    int bits_ = 1;
    uint32_t n_ = 0;
    vector<uint64_t> key_;
    vector<uint32_t> at_;
};


// Independent reads per unit of mean depth over n words, when a read holds r words in a row.
double readsBehind(double n, double r) {
    n = std::max(1.0, n);
    r = std::max(1.0, r);
    const double m = std::floor(std::min(n, r)) - 1;             // words that share a read with a given one
    const double both = n * m - (1 + n / r) * m * (m + 1) / 2 + m * (m + 1) * (2 * m + 1) / (6 * r);
    return n * n / (n + 2 * both);
}

constexpr int kShortWord = 31;          // the word by which the program finds a read's place

// The words of one length in the copies, and how many reads go on with each letter behind them, on either strand.
struct Places {
    int w;
    Numbers place;
    vector<std::array<uint32_t, 8>> count;                   // letters behind the word as sorted, then behind its other strand
    std::unordered_map<uint64_t, vector<string>> tails;      // word and letter -> what the reads hold behind them
    Learned learned;
    vector<uint8_t> known;                                   // letters the graph holds behind the word elsewhere: not counted

    Places(int length, size_t most) : w(length), place(most) {}
    void name(const string& t) { eachWord(t, w, [&](size_t, const Kmer& a, const Kmer& b) { place.give(keyOf(b < a ? b : a)); }); }
    uint64_t keyFor(const Kmer& a, const Kmer& b, int letter) const {   // letter behind a, whose other strand is b
        const bool same = !(b < a);
        const uint32_t n = place.find(keyOf(same ? a : b));
        return n == UINT32_MAX ? UINT64_MAX : static_cast<uint64_t>(n) * 8 + (same ? 0 : 4) + static_cast<uint64_t>(letter);
    }
    std::array<uint32_t, 4> onward(const Kmer& a, const Kmer& b) const {
        std::array<uint32_t, 4> x{};
        const uint64_t key = keyFor(a, b, 0);
        for (size_t c = 0; key != UINT64_MAX && c < 4; ++c) x[c] = count[key / 8][key % 8 + c];
        return x;
    }
    // f(key, strand read forward, letters up to and with the word) for every letter of r behind a word of the copies
    template <class F> void letters(const string& r, F&& f) const {
        eachWord(r, w, [&](size_t end, const Kmer& a, const Kmer& b) {
            if (place.find(keyOf(b < a ? b : a)) == UINT32_MAX) return;
            const size_t from = end - static_cast<size_t>(w);
            if (end < r.size() && code(r[end]) >= 0) f(keyFor(a, b, code(r[end])), true, end);
            if (from > 0 && code(r[from - 1]) >= 0) f(keyFor(b, a, 3 - code(r[from - 1])), false, from);
        });
    }
    void hear(const string& r) { letters(r, [&](uint64_t key, bool, size_t) { __atomic_fetch_add(&count[key / 8][key % 8], 1u, __ATOMIC_RELAXED); }); }
    template <class F> void behind(const string& r, F&& f) const {
        letters(r, [&](uint64_t key, bool forward, size_t at) { if (tails.count(key)) f(key, forward ? r.substr(at + 1) : flip(r.substr(0, at - 1))); });
    }
    // A letter that the graph holds behind the word somewhere is not lost: only the copies' own stay counted.
    void forget(const UnitigGraph& g, const vector<string>& own, int threads) {
        known.assign(count.size() * 8, 0);
        eachUnitig(g, threads, [&](uint32_t u) { letters(g.nodes[u].seq, [&](uint64_t key, bool, size_t) { __atomic_store_n(&known[key], uint8_t{1}, __ATOMIC_RELAXED); }); });
        for (const string& t : own) letters(t, [&](uint64_t key, bool, size_t) { known[key] = 0; });
        for (size_t key = 0; key < known.size(); ++key) if (known[key]) count[key / 8][key % 8] = 0;
    }
};

// How deep whole unitigs are in the reads, from words spread evenly over them. Only words that stand once in the graph: a long arm holds its
// own copy of every piece that was already given to each genome, and there the reads of all of them count.
class Depths {
public:
    Depths(const UnitigGraph& g, const vector<uint32_t>& which, int k, int threads) : k_(k), of_(g.nodes.size()) {
        size_t all = 0;
        for (const uint32_t u : which) all += (g.nodes[u].seq.size() - static_cast<size_t>(k)) / step(g.nodes[u].seq.size()) + 1;
        words_ = Numbers(all);
        for (const uint32_t u : which) {
            const string& s = g.nodes[u].seq;
            One& o = of_[u];
            o.step = step(s.size());
            o.first = list_.size();
            for (size_t at = 0; at + static_cast<size_t>(k) <= s.size(); at += o.step, ++o.words) eachWord(s.substr(at, static_cast<size_t>(k)), k, [&](size_t, const Kmer& a, const Kmer& b) { list_.push_back(words_.give(keyOf(b < a ? b : a))); });
        }
        seen_.assign(words_.size(), 0);
        vector<uint32_t> places(words_.size(), 0);
        if (!which.empty()) eachUnitig(g, threads, [&](uint32_t u) { tell(g.nodes[u].seq, places); });
        for (const uint32_t u : which) {
            One& o = of_[u];
            size_t kept = 0;
            for (size_t i = 0; i < o.words; ++i) if (places[list_[o.first + i]] == 1) list_[o.first + kept++] = list_[o.first + i];
            o.words = kept;
        }
    }
    void hear(const string& r) { tell(r, seen_); }
    bool known(uint32_t u) const { return of_[u].words > 0; }
    double depth(uint32_t u) const { double n = 0; const One& o = of_[u]; for (size_t i = 0; i < o.words; ++i) n += seen_[list_[o.first + i]]; return o.words ? n / static_cast<double>(o.words) : 0; }
    // of the count alone, squared; perRead: words of k letters in a read
    double noise(uint32_t u, double perRead) const { const One& o = of_[u]; return std::max(depth(u), 0.5) / readsBehind(static_cast<double>(o.words), perRead / static_cast<double>(o.step)); }
private:
    void tell(const string& r, vector<uint32_t>& to) const { eachWord(r, k_, [&](size_t, const Kmer& a, const Kmer& b) { const uint32_t n = words_.find(keyOf(b < a ? b : a)); if (n != UINT32_MAX) __atomic_fetch_add(&to[n], 1u, __ATOMIC_RELAXED); }); }
    static size_t step(size_t length) { return std::max<size_t>(16, length / 1000); }   // a thousand words: from there on the count is surer than the depth is even
    struct One { size_t step = 1, first = 0, words = 0; };
    int k_;
    vector<One> of_;
    Numbers words_;
    vector<uint32_t> list_, seen_;
};

// How far the depth of a shared piece is from that of its arms together, where all of them go in: a normal spread besides the counting, and
// beside it any distance, for the places where one ends or another was lost. Nothing is chosen: every spread counts by how well it tells the sample.
class Even {
public:
    struct Side { double off = 0, noise = 0; };              // (piece - arms) / arms; of the counting, squared, in the same measure
    explicit Even(const vector<Side>& sides) {
        double top = -1e300;
        for (double w = 0.005; w < 0.6; w *= 1.25) for (int q = 1; q < 20; ++q) {
            const double stray = 0.05 * q;
            double e = 0;
            for (const Side& x : sides) e += std::log((1 - stray) * normal(x.off, w * w + x.noise) + stray * 0.5);
            spread.push_back(w);
            weight.push_back(e);
            top = std::max(top, e);
        }
        double sum = 0;
        for (double& x : weight) sum += x = std::exp(x - top);
        for (double& x : weight) x /= sum;
        for (size_t i = 0; i < weight.size(); ++i) middle += weight[i] * spread[i];
    }
    static double normal(double x, double var) { return std::exp(-0.5 * x * x / var) / std::sqrt(2 * 3.141592653589793 * var); }
    // The arm goes into the piece, against that it does not. `arm`: its depth; `with`: what surely comes in beside it; `others`: other arms, all of which goes in or
    // nothing (true), or any part (false). Every way to put them together counts alike.
    struct Arm { double depth = 0; bool whole = true; };
    double goesIn(double piece, double arm, double with, const vector<Arm>& others, double noise) const {
        vector<double> sums{with};
        for (const Arm& o : others) {
            const vector<double> before = sums;
            sums.clear();
            for (const double x : before) for (int part = 0; part <= 4; part += o.whole ? 4 : 1) sums.push_back(x + 0.25 * part * o.depth);
            if (sums.size() > 5000) return 0;
        }
        double in = 0, out = 0;
        for (size_t i = 0; i < weight.size(); ++i) if (weight[i] > 1e-6) for (const double x : sums) {
            in += weight[i] * normal(piece - x - arm, spread[i] * spread[i] * (x + arm) * (x + arm) + noise);
            out += weight[i] * normal(piece - x, spread[i] * spread[i] * x * x + noise);
        }
        return in > 0 ? in / (in + out) : 0;
    }
    // One more goes into the piece than those that are known to (`with`, their depth together), as deep as any of `like`.
    double oneMore(double piece, double with, const vector<double>& like, double noise) const {
        double in = 0, out = 0;
        for (size_t i = 0; i < weight.size(); ++i) if (weight[i] > 1e-6) {
            for (const double d : like) in += weight[i] * normal(piece - with - d, spread[i] * spread[i] * (with + d) * (with + d) + noise) / static_cast<double>(like.size());
            out += weight[i] * normal(piece - with, spread[i] * spread[i] * with * with + noise);
        }
        return in > 0 ? in / (in + out) : 0;
    }
    vector<double> spread, weight;
    double middle = 0;
};

// The letter most of these texts hold at each place.
string consensus(const vector<string>& all) {
    string s;
    for (size_t i = 0;; ++i) {
        std::array<uint32_t, 4> n{};
        for (const string& t : all) if (i < t.size() && code(t[i]) >= 0) ++n[static_cast<size_t>(code(t[i]))];
        const size_t best = static_cast<size_t>(std::max_element(n.begin(), n.end()) - n.begin());
        if (n[best] == 0) return s;
        s += codeBase(static_cast<int>(best));
    }
}

}  // namespace

// ---- one place ----------------------------------------------------------------------------------

Learned learn(const vector<Seen>& seen) {
    Learned l;
    double all = 0, other = 0, places = 0;
    for (const Seen& s : seen) { all += s.all * s.times; other += s.other * s.times; places += s.times; l.widest = std::max(l.widest, static_cast<double>(s.all)); }
    if (!(all > 0)) return l;
    // A second molecule: any share of the reads, no scale preferred.
    auto second = [](const Seen& s) { return s.other == 0 ? -1e300 : -std::log(s.other * (std::log(static_cast<double>(s.all)) + 1)); };
    double best = -1e300;
    for (double shape = 1.0 / 64; shape <= 64; shape *= 2) {
        double e = std::max(1e-9, other / all), differ = 0.5 / places, like = 0;
        for (int round = 0; round < 60; ++round) {
            double wrong = 0, reads = 0, real = 0;
            like = 0;
            for (const Seen& s : seen) {
                const double b = std::log(differ) + second(s), both = add(std::log1p(-differ) + logCount(s.other, e * s.all, shape), b);
                const double p = std::exp(b - both);
                like += s.times * both;
                real += s.times * p;
                wrong += s.times * (1 - p) * s.other;
                reads += s.times * (1 - p) * s.all;
            }
            e = std::max(1e-9, wrong / std::max(1.0, reads));
            differ = std::min(0.5, (real + 0.5) / (places + 1));
        }
        if (like > best) { best = like; l.error = e; l.shape = shape; l.differ = differ; }
    }
    return l;
}

namespace {
struct Behind {                          // ln P of n reads behind a letter
    double depth, shape, range;
    Behind(double d, double behind, const Learned& l) : depth(d), shape(1 / (l.spread + 1 / (d * std::max(1.0, behind)))), range(std::log(std::max(2.0, l.widest))) {}
    double withArm(double n) const {     // the arm's molecule and, as likely as not, others of any depth
        double others = -1e300;
        const int steps = static_cast<int>(range / 0.1) + 1;
        for (int i = 0; i < steps; ++i) {
            const double mean = depth + std::exp((i + 0.5) * range / steps);
            others = add(others, logCount(n, mean, mean * mean * shape / (depth * depth)) - std::log(steps));
        }
        return std::log(0.5) + add(logCount(n, depth, shape), others);
    }
    double without(double n) const { return n > 0 ? -std::log(n * range) : -std::log(range); }
};
}  // namespace

double holdsOther(double depth, double behind, double same, double other, const Learned& l) {
    if (!(other > 0) || !(depth > 0)) return 0;
    const Behind r(depth, behind, l);
    auto withArm = [&](double n) { return r.withArm(n); };
    auto without = [&](double n) { return r.without(n); };
    const double holds = std::log(l.differ / 2) + withArm(other) + without(same);
    const double another = std::log(l.differ / 2) + withArm(same) + without(other);
    const double error = std::log1p(-l.differ) + withArm(same) + logCount(other, l.error * (same + other), l.shape);
    return 1 / (1 + std::exp(add(another, error) - holds));
}

double notDeepest(const Arm& arm, const vector<Arm>& others, double spread) {
    auto wide = [&](const Arm& a) { return a.depth / std::max(1.0, a.behind) + spread * a.depth * a.depth; };      // the square of what the mean depth may be off
    double none = 1;
    for (const Arm& o : others) none *= 1 - 0.5 * std::erfc((arm.depth - o.depth) / std::sqrt(2 * std::max(1e-9, wide(arm) + wide(o))));
    return 1 - none;
}

Owner::Owner(double depth, double behind, const Learned& longer, const Learned& shorter)
    : depth_(depth), behind_(behind), extra_(std::max(1e-9, shorter.scale - 1) * depth), long_(longer), short_(shorter) {}

double Owner::kept(Memo& memo, uint32_t n, double depth, const Learned& l, bool alone) {
    const auto it = memo.find(n);
    if (it != memo.end()) return it->second;
    const Behind r(depth, behind_, l);
    return memo[n] = alone ? r.withArm(n) : r.without(n) - r.withArm(n);
}

double Owner::differs(const Place& p) {
    if (!(depth_ > 0)) return 0;
    const double away = kept(same_, p.same, depth_, long_, false);          // the reads of the written letter without the owner's
    const double others = p.shortSame > p.same ? p.shortSame - p.same : 0;
    double sum = 0;
    for (int l = 0; l < 3; ++l) {
        double odds = away + kept(other_, p.other[l], depth_, long_, true) - logCount(p.other[l], std::max(1e-12, long_.error * (static_cast<double>(p.same) + p.other[l])), long_.shape);
        if (p.shortOther[l] != kNotAsked) {      // the reads that reach the short word only: the owner's again, or an error, or a stranger's
            const uint32_t more = p.shortOther[l] > p.other[l] ? p.shortOther[l] - p.other[l] : 0;
            const double error = std::log1p(-short_.differ) + logCount(more, std::max(1e-12, short_.error * (others + more)), short_.shape);
            const double stranger = more ? std::log(short_.differ) - std::log(more * std::log(std::max(2.0, short_.widest))) : -1e300;
            odds += kept(more_, more, extra_, short_, true) - add(error, stranger);
        }
        sum += std::exp(std::min(60.0, odds));
    }
    return sum / 3;
}

vector<double> Rates::like(const vector<float>& odds) const {
    std::map<int, double> kinds;                             // places by the logarithm of their odds, to a hundredth
    for (const float e : odds) ++kinds[static_cast<int>(std::lround(100 * std::log(std::max(1e-12f, e))))];
    vector<double> x(rate.size());
    for (size_t j = 0; j < rate.size(); ++j) {
        x[j] = std::log(rate[j]);                            // the end of the piece: there its owners part
        for (const auto& kind : kinds) x[j] += kind.second * std::log1p(rate[j] * (std::exp(kind.first / 100.0) - 1));
    }
    return x;
}

vector<double> Rates::of(const vector<double>& like) const {
    vector<double> p(rate.size());
    double top = -1e300, sum = 0;
    for (size_t j = 0; j < p.size(); ++j) { p[j] = share[j] > 0 ? like[j] + std::log(share[j]) : -1e300; top = std::max(top, p[j]); }
    for (double& x : p) { x = std::exp(x - top); sum += x; }
    for (double& x : p) x /= sum;
    return p;
}

Rates::Rates(const vector<vector<float>>& owners) {
    double letters = 1;
    for (const auto& o : owners) letters += static_cast<double>(o.size());
    for (double r = 1 / letters; r < 0.5; r *= std::pow(10, 0.1)) rate.push_back(r);
    share.assign(rate.size(), 1.0 / static_cast<double>(rate.size()));
    vector<vector<double>> likes;
    for (const auto& o : owners) likes.push_back(like(o));
    for (int round = 0; round < 400 && !likes.empty(); ++round) {
        vector<double> next(rate.size(), 0);
        for (const auto& x : likes) { const vector<double> p = of(x); for (size_t j = 0; j < p.size(); ++j) next[j] += p[j] / static_cast<double>(likes.size()); }
        double moved = 0;
        for (size_t j = 0; j < next.size(); ++j) moved += std::fabs(next[j] - share[j]);
        share.swap(next);
        if (moved < 1e-6) break;
    }
}

size_t Rates::sure(const vector<float>& odds, const vector<char>& noted, size_t until, double bar) const {
    const vector<double> p = of(like(odds));
    vector<size_t> on;
    for (size_t j = 0; j < p.size(); ++j) if (p[j] > 1e-9) on.push_back(j);
    vector<double> left;
    for (const size_t j : on) left.push_back(p[j]);
    for (size_t i = 0; i < until; ++i) {
        if (noted[i]) continue;
        double whole = 0;
        for (size_t q = 0; q < on.size(); ++q) { const double r = rate[on[q]]; left[q] *= (1 - r) / (1 - r + r * odds[i]); whole += left[q]; }
        if (whole < 1 - bar) return i;
    }
    return until;
}

double comesBack(const string& tail, const string& text, vector<Doubt>& differ) {
    differ.clear();
    const long most = static_cast<long>(tail.size()) / 2;
    double best = -1e300;
    size_t shifts = 0;
    const long T = static_cast<long>(tail.size()), X = static_cast<long>(text.size());
    vector<long> wrong(tail.size() + 1, 0);                      // letters of the tail before each place that differ without a gap
    for (long i = 0; i < T; ++i) wrong[static_cast<size_t>(i + 1)] = wrong[static_cast<size_t>(i)] + (i >= X || tail[static_cast<size_t>(i)] != text[static_cast<size_t>(i)]);
    for (long d = 0; d <= most; d = d > 0 ? -d : 1 - d) {        // a gap: d letters of the text that the reads leave out, or -d letters that they have more
        const long more = std::max(0L, -d), to = std::min(T, X - d);
        if (to <= more) continue;
        ++shifts;
        auto off = [&](long i) { return tail[static_cast<size_t>(i)] != text[static_cast<size_t>(i + d)]; };
        // the letters before `cut` stand without the gap, those from cut + more on behind it
        long behind = 0;
        for (long i = more; i < to; ++i) behind += off(i);
        long least = behind, cut = 0;
        for (long i = 0; d != 0 && i + more + 1 < to; ++i) {
            behind -= off(i + more);
            if (wrong[static_cast<size_t>(i + 1)] + behind < least) { least = wrong[static_cast<size_t>(i + 1)] + behind; cut = i + 1; }
        }
        const double m = static_cast<double>(to - more), n = static_cast<double>(least);
        const double odds = std::lgamma(n + 1) + std::lgamma(m - n + 1) - std::lgamma(m + 2) - n * std::log(3.0) + m * std::log(4.0) - (d != 0 ? std::log(m) : 0);
        if (odds <= best) continue;
        best = odds;
        // The reads may stand with the text for a while and then leave it: they speak for the letters up to there, and not for those behind.
        // Leaving may begin at any letter; the rest is then any other text.
        long on = to;
        if (least > 0) {
            double most = odds + (d != 0 ? std::log(m) : 0);
            long bad = 0, all = 0;
            for (long i = 0; i + 1 < to; ++i) {
                if (i >= cut && i < cut + more) continue;
                bad += i < cut ? tail[static_cast<size_t>(i)] != text[static_cast<size_t>(i)] : off(i);
                ++all;
                const double x = static_cast<double>(bad), y = static_cast<double>(all);
                const double here = std::lgamma(x + 1) + std::lgamma(y - x + 1) - std::lgamma(y + 2) - x * std::log(3.0) + y * std::log(4.0) - std::log(m);
                if (here > most) { most = here; on = i + 1; }
            }
        }
        differ.clear();
        for (long i = 0; i < std::min(cut, on); ++i) if (tail[static_cast<size_t>(i)] != text[static_cast<size_t>(i)]) differ.push_back({static_cast<size_t>(i), tail[static_cast<size_t>(i)]});
        for (long i = 0; on > cut && i < std::max(d, d < 0 ? 1L : 0L); ++i) differ.push_back({static_cast<size_t>(cut + i), 'N'});
        for (long i = cut + more; i < on; ++i) if (off(i) && (d >= 0 || i + d > cut)) differ.push_back({static_cast<size_t>(i + d), tail[static_cast<size_t>(i)]});
    }
    if (!shifts) return 0.5;
    best -= std::log(static_cast<double>(shifts));
    return 1 / (1 + std::exp(-best));
}

// ---- on the contigs -----------------------------------------------------------------------------

Result run(const UnitigGraph& g, const vector<string>& contigs, size_t least, const Reads& reads, int threads, const vector<char>& foreign, int forks) {
    const auto began = std::chrono::steady_clock::now();
    Result out;
    out.contigs.resize(contigs.size());
    Stats& st = out.stats;
    const int k = g.k();
    if (k < 3 || k + 1 > kMaxK) return out;
    const size_t K = static_cast<size_t>(k);

    // ---- which arms are still without the piece they lead to ----
    // The word over every link of a shared piece: the last k letters of the arm and the next one.
    auto outward = [&](uint32_t u, int end) { return end == 1 ? g.nodes[u].seq : flip(g.nodes[u].seq); };
    auto inward = [&](uint32_t u, int end) { return end == 0 ? g.nodes[u].seq : flip(g.nodes[u].seq); };
    auto wordKey = [&](const string& s) { bool ok = false; const Kmer w = stringToKmer(s, static_cast<int>(s.size()), ok); return ok ? keyOf(canonical(w, static_cast<int>(s.size()))) : UINT64_MAX - 1; };
    vector<uint32_t> cores;
    size_t links = 0;
    for (uint32_t v = 0; v < g.nodes.size(); ++v) {
        const Unitig& V = g.nodes[v];
        if (V.deleted || (forks ? std::max(V.ends[0].size(), V.ends[1].size()) : std::min(V.ends[0].size(), V.ends[1].size())) < 2) continue;
        cores.push_back(v);
        links += V.ends[0].size() + V.ends[1].size();
    }
    st.pieces = cores.size();
    if (cores.empty()) return out;
    struct End { uint32_t u; int e; };
    // A word at the end of an arm is told from the same word read the other way: an arm of k letters has both.
    auto turnedKey = [&](const string& s) { bool ok = false; const Kmer w = stringToKmer(s, k, ok); return ok ? keyOf(w) : UINT64_MAX - 1; };
    Numbers linkWord(links), endWord(links);
    vector<End> endOf;                                       // of every number of endWord: the arm's end that leads to the piece
    auto forced = [&](uint32_t u, int e, uint32_t v) { return u != v && g.nodes[u].ends[e].size() == 1; };
    for (const uint32_t v : cores) for (int ve = 0; ve < 2; ++ve) {
        const string in = inward(v, ve);
        for (const Link& l : g.nodes[v].ends[ve]) {
            const string arm = outward(l.to, l.toEnd), tail = arm.substr(arm.size() - K);
            linkWord.give(wordKey(tail + in[K - 1]));
            const uint32_t before = static_cast<uint32_t>(endWord.size());
            if (endWord.give(turnedKey(tail)) == before) endOf.push_back({l.to, l.toEnd});
        }
    }
    vector<char> served(linkWord.size(), 0), shown(endWord.size(), 0);
    Numbers pieceWord(forks ? cores.size() : 0);             // the first word of every piece, on the strand of its canonical word
    if (forks) for (const uint32_t v : cores) pieceWord.give(wordKey(g.nodes[v].seq.substr(0, K)));
    vector<char> held(pieceWord.size(), 0);                  // a contig has it
    struct Tip { size_t contig = SIZE_MAX; bool front = false; };
    vector<Tip> tipOf(endWord.size());                       // the contig that ends with this arm
    for (size_t c = 0; c < contigs.size(); ++c) {
        const string& s = contigs[c];
        if (s.size() < K) continue;
        eachWord(s, k + 1, [&](size_t, const Kmer& a, const Kmer& b) { const uint32_t n = linkWord.find(keyOf(a < b ? a : b)); if (n != UINT32_MAX) served[n] = 1; });
        eachWord(s, k, [&](size_t, const Kmer& a, const Kmer& b) { for (const Kmer* x : {&a, &b}) { const uint32_t n = endWord.find(keyOf(*x)); if (n != UINT32_MAX) shown[n] = 1; } });
        if (forks) eachWord(s, k, [&](size_t, const Kmer& a, const Kmer& b) { const uint32_t n = pieceWord.find(keyOf(a < b ? a : b)); if (n != UINT32_MAX) held[n] = 1; });
        for (int e = 0; e < 2; ++e) {
            const string tail = e == 1 ? s.substr(s.size() - K) : flip(s.substr(0, K));
            const uint32_t n = endWord.find(turnedKey(tail));
            if (n == UINT32_MAX) continue;
            const string arm = outward(endOf[n].u, endOf[n].e);
            if (arm.compare(arm.size() - K, K, tail) == 0 && (tipOf[n].contig == SIZE_MAX || contigs[tipOf[n].contig].size() < s.size())) tipOf[n] = {c, e == 0};
        }
    }

    // ---- one side of every piece ----
    struct Copy {
        Tip at;
        uint32_t seed = UINT32_MAX, arm = 0;
        int end = 0;
        vector<uint64_t> walk;
        string context, text;            // the end of the arm; the letters behind it
        size_t full = 0, changed = 0;
        bool cut = false, ended = false, oneSided = false;     // oneSided: molecules meet at one end of the piece only
        vector<Open> open;
        double depth = 0, behind = 1;
        vector<float> goes;              // `forks`: the chance that its molecule goes into each piece of the walk, as the depths tell it
    };
    vector<Copy> copies;
    ::steady::sort(cores.begin(), cores.end(), [&](uint32_t a, uint32_t b) { return g.nodes[a].seq.size() != g.nodes[b].seq.size() ? g.nodes[a].seq.size() > g.nodes[b].seq.size() : a < b; });
    vector<char> taken(endWord.size(), 0);
    vector<char> given(forks ? 2 * g.nodes.size() : 0, 0);  // every arm at this end of a piece has it, in its contig or as a copy
    for (const uint32_t v : cores) {
        vector<Copy> want[2];
        size_t weight[2] = {0, 0};
        for (int ve = 0; ve < 2; ++ve) {
            if (g.nodes[v].ends[ve].size() < 2) continue;        // nobody meets there: the one neighbour is shared by more, or there is none
            const string in = inward(v, ve);
            for (const Link& l : g.nodes[v].ends[ve]) {
                // An arm that comes from nowhere is left alone: an error, a scrap, or a place where the reads end. What it leads into is wrong too often.
                if (!forced(l.to, l.toEnd, v) || g.nodes[l.to].ends[1 - l.toEnd].empty()) continue;
                const string arm = outward(l.to, l.toEnd), tail = arm.substr(arm.size() - K);
                const uint32_t n = endWord.find(turnedKey(tail));
                if (served[linkWord.find(wordKey(tail + in[K - 1]))] || taken[n]) continue;
                Copy c;
                c.arm = l.to;
                c.end = l.toEnd;
                c.oneSided = g.nodes[v].ends[1 - ve].size() < 2;
                if (tipOf[n].contig != SIZE_MAX) c.at = tipOf[n];
                else if (!shown[n] && g.nodes[l.to].seq.size() < least && (l.to >= foreign.size() || !foreign[l.to])) c.seed = l.to;
                else continue;
                weight[ve] += c.seed == UINT32_MAX ? contigs[c.at.contig].size() : g.nodes[l.to].seq.size();
                want[ve].push_back(std::move(c));
            }
        }
        const int side = want[0].size() != want[1].size() ? (want[0].size() > want[1].size() ? 0 : 1) : (weight[0] >= weight[1] ? 0 : 1);
        for (Copy& c : want[side]) {
            const string arm = outward(c.arm, c.end);
            taken[endWord.find(turnedKey(arm.substr(arm.size() - K)))] = 1;
            c.context = arm.substr(arm.size() - std::min(arm.size(), 10 * K));
            copies.push_back(std::move(c));
        }
    }
    if (forks) for (const uint32_t v : cores) for (int ve = 0; ve < 2; ++ve) {
        const string in = inward(v, ve);
        bool all = g.nodes[v].ends[ve].size() >= 2;
        for (const Link& l : g.nodes[v].ends[ve]) {
            const string arm = outward(l.to, l.toEnd), tail = arm.substr(arm.size() - K);
            all = all && (served[linkWord.find(wordKey(tail + in[K - 1]))] || taken[endWord.find(turnedKey(tail))]);
        }
        given[2 * v + static_cast<size_t>(ve)] = all;
    }
    for (Copy& c : copies) {
        // on through every piece that has one way in the direction of the walk
        uint32_t u = c.arm;
        int e = c.end;
        vector<uint32_t> been{c.arm};
        while (g.nodes[u].ends[e].size() == 1) {
            const Link l = g.nodes[u].ends[e][0];
            if (std::find(been.begin(), been.end(), l.to) != been.end()) break;
            // All molecules of a piece have it from its other end, this one among them: not twice.
            if (forks && !c.walk.empty() && given[2 * l.to + 1 - l.toEnd]) break;
            been.push_back(l.to);
            c.walk.push_back((static_cast<uint64_t>(l.to) << 1) | static_cast<uint64_t>(l.toEnd));
            c.text += inward(l.to, l.toEnd).substr(K - 1);
            u = l.to;
            e = 1 - l.toEnd;
        }
        c.full = c.text.size();
    }
    if (copies.empty()) return out;

    // ---- the reads at every place of the copies ----
    // Asked twice: behind k - 1 letters, where a lost word of the graph shows, and behind a short word, which twice as many reads hold.
    // Another letter behind a short word is a lost one only if the graph holds that word and letter nowhere.
    size_t most = 0;
    for (const Copy& c : copies) most += c.context.size() + c.text.size();
    Places asked[2] = {Places(k - 1, most), Places(std::min(kShortWord, k - 1), most)};
    vector<string> texts;
    for (const Copy& c : copies) texts.push_back(c.context + c.text);
    for (const string& t : texts) for (Places& x : asked) x.name(t);
    std::atomic<uint64_t> readsSeen{0}, wordsSeen{0}, placesSeen[2] = {{0}, {0}};
    for (Places& x : asked) x.count.assign(x.place.size(), {});
    // With `forks`, the depth of a piece has to show that the arm's molecule is in it: where the letters of a thin molecule were lost from the graph
    // over a longer stretch, no read stands behind a word of the copy to tell of them.
    vector<uint32_t> measured;
    if (forks) {
        vector<char> in(g.nodes.size(), 0);
        for (const uint32_t v : cores) {
            in[v] = 1;
            for (int ve = 0; ve < 2; ++ve) for (const Link& l : g.nodes[v].ends[ve]) in[l.to] = 1;
        }
        for (const Copy& c : copies) for (const uint64_t x : c.walk) {
            in[x >> 1] = 1;
            for (const Link& l : g.nodes[x >> 1].ends[x & 1]) in[l.to] = 1;
        }
        for (uint32_t u = 0; u < in.size(); ++u) if (in[u] && g.nodes[u].seq.size() >= K) measured.push_back(u);
    }
    Depths depths(g, measured, k, threads);
    std::unique_ptr<Even> even;
    vector<double> armDepths;            // of arms, thinnest to deepest, evenly picked
    double inRead = 1;
    reads([&](const string& r, int) {
        if (forks) depths.hear(r);
        readsSeen.fetch_add(1, std::memory_order_relaxed);
        wordsSeen.fetch_add(r.size() >= K ? r.size() - K + 1 : 0, std::memory_order_relaxed);
        for (int q = 0; q < 2; ++q) {
            const size_t w = static_cast<size_t>(asked[q].w);
            placesSeen[q].fetch_add(r.size() > w ? r.size() - w : 0, std::memory_order_relaxed);
            asked[q].hear(r);
        }
    });
    if (forks) {
        inRead = std::max(1.0, static_cast<double>(wordsSeen.load()) / static_cast<double>(std::max<uint64_t>(1, readsSeen.load())));
        vector<Even::Side> sides;
        for (const uint32_t v : cores) for (int ve = 0; ve < 2; ++ve) {
            const auto& links = g.nodes[v].ends[ve];
            double sum = 0, noise = depths.noise(v, inRead);
            bool all = links.size() >= 2 && depths.known(v);
            for (const Link& l : links) { all = all && forced(l.to, l.toEnd, v) && depths.known(l.to); sum += depths.depth(l.to); noise += depths.noise(l.to, inRead); }
            if (all && sum > 0) sides.push_back({(depths.depth(v) - sum) / sum, noise / (sum * sum)});
            for (const Link& l : links) if (links.size() >= 2 && depths.known(l.to)) armDepths.push_back(depths.depth(l.to));
        }
        ::steady::sort(armDepths.begin(), armDepths.end());
        if (const size_t n = armDepths.size(); n > 200) { for (size_t i = 0; i < 200; ++i) armDepths[i] = armDepths[i * n / 200]; armDepths.resize(200); }
        even = std::make_unique<Even>(sides);
        size_t left = 0, single = 0;
        // The one molecule of a piece: the depths show of every other arm that it does not go in. A copy would write the piece twice for it.
        auto only = [&](uint32_t arm, uint32_t v, int ve) {
            const auto& links = g.nodes[v].ends[ve];
            double noise = depths.noise(v, inRead);
            for (const Link& l : links) { if (!depths.known(l.to)) return false; noise += depths.noise(l.to, inRead); }
            if (!depths.known(v)) return false;
            for (const Link& o : links) {
                if (o.to == arm) continue;
                vector<Even::Arm> others;
                for (const Link& l : links) if (l.to != o.to) others.push_back({depths.depth(l.to), forced(l.to, l.toEnd, v)});
                if (even->goesIn(depths.depth(v), depths.depth(o.to), 0, others, noise) > kBar) return false;
            }
            return true;
        };
        for (Copy& c : copies) {
            if (!c.oneSided) continue;
            const uint32_t first = static_cast<uint32_t>(c.walk[0] >> 1);
            if (held[pieceWord.find(wordKey(g.nodes[first].seq.substr(0, K)))] && only(c.arm, first, static_cast<int>(c.walk[0] & 1))) { c.walk.clear(); ++single; continue; }
            const double own = depths.depth(c.arm);
            uint32_t last = c.arm;
            size_t at = 0, letters = 0;
            for (; at < c.walk.size(); ++at) {
                const uint32_t v = static_cast<uint32_t>(c.walk[at] >> 1);
                double noise = depths.noise(v, inRead);
                bool all = depths.known(v) && depths.known(c.arm);
                vector<Even::Arm> others;
                for (const Link& l : g.nodes[v].ends[c.walk[at] & 1]) {
                    noise += depths.noise(l.to, inRead);
                    all = all && depths.known(l.to);
                    if (l.to != last) others.push_back({depths.depth(l.to), forced(l.to, l.toEnd, v)});
                }
                const double p = !all ? 0 : even->goesIn(depths.depth(v), own, last == c.arm ? 0 : std::max(0.0, depths.depth(last) - own), others, noise);
                c.goes.push_back(static_cast<float>(p));
                if (p < (forks > 1 ? 0.5 : 1 - kBar)) break;
                letters += g.nodes[v].seq.size() - K + 1;
                last = v;
            }
            if (at == c.walk.size()) continue;
            ++left;
            c.walk.resize(at);
            c.text.resize(letters);
            c.full = letters;
        }
        copies.erase(std::remove_if(copies.begin(), copies.end(), [](const Copy& c) { return c.walk.empty(); }), copies.end());
        texts.clear();
        for (const Copy& c : copies) texts.push_back(c.context + c.text);
        std::fprintf(stderr, "[own-copy] sides measured=%zu spread of a piece against its arms=%.3f pieces of one molecule=%zu walks ended by the depth=%zu copies left=%zu\n", sides.size(), even->middle, single, left, copies.size());
        if (copies.empty()) return out;
    }
    asked[1].forget(g, texts, threads);
    // the reads a unit of a unitig's depth stands for
    const double perRead = std::max(1.0, static_cast<double>(wordsSeen.load()) / static_cast<double>(std::max<uint64_t>(1, readsSeen.load())));
    // The depth of an arm is counted in the reads: the graph's own holds the contigs of the step before it, too.
    for (size_t q = 0; q < copies.size(); ++q) {
        Copy& c = copies[q];
        double sum = 0, n = 0;
        eachWord(c.context, asked[0].w, [&](size_t end, const Kmer& a, const Kmer& b) {
            if (end >= c.context.size()) return;
            sum += asked[0].onward(a, b)[static_cast<size_t>(code(c.context[end]))];
            ++n;
        });
        c.depth = sum / n;
        c.behind = readsBehind(n, perRead);
        if (forks && c.oneSided) {                          // its own words alone
            c.depth = depths.depth(c.arm);
            c.behind = c.depth > 0 ? c.depth / depths.noise(c.arm, perRead) : 1;
        }
    }

    // ---- what the sample says about errors, differences and depths ----
    for (Places& at : asked) {
        std::map<std::pair<uint32_t, uint32_t>, double> kinds;
        vector<char> counted(at.place.size(), 0);
        for (const string& t : texts) {
            const size_t from = copies[static_cast<size_t>(&t - texts.data())].context.size();
            eachWord(t, at.w, [&](size_t end, const Kmer& a, const Kmer& b) {
                if (end >= t.size() || end < from) return;
                const uint32_t id = at.place.find(keyOf(b < a ? b : a));
                if (counted[id]) return;
                counted[id] = 1;
                const std::array<uint32_t, 4> x = at.onward(a, b);
                const int own = code(t[end]);
                const uint32_t all = x[0] + x[1] + x[2] + x[3];
                for (int l = 0; l < 4; ++l) if (l != own && all > 0) kinds[{all, x[static_cast<size_t>(l)]}] += 1;
            });
        }
        vector<Seen> seen;
        for (const auto& x : kinds) seen.push_back({x.first.first, x.first.second, x.second});
        at.learned = learn(seen);
    }
    // The spread of a molecule's depth from place to place beyond that of counting: the last place of the long arms against their mean.
    double beyond = 0, square = 0;
    for (const Copy& c : copies) {
        if (static_cast<double>(c.context.size()) < 2 * perRead + static_cast<double>(K) || !(c.depth > 0)) continue;
        const string word = c.context.substr(c.context.size() - K, K - 1);
        eachWord(word, k - 1, [&](size_t, const Kmer& a, const Kmer& b) {
            const double x = asked[0].onward(a, b)[static_cast<size_t>(code(c.context.back()))];
            beyond += (x - c.depth) * (x - c.depth) / c.depth - 1;
            square += c.depth;
        });
    }
    if (square > 0) asked[0].learned.spread = std::max(0.0, beyond / square);
    // Two arms that differ in one letter share nearly all short words: how deep one of them is, only the long word tells.
    asked[1].learned.scale = static_cast<double>(placesSeen[1].load()) / static_cast<double>(std::max<uint64_t>(1, placesSeen[0].load()));
    asked[1].learned.spread = asked[0].learned.spread;
    st.learned = asked[0].learned;
    st.learnedShort = asked[1].learned;

    // ---- places where the arm's molecule may go on with another letter ----
    struct Spot { size_t copy, at; int letter; double chance; int which; uint64_t key; uint32_t same, other; };   // at: in context + text
    vector<Spot> spots;
    auto holds = [&](const Copy& c, const Places& at, const std::array<uint32_t, 4>& x, int own, int letter) {
        return holdsOther(c.depth * at.learned.scale, c.behind, x[static_cast<size_t>(own)], x[static_cast<size_t>(letter)], at.learned);
    };
    for (size_t q = 0; q < copies.size(); ++q) for (int which = 0; which < 2; ++which) {
        const Copy& c = copies[q];
        Places& at = asked[which];
        const string& t = texts[q];
        eachWord(t, at.w, [&](size_t end, const Kmer& a, const Kmer& b) {
            if (end >= t.size() || end < c.context.size()) return;
            const std::array<uint32_t, 4> x = at.onward(a, b);
            const int own = code(t[end]);
            for (int l = 0; l < 4; ++l) {
                if (l == own || x[static_cast<size_t>(l)] == 0) continue;
                const double p = holds(c, at, x, own, l);
                if (p <= kBar) continue;
                spots.push_back({q, end, l, p, which, at.keyFor(a, b, l), x[static_cast<size_t>(own)], x[static_cast<size_t>(l)]});
                at.tails[spots.back().key];
            }
        });
    }
    if (!spots.empty()) {
        struct Got { uint64_t key; int which; string tail; };
        vector<vector<Got>> got(static_cast<size_t>(std::max(1, threads)));
        reads([&](const string& r, int worker) {
            for (int which = 0; which < 2; ++which)
                asked[which].behind(r, [&](uint64_t key, string tail) { got[static_cast<size_t>(worker)].push_back({key, which, std::move(tail)}); });
        });
        for (auto& mine : got) for (Got& x : mine) asked[x.which].tails[x.key].push_back(std::move(x.tail));
    }
    ::steady::sort(spots.begin(), spots.end(), [](const Spot& a, const Spot& b) {
        return a.copy != b.copy ? a.copy < b.copy : a.at != b.at ? a.at < b.at : a.which != b.which ? a.which < b.which : a.letter < b.letter;
    });

    // ---- what the reads decide, place by place ----
    struct Said { size_t stop = 0; vector<char> set; std::map<size_t, Open> open; };
    vector<Said> said(copies.size());
    vector<vector<float>> odds(copies.size());
    size_t next = 0;
    for (size_t q = 0; q < copies.size(); ++q) {
        Copy& c = copies[q];
        const string& t = texts[q];
        const size_t base = c.context.size();
        size_t& stop = said[q].stop;
        vector<char>& set = said[q].set;
        std::map<size_t, Open>& open = said[q].open;
        stop = c.text.size();
        set.assign(c.text.size(), 0);
        auto doubt = [&](size_t at, char other, double chance, uint32_t same, uint32_t those) {
            Open& o = open.emplace(at, Open()).first->second;
            if (chance > o.chance) o = {static_cast<uint32_t>(at), c.text[at], other, chance, same, those};
        };
        for (; next < spots.size() && spots[next].copy == q; ++next) {
            const Spot& s = spots[next];
            const Places& from = asked[s.which];
            const size_t at = s.at - base;
            if (at >= stop) continue;
            vector<Doubt> differ;
            const string tail = consensus(from.tails.at(s.key));
            const double back = comesBack(tail, t.substr(s.at + 1), differ);
            // Behind a short word stand strangers too, relatives too thin for the graph: that a molecule leaves here is for the long word to say.
            if (back < 1 - kBar) { if (s.which == 0) stop = at; continue; }
            if (s.chance >= 1 - kBar && !open.count(at)) set[at] = static_cast<char>(1 + s.letter); else doubt(at, codeBase(s.letter), s.chance, s.same, s.other);
            for (const Doubt& d : differ) if (at + 1 + d.at < c.text.size()) doubt(at + 1 + d.at, d.other, s.chance, s.same, s.other);
            // Letters further on in which the molecule differs again are hidden from here, and seen from behind.
            const size_t to = std::min(t.size(), s.at + 2 * static_cast<size_t>(from.w));
            const string turned = flip(t.substr(s.at + 1, to - s.at - 1));
            eachWord(turned, from.w, [&](size_t end, const Kmer& a, const Kmer& b) {
                if (end >= turned.size()) return;
                const std::array<uint32_t, 4> x = from.onward(a, b);
                const int own = code(turned[end]);
                const size_t here = to - 1 - end - base;
                for (int l = 0; l < 4; ++l) {
                    const double p = l == own ? 0 : holds(c, from, x, own, l);
                    if (p > kBar) doubt(here, codeBase(3 - l), p, x[static_cast<size_t>(own)], x[static_cast<size_t>(l)]);
                }
            });
        }
        // what is left: the odds of a difference at every place, up to the one where the copy ends
        Owner owner(c.depth, c.behind, asked[0].learned, asked[1].learned);
        vector<Place> places(std::min(stop + 1, c.text.size()));
        for (int which = 0; which < 2; ++which) eachWord(t, asked[which].w, [&](size_t end, const Kmer& a, const Kmer& b) {
            if (end < base || end - base >= places.size()) return;
            Place& p = places[end - base];
            const std::array<uint32_t, 4> x = asked[which].onward(a, b);
            const int own = code(t[end]);
            (which == 0 ? p.same : p.shortSame) = x[static_cast<size_t>(own)];
            for (int l = 0, i = 0; l < 4; ++l) if (l != own) {
                (which == 0 ? p.other : p.shortOther)[i++] = which == 1 && asked[1].known[asked[1].keyFor(a, b, l)] ? kNotAsked : x[static_cast<size_t>(l)];
            }
        });
        odds[q].reserve(places.size());
        for (const Place& p : places) odds[q].push_back(static_cast<float>(owner.differs(p)));
        for (const auto& o : open) if (o.first < odds[q].size()) {      // some were seen from behind only
            const double p = std::min(o.second.chance, 1 - 1e-12);
            odds[q][o.first] = std::max(odds[q][o.first], static_cast<float>(p / (1 - p) * 2 / (3 * asked[0].learned.differ)));
        }
    }

    // ---- the open letters: whose is the other one? ----
    // What is asked, where a copy ends and which letters stay open does not hang on it.
    if (env::on("TESSERACT_OWN_SHARE", false)) for (size_t q = 0; q < copies.size(); ++q) {
        const Copy& c = copies[q];
        auto arm = [&](uint32_t u) { const Unitig& x = g.nodes[u]; return Arm{x.coverage, readsBehind(static_cast<double>(x.seq.size() + 1 - std::min(x.seq.size(), K)), perRead)}; };
        const Arm own = arm(c.arm);
        vector<Arm> others;                                  // that have come in up to the piece in hand
        uint32_t from = c.arm;
        size_t i = 0;
        for (size_t end = 0; i < c.walk.size(); ++i) {
            const uint32_t v = static_cast<uint32_t>(c.walk[i] >> 1);
            for (const Link& l : g.nodes[v].ends[c.walk[i] & 1]) if (l.to != from) others.push_back(arm(l.to));
            const size_t begin = end;
            end += g.nodes[v].seq.size() - (K - 1);
            const double chance = notDeepest(own, others, asked[0].learned.spread) / 2;
            for (auto o = said[q].open.lower_bound(begin); o != said[q].open.end() && o->first < end; ++o) o->second.chance = chance;
            from = v;
        }
    }

    // ---- what nobody read, and write ----
    const Rates rates(odds);
    { double sum = 0; for (size_t j = 0; j < rates.rate.size(); ++j) if ((sum += rates.share[j]) >= 0.5) { st.rate = rates.rate[j]; break; } }
    for (size_t q = 0; q < copies.size(); ++q) {
        Copy& c = copies[q];
        const vector<char>& set = said[q].set;
        const std::map<size_t, Open>& open = said[q].open;
        vector<char> noted = set;
        for (const auto& o : open) noted[o.first] = 1;
        const size_t stop = c.depth > 0 ? rates.sure(odds[q], noted, said[q].stop, kBar) : 0;      // an arm that no read holds is no molecule's
        c.ended = stop < said[q].stop;
        c.text.resize(stop);
        for (size_t i = 0; i < stop; ++i) {
            const auto o = open.find(i);
            if (o != open.end()) { c.text[i] = 'N'; c.open.push_back(o->second); }
            else if (set[i]) { c.text[i] = codeBase(set[i] - 1); ++c.changed; }
        }
        while (!c.text.empty() && c.text.back() == 'N') { c.text.pop_back(); c.open.pop_back(); }
        c.cut = said[q].stop < c.full;
    }

    std::map<uint32_t, Made> seeds;
    for (const Copy& c : copies) {
        if (c.seed == UINT32_MAX) { (c.at.front ? out.contigs[c.at.contig].front : out.contigs[c.at.contig].back) = c.at.front ? flip(c.text) : c.text; continue; }
        Made& m = seeds.emplace(c.seed, Made{g.nodes[c.seed].seq, g.nodes[c.seed].coverage, c.seed}).first->second;
        m.text = c.end == 1 ? m.text + c.text : flip(c.text) + m.text;
    }
    for (auto& s : seeds) if (s.second.text.size() >= least) { out.made.push_back(std::move(s.second)); ++st.made; }
    ::steady::sort(out.made.begin(), out.made.end(), [](const Made& a, const Made& b) { return a.text.size() != b.text.size() ? a.text.size() > b.text.size() : a.unitig < b.unitig; });
    std::map<uint32_t, size_t> madeAt;
    for (size_t i = 0; i < out.made.size(); ++i) madeAt[out.made[i].unitig] = i;
    if (forks) {
        // A record that is nothing but pieces which a copy holds letter by letter says nothing of its own. It goes where every molecule that comes in
        // has the piece, or the depths show at 100 to 1 that it does not go in, and where they do not speak for one more: that one would have no other
        // record. Where the pieces close to a ring they may be a small molecule of their own. And of two that meet one stays: they share k - 1 letters,
        // and scaffolds.agp would find those twice in one contig.
        out.spare.assign(contigs.size(), 0);
        const auto written = [&](const Copy& c) { return c.seed == UINT32_MAX || madeAt.count(c.seed); };
        vector<char> grown(contigs.size(), 0), whole(endWord.size(), 0), gone(g.nodes.size(), 0);
        size_t longest = 0;
        for (const Copy& c : copies) {
            if (!written(c) || c.text.empty()) continue;
            if (c.seed == UINT32_MAX) grown[c.at.contig] = 1;
            if (c.text.size() + K - 1 >= g.nodes[c.walk[0] >> 1].seq.size()) whole[endWord.find(turnedKey(c.context.substr(c.context.size() - K)))] = 1;
            longest = std::max(longest, c.text.size() + K - 1);
        }
        std::map<std::pair<uint64_t, size_t>, vector<size_t>> records;       // by their first word, read either way, and their length
        for (size_t i = 0; i < contigs.size(); ++i) {
            const string& r = contigs[i];
            if (grown[i] || r.size() < K || r.size() > longest) continue;
            records[{turnedKey(r.substr(0, K)), r.size()}].push_back(i);
            records[{turnedKey(flip(r.substr(r.size() - K))), r.size()}].push_back(i);
        }
        const auto settled = [&](uint32_t v, int ve) {
            const auto& links = g.nodes[v].ends[ve];
            double with = 0, noise = depths.noise(v, inRead);
            if (!depths.known(v)) return false;
            vector<const Link*> without;
            for (const Link& l : links) {
                // where several meet in the arm itself, its copy is that of one of them
                if (!depths.known(l.to) || g.nodes[l.to].ends[1 - l.toEnd].size() > 1) return false;
                noise += depths.noise(l.to, inRead);
                const string arm = outward(l.to, l.toEnd), tail = arm.substr(arm.size() - K);
                if (whole[endWord.find(turnedKey(tail))] || served[linkWord.find(wordKey(tail + inward(v, ve)[K - 1]))]) with += depths.depth(l.to);
                else without.push_back(&l);
            }
            for (const Link* o : without) {
                vector<Even::Arm> others;
                for (const Link* l : without) if (l != o) others.push_back({depths.depth(l->to), forced(l->to, l->toEnd, v)});
                if (even->goesIn(depths.depth(v), depths.depth(o->to), with, others, noise) > kBar) return false;
            }
            const double more = even->oneMore(depths.depth(v), with, armDepths, noise);
            return more <= 0.5;
        };
        for (const Copy& c : copies) {
            if (c.seed != UINT32_MAX || c.text.empty()) continue;
            const uint32_t first = static_cast<uint32_t>(c.walk[0] >> 1);
            string part = c.context.substr(c.context.size() - (K - 1));
            bool met = false;
            for (size_t n = 0; n < c.walk.size(); ++n) {
                const uint64_t x = c.walk[n];
                const uint32_t last = static_cast<uint32_t>(x >> 1);
                const string more = inward(last, static_cast<int>(x & 1)).substr(K - 1);
                const size_t from = part.size() - (K - 1);
                part += more;
                if (from + more.size() > c.text.size() || c.text.compare(from, more.size(), more) != 0 || (!c.open.empty() && c.open.front().at < from + more.size())) break;
                for (const auto& links : g.nodes[last].ends) for (const Link& l : links) met = met || gone[l.to];
                if (met) break;
                const auto it = records.find({turnedKey(part.substr(0, K)), part.size()});
                if (it == records.end()) continue;
                bool ring = false;
                for (const Link& l : g.nodes[last].ends[1 - (x & 1)]) ring = ring || l.to == first;
                const string back = flip(part);
                for (const size_t i : it->second) if (!out.spare[i] && (contigs[i] == part || contigs[i] == back) && !ring && settled(first, static_cast<int>(c.walk[0] & 1))) {
                    out.spare[i] = contigs[i] == part ? 1 : 2;
                    met = true;
                    for (size_t j = 0; j <= n; ++j) gone[c.walk[j] >> 1] = 1;
                }
                if (met) break;
            }
        }
    }
    for (Copy& c : copies) {
        const bool made = c.seed != UINT32_MAX;
        if (made && !madeAt.count(c.seed)) { ++st.unwritten; continue; }   // too short a record even with its copies
        ++st.copies;
        ++(c.ended ? st.ended : c.cut ? st.cut : st.whole);
        st.none += c.text.empty();
        st.letters += c.text.size();
        st.open += c.open.size();
        for (const Open& o : c.open) st.otherwise += o.chance;
        st.changed += c.changed;
        if (c.text.empty()) continue;
        Row row;
        row.made = made;
        row.contig = made ? madeAt[c.seed] : c.at.contig;
        row.front = made ? c.end == 0 : c.at.front;
        row.length = c.text.size();
        row.full = c.full;
        row.changed = c.changed;
        row.walk = std::move(c.walk);
        row.open = std::move(c.open);
        row.goes = std::move(c.goes);
        row.text = std::move(c.text);
        out.rows.push_back(std::move(row));
    }
    st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
    return out;
}

void logStats(const Stats& s) {
    std::fprintf(stderr, "[own-copy] pieces=%zu copies=%zu whole=%zu cut=%zu letters=%zu open=%zu changed=%zu made=%zu unwritten=%zu ended=%zu none=%zu rate=%.1e seconds=%.1f%s\n",
                 s.pieces, s.copies, s.whole, s.cut, s.letters, s.open, s.changed, s.made, s.unwritten, s.ended, s.none, s.rate, s.seconds, env::on("TESSERACT_OWN_SHARE", false) ? (" of_the_other=" + std::to_string(std::lround(s.otherwise))).c_str() : "");
    for (const Learned* l : {&s.learned, &s.learnedShort})
        std::fprintf(stderr, "[own-copy] learned %s: error=%.2e shape=%.2f differ=%.2e spread=%.4f scale=%.3f widest=%.0f\n", l == &s.learned ? "behind k-1 letters" : "behind a short word",
                     l->error, l->shape, l->differ, l->spread, l->scale, l->widest);
}

// ---- as the last step of a run ------------------------------------------------------------------

bool meets(const string& record, size_t k) { return record.size() >= 2 * k && record.compare(0, k - 1, record, record.size() - (k - 1), k - 1) == 0; }
string turn(const string& record, size_t k) { return record + record.substr(meets(record, k) ? k - 1 : 0, k); }

Result toRecords(const UnitigGraph& g, vector<EmitPiece>& pieces, const vector<char>& foreign, size_t least, const Reads& reads, int threads, const vector<char>& ring, int forks) {
    const size_t K = static_cast<size_t>(g.k());
    vector<size_t> live;
    vector<string> texts;
    for (size_t i = 0; i < pieces.size(); ++i) {
        const EmitPiece& p = pieces[i];
        if (p.drop) continue;
        live.push_back(i);
        texts.push_back(p.tag.find("_circular") != string::npos || (i < ring.size() && ring[i] && meets(p.seq, K)) ? turn(p.seq, K) : p.seq);
    }
    Result r = run(g, texts, least, reads, threads, foreign, forks);
    for (size_t j = 0; j < live.size(); ++j) {
        EmitPiece& p = pieces[live[j]];
        p.ownFront = r.contigs[j].front;
        p.ownBack = r.contigs[j].back;
    }
    if (!r.spare.empty()) {
        vector<char> spare(pieces.size(), 0);
        for (size_t j = 0; j < live.size(); ++j) spare[live[j]] = r.spare[j];
        r.spare.swap(spare);
    }
    for (Row& w : r.rows) {
        if (w.made) continue;
        EmitPiece& p = pieces[w.contig = live[w.contig]];
        if (w.length < w.full || w.changed) p.ownExact = false;
        if (w.front) for (size_t i = w.walk.size(); i-- > 0;) p.ownFrontWalk.push_back(w.walk[i] ^ 1);
        else p.ownBackWalk = w.walk;
    }
    return r;
}

vector<GfaPath> madePaths(const Result& r, const vector<string>& names) {
    vector<GfaPath> out;
    vector<char> exact(r.made.size(), 1);
    for (size_t i = 0; i < r.made.size(); ++i) out.push_back(GfaPath{names[i], {static_cast<uint64_t>(r.made[i].unitig) << 1}, {}});
    for (const Row& w : r.rows) {
        if (!w.made) continue;
        if (w.length < w.full || w.changed) exact[w.contig] = 0;
        vector<uint64_t>& o = out[w.contig].oriented;
        if (!w.front) { o.insert(o.end(), w.walk.begin(), w.walk.end()); continue; }
        vector<uint64_t> turned;
        for (size_t i = w.walk.size(); i-- > 0;) turned.push_back(w.walk[i] ^ 1);
        o.insert(o.begin(), turned.begin(), turned.end());
    }
    size_t kept = 0;
    for (size_t i = 0; i < out.size(); ++i) if (exact[i]) { out[i].gaps.assign(out[i].oriented.size(), 0); if (kept != i) out[kept] = std::move(out[i]); ++kept; }
    out.resize(kept);
    return out;
}

vector<OpenRow> openRows(const Result& r, const vector<EmitPiece>& pieces, const vector<string>& madeNames, bool small) {
    vector<OpenRow> out;
    for (const Row& w : r.rows) {
        const size_t size = w.made ? r.made[w.contig].text.size() : pieces[w.contig].length(), m = w.open.size();
        for (size_t i = 0; i < m; ++i) {
            const Open& o = w.open[w.front ? m - 1 - i : i];
            const size_t at = w.front ? w.length - 1 - o.at : size - w.length + o.at;
            const bool likely = o.chance > 0.5;        // the other letter is the most probable one
            auto shown = [&](char c) { return w.front ? flip(string(1, c))[0] : c; };
            char row[160];
            const char best = shown(likely && o.other != 'N' ? o.other : o.written);
            if (small && best != 'N') std::snprintf(row, sizeof(row), "\t%zu\tguess\t%c\t%c\t%.4g\t%u\t%u\t%u", at, best, best, likely && o.other != 'N' ? 1 - o.chance : o.chance, o.forWritten + o.forOther, likely ? o.forOther : o.forWritten, likely ? o.forOther : o.forWritten);
            else std::snprintf(row, sizeof(row), "\t%zu\tmasked\t%c\t%c\t%.4g\t%u\t%u\t%u", at, shown(o.written), shown(likely ? o.other : o.written), o.chance, o.forWritten + o.forOther, o.forWritten, likely ? o.forOther : o.forWritten);
            out.push_back({w.contig, w.made, w.front, (w.made ? madeNames[w.contig] : pieces[w.contig].name) + row, at, small ? best : 'N'});
        }
    }
    return out;
}

string moved(const string& row, const std::unordered_map<string, size_t>& before) {
    vector<string> cell;
    std::istringstream in(row);
    for (string c; std::getline(in, c, '\t');) cell.push_back(c);
    if (!row.empty() && row.back() == '\t') cell.emplace_back();
    const auto it = cell.size() < 5 ? before.end() : before.find(cell[0]);
    if (it == before.end() || it->second == 0) return row;
    string out;
    for (size_t i = 0; i < cell.size(); ++i) out += (i ? "\t" : "") + (i == 3 || i == 4 ? std::to_string(std::stoull(cell[i]) + it->second) : cell[i]);
    return out;
}

string table(const Result& r, const vector<EmitPiece>& pieces, const vector<string>& madeNames) {
    std::ostringstream o;
    o << "record\tside\tstart\tend\tpiece_letters\tsegments\tchanged\topen\n";      // [start, end) and the open letters: 0-based, in the record
    for (const Row& w : r.rows) {
        const size_t size = w.made ? r.made[w.contig].text.size() : pieces[w.contig].length();
        const size_t from = w.front ? 0 : size - w.length;
        o << (w.made ? madeNames[w.contig] : pieces[w.contig].name) << (w.front ? "\tfront\t" : "\tback\t") << from << '\t' << from + w.length << '\t' << w.full << '\t';
        const size_t n = w.walk.size();
        for (size_t i = 0; i < n; ++i) {
            const uint64_t s = w.front ? w.walk[n - 1 - i] ^ 1 : w.walk[i];
            o << (i ? "," : "") << (s >> 1) << (s & 1 ? '-' : '+');
        }
        o << '\t' << w.changed << '\t';
        const size_t m = w.open.size();
        for (size_t i = 0; i < m; ++i) o << (i ? "," : "") << (w.front ? w.length - 1 - w.open[m - 1 - i].at : from + w.open[i].at);
        o << (m ? "\n" : "-\n");
    }
    return o.str();
}

}  // namespace owncopy
}  // namespace ts
