#include "letter_rates.h"
#include "memory_plan.h"
#include "second_layer_parallel.h"
#include "sorted_parts.h"
#include "steady_sort.h"
#include "worker_pool.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <tuple>
#include <thread>
#include <utility>

namespace ts {
namespace {

void cells(const SequenceStore& reads, size_t r, int width, std::vector<uint32_t>& out) {
    const int len = static_cast<int>(reads.length(r));
    out.resize(static_cast<size_t>(len));
    auto doubtful = [&](int i) { return reads.confidentAt(r, static_cast<uint32_t>(i)) ? 0 : 1; };
    int sum = 0, n = 0;
    for (int i = 0; i < std::min(len, width); ++i) { sum += doubtful(i); ++n; }
    for (int i = 0; i < len; ++i) {
        if (i + width < len) { sum += doubtful(i + width); ++n; }
        if (i - width - 1 >= 0) { sum -= doubtful(i - width - 1); --n; }
        const int own = doubtful(i), beside = n > 1 ? ((sum - own) * 2 * width + (n - 1) / 2) / (n - 1) : own * 2 * width;
        out[static_cast<size_t>(i)] = static_cast<uint32_t>(own * (2 * width + 1) + beside);
    }
}

// A letter at which the depth dips: the words over it are shown by fewer reads than those before and behind it, and another
// letter in its place is shown by more.
struct Dip {
    Kmer word;                   // canonical, the letter in the middle
    uint32_t others = 0;
    int8_t better = 0;           // as `word` is written
};
struct Place {
    Kmer word;
    uint32_t others = 0;
    int8_t better = 0;
    bool turned = false;         // the better word is written the other way round
    uint32_t beside = 0;         // the word with the better letter
    uint32_t shown = 0, poor = 0, forward = 0;               // reads that show the word; whose letter is doubtful; that read it as written
    double ifWrong = 0, ifRight = 0;                         // log chances of their letters being doubtful or not as they are
    double odds = 0;             // log odds that the letter is wrong
};
struct Beside { uint32_t shown = 0, forward = 0; };          // the same over the reads with the better letter
double logSum(double a, double b) { const double m = std::max(a, b); if (std::isinf(m)) return m; return m + std::log(std::exp(a - m) + std::exp(b - m)); }

// Motifs mislead the reads of one direction, those of the other direction come from the far side and read well; a second version
// is read in both directions like the first. How often errors are of that kind, and how many of the other direction join in, is
// learned from the sample.
struct Direction {
    double oneWay = 0.5, joins = 0.02;
    // log chances of `f` of `h` forward: for an error of one direction; for a version read like the F of N reads beside it.
    // ways: choose(f, h) + log(1/2).
    double error(double f, double h, double ways) const {
        const double in = std::log1p(-joins), out = std::log(joins);
        return ways + logSum(f * in + (h - f) * out, (h - f) * in + f * out);
    }
    static double like(double f, double h, double F, double N) {
        auto beta = [](double x, double y) { return std::lgamma(x) + std::lgamma(y) - std::lgamma(x + y); };
        return choose(f, h) + beta(f + F + 1, h - f + N - F + 1) - beta(F + 1, N - F + 1);
    }
    static double choose(double f, double h) { return std::lgamma(h + 1) - std::lgamma(f + 1) - std::lgamma(h - f + 1); }
};

// How many reads show a word, given that `floor` or more do. Errors: every place has its own rate, from a beta distribution (0+, rate),
// the higher the steeper, and one curve holds for all depths. Second versions: a mixture of shares of the depth, from `floor`
// reads (a thinner one cannot be assembled) up to the half, with weights of their own for every class of depth; one more version
// than were seen may stand anywhere.
class Numbers {
public:
    static constexpr int kShares = 15;                       // the last one: anywhere up to the half
    struct Cell { double h, n; int depth; double at[kShares]; };       // at: chances by share
    Numbers(uint32_t floor) : floor_(floor) {}
    int cellOf(double h, double others) {
        h = std::max<double>(floor_, h);
        const double all = h + std::max(h, others), n = std::max(2 * h, all <= 32 ? all : std::round(32 * std::pow(1.05, std::round(std::log(all / 32) / std::log(1.05)))));
        const auto [it, isNew] = index_.try_emplace({h, n}, static_cast<int>(cells.size()));
        if (isNew) {
            Cell c;
            c.h = h;
            c.n = n;
            c.depth = static_cast<int>(std::round(std::log(n) / std::log(1.25)));
            depths = std::max(depths, c.depth + 1);
            c.at[kShares - 1] = 1 / std::max(1.0, std::floor(n / 2) - floor_ + 1);
            for (int s = 0; s + 1 < kShares; ++s) {
                const double least = std::min(0.5, floor_ / n), p = std::exp(std::log(least) + (std::log(0.5) - std::log(least)) * s / (kShares - 2));
                auto chance = [&](double x) { return std::exp(std::lgamma(n + 1) - std::lgamma(x + 1) - std::lgamma(n - x + 1) + x * std::log(p) + (n - x) * std::log1p(-p)); };
                double unseen = 0;
                for (uint32_t x = 0; x < floor_; ++x) unseen += chance(x) + chance(n - x);
                c.at[s] = (chance(h) + (2 * h < n ? chance(n - h) : 0)) / std::max(1e-9, 1 - unseen);
            }
            cells.push_back(c);
        }
        return it->second;
    }
    // Log chance of every cell for an error. By the ratios of neighbours: one less the chances of 0 and 1 would be the
    // difference of two numbers that are nearly equal, and rounding would make up the rest.
    std::vector<double> errors(double rate) const {
        constexpr double a = 1e-3;                           // 0+: most places hardly ever err
        std::map<double, std::vector<double>> curves;
        std::vector<double> out;
        for (const Cell& c : cells) {
            std::vector<double>& curve = curves[c.n];
            if (curve.empty()) {
                double log = 0, sum = 0;
                for (double x = floor_; x < c.n; ++x) { curve.push_back(log); sum = x == floor_ ? log : logSum(sum, log); log += std::log((c.n - x) * (x + a) / ((x + 1) * (c.n - x - 1 + rate))); }
                curve.push_back(log);
                sum = logSum(sum, log);
                for (double& y : curve) y -= sum;
            }
            out.push_back(curve[static_cast<size_t>(c.h) - floor_]);
        }
        return out;
    }
    std::vector<Cell> cells;
    int depths = 0;

private:
    uint32_t floor_;
    std::map<std::pair<double, double>, int> index_;
};

// The words of a read, in both directions; none where it holds an N.
struct Words {
    std::vector<Kmer> word;
    std::vector<int> codes;
    std::vector<uint32_t> depth;                             // what `value` says of the canonical word, by `table`
    template <class Value> int of(const SequenceStore& reads, size_t r, int k, const KmerTable& table, Value&& value) {
        const int len = static_cast<int>(reads.length(r)), m = len - k + 1;
        if (m < 1) return 0;
        word.assign(static_cast<size_t>(m), Kmer());
        depth.assign(static_cast<size_t>(m), 0);
        codes.assign(static_cast<size_t>(len), -1);
        if (key_.size() < static_cast<size_t>(m)) { key_.resize(static_cast<size_t>(m)); at_.resize(static_cast<size_t>(m)); }
        seen_ = 0;
        Kmer f = 0;
        int run = 0;
        for (int i = 0; i < len; ++i) {
            const int c = codes[static_cast<size_t>(i)] = reads.baseAt(r, static_cast<uint32_t>(i));
            if (c < 0) { run = 0; f = 0; continue; }
            f = pushBack(f, c, k);
            if (++run < k) continue;
            const size_t j = static_cast<size_t>(i - k + 1);
            word[j] = f;
            key_[seen_] = canonical(f, k);
            at_[seen_] = static_cast<uint32_t>(j);
            table.prefetch(key_[seen_++]);                   // the table is larger than any cache: the words of a read are fetched together
        }
        for (size_t x = 0; x < seen_; ++x) table.prefetchWord(key_[x]);
        for (size_t x = 0; x < seen_; ++x) depth[at_[x]] = value(key_[x]);
        return m;
    }

private:
    std::vector<Kmer> key_;
    std::vector<uint32_t> at_;
    size_t seen_ = 0;
};

template <class F> void inThreads(int threads, F&& f) {
    WorkerPool pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(f, t);
    f(0);
    for (auto& t : pool) t.join();
}

// The second step of rewriteSharedErrors() for --meta (memplan::lean()), where all that the reads say of the places, twice while it is sorted, was the
// largest thing in memory: 5.8 GB each time in a sample of 5 GB. The words beside, which are the deeper ones, are only counted. What a read says of a place
// is one of a few values, for both chances follow from the number of doubtful letters beside the letter: 8 bytes. Every thread's list is sorted where it is,
// and the places are gone through a few at a time over all lists, so that there is no second copy. The logs of a place are added in the order of the
// other way (by the chances, then by the letter's own class): its sums are the same to the last bit.
void sayInLittle(const SequenceStore& reads, int k, int threads, const LetterRates& letters, const KmerTable& placeOf, std::vector<Place>& places, std::vector<Beside>& beside) {
    const bool qualities = reads.hasConfidence();
    const int half = k / 2;
    // The values in their order; equals have one number.
    std::vector<std::pair<float, float>> value{{0.0f, 0.0f}};        // if right, if wrong
    std::vector<uint16_t> numberOf{0};                                // by the doubtful letters beside
    if (letters.width) {
        std::vector<std::pair<float, float>> by;
        for (size_t m = 0; m < letters.doubtful[0].size(); ++m) by.push_back({static_cast<float>(letters.doubtful[0][m]), static_cast<float>(letters.doubtful[1][m])});
        value = by;
        ::steady::sort(value.begin(), value.end());
        value.erase(std::unique(value.begin(), value.end()), value.end());
        numberOf.clear();
        for (const auto& x : by) numberOf.push_back(static_cast<uint16_t>(std::lower_bound(value.begin(), value.end(), x) - value.begin()));      // 65 of them now
    }
    std::vector<std::atomic<uint32_t>> shown(2 * places.size()), forward(2 * places.size());        // by the number that placeOf gives, less one
    std::vector<std::vector<uint64_t>> said(static_cast<size_t>(threads));                           // place, number of the values, doubtful
    inThreads(threads, [&](int tid) {
        Words w;
        std::vector<uint32_t> cell;
        std::vector<uint64_t>& mine = said[static_cast<size_t>(tid)];
        for (size_t r = static_cast<size_t>(tid); r < reads.size(); r += static_cast<size_t>(threads)) {
            const int m = w.of(reads, r, k, placeOf, [&](const Kmer& x) { return placeOf.get(x); });
            bool asked = false;
            for (int j = 0; j < m; ++j) {
                if (!w.depth[static_cast<size_t>(j)]) continue;
                const uint32_t about = w.depth[static_cast<size_t>(j)] - 1;
                shown[about].fetch_add(1, std::memory_order_relaxed);
                if (canonical(w.word[static_cast<size_t>(j)], k) == w.word[static_cast<size_t>(j)]) forward[about].fetch_add(1, std::memory_order_relaxed);
                if (!qualities || (about & 1)) continue;
                if (!asked && letters.width) cells(reads, r, letters.width, cell);
                asked = true;
                const size_t at = static_cast<size_t>(j + half), number = letters.width ? numberOf[cell[at] % numberOf.size()] : 0;
                mine.push_back(static_cast<uint64_t>(about / 2) << 16 | number << 1 | (reads.confidentAt(r, static_cast<uint32_t>(at)) ? 0 : 1));
            }
        }
        ::steady::sort(mine.begin(), mine.end());
    });
    for (size_t i = 0; i < places.size(); ++i) { places[i].shown = shown[2 * i]; places[i].forward = forward[2 * i]; }
    for (size_t i = 0; i < beside.size(); ++i) beside[i] = {shown[2 * i + 1], forward[2 * i + 1]};
    if (!qualities) return;
    std::vector<double> ifRight, ifWrong;                             // by number and class
    for (const auto& [right, wrong] : value) for (const bool poor : {false, true}) { ifRight.push_back(std::log(poor ? right : 1 - right)); ifWrong.push_back(std::log(poor ? wrong : 1 - wrong)); }
    constexpr size_t kAtOnce = 256;
    secondlayer::parallel((places.size() + kAtOnce - 1) / kAtOnce, threads, [&](size_t part) {
        std::vector<uint64_t> here;
        for (const auto& all : said) {
            const auto from = std::lower_bound(all.begin(), all.end(), static_cast<uint64_t>(part * kAtOnce) << 16);
            here.insert(here.end(), from, std::lower_bound(from, all.end(), static_cast<uint64_t>((part + 1) * kAtOnce) << 16));
        }
        ::steady::sort(here.begin(), here.end());
        for (const uint64_t x : here) {
            Place& p = places[x >> 16];
            p.poor += x & 1;
            p.ifWrong += ifWrong[x & 65535];
            p.ifRight += ifRight[x & 65535];
        }
    });
}

}  // namespace

void LetterRates::of(const SequenceStore& reads, size_t r, std::vector<double>& out) const {
    out.assign(reads.length(r), flat);
    if (!width) return;
    thread_local std::vector<uint32_t> cell;
    cells(reads, r, width, cell);
    for (size_t i = 0; i < cell.size(); ++i) out[i] = rate[cell[i]];
}
void LetterRates::own(const SequenceStore& reads, size_t r, std::vector<double>& ifRight, std::vector<double>& ifWrong) const {
    ifRight.assign(reads.length(r), 0);
    ifWrong.assign(reads.length(r), 0);
    if (!width) return;
    thread_local std::vector<uint32_t> cell;
    cells(reads, r, width, cell);
    const size_t n = doubtful[0].size();
    for (size_t i = 0; i < cell.size(); ++i) { const size_t m = cell[i] % n; ifRight[i] = doubtful[0][m]; ifWrong[i] = doubtful[1][m]; }
}
double LetterRates::least() const { return rate.empty() ? flat : *std::min_element(rate.begin(), rate.end()); }
double LetterRates::most() const { return rate.empty() ? flat : *std::max_element(rate.begin(), rate.end()); }

LetterRates learnLetters(const SequenceStore& reads, const KmerTable& solid, int k, int threads, double flat) {
    LetterRates out;
    out.flat = out.mean = flat;
    if (!reads.hasConfidence()) return out;
    constexpr int kWidths = 6;                               // 1, 2, 4 .. 32 letters on either side
    struct Count { double seen = 0, wrong = 0; };
    using Table = std::vector<Count>;
    std::vector<std::vector<Table>> tables(static_cast<size_t>(threads), std::vector<Table>(kWidths));
    auto worker = [&](int tid) {
        std::vector<Table>& mine = tables[static_cast<size_t>(tid)];
        for (int w = 0; w < kWidths; ++w) mine[static_cast<size_t>(w)].resize(static_cast<size_t>(2 * (2 << w) + 2));
        std::vector<uint32_t> cell[kWidths];
        std::vector<std::pair<int, bool>> said;              // letters behind a trusted word, and whether they are wrong
        Words trusted;
        for (size_t r = static_cast<size_t>(tid); r < reads.size(); r += static_cast<size_t>(threads)) {
            const int len = static_cast<int>(reads.length(r));
            said.clear();
            trusted.of(reads, r, k, solid, [&](const Kmer& x) { return solid.contains(x) ? 1 : 0; });
            Kmer f = 0;
            int run = 0;
            bool before = false;
            for (int i = 0; i < len; ++i) {
                const int c = reads.baseAt(r, static_cast<uint32_t>(i));
                if (c < 0) { run = 0; f = 0; before = false; continue; }
                const Kmer last = f;
                f = pushBack(f, c, k);
                if (++run < k) continue;
                const bool now = trusted.depth[static_cast<size_t>(i - k + 1)] != 0;
                if (before && now) said.push_back({i, false});
                else if (before) {
                    bool replaced = false;
                    for (int b = 0; b < 4 && !replaced; ++b) replaced = b != c && solid.contains(canonical(pushBack(last, b, k), k));
                    if (replaced) said.push_back({i, true});
                }
                before = now;
            }
            if (said.empty()) continue;
            for (int w = 0; w < kWidths; ++w) {
                cells(reads, r, 1 << w, cell[w]);
                for (const auto& [i, wrong] : said) { Count& y = mine[static_cast<size_t>(w)][cell[w][static_cast<size_t>(i)]]; ++y.seen; y.wrong += wrong; }
            }
        }
    };
    WorkerPool pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(worker, t);
    worker(0);
    for (auto& t : pool) t.join();
    double best = -std::numeric_limits<double>::infinity();
    for (int w = 0; w < kWidths; ++w) {                      // the width that tells most, by likelihood
        Table sum(tables[0][static_cast<size_t>(w)].size());
        for (const auto& t : tables) for (size_t i = 0; i < sum.size(); ++i) { sum[i].seen += t[static_cast<size_t>(w)][i].seen; sum[i].wrong += t[static_cast<size_t>(w)][i].wrong; }
        Count all;
        double fit = 0;
        for (const Count& y : sum) {
            all.seen += y.seen;
            all.wrong += y.wrong;
            if (y.wrong > 0) fit += y.wrong * std::log(y.wrong / y.seen);
            if (y.seen > y.wrong) fit += (y.seen - y.wrong) * std::log1p(-y.wrong / y.seen);
        }
        if (all.seen <= 0 || fit <= best) continue;
        best = fit;
        out.width = 1 << w;
        const double mean = out.mean = all.wrong / all.seen;
        out.rate.resize(sum.size());
        for (size_t i = 0; i < sum.size(); ++i) out.rate[i] = (sum[i].wrong + mean) / (sum[i].seen + 1);
        const size_t n = sum.size() / 2;
        for (const int wrong : {0, 1}) {
            auto of = [&](size_t i) { return wrong ? sum[i].wrong : sum[i].seen - sum[i].wrong; };
            double poor = 0, total = 0;
            for (size_t m = 0; m < n; ++m) { poor += of(n + m); total += of(m) + of(n + m); }
            const double overall = (poor + 0.5) / (total + 1);
            out.doubtful[wrong].resize(n);
            for (size_t m = 0; m < n; ++m) out.doubtful[wrong][m] = std::min(1 - 1e-6, std::max(1e-6, (of(n + m) + overall) / (of(m) + of(n + m) + 1)));
        }
    }
    return out;
}

SharedErrors rewriteSharedErrors(SequenceStore& reads, const KmerTable& solid, int k, int threads, const LetterRates& letters, uint32_t floor, double lossRatio) {
    SharedErrors out;
    if (!(k & 1) || solid.size() == 0) return out;
    const auto began = std::chrono::steady_clock::now();
    threads = std::max(1, threads);
    const int half = k / 2;
    // 1. Where does the depth dip, and which letter is shown by more reads there?
    std::vector<std::vector<Dip>> found(static_cast<size_t>(threads));
    inThreads(threads, [&](int tid) {
        std::vector<Dip>& mine = found[static_cast<size_t>(tid)];
        Words w;
        for (size_t r = static_cast<size_t>(tid); r < reads.size(); r += static_cast<size_t>(threads)) {
            const int m = w.of(reads, r, k, solid, [&](const Kmer& x) { return solid.get(x); }), len = m + k - 1;
            const std::vector<uint32_t>& depth = w.depth;
            for (int p = half; m && p + half < len; ++p) {
                const uint32_t own = depth[static_cast<size_t>(p - half)];
                if (!own) continue;
                // The words over the letter; the word before and the word behind them where the read goes that far.
                const int a = std::max(0, p - k + 1), b = std::min(m - 1, p), was = w.codes[static_cast<size_t>(p)];
                const bool before = p - k >= 0, behind = p + 1 < m;
                if (!before && !behind) continue;
                const uint32_t flank = std::min(before ? depth[static_cast<size_t>(p - k)] : UINT32_MAX, behind ? depth[static_cast<size_t>(p + 1)] : UINT32_MAX);
                bool dips = flank > own;
                for (int j = a; j <= b && dips; ++j) dips = depth[static_cast<size_t>(j)] > 0 && depth[static_cast<size_t>(j)] < flank;
                if (!dips) continue;
                auto with = [&](int j, int c) {               // word j with c for the letter
                    Kmer x = w.word[static_cast<size_t>(j)];
                    const int behindIt = j + k - 1 - p;
                    x.w[static_cast<size_t>(behindIt >> 5)] ^= static_cast<uint64_t>((was ^ c) & 3) << ((behindIt & 31) * 2);
                    return solid.get(canonical(x, k));
                };
                uint32_t most = 0, second = 0;
                int best = -1;
                for (int c = 0; c < 4; ++c) {
                    if (c == was) continue;
                    const uint32_t n = with(p - half, c);
                    if (n > most) { second = most; most = n; best = c; } else second = std::max(second, n);
                }
                bool holds = most > own && second < most;
                for (int j = a; j <= b && holds; ++j) holds = with(j, best) > depth[static_cast<size_t>(j)];
                if (!holds) continue;
                const Kmer x = w.word[static_cast<size_t>(p - half)], y = canonical(x, k);
                mine.push_back({y, most, static_cast<int8_t>(y == x ? best : 3 - best)});
            }
        }
    });
    std::vector<Dip> dips = sortedParts(found, threads, [](const Dip& a, const Dip& b) { return a.word == b.word ? (a.others != b.others ? a.others > b.others : a.better < b.better) : a.word < b.word; }, true);
    std::vector<Place> places;
    KmerTable placeOf;                                       // 2 i + 1: place i; 2 i + 2: the word beside, i
    for (const Dip& d : dips) if (places.empty() || !(places.back().word == d.word)) { Place p; p.word = d.word; p.others = d.others; p.better = d.better; places.push_back(p); }
    std::vector<Dip>().swap(dips);
    std::vector<Beside> beside;
    placeOf.reserve(2 * places.size());
    for (size_t i = 0; i < places.size(); ++i) placeOf.put(places[i].word, static_cast<uint32_t>(2 * i + 1));
    for (Place& p : places) {
        Kmer x = p.word;
        uint64_t& bits = x.w[static_cast<size_t>(half >> 5)];
        const int at = (half & 31) * 2;
        bits = (bits & ~(uint64_t{3} << at)) | (static_cast<uint64_t>(p.better) << at);
        p.turned = !(canonical(x, k) == x);
        x = canonical(x, k);
        uint32_t n = placeOf.get(x);
        if (n & 1) { p.beside = UINT32_MAX; continue; }      // the better word is in doubt itself: nothing to measure by
        if (!n) { beside.push_back({}); n = static_cast<uint32_t>(2 * beside.size()); placeOf.put(x, n); }
        p.beside = n / 2 - 1;
    }

    // 2. Are the letters of the reads that show the word worse than those of the reads that show the other letter? Wrong letters
    // are, in proportion to the rates; a second version is read as well as the first, also where all letters are poor.
    const bool qualities = reads.hasConfidence();
    struct Said { uint32_t about; float ifRight, ifWrong; bool poor, forward; };
    std::vector<std::vector<Said>> said(static_cast<size_t>(threads));
    if (!places.empty() && memplan::lean()) sayInLittle(reads, k, threads, letters, placeOf, places, beside);
    else if (!places.empty()) inThreads(threads, [&](int tid) {
        Words w;
        std::vector<double> right, wrong;
        for (size_t r = static_cast<size_t>(tid); r < reads.size(); r += static_cast<size_t>(threads)) {
            const int m = w.of(reads, r, k, placeOf, [&](const Kmer& x) { return placeOf.get(x); });
            bool asked = false;
            for (int j = 0; j < m; ++j) {
                if (!w.depth[static_cast<size_t>(j)]) continue;
                if (!asked) { letters.own(reads, r, right, wrong); asked = true; }
                const size_t at = static_cast<size_t>(j + half);
                said[static_cast<size_t>(tid)].push_back({w.depth[static_cast<size_t>(j)] - 1, static_cast<float>(right[at]), static_cast<float>(wrong[at]), qualities && !reads.confidentAt(r, static_cast<uint32_t>(at)),
                                                         canonical(w.word[static_cast<size_t>(j)], k) == w.word[static_cast<size_t>(j)]});
            }
        }
    });
    {   // summed in one order whatever the number of threads
        const std::vector<Said> all = sortedParts(said, threads, [](const Said& a, const Said& b) { return std::tie(a.about, a.ifRight, a.ifWrong, a.poor) < std::tie(b.about, b.ifRight, b.ifWrong, b.poor); });
        for (const Said& s : all) {
            if (s.about & 1) { Beside& b = beside[s.about / 2]; ++b.shown; b.forward += s.forward; continue; }
            Place& p = places[s.about / 2];
            ++p.shown;
            p.poor += s.poor;
            p.forward += s.forward;
            if (!qualities) continue;
            p.ifWrong += std::log(s.poor ? s.ifWrong : 1 - s.ifWrong);
            p.ifRight += std::log(s.poor ? s.ifRight : 1 - s.ifRight);
        }
    }
    // What the letters and the directions say. One version in 1 + lossRatio is read in its own way (a motif, a dip), any share
    // of doubtful letters or of directions as likely as another: without that, many reads of one version would add up to a
    // certainty that they do not give.
    struct Asked { size_t place; int cell; uint32_t count; double letters, sameWay, version; };
    std::vector<Asked> asked;
    struct Forward { double f, h, ways; };                   // so many of so many reads forward: places with few reads share them
    std::vector<Forward> forwards;
    std::map<std::pair<uint32_t, uint32_t>, uint32_t> forwardOf;
    Numbers numbers(std::max<uint32_t>(1, floor));
    const double odd = 1 / (1 + lossRatio);
    for (size_t i = 0; i < places.size(); ++i) {
        const Place& p = places[i];
        places[i].odds = -700;
        if (p.beside == UINT32_MAX || !p.shown) continue;
        const Beside& b = beside[p.beside];
        const double h = p.shown, d = p.poor, F = p.turned ? b.shown - b.forward : b.forward;
        const double any = std::lgamma(d + 1) + std::lgamma(h - d + 1) - std::lgamma(h + 2);
        Asked a;
        a.place = i;
        a.cell = numbers.cellOf(h, p.others);
        const auto [known, isNew] = forwardOf.try_emplace({p.forward, p.shown}, static_cast<uint32_t>(forwards.size()));
        if (isNew) forwards.push_back({static_cast<double>(p.forward), h, Direction::choose(p.forward, h) + std::log(0.5)});
        a.count = known->second;
        a.letters = qualities ? p.ifWrong - logSum(std::log1p(-odd) + p.ifRight, std::log(odd) + any) : 0;
        a.sameWay = Direction::like(p.forward, h, F, b.shown);
        a.version = logSum(std::log1p(-odd) + a.sameWay, std::log(odd) - std::log(h + 1));
        asked.push_back(a);
    }
    // Two kinds of errors that reads share: chance, two reads that err alike by accident, in any direction; and hot spots, that
    // fall off slowly and mostly mislead the reads of one direction. With second versions there are three kinds of places. How
    // many of each stand in every class of depth, and where the versions stand, by expectation and maximization, for every pair
    // of curves. Where the places are few, pairs that differ much explain them nearly as well; what they say of a place is
    // weighed by how likely they are, so that it is certain only where they agree.
    struct Fit { double likelihood = -std::numeric_limits<double>::infinity(), chance = 0, hot = 0, versions = 0; Direction direction; std::vector<double> odds; };
    const size_t depths = static_cast<size_t>(numbers.depths), shares = Numbers::kShares;
    auto fitWith = [&](double chance, double hot, int helpers) {
        constexpr int kRounds = 200;
        Fit fit;
        fit.chance = chance;
        fit.hot = hot;
        fit.odds.resize(asked.size());
        const std::vector<Numbers::Cell>& cells = numbers.cells;
        const std::vector<double> byChance = numbers.errors(chance), byHot = numbers.errors(hot);
        std::vector<double> weight(depths * shares, 1.0 / shares), kinds(depths * 3, 1.0 / 3), inCell(cells.size()), logKinds(kinds.size()), oneWayOf(forwards.size());
        struct Said { double sum, accident, s, v, byOne; };                 // of a place in this round
        constexpr size_t kPart = 512;
        const size_t parts = (asked.size() + kPart - 1) / kPart;
        std::vector<Said> said(helpers > 1 ? asked.size() : kPart);
        for (int round = 0; round < kRounds; ++round) {
            for (size_t i = 0; i < cells.size(); ++i) { double s = 0; for (size_t x = 0; x < shares; ++x) s += weight[static_cast<size_t>(cells[i].depth) * shares + x] * cells[i].at[x]; inCell[i] = std::log(std::max(1e-300, s)); }
            std::vector<double> versionsIn(cells.size(), 0), counted(depths * 3, 1.0 / 3);
            double likelihood = 0, spots = 1, oneWay = 0.5, letters1 = 1, joined = 0.02;      // the start counts as one place
            for (size_t i = 0; i < kinds.size(); ++i) logKinds[i] = std::log(kinds[i]);
            for (size_t i = 0; i < forwards.size(); ++i) oneWayOf[i] = std::log(fit.direction.oneWay) + fit.direction.error(forwards[i].f, forwards[i].h, forwards[i].ways);
            const double noWay = std::log1p(-fit.direction.oneWay);
            auto weigh = [&](size_t part, Said* out) {
                for (size_t i = part * kPart; i < std::min(asked.size(), (part + 1) * kPart); ++i, ++out) {
                    const Asked& a = asked[i];
                    const size_t c = static_cast<size_t>(a.cell), depth = static_cast<size_t>(cells[c].depth) * 3;
                    const double one = oneWayOf[a.count], both = logSum(one, noWay + a.sameWay);
                    const double accident = logKinds[depth] + byChance[c] + a.sameWay + a.letters, spot = logKinds[depth + 1] + byHot[c] + both + a.letters;
                    const double version = logKinds[depth + 2] + inCell[c] + a.version, wrong = logSum(accident, spot), sum = logSum(wrong, version);
                    fit.odds[i] = wrong - version;
                    const double s = std::exp(spot - sum);
                    *out = {sum, std::exp(accident - sum), s, std::exp(version - sum), s * std::exp(one - both)};
                }
            };
            auto add = [&](size_t part, const Said* x) {      // in the order of the places: sums of rounded numbers depend on it
                for (size_t i = part * kPart; i < std::min(asked.size(), (part + 1) * kPart); ++i, ++x) {
                    const size_t c = static_cast<size_t>(asked[i].cell), depth = static_cast<size_t>(cells[c].depth) * 3;
                    const Forward& f = forwards[asked[i].count];
                    likelihood += x->sum;
                    counted[depth] += x->accident;
                    counted[depth + 1] += x->s;
                    counted[depth + 2] += x->v;
                    versionsIn[c] += x->v;
                    spots += x->s;
                    oneWay += x->byOne;
                    letters1 += x->byOne * f.h;
                    joined += x->byOne * std::min<double>(f.f, f.h - f.f);
                }
            };
            if (helpers > 1) {
                secondlayer::parallel(parts, helpers, [&](size_t part) { weigh(part, &said[part * kPart]); });
                for (size_t part = 0; part < parts; ++part) add(part, &said[part * kPart]);
            } else {
                for (size_t part = 0; part < parts; ++part) { weigh(part, said.data()); add(part, said.data()); }
            }
            const bool done = round > 5 && std::fabs(likelihood - fit.likelihood) < 0.05;
            fit.likelihood = likelihood;
            if (done) break;
            fit.versions = 0;
            for (size_t d = 0; d < depths; ++d) {
                const double all = counted[3 * d] + counted[3 * d + 1] + counted[3 * d + 2];
                fit.versions += counted[3 * d + 2] - 1.0 / 3;
                for (size_t x = 0; x < 3; ++x) kinds[3 * d + x] = counted[3 * d + x] / all;
            }
            std::vector<double> next(weight.size(), 1.0 / shares);
            for (size_t d = 0; d < depths; ++d) next[(d + 1) * shares - 1] = 1;
            for (size_t i = 0; i < cells.size(); ++i) for (size_t x = 0; x < shares; ++x) {
                const size_t w = static_cast<size_t>(cells[i].depth) * shares + x;
                next[w] += versionsIn[i] * weight[w] * cells[i].at[x] / std::exp(inCell[i]);
            }
            for (size_t d = 0; d < depths; ++d) { double s = 0; for (size_t x = 0; x < shares; ++x) s += next[d * shares + x]; for (size_t x = 0; x < shares; ++x) weight[d * shares + x] = next[d * shares + x] / s; }
            fit.direction.oneWay = std::min(0.999, std::max(0.001, oneWay / spots));
            fit.direction.joins = std::min(0.2, std::max(1e-4, joined / letters1));
        }
        return fit;
    };
    // The pairs of curves as powers of two, first all over (chance steeper than hot spots), then ever closer around the best.
    std::map<std::pair<double, double>, Fit> fits;
    auto ask = [&](const std::vector<std::pair<double, double>>& pairs) {
        std::vector<std::pair<double, double>> ahead;
        for (const auto& x : pairs) if (x.first > x.second && !fits.count(x)) ahead.push_back(x);
        std::vector<Fit> done(ahead.size());
        std::atomic<size_t> next{0};
        const int helpers = ahead.empty() ? 1 : std::max(1, threads / static_cast<int>(ahead.size()));       // fewer curves than threads
        inThreads(threads, [&](int) { for (size_t i; (i = next++) < ahead.size();) done[i] = fitWith(std::pow(2.0, ahead[i].first), std::pow(2.0, ahead[i].second), helpers); });
        for (size_t i = 0; i < ahead.size(); ++i) fits[ahead[i]] = std::move(done[i]);
    };
    Fit fit;
    if (!asked.empty()) {
        std::vector<std::pair<double, double>> pairs;
        for (int x = 5; x <= 13; ++x) for (int y = 0; y <= 7; ++y) pairs.push_back({x, y});
        ask(pairs);
        for (const double step : {0.5, 0.25}) {
            const auto best = std::max_element(fits.begin(), fits.end(), [](const auto& a, const auto& b) { return a.second.likelihood < b.second.likelihood; })->first;
            pairs.clear();
            for (const int x : {-1, 0, 1}) for (const int y : {-1, 0, 1}) pairs.push_back({best.first + x * step, best.second + y * step});
            ask(pairs);
        }
        double sum = -std::numeric_limits<double>::infinity();
        for (const auto& f : fits) { sum = logSum(sum, f.second.likelihood); if (f.second.likelihood > fit.likelihood) fit = f.second; }
        std::vector<double> version(asked.size(), 0), wrong(asked.size(), 0);
        for (const auto& f : fits) {
            const double w = std::exp(f.second.likelihood - sum);
            if (w < 1e-12) continue;
            for (size_t i = 0; i < asked.size(); ++i) {
                const double odds = std::max(-700.0, std::min(700.0, f.second.odds[i]));
                version[i] += w / (1 + std::exp(odds));
                wrong[i] += w / (1 + std::exp(-odds));
            }
        }
        for (size_t i = 0; i < asked.size(); ++i) places[asked[i].place].odds = std::log(std::max(1e-300, wrong[i])) - std::log(std::max(1e-300, version[i]));
    }
    out.chance = fit.chance;
    out.hot = fit.hot;
    out.oneWay = fit.direction.oneWay;
    out.joins = fit.direction.joins;
    out.places = places.size();
    out.versions = asked.empty() ? 0 : fit.versions / static_cast<double>(asked.size());

    // 3. A read that shows the whole word around the letter is written over when that word is wrong. One that ends or errs before
    // shows a part of it, and the same part may be right in another place, where a copy of a repeat begins or ends: it follows
    // the reads that show this part and the whole.
    std::vector<uint8_t> isWrong(places.size(), 0);
    for (size_t i = 0; i < places.size(); ++i) if (places[i].odds > std::log(lossRatio)) { isWrong[i] = 1; ++out.wrong; }
    if (!out.wrong) { out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count(); return out; }
    auto wrongPlace = [&](const Kmer& word) -> const Place* { const uint32_t tag = placeOf.get(word), n = (tag + 1) / 2; return (tag & 1) && isWrong[n - 1] ? &places[n - 1] : nullptr; };
    struct Fix {                                             // as the canonical word is written
        int8_t at = 0, was = 0, better = 0;
        uint32_t reads = 0;                                  // that show the wrong word around the letter
        auto key() const { return std::tie(at, was, better); }
    };
    struct Seen { Kmer word; Fix fix; };
    std::vector<std::vector<Seen>> seen(static_cast<size_t>(threads));
    inThreads(threads, [&](int tid) {
        Words w;
        for (size_t r = static_cast<size_t>(tid); r < reads.size(); r += static_cast<size_t>(threads)) {
            const int m = w.of(reads, r, k, placeOf, [&](const Kmer& x) { return wrongPlace(x) ? 1 : 0; });
            for (int j = 0; j < m; ++j) {
                if (!w.depth[static_cast<size_t>(j)]) continue;
                const int p = j + half;
                const Kmer x = w.word[static_cast<size_t>(j)];
                const int was = w.codes[static_cast<size_t>(p)], other = wrongPlace(canonical(x, k))->better, better = canonical(x, k) == x ? other : 3 - other;
                int from = j, to = j;                         // the words over the letter that hold no masked one
                while (from > 0 && from > p - k + 1 && w.codes[static_cast<size_t>(from - 1)] >= 0) --from;
                while (to + 1 < m && to < p && w.codes[static_cast<size_t>(to + k)] >= 0) ++to;
                for (int i = from; i <= to; ++i) {
                    const Kmer y = w.word[static_cast<size_t>(i)], z = canonical(y, k);
                    const bool plus = z == y;
                    seen[static_cast<size_t>(tid)].push_back({z, {static_cast<int8_t>(plus ? p - i : k - 1 - (p - i)), static_cast<int8_t>(plus ? was : 3 - was), static_cast<int8_t>(plus ? better : 3 - better), 1}});
                }
            }
        }
    });
    std::vector<Seen> all = sortedParts(seen, threads, [](const Seen& a, const Seen& b) { return a.word == b.word ? a.fix.key() < b.fix.key() : a.word < b.word; });
    std::vector<Fix> fixes;
    KmerTable fixOf;
    for (size_t i = 0; i < all.size();) {
        const size_t from = i;
        Fix best;
        for (size_t e; i < all.size() && all[i].word == all[from].word; i = e) {
            for (e = i; e < all.size() && all[e].word == all[from].word && all[e].fix.key() == all[i].fix.key();) ++e;
            if (e - i > best.reads) { best = all[i].fix; best.reads = static_cast<uint32_t>(e - i); }
        }
        fixes.push_back(best);
        fixOf.put(all[from].word, static_cast<uint32_t>(fixes.size()));
    }
    std::vector<Seen>().swap(all);
    // The letter that the part of a place at word j of a read leads to, and what the whole word around it says there.
    enum class Whole { wrong, right, unknown };
    struct Led { int p, was, better; Whole whole; };
    auto ledTo = [&](const Words& w, int m, int j, const Fix& f) {
        const Kmer x = w.word[static_cast<size_t>(j)];
        const bool plus = canonical(x, k) == x;
        const int p = j + (plus ? f.at : k - 1 - f.at), q = p - half;
        Led led{p, plus ? f.was : 3 - f.was, plus ? f.better : 3 - f.better, Whole::unknown};
        if (q < 0 || q >= m) return led;
        for (int i = q; i < q + k; ++i) if (w.codes[static_cast<size_t>(i)] < 0) return led;
        const Kmer whole = canonical(w.word[static_cast<size_t>(q)], k);
        led.whole = wrongPlace(whole) ? Whole::wrong : solid.get(whole) ? Whole::right : Whole::unknown;
        return led;
    };
    std::vector<std::atomic<uint32_t>> right(fixes.size());  // reads that show the part in a place where it is right
    std::vector<std::vector<uint32_t>> shows(static_cast<size_t>(threads));                                  // reads that show a part at all
    inThreads(threads, [&](int tid) {
        Words w;
        for (size_t r = static_cast<size_t>(tid); r < reads.size(); r += static_cast<size_t>(threads)) {
            const int m = w.of(reads, r, k, fixOf, [&](const Kmer& x) { return fixOf.get(x); });
            bool any = false;
            for (int j = 0; j < m; ++j) if (const uint32_t n = w.depth[static_cast<size_t>(j)]) { any = true; if (ledTo(w, m, j, fixes[n - 1]).whole == Whole::right) ++right[n - 1]; }
            if (any) shows[static_cast<size_t>(tid)].push_back(static_cast<uint32_t>(r));
        }
    });
    struct Write { uint32_t read, at; int8_t better; };
    std::vector<std::vector<Write>> writes(static_cast<size_t>(threads));
    inThreads(threads, [&](int tid) {
        Words w;
        std::vector<int> now;
        for (const size_t r : shows[static_cast<size_t>(tid)]) {
            const int m = w.of(reads, r, k, fixOf, [&](const Kmer& x) { return fixOf.get(x); });
            now = w.codes;
            auto write = [&](int p, int was, int better) {
                if (now[static_cast<size_t>(p)] != was) return;
                now[static_cast<size_t>(p)] = better;
                writes[static_cast<size_t>(tid)].push_back({static_cast<uint32_t>(r), static_cast<uint32_t>(p), static_cast<int8_t>(better)});
            };
            for (int j = 0; j < m; ++j) {
                if (!w.depth[static_cast<size_t>(j)]) continue;
                const Kmer x = w.word[static_cast<size_t>(j)], y = canonical(x, k);
                if (const Place* wrong = wrongPlace(y)) write(j + half, w.codes[static_cast<size_t>(j + half)], y == x ? wrong->better : 3 - wrong->better);
            }
            for (int j = 0; j < m; ++j) {
                const uint32_t n = w.depth[static_cast<size_t>(j)];
                if (!n || !(fixes[n - 1].reads > lossRatio * right[n - 1])) continue;
                if (const Led led = ledTo(w, m, j, fixes[n - 1]); led.whole == Whole::unknown) write(led.p, led.was, led.better);
            }
        }
    });
    for (const auto& v : writes) for (const Write& x : v) { reads.setBase(x.read, x.at, x.better); ++out.letters; }      // serial: reads share words of the store
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
    return out;
}

}  // namespace ts
