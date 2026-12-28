#include "base_certainty.h"

#include <zlib.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <deque>
#include <map>
#include <memory>
#include <mutex>
#include <new>
#include <thread>

#include "counter.h"
#include "counters.h"
#include "envflags.h"
#include "kmer.h"
#include "perhaps.h"
#include "read_ahead.h"
#include "second_layer_parallel.h"
#include "steady_sort.h"
#include "util.h"
#include "word_places.h"
#include "worker_pool.h"

namespace ts {
namespace certainty {

namespace {

constexpr double kQualityWeight = 200;   // calls the claimed quality is worth against the observed ones
constexpr double kRateWeight = 1e4;      // columns the constant rates are worth
constexpr double kMoleculeWeight = 1e5;  // ... and the rarer copying errors
constexpr double kMostError = 0.75;      // a call without information
constexpr int kNoQuality = 20;           // where reads have no qualities all their letters go under this one, and how often it is wrong is learned
constexpr double kLevel[3] = {0.25, 0.5, 0.8};   // strengths of a strand event
constexpr double kOwn[4] = {0.05, 0.2, 0.5, 0.8};  // share of the written copy where a column holds two real bases
constexpr size_t kKnownColumns = 400000; // columns the strand events are learned from, at most ...
constexpr size_t kKnownCalls = 16000000; // ... and the calls held for them: 0.5 GB at most, whatever the depth
constexpr uint32_t kSureCalls = 6;       // good calls that agree by chance on a column of two bases once in 32
constexpr double kWeakWeight = 100;      // strands with weak calls the prior of weakSite is worth
constexpr double kNormalLimit = 2.33, kSpread = 1.4826;   // one in kWrongCost of a normal law; its deviation per median deviation
constexpr int kSeed = Placer::kWord, kProbes = 16, kMostPlaces = 32, kMostCandidates = 24;
constexpr int kHit = 1, kMiss = 3, kSoftMiss = 1, kSoftQuality = 15;
constexpr int kLeastScore = 30;          // a stretch this good is not found by chance in a bacterial genome
constexpr int kClear = Placer::kSure;    // one full disagreement separates the best place from the next
static_assert(kClear == kHit + kMiss, "what a letter that differs costs");
constexpr int kLeftOver = 8;             // unrelated bases agree this long once in 4^8: less is an end cut by chance
constexpr size_t kInsertSample = 40000;
constexpr size_t kOriginPairs = 400000;  // pairs whose reads teach how many are foreign, at most
constexpr double kLeastLearning = 1000;  // calls on agreeing columns below which nothing is judged

}  // namespace

Calibration::Calibration() {
    for (int q = 0; q <= kMaxQuality; ++q) error[static_cast<size_t>(q)] = std::min(kMostError, std::pow(10.0, -q / 10.0));
}

double shrink(double events, double trials, double prior, double weight) {
    return (events + prior * weight) / (trials + weight);
}

double singleReadError(std::vector<double> wrong) {
    wrong.push_back(1.0 / kWrongCost);
    double sum = 0;
    for (const double w : wrong) sum += w;
    const auto middle = wrong.begin() + static_cast<long>((wrong.size() - 1) / 2);
    std::nth_element(wrong.begin(), middle, wrong.end());
    return std::max(1.0 / kWrongCost, std::min(sum / static_cast<double>(wrong.size()), *middle));
}

// What a call says does not depend on its column, so it is worked out once for each quality, letter and strand. The products are those of the
// calls one by one, in the same order, to the last bit.
// States: true base t x hidden state h. h = 0: none; 1..18: strand d (2) x shown base (3 others) x
// strength (3), weak calls only; 19..36: the same for all calls; 37..48: second base (3 others) x share
// of the own copy (4).
// 49..51: no event, and the foreign reads show another base (3 others) than this copy has.
struct Judge::Said {
    static constexpr size_t kHidden = 1 + 18 + 18 + 12 + 3, kTwo = 37, kStrange = 49;
    struct Call {                 // like[m]: the call given the molecule's base m; odd[k][d][x][l][m]: the same when the weak (k = 0) or all (k = 1) calls of strand d show x
        double like[4], odd[2][2][4][3][4];
    };
    struct Molecule {             // what the calls of a molecule do to the states of each true base; plain: without an event
        double plain[4], by[4][kStrange];
    };
    double copying;               // Calibration::molecule
    std::vector<Call> call;
    std::vector<Molecule> alone;  // of a molecule with this call only

    static size_t at(const Observation& o) { return std::min<size_t>(o.quality, kMaxQuality) << 3 | static_cast<size_t>(o.strand) << 2 | (o.base & 3u); }
    void finish(const double* seen, double* v) const {   // a molecule of base t may carry a copying error
        const double all = seen[0] + seen[1] + seen[2] + seen[3];
        for (size_t t = 0; t < 4; ++t) v[t] = (1.0 - copying) * seen[t] + copying / 3.0 * (all - seen[t]);
    }
    void of(const Call& y, Molecule& m) const {
        finish(y.like, m.plain);
        double strand[2][2][4][3][4];
        for (size_t k = 0; k < 2; ++k) for (size_t d = 0; d < 2; ++d) for (size_t x = 0; x < 4; ++x) for (size_t l = 0; l < 3; ++l) finish(y.odd[k][d][x][l], strand[k][d][x][l]);
        for (size_t t = 0; t < 4; ++t) {
            double* s = m.by[t];
            s[0] = m.plain[t];
            for (size_t k = 0; k < 3; ++k) {
                const size_t other = (t + 1 + k) & 3;
                for (size_t l = 0; l < 3; ++l) for (size_t d = 0; d < 2; ++d) {
                    s[1 + 9 * d + 3 * k + l] = strand[0][d][other][l][t];
                    s[19 + 9 * d + 3 * k + l] = strand[1][d][other][l][t];
                }
                for (size_t l = 0; l < 4; ++l) s[kTwo + 4 * k + l] = kOwn[l] * m.plain[t] + (1.0 - kOwn[l]) * m.plain[other];
            }
        }
    }
    explicit Said(const Calibration& c) : copying(c.molecule), call((kMaxQuality + 1) * 8), alone(call.size()) {
        for (size_t q = 0; q <= static_cast<size_t>(kMaxQuality); ++q) for (size_t strand = 0; strand < 2; ++strand) for (size_t base = 0; base < 4; ++base) {
            const size_t i = q << 3 | strand << 2 | base;
            const double e = std::min(kMostError, c.error[q]);
            const bool weak = c.weak(q);
            for (size_t m = 0; m < 4; ++m) {
                const double p = m == base ? 1.0 - e : e / 3.0;
                call[i].like[m] = p;
                for (size_t k = 0; k < 2; ++k) for (size_t d = 0; d < 2; ++d) for (size_t x = 0; x < 4; ++x) for (size_t l = 0; l < 3; ++l)
                    call[i].odd[k][d][x][l][m] = d == strand && (weak || k == 1) ? kLevel[l] * (x == base) + (1.0 - kLevel[l]) * p : p;
            }
            of(call[i], alone[i]);
        }
    }
};

static std::atomic<uint64_t> judges{0};
Judge::Judge(const Calibration& c) : number_(++judges), c_(c), said_(new Said(c)) {}
Judge::~Judge() = default;

Evidence Judge::operator()(Observation* const from, Observation* const to) const {
    const auto earlier = [](const Observation& a, const Observation& b) { return a.fragment < b.fragment; };
    if (to - from > 16 || !std::is_sorted(from, to, earlier)) ::steady::sort(from, to, earlier);     // up to 16 that are in order stay as they are
    // Most columns that are asked have a few calls, and the same few calls in the same order come again and again. A thread keeps the last answers.
    constexpr size_t kFew = 4;
    const size_t n = static_cast<size_t>(to - from);
    if (n == 0 || n > kFew || std::adjacent_find(from, to, [](const Observation& a, const Observation& b) { return a.fragment == b.fragment; }) != to) return weigh(from, to);
    using Calls = std::array<uint32_t, kFew>;                   // all that weigh() looks at; 0: no call
    struct Answer { uint64_t judge = 0; Calls calls{}; Evidence e; };
    thread_local std::vector<Answer> last(size_t{1} << 13);
    Calls calls{};
    uint64_t mixed = 0;
    for (size_t i = 0; i < n; ++i) {
        calls[i] = 1 + (static_cast<uint32_t>(Said::at(from[i])) << 7 | static_cast<uint32_t>(from[i].foreign));
        mixed = (mixed ^ calls[i]) * 0x9E3779B97F4A7C15ULL;
        mixed ^= mixed >> 32;
    }
    Answer& a = last[mixed * 0x9E3779B97F4A7C15ULL >> (64 - 13)];
    if (a.judge != number_ || a.calls != calls) { a.e = weigh(from, to); a.judge = number_; a.calls = calls; }
    return a.e;
}

Evidence Judge::weigh(const Observation* const from, const Observation* const to) const {       // the calls of a fragment stand together
    constexpr size_t kHidden = Said::kHidden, kTwo = Said::kTwo, kStrange = Said::kStrange;
    const Said& said = *said_;
    Evidence out;
    double w[4][kHidden];
    bool hasWeak[2] = {false, false}, strangers = false;
    for (const Observation* o = from; o != to; ++o) { if (c_.weak(o->quality)) hasWeak[o->strand & 1] = true; strangers |= o->foreign > 0; }
    const double apart = strangers ? c_.divergence : 0;
    const double weakSite[2] = {hasWeak[0] ? c_.weakSite : 0, hasWeak[1] ? c_.weakSite : 0};
    const double none = std::max(0.0, 1.0 - weakSite[0] - weakSite[1] - 2 * c_.strandSite - c_.second);
    for (size_t t = 0; t < 4; ++t) {
        w[t][0] = none * (1.0 - apart);
        for (size_t h = 0; h < 3; ++h) w[t][kStrange + h] = none * apart / 3.0;
        for (size_t h = 0; h < 18; ++h) {
            w[t][1 + h] = weakSite[h / 9] / 3.0 * c_.level[h % 3];
            w[t][19 + h] = c_.strandSite / 9.0;
        }
        for (size_t h = 0; h < 12; ++h) w[t][kTwo + h] = c_.second / 12.0;
    }
    // Where all reads are foreign, the text is theirs as well: then the letter they show is its letter, not that of another copy.
    double allForeign[4];                     // by the letter they show; the share of the states 49..51 in which no read is an own one
    std::fill(allForeign, allForeign + 4, none * apart / 3.0);
    // States that nothing can reach hold 0 and stay so: 1..18 in a column without weak calls.
    const size_t first = hasWeak[0] || hasWeak[1] ? 1 : 19;
    typename Said::Call many;
    typename Said::Molecule molecule;
    for (const Observation* i = from; i != to;) {
        const Observation* j = i;
        double strange = 0;                   // the molecule is foreign
        for (; j != to && j->fragment == i->fragment; ++j) strange = std::max(strange, foreignOf(j->foreign));
        const typename Said::Molecule* m = &said.alone[Said::at(*i)];
        if (j - i > 1) {
            many = said.call[Said::at(*i)];
            for (const Observation* x = i + 1; x != j; ++x) {
                const typename Said::Call& y = said.call[Said::at(*x)];
                for (size_t b = 0; b < 4; ++b) many.like[b] *= y.like[b];
                double* a = &many.odd[0][0][0][0][0];
                const double* b = &y.odd[0][0][0][0][0];
                for (size_t n = 0; n < sizeof(many.odd) / sizeof(double); ++n) a[n] *= b[n];
            }
            said.of(many, molecule);
            m = &molecule;
        }
        i = j;
        ++out.fragments;
        double top = 0;
        for (size_t t = 0; t < 4; ++t) {
            double* s = w[t];
            const double* by = m->by[t];
            s[0] *= by[0];
            for (size_t h = first; h < kStrange; ++h) s[h] *= by[h];
            for (size_t k = 0; k < 3; ++k) s[kStrange + k] *= (1.0 - strange) * m->plain[t] + strange * m->plain[(t + 1 + k) & 3];
            double best[4] = {s[0], 0, 0, 0};
            size_t h = first;
            for (; h + 4 <= kHidden; h += 4) for (size_t x = 0; x < 4; ++x) best[x] = std::max(best[x], s[h + x]);
            for (; h < kHidden; ++h) best[0] = std::max(best[0], s[h]);
            top = std::max(top, std::max(std::max(best[0], best[1]), std::max(best[2], best[3])));
            allForeign[t] *= strange * m->plain[t];
        }
        if (top <= 0) return Evidence();
        for (size_t t = 0; t < 4; ++t) {
            w[t][0] /= top;
            for (size_t h = first; h < kHidden; ++h) w[t][h] /= top;
        }
        for (double& x : allForeign) x /= top;
    }
    for (size_t t = 0; t < 4; ++t) {
        for (size_t k = 0; k < 3; ++k) { double& x = w[t][kStrange + k]; x = std::max(0.0, x - allForeign[(t + 1 + k) & 3]); }
        out.one[t] = 3 * allForeign[t];
        out.two[t] = 0;
        for (size_t h = 0; h < kHidden; ++h) (h >= kTwo && h < kStrange ? out.two : out.one)[t] += w[t][h];
    }
    out.real = {{0, 0, 0, 0}};
    for (size_t t = 0; t < 4; ++t) {
        out.real[t] += out.of(t);
        for (size_t k = 0; k < 3; ++k) {
            double& other = out.real[(t + 1 + k) & 3];
            other += w[t][kStrange + k];
            for (size_t l = 0; l < 4; ++l) { other += w[t][kTwo + 4 * k + l]; out.other[(t + 1 + k) & 3] += w[t][kTwo + 4 * k + l]; }
        }
    }
    return out;
}

Evidence judge(std::vector<Observation> calls, const Calibration& c) { return Judge(c)(calls.data(), calls.data() + calls.size()); }

void learnStrands(const std::vector<KnownStrand>& known, Calibration& c, int threads) {
    // Expectation-maximisation, calls taken one by one (a strand rarely holds two calls of a molecule).
    // Likelihoods relative to "no event", per shown base and strength.
    struct Row { std::array<double, 9> weak, all; double none = 1; bool hasWeak, sure; };   // none: no event, scaled with the rest
    std::vector<const KnownStrand*> given;
    for (const KnownStrand& k : known) if (k.from != k.to) given.push_back(&k);
    std::vector<Row> rows(given.size());
    constexpr size_t kBlock = 4096;            // rows that one thread takes at a time
    const auto eachRow = [&](const auto& fn) {
        secondlayer::parallel((rows.size() + kBlock - 1) / kBlock, threads, [&](size_t b) { for (size_t i = b * kBlock; i < std::min(rows.size(), (b + 1) * kBlock); ++i) fn(i); }); };
    eachRow([&](size_t i) {
        const KnownStrand& k = *given[i];
        Row& r = rows[i];
        r.weak.fill(1);
        r.all.fill(1);
        r.hasWeak = false;
        r.sure = k.good >= kSureCalls;   // fewer good calls may agree although the column holds two bases
        if (!r.sure) r.all.fill(0);
        for (const Observation* x = k.from; x != k.to; ++x) {
            const Observation& o = *x;
            const double e = std::min(kMostError, c.error[std::min<size_t>(o.quality, kMaxQuality)]);
            const double p = o.base == k.truth ? 1 - e : e / 3;
            const bool weak = c.weak(o.quality);
            r.hasWeak |= weak;
            for (size_t x = 0; x < 3; ++x) for (size_t l = 0; l < 3; ++l) {
                const double y = (kLevel[l] * (((k.truth + 1u + x) & 3u) == o.base) + (1 - kLevel[l]) * p) / p;
                if (weak) r.weak[3 * x + l] *= y;
                r.all[3 * x + l] *= y;
            }
            // In a deep column the ratios leave the range of a double. Only their proportions count.
            double top = r.none;
            for (size_t i = 0; i < 9; ++i) top = std::max(top, std::max(r.weak[i], r.all[i]));
            if (top > 1e100) { r.none /= top; for (size_t i = 0; i < 9; ++i) { r.weak[i] /= top; r.all[i] /= top; } }
        }
    });
    double strands = 0, weakStrands = 0;
    for (const Row& r : rows) { strands += r.sure; weakStrands += r.hasWeak; }
    struct Part { double weak, all, by[3]; };  // of a row in a round; added up in the order of the rows
    std::vector<Part> parts(rows.size());
    const double startWeak = c.weakSite, startAll = c.strandSite;
    for (int round = 0; round < 30; ++round) {
        std::array<double, 3> level{{1, 1, 1}};   // one event each before any is seen
        double weak = 0, all = 0;
        eachRow([&](size_t i) {
            const Row& r = rows[i];
            double sw = 0, sa = 0;
            std::array<double, 3> by{{0, 0, 0}};
            for (size_t x = 0; x < 3; ++x) for (size_t l = 0; l < 3; ++l) {
                if (r.hasWeak) by[l] += c.weakSite / 3 * c.level[l] * r.weak[3 * x + l];
                sa += c.strandSite / 9 * r.all[3 * x + l];
            }
            for (double b : by) sw += b;
            const double total = r.none * (1 - (r.hasWeak ? c.weakSite : 0) - (r.sure ? c.strandSite : 0)) + sw + sa;
            parts[i] = {sw / total, sa / total, {by[0] / total, by[1] / total, by[2] / total}};
        });
        for (const Part& p : parts) {
            weak += p.weak;
            all += p.all;
            for (size_t l = 0; l < 3; ++l) level[l] += p.by[l];
        }
        const double sum = level[0] + level[1] + level[2];
        for (size_t l = 0; l < 3; ++l) c.level[l] = level[l] / sum;
        c.weakSite = shrink(weak, weakStrands, startWeak, kWeakWeight);
        c.strandSite = shrink(all, strands, startAll, kRateWeight);
    }
}

namespace {
// Decision::best and ::wrong, from Evidence::of() of the four bases.
void weighBases(const std::array<double, 4>& of, int written, double priorWrong, Decision& d) {
    std::array<double, 4> p;
    double total = 0;
    for (size_t b = 0; b < 4; ++b) {
        const double before = static_cast<int>(b) == written ? 1.0 - priorWrong : priorWrong / 3.0;
        p[b] = before * of[b];
        total += p[b];
    }
    d.best = written;
    if (total <= 0) return;
    for (size_t b = 0; b < 4; ++b) if (p[b] > p[static_cast<size_t>(d.best)]) d.best = static_cast<int>(b);
    for (size_t b = 0; b < 4; ++b) if (static_cast<int>(b) != written) d.wrong += p[b] / total;
    d.bestWrong = 0;
    for (size_t b = 0; b < 4; ++b) if (static_cast<int>(b) != d.best) d.bestWrong += p[b] / total;
    for (size_t b = 0; b < 4; ++b) d.chance[b] = p[b] / total;
}
}  // namespace

Decision decide(const Evidence& e, int written, double priorWrong) {
    Decision d;
    if (written < 0 || written > 3) return d;
    weighBases({{e.of(0), e.of(1), e.of(2), e.of(3)}}, written, priorWrong, d);
    if (kWrongCost * d.wrong <= 1.0) return d;
    d.action = bothReal(e) ? Action::Mixed : d.wrong >= kMaskFrom && e.fragments >= kMaskFragments ? Action::Mask : Action::Doubt;
    return d;
}

namespace {
constexpr double kNeighbours = 10;            // columns that the shares of the neighbouring depths are worth
Trust heldTrust;                              // holdTrust()
bool letterTrust() { return env::on("TESSERACT_LETTER_TRUST", false); }

// The share of the calls' letters that goes to `letter` when each is taken in proportion to count^favour.
double picked(const std::array<uint32_t, 4>& calls, size_t letter, double favour) {
    const uint32_t top = *std::max_element(calls.begin(), calls.end());
    if (calls[letter] == 0) return 0;
    double all = 0, own = 0;
    for (size_t b = 0; b < 4; ++b) {
        if (calls[b] == 0) continue;
        const double x = calls[b] == top ? 1.0 : std::exp(favour * std::log(static_cast<double>(calls[b]) / top));
        all += x;
        if (b == letter) own = x;
    }
    return own / all;
}
}  // namespace

void holdTrust(const Trust& t) { heldTrust = t; }

uint64_t Trust::around(const std::string& text, size_t p) {
    constexpr size_t kReach = 15;
    const size_t from = p > kReach ? p - kReach : 0, to = std::min(text.size(), p + kReach + 1);
    uint64_t plus = p - from, minus = to - p - 1;             // a letter near an end is told from the same letters elsewhere
    const auto step = [](uint64_t h, uint64_t x) { h = (h ^ x) * 0x9E3779B97F4A7C15ULL; return h ^ (h >> 29); };
    for (size_t i = from; i < to; ++i) plus = step(plus, static_cast<uint64_t>(baseCode(text[i]) + 2));
    for (size_t i = to; i-- > from;) { const int b = baseCode(text[i]); minus = step(minus, static_cast<uint64_t>((b < 0 ? b : 3 - b) + 2)); }
    return std::min(plus, minus);
}

double Trust::priorWrong(const Told& column) const {
    const std::vector<Share>& s = by[column.two];
    if (s.empty()) return 0.75;
    const Share& x = s[std::min(depthClass(std::max(1u, column.fragments)), s.size() - 1)];
    const double each = x.here * picked(column.calls, column.written, favour[column.two]) + x.elsewhere / 4;       // of a letter that was not known
    return 3 * each / std::max(x.known + 4 * each, 1e-300);
}

namespace {
// The x between 0 and 1 where the falling function `slope` crosses 0: slope(x, bend) gives its value and its own slope.
template <class Slope> double crossing(double x, const Slope& slope) {
    double low = 0, high = 1;
    for (int i = 0; i < 100 && high - low > 1e-9; ++i) {
        double bend = 0;
        const double s = slope(x, bend);
        (s > 0 ? low : high) = x;
        const double next = bend < 0 ? x - s / bend : 0.5;
        const double to = next > low && next < high ? next : (low + high) / 2;
        if (std::abs(to - x) < 1e-9) return to;
        x = to;
    }
    return x;
}
}  // namespace

Trust learnTrust(const std::vector<Told>& columns, const std::vector<double>& agreeing) {
    using Share = Trust::Share;
    Trust out;
    size_t classes = std::max<size_t>(1, agreeing.size());
    for (const Told& c : columns) classes = std::max(classes, depthClass(std::max(1u, c.fragments)) + 1);
    for (size_t two = 0; two < 2; ++two) {
        struct Row { double own; uint32_t kind; };            // columns with the same calls are picked from alike
        std::vector<std::vector<Row>> rows(classes);
        std::vector<std::array<uint32_t, 4>> kinds;           // calls of the written letter, then of the others, falling
        std::map<std::array<uint32_t, 4>, uint32_t> known;
        for (const Told& c : columns) {
            if (c.two != (two == 1)) continue;
            std::array<uint32_t, 4> k{{c.calls[c.written], 0, 0, 0}};
            size_t n = 1;
            for (size_t b = 0; b < 4; ++b) if (b != c.written) k[n++] = c.calls[b];
            ::steady::sort(k.begin() + 1, k.end(), [](uint32_t a, uint32_t b) { return a > b; });
            const auto at = known.emplace(k, static_cast<uint32_t>(kinds.size()));
            if (at.second) kinds.push_back(k);
            rows[depthClass(std::max(1u, c.fragments))].push_back({c.own, at.first->second});
        }
        const auto alike = [&](size_t d) { return two == 0 && d < agreeing.size() ? agreeing[d] : 0.0; };
        // By depth: of the letters that do not come from elsewhere the share that was known, and the share of those that do.
        std::vector<double> knew(classes, 0.5), away(classes, 0.01), pick(kinds.size()), taken(kinds.size());
        double& favour = out.favour[two];
        // Every depth is drawn towards the mean of its neighbours; one without columns takes it.
        const auto beside = [&](const std::vector<double>& x, size_t d) { return std::min(1 - 1e-6, std::max(1e-6, (x[d > 0 ? d - 1 : 0] + x[std::min(d + 1, classes - 1)]) / 2)); };
        const auto prior = [](double x, double at, double& bend) { bend -= kNeighbours * (at / (x * x) + (1 - at) / ((1 - x) * (1 - x))); return kNeighbours * (at / x - (1 - at) / (1 - x)); };
        for (int round = 0; round < 500; ++round) {
            double moved = 0;
            for (size_t k = 0; k < kinds.size(); ++k) pick[k] = picked(kinds[k], 0, favour);
            for (size_t d = 0; d < classes; ++d) {
                const double nearKnew = beside(knew, d), nearAway = beside(away, d), wasKnew = knew[d], wasAway = away[d];
                knew[d] = crossing(wasKnew, [&](double x, double& bend) {
                    double sum = prior(x, nearKnew, bend);
                    for (const Row& r : rows[d]) {
                        const double p = pick[r.kind], rise = (1 - away[d]) * (r.own - p), g = rise / std::max((1 - away[d]) * (x * r.own + (1 - x) * p) + away[d] / 4, 1e-300);
                        sum += g;
                        bend -= g * g;
                    }
                    return sum;
                });
                away[d] = crossing(wasAway, [&](double x, double& bend) {
                    double sum = prior(x, nearAway, bend);
                    const auto add = [&](double here, double n) { const double g = (0.25 - here) / std::max((1 - x) * here + x / 4, 1e-300); sum += n * g; bend -= n * g * g; };
                    for (const Row& r : rows[d]) add(knew[d] * r.own + (1 - knew[d]) * pick[r.kind], 1);
                    if (alike(d) > 0) add(1, alike(d));
                    return sum;
                });
                moved = std::max(moved, std::max(std::abs(knew[d] - wasKnew), std::abs(away[d] - wasAway)));
            }
            // How strongly the text prefers the letter of more calls: a step of Newton, the letters taken here against what the numbers of the
            // calls make expect. It starts at 1, worth one column.
            std::fill(taken.begin(), taken.end(), 0.0);
            for (size_t d = 0; d < classes; ++d) for (const Row& r : rows[d]) {
                const double here = (1 - away[d]) * (1 - knew[d]) * pick[r.kind];
                taken[r.kind] += here / std::max(here + (1 - away[d]) * knew[d] * r.own + away[d] / 4, 1e-300);
            }
            double slope = 1 - favour, bend = 1;
            for (size_t k = 0; k < kinds.size(); ++k) {
                if (taken[k] <= 0 || kinds[k][0] == 0) continue;
                const uint32_t top = std::max(kinds[k][0], kinds[k][1]);
                double all = 0, mean = 0, square = 0;
                for (const uint32_t n : kinds[k]) {
                    if (n == 0) continue;
                    const double l = std::log(static_cast<double>(n) / top), x = std::exp(favour * l);
                    all += x;
                    mean += x * l;
                    square += x * l * l;
                }
                mean /= all;
                slope += taken[k] * (std::log(static_cast<double>(kinds[k][0]) / top) - mean);
                bend += taken[k] * (square / all - mean * mean);
            }
            const double next = std::min(50.0, std::max(0.0, favour + slope / bend));
            moved = std::max(moved, std::abs(next - favour) / 10);
            favour = next;
            if (moved < 1e-5) break;
        }
        out.by[two].resize(classes);
        for (size_t d = 0; d < classes; ++d) out.by[two][d] = Share{(1 - away[d]) * knew[d], (1 - away[d]) * (1 - knew[d]), away[d], static_cast<double>(rows[d].size())};
    }
    return out;
}

double unanimousRatio(size_t fragments) {
    double sum = 0;
    for (const double own : kOwn) sum += std::pow(own, static_cast<double>(fragments)) + std::pow(1.0 - own, static_cast<double>(fragments));
    return sum / 4;
}

double Differing::share(size_t record, size_t fragments) const {
    if (rate.empty() || record >= factor.size()) return 0;
    return std::min(0.5, rate[std::min(depthClass(std::max<size_t>(1, fragments)), rate.size() - 1)] * factor[record]);
}

Differing learnDiffering(const std::vector<Differing::Column>& contradicted, const std::vector<uint32_t>& agreeing, size_t classes, double usual) {
    Differing out;
    const size_t records = classes ? agreeing.size() / classes : 0;
    out.rate.assign(classes, usual);
    out.factor.assign(records, 1.0);
    std::vector<double> alike(classes);                    // of an agreeing column, taken as one of the smallest number of its class
    for (size_t d = 0; d < classes; ++d) alike[d] = unanimousRatio(static_cast<size_t>(std::ceil(std::exp2(static_cast<double>(d) / 2) - 1e-9)));
    std::vector<uint32_t> columns(agreeing);
    for (const auto& c : contradicted) ++columns[c.record * classes + depthClass(c.fragments)];
    struct Held { size_t at; double all, same; };
    std::vector<Held> held;
    for (size_t i = 0; i < columns.size(); ++i) if (i % classes > 0 && columns[i] > 0) held.push_back({i, static_cast<double>(columns[i]), static_cast<double>(agreeing[i])});    // one molecule cannot tell
    std::vector<uint32_t>().swap(columns);
    for (int round = 0; round < 1000; ++round) {
        std::vector<double> atDepth(classes, 1.0), depthBase(classes, 1.0 / usual), onRecord(records, 1.0), recordBase(records, 1.0);
        for (const auto& c : contradicted) {
            const size_t d = depthClass(c.fragments);
            const double s = std::min(0.5, out.rate[d] * out.factor[c.record]), x = s * c.two / ((1.0 - s) * (1.0 - c.two) + s * c.two);
            atDepth[d] += x;
            onRecord[c.record] += x;
        }
        for (const auto& [at, all, same] : held) {
            const size_t r = at / classes, d = at % classes;
            const double n = all, s = std::min(0.5, out.rate[d] * out.factor[r]), x = same * s * alike[d] / (1.0 - s + s * alike[d]);
            atDepth[d] += x;
            onRecord[r] += x;
            depthBase[d] += n * out.factor[r];
            recordBase[r] += n * out.rate[d];
        }
        double moved = 0;
        for (size_t d = 0; d < classes; ++d) { const double next = atDepth[d] / depthBase[d]; moved = std::max(moved, std::abs(next / out.rate[d] - 1)); out.rate[d] = next; }
        for (size_t r = 0; r < records; ++r) { const double next = onRecord[r] / recordBase[r]; moved = std::max(moved, std::abs(next / out.factor[r] - 1) / 10); out.factor[r] = next; }
        if (moved < 1e-4) break;
    }
    return out;
}

Evidence withShare(Evidence e, double from, double to) {
    const double one = (1.0 - to) / (1.0 - from), two = to / from;
    for (size_t b = 0; b < 4; ++b) {
        e.real[b] = std::max(0.0, e.real[b] - e.two[b] - e.other[b]) * one + (e.two[b] + e.other[b]) * two;
        e.one[b] *= one;
        e.two[b] *= two;
        e.other[b] *= two;
    }
    return e;
}

double misreadChance(const Evidence& e, int letter) {
    const double all = e.of(0) + e.of(1) + e.of(2) + e.of(3);
    return letter < 0 || letter > 3 || all <= 0 ? 1.0 : std::max(0.0, 1.0 - e.real[static_cast<size_t>(letter)] / all);
}

bool bothReal(const Evidence& e) {
    double one = 0, two = 0;
    for (size_t b = 0; b < 4; ++b) { one += e.one[b]; two += e.two[b]; }
    return two > one;
}

double oddsAgainst(const Evidence& e, int written) {
    double others = 0;
    for (size_t b = 0; b < 4; ++b) if (static_cast<int>(b) != written) others += e.of(b) / 3.0;
    return others / std::max(e.of(static_cast<size_t>(written)), 1e-300);
}

double learnShare(const std::vector<double>& odds) {
    const double prior = 1.0 / (kWrongCost + 1.0);
    double w = prior;
    for (int round = 0; round < 1000; ++round) {
        double wrong = 0;
        for (double r : odds) wrong += w * r / (1.0 - w + w * r);
        const double next = shrink(wrong, static_cast<double>(odds.size()), prior, 1.0);
        const bool still = std::abs(next - w) < 1e-9;
        w = next;
        if (still) break;
    }
    return w;
}

double Origin::divergence() const {
    double sum = 0;
    for (size_t k = 0; k < kDistance.size(); ++k) sum += share[k + 1] * kDistance[k];
    return foreign() > 0 ? sum / foreign() : 0;
}

namespace {
// ln P(what the read shows | a copy at each distance) - ln P(the same | it belongs here).
std::array<double, kDistance.size()> strangeness(const Differences& r, long without) {
    std::array<double, kDistance.size()> out;
    for (size_t k = 0; k < kDistance.size(); ++k) {
        const double d = kDistance[k];
        double sum = (static_cast<double>(r.columns) - static_cast<double>(r.chance.size())) * std::log1p(-d);
        for (size_t i = 0; i < r.chance.size(); ++i) if (static_cast<long>(i) != without) sum += std::log(1.0 - d + d / static_cast<double>(r.chance[i]));
        out[k] = sum;
    }
    return out;
}
}  // namespace

double foreignChance(const Origin& o, const Differences& read, long without) {
    const auto by = strangeness(read, without);
    double sum = 0;
    for (size_t k = 0; k < by.size(); ++k) sum += o.share[k + 1] * std::exp(std::min(by[k], 600.0));
    return sum / (o.share[0] + sum);
}

Origin learnOrigin(const std::vector<Differences>& reads, const std::vector<double>& clean) {
    constexpr size_t kClasses = kDistance.size() + 1;
    struct Row { double count; std::array<double, kDistance.size()> odds; };
    std::vector<Row> rows;
    double all = 0;
    auto add = [&](const Differences& r, double count) {
        Row x{count, strangeness(r, -1)};
        for (double& y : x.odds) y = std::exp(std::min(y, 600.0));
        rows.push_back(x);
        all += count;
    };
    for (size_t n = 0; n < clean.size(); ++n) if (clean[n] > 0) { Differences r; r.columns = static_cast<uint32_t>(n); add(r, clean[n]); }
    for (const Differences& r : reads) add(r, 1);
    Origin o;
    if (all <= 0) return o;
    o.share = {{0.9, 0.025, 0.025, 0.025, 0.025}};
    for (int round = 0; round < 200; ++round) {
        std::array<double, kClasses> sum;
        sum.fill(1.0);                        // one read of each before any is seen
        for (const Row& r : rows) {
            std::array<double, kClasses> p;
            double total = p[0] = o.share[0];
            for (size_t k = 1; k < kClasses; ++k) total += p[k] = o.share[k] * r.odds[k - 1];
            for (size_t k = 0; k < kClasses; ++k) sum[k] += r.count * p[k] / total;
        }
        double moved = 0;
        for (size_t k = 0; k < kClasses; ++k) {
            const double next = sum[k] / (all + static_cast<double>(kClasses));
            moved = std::max(moved, std::abs(next - o.share[k]));
            o.share[k] = next;
        }
        if (moved < 1e-7) break;
    }
    return o;
}

double misreadShare(const Origin& o, double foreign, double chance) {
    const double apart = o.divergence(), misread = foreign <= 0 ? 1.0 : 1.0 - foreign + foreign * chance / (chance + apart);
    return std::round(misread * 1024.0) / 1024.0;
}

uint8_t foreignCode(double chance) {
    const double odds = chance <= 0 ? -99 : chance >= 1 ? 99 : std::log10(chance / (1.0 - chance));
    return static_cast<uint8_t>(std::max(1.0, std::min(127.0, std::round(64 + 12 * odds))));
}
double foreignOf(uint8_t code) {
    static const std::array<double, 128> table = [] { std::array<double, 128> t{}; for (size_t i = 1; i < t.size(); ++i) t[i] = 1.0 / (1.0 + std::pow(10.0, (64.0 - static_cast<double>(i)) / 12.0)); return t; }();
    return table[code & 127u];
}

int mode() { return static_cast<int>(env::integer("TESSERACT_BASE_CERTAINTY", 0)); }
bool bestLetter() { return env::on("TESSERACT_BEST_LETTER", false) && env::on("TESSERACT_THIN_LETTERS", false); }

size_t locate(const std::string& text, const std::string& record, size_t position, size_t from) {
    constexpr size_t kSide = 31;
    if (position >= record.size()) return std::string::npos;
    const size_t a = position > kSide ? position - kSide : 0;
    const std::string context = record.substr(a, position + kSide + 1 - a);
    if (position >= from && position - from < text.size()) {
        const size_t lo = std::max(a, from), hi = std::min(a + context.size(), from + text.size());
        if (text.compare(lo - from, hi - lo, record, lo, hi - lo) == 0) return position - from;
    }
    size_t found = std::string::npos, hits = 0;
    std::string turned(context.rbegin(), context.rend());
    for (char& c : turned) if (const int b = baseCode(c); b >= 0) c = codeBase(3 - b);
    // A text without the site may still hold another copy of its context: only words the record has once are searched.
    if (record.find(context) != a || record.find(context, a + 1) != std::string::npos || (turned != context && record.find(turned) != std::string::npos)) return found;
    for (size_t p = text.find(context); p != std::string::npos; p = text.find(context, p + 1)) { ++hits; found = p + position - a; }
    if (turned != context)
        for (size_t p = text.find(turned); p != std::string::npos; p = text.find(turned, p + 1)) { ++hits; found = p + context.size() - 1 - (position - a); }
    return hits == 1 ? found : std::string::npos;
}

int smallLetters() { return static_cast<int>(env::integer("TESSERACT_SMALL_LETTERS", 0)); }

namespace {
bool baseless(const std::string& read) { return std::any_of(read.begin(), read.end(), [](char c) { return baseCode(c) < 0; }); }      // it holds an N
bool nobodyKnew(const Site& s) { return s.placeholder || baseCode(s.written) < 0; }      // the letter under it only holds the place
const char* weakWord(char why) { return why == 'e' ? "weak_end" : "bridge"; }
}  // namespace

char likeliest(const Site& s) {
    if (nobodyKnew(s)) return s.fragments > 0 && s.forBest > 0 && baseCode(s.best) >= 0 ? s.best : 'N';       // only what a read calls; the odds of a letter that none calls are those it began with
    if (s.otherGenome || s.settled) return s.written;
    const auto top = std::max_element(s.chance.begin(), s.chance.end());
    if (*top > *std::min_element(s.chance.begin(), s.chance.end())) {
        const int best = baseCode(s.best);
        return best >= 0 && s.chance[static_cast<size_t>(best)] == *top ? s.best : codeBase(static_cast<int>(top - s.chance.begin()));
    }
    return s.written;                                                                     // the letter of the graph
}

bool agreed(const Site& s) {
    const auto top = std::max_element(s.chance.begin(), s.chance.end());
    return s.agree >= 2 && s.firm && s.action != Action::Mixed && s.action != Action::Unseen && !s.bothReal && s.best == codeBase(static_cast<int>(top - s.chance.begin())) &&
           kWrongCost * (1.0 - static_cast<double>(*top)) <= 1.0;
}

void closeSite(Site& s, const Site& now) {
    const size_t record = s.record, position = s.position;
    s = now;
    s.record = record;
    s.position = position;
    s.written = now.best;
    s.forWritten = now.forBest;
    s.wrong = 1.0 - static_cast<double>(*std::max_element(now.chance.begin(), now.chance.end()));
    s.action = Action::Keep;
    s.placeholder = false;
    s.closed = true;
}

std::vector<Site> heldPlaces(const std::vector<Site>& sites) {
    std::vector<Site> held;
    for (const Site& s : sites) if (s.placeholder) { held.push_back(s); held.back().best = 'N'; }
    return held;
}

void turn(Site& s) {
    for (char* c : {&s.written, &s.best, &s.otherGenome, &s.byReads}) if (const int b = baseCode(*c); b >= 0) *c = codeBase(3 - b);
    std::reverse(s.chance.begin(), s.chance.end());
}

const char* tableHeader() { return "contig\tposition\taction\twritten\tmost_probable\terror_probability\tfragments\tcalls_for_written\tcalls_for_most_probable"; }

GenomeLetters addGenomeLetters(std::vector<Site>& sites, const std::vector<GenomeLetter>& letters, double sure, double small) {
    GenomeLetters n;
    std::map<std::pair<size_t, size_t>, Site> found;
    for (const GenomeLetter& l : letters) {
        Site y;
        y.record = l.record;
        y.position = l.position;
        y.written = l.written;
        y.best = l.best;
        y.wrong = l.wrong;
        y.otherGenome = l.other;
        y.fragments = l.reads + l.otherReads;
        y.forWritten = y.forBest = l.reads;
        if (l.wrong > 0.5 && l.wrong < 1) {      // more likely the other way round: the table names the likelier letter (N: it is not known); what the contig shows hangs on `wrong` alone
            y.best = l.other;
            y.otherGenome = l.best;
            y.forBest = l.otherReads;
        }
        const auto at = found.emplace(std::make_pair(l.record, l.position), y);
        if (!at.second && at.first->second.wrong < y.wrong) at.first->second = y;      // what one of them leaves open stays open
    }
    std::vector<Site> all;
    all.reserve(sites.size() + found.size());
    auto next = found.begin();
    const auto add = [&](const Site* judged) {
        Site y = next->second;
        int doubt = y.wrong <= sure ? 0 : y.wrong <= small ? 1 : 2;                    // a letter like any other, a small one, N
        if (judged && judged->action == Action::Mask) doubt = std::max(doubt, lone(*judged) || judged->settled ? 1 : 2);
        y.action = doubt ? Action::Mask : Action::Mixed;
        y.settled = doubt == 1;
        ++(doubt == 0 ? n.capital : doubt == 1 ? n.low : n.open);
        all.push_back(y);
        ++next;
    };
    for (const Site& s : sites) {
        while (next != found.end() && next->first < std::make_pair(s.record, s.position)) add(nullptr);
        if (next != found.end() && next->first == std::make_pair(s.record, s.position)) add(&s);
        else all.push_back(s);
    }
    while (next != found.end()) add(nullptr);
    sites.swap(all);
    return n;
}

size_t applyMask(std::string& text, const std::string& name, const std::vector<std::string>& records,
                 const std::vector<Site>& sites, size_t record, size_t from, std::vector<std::string>* rows,
                 int small, size_t* lowered, size_t before) {
    if (sites.empty() || record >= records.size()) return 0;   // nothing was judged
    const bool steps = small == kForSteps || small == kForEnds, ends = small == kForEnds && smallLetters() != 0;
    if (steps) small = 0;
    std::vector<size_t> at;
    std::vector<std::pair<size_t, char>> low;
    std::string upper = text;   // lower case marks weak bases; the records hold none
    for (char& c : upper) if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
    // A plain cut of the record owns the sites inside it and no other: a repeat copy elsewhere is not this base.
    const bool plain = from <= records[record].size() && records[record].compare(from, upper.size(), upper) == 0;
    auto it = std::lower_bound(sites.begin(), sites.end(), record, [](const Site& s, size_t r) { return s.record < r; });
    for (; it != sites.end() && it->record == record; ++it) {
        if ((steps && sure(*it)) || (ends && borne(*it))) continue;
        // TESSERACT_GENE_VETO: the small letter `taken` at p is N instead; no other letter is named. Not at an end and not beside another N.
        const auto takenBack = [&](size_t p, char taken, uint32_t calls) {
            if (it->gene != 'n' || p == 0 || p + 1 >= text.size() || upper[p - 1] == 'N' || upper[p + 1] == 'N') return false;
            at.push_back(p);
            if (!rows) return true;
            const double against = static_cast<double>(it->geneOdds) / std::max(1e-9, static_cast<double>(it->readOdds));
            char row[200];
            std::snprintf(row, sizeof(row), "\t%zu\tbreaks_gene\t%c\tN\t%.4g\t%u\t%u\t0\treads %c %.3g:1, gene against it %.3g:1", before + p, taken, against / (1 + against), it->fragments, calls, taken,
                          static_cast<double>(it->readOdds), static_cast<double>(it->geneOdds));
            rows->push_back(name + row);
            return true;
        };
        if (it->weak && !it->again) {                                          // small for what a step says of it, however sure the judge is
            if (small != 2 || (plain && (it->position < from || it->position - from >= upper.size()))) continue;
            const size_t p = locate(upper, records[record], it->position, from);
            if (p == std::string::npos || takenBack(p, upper[p], it->forWritten)) continue;
            low.push_back({p, upper[p]});
            if (!rows) continue;
            const bool turned = upper[p] != records[record][it->position];
            const char best = turned && baseCode(it->best) >= 0 ? codeBase(3 - baseCode(it->best)) : it->best;
            char row[160];
            if (it->fragments) std::snprintf(row, sizeof(row), "\t%zu\t%s\t%c\t%c\t%.4g\t%u\t%u\t%u", before + p, weakWord(it->weak), upper[p], best, it->wrong, it->fragments, it->forWritten, it->forBest);
            else std::snprintf(row, sizeof(row), "\t%zu\t%s\t%c\tNA\tNA\t0\t0\t0", before + p, weakWord(it->weak), upper[p]);
            rows->push_back(name + row);
            continue;
        }
        const bool mixed = it->bothReal || (it->action == Action::Mixed && bestLetter());    // the table says that the reads have two
        const bool strain = it->otherGenome != 0, nobody = nobodyKnew(*it);
        if (it->action != Action::Mask && it->action != Action::Doubt && it->action != Action::Unseen && !mixed && !strain && !nobody && !it->closed) continue;
        const bool guess = small == 2 && !it->settled && !strain && (it->action == Action::Mask || it->action == Action::Doubt || nobody);      // every uncertain letter
        if (it->action != Action::Mask && !it->settled && !it->oneMolecule && !it->replaced && !guess && !nobody && !rows) continue;
        if (plain && (it->position < from || it->position - from >= upper.size())) continue;
        const size_t p = locate(upper, records[record], it->position, from);
        if (p == std::string::npos) continue;
        // A sequence does not begin or end with N, nor does a contig beside a gap: the scaffold shows the letter that the contig shows.
        const bool single = small && it->oneMolecule && !it->placeholder;
        char stands = it->replaced ? it->best : small == 2 && !single ? likeliest(*it) : it->written, byReads = it->byReads, was = it->closed ? 'N' : it->written;
        if (const int now = baseCode(upper[p]), held = baseCode(records[record][it->position]), b = baseCode(stands); b >= 0 && now >= 0 && now != held) {   // a turned text
            stands = codeBase(3 - b);
            if (const int r = baseCode(byReads); r >= 0) byReads = codeBase(3 - r);
            if (const int r = baseCode(was); r >= 0) was = codeBase(3 - r);
        }
        // Every letter that a rule of its own writes or takes away is named in the log: what stood there, what stands now, and the molecules.
        const auto tell = [&](char now) {
            if (!rows || (!it->closed && !it->contradicted) || now == was) return;
            std::fprintf(stderr, "[letter-rule] %s\t%zu\t%s\t%c\t%c\twrong=%.4g molecules=%u for=%u against=%u", name.c_str(), before + p, it->kept ? "kept" : it->closed ? "agreed" : "contradicted", was, now,
                         1.0 - *std::max_element(it->chance.begin(), it->chance.end()), it->fragments, it->agree, it->fragments - std::min(it->fragments, it->agree));
            if (it->contradicted) std::fprintf(stderr, " best=%c contradicting_calls: heard=%u by_mate_and_letters=%u by_one=%u left_out=%u", it->best, it->others[0], it->others[1], it->others[2], it->others[3]);
            std::fprintf(stderr, "\n");
        };
        const bool better = it->replaced && !nobody && stands != upper[p];
        const bool other = better || (small == 2 && stands != upper[p]);       // not the letter of the records
        if (it->closed || (better && (steps || it->agree > 1))) {              // a letter like any other
            if (better) text[p] = stands;
            tell(stands);
            if (rows) { char row[160]; std::snprintf(row, sizeof(row), "\t%zu\t%s\t%c\t%c\t%.4g\t%u\t%u\t%u", before + p, it->kept ? "kept" : it->closed ? "agreed" : "corrected", stands, stands, 1.0 - *std::max_element(it->chance.begin(), it->chance.end()), it->fragments, it->forBest, it->forBest); rows->push_back(name + row); }
            continue;
        }
        const bool little = better || single || (small && it->settled && !(nobody && it->forWritten == 0)) || (small == 1 && lone(*it)) || (small == 2 && (guess || (strain && it->action == Action::Mask)) && stands != 'N');
        if (little && takenBack(p, other ? stands : upper[p], other ? it->forBest : it->forWritten)) {
            tell('N');
            continue;
        }
        if (little) low.push_back({p, other ? stands : upper[p]});
        const bool mask = !little && (nobody || (it->action == Action::Mask && p > 0 && p + 1 < text.size() && upper[p - 1] != 'N' && upper[p + 1] != 'N'));      // what holds a place is shown nowhere
        if (mask) at.push_back(p);
        tell(mask ? 'N' : little ? static_cast<char>(std::tolower(static_cast<unsigned char>(other ? stands : upper[p]))) : was);
        if (!rows) continue;
        char row[160];
        if (strain) {
            char wrong[32] = "NA";
            if (it->wrong < 1) std::snprintf(wrong, sizeof(wrong), "%.4g", it->wrong);
            std::snprintf(row, sizeof(row), "\t%zu\tstrain\t%c\t%c\t%s\t%u\t%u\t%u\t%c", before + p, it->written, it->best, wrong, it->fragments, it->forWritten, it->forBest, it->otherGenome);
        } else if (little && it->gene && it->gene != 'n') {
            const float chance = *std::max_element(it->chance.begin(), it->chance.end());
            std::snprintf(row, sizeof(row), "\t%zu\t%s\t%c\t%c\t%.4g\t%u\t%u\t%u\treads %c %.3g:1, gene %c %.3g:1", before + p, it->gene == 's' ? "gene_stop" : "gene_codon", stands, stands, 1.0 - chance, it->fragments, it->forBest, it->forBest,
                          byReads, static_cast<double>(it->readOdds), stands, static_cast<double>(it->geneOdds));
        } else if (little && other) {
            const float chance = *std::max_element(it->chance.begin(), it->chance.end());
            std::snprintf(row, sizeof(row), "\t%zu\t%s\t%c\t%c\t%.4g\t%u\t%u\t%u", before + p, it->again ? "second_look" : better ? "corrected" : "guess", stands, stands, chance > 0 ? 1.0 - chance : it->wrong, it->fragments, it->forBest, it->forBest);
        } else if (it->action == Action::Unseen && !nobody) std::snprintf(row, sizeof(row), "\t%zu\tunseen\t%c\tNA\tNA\t0\t0\t0", before + p, it->written);
        else std::snprintf(row, sizeof(row), "\t%zu\t%s\t%c\t%c\t%.4g\t%u\t%u\t%u", before + p, it->again ? "second_look" : single ? "doubtful" : little ? (lone(*it) ? "lone" : mixed ? "mixed" : it->settled ? "weighed" : "guess") : mask ? "masked" : mixed ? "mixed" : "doubtful", nobody && !little ? 'N' : it->written, nobody && it->forBest == 0 ? 'N' : it->best,
                           it->wrong, it->fragments, it->forWritten, it->forBest);
        rows->push_back(name + row);
    }
    for (size_t p : at) text[p] = 'N';
    for (const auto& [p, letter] : low) if (letter >= 'A' && letter <= 'Z' && letter != 'N') text[p] = static_cast<char>(letter - 'A' + 'a');
    if (lowered) *lowered += low.size();
    return at.size();
}

void logStats(const Stats& s) {
    const auto& e = s.calibration.error;
    std::fprintf(stderr,
                 "[base-certainty] mode=%d pairs=%zu reads_placed=%zu by_mate=%zu ambiguous=%zu insert=%d-%d columns=%zu judged=%zu unseen=%zu no_letter=%zu "
                 "learned=%.0f error_q10=%.3g error_q20=%.3g error_q30=%.3g error_q36=%.3g molecule=%.3g weak_site=%.3g strand_site=%.3g second=%.3g "
                 "%scontested=%zu contested_wrong=%.3g masked=%zu doubtful=%zu mixed=%zu foreign=%zu expected_wrong_left=%.2f seconds=%.1f%s%s\n",
                 s.mode, s.pairs, s.placed, s.rescued, s.ambiguous, s.insertLow, s.insertHigh, s.columns, s.judged, s.unseen, s.noLetter, s.learned,
                 e[10], e[20], e[30], e[36], s.calibration.molecule, s.calibration.weakSite, s.calibration.strandSite, s.calibration.second,
                 s.calibration.window ? ("window=" + std::to_string(s.calibration.window) + " ").c_str() : "", s.contestedColumns, s.contestedWrong, s.masked, s.doubtful, s.mixed, s.foreign, s.expectedWrong, s.seconds, s.idle.empty() ? "" : " idle=", s.idle.c_str());
    if (env::on("TESSERACT_LONE_JUDGED", false))
        std::fprintf(stderr, "[base-certainty] letters of one molecule that others contradict: %zu, wrong %.3g, another letter written %zu\n", s.loneColumns, s.loneWrong, s.replaced);
    if (!s.trust.learned()) return;
    std::string line = "[letter-trust] two genomes differ, by molecules:";
    char x[160];
    for (size_t d = 2; d < s.differing.size() && d < s.trust.by[0].size(); ++d) { std::snprintf(x, sizeof(x), " %.3g", s.differing[d]); line += x; }
    for (size_t two = 0; two < 2; ++two) {
        std::snprintf(x, sizeof(x), "; %s, favour %.2f, known/from the calls/from elsewhere, columns:", two ? "two bases real" : "one base real", s.trust.favour[two]);
        line += x;
        for (size_t d = 0; d < s.trust.by[two].size(); ++d) {
            const Trust::Share& y = s.trust.by[two][d];
            if (y.columns == 0) continue;
            std::snprintf(x, sizeof(x), " %zu+:%.2f/%.2f/%.3f,%.0f", static_cast<size_t>(std::ceil(std::exp2(static_cast<double>(d) / 2) - 1e-9)), y.known, y.here, y.elsewhere, y.columns);
            line += x;
        }
    }
    std::fprintf(stderr, "%s\n", line.c_str());
}

namespace {

// ---- the read files, pair by pair ---------------------------------------------------------------

struct Batch {                    // two entries per pair; the second empty for single reads
    size_t first = 0;
    std::vector<Read> reads;
    const HeldPairs* held = nullptr;  // the pairs of one of its blocks, written out by the worker that takes the batch
    size_t block = 0, pairs = 0;
};

class ReadFile {
public:
    explicit ReadFile(const std::string& path) : g_(path.empty() ? nullptr : gzopen(path.c_str(), "rb")) { if (g_) gzbuffer(g_, 1u << 20); }
    ~ReadFile() { if (g_) gzclose(g_); }
    ReadFile(const ReadFile&) = delete;
    ReadFile& operator=(const ReadFile&) = delete;
    bool open() const { return g_ != nullptr; }
    bool failed() const { int e = 0; if (g_) gzerror(g_, &e); return e != Z_OK && e != Z_STREAM_END; }
    bool next(std::string& seq, std::string& qual) {
        seq.clear();
        qual.clear();
        while (head_.empty()) if (!line(head_)) return false;
        if (head_[0] == '>') {
            for (head_.clear(); line(head_) && (head_.empty() || head_[0] != '>'); head_.clear()) seq += head_;
            return true;
        }
        std::string plus;
        const bool whole = line(seq) && line(plus) && line(qual);
        head_.clear();
        if (qual.size() != seq.size()) qual.clear();
        return whole;
    }

private:
    bool line(std::string& out) {
        out.clear();
        for (;;) {
            if (at_ == end_) {
                const int n = gzread(g_, buf_, sizeof(buf_));
                if (n <= 0) return !out.empty();
                at_ = 0;
                end_ = static_cast<size_t>(n);
            }
            const char* s = buf_ + at_;
            const char* nl = static_cast<const char*>(memchr(s, '\n', end_ - at_));
            const size_t n = nl ? static_cast<size_t>(nl - s) : end_ - at_;
            out.append(s, n);
            at_ += n + (nl ? 1 : 0);
            if (nl) { if (!out.empty() && out.back() == '\r') out.pop_back(); return true; }
        }
    }
    gzFile g_;
    char buf_[1 << 16];
    size_t at_ = 0, end_ = 0;
    std::string head_;
};

// Calls fn(batch, worker) for every batch of the libraries; pairs are numbered through. `most` pairs at
// most (0 = all). False when a file cannot be read.
bool eachBatch(const std::vector<Library>& libraries, int threads, size_t most, const std::function<void(const Batch&, int)>& fn) {
    std::mutex m;
    std::condition_variable room, work;
    std::deque<std::unique_ptr<Batch>> queue;
    bool done = false, good = true;
    std::atomic<bool> whole{true};
    std::exception_ptr failed;                    // the first thing that was thrown: the others go on emptying the queue, and the caller gets it
    const auto keep = [&] { const std::lock_guard<std::mutex> l(m); if (!failed) failed = std::current_exception(); whole = false; };
    // The pairs that are held are unpacked by the worker that takes them, into texts that are used again (`own`).
    const auto take = [&](Batch& b, std::vector<Read>& own, int worker) {
        if (b.held) {
            b.reads.swap(own);
            b.reads.resize(2 * b.pairs);
            size_t i = 0;
            b.held->each(b.block, b.pairs, [&](size_t, const char* text, size_t n) { Read& r = b.reads[i++]; r.seq.assign(text, n); r.qual.assign(text + n + 1, n); });
        }
        fn(b, worker);
        if (b.held) own.swap(b.reads);
    };
    WorkerPool pool;
    for (int t = 0; t < threads; ++t) pool.start([&, t] {
        std::vector<Read> own;
        for (;;) {
            std::unique_ptr<Batch> b;
            {
                std::unique_lock<std::mutex> l(m);
                work.wait(l, [&] { return done || !queue.empty(); });
                if (queue.empty()) return;
                b = std::move(queue.front());
                queue.pop_front();
            }
            room.notify_one();
            if (whole) try { take(*b, own, t); } catch (...) { keep(); }
        }
    });
    size_t pair = 0;
    std::vector<Read> mine;
    auto give = [&](std::unique_ptr<Batch> batch) {
        if (pool.empty()) { take(*batch, mine, 0); return; }   // no thread was granted
        std::unique_lock<std::mutex> l(m);
        room.wait(l, [&] { return queue.size() < static_cast<size_t>(2 * threads + 2); });
        queue.push_back(std::move(batch));
        l.unlock();
        work.notify_one();
    };
    try {
    for (const Library& lib : libraries) {
        if (lib.held) {
            for (size_t at = 0; whole && at < lib.held->pairs() && (most == 0 || pair < most); at += HeldPairs::kBlock) {
                std::unique_ptr<Batch> batch(new Batch);
                batch->first = pair;
                batch->held = lib.held.get();
                batch->block = at / HeldPairs::kBlock;
                batch->pairs = std::min(HeldPairs::kBlock, lib.held->pairs() - at);
                if (most != 0) batch->pairs = std::min(batch->pairs, most - pair);
                pair += batch->pairs;
                give(std::move(batch));
            }
            continue;
        }
        ReadAhead<ReadFile> a(lib.r1), b(lib.r2);
        const auto next = [](ReadAhead<ReadFile>& f, Read& r) { return f.next(r.seq, r.qual); };
        if (!a.open() || (!lib.r2.empty() && !b.open())) { good = false; break; }
        bool more = true;
        while (whole && more && (most == 0 || pair < most)) {
            std::unique_ptr<Batch> batch(new Batch);
            batch->first = pair;
            batch->reads.resize(2 * 2048);
            size_t n = 0;
            for (; n < 2048 && (most == 0 || pair + n < most); ++n) {
                if (!next(a, batch->reads[2 * n])) { more = false; break; }
                if ((b.open() || lib.interleaved) && !next(lib.interleaved ? a : b, batch->reads[2 * n + 1])) { more = false; break; }
            }
            batch->reads.resize(2 * n);
            pair += n;
            if (n == 0) break;
            give(std::move(batch));
        }
        if (a.failed() || b.failed()) good = false;
    }
    } catch (...) { keep(); }
    { std::lock_guard<std::mutex> l(m); done = true; }
    work.notify_all();
    for (auto& th : pool) th.join();
    if (failed) std::rethrow_exception(failed);
    return good;
}

// ---- placing reads on the records ----------------------------------------------------------------

struct Kept {                     // what the second pass needs to know of a read
    uint32_t record = UINT32_MAX;
    int32_t start = 0;
    uint16_t lo = 0, hi = 0;
    uint8_t reverse = 0;
    uint8_t rescued = 0;          // it had several places, and its mate says which
    // Of a read with several places: the columns from the first to the last that one of them covers; none for a read without a place.
    void spread(uint32_t from, uint32_t to) { record = UINT32_MAX; start = static_cast<int32_t>(from); lo = static_cast<uint16_t>(to & 0xFFFF); hi = static_cast<uint16_t>(to >> 16); }
    uint32_t from() const { return static_cast<uint32_t>(start); }
    uint32_t to() const { return static_cast<uint32_t>(lo) | static_cast<uint32_t>(hi) << 16; }
};

// one(at, word, its other strand) for each of the kProbes words, evenly over the read, that hold no N.
template <class Fn> void eachProbe(const Read& read, Fn&& one) {
    const int len = static_cast<int>(read.seq.size());
    if (len < kSeed || len > UINT16_MAX) return;
    const int span = len - kSeed, probes = std::min(kProbes, span + 1);
    for (int i = 0; i < probes; ++i) {
        const int at = probes == 1 ? 0 : static_cast<int>(static_cast<long long>(span) * i / (probes - 1));
        uint64_t f = 0, r = 0;
        bool ok = true;
        for (int j = 0; j < kSeed && ok; ++j) {
            const int b = baseCode(read.seq[static_cast<size_t>(at + j)]);
            if (b < 0) ok = false; else WordPlaces::push(f, r, b, kSeed);
        }
        if (ok) one(at, f, r);
    }
}

// Some of the columns, numbered in their order.
class Columns {
public:
    Columns(size_t all, const std::vector<uint32_t>& chosen) : bits_(all / 64 + 1, 0), before_(all / 64 + 1, 0) {   // chosen: ascending
        for (const uint32_t col : chosen) bits_[col >> 6] |= uint64_t{1} << (col & 63);
        for (size_t i = 1; i < bits_.size(); ++i) before_[i] = before_[i - 1] + static_cast<uint32_t>(__builtin_popcountll(bits_[i - 1]));
    }
    bool has(size_t col) const { return (bits_[col >> 6] >> (col & 63)) & 1; }
    size_t at(size_t col) const { return before_[col >> 6] + static_cast<size_t>(__builtin_popcountll(bits_[col >> 6] & ((uint64_t{1} << (col & 63)) - 1))); }
private:
    std::vector<uint64_t> bits_;
    std::vector<uint32_t> before_;
};

class Index {
public:
    // unknown: columns whose letter holds the place of one that nobody knows; `offset`, where the records begin among the columns. A read is
    // neither better nor worse at its place for what it shows there.
    Index(const std::vector<std::string>& records, int threads, const Columns* unknown = nullptr, const std::vector<size_t>* offset = nullptr)
        : records_(records), words_(records, kSeed, threads), unknown_(unknown), offset_(offset) {}

    // All places of a read within kClear of its best one, best first; `seq` as sequenced.
    void places(const Read& read, std::vector<Place>& out) const {
        out.clear();
        const int len = static_cast<int>(read.seq.size());
        if (len < kSeed || len > UINT16_MAX) return;
        struct Vote { uint64_t key; int n; };
        std::vector<Vote> votes;
        struct Probe { int at; uint64_t f, r; };
        std::array<Probe, static_cast<size_t>(kProbes)> probe;
        size_t probes = 0;
        eachProbe(read, [&](int at, uint64_t f, uint64_t r) { probe[probes++] = {at, f, r}; });
        for (int stage = 0; stage < 2; ++stage) for (size_t i = 0; i < probes; ++i) words_.ahead(std::min(probe[i].f, probe[i].r), stage);
        std::for_each(probe.begin(), probe.begin() + static_cast<std::ptrdiff_t>(probes), [&](const Probe& p) {
            const auto [at, f, r] = p;
            auto [e, end] = words_.find(std::min(f, r));
            if (end - e > kMostPlaces) return;
            for (; e != end; ++e) {
                const uint64_t where = *e;
                const uint64_t reverse = (f <= r ? 0u : 1u) ^ (where & 1u);
                const long long up = static_cast<long long>((where >> 1) & 0xFFFFFFFFULL);
                const long long start = reverse ? up - (len - at - kSeed) : up - at;
                const uint64_t key = (where >> 33) << 34 | static_cast<uint64_t>(start + (1LL << 20)) << 1 | reverse;
                size_t q = 0;
                while (q < votes.size() && votes[q].key != key) ++q;
                if (q == votes.size()) votes.push_back({key, 1}); else ++votes[q].n;
            }
        });
        ::steady::sort(votes.begin(), votes.end(), [](const Vote& a, const Vote& b) { return a.n != b.n ? a.n > b.n : a.key < b.key; });
        if (votes.size() > static_cast<size_t>(kMostCandidates)) votes.resize(static_cast<size_t>(kMostCandidates));
        for (const Vote& v : votes) {
            Place p;
            p.record = static_cast<uint32_t>(v.key >> 34);
            p.start = static_cast<int32_t>(static_cast<long long>((v.key >> 1) & 0x1FFFFFFFFULL) - (1LL << 20));
            p.reverse = static_cast<uint8_t>(v.key & 1);
            stretch(read, p);
            if (p.score >= std::min(kLeastScore, len)) out.push_back(p);
        }
        ::steady::sort(out.begin(), out.end(), [](const Place& a, const Place& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.record != b.record) return a.record < b.record;
            return a.start != b.start ? a.start < b.start : a.reverse < b.reverse; });
        while (!out.empty() && out.back().score <= out.front().score - kClear) out.pop_back();
    }

private:
    void stretch(const Read& read, Place& p) const {   // best-scoring ungapped stretch
        const std::string& s = records_[p.record];
        const int len = static_cast<int>(read.seq.size());
        int sum = 0, from = 0;
        for (int i = 0; i < len; ++i) {
            const long long at = static_cast<long long>(p.start) + i;
            if (at < 0 || at >= static_cast<long long>(s.size())) continue;
            const size_t raw = static_cast<size_t>(p.reverse ? len - 1 - i : i);
            const int b = baseCode(read.seq[raw]), c = baseCode(s[static_cast<size_t>(at)]);
            if (b < 0 || c < 0 || (unknown_ && unknown_->has((*offset_)[p.record] + static_cast<size_t>(at)))) continue;
            const bool same = c == (p.reverse ? 3 - b : b);
            const bool soft = !read.qual.empty() && read.qual[raw] - 33 < kSoftQuality;
            if (sum == 0) from = i;
            sum += same ? kHit : soft ? -kSoftMiss : -kMiss;
            if (sum <= 0) sum = 0;
            else if (sum > p.score) { p.score = sum; p.lo = static_cast<uint16_t>(from); p.hi = static_cast<uint16_t>(i + 1); }
        }
    }
    const std::vector<std::string>& records_;
    const WordPlaces words_;
    const Columns* const unknown_;
    const std::vector<size_t>* const offset_;
};

int insertOf(const Place& a, int lenA, const Place& b, int lenB) {   // 0 when the mates do not face each other
    if (a.record != b.record || a.reverse == b.reverse) return 0;
    return std::max(0, a.reverse ? a.start + lenA - b.start : b.start + lenB - a.start);
}

uint32_t moleculeOf(uint64_t a, uint64_t b) {
    uint64_t x = (a * 0x9E3779B97F4A7C15ULL) ^ (b + 0x9E3779B97F4A7C15ULL + (a << 6));
    x ^= x >> 31; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 29;
    return static_cast<uint32_t>(x >> 32);
}

double logBinomialTail(uint32_t n, uint32_t k, double p) {   // log P(at least k of n)
    double tail = 0;
    for (uint32_t i = k; i <= n; ++i)
        tail += std::exp(std::lgamma(n + 1.0) - std::lgamma(i + 1.0) - std::lgamma(n - i + 1.0) + i * std::log(p) + (n - i) * std::log1p(-p));
    return std::log(std::max(tail, 1e-300));
}

// TESSERACT_THIN_LETTERS: a call is worth what its own quality and those beside it say. Where a read has become noise, single
// calls still carry good qualities, and a claimed 4 % is wrong three times in ten; a call of the same quality in a clean
// stretch is right. out[i] = own quality + the mean error of up to `window` calls on either side as a quality.
// lround(-10 * log10(x)). Between two numbers with the same result every number has it, so a table by the first bits of x answers all but one in a
// hundred, which lie where the result changes; these are asked of the logarithm itself.
class TenLog {
public:
    TenLog() {
        for (size_t i = 0; i < cells_.size(); ++i) {
            const double a = 10.0 * std::log10(number((kFirst + i) << kShift)), b = 10.0 * std::log10(number((kFirst + i + 1) << kShift));
            const long same = std::lround(-a);
            const auto inside = [&](double x) { return std::abs(-x - static_cast<double>(same)) < 0.5 - 1e-9; };
            cells_[i] = inside(a) && inside(b) ? static_cast<int8_t>(same) : kAsk;
        }
    }
    int operator()(double x) const {
        uint64_t bits;
        std::memcpy(&bits, &x, sizeof(bits));
        const uint64_t i = (bits >> kShift) - kFirst;
        return i < cells_.size() && cells_[i] != kAsk ? cells_[i] : static_cast<int>(std::lround(-10.0 * std::log10(x)));
    }
private:
    static constexpr int kShift = 44;                           // 256 cells between a power of two and the next
    static constexpr uint64_t kFirst = uint64_t{1023 - 31} << 8;    // of 2^-31, below 1e-9; the last ends at 2
    static constexpr int8_t kAsk = -128;
    static double number(uint64_t bits) { double x; std::memcpy(&x, &bits, sizeof(x)); return x; }
    std::array<int8_t, 32 << 8> cells_;
};

// For several windows at once: out[w] for window[w]. Every sum is made of the same numbers in the same order whatever stands beside it; before the
// read and behind it stand zeros, which change none.
template <size_t N> void worthsOf(const Read& read, const std::array<int, N>& window, std::vector<uint8_t>* out) {
    static const TenLog tenLog;
    static const std::array<double, kMaxQuality + 1> claimed = [] { std::array<double, kMaxQuality + 1> e{}; for (int q = 0; q <= kMaxQuality; ++q) e[static_cast<size_t>(q)] = std::pow(10.0, -q / 10.0); return e; }();
    const int len = static_cast<int>(read.seq.size());
    const char* const qual = read.qual.empty() ? nullptr : read.qual.data();
    const int beyond = *std::max_element(window.begin(), window.end()) + 1;
    thread_local std::vector<double> around;
    thread_local std::vector<int> own;
    around.assign(static_cast<size_t>(len) + 2 * static_cast<size_t>(beyond), 0.0);
    own.resize(static_cast<size_t>(len));
    double* const error = around.data() + beyond;
    for (int i = 0; i < len; ++i) error[i] = claimed[static_cast<size_t>(own[static_cast<size_t>(i)] = !qual ? kNoQuality : std::max(0, std::min(kMaxQuality, qual[i] - 33)))];
    std::array<double, N> sum{}, beside{};
    std::array<uint8_t*, N> to{};
    for (size_t w = 0; w < N; ++w) {
        out[w].resize(static_cast<size_t>(len));
        to[w] = out[w].data();
        for (int i = 0; i < std::min(len, window[w]); ++i) sum[w] += error[i];
    }
    for (int i = 0; i < len; ++i) {               // the calls i - window .. i + window
        const double* const here = error + i;
        for (size_t w = 0; w < N; ++w) {
            sum[w] += here[window[w]];
            sum[w] -= here[-window[w] - 1];
            const int n = std::min(len - 1, i + window[w]) - std::max(0, i - window[w]);     // beside this one
            beside[w] = n > 0 ? std::max(1e-9, sum[w] - *here) / n : *here;
        }
        for (size_t w = 0; w < N; ++w) to[w][i] = static_cast<uint8_t>(std::max(0, std::min(kMaxQuality, own[static_cast<size_t>(i)] + tenLog(beside[w]))));
    }
}
void worthOf(const Read& read, int window, std::vector<uint8_t>& out) { worthsOf<1>(read, {{window}}, &out); }

}  // namespace

struct Placer::Impl { Index index; Impl(const std::vector<std::string>& records, int threads) : index(records, threads) {} };
const void* Placer::index() const { return &impl_->index; }

namespace {

// Calls, each with the number of its column, as they come: in blocks, so that nothing is copied when they get more.
class Calls {
public:
    struct Call { uint32_t column; Observation o; };
    void add(size_t column, const Observation& o) {
        if (blocks_.empty() || blocks_.back().size() == kBlock) { blocks_.emplace_back(); blocks_.back().reserve(kBlock); }
        blocks_.back().push_back({static_cast<uint32_t>(column), o});
    }
    template <class Fn> void each(const Fn& fn) const { for (const auto& b : blocks_) for (const Call& c : b) fn(c); }
    template <class Fn> void giveUp(const Fn& fn) {      // the same, and a block is freed when all threads are through with it
        for (auto& b : blocks_) { for (const Call& c : b) fn(c); std::vector<Call>().swap(b); }
        blocks_.clear();
    }
private:
    static constexpr size_t kBlock = 1u << 17;             // 1.5 MB, which go back to the system at once (util::keepLittleFreed)
    std::vector<std::vector<Call>> blocks_;
};

// The calls of all threads by column, from column `first` on: those of column first + i are calls[begin[i]] .. calls[begin[i + 1]].
struct ByColumn {
    std::vector<uint32_t> begin;
    ZeroedArray<Observation> calls;                       // the calls come in no order: all of it is soon in use, while the parts still hold most of theirs
    ByColumn(size_t first, size_t columns, std::vector<Calls*> parts, int threads) : begin(columns + 2, 0) {     // counted two columns ahead: placing the calls turns the counts into the beginnings
        secondlayer::parallel(parts.size(), threads, [&](size_t t) { parts[t]->each([&](const Calls::Call& x) { __atomic_fetch_add(&begin[x.column - first + 2], 1u, __ATOMIC_RELAXED); }); });
        for (size_t i = 1; i < begin.size(); ++i) begin[i] += begin[i - 1];
        calls = ZeroedArray<Observation>(begin.back());
        secondlayer::parallel(parts.size(), threads, [&](size_t t) { parts[t]->giveUp([&](const Calls::Call& x) { calls[__atomic_fetch_add(&begin[x.column - first + 1], 1u, __ATOMIC_RELAXED)] = x.o; }); });
    }
};

// Where the reads lie on some records, and the change since: a few letters, written after the judgement before this one. Only a read with a probe
// among the words of the old or the new text within its own length of such a letter can lie elsewhere now, or have another score.
struct Placed {
    struct Letter { size_t record, position; char before; };
    std::vector<Letter> written;                          // in order
    std::unique_ptr<Counters> tally;                      // null: nothing is known
    std::vector<Kept> kept;
    std::vector<uint32_t> several;
    int insertLow = 0, insertHigh = 0;
    size_t longest = 0;                                   // of the reads
};

Perhaps wordsNear(const std::vector<std::string>& records, const Placed& p) {
    struct Part { size_t record, from, to; };
    std::vector<Part> parts;                              // that a read over one of the letters can cover
    for (const Placed::Letter& l : p.written) {
        const size_t from = l.position - std::min(l.position, p.longest), to = std::min(records[l.record].size(), l.position + p.longest + 1);
        if (!parts.empty() && parts.back().record == l.record && from <= parts.back().to) parts.back().to = to;
        else parts.push_back({l.record, from, to});
    }
    size_t all = 0;
    for (const Part& x : parts) all += x.to - x.from;
    Perhaps out(2 * all);
    size_t next = 0;
    for (const Part& x : parts) {
        std::string text = records[x.record].substr(x.from, x.to - x.from);
        for (const bool old : {false, true}) {
            if (old) for (; next < p.written.size() && p.written[next].record == x.record && p.written[next].position < x.to; ++next) text[p.written[next].position - x.from] = p.written[next].before;
            uint64_t f = 0, r = 0;
            int valid = 0;
            for (const char c : text) {
                const int b = baseCode(c);
                if (b < 0) { valid = 0; continue; }
                WordPlaces::push(f, r, b, kSeed);
                if (++valid >= kSeed) out.add(std::min(f, r));
            }
        }
    }
    return out;
}

size_t callRoom = 0;                     // bytes for the calls held at a time (holdCalls); 0 = half a GB, or more where the run has needed more before

Stats judgeRecords(const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads, int mode, std::vector<Site>& sites,
                   std::vector<std::vector<float>>* wrongOut, const Placer* placer, std::vector<Site>* better, const std::vector<Site>* guessed, bool learnOnly = false, Placed* before = nullptr, bool tellAll = false,
                   bool secondLook = false, const std::vector<Stretch>* stretches = nullptr, std::vector<Witness>* seen = nullptr) {
    Stats st;
    const bool thinLetters = secondLook || env::on("TESSERACT_THIN_LETTERS", false) || env::integer("TESSERACT_LOCAL_FLOOR", 0) == 1;
    const bool weighed = secondLook || bestLetter();        // whether a read belongs here is weighed, by its other columns
    // A letter that one molecule at most shows was taken from that molecule, and a read that contradicts it elsewhere may be the better one: it is
    // heard there, if it belongs there, and what is written says nothing. (`weighed` hears all reads as it is.)
    const bool loneJudged = !weighed && !thinLetters && env::on("TESSERACT_LONE_JUDGED", false);
    if (wrongOut) wrongOut->clear();
    if (better) better->clear();
    sites.clear();
    st.mode = mode;
    if (mode == 0) return st;
    const auto began = std::chrono::steady_clock::now();
    auto stop = [&](const char* why) {
        st.idle = why;
        st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
        return st;
    };
    threads = std::max(1, threads);
    std::vector<size_t> offset(records.size() + 1, 0);
    for (size_t c = 0; c < records.size(); ++c) offset[c + 1] = offset[c] + records[c].size();
    if (offset.back() == 0 || offset.back() > UINT32_MAX || libraries.empty()) return stop("no-input");
    util::giveBackMemory();                   // what the step before has freed; many small pieces of the threads stay in use otherwise
    std::vector<uint32_t> chosen;             // columns whose letter is a guess, in order
    if (guessed) for (const Site& s : *guessed) if ((s.best == 'N' || s.placeholder) && s.record < records.size() && s.position < records[s.record].size()) chosen.push_back(static_cast<uint32_t>(offset[s.record] + s.position));
    ::steady::sort(chosen.begin(), chosen.end());
    chosen.erase(std::unique(chosen.begin(), chosen.end()), chosen.end());
    // tellAll: what a guess says counts for no read and against none, neither where the read is laid nor in what it is worth at its other letters.
    // secondLook: that holds for a placeholder alone, for the other letters are those that the reads showed.
    std::vector<uint32_t> nobodys;
    if (secondLook && guessed) for (const Site& s : *guessed) if (s.placeholder && s.record < records.size() && s.position < records[s.record].size()) nobodys.push_back(static_cast<uint32_t>(offset[s.record] + s.position));
    ::steady::sort(nobodys.begin(), nobodys.end());
    const std::vector<uint32_t>& silent = tellAll ? chosen : nobodys;
    const std::unique_ptr<const Columns> blank(silent.empty() ? nullptr : new Columns(offset.back(), silent));
    const auto unknown = [&](size_t col) { return blank && blank->has(col); };
    // secondLook: each of the letters is asked and has its site, however sure it is; and the columns of `stretches` say what lies there (`seen`).
    std::vector<uint32_t> told;
    if (stretches) for (const Stretch& x : *stretches) for (size_t p = x.from; p < x.to; ++p) told.push_back(static_cast<uint32_t>(offset[x.record] + p));
    const std::unique_ptr<const Columns> isTold(told.empty() ? nullptr : new Columns(offset.back(), told)), isChosen(secondLook && !chosen.empty() ? new Columns(offset.back(), chosen) : nullptr);
    if (seen) seen->assign(told.size(), Witness());
    std::vector<uint32_t>().swap(told);
    const auto wanted = [&](size_t col) { return (isChosen && isChosen->has(col)) || (isTold && isTold->has(col)); };
    const bool placed = loneJudged || blank;                 // each read that is not heard against the text is asked whether it belongs there
    std::unique_ptr<const Index> own(placer ? nullptr : new Index(records, threads, blank.get(), &offset));
    const Index* const index = placer ? static_cast<const Index*>(placer->index()) : own.get();
    const auto eachRecord = [&](const auto& fn) { secondlayer::parallel(records.size(), threads, fn); };

    // Insert range: pairs whose mates each have one place, facing each other.
    std::vector<int> inserts;
    std::mutex guard;
    if (!eachBatch(libraries, threads, kInsertSample, [&](const Batch& b, int) {
            std::vector<Place> x, y;
            std::vector<int> mine;
            for (size_t i = 0; i + 1 < b.reads.size(); i += 2) {
                index->places(b.reads[i], x);
                index->places(b.reads[i + 1], y);
                if (x.size() != 1 || y.size() != 1) continue;
                const int n = insertOf(x[0], static_cast<int>(b.reads[i].seq.size()), y[0], static_cast<int>(b.reads[i + 1].seq.size()));
                if (n > 0) mine.push_back(n);
            }
            std::lock_guard<std::mutex> l(guard);
            inserts.insert(inserts.end(), mine.begin(), mine.end());
        })) return stop("reads-not-readable");
    if (inserts.size() >= 100) {
        ::steady::sort(inserts.begin(), inserts.end());
        const size_t cut = static_cast<size_t>(static_cast<double>(inserts.size()) / (2.0 * kWrongCost));
        st.insertLow = inserts[cut];
        st.insertHigh = inserts[inserts.size() - 1 - cut];
    }

    // The letters of reads with several places, for each stretch of columns: they are heard at all of them where they agree.
    constexpr int kStretch = 8;                // letters, as a power of two
    std::vector<uint32_t> several;
    // Pass 1: one place per read, or none. called(8 * column + 4 * strand + base)
    // With what the judgement before found (`before`), only for the pairs that the letters written since can have moved.
    std::vector<Kept> kept;
    std::unique_ptr<Counters> tallied;
    const bool again = before && before->tally && before->insertLow == st.insertLow && before->insertHigh == st.insertHigh;
    if (again) { tallied = std::move(before->tally); kept.swap(before->kept); several.swap(before->several); }
    else { if (before) *before = Placed(); tallied.reset(new Counters(offset.back() * 8)); several.assign((offset.back() >> kStretch) + 1, 0); }
    Counters& tally = *tallied;
    const auto called = [&](size_t i) { return std::min<uint32_t>(tally[i], 60000); };
    auto eachCall = [&](const Read& read, const auto& p, const auto& fn) {   // fn(column, base, quality, strand)
        const int len = static_cast<int>(read.seq.size());
        for (int i = p.lo; i < p.hi; ++i) {
            const size_t raw = static_cast<size_t>(p.reverse ? len - 1 - i : i);
            const int b = baseCode(read.seq[raw]);
            if (b < 0) continue;
            const int q = read.qual.empty() ? kNoQuality : std::max(0, std::min(kMaxQuality, read.qual[raw] - 33));
            fn(offset[p.record] + static_cast<size_t>(p.start + i), static_cast<size_t>(p.reverse ? 3 - b : b), q, static_cast<size_t>(p.reverse));
        }
    };
    // TESSERACT_BEST_LETTER: a read is cut before a letter that differs when so few agree behind it, up to its end, that they do not make up for
    // it. An end that agrees was heard and one that contradicts was not. One letter that differs is no reason to leave the end out.
    auto toTheEnds = [&](const Read& read, Place& p) {
        if (!weighed) return;
        const std::string& text = records[p.record];
        const int len = static_cast<int>(read.seq.size());
        const int begin = std::max(0, -p.start), end = static_cast<int>(std::min<long long>(len, static_cast<long long>(text.size()) - p.start));
        const auto oneAtMost = [&](int from, int to) {
            int differ = 0;
            for (int i = from; i < to; ++i) {
                const int b = baseCode(read.seq[static_cast<size_t>(p.reverse ? len - 1 - i : i)]), c = baseCode(text[static_cast<size_t>(p.start + i)]);
                differ += b >= 0 && c >= 0 && c != (p.reverse ? 3 - b : b) && !unknown(offset[p.record] + static_cast<size_t>(p.start + i));
            }
            return differ <= 1;
        };
        if (p.lo > begin && p.lo - begin <= kClear && oneAtMost(begin, p.lo)) p.lo = static_cast<uint16_t>(begin);
        if (p.hi < end && end - p.hi <= kClear && oneAtMost(p.hi, end)) p.hi = static_cast<uint16_t>(end);
    };
    const auto placePair = [&](const Read* read, std::vector<Place>* at, Kept* out) {
        const int len[2] = {static_cast<int>(read[0].seq.size()), static_cast<int>(read[1].seq.size())};
        for (size_t m = 0; m < 2; ++m) { out[m] = Kept(); index->places(read[m], at[m]); }
        for (size_t m = 0; m < 2; ++m) {
            if (at[m].size() < 2 || at[1 - m].size() != 1) continue;
            size_t fits = 0, which = 0;   // the mate knows its place: only one of these faces it
            for (size_t j = 0; j < at[m].size(); ++j) {
                const int d = insertOf(at[m][j], len[m], at[1 - m][0], len[1 - m]);
                if (d > 0 && d >= st.insertLow && d <= st.insertHigh) { ++fits; which = j; }
            }
            if (fits == 1) { at[m][0] = at[m][which]; at[m].resize(1); out[m].rescued = 1; }
        }
        for (size_t m = 0; m < 2; ++m) {
            if (at[m].size() == 1) {
                Place& p = at[m][0];
                toTheEnds(read[m], p);
                out[m].record = p.record; out[m].start = p.start; out[m].lo = p.lo; out[m].hi = p.hi; out[m].reverse = p.reverse;
                eachCall(read[m], p, [&](size_t col, size_t base, int, size_t d) { tally.add(col * 8 + 4 * d + base); });
            } else if (at[m].size() > 1) {
                size_t first = SIZE_MAX, last = 0;
                for (const Place& p : at[m]) {
                    const size_t begin = offset[p.record] + static_cast<size_t>(p.start + p.lo);
                    first = std::min(first, begin);
                    last = std::max(last, begin + static_cast<size_t>(p.hi - p.lo));
                    for (int i = p.lo; i < p.hi; i += 1 << kStretch)
                        __atomic_fetch_add(&several[(offset[p.record] + static_cast<size_t>(p.start + i)) >> kStretch], static_cast<uint32_t>(std::min(p.hi - i, 1 << kStretch)), __ATOMIC_RELAXED);
                }
                out[m].spread(static_cast<uint32_t>(first), static_cast<uint32_t>(last));
            }
        }
    };
    if (again) {
        // `several` keeps what a moved read added before: it only says how many calls to make room for.
        const Perhaps near = wordsNear(records, *before);
        const auto touched = [&](const Read& read) { bool any = false; eachProbe(read, [&](int, uint64_t f, uint64_t r) { any = any || near.has(std::min(f, r)); }); return any; };
        if (!eachBatch(libraries, threads, 0, [&](const Batch& b, int) {
                std::vector<Place> at[2];
                for (size_t i = 0; i + 1 < b.reads.size(); i += 2) {
                    if (!touched(b.reads[i]) && !touched(b.reads[i + 1])) continue;
                    Kept* const k = &kept[2 * b.first + i];
                    for (size_t m = 0; m < 2; ++m) if (k[m].record != UINT32_MAX) eachCall(b.reads[i + m], k[m], [&](size_t col, size_t base, int, size_t d) { tally.take(col * 8 + 4 * d + base); });
                    placePair(&b.reads[i], at, k);
                }
            })) return stop("reads-not-readable");
    } else {
        std::vector<std::vector<std::pair<size_t, std::vector<Kept>>>> parts(static_cast<size_t>(threads));
        std::vector<size_t> longest(static_cast<size_t>(threads), 0);
        if (!eachBatch(libraries, threads, 0, [&](const Batch& b, int t) {
                std::vector<Kept> out(b.reads.size());
                std::vector<Place> at[2];
                for (size_t i = 0; i + 1 < b.reads.size(); i += 2) placePair(&b.reads[i], at, &out[i]);
                for (const Read& r : b.reads) longest[static_cast<size_t>(t)] = std::max(longest[static_cast<size_t>(t)], r.seq.size());
                parts[static_cast<size_t>(t)].push_back({b.first, std::move(out)});
            })) return stop("reads-not-readable");
        size_t pairs = 0;
        for (const auto& p : parts) for (const auto& b : p) pairs = std::max(pairs, b.first + b.second.size() / 2);
        kept.resize(2 * pairs);
        for (auto& p : parts) { for (auto& b : p) std::copy(b.second.begin(), b.second.end(), kept.begin() + static_cast<long>(2 * b.first)); p.clear(); p.shrink_to_fit(); }
        if (before) before->longest = *std::max_element(longest.begin(), longest.end());
    }
    st.pairs = kept.size() / 2;
    for (const Kept& k : kept) {
        st.placed += k.record != UINT32_MAX;
        st.rescued += k.rescued;
        st.ambiguous += k.record == UINT32_MAX && k.to() > 0;
    }

    // TESSERACT_LETTER_TRUST: every column that is contradicted or in doubt waits for what all of them teach. The others are counted by
    // record and depth: columns in which all molecules agree, or nearly all of many.
    const bool trusting = thinLetters && letterTrust() && !learnOnly;
    const bool singleSmall = thinLetters && smallLetters() != 0;              // a letter that one molecule alone shows is never one like any other, however good the read
    constexpr size_t kDepths = depthClass(UINT16_MAX) + 1;
    std::vector<uint32_t> agreeing(trusting ? records.size() * kDepths : 0);
    const auto agree = [&](size_t c, size_t n) { __atomic_fetch_add(&agreeing[c * kDepths + depthClass(std::min<size_t>(n, UINT16_MAX))], 1u, __ATOMIC_RELAXED); };
    // Columns that need a judgement: not confirmed by four calls from both strands and hardly contradicted.
    std::vector<uint32_t> asked;
    {
        std::vector<std::vector<uint32_t>> mine(records.size());
        std::vector<size_t> letters(records.size(), 0), first(records.size() + 1, 0);
        eachRecord([&](size_t c) {
            for (size_t p = 0; p < records[c].size(); ++p) {
                const int w = baseCode(records[c][p]);
                if (w < 0) continue;
                const size_t col = offset[c] + p;
                ++letters[c];
                if (learnOnly) continue;
                uint32_t all = 0;
                for (size_t b = 0; b < 8; ++b) all += called(col * 8 + b);
                const uint32_t f = called(col * 8 + static_cast<size_t>(w)), r = called(col * 8 + 4 + static_cast<size_t>(w));
                if (f > 0 && r > 0 && f + r >= 4 && !unknown(col) && !wanted(col) && (all == f + r || (all - f - r) * 4 <= f + r)) { if (trusting) agree(c, all); continue; }
                mine[c].push_back(static_cast<uint32_t>(col));
            }
        });
        for (size_t c = 0; c < records.size(); ++c) { st.columns += letters[c]; first[c + 1] = first[c] + mine[c].size(); }
        asked.resize(first.back());
        eachRecord([&](size_t c) {
            std::copy(mine[c].begin(), mine[c].end(), asked.begin() + static_cast<long>(first[c]));
            std::vector<uint32_t>().swap(mine[c]);
        });
    }
    const Columns isAsked(offset.back(), asked);

    // Columns with three calls or more on each strand teach how strands fail; a fixed spread over the records.
    std::vector<uint32_t> known;
    {
        auto deep = [&](size_t col) {
            for (size_t d = 0; d < 2; ++d) if (called(col * 8 + 4 * d) + called(col * 8 + 4 * d + 1) + called(col * 8 + 4 * d + 2) + called(col * 8 + 4 * d + 3) < 3) return false;
            return true; };
        struct Deep { size_t all = 0, held = 0, before = 0; std::vector<uint32_t> known; };
        std::vector<Deep> by(records.size());
        eachRecord([&](size_t c) { for (size_t col = offset[c]; col < offset[c + 1]; ++col) if (deep(col)) { ++by[c].all; for (size_t b = 0; b < 8; ++b) by[c].held += called(col * 8 + b); } });
        size_t all = 0, held = 0;
        for (Deep& d : by) { d.before = all; all += d.all; held += d.held; }
        const size_t step = std::max(all / kKnownColumns, held / kKnownCalls) + 1;
        eachRecord([&](size_t c) { size_t i = by[c].before; for (size_t col = offset[c]; col < offset[c + 1]; ++col) if (deep(col) && i++ % step == 0) by[c].known.push_back(static_cast<uint32_t>(col)); });
        for (const Deep& d : by) known.insert(known.end(), d.known.begin(), d.known.end());
    }
    const Columns isKnown(offset.back(), known);

    // The calls at the asked columns are held for as many columns at a time as there is room for, by what the first pass has seen: the
    // second pass is made once for each stretch asked[turn[i]] .. asked[turn[i + 1]]. The first time it also learns. The calls of a stretch
    // are kept in kShares shares of its columns, and only those of one share are put in the order of the columns at a time.
    constexpr size_t kShares = 8;
    std::vector<size_t> turn{0};
    {
        const double besides = 32.0 * kKnownCalls + 52.0 * static_cast<double>(asked.size()) + (wrongOut ? 4.0 * static_cast<double>(offset.back()) : 0.0);   // the known calls and strands; stay, rest
        const double room = static_cast<double>(callRoom ? callRoom : util::roomBelowPeak(size_t{1} << 29, besides));
        double held = 0;
        for (size_t i = 0; i < asked.size(); ++i) {
            uint32_t n = 0;
            if (uint64_t eight; tally.eight(static_cast<size_t>(asked[i]) * 8, eight)) for (; eight; eight >>= 8) n += static_cast<uint32_t>(eight & 0xFF);
            else for (size_t b = 0; b < 8; ++b) n += called(static_cast<size_t>(asked[i]) * 8 + b);
            const double bytes = (n + std::ldexp(several[asked[i] >> kStretch], -kStretch)) * (static_cast<double>(sizeof(Calls::Call)) + static_cast<double>(sizeof(Observation)) / kShares);
            if (held + bytes > room && i > turn.back()) { turn.push_back(i); held = 0; }
            held += bytes;
        }
        turn.push_back(asked.size());
        std::fprintf(stderr, "[memory] judgement: %zu columns in %zu turn%s, room for calls %.0f MB, free %.0f MB\n", asked.size(), turn.size() - 1, turn.size() == 2 ? "" : "s", room / 1048576.0,
                     static_cast<double>(util::freeMemoryBytes()) / 1048576.0);
        if (before) before->several.swap(several); else std::vector<uint32_t>().swap(several);
    }

    // Pass 2: the worth of a call, from columns where all other calls agree; and every call at the asked columns.
    // (TESSERACT_THIN_LETTERS: first the width of the stretch beside a call that tells most about it, by likelihood.)
    struct Learn {
        std::array<double, kMaxQuality + 1> seen{}, wrong{};
        double both = 0, bothWrong = 0;
        std::array<Calls, kShares> calls;      // of the asked columns of this turn
        Calls known;                           // of the known ones, first turn only
        std::vector<uint32_t> noLetter;        // asked columns of this turn where a read that lies here with letters on both sides holds none (N)
    };
    std::vector<Learn> learn(static_cast<size_t>(threads));
    // The base all others agree on when `mine` calls of `base` are taken away, or -1. Four others at least.
    auto others = [&](size_t col, size_t base, uint32_t mine) {
        if (uint64_t all; tally.eight(col * 8, all) && !(all & ~(uint64_t{0xFF000000FF} << (8 * base)))) {       // nobody shows another base
            const uint32_t n = static_cast<uint32_t>(all >> (8 * base) & 0xFF) + static_cast<uint32_t>(all >> (32 + 8 * base) & 0xFF);
            return n >= 4 + mine ? static_cast<int>(base) : -1;
        }
        int agreed = -1;
        uint32_t count = 0;
        for (size_t b = 0; b < 4; ++b) {
            uint32_t x = called(col * 8 + b) + called(col * 8 + 4 + b);
            if (b == base) x -= std::min(x, mine);
            if (x == 0) continue;
            if (agreed >= 0) return -1;
            agreed = static_cast<int>(b);
            count = x;
        }
        return count >= 4 ? agreed : -1;
    };
    std::array<double, kMaxQuality + 1> misread{};          // by worth, for TESSERACT_BEST_LETTER
    if (thinLetters) {
        using Table = std::array<double, 2 * (kMaxQuality + 1)>;      // calls and wrong calls of every worth
        constexpr int kWidths = 6;                                    // 1, 2, 4 .. 32 calls on either side
        const std::array<int, kWidths> kWidth{{1, 2, 4, 8, 16, 32}};
        std::vector<std::vector<Table>> tables(static_cast<size_t>(threads), std::vector<Table>(kWidths, Table{}));
        if (!eachBatch(libraries, threads, 0, [&](const Batch& b, int t) {
                std::vector<uint8_t> worth[kWidths];
                for (size_t i = 0; i < b.reads.size(); ++i) {
                    const Kept& k = kept[2 * b.first + i];
                    if (k.record == UINT32_MAX) continue;
                    const Read& read = b.reads[i];
                    const int len = static_cast<int>(read.seq.size());
                    worthsOf<kWidths>(read, kWidth, worth);
                    for (int x = k.lo; x < k.hi; ++x) {
                        const size_t raw = static_cast<size_t>(k.reverse ? len - 1 - x : x);
                        const int c = baseCode(read.seq[raw]);
                        if (c < 0) continue;
                        const size_t base = static_cast<size_t>(k.reverse ? 3 - c : c);
                        const int truth = others(offset[k.record] + static_cast<size_t>(k.start + x), base, 1);
                        if (truth < 0) continue;
                        for (size_t w = 0; w < static_cast<size_t>(kWidths); ++w) {
                            Table& y = tables[static_cast<size_t>(t)][w];
                            const size_t q = worth[w][raw];
                            ++y[2 * q];
                            y[2 * q + 1] += truth != static_cast<int>(base);
                        }
                    }
                }
            })) return stop("reads-not-readable");
        double best = -1e300;
        for (size_t w = 0; w < static_cast<size_t>(kWidths); ++w) {
            double fit = 0;
            for (size_t q = 0; q <= static_cast<size_t>(kMaxQuality); ++q) {
                double n = 0, x = 0;
                for (const auto& y : tables) { n += y[w][2 * q]; x += y[w][2 * q + 1]; }
                if (x > 0) fit += x * std::log(x / n);
                if (n > x) fit += (n - x) * std::log1p(-x / n);
            }
            if (fit > best) { best = fit; st.calibration.window = 1 << w; }
        }
        for (size_t q = 0; q <= static_cast<size_t>(kMaxQuality); ++q) {        // the prior: half the sum of two qualities is one
            st.calibration.error[q] = std::min(kMostError, std::pow(10.0, -static_cast<double>(q) / 20.0));
            size_t w = 0;
            while ((1 << w) < st.calibration.window) ++w;
            double n = 0, x = 0;
            for (const auto& y : tables) { n += y[w][2 * q]; x += y[w][2 * q + 1]; }
            misread[q] = std::min(kMostError, shrink(x, n, st.calibration.error[q], kQualityWeight));      // what the second pass will find
        }
    }
    // TESSERACT_BEST_LETTER: what stands behind the text of a column, as a quality: that all calls that show it are misread. Then the
    // reads of a fixed spread of pairs teach how many are foreign. A difference is worth nothing where the text has no read of its own.
    std::vector<uint8_t> behind;
    const auto chanceOf = [&](size_t col, size_t worthHere) {
        const double text = behind[col] == 0 ? kMostError : std::pow(10.0, -behind[col] / 10.0);
        return static_cast<float>(std::max(1e-9, std::min(kMostError, misread[worthHere] + text)));
    };
    // Letters that differ, before it is known what stands behind the text there.
    struct Unlike { uint32_t col; uint8_t worth; };
    // The differences of a placed read, in the order of the record; worth: of its calls, along the record.
    const auto differences = [&](const Read& read, const Kept& k, const std::vector<uint8_t>& along, Differences& d, std::vector<size_t>* where) {
        const std::string& text = records[k.record];
        d.columns = 0;
        d.chance.clear();
        if (where) where->clear();
        eachCall(read, k, [&](size_t col, size_t base, int, size_t) {
            const size_t at = col - offset[k.record];
            const int w = baseCode(text[at]);
            if (w < 0 || unknown(col)) return;
            ++d.columns;
            if (w == static_cast<int>(base)) return;
            d.chance.push_back(chanceOf(col, along[static_cast<size_t>(static_cast<long long>(at) - k.start)]));
            if (where) where->push_back(col);
        });
    };
    if (weighed) {
        behind.assign(offset.back(), 0);
        std::array<int, kMaxQuality + 1> worthAsQuality{};
        for (size_t q = 0; q <= static_cast<size_t>(kMaxQuality); ++q) worthAsQuality[q] = static_cast<int>(std::lround(-10.0 * std::log10(misread[q])));
        const size_t step = st.pairs / kOriginPairs + 1;
        struct Heard { uint64_t read; uint32_t columns; size_t from, to; };      // a read of the spread that differs, and where its letters stand in `unlike`
        struct Taught { std::vector<Heard> reads; std::vector<Unlike> unlike; std::vector<double> clean; };
        std::vector<Taught> taught(static_cast<size_t>(threads));
        if (!eachBatch(libraries, threads, 0, [&](const Batch& b, int t) {
                Taught& mine = taught[static_cast<size_t>(t)];
                std::vector<uint8_t> worth;
                for (size_t i = 0; i < b.reads.size(); ++i) {
                    const Kept& k = kept[2 * b.first + i];
                    if (k.record == UINT32_MAX) continue;
                    worthOf(b.reads[i], st.calibration.window, worth);
                    if (k.reverse) std::reverse(worth.begin(), worth.end());
                    const std::string& text = records[k.record];
                    const bool teaches = (b.first + i / 2) % step == 0;
                    Heard own{2 * b.first + i, 0, mine.unlike.size(), 0};
                    eachCall(b.reads[i], k, [&](size_t col, size_t base, int, size_t) {
                        const size_t at = col - offset[k.record];
                        if (unknown(col)) return;
                        const int w = baseCode(text[at]);
                        own.columns += w >= 0;
                        const uint8_t worthHere = worth[static_cast<size_t>(static_cast<long long>(at) - k.start)];
                        if (w != static_cast<int>(base)) { if (teaches && w >= 0) mine.unlike.push_back({static_cast<uint32_t>(col), worthHere}); return; }
                        const int more = worthAsQuality[worthHere];
                        uint8_t was = __atomic_load_n(&behind[col], __ATOMIC_RELAXED);
                        while (was != 255 && !__atomic_compare_exchange_n(&behind[col], &was, static_cast<uint8_t>(std::min(255, was + more)), true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
                    });
                    if (!teaches) continue;
                    own.to = mine.unlike.size();
                    if (own.to > own.from) { mine.reads.push_back(own); continue; }
                    if (mine.clean.size() <= own.columns) mine.clean.resize(own.columns + 1, 0);
                    ++mine.clean[own.columns];
                }
            })) return stop("reads-not-readable");
        std::vector<Differences> all;
        std::vector<double> clean;
        for (Taught& x : taught) {
            const size_t before = all.size();
            all.resize(before + x.reads.size());
            secondlayer::parallel((x.reads.size() + 4095) / 4096, threads, [&](size_t block) {
                for (size_t i = block * 4096; i < std::min(x.reads.size(), (block + 1) * 4096); ++i) {
                    Differences& d = all[before + i];
                    d.read = x.reads[i].read;
                    d.columns = x.reads[i].columns;
                    for (size_t u = x.reads[i].from; u < x.reads[i].to; ++u) d.chance.push_back(chanceOf(x.unlike[u].col, x.unlike[u].worth));
                }
            });
            std::vector<Heard>().swap(x.reads);
            std::vector<Unlike>().swap(x.unlike);
            if (clean.size() < x.clean.size()) clean.resize(x.clean.size(), 0);
            for (size_t n = 0; n < x.clean.size(); ++n) clean[n] += x.clean[n];
        }
        ::steady::sort(all.begin(), all.end(), [](const Differences& a, const Differences& b) { return a.read < b.read; });
        st.origin = learnOrigin(all, clean);
        st.calibration.divergence = st.origin.divergence();
    }
    size_t from = 0, to = 0, share = 1;   // the asked columns of this turn, and how many of them are a share
    bool learning = false;
    const auto secondPass = [&] {
        share = (to - from) / kShares + 1;
        const uint32_t least = from < to ? asked[from] : 1, most = from < to ? asked[to - 1] : 0;     // the first and the last of them
        return eachBatch(libraries, threads, 0, [&](const Batch& b, int t) {
            Learn& me = learn[static_cast<size_t>(t)];
            std::vector<uint8_t> worth;       // by the record's coordinates of the read at hand; empty = the quality itself
            size_t worthAt = 0;
            auto weigh = [&](const Read& read, const auto& p) {
                if (!thinLetters) return;
                worthOf(read, st.calibration.window, worth);
                if (p.reverse) std::reverse(worth.begin(), worth.end());
                worthAt = offset[p.record] + static_cast<size_t>(p.start + p.lo) - p.lo;
            };
            auto worthOfCall = [&](size_t col, int q) { return thinLetters ? worth[col - worthAt] : static_cast<uint8_t>(q); };
            std::vector<int8_t> first;
            std::vector<Place> several;
            Differences own;
            std::vector<size_t> differs;
            std::vector<uint8_t> strangeAt;
            for (size_t i = 0; i + 1 < b.reads.size(); i += 2) {
                const Kept& x = kept[2 * b.first + i];
                const Kept& y = kept[2 * b.first + i + 1];
                const bool two = x.record != UINT32_MAX && y.record != UINT32_MAX;
                auto front = [&](const Kept& k, size_t len) {   // where the molecule begins, with its direction
                    return (offset[k.record] + (1u << 20) + static_cast<uint64_t>(static_cast<int64_t>(k.start) + (k.reverse ? static_cast<int64_t>(len) : 0))) << 1 | k.reverse; };
                const uint32_t molecule = two ? moleculeOf(front(x, b.reads[i].seq.size()), front(y, b.reads[i + 1].seq.size()))
                    : x.record != UINT32_MAX ? moleculeOf(front(x, b.reads[i].seq.size()), ~static_cast<uint64_t>(b.reads[i].seq.size()))
                    : y.record != UINT32_MAX ? moleculeOf(front(y, b.reads[i + 1].seq.size()), ~static_cast<uint64_t>(b.reads[i + 1].seq.size()))
                                             : moleculeOf(~static_cast<uint64_t>(b.first + i / 2), 1);
                size_t firstAt = 0;
                first.clear();
                for (size_t m = 0; m < 2; ++m) {
                    const Kept& k = m ? y : x;
                    const Read& read = b.reads[i + m];
                    if (k.record == UINT32_MAX) {
                        if (k.from() > most || k.to() <= least) continue;      // none of its places is there
                        index->places(read, several);
                        for (const Place& p : several) {
                            weigh(read, p);
                            eachCall(read, p, [&](size_t col, size_t base, int q, size_t d) {
                                if (!isAsked.has(col) || unknown(col) || static_cast<int>(base) != baseCode(records[p.record][col - offset[p.record]])) return;
                                const size_t i = isAsked.at(col);
                                if (i < from || i >= to) return;
                                Observation o; o.aside = true; o.fragment = molecule; o.base = static_cast<uint8_t>(base); o.quality = worthOfCall(col, q); o.strand = static_cast<uint8_t>(d);
                                me.calls[(i - from) / share].add(i - from, o); });
                        }
                        continue;
                    }
                    if (!learning) {
                        const size_t begin = offset[k.record] + static_cast<size_t>(k.start + k.lo);
                        if (begin > most || begin + static_cast<size_t>(k.hi - k.lo) <= least) continue;
                    }
                    if (m == 0 && two && y.record == k.record) { firstAt = offset[k.record] + static_cast<size_t>(std::max(0, k.start + k.lo)); first.assign(k.hi - k.lo + 1u, -1); }
                    // Contradictions of this read by calls that count, and whether part of it is left over.
                    const std::string& text = records[k.record];
                    const int len = static_cast<int>(read.seq.size());
                    const int before = std::max(0, -k.start), behind = std::max(0, static_cast<int>(k.start + static_cast<int64_t>(len) - static_cast<int64_t>(text.size())));
                    const bool partly = k.lo - before >= kLeftOver || len - behind - k.hi >= kLeftOver;
                    int against = 0, solid = 0;       // solid: against letters that more than one molecule shows (two calls of both strands may be the mates of one)
                    weigh(read, k);
                    // TESSERACT_BEST_LETTER: how likely the read is foreign, for a column that differs by the others, for the rest by all.
                    uint8_t strange = 0;
                    double strangeAll = 0;
                    if (weighed) {
                        differences(read, k, worth, own, &differs);
                        strangeAll = foreignChance(st.origin, own, -1);
                        strange = foreignCode(strangeAll);
                        strangeAt.clear();
                        for (size_t x = 0; x < differs.size(); ++x) strangeAt.push_back(foreignCode(foreignChance(st.origin, own, static_cast<long>(x))));
                    }
                    eachCall(read, k, [&](size_t col, size_t base, int q, size_t) {
                        const int w = baseCode(text[col - offset[k.record]]);
                        const bool here = w >= 0 && w != static_cast<int>(base) && q >= kSoftQuality && !unknown(col);
                        against += here;
                        if (here && placed) { const uint32_t f = called(col * 8 + static_cast<size_t>(w)), r = called(col * 8 + 4 + static_cast<size_t>(w)); solid += f + r > 2 || f == 2 || r == 2; } });
                    uint8_t belongs = 0;
                    if (placed) {
                        const Kept& other = m ? x : y;
                        const auto as = [](const Kept& z) { Place p; p.record = z.record; p.start = z.start; p.reverse = z.reverse; return p; };
                        const int far = two ? insertOf(as(k), len, as(other), static_cast<int>(b.reads[i + 1 - m].seq.size())) : 0;
                        const bool mate = far > 0 && far >= st.insertLow && far <= st.insertHigh, letters = solid == 0 && !partly;
                        belongs = static_cast<uint8_t>(mate && letters ? 1 : mate || letters ? 2 : 3);
                    }
                    if (!partly && baseless(read.seq)) {
                        const auto letterAt = [&](int i) { return baseCode(read.seq[static_cast<size_t>(k.reverse ? len - 1 - i : i)]) >= 0; };
                        int a = k.lo, z = k.hi;
                        while (a < z && !letterAt(a)) ++a;
                        while (z > a && !letterAt(z - 1)) --z;
                        for (int i = a; i < z; ++i) if (!letterAt(i)) {
                            const size_t col = offset[k.record] + static_cast<size_t>(k.start + i);
                            if (const size_t of = isAsked.has(col) ? isAsked.at(col) : to; of >= from && of < to) me.noLetter.push_back(static_cast<uint32_t>(col));
                        }
                    }
                    size_t next = 0;               // of `differs`, the columns come in their order
                    eachCall(read, k, [&](size_t col, size_t base, int q, size_t d) {
                        const bool nobody = unknown(col), here = q >= kSoftQuality && !nobody && static_cast<int>(base) != baseCode(text[col - offset[k.record]]);
                        const bool aside = partly || (!weighed && against - here > 0);
                        size_t differ = SIZE_MAX;             // its place in `differs`
                        while (next < differs.size() && differs[next] < col) ++next;
                        if (next < differs.size() && differs[next] == col) differ = next;
                        const bool teaches = learning && !aside && isKnown.has(col);
                        const bool agrees = !nobody && static_cast<int>(base) == baseCode(text[col - offset[k.record]]);
                        if (teaches || (isAsked.has(col) && (!aside || agrees || loneJudged || nobody))) {
                            Observation o; o.aside = aside; if (aside && !agrees) o.place = belongs; o.fragment = molecule; o.base = static_cast<uint8_t>(base); o.quality = worthOfCall(col, q); o.strand = static_cast<uint8_t>(d);
                            if (weighed) o.foreign = differ == SIZE_MAX ? strange : strangeAt[differ];
                            if (teaches) me.known.add(isKnown.at(col), o);
                            if (const size_t i = isAsked.has(col) ? isAsked.at(col) : to; i >= from && i < to) me.calls[(i - from) / share].add(i - from, o);
                        }
                        if (!learning) return;
                        // A letter of a foreign read that differs is no misread one: it counts as far as it may be one.
                        const double misreadHere = differ == SIZE_MAX ? 1.0 : misreadShare(st.origin, strangeAll, own.chance[differ]);
                        const int truth = others(col, base, 1);
                        if (truth >= 0) { const size_t v = worthOfCall(col, q); ++me.seen[v]; if (truth != static_cast<int>(base)) me.wrong[v] += misreadHere; }
                        if (m == 0) { if (col >= firstAt && col - firstAt < first.size()) first[col - firstAt] = static_cast<int8_t>(q >= 20 ? base : 4); }
                        else if (q >= 20 && col >= firstAt && col - firstAt < first.size() && first[col - firstAt] == static_cast<int8_t>(base)) {
                            const int agreed = others(col, base, 2);
                            if (agreed >= 0) { ++me.both; if (agreed != static_cast<int>(base)) me.bothWrong += misreadHere; }
                        }
                    });
                }
            }
        }); };
    learning = true;
    to = turn[1];
    if (!secondPass()) return stop("reads-not-readable");
    learning = false;

    Calibration& cal = st.calibration;
    double wrong = 0, both = 0, bothWrong = 0;
    for (size_t q = 0; q <= static_cast<size_t>(kMaxQuality); ++q) {
        double s = 0, w = 0;
        for (const Learn& l : learn) { s += l.seen[q]; w += l.wrong[q]; }
        st.learned += s;
        wrong += w;
        cal.error[q] = std::min(kMostError, shrink(w, s, cal.error[q], kQualityWeight));
    }
    for (const Learn& l : learn) { both += l.both; bothWrong += l.bothWrong; }
    if (st.learned < kLeastLearning) return stop("too-few-agreeing-columns");
    cal.usable = true;
    cal.molecule = shrink(bothWrong, both, cal.molecule, kMoleculeWeight);
    const double mean = std::max(1e-6, wrong / st.learned);
    // Columns with a second base beyond reading errors, on both strands.
    double open = 0, twoBases = 0;
    const double limit = -std::log(static_cast<double>(st.columns));
    std::vector<std::array<size_t, 2>> openIn(records.size(), {{0, 0}});     // and those with two bases
    eachRecord([&](size_t c) { for (size_t col = offset[c]; col < offset[c + 1]; ++col) {
        uint32_t q[8];
        for (size_t b = 0; b < 8; ++b) q[b] = called(col * 8 + b);
        uint32_t d[2] = {0, 0}, sum[4];
        for (size_t b = 0; b < 4; ++b) { d[0] += q[b]; d[1] += q[4 + b]; sum[b] = q[b] + q[4 + b]; }
        if (d[0] < 4 || d[1] < 4) continue;
        ++openIn[c][0];
        size_t top = 0;
        for (size_t b = 1; b < 4; ++b) if (sum[b] > sum[top]) top = b;
        size_t next = top == 0 ? 1 : 0;
        for (size_t b = 0; b < 4; ++b) if (b != top && sum[b] > sum[next]) next = b;
        if (q[next] > 0 && q[4 + next] > 0 && sum[next] * 5 >= d[0] + d[1] && logBinomialTail(d[0] + d[1], sum[next], mean) < limit) ++openIn[c][1];
    } });
    for (const auto& x : openIn) { open += static_cast<double>(x[0]); twoBases += static_cast<double>(x[1]); }
    cal.second = shrink(twoBases, open, cal.second, kRateWeight);

    const auto partsOf = [&](const auto& which) { std::vector<Calls*> p; for (Learn& l : learn) p.push_back(&which(l)); return p; };
    {
        ByColumn of(0, known.size(), partsOf([](Learn& l) -> Calls& { return l.known; }), threads);
        std::vector<KnownStrand> strands(2 * known.size());      // those that teach nothing stay empty
        secondlayer::parallel(known.size(), threads, [&](size_t at) {
            Observation* const calls = &of.calls[0];
            Observation *const border[3] = {calls + of.begin[at], std::partition(calls + of.begin[at], calls + of.begin[at + 1], [](const Observation& o) { return o.strand == 0; }), calls + of.begin[at + 1]};
            for (uint8_t d = 0; d < 2; ++d) {   // strand d is read against the good calls of the other one
                int truth = -1;
                size_t good = 0;
                bool agreed = true;
                for (const Observation* o = border[1 - d]; o != border[2 - d]; ++o) {
                    if (cal.weak(o->quality)) continue;
                    if (truth >= 0 && truth != o->base) agreed = false;
                    truth = o->base;
                    ++good;
                }
                if (good < 3 || !agreed) continue;
                ::steady::sort(border[d], border[d + 1], [](const Observation& a, const Observation& b) {
                    return a.base != b.base ? a.base < b.base : a.quality < b.quality; });
                strands[2 * at + d] = {static_cast<uint8_t>(truth), static_cast<uint32_t>(good), border[d], border[d + 1]};
            }
        });
        learnStrands(strands, cal, threads);
    }
    if (learnOnly) return st;
    // How many calls a column of record c may hold by its own depth: a wrong base is contradicted by the depth of
    // its place, more comes from a copy that the records do not hold. Median and spread of the record's columns,
    // the spread never below that of counting; the limit is passed by chance once in kWrongCost.
    const std::unique_ptr<std::once_flag[]> known1(new std::once_flag[records.size()]);
    std::vector<double> limits(records.size(), 0);
    auto depthLimit = [&](size_t c) {
        std::call_once(known1[c], [&] {
            std::vector<uint32_t> d;
            for (size_t col = offset[c]; col < offset[c + 1]; ++col) { uint32_t n = 0; for (size_t b = 0; b < 8; ++b) n += called(col * 8 + b); d.push_back(n); }
            const auto middle = d.begin() + static_cast<long>(d.size() / 2);
            std::nth_element(d.begin(), middle, d.end());
            const uint32_t median = *middle;
            for (uint32_t& x : d) x = x > median ? x - median : median - x;
            std::nth_element(d.begin(), middle, d.end());
            limits[c] = median + kNormalLimit * std::max(kSpread * *middle, std::sqrt(static_cast<double>(median)));
        });
        return limits[c];
    };
    // The judgement of the asked columns, turn by turn and in blocks; the order of the calls does not matter. What a contested column
    // comes to depends on how many of them are wrong, which is known when all have been judged; all others are settled at once.
    struct Open { uint32_t col, by[4]; Evidence e; bool thin = false, guessed = false, single = false, lone = false; uint32_t molecules[4] = {0, 0, 0, 0}; bool firm[4] = {false, false, false, false}, hindered = false; std::array<uint8_t, 4> others{{0, 0, 0, 0}}; };   // single: asked only because one molecule shows it; lone: TESSERACT_LONE_JUDGED; molecules: that show a letter; firm: one of its calls is no weak one; hindered: reads that were set aside speak against the letter of the others
    struct Rest { uint32_t col, fragments; float of[8]; };                // of an uncontested one, for wrongOut: Evidence::of(), four doubles
    struct Judged {                                                       // of a block of columns
        std::vector<Site> sites;
        std::vector<std::pair<uint32_t, double>> kept;                    // columns whose base stays, and how likely it is wrong
        std::vector<double> argued, lone;
        std::vector<Open> open;
        std::vector<Rest> rest;
        size_t unseen = 0, noLetter = 0, foreign = 0;
    };
    const auto recordOf = [&](size_t col) { return static_cast<size_t>(std::upper_bound(offset.begin(), offset.end(), col) - offset.begin()) - 1; };
    const auto restOf = [](const Open& o) {
        const double of[4] = {o.e.of(0), o.e.of(1), o.e.of(2), o.e.of(3)};
        Rest x;
        x.col = o.col;
        x.fragments = static_cast<uint32_t>(o.e.fragments);
        std::memcpy(x.of, of, sizeof(of));
        return x;
    };
    // A sequence does not begin or end with N, and an N beside a gap would lengthen the gap.
    const auto atEdge = [](const std::string& text, size_t p) { return p == 0 || p + 1 == text.size() || baseCode(text[p - 1]) < 0 || baseCode(text[p + 1]) < 0; };
    // Whatever the text of this sample is worth elsewhere: a letter that a single read shows is shown as what it is.
    const auto trustIn = [&](const Told& x) { return x.fragments < 2 ? 0.75 : st.trust.priorWrong(x); };
    const auto toldOf = [](const Open& o, int written) {
        Told x;
        double all = 0;
        for (size_t b = 0; b < 4; ++b) { all += o.e.of(b); x.calls[b] = o.by[b]; }
        x.own = all > 0 ? o.e.of(static_cast<size_t>(written)) / all : 0;
        x.fragments = static_cast<uint32_t>(o.e.fragments);
        x.written = static_cast<uint8_t>(written);
        x.two = bothReal(o.e);
        return x;
    };
    const auto settle = [&](const Open& o, Judged& mine) {
        const size_t c = recordOf(o.col);
        Site s;
        s.record = c;
        s.position = o.col - offset[c];
        s.written = records[c][s.position];
        const int w = baseCode(s.written);
        const bool calibrated = o.thin || trusting || o.lone;                 // on this library, and the loss says N
        Decision d = decide(o.e, w, o.lone ? st.loneWrong : o.guessed ? 0.75 : trusting ? trustIn(toldOf(o, w)) : o.thin ? 0.75 : st.contestedWrong);
        if (calibrated && d.action == Action::Doubt) d.action = Action::Mask;
        // Bad calls alone make no letter where none was known, and what the reads that were set aside speak against is none.
        if (d.action == Action::Keep && (o.hindered || (o.guessed && (tellAll || unknown(o.col)) && !o.firm[static_cast<size_t>(w)]))) d.action = Action::Mask;
        if (singleSmall && o.e.fragments == 1 && d.action == Action::Keep) { d.action = Action::Mask; s.single = true; }
        if (d.action == Action::Mask || d.action == Action::Doubt) {
            uint32_t against = 0;
            const int own = o.guessed && (tellAll || unknown(o.col)) ? d.best : w;               // the letter that is to stand there
            for (size_t b = 0; b < 8; ++b) if (static_cast<int>(b & 3) != own) against += called(static_cast<size_t>(o.col) * 8 + b);
            if (against > depthLimit(c)) { d.action = Action::Mixed; ++mine.foreign; }
        }
        if (o.lone) {
            s.contradicted = true;
            s.others = o.others;
            if (d.action == Action::Mixed) d.action = Action::Mask;           // two letters are real, and one molecule does not say which one is that of this place
            else s.replaced = d.best != w && kWrongCost * (1.0 - d.chance[static_cast<size_t>(d.best)]) <= 1.0;
        }
        if (d.action == Action::Keep) mine.kept.push_back({o.col, d.wrong});
        if (d.action == Action::Keep && !(o.guessed && (tellAll || secondLook))) return;
        if (weighed && calibrated) {
            s.bestWrong = d.action == Action::Mask ? d.bestWrong : 1.0;
            s.misread = misreadChance(o.e, w);
            s.bestMisread = misreadChance(o.e, d.best);
        }
        else if (weighed && d.action == Action::Mask) s.bestWrong = d.bestWrong;
        if (d.action == Action::Mask && atEdge(records[c], s.position)) d.action = Action::Doubt;
        s.action = d.action;
        s.wrong = d.wrong;
        s.best = codeBase(d.best);
        s.fragments = static_cast<uint32_t>(o.e.fragments);
        s.forWritten = o.by[static_cast<size_t>(w)];
        s.forBest = o.by[static_cast<size_t>(d.best)];
        s.agree = o.molecules[static_cast<size_t>(d.best)];
        s.firm = o.firm[static_cast<size_t>(d.best)] && !o.hindered;
        for (size_t b = 0; b < 4; ++b) s.chance[b] = static_cast<float>(d.chance[b]);
        mine.sites.push_back(s);
    };
    if (thinLetters && wrongOut) {
        wrongOut->resize(records.size());
        eachRecord([&](size_t c) { (*wrongOut)[c].assign(records[c].size(), 0.0f); });
    }
    std::vector<std::pair<uint32_t, double>> stay;                        // Judged::kept of all blocks
    std::vector<double> argued, loneOdds;
    std::vector<Open> undecided;
    std::vector<std::vector<Rest>> rest;                                  // by block
    const auto collect = [&](std::vector<Judged>& by) {
        for (Judged& j : by) {
            sites.insert(sites.end(), j.sites.begin(), j.sites.end());
            stay.insert(stay.end(), j.kept.begin(), j.kept.end());
            argued.insert(argued.end(), j.argued.begin(), j.argued.end());
            loneOdds.insert(loneOdds.end(), j.lone.begin(), j.lone.end());
            undecided.insert(undecided.end(), j.open.begin(), j.open.end());
            if (!j.rest.empty()) { j.rest.shrink_to_fit(); rest.push_back(std::move(j.rest)); }
            st.unseen += j.unseen;
            st.noLetter += j.noLetter;
            st.foreign += j.foreign;
            j = Judged();
        }
    };
    constexpr size_t kBlock = 4096;            // columns that one thread takes at a time
    const Judge judged(cal);
    std::vector<uint32_t> noLetter;            // Learn::noLetter of all threads, this turn
    for (size_t at = 0; at + 1 < turn.size(); ++at) {
        if (at > 0) {
            from = turn[at];
            to = turn[at + 1];
            if (!secondPass()) { sites.clear(); return stop("reads-not-readable"); }
        }
        if (at + 2 == turn.size()) { own.reset(); if (!before) std::vector<Kept>().swap(kept); }     // the last time they were asked
        noLetter.clear();
        for (Learn& l : learn) { noLetter.insert(noLetter.end(), l.noLetter.begin(), l.noLetter.end()); l.noLetter.clear(); }
        ::steady::sort(noLetter.begin(), noLetter.end());
        for (size_t some = from; some < to; some += share) {
        const size_t columns = std::min(share, to - some);
        ByColumn of(some - from, columns, partsOf([&](Learn& l) -> Calls& { return l.calls[(some - from) / share]; }), threads);
        std::vector<Judged> by((columns + kBlock - 1) / kBlock);
        secondlayer::parallel(by.size(), threads, [&](size_t block) {
            Judged& mine = by[block];
            for (size_t i = block * kBlock; i < std::min(columns, (block + 1) * kBlock); ++i) {
                const uint32_t col = asked[some + i];
                Observation *const here = &of.calls[0] + of.begin[i], *const last = &of.calls[0] + of.begin[i + 1];
                Observation *const end = placed ? std::partition(here, last, [](const Observation& x) { return x.place == 0; }) : last;       // behind it the calls that are not heard
                Open o;
                o.col = col;
                std::fill(o.by, o.by + 4, 0u);
                for (const Observation* x = here; x != end; ++x) ++o.by[x->base & 3];
                // Products of rounded numbers depend on their order: one order whatever the threads did.
                const auto inOrder = [](const Observation& a, const Observation& b) {
                    if (a.fragment != b.fragment) return a.fragment < b.fragment;
                    if (a.base != b.base) return a.base < b.base;
                    return a.quality != b.quality ? a.quality < b.quality : a.strand < b.strand; };
                ::steady::sort(here, end, inOrder);
                o.e = judged(here, end);
                const auto count = [&](const Observation* to) {               // molecules by letter; one that shows two counts for both
                    std::fill(o.molecules, o.molecules + 4, 0u);
                    std::fill(o.firm, o.firm + 4, false);
                    const Observation* prior = nullptr;
                    for (const Observation* x = here; x != to; ++x) {
                        o.molecules[x->base & 3] += !prior || prior->fragment != x->fragment || prior->base != x->base;
                        o.firm[x->base & 3] |= !cal.weak(x->quality);
                        prior = x;
                    }
                };
                count(end);
                // Where no letter is known, the reads that contradict the text beside it are asked as well, if they belong there: one of them may be the only
                // good one, and the text the fault of the same bad calls that would fill the place. They may hinder the letter that the others show and
                // never bear one: a read of bad calls has its mate at the right distance too.
                if (unknown(col) && o.e.fragments > 0) {
                    Observation* const to = std::partition(end, last, [](const Observation& x) { return x.place < 3; });
                    if (to != end) {
                        size_t best = 0;
                        for (size_t b = 1; b < 4; ++b) if (o.e.of(b) > o.e.of(best)) best = b;
                        ::steady::sort(here, to, inOrder);
                        const Evidence all = judged(here, to);
                        if (kWrongCost * decide(all, static_cast<int>(best), 0.75).wrong > 1.0) {
                            o.hindered = true;
                            o.e = all;
                            std::fill(o.by, o.by + 4, 0u);
                            for (const Observation* x = here; x != to; ++x) ++o.by[x->base & 3];
                            count(to);
                        }
                    }
                }
                if (loneJudged && !unknown(col)) {
                    const int w = baseCode(records[recordOf(col)][col - offset[recordOf(col)]]);
                    Observation* const to = std::partition(end, last, [](const Observation& x) { return x.place < 3; });
                    bool contradicted = to != end;
                    for (const Observation* x = here; x != end; ++x) contradicted |= x->base != w;
                    if (o.molecules[w] < 2 && contradicted) {
                        // What it is worth without these reads stays part of what all contested letters of the sample teach.
                        if (const double odds = oddsAgainst(o.e, w); o.e.fragments > 0 && contested(odds) && !bothReal(o.e)) mine.argued.push_back(odds);
                        for (const Observation* x = here; x != last; ++x) if (x->base != w && o.others[x->place] < 255) ++o.others[x->place];
                        ::steady::sort(here, to, inOrder);
                        std::fill(o.by, o.by + 4, 0u);
                        for (const Observation* x = here; x != to; ++x) ++o.by[x->base & 3];
                        o.e = judged(here, to);
                        count(to);
                        o.lone = true;
                        if (!bothReal(o.e)) mine.lone.push_back(oddsAgainst(o.e, w));
                        mine.open.push_back(o);
                        continue;
                    }
                }
                if (seen && isTold && isTold->has(col)) {                                // every column once, whatever the thread
                    const int w = baseCode(records[recordOf(col)][col - offset[recordOf(col)]]);
                    Witness& y = (*seen)[isTold->at(col)];
                    const Decision d = decide(o.e, w, 0.75);
                    y.wrong = o.e.fragments ? static_cast<float>(d.wrong) : 0.75f;
                    y.best = static_cast<uint8_t>(o.e.fragments ? d.best : w);
                    y.fragments = static_cast<uint16_t>(std::min<size_t>(o.e.fragments, UINT16_MAX));
                    y.forWritten = static_cast<uint16_t>(std::min<uint32_t>(o.by[w], UINT16_MAX));
                    y.forBest = static_cast<uint16_t>(std::min<uint32_t>(o.by[y.best], UINT16_MAX));
                }
                if (o.e.fragments == 0) {
                    ++mine.unseen;
                    Site s;
                    s.record = recordOf(col); s.position = col - offset[s.record]; s.written = records[s.record][s.position]; s.action = Action::Unseen;
                    // Every read that lies here holds N: the letter under it came with none of them (packed in two bits, an N is an A). One in four is right by chance.
                    if (std::binary_search(noLetter.begin(), noLetter.end(), col)) { s.placeholder = true; s.wrong = 0.75; ++mine.noLetter; }
                    mine.sites.push_back(s);
                    if (thinLetters && wrongOut) (*wrongOut)[s.record][s.position] = -1.0f;
                    continue;
                }
                const size_t c = recordOf(col);
                const double odds = oddsAgainst(o.e, baseCode(records[c][col - offset[c]]));
                if (contested(odds) && !bothReal(o.e) && !unknown(col)) mine.argued.push_back(odds);
                // TESSERACT_THIN_LETTERS: fewer than kMaskFragments molecules. The written base was taken from these same calls, so
                // being written is no further evidence for it: all four bases are equally likely before.
                // The same holds for a letter that was guessed, at any number of molecules.
                o.guessed = std::binary_search(chosen.begin(), chosen.end(), col)
                            || (trusting && !heldTrust.chosen.empty() && std::binary_search(heldTrust.chosen.begin(), heldTrust.chosen.end(), Trust::around(records[c], col - offset[c])));
                if (trusting) {
                    const int w = baseCode(records[c][col - offset[c]]);
                    const uint32_t shown = o.by[0] + o.by[1] + o.by[2] + o.by[3];
                    const bool contradicted = o.by[static_cast<size_t>(w)] != shown;
                    o.single = !contradicted && !contested(3 * odds) && singleSmall && o.e.fragments == 1;      // 3: being written may say nothing at all
                    if (contradicted || contested(3 * odds) || o.single || (o.guessed && (tellAll || unknown(o.col)))) mine.open.push_back(o);
                    else {
                        agree(c, o.e.fragments);
                        if (wrongOut) mine.rest.push_back(restOf(o));
                    }
                    continue;
                }
                o.thin = (thinLetters && o.e.fragments < kMaskFragments) || o.guessed;
                if (thinLetters && wrongOut) {
                    if (o.thin) (*wrongOut)[c][col - offset[c]] = static_cast<float>(decide(o.e, baseCode(records[c][col - offset[c]]), 0.75).wrong);
                    else if (!contested(odds)) mine.rest.push_back(restOf(o));
                }
                if (o.thin) settle(o, mine);
                else if (contested(odds)) mine.open.push_back(o);
            }
        });
        collect(by);
        }
    }
    st.contestedColumns = argued.size();
    st.contestedWrong = learnShare(argued);
    st.loneWrong = learnShare(loneOdds);
    st.loneColumns = loneOdds.size();
    if (trusting) {
        std::vector<double> alike(kDepths, 0);
        for (size_t i = 0; i < agreeing.size(); ++i) alike[i % kDepths] += agreeing[i];
        while (alike.size() > 1 && alike.back() == 0) alike.pop_back();
        std::vector<Differing::Column> open;
        const auto differs = [](const Open& o) { return o.e.fragments > 1 && (o.by[0] > 0) + (o.by[1] > 0) + (o.by[2] > 0) + (o.by[3] > 0) > 1; };
        for (const Open& o : undecided) {
            if (!differs(o)) { agree(recordOf(o.col), o.e.fragments); continue; }
            double one = 0, two = 0;
            for (size_t b = 0; b < 4; ++b) { one += o.e.one[b]; two += o.e.two[b]; }
            open.push_back({static_cast<uint32_t>(recordOf(o.col)), static_cast<uint32_t>(std::min<size_t>(o.e.fragments, UINT16_MAX)), two * (1.0 - cal.second) / std::max(two * (1.0 - cal.second) + one * cal.second, 1e-300)});
        }
        const Differing d = learnDiffering(open, agreeing, kDepths, cal.second);
        st.differing = d.rate;
        std::vector<Told> told;
        told.reserve(undecided.size());
        for (Open& o : undecided) {
            if (differs(o)) o.e = withShare(o.e, cal.second, d.share(recordOf(o.col), o.e.fragments));
            if (!o.guessed && !o.single) told.push_back(toldOf(o, baseCode(records[recordOf(o.col)][o.col - offset[recordOf(o.col)]])));
        }
        st.trust = heldTrust.learned() ? heldTrust : learnTrust(told, alike);
    }
    {
        const auto tell = [&](uint32_t col, const std::array<double, 4>& of, const Open* o, uint32_t fragments) {
            const size_t c = recordOf(col);
            const int w = baseCode(records[c][col - offset[c]]);
            double prior = st.contestedWrong;
            if (trusting && o) prior = o->guessed ? 0.75 : trustIn(toldOf(*o, w));
            else if (trusting) {                                             // all its calls say what is written
                Told x;
                x.calls[static_cast<size_t>(w)] = 1;
                x.fragments = fragments;
                x.written = static_cast<uint8_t>(w);
                prior = trustIn(x);
            }
            Decision d;
            weighBases(of, w, prior, d);
            (*wrongOut)[c][col - offset[c]] = static_cast<float>(d.wrong);
        };
        secondlayer::parallel(rest.size(), threads, [&](size_t block) {
            for (const Rest& x : rest[block]) {
                std::array<double, 4> of;
                std::memcpy(of.data(), x.of, sizeof(x.of));
                tell(x.col, of, nullptr, x.fragments);
            }
            std::vector<Rest>().swap(rest[block]);
        });
        std::vector<Judged> by((undecided.size() + kBlock - 1) / kBlock);
        secondlayer::parallel(by.size(), threads, [&](size_t block) {
            for (size_t i = block * kBlock; i < std::min(undecided.size(), (block + 1) * kBlock); ++i) {
                const Open& o = undecided[i];
                if (thinLetters && wrongOut) tell(o.col, {{o.e.of(0), o.e.of(1), o.e.of(2), o.e.of(3)}}, &o, 0);
                settle(o, by[block]);
            }
        });
        const size_t before = stay.size();
        collect(by);
        std::inplace_merge(stay.begin(), stay.begin() + static_cast<long>(before), stay.end());
    }
    ::steady::sort(sites.begin(), sites.end(), [](const Site& a, const Site& b) { return a.record != b.record ? a.record < b.record : a.position < b.position; });
    for (const auto& w : stay) st.expectedWrong += w.second;                 // in the order of the columns: sums of rounded numbers depend on it
    st.judged = asked.size();
    if (weighed) {
        std::vector<double> single;
        for (const Site& s : sites) if (lone(s) && kWrongCost * s.wrong > 1) single.push_back(s.wrong);
        st.lone = singleReadError(std::move(single));
        for (Site& s : sites) {
            if (lone(s) || s.action == Action::Unseen) continue;
            if (s.bestWrong <= st.lone) {
                if (s.best == s.written) s.settled = s.action != Action::Doubt;
                else if (better) better->push_back(s);
            } else if (s.action != Action::Doubt) {
                if (s.misread <= st.lone) s.settled = s.bothReal = true;
                else if (better && s.best != s.written && s.bestMisread <= st.lone) better->push_back(s);
                // Two real bases, and the written letter may be neither of them.
                if (trusting && s.action == Action::Mixed && !s.settled && !atEdge(records[s.record], s.position)) s.action = Action::Mask;
            }
            st.settled += s.settled;
            st.bothReal += s.bothReal;
        }
    }
    for (const Site& s : sites) {
        if (s.replaced) ++st.replaced;
        else if (s.action == Action::Mask) ++st.masked;
        else if (s.action == Action::Mixed) ++st.mixed;
        else if (s.action == Action::Doubt) { ++st.doubtful; st.expectedWrong += s.wrong; }
    }
    if (before) {
        before->tally = std::move(tallied);
        before->kept.swap(kept);
        before->insertLow = st.insertLow;
        before->insertHigh = st.insertHigh;
    }
    st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
    return st;
}

}  // namespace

void worths(const Read& read, const Calibration& c, std::vector<uint8_t>& out) {
    if (c.window > 0) return worthOf(read, c.window, out);
    out.assign(read.seq.size(), kNoQuality);
    if (!read.qual.empty()) for (size_t i = 0; i < out.size(); ++i) out[i] = static_cast<uint8_t>(std::max(0, std::min(kMaxQuality, read.qual[i] - 33)));
}

void holdCalls(size_t bytes) { callRoom = bytes; }

Placer::Placer(const std::vector<std::string>& records, int threads) : impl_(new Impl(records, threads)) {}
Placer::~Placer() = default;
void Placer::places(const Read& read, std::vector<Place>& out) const { impl_->index.places(read, out); }
void Placer::words(const Read& read, std::vector<uint64_t>& out) {
    out.clear();
    eachProbe(read, [&](int, uint64_t f, uint64_t r) { out.push_back(std::min(f, r)); });
}

bool eachPair(const std::vector<Library>& libraries, int threads, size_t most, const std::function<void(size_t, const Read&, const Read&, int)>& fn) {
    return eachBatch(libraries, std::max(1, threads), most, [&](const Batch& b, int worker) {
        for (size_t i = 0; i + 1 < b.reads.size(); i += 2) fn(b.first + i / 2, b.reads[i], b.reads[i + 1], worker);
    });
}

PackedReads::PackedReads(const std::string& text, const std::vector<uint32_t>& lengths) : lengths_(lengths) {
    size_t letters = 0;
    for (const uint32_t n : lengths) letters += n;
    std::array<int, 256> code;
    code.fill(-1);
    size_t at = 0;
    for (const uint32_t n : lengths) {            // the qualities that occur, in the order of their letters
        for (size_t i = at + n + 1; i < at + 2 * size_t{n} + 1; ++i) code[static_cast<unsigned char>(text[i])] = 0;
        at += 2 * size_t{n} + 2;
    }
    for (size_t c = 0; c < code.size(); ++c) if (code[c] == 0) { code[c] = static_cast<int>(values_.size()); values_.push_back(static_cast<char>(c)); }
    while (size_t{1} << bits_ < values_.size()) ++bits_;
    letterWords_ = (letters + 31) / 32;
    words_.assign(letterWords_ + (letters * static_cast<size_t>(bits_) + 63) / 64, 0);
    size_t letter = 0, bit = letterWords_ * 64;
    at = 0;
    for (const uint32_t n : lengths) {
        for (size_t i = 0; i < n; ++i, ++letter) {
            const char given = text[at + i], c = given >= 'a' && given <= 'z' ? static_cast<char>(given - 'a' + 'A') : given;   // as File of copy_bases.cpp reads it
            const uint64_t b = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4;
            if (b == 4) other_.push_back({static_cast<uint32_t>(letter), c});
            else words_[letter / 32] |= b << (2 * (letter % 32));
        }
        for (size_t i = 0; i < n && bits_ > 0; ++i, bit += static_cast<size_t>(bits_)) {
            const uint64_t v = static_cast<uint64_t>(code[static_cast<unsigned char>(text[at + n + 1 + i])]);
            words_[bit / 64] |= v << (bit % 64);
            if (bit % 64 + static_cast<size_t>(bits_) > 64) words_[bit / 64 + 1] |= v >> (64 - bit % 64);
        }
        at += 2 * size_t{n} + 2;
    }
    if (std::all_of(lengths_.begin(), lengths_.end(), [&](uint32_t n) { return n == lengths_[0]; })) lengths_.resize(std::min<size_t>(1, lengths_.size()));
    lengths_.shrink_to_fit();
    other_.shrink_to_fit();
}

size_t PackedReads::Reader::next(std::string& text) {
    const PackedReads& p = *of_;
    const size_t n = p.lengths_[p.lengths_.size() == 1 ? 0 : read_], bits = static_cast<size_t>(p.bits_);
    ++read_;
    text.resize(2 * n + 1);
    char* out = &text[0];
    const auto from = [&](size_t bit) {              // the 64 bits from this one on
        const size_t w = bit / 64, off = bit % 64;
        return off == 0 ? p.words_[w] : p.words_[w] >> off | (w + 1 < p.words_.size() ? p.words_[w + 1] << (64 - off) : 0);
    };
    static const std::array<std::array<char, 4>, 256> four = [] {
        std::array<std::array<char, 4>, 256> t{};
        for (size_t x = 0; x < 256; ++x) for (size_t i = 0; i < 4; ++i) t[x][i] = "ACGT"[x >> (2 * i) & 3];
        return t;
    }();
    for (size_t i = 0; i < n; i += 32) {
        uint64_t w = from(2 * (letter_ + i));
        size_t j = i;
        const size_t end = std::min(n, i + 32);
        for (; j + 4 <= end; j += 4, w >>= 8) std::memcpy(out + j, four[w & 255].data(), 4);
        for (size_t x = 0; j < end; ++j, ++x) out[j] = four[w & 255][x];
    }
    for (; other_ < p.other_.size() && p.other_[other_].first < letter_ + n; ++other_) out[p.other_[other_].first - letter_] = p.other_[other_].second;
    letter_ += n;
    out[n] = '\n';
    out += n + 1;
    if (bits == 0) { std::fill(out, out + n, p.values_.empty() ? '\n' : p.values_[0]); return n; }
    const uint64_t mask = (uint64_t{1} << bits) - 1;
    const char* const value = p.values_.data();
    for (size_t i = 0, some = 64 / bits; i < n; i += some) {
        uint64_t w = from(quality_ + i * bits);
        for (size_t j = i; j < std::min(n, i + some); ++j, w >>= bits) out[j] = value[w & mask];
    }
    quality_ += n * bits;
    return n;
}

std::shared_ptr<const HeldPairs> HeldPairs::read(const std::string& r1, const std::string& r2, size_t most) {
    auto out = std::make_shared<HeldPairs>();
    std::atomic<size_t> bytes{0};
    size_t reads[2] = {0, 0};
    bool plain[2] = {false, false};
    secondlayer::parallel(2, 2, [&](size_t m) {
        const std::unique_ptr<gzFile_s, int (*)(gzFile)> g(gzopen((m ? r2 : r1).c_str(), "rb"), gzclose);
        if (!g) return;
        gzbuffer(g.get(), 1u << 20);
        std::vector<PackedReads>& blocks = out->blocks_[m];
        std::string block;                        // not packed yet: letters, line end, qualities, line end of each read
        std::vector<uint32_t> lengths;
        const auto pack = [&] {
            if (lengths.empty()) return;
            blocks.emplace_back(block, lengths);
            bytes += blocks.back().bytes();
            block.clear();
            lengths.clear();
        };
        std::vector<char> text((1u << 20) + 1);
        size_t have = 0;                          // the beginning of a record that goes on in the next piece
        for (bool last = false; !last;) {
            const int n = gzread(g.get(), text.data() + have, static_cast<unsigned>(text.size() - 1 - have));
            if (n < 0) return;
            have += static_cast<size_t>(n);
            last = n == 0;
            if (last && have > 0 && text[have - 1] != '\n') text[have++] = '\n';
            size_t at = 0;
            for (;;) {
                size_t line[5] = {at, 0, 0, 0, 0};
                size_t l = 0;
                for (; l < 4; ++l) {
                    const char* end = static_cast<const char*>(std::memchr(text.data() + line[l], '\n', have - line[l]));
                    if (!end) break;
                    line[l + 1] = static_cast<size_t>(end - text.data()) + 1;
                    if (line[l + 1] - line[l] > 1 && end[-1] == '\r') return;
                }
                if (l < 4) break;
                const size_t letters = line[2] - line[1];         // with the line end
                if (text[at] != '@' || line[4] - line[3] != letters) return;
                ++reads[m];
                block.append(text.data() + line[1], letters).append(text.data() + line[3], letters);
                lengths.push_back(static_cast<uint32_t>(letters - 1));
                if (lengths.size() == kBlock) { pack(); if (bytes > most) return; }
                at = line[4];
            }
            if (at == 0 && have == text.size() - 1) return;       // a record longer than the buffer
            std::memmove(text.data(), text.data() + at, have - at);
            have -= at;
        }
        pack();
        int error = 0;
        gzerror(g.get(), &error);
        plain[m] = have == 0 && (error == Z_OK || error == Z_STREAM_END);
    });
    if (!plain[0] || !plain[1] || reads[0] != reads[1] || bytes > most) return nullptr;
    out->pairs_ = reads[0];
    return out;
}

void hold(std::vector<Library>& libraries, size_t room) {
    for (Library& lib : libraries) {
        if (lib.r2.empty() || lib.interleaved || lib.held) continue;
        if (room == 0) return;
        try { lib.held = HeldPairs::read(lib.r1, lib.r2, room); } catch (const std::bad_alloc&) {}
        if (!lib.held) return;
        room -= std::min(room, lib.held->bytes());
    }
}

static Stats runFrom(Placed* before, const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads, int mode, std::vector<Site>& sites,
                     std::vector<std::vector<float>>* wrong, const Placer* placer, std::vector<Site>* better, const std::vector<Site>* guessed, bool tellAll = false) {
    try {
        return judgeRecords(records, libraries, threads, mode, sites, wrong, placer, better, guessed, false, before, tellAll);
    } catch (const std::bad_alloc&) {   // the assembly is finished: it is written as it is
        sites.clear();
        if (better) better->clear();
        if (wrong) wrong->clear();
        Stats st;
        st.mode = mode;
        st.idle = "out-of-memory";
        util::leftOut("base-certainty", "not enough memory");
        return st;
    }
}

Stats run(const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads, int mode, std::vector<Site>& sites,
          std::vector<std::vector<float>>* wrong, const Placer* placer, std::vector<Site>* better, const std::vector<Site>* guessed, bool tellAll) {
    return runFrom(nullptr, records, libraries, threads, mode, sites, wrong, placer, better, guessed, tellAll);
}

Calibration learn(const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads) {
    std::vector<Site> none;
    try {
        return judgeRecords(records, libraries, threads, 2, none, nullptr, nullptr, nullptr, nullptr, true).calibration;
    } catch (const std::bad_alloc&) {
        util::leftOut("base-certainty", "not enough memory");
        return Calibration();
    }
}

char shownLetter(const Site& s, bool* small) {
    const bool capital = s.closed || (s.replaced && s.agree > 1);
    char letter = s.written;
    bool low = false;
    if (s.weak && !s.again) low = true;
    else if (s.otherGenome || s.settled) { low = s.settled || s.action == Action::Mask; letter = likeliest(s); }
    else if (capital) letter = s.replaced ? s.best : s.written;
    else if (s.oneMolecule && !s.placeholder) low = true;
    else if (s.action == Action::Mask || s.action == Action::Doubt || nobodyKnew(s)) { letter = s.replaced ? s.best : likeliest(s); low = letter != 'N'; }
    if (low && s.gene == 'n') { letter = 'N'; low = false; }
    if (small) *small = low;
    return letter;
}

std::vector<Uncertain> uncertainLetters(const std::vector<Site>& sites) {
    std::vector<Uncertain> all;
    for (size_t i = 0; i < sites.size(); ++i) {
        const Site& s = sites[i];
        bool small = false;
        const char letter = shownLetter(s, &small);
        if (!small) continue;
        const auto top = std::max_element(s.chance.begin(), s.chance.end());
        all.push_back({i, s.record, s.position, letter, *top > 0 && baseCode(letter) >= 0 ? 1.0 - static_cast<double>(s.chance[static_cast<size_t>(baseCode(letter))]) : s.fragments ? s.wrong : 0.75, s.fragments});
    }
    return all;
}

std::vector<std::string> shownText(const std::vector<Site>& sites, const std::vector<std::string>& records) {
    std::vector<std::string> text = records;
    for (const Site& s : sites) if (s.record < text.size() && s.position < text[s.record].size()) text[s.record][s.position] = shownLetter(s);
    return text;
}

void leaveOpen(Site& s) {
    s.best = 'N';
    s.forBest = 0;
    s.placeholder = true;
    s.action = Action::Mask;
    s.weak = 0;
    s.again = s.replaced = s.contradicted = s.kept = s.closed = s.settled = s.bothReal = s.oneMolecule = s.single = false;
}

namespace {
bool before(const Site& a, const Site& b) { return a.record != b.record ? a.record < b.record : a.position < b.position; }
// Two copies or two genomes differ there, or nothing is in doubt.
bool notAsked(const Site& s) { bool small = false; return s.otherGenome || s.settled || s.bothReal || (shownLetter(s, &small) != 'N' && !small); }
}  // namespace

SecondLook lookAgain(std::vector<Site>& sites, const std::vector<std::string>& records, const std::vector<Library>& libraries, int threads,
                     const std::vector<WeakLetter>& weak, std::vector<Stretch> stretches) {
    SecondLook n;
    const auto letterAt = [&](size_t record, size_t position) { return record < records.size() && position < records[record].size() && baseCode(records[record][position]) >= 0; };
    // The letters that a step will write small have their sites from here on. Where the judge has one, it stays the judge's.
    std::vector<Site> more;
    for (const WeakLetter& w : weak) {
        Site s;
        s.record = w.record;
        s.position = w.position;
        if (!letterAt(w.record, w.position) || std::binary_search(sites.begin(), sites.end(), s, before)) continue;
        s.written = s.best = records[w.record][w.position];
        s.weak = w.why;
        s.wrong = 0.75;
        more.push_back(s);
    }
    ::steady::sort(more.begin(), more.end(), before);
    more.erase(std::unique(more.begin(), more.end(), [](const Site& a, const Site& b) { return !before(a, b); }), more.end());
    n.weak = more.size();
    if (!more.empty()) {
        std::vector<Site> all(sites.size() + more.size());
        std::merge(sites.begin(), sites.end(), more.begin(), more.end(), all.begin(), before);
        sites.swap(all);
        std::vector<Site>().swap(more);
    }
    std::vector<std::string> text = records;
    std::vector<Site> asked, fresh;
    std::vector<size_t> of;
    for (size_t i = 0; i < sites.size(); ++i) {
        const Site& s = sites[i];
        if (!letterAt(s.record, s.position) || notAsked(s)) continue;
        const char shown = shownLetter(s);
        Site a;
        a.record = s.record;
        a.position = s.position;
        a.placeholder = shown == 'N';
        a.written = shown;
        if (!a.placeholder) text[s.record][s.position] = shown;
        ++(a.placeholder ? n.open : n.small);
        asked.push_back(a);
        of.push_back(i);
    }
    // Stretches that overlap become one.
    for (Stretch& x : stretches) x.to = x.record < records.size() ? std::min(x.to, records[x.record].size()) : 0;
    ::steady::sort(stretches.begin(), stretches.end(), [](const Stretch& a, const Stretch& b) { return a.record != b.record ? a.record < b.record : a.from != b.from ? a.from < b.from : a.to < b.to; });
    for (const Stretch& x : stretches) {
        if (x.from >= x.to) continue;
        if (!n.stretches.empty() && n.stretches.back().record == x.record && x.from <= n.stretches.back().to) n.stretches.back().to = std::max(n.stretches.back().to, x.to);
        else n.stretches.push_back(x);
    }
    n.first.assign(1, 0);
    for (const Stretch& x : n.stretches) n.first.push_back(n.first.back() + x.to - x.from);
    if (asked.empty() && n.stretches.empty()) return n;
    try {
        n.stats = judgeRecords(text, libraries, threads, 1, fresh, nullptr, nullptr, nullptr, &asked, false, nullptr, false, true, &n.stretches, &n.seen);
    } catch (const std::bad_alloc&) {
        n.seen.clear();
        util::leftOut("second-look", "not enough memory");
        return n;
    }
    for (const Site& now : fresh) {
        const auto at = std::lower_bound(asked.begin(), asked.end(), now, before);
        if (at == asked.end() || before(now, *at) || now.fragments == 0) continue;
        Site& s = sites[of[static_cast<size_t>(at - asked.begin())]];
        const auto top = std::max_element(now.chance.begin(), now.chance.end());
        const char letter = codeBase(static_cast<int>(top - now.chance.begin()));
        const auto take = [&](bool written) {                                  // what the reads say now; `written`: the letter of the records is the one that is shown
            s.best = letter;
            s.chance = now.chance;
            s.wrong = 1.0 - static_cast<double>(now.chance[static_cast<size_t>(std::max(0, baseCode(s.written)))]);
            s.fragments = now.fragments;
            s.forBest = now.forBest;
            s.forWritten = written ? now.forWritten : letter == s.written ? now.forBest : now.forWritten;
            s.agree = now.agree;
            s.firm = now.firm;
        };
        if (s.weak) take(true);
        if (letter != now.best || now.forBest == 0 || *top <= *std::min_element(now.chance.begin(), now.chance.end())) continue;      // only what a read calls
        if (!at->placeholder) {
            if (letter == at->written || *top <= now.chance[static_cast<size_t>(baseCode(at->written))]) continue;
            // Two copies differ here: that the reads of the other one are more says nothing about this one.
            if (now.bothReal || now.action == Action::Mixed) { ++n.two; continue; }
        }
        ++(at->placeholder ? n.filled : n.changed);
        n.weakChanged += s.weak != 0;
        take(false);
        s.replaced = s.oneMolecule = s.single = s.contradicted = s.kept = false;
        s.action = Action::Mask;
        s.again = true;
    }
    return n;
}

const Witness* SecondLook::at(size_t record, size_t position) const {
    const auto x = std::upper_bound(stretches.begin(), stretches.end(), std::make_pair(record, position), [](const std::pair<size_t, size_t>& p, const Stretch& s) { return p < std::make_pair(s.record, s.from); });
    if (x == stretches.begin() || seen.empty()) return nullptr;
    const Stretch& s = *(x - 1);
    return s.record == record && position < s.to ? &seen[first[static_cast<size_t>(x - 1 - stretches.begin())] + position - s.from] : nullptr;
}

size_t weakEndRows(const std::string& text, const std::string& name, const std::vector<std::string>& records, const SecondLook& look, size_t record, size_t from, std::vector<std::string>& rows, size_t own, size_t ahead) {
    if (std::none_of(text.begin(), text.end(), [](char c) { return c >= 'a' && c <= 'z'; })) return 0;
    const auto positionOf = [&](const std::string& row) { return static_cast<size_t>(std::strtoull(row.c_str() + name.size() + 1, nullptr, 10)); };
    std::vector<size_t> has;
    for (size_t i = own; i < rows.size(); ++i) has.push_back(positionOf(rows[i]));
    ::steady::sort(has.begin(), has.end());
    size_t added = 0;
    for (size_t p = 0; p < text.size(); ++p) {
        if (text[p] < 'a' || text[p] > 'z' || std::binary_search(has.begin(), has.end(), ahead + p)) continue;
        const char letter = static_cast<char>(text[p] - 'a' + 'A');
        const Witness* y = record < records.size() && from + p < records[record].size() && records[record][from + p] == letter ? look.at(record, from + p) : nullptr;
        char row[160];
        if (y && y->fragments) std::snprintf(row, sizeof(row), "\t%zu\t%s\t%c\t%c\t%.4g\t%u\t%u\t%u", ahead + p, weakWord('e'), letter, codeBase(y->best), static_cast<double>(y->wrong), y->fragments, y->forWritten, y->forBest);
        else std::snprintf(row, sizeof(row), "\t%zu\t%s\t%c\tNA\tNA\t0\t0\t0", ahead + p, weakWord('e'), letter);
        rows.push_back(name + row);
        ++added;
    }
    if (added) ::steady::sort(rows.begin() + static_cast<std::ptrdiff_t>(own), rows.end(), [&](const std::string& a, const std::string& b) { return positionOf(a) < positionOf(b); });
    return added;
}

void logSecondLook(const SecondLook& n) {
    std::fprintf(stderr, "[second-look] small_letters=%zu changed=%zu open=%zu read_now=%zu two_real_letters=%zu of_bridges=%zu changed_there=%zu%s%s\n", n.small, n.changed, n.open, n.filled, n.two,
                 n.weak, n.weakChanged, n.stats.idle.empty() ? "" : " idle=", n.stats.idle.c_str());
}

size_t writeBetter(std::vector<std::string>& records, const std::vector<Library>& libraries, int threads, Judgement* last, bool wrongToo) {
    std::vector<std::pair<size_t, size_t>> done;          // written, in order
    // The trust in a written letter is learned on the text as it comes, before the first letter is written here.
    struct Release { bool mine = false; ~Release() { if (mine) heldTrust = Trust(); } } release;
    const std::vector<uint64_t> earlier = heldTrust.chosen;
    Placed placed;                                        // most reads lie where they lay before the few letters of the last pass
    for (int pass = 1;; ++pass) {
        std::vector<Site> sites, better;
        std::vector<std::vector<float>> wrong;
        const Stats st = runFrom(&placed, records, libraries, threads, 1, sites, last && wrongToo ? &wrong : nullptr, nullptr, &better, nullptr);
        placed.written.clear();
        if (pass == 1 && !heldTrust.learned() && st.trust.learned()) { heldTrust = st.trust; release.mine = true; }
        std::vector<std::pair<size_t, size_t>> now;
        size_t alone = 0;
        for (const Site& s : better) {
            if (std::binary_search(done.begin(), done.end(), std::make_pair(s.record, s.position))) continue;
            placed.written.push_back({s.record, s.position, records[s.record][s.position]});
            records[s.record][s.position] = s.best;
            now.push_back({s.record, s.position});
            alone += s.fragments < kMaskFragments;
        }
        const auto& o = st.origin.share;
        std::fprintf(stderr, "[best-letter] pass=%d written=%zu below_%zu_molecules=%zu uncertain=%zu weighed=%zu two_real=%zu lone_wrong=%.4f belonging=%.4f foreign=%.4f/%.4f/%.4f/%.4f divergence=%.4f seconds=%.1f%s%s\n",
                     pass, now.size(), kMaskFragments, alone, st.masked + st.doubtful, st.settled - st.bothReal, st.bothReal, st.lone, o[0], o[1], o[2], o[3], o[4], st.origin.divergence(), st.seconds,
                     st.idle.empty() ? "" : " idle=", st.idle.c_str());
        if (now.empty()) {                                // the records are as they were judged
            if (last && st.idle.empty()) { last->made = true; last->stats = st; last->sites.swap(sites); last->wrong.swap(wrong); }
            return done.size();
        }
        done.insert(done.end(), now.begin(), now.end());
        ::steady::sort(done.begin(), done.end());
        if (heldTrust.learned()) {                        // what is written here was taken from the calls: it is no evidence for itself
            heldTrust.chosen = earlier;
            for (const auto& [r, p] : done) heldTrust.chosen.push_back(Trust::around(records[r], p));
            ::steady::sort(heldTrust.chosen.begin(), heldTrust.chosen.end());
        }
    }
}

}  // namespace certainty
}  // namespace ts
