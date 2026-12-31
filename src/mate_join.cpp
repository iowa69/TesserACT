// See mate_join.h.
#include "mate_join.h"

#include <algorithm>
#include <atomic>
#include <cmath>

#include "seqio.h"
#include "worker_pool.h"

namespace ts {
namespace matejoin {

const double kDiffer[kKinds] = {0.0, 0.01, 0.03, 0.08, 0.16};

namespace {

constexpr double kNever = -1e300;

constexpr double kLoose = 0.05;           // letters that are wrong more often are left out of the quick look (speed only)

// Two bits a letter; unknown and loose letters have their bits in `known` clear.
struct Packed {
    std::vector<uint64_t> text, known;
    int n = 0;
    void set(const std::vector<int8_t>& s, const std::vector<uint8_t>& quality, const Model& m) {
        n = static_cast<int>(s.size());
        text.assign(static_cast<size_t>(n) / 32 + 2, 0);
        known.assign(text.size(), 0);
        for (int i = 0; i < n; ++i) {
            if (s[i] < 0 || m.wrong[quality[i]] > kLoose) continue;
            text[i >> 5] |= static_cast<uint64_t>(s[i]) << ((i & 31) * 2);
            known[i >> 5] |= 1ULL << ((i & 31) * 2);
        }
    }
    static uint64_t at(const std::vector<uint64_t>& v, int i) {
        const int w = i >> 5, s = (i & 31) * 2;
        return s ? (v[w] >> s) | (v[w + 1] << (64 - s)) : v[w];
    }
};
// Letters of [i, i + n) of x that differ from [j, j + n) of y; `seen` = letters known on both sides.
int differences(const Packed& x, int i, const Packed& y, int j, int n, int& seen) {
    int bad = 0;
    seen = 0;
    for (int p = 0; p < n; p += 32) {
        uint64_t k = Packed::at(x.known, i + p) & Packed::at(y.known, j + p);
        if (n - p < 32) k &= (1ULL << ((n - p) * 2)) - 1;
        uint64_t d = Packed::at(x.text, i + p) ^ Packed::at(y.text, j + p);
        d = (d | (d >> 1)) & k;
        seen += __builtin_popcountll(k);
        bad += __builtin_popcountll(d);
    }
    return bad;
}

struct Weights {                          // of one length: ln of the letters in each class, without the share of the class
    int length = 0;
    double w[kKinds];
    double own = 0, repeat = 0;           // ln: the fragment has this length; two copies of a repeat stand here
    double others = 0, repeats = 0;       // the same for all other lengths together
};

struct Scratch {
    Packed a, b;
    double share[4], ln[4];               // of the letters of this pair
    std::vector<Weights> fits;            // the lengths that weigh something
    double like[4], unlike = 0;           // two letters of an array that are the same, or not, against chance
};

// All lengths whose weight could matter: their letters against chance.
void weigh(const Mates& p, const Model& m, Scratch& s) {
    const int A = static_cast<int>(p.a.size()), B = static_cast<int>(p.b.size());
    s.a.set(p.a, p.qa, m);
    s.b.set(p.b, p.qb, m);
    double n[4] = {1, 1, 1, 1};
    for (const int8_t c : p.a) if (c >= 0) n[c]++;
    for (const int8_t c : p.b) if (c >= 0) n[c]++;
    const double all = n[0] + n[1] + n[2] + n[3];
    double most = 0;
    for (int c = 0; c < 4; ++c) { s.share[c] = n[c] / all; s.ln[c] = std::log(s.share[c]); most = std::max(most, -s.ln[c]); }
    // The most that an equal letter can give and the least that a difference can cost, in each class: what stays far below chance even so is
    // not looked at letter by letter.
    const double e = kLoose, u = (1 - e) * e * 8 / 3 + e * e * 8 / 9;
    double gain[kKinds], loss[kKinds];
    for (int k = 0; k < kKinds; ++k) {
        gain[k] = most + std::log(1 - kDiffer[k]);
        loss[k] = std::min(0.0, std::log((1 - kDiffer[k]) * u + kDiffer[k] * 4 / 3));
    }
    constexpr double kUnit = 0.1;         // of the letters differ between two pieces of an array
    for (int c = 0; c < 4; ++c) s.like[c] = (1 - kUnit) / s.share[c];
    s.unlike = kUnit * 4 / 3;
    s.fits.clear();
    const int top = std::min(A + B - 1, m.top);
    for (int f = 1; f <= top; ++f) {
        const int lo = std::max(0, f - B), hi = std::min(A, f), off = f - B;
        if (hi <= lo) continue;
        int seen = 0;
        const int bad = differences(s.a, lo, s.b, lo - off, hi - lo, seen);
        double high = kNever;
        for (int k = 0; k < kKinds; ++k) high = std::max(high, (hi - lo - bad) * gain[k] + bad * loss[k]);
        if (high < -5) continue;
        Weights w;
        w.length = f;
        double sum = 0;
        int same = 0;
        for (int k = 1; k < kKinds; ++k) w.w[k] = 0;
        for (int i = lo; i < hi; ++i) {
            const int x = p.a[i], y = p.b[i - off];
            if (x < 0 || y < 0) continue;
            if (x == y) {
                ++same;
                sum += m.both[p.qa[i] * 64 + p.qb[i - off]] - s.ln[x];
            } else {
                const float* u = &m.apart[(p.qa[i] * 64 + p.qb[i - off]) * kKinds];
                sum += u[0];
                for (int k = 1; k < kKinds; ++k) w.w[k] += u[k] - u[0];
            }
        }
        w.w[0] = sum;
        for (int k = 1; k < kKinds; ++k) w.w[k] += sum + same * std::log(1 - kDiffer[k]);
        s.fits.push_back(w);
    }
}

double beyondOf(const Model& m, int both) {
    double none = m.beyond;
    for (int f = both; f <= m.top; ++f) none += m.length[f];
    return std::max(none, 1e-9);
}

double plus(double a, double b) { const double t = std::max(a, b); return t <= kNever ? t : t + std::log1p(std::exp(std::min(a, b) - t)); }

// Every pair has one length, seen or not, and beside it perhaps one more length at which it resembles itself.
struct Odds {
    double none = 0, repeat = kNever, all = 0;                                            // ln: no overlap is true; there is a repeat; everything
    static double beside(const Weights& w) { return plus(0, w.repeats); }                 // with or without a repeat at another length
    double under(const Weights& w) const { return plus(none, w.others); }                 // the true length is another one
};
Odds oddsOf(const Model& m, Scratch& s, double none) {
    Odds o;
    o.none = std::log(none);
    for (Weights& w : s.fits) {
        w.own = w.repeat = kNever;
        for (int k = 0; k < kKinds; ++k) {
            if (m.bad[k] > 0) w.own = plus(w.own, std::log(m.bad[k]) + w.w[k]);
            if (m.repeats[k] > 0) w.repeat = plus(w.repeat, std::log(m.repeats[k]) + w.w[k]);
        }
        w.own += std::log(m.length[w.length]);
    }
    // Added up from both sides: the sum of all less the one itself would leave its rounding error, and that weighs more than the others.
    double own = kNever;
    for (Weights& w : s.fits) {
        w.others = own;
        w.repeats = o.repeat;
        own = plus(own, w.own);
        o.repeat = plus(o.repeat, w.repeat);
    }
    own = kNever;
    double repeat = kNever;
    for (size_t i = s.fits.size(); i-- > 0;) {
        Weights& w = s.fits[i];
        w.others = plus(w.others, own);
        w.repeats = plus(w.repeats, repeat);
        own = plus(own, w.own);
        repeat = plus(repeat, w.repeat);
    }
    o.all = o.none + plus(0, o.repeat);
    for (const Weights& w : s.fits) o.all = plus(o.all, w.own + o.beside(w));
    return o;
}

// Array of like pieces of `p` letters at the end of `x` (front = true: at its beginning): the letters against those one piece away, weighed
// against chance. Any extent of the array in this read is as likely as another; within the first piece it does not show. At least `least`
// letters must repeat; the first `counted` of them were weighed at the other read and count no more.
double array(const std::vector<int8_t>& x, bool front, int p, int least, int counted, const Scratch& s) {
    const int n = static_cast<int>(x.size());
    double w = 1, sum = least > 0 ? 0 : p, high = 0;
    for (int i = 0; i + p < n; ++i) {
        const int u = front ? x[i] : x[n - 1 - i], v = front ? x[i + p] : x[n - 1 - i - p];
        if (u >= 0 && v >= 0 && i >= counted) w *= u == v ? s.like[u] : s.unlike;
        if (i + 1 >= least) sum += w;
        high = std::max(high, w);
        if (w < 1e-4 * high || w < 1e-3) break;
        if (w > 1e100) return w;
    }
    return sum / n;
}

// fn(block, i) for all i below n, cut into kBlocks blocks: what a block adds up does not depend on the threads.
constexpr size_t kBlocks = 64;
template <typename Fn>
void parallel(size_t n, int threads, Fn&& fn) {
    std::atomic<size_t> next(0);
    auto work = [&](int) {
        for (size_t b; (b = next.fetch_add(1)) < kBlocks;)
            for (size_t i = n * b / kBlocks; i < n * (b + 1) / kBlocks; ++i) fn(b, i);
    };
    WorkerPool pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(work, t);
    work(0);
    for (auto& t : pool) t.join();
}

}  // namespace

void Model::prepare() {
    both.resize(64 * 64);
    apart.resize(64 * 64 * kKinds);
    for (int a = 0; a < 64; ++a)
        for (int b = 0; b < 64; ++b) {
            const double e = wrong[a], g = wrong[b], u = ((1 - e) * g + (1 - g) * e) * 4 / 3 + e * g * 8 / 9;
            both[a * 64 + b] = static_cast<float>(std::log((1 - e) * (1 - g) + e * g / 3));
            for (int k = 0; k < kKinds; ++k) apart[(a * 64 + b) * kKinds + k] = static_cast<float>(std::log((1 - kDiffer[k]) * u + kDiffer[k] * 4 / 3));
        }
}

Join judge(const Mates& p, const Model& m) {
    static thread_local Scratch s;
    Join j;
    const int A = static_cast<int>(p.a.size()), B = static_cast<int>(p.b.size());
    if (!m.usable || A == 0 || B == 0) return j;
    weigh(p, m, s);
    const Odds o = oddsOf(m, s, beyondOf(m, A + B));
    double best = kNever;
    for (size_t i = 0; i < s.fits.size(); ++i) {
        const double t = s.fits[i].own + o.beside(s.fits[i]);
        if (t > best) { best = t; j.length = s.fits[i].length; }
    }
    if (j.length == 0) return j;
    const int f = j.length, lo = std::max(0, f - B), hi = std::min(A, f);
    j.overlap = hi - lo;
    for (int i = lo; i < hi; ++i) j.differ += p.a[i] >= 0 && p.b[i - f + B] >= 0 && p.a[i] != p.b[i - f + B];
    j.wrong = 1 - std::exp(best - o.all);
    if (j.wrong * (1 + kWrongCost) >= 1) return j;
    // An array of like pieces fits at every turn: the fragment can be longer by a whole number of them.
    double more = 0;
    const double edge = m.length[std::min(m.top, A + B - 1)];
    for (int q = 1; q < std::max(A, B) - 1; ++q) {
        const int least = std::max(0, j.overlap - q);
        const double odds = m.period * array(p.a, false, q, least, 0, s) * array(p.b, true, q, least, least, s);
        const double other = f + q <= std::min(m.top, A + B - 1) ? m.length[f + q] : edge;
        more += odds / (1 + odds) * other / m.length[f];
    }
    j.wrong = 1 - (1 - j.wrong) / (1 + more);
    return j;
}

Model learn(size_t n, const std::function<void(size_t, Mates&)>& get, int threads) {
    Model m;
    m.pairs = n;
    if (n == 0) return m;
    std::vector<int> longest(kBlocks, 0);
    parallel(n, threads, [&](size_t t, size_t i) { static thread_local Mates p; get(i, p); longest[t] = std::max(longest[t], static_cast<int>(p.a.size() + p.b.size())); });
    m.top = std::max(1, *std::max_element(longest.begin(), longest.end()) - 1);
    const size_t L = static_cast<size_t>(m.top) + 1;
    m.length.assign(L, 0.5 / m.top);
    m.length[0] = 0;
    for (int q = 0; q < 64; ++q) m.wrong[q] = std::min(0.75, std::max(1e-5, std::pow(10.0, -q / 10.0)));
    // First the letters by their quality, and no classes yet: beside them a pair with one wrong letter would be sure of nothing, only the
    // spotless pairs would teach the letters, and every other one would be taken for a repeat from then on.
    constexpr int kLetters = 4;           // rounds
    auto classes = [&](double share) { for (int k = 0; k < kKinds; ++k) { m.bad[k] = k ? share : 1 - share * (kKinds - 1); m.repeats[k] = k ? share / m.top : 0.001 / m.top; } };
    classes(0);
    m.period = 1e-3 / m.top;
    m.usable = true;
    m.prepare();
    struct Sum {
        std::vector<double> length;
        double beyond = 0, bad[kKinds] = {0}, repeats[kKinds] = {0}, period = 0, ends = 0, seen[64] = {0}, wrong[64] = {0};
    };
    for (int round = 0; round < 12; ++round) {
        std::vector<Sum> part(kBlocks);
        for (Sum& s : part) s.length.assign(L, 0);
        parallel(n, threads, [&](size_t t, size_t i) {
            static thread_local Mates p;
            static thread_local Scratch s;
            Sum& u = part[t];
            get(i, p);
            const int A = static_cast<int>(p.a.size()), B = static_cast<int>(p.b.size());
            if (A == 0 || B == 0) return;
            weigh(p, m, s);
            const double none = beyondOf(m, A + B);
            const Odds o = oddsOf(m, s, none);
            const double rest = std::exp(o.none + plus(0, o.repeat) - o.all) / none;
            u.beyond += rest * m.beyond;
            for (int f = A + B; f <= m.top; ++f) u.length[f] += rest * m.length[f];
            int sure = 0;
            for (const Weights& w : s.fits) {
                double here = 0;
                const double beside = o.beside(w) - o.all, under = o.under(w) - o.all;
                for (int k = 0; k < kKinds; ++k) {
                    const double t1 = m.length[w.length] * m.bad[k] * std::exp(w.w[k] + beside);
                    u.length[w.length] += t1;
                    u.bad[k] += t1;
                    u.repeats[k] += m.repeats[k] * std::exp(w.w[k] + under);
                    here += t1;
                }
                if (here > 0.99) sure = w.length;
            }
            if (sure) {
                for (int i = std::max(0, sure - B); i < std::min(A, sure); ++i) {
                    const int x = p.a[i], y = p.b[i - sure + B];
                    if (x < 0 || y < 0) continue;
                    const int qa = p.qa[i], qb = p.qb[i - sure + B];
                    u.seen[qa]++;
                    u.seen[qb]++;
                    if (x == y) continue;
                    const double e = m.wrong[qa], g = m.wrong[qb], one = e * (1 - g), two = g * (1 - e), both = e * g;
                    u.wrong[qa] += (one + both) / (one + two + both);
                    u.wrong[qb] += (two + both) / (one + two + both);
                }
            }
            if (round >= 6) {             // the periods stand for themselves
                double z = 1, r = 0;
                for (int q = 1; q < A - 1; ++q) {
                    const double o = m.period * array(p.a, false, q, 1, 0, s);
                    z += o;
                    r += o;
                }
                u.period += r / z;
                u.ends += A - 2;
            }
        });
        Sum s = part[0];
        for (size_t t = 1; t < kBlocks; ++t) {
            for (size_t i = 0; i < L; ++i) s.length[i] += part[t].length[i];
            s.beyond += part[t].beyond;
            for (int k = 0; k < kKinds; ++k) { s.bad[k] += part[t].bad[k]; s.repeats[k] += part[t].repeats[k]; }
            s.period += part[t].period;
            s.ends += part[t].ends;
            for (int q = 0; q < 64; ++q) { s.seen[q] += part[t].seen[q]; s.wrong[q] += part[t].wrong[q]; }
        }
        double N = s.beyond, over = 0;
        for (size_t f = 1; f < L; ++f) N += s.length[f];
        for (int k = 0; k < kKinds; ++k) over += s.bad[k];
        N = std::max(N, 1.0);
        m.beyond = std::max(s.beyond, 0.5) / N;
        // Neighbouring lengths are alike: as many of them together as hold a hundred pairs, a twentieth of all lengths at most.
        std::vector<double> before(L + 1, 0);
        for (size_t f = 1; f < L; ++f) before[f + 1] = before[f] + s.length[f];
        for (int f = 1; f <= m.top; ++f)
            for (int h = 0;; ++h) {
                const int a = std::max(1, f - h), b = std::min(m.top, f + h);
                const double in = before[b + 1] - before[a];
                if (in >= 100 || h >= m.top / 20) { m.length[f] = std::max(in / (b - a + 1), 0.5 / m.top) / N; break; }
            }
        if (round + 1 == kLetters) classes(0.001);
        if (round >= kLetters) for (int k = 0; k < kKinds; ++k) {
            m.bad[k] = (s.bad[k] + (k ? 0.1 : 1)) / (over + 1 + 0.1 * (kKinds - 1));
            m.repeats[k] = (s.repeats[k] + 0.1) / (N * m.top);
        }
        // Two copies without a difference look like a true overlap: there are taken to be at least as many as in the next class.
        m.repeats[0] = std::max(m.repeats[0], m.repeats[1]);
        double seen = 0, wrong = 0;
        for (int q = 0; q < 64; ++q) { seen += s.seen[q]; wrong += s.wrong[q]; }
        m.meanWrong = (wrong + 1) / (seen + 2);
        for (int q = 0; q < 64; ++q) m.wrong[q] = (s.wrong[q] + m.meanWrong * 100) / (s.seen[q] + 100);
        m.prepare();
        if (round >= 6) m.period = std::max(s.period, 0.5) / std::max(s.ends, 1.0);
        double a = 0;
        m.middle = 0;
        for (int f = 1; f <= m.top && !m.middle; ++f) { a += m.length[f]; if (a > 0.5 * (1 - m.beyond)) m.middle = f; }
        m.usable = over >= 100;
        if (!m.usable) break;
    }
    return m;
}

}  // namespace matejoin
}  // namespace ts
