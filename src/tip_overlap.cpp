// OV: overlapping dead ends that disagree; see tip_overlap.h. Default OFF (TESSERACT_TIP_OVERLAP).
#include "tip_overlap.h"
#include "word_tables.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

#include "dropout_single.h"
#include "graph.h"
#include "kmer.h"
#include "seqio.h"
#include "tandem_cert.h"
#include "util.h"
#include "steady_sort.h"
#include "worker_pool.h"

namespace ts {
namespace tipov {

namespace {

constexpr uint64_t kAMask = (uint64_t{1} << (2 * kA)) - 1;
constexpr uint64_t kEmptyKey = ~uint64_t{0};   // never a 62-bit word
constexpr uint64_t kDecoyKey = uint64_t{1} << 62;   // TIPS: the decoys' words are kept apart: neither side costs the other an anchor

double logAdd(double a, double b) {
    if (a < b) std::swap(a, b);
    return a + std::log1p(std::exp(b - a));
}

// Regularised incomplete beta I_x(a, b): continued fraction (modified Lentz).
double betaCf(double a, double b, double x) {
    const double tiny = 1e-300, eps = 1e-14;
    const double qab = a + b, qap = a + 1.0, qam = a - 1.0;
    double c = 1.0, d = 1.0 - qab * x / qap;
    if (std::fabs(d) < tiny) d = tiny;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= 100000; ++m) {   // about sqrt(a + b) terms are needed near the mean
        const double m2 = 2.0 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d; if (std::fabs(d) < tiny) d = tiny;
        c = 1.0 + aa / c; if (std::fabs(c) < tiny) c = tiny;
        d = 1.0 / d;
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d; if (std::fabs(d) < tiny) d = tiny;
        c = 1.0 + aa / c; if (std::fabs(c) < tiny) c = tiny;
        d = 1.0 / d;
        const double del = d * c;
        h *= del;
        if (std::fabs(del - 1.0) < eps) break;
    }
    return h;
}
double incompleteBeta(double a, double b, double x) {
    if (x <= 0) return 0.0;
    if (x >= 1) return 1.0;
    const double lbt = std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + a * std::log(x) + b * std::log1p(-x);
    if (x < (a + 1.0) / (a + b + 2.0)) return std::exp(lbt) * betaCf(a, b, x) / a;
    return 1.0 - std::exp(lbt) * betaCf(b, a, 1.0 - x) / b;
}

// log I_x(a, b) and log(1 - I_x(a, b)), each computed from the tail that is small.
double logIncompleteBeta(double a, double b, double x, bool upper) {
    if (x <= 0) return upper ? 0.0 : -std::numeric_limits<double>::infinity();
    if (x >= 1) return upper ? -std::numeric_limits<double>::infinity() : 0.0;
    const double lbt = std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + a * std::log(x) + b * std::log1p(-x);
    if (x < (a + 1.0) / (a + b + 2.0)) {
        const double lower = lbt + std::log(betaCf(a, b, x)) - std::log(a);
        return upper ? std::log1p(-std::min(1.0, std::exp(lower))) : lower;
    }
    const double up = lbt + std::log(betaCf(b, a, 1.0 - x)) - std::log(b);
    return upper ? up : std::log1p(-std::min(1.0, std::exp(up)));
}
// log of the chance of one given sequence of `wrong` wrong and `right` right bases when the
// error rate of the position is not known: anywhere between the library's rate `lo` and 1/2,
// every value alike. (1 / (1/2 - lo)) * integral of e^wrong (1 - e)^right de.
double logSequence(double wrong, double right, double lo) {
    const double a = wrong + 1.0, b = right + 1.0;
    const double lbeta = std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
    double mass;   // log(I_1/2 - I_lo)
    if (0.5 < (a + 1.0) / (a + b + 2.0)) {
        const double hi = logIncompleteBeta(a, b, 0.5, false), low = logIncompleteBeta(a, b, lo, false);
        mass = hi + std::log1p(-std::min(1.0, std::exp(low - hi)));
    } else if (lo < (a + 1.0) / (a + b + 2.0)) {
        mass = std::log(std::max(1e-300, 1.0 - std::exp(logIncompleteBeta(a, b, 0.5, true)) - std::exp(logIncompleteBeta(a, b, lo, false))));
    } else {
        const double low = logIncompleteBeta(a, b, lo, true), hi = logIncompleteBeta(a, b, 0.5, true);
        mass = low + std::log1p(-std::min(1.0, std::exp(hi - low)));
    }
    return lbeta + mass - std::log(0.5 - lo);
}

// The low-complexity test the dropout bridge and the gap closers use (graph.cpp keeps its copy
// in an anonymous namespace).
bool lowComplexity(const std::string& s) {
    size_t counts[4] = {0, 0, 0, 0}, total = 0;
    for (char c : s) {
        const int b = baseCode(c);
        if (b >= 0) { ++counts[b]; ++total; }
    }
    if (total == 0) return true;
    size_t best = 0;
    for (size_t c : counts) best = std::max(best, c);
    const double limit = total >= 40 ? 0.90 : (total >= 20 ? 0.82 : 0.75);
    return static_cast<double>(best) > limit * static_cast<double>(total);
}

// The last T bases running out of end e of a unitig.
std::string tailOf(const Unitig& U, int e, size_t T) {
    T = std::min(T, U.seq.size());
    return e == 1 ? U.seq.substr(U.seq.size() - T) : reverseComplement(U.seq.substr(0, T));
}

bool seedCode(const std::string& s, size_t p, uint32_t& code) {
    code = 0;
    for (int i = 0; i < kSeed; ++i) {
        const int c = baseCode(s[p + static_cast<size_t>(i)]);
        if (c < 0) return false;
        code = (code << 2) | static_cast<uint32_t>(c);
    }
    return true;
}

// Open-addressing map from a canonical anchor word to a small index, with a bit prefilter:
// nearly every read word misses, and a miss costs one probe of a cache-resident bitmap.
class WordMap {
public:
    void build(const std::vector<std::pair<uint64_t, uint32_t>>& items) {
        size_t cap = 1024;
        while (cap < items.size() * 4) cap <<= 1;
        keys_.assign(cap, kEmptyKey);
        vals_.assign(cap, 0);
        mask_ = cap - 1;
        size_t bits = size_t{1} << 16;
        while (bits < items.size() * 64) bits <<= 1;
        filter_.assign(bits / 64, 0);
        fmask_ = bits - 1;
        for (const auto& kv : items) {
            const uint64_t h = mix64(kv.first);
            const uint64_t fb = (h >> 24) & fmask_;
            filter_[fb >> 6] |= uint64_t{1} << (fb & 63);
            size_t i = h & mask_;
            while (keys_[i] != kEmptyKey && keys_[i] != kv.first) i = (i + 1) & mask_;
            keys_[i] = kv.first;
            vals_[i] = kv.second;
        }
    }
    const uint32_t* find(uint64_t key) const {
        if (keys_.empty()) return nullptr;
        const uint64_t h = mix64(key);
        const uint64_t fb = (h >> 24) & fmask_;
        if (!((filter_[fb >> 6] >> (fb & 63)) & 1)) return nullptr;
        for (size_t i = h & mask_;; i = (i + 1) & mask_) {
            if (keys_[i] == key) return &vals_[i];
            if (keys_[i] == kEmptyKey) return nullptr;
        }
    }

private:
    std::vector<uint64_t> keys_;
    std::vector<uint32_t> vals_;
    std::vector<uint64_t> filter_;
    size_t mask_ = 0;
    uint64_t fmask_ = 0;
};

// Rolls canonical anchor words over a string; fn(canonical, forwardIsCanonical, start).
template <typename Fn>
void forEachWord(const std::string& s, Fn&& fn) {
    uint64_t fwd = 0, rev = 0;
    int valid = 0;
    for (size_t p = 0; p < s.size(); ++p) {
        const int c = baseCode(s[p]);
        if (c < 0) { valid = 0; fwd = rev = 0; continue; }
        fwd = ((fwd << 2) | static_cast<uint64_t>(c)) & kAMask;
        rev = (rev >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kA - 1)));
        if (++valid >= kA) fn(fwd < rev ? fwd : rev, fwd < rev, p + 1 - static_cast<size_t>(kA));
    }
}

// A junction as the reads are laid on it. Coordinate x = 0 is the first base of the overlap:
// seq[0] is x = x0 (negative), the overlap is [0, L), and what follows L is the second end's
// own sequence. A control window has the same layout on single sequence and no differing base.
struct Layout {
    std::string seq;         // left flank + the overlap as tip A spells it + right flank
    int x0 = 0;
    int L = 0;
    int sites = 0;
    int siteX[kMaxDiff] = {0, 0, 0};
    char baseA[kMaxDiff] = {0, 0, 0}, baseB[kMaxDiff] = {0, 0, 0};
    bool control = false;
    bool decoy = false;      // TIPS: the left flank of one copy of a repeat, the repeat, the right flank of the other copy
    uint32_t node = 0;       // control: the unitig it lies on
    int siteAt(int x) const {
        for (int i = 0; i < sites; ++i) if (siteX[i] == x) return i;
        return -1;
    }
};

struct Anchor {
    uint32_t layout = 0;
    int32_t x = 0;
    bool canonIsForward = false;
    uint8_t side = 0;        // 1 = wholly left of the overlap, 2 = wholly right, 0 = touches it
};

// One read laid on one layout.
struct Placed {
    uint32_t layout = 0;
    uint64_t pairId = 0;
    uint32_t read = 0;
    int32_t start = 0, end = 0;      // [start, end) in layout coordinates
    uint8_t strand = 0;
    int32_t firstAnchor = INT32_MAX, lastAnchor = INT32_MIN;   // outermost anchors; unset when the read reaches no flank
    int8_t allele[kMaxDiff] = {-1, -1, -1};
    uint16_t obs = 0, mis = 0;       // bases and mismatches inside [0, L)
    uint8_t leaves = 0;              // TIPS: 1 / 2 = the read becomes another sequence to the left / right
};

void linkEnds(UnitigGraph& g, uint32_t u, int ue, uint32_t v, int ve) {
    const Link a{v, static_cast<uint8_t>(ve)};
    auto& lu = g.nodes[u].ends[ue];
    if (std::find(lu.begin(), lu.end(), a) == lu.end()) lu.push_back(a);
    const Link b{u, static_cast<uint8_t>(ue)};
    auto& lv = g.nodes[v].ends[ve];
    if (std::find(lv.begin(), lv.end(), b) == lv.end()) lv.push_back(b);
}

}  // namespace

int allowedDiff(int overlap) {
    return overlap < kMinOverlap ? 0 : std::min(kMaxDiff, 1 + overlap / kPerDiff);
}

double abundanceTail(double covA, double covB, double shape) {
    if (!(covA > 0) || !(covB > 0)) return 0.0;
    const double r = std::min(kMaxShape, std::max(kMinShape, shape));
    const double m = covA / (covA + covB);
    return std::min(1.0, 2.0 * incompleteBeta(r, r, std::min(m, 1.0 - m)));
}

namespace {

double logBeta(double a, double b) { return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b); }

// Two-sided p of "both ends at one abundance", from the depth spread at the unitigs' own lengths.
// 1 where the library did not calibrate it.
double depthTail(const Evidence& e) {
    if (e.depthSd < 0 || !(e.depthBases > 0) || !(e.lenA > 0) || !(e.lenB > 0) || !(e.covA > 0) || !(e.covB > 0)) return 1.0;
    // A unitig shorter than a window is measured worse than one; a longer one no better.
    const double var = e.depthSd * e.depthSd * (std::max(1.0, e.depthBases / e.lenA) + std::max(1.0, e.depthBases / e.lenB)) +
                       1.0 / std::max(1.0, e.fragsA) + 1.0 / std::max(1.0, e.fragsB);
    return std::erfc(std::fabs(std::log(e.covA / e.covB)) / std::sqrt(2.0 * var));
}

}  // namespace

Verdict decide(const Evidence& e, double alpha, int minControls) {
    Verdict v;
    v.voters = static_cast<int>(e.votes.size());
    if (e.sites < 1 || e.sites > kMaxDiff) { v.reason = "no_differing_base"; return v; }
    if (e.controls < minControls || !(e.errorRate > 0) || !(e.errorRate < 0.5)) { v.reason = "no_calibration"; return v; }
    const double shape = std::min(kMaxShape, std::max(kMinShape, e.shape));
    v.abundanceP = std::min(abundanceTail(e.covA, e.covB, shape), depthTail(e));
    if (v.abundanceP < kFitP) { v.reason = "abundance_differs"; return v; }
    if (e.flankP < kFitP) { v.reason = "second_version_in_flank"; return v; }
    const double lo = e.errorRate;

    // The bases: what most of the fragments placed on each position show, and how sure that is
    // when the position's error rate is not known (anywhere between the library's and 1/2).
    // A join writes them into the middle of a contig, so together they must be as sure as the
    // join: the chances of a wrong base, added over the positions, within alpha.
    // And the two bases must not come in numbers that two copies of one abundance show (the test
    // the depths of the two ends pass): two versions in like numbers are two versions, whatever
    // the flanks say, and then no base is written.
    int chosen[kMaxDiff] = {-1, -1, -1};
    bool based = true, likeNumbers = false;
    double unsure = 0;
    for (int i = 0; i < e.sites; ++i) {
        const double a = e.pile[i][0], b = e.pile[i][1], o = e.pile[i][2];
        if (a == b || o >= std::max(a, b)) { based = false; unsure += 0.5; continue; }
        chosen[i] = a > b ? 0 : 1;
        if (!(abundanceTail(a, b, shape) < kFitP)) likeNumbers = true;
        const double major = logSequence(std::min(a, b) + o, std::max(a, b), lo), minor = logSequence(std::max(a, b) + o, std::min(a, b), lo);
        unsure += 1.0 / (1.0 + std::exp(major - minor));
    }
    v.pBase = std::max(0.0, 1.0 - unsure);
    if (!(unsure <= alpha)) based = false;
    v.best = 0;
    for (int i = 0; i < e.sites; ++i) {
        if (chosen[i] < 0) { v.best = -1; break; }
        v.best |= chosen[i] << i;
    }
    if (e.votes.empty()) { v.reason = "no_linked_fragment"; return v; }

    // One locus or two copies, position by position. Two rows of fragments: those that reach tip
    // A's flank and those that reach tip B's. A fragment that reaches both is counted in the row
    // where what it shows contradicts two copies: tip A's base in the row of tip B's flank, tip
    // B's base in the row of tip A's.
    //   two copies   the row of tip A's flank shows tip A's base, the row of tip B's flank shows
    //                tip B's, each with an error rate of its own;
    //   one locus    both rows show the one true base, with one error rate.
    // Every error rate is unknown between the library's rate and 1/2. Prior 1/2 on two copies,
    // 1/4 on each base. Two copies have the pattern at every position, so one position that
    // excludes them excludes them; the bar is alpha over the number of positions looked at.
    const double bar = alpha / static_cast<double>(e.sites);
    bool excluded = false, against = false;
    v.pH0 = 1.0;
    v.pBest = 0.0;
    for (int i = 0; i < e.sites; ++i) {
        double la = 0, lb = 0, ra = 0, rb = 0;
        for (const Vote& f : e.votes) {
            if (f.at[i] != 0 && f.at[i] != 1) continue;
            const bool isA = f.at[i] == 0;
            if (f.link == 1) (isA ? la : lb) += 1;
            else if (f.link == 2) (isA ? ra : rb) += 1;
            else (isA ? ra : lb) += 1;
        }
        const double l0 = std::log(0.5) + logSequence(lb, la, lo) + logSequence(ra, rb, lo);
        const double lA = std::log(0.25) + logSequence(lb + rb, la + ra, lo);
        const double lB = std::log(0.25) + logSequence(la + ra, lb + rb, lo);
        const double all = logAdd(l0, logAdd(lA, lB));
        const double p0 = std::exp(l0 - all), pA = std::exp(lA - all), pB = std::exp(lB - all);
        if (p0 < v.pH0) { v.pH0 = p0; v.pBest = std::max(pA, pB); }
        if (!(p0 <= bar)) continue;
        excluded = true;
        // The fragments that exclude two copies must show the base the reads chose.
        if (chosen[i] >= 0 && (chosen[i] == 0 ? pA < pB : pB < pA)) against = true;
    }
    // Two copies that show the same base: only fragments that reach both flanks exclude them.
    bool tooFew = true;
    {
        const double S = std::max(0, e.spanning), U = std::max(0, e.oneSided), n = S + U;
        if (e.spanShare > 0 && e.spanConc > 0) {
            const double chi = std::min(0.5, std::max(1e-9, e.chimera));
            const double q = std::min(0.999, std::max(0.001, e.spanShare));
            const double a = q * e.spanConc, b = (1.0 - q) * e.spanConc;
            const double apart = S * std::log(chi) + U * std::log1p(-chi), one = logBeta(S + a, U + b) - logBeta(a, b);
            v.pApart = 1.0 / (1.0 + std::exp(std::min(700.0, one - apart)));
            double tail = 0;   // P(S or fewer of n) as the control windows show it
            for (double x = 0; x <= S; x += 1.0)
                tail += std::exp(std::lgamma(n + 1) - std::lgamma(x + 1) - std::lgamma(n - x + 1) + logBeta(x + a, n - x + b) - logBeta(a, b));
            tooFew = !(tail >= kFitP);
        }
    }

    if (!excluded) v.reason = "two_copies_not_excluded";
    else if (e.spanning < kMinSpanning || !(v.pApart <= alpha)) v.reason = "flanks_not_linked";
    else if (tooFew) v.reason = "too_few_spanning";
    else if (likeNumbers) v.reason = "two_versions_in_reads";
    else if (!based) v.reason = "base_not_decided";
    else if (against) v.reason = "fragments_against_reads";
    else { v.join = true; v.reason = "join"; }
    return v;
}

// ---- TIPS ---------------------------------------------------------------------------------------

// A base the sequencer vouches for: Q20, the quality the read trimming and the one-read bridge call good.
// Without qualities no base says that it is doubtful, and every one counts.
namespace {
constexpr double kSureError = 0.01;
double sureErrorOf(const SequenceStore& reads) { return reads.hasSequencedQualities() ? kSureError : 1.0; }
}  // namespace

// The base as sequenced (the corrector may have written the tip's own error into the read), and the
// chance that it is wrong. Without qualities: the dropout bridge's tolerance, 2 in 120.
int sequencedBase(const SequenceStore& reads, size_t r, uint32_t p) {
    const int c = reads.sequencedBaseAt(r, p);
    return c >= 0 ? c : reads.rawBaseAt(r, p);
}
double sequencedError(const SequenceStore& reads, size_t r, uint32_t p) {
    const int q = reads.sequencedQualityAt(r, p);
    if (q < 0) return reads.hasSequencedQualities() ? 0.75 : static_cast<double>(kMaxReadMismatch) / (2.0 * kMinOverlap);
    return std::min(0.75, std::max(1e-4, std::pow(10.0, -0.1 * q)));
}

// ---- one unit more or less ----------------------------------------------------------------------

std::vector<SelfShift> selfShifts(const std::string& path, int tipA, int startB, int maxShift, double alpha) {
    std::vector<SelfShift> out;
    const int n = static_cast<int>(path.size());
    const double same = std::log((1.0 - kCopyDivergence) / 0.25), other = std::log(kCopyDivergence / 0.75);
    const double bar = std::log(static_cast<double>(std::max(1, maxShift)) * std::max(1, maxShift) / alpha);
    for (int d = 1; d <= maxShift && d < n; ++d) {
        double sum = 0, top = 0;
        int lo = 0, hi = 0;
        auto close = [&] {   // a unit P[s, s + d) can be put in or taken out for an s of [lo, hi] with s + d >= tipA, s <= startB
            if (top >= bar && lo <= startB && hi + d >= tipA) out.push_back({d, lo, hi});
        };
        for (int x = 0; x + d < n; ++x) {
            if (sum <= 0) { sum = top = 0; lo = hi = x; }
            sum += path[static_cast<size_t>(x)] == path[static_cast<size_t>(x + d)] ? same : other;
            if (sum > top) { top = sum; hi = x + 1; }
            if (sum <= 0 || sum < top - bar) { close(); sum = top = 0; }
        }
        close();
    }
    return out;
}

bool pinsDistance(const std::string& read, const std::vector<double>& err, int from, const std::string& path, int tipA, int startB,
                  const std::vector<SelfShift>& shifts, double alpha) {
    const int n = static_cast<int>(path.size()), len = static_cast<int>(read.size());
    const double bar = std::log(1.0 / alpha);
    // Read base q on path position x, against the base `by` further on.
    auto gain = [&](int q, int by) {
        const int x = from + q, y = x + by;
        if (x < 0 || x >= n || y < 0 || y >= n) return 0.0;
        const char c = read[static_cast<size_t>(q)];
        const bool here = c == path[static_cast<size_t>(x)], there = c == path[static_cast<size_t>(y)];
        if (here == there) return 0.0;
        const double e = std::min(0.75, std::max(kCopyDivergence, err[static_cast<size_t>(q)]));
        const double odds = std::log(1.0 - e) - std::log(e / 3.0);
        return here ? odds : -odds;
    };
    std::vector<double> up(static_cast<size_t>(len) + 1, 0.0), down(static_cast<size_t>(len) + 1, 0.0);
    // sums[x] over the read bases on path positions >= x / < x.
    auto upFrom = [&](int x) { return up[static_cast<size_t>(std::min(len, std::max(0, x - from)))]; };
    auto below = [&](int x) { return down[static_cast<size_t>(std::min(len, std::max(0, x - from)))]; };
    for (const SelfShift& s : shifts) {
        // One unit more: beyond it the read lies `by` further back, or before it `by` further on.
        for (int q = len - 1; q >= 0; --q) up[static_cast<size_t>(q)] = up[static_cast<size_t>(q) + 1] + gain(q, -s.by);
        for (int q = 0; q < len; ++q) down[static_cast<size_t>(q) + 1] = down[static_cast<size_t>(q)] + gain(q, s.by);
        // The unit may go in wherever both unitigs stay whole: from tipA - by to startB, or, where the tips
        // overlap by more than a unit, from startB to tipA - by.
        for (int at = std::max(s.lo, std::min(tipA - s.by, startB)); at <= std::min(s.hi, std::max(tipA - s.by, startB)); ++at)
            if (upFrom(at + s.by) < bar || below(at) < bar) return false;
        // One unit less: b begins `by` earlier.
        for (int q = len - 1; q >= 0; --q) up[static_cast<size_t>(q)] = up[static_cast<size_t>(q) + 1] + gain(q, s.by);
        for (int q = 0; q < len; ++q) down[static_cast<size_t>(q) + 1] = down[static_cast<size_t>(q)] + gain(q, -s.by);
        if (upFrom(startB - s.by) < bar || below(tipA + s.by) < bar) return false;
    }
    return true;
}

namespace {
constexpr int kLengthBin = 16;   // as in longerOdds()
}

PairDistances::PairDistances(const std::vector<uint32_t>& lengths, int lowest) : lowest_(lowest) {
    double total = 0;
    size_t longest = 0;
    for (size_t f = 0; f < lengths.size(); ++f) { total += lengths[f]; if (lengths[f]) longest = f; }
    known_ = !(total < kMinControls);
    if (!known_) return;
    // One pair in a hundred may be no fragment of this place.
    reach_ = static_cast<int>(longest) * 2 + kLengthBin;
    share_.assign(static_cast<size_t>(reach_ / kLengthBin) + 1, 0.5);
    double mass = 0.5 * static_cast<double>(share_.size());
    for (size_t f = 0; f <= longest; ++f) { share_[f / kLengthBin] += lengths[f]; mass += lengths[f]; }
    for (double& x : share_) x = 0.99 * x / mass + 0.01 / static_cast<double>(share_.size());
    for (const double x : share_) logShare_.push_back(std::log(x));
    logNone_ = std::log(0.01 / static_cast<double>(share_.size()));
    rooms_.resize(static_cast<size_t>(std::max<int64_t>(0, static_cast<int64_t>(share_.size()) * kLengthBin - lowest_)));
}

double PairDistances::roomAt(int64_t taken) const {
    double z = 0;   // from the first bin whose middle lies beyond `taken`: the ones before it add nothing
    for (size_t b = taken < kLengthBin / 2 ? 0 : static_cast<size_t>((taken + kLengthBin / 2) / kLengthBin); b < share_.size(); ++b)
        z += share_[b] * ((static_cast<double>(b) + 0.5) * kLengthBin - static_cast<double>(taken));
    return z;
}

PairDistances::Room PairDistances::room(int64_t taken) {
    const int64_t at = taken - lowest_;
    if (at >= static_cast<int64_t>(rooms_.size())) return {0.0, -std::numeric_limits<double>::infinity()};
    if (at < 0) { const double z = roomAt(taken); return {z, std::log(z)}; }
    Room& r = rooms_[static_cast<size_t>(at)];
    if (r.bases < 0) { r.bases = roomAt(taken); r.log = std::log(r.bases); }
    return r;
}

double PairDistances::odds(const std::vector<int64_t>& sums, int gap, int& best) {
    best = gap;
    if (sums.empty() || !known_) return 0;
    const int64_t least = *std::min_element(sums.begin(), sums.end());
    // `taken`: the smallest sum a pair can have here. The reads may be thin next to the tips, so both the
    // smallest possible and the smallest seen are tried, and the kinder one to `gap` counts.
    double kindest = std::numeric_limits<double>::infinity();
    for (const int64_t taken : {std::min<int64_t>(least, 2 * kA), least}) {
        // A distance hardly any pair could span is no better account of the pairs seen: at most a hundredfold.
        const double floor = 0.01 * room(lowest_ + taken).bases, logFloor = std::log(floor);
        auto fit = [&](int g) {
            const Room z = room(g + taken);
            double l = 0;
            for (const int64_t s : sums) {
                const int64_t f = s + g;
                l += f > 0 && f / kLengthBin < static_cast<int64_t>(share_.size()) ? logShare_[static_cast<size_t>(f / kLengthBin)] : logNone_;
            }
            return std::max(floor, z.bases) > 0 ? l - static_cast<double>(sums.size()) * (floor < z.bases ? z.log : logFloor) : -std::numeric_limits<double>::infinity();
        };
        const double own = fit(gap);
        double top = own;
        int at = gap;
        for (int g = lowest_; g < reach_; g += kLengthBin / 2) { const double l = fit(g); if (l > top) { top = l; at = g; } }
        if (top - own < kindest) { kindest = top - own; best = at; }
    }
    return kindest;
}

double distanceOdds(const std::vector<int64_t>& sums, int gap, const std::vector<uint32_t>& lengths, int lowest, int& best) {
    return PairDistances(lengths, lowest).odds(sums, gap, best);
}

namespace {
double logDecoys(double S, double U, const std::vector<Decoy>& decoys) {
    // A fragment cut inside a shared sequence goes on in either copy: at most every second one falsely.
    auto half = [](double a, double b) { return logBeta(a, b) + logIncompleteBeta(a, b, 0.5, false); };
    auto one = [&](double s, double u) { return half(S + s + 0.5, U + u + 0.5) - half(s + 0.5, u + 0.5); };
    double sum = one(0, 0);   // the decoy that was not seen
    for (const Decoy& d : decoys) sum = logAdd(sum, one(d.across, d.stop));
    return sum - std::log(static_cast<double>(decoys.size()) + 1.0);
}
}  // namespace

double decoyOdds(double S, double U, const std::vector<Decoy>& decoys) { return std::exp(logDecoys(S, U, decoys)); }

double apartOdds(double S, double U, double share, const std::vector<Decoy>& decoys) {
    if (!(share > 0)) return 1e9;
    const double q = std::min(0.999, share);
    // One place: every thinning of the reads that cross, 0..1, alike.
    // In logs, on a grid finer than the peak is wide: neither may vanish at a hundred times the depth.
    const int steps = 200 + static_cast<int>(20.0 * std::sqrt(S + U));
    double one = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < steps; ++i) {
        const double p = q * (i + 0.5) / steps, l = S * std::log(p) + U * std::log1p(-p);
        one = i == 0 ? l : logAdd(one, l);
    }
    one -= std::log(static_cast<double>(steps));
    return std::exp(std::min(20.0, logDecoys(S, U, decoys) - one));
}

namespace {
// LAST_JOINS: log chance of the votes at one position under one place with ONE true base, given that the wrong
// tip exists: `wrong` votes show the other base and `right` the true one; `beside` votes lie beside the wrong
// tip's own flank, and at least one of them is known to be wrong. The error rate is unknown, lo..1/2.
double logGivenTip(double wrong, double right, double beside, double lo) {
    const int steps = 200 + static_cast<int>(20.0 * std::sqrt(wrong + right));
    double sum = 0;
    for (int i = 0; i < steps; ++i) {
        const double e = lo + (0.5 - lo) * (i + 0.5) / steps, keep = std::log1p(-e);
        const double l = wrong * std::log(e) + right * keep - std::log(-std::expm1(beside * keep));
        sum = i == 0 ? l : logAdd(sum, l);
    }
    return sum - std::log(static_cast<double>(steps));
}

// LAST_JOINS, two or three differing positions: the odds of two versions against one. A molecule that covers
// several positions is one witness: under two versions it comes from one of them, so the split between the
// versions is paid once, not once per position. One version: the positions err independently (each as the
// qualities say or at a rate of its own), or the wrong bases travel together, as in the read that made the tip.
double versionsTogether(const TipsEvidence& te, double shape, double lo) {
    std::map<uint64_t, std::array<double, 2>> of;   // molecule -> log chance of its bases in tip A's version, in tip B's
    uint64_t lone = kNoMolecule;
    double single = 0;
    for (int i = 0; i < te.base.sites; ++i) {
        double l[2] = {0, 0}, n[3] = {0, 0, 0};
        for (const SiteBase& b : te.site[i]) {
            const double err = std::max(static_cast<double>(b.err), lo);
            std::array<double, 2>& m = of[b.molecule == kNoMolecule ? --lone : b.molecule];
            for (int x = 0; x < 2; ++x) {
                const double c = std::log(b.shows == x ? 1.0 - err : err / 3.0);
                l[x] += c;
                m[static_cast<size_t>(x)] += c;
            }
            n[b.shows] += 1;
        }
        const double major = std::max(n[0], n[1]);
        single += std::log(0.5) + logAdd(std::max(l[0], l[1]), logSequence(n[0] + n[1] + n[2] - major, major, lo));
    }
    const int steps = 100 + static_cast<int>(20.0 * std::sqrt(static_cast<double>(of.size())));
    // Molecules of tip A's version with chance f, of tip B's with 1 - f.
    auto split = [&](double f) {
        double lp = 0;
        for (const auto& m : of) lp += logAdd(std::log(f) + m.second[0], std::log1p(-f) + m.second[1]);
        return lp;
    };
    const double lb = logBeta(shape, shape);
    double two = 0, linked = 0;
    for (int s = 0; s < steps; ++s) {
        const double f = (s + 0.5) / steps, e = lo + (0.5 - lo) * f;
        const double t = (shape - 1.0) * (std::log(f) + std::log1p(-f)) - lb + split(f), o = std::log(0.5) + logAdd(split(e), split(1.0 - e));
        two = s == 0 ? t : logAdd(two, t);
        linked = s == 0 ? o : logAdd(linked, o);
    }
    const double grid = std::log(static_cast<double>(steps));
    return std::exp(std::min(20.0, two - grid - std::log(0.5) - logAdd(single, linked - grid)));
}

TipsVerdict judgeTips(const TipsEvidence& te, const LastPrior* last, double alpha, int minControls) {
    const Evidence& e = te.base;
    TipsVerdict v;
    if (e.sites < 1 || e.sites > kMaxDiff) { v.reason = "no_differing_base"; return v; }
    if (e.controls < minControls || !(e.errorRate > 0) || !(e.errorRate < 0.5) || !(e.spanShare > 0) || te.decoys.empty()) { v.reason = "no_calibration"; return v; }
    const double shape = std::min(kMaxShape, std::max(kMinShape, e.shape)), lo = e.errorRate;
    const double kSureError = te.sureError;
    v.calibrated = true;
    v.abundanceP = std::min(abundanceTail(e.covA, e.covB, shape), depthTail(e));

    // The bases, and whether two versions explain them better than errors do.
    const double repeatEnds = (dsingle::kRepeatShort + dsingle::kRepeatLong) / dsingle::kPriorEnds;
    double versions = dsingle::kRepeatLong / dsingle::kPriorEnds, flanks = 1.0;
    double apartLog = 0, givenTip = -std::numeric_limits<double>::infinity();   // LAST_JOINS
    bool likeNumbers = false;
    for (int i = 0; i < e.sites; ++i) {
        double l[3] = {0, 0, 0}, n[3] = {0, 0, 0};   // tip A's base, tip B's, neither
        for (const SiteBase& b : te.site[i]) {
            const double err = std::max(static_cast<double>(b.err), lo);
            for (int x = 0; x < 3; ++x) l[x] += std::log(b.shows == x ? 1.0 - err : err / 3.0);
            n[b.shows] += 1;
        }
        const int pick = l[1] > l[0] ? 1 : 0;
        v.wrongBase[i] = 1.0 - 1.0 / (1.0 + std::exp(l[1 - pick] - l[pick]) + std::exp(std::min(700.0, l[2] - l[pick])));
        if (pick) v.best |= 1 << i;
        bool strand[2] = {false, false}, against = false;
        for (const SiteBase& b : te.site[i]) {
            if (b.shows == pick) strand[b.strand & 1] = true;
            else if (b.err <= kSureError) against = true;
        }
        // Two versions of like abundance: every fragment shows one or the other.
        double two = 0, sureOf[2] = {0, 0};
        for (const SiteBase& b : te.site[i])
            if (b.err <= kSureError && b.shows < 2) sureOf[b.shows] += 1;
        // Sure bases of both tips, each seen twice, in numbers that two copies of one abundance show:
        // two versions, as OV judges it, whatever the prior says.
        if (std::min(sureOf[0], sureOf[1]) >= 2 && !(abundanceTail(sureOf[0], sureOf[1], shape) < kFitP)) likeNumbers = true;
        const int steps = 100 + static_cast<int>(20.0 * std::sqrt(static_cast<double>(te.site[i].size())));
        const double lb = logBeta(shape, shape);
        for (int s = 0; s < steps; ++s) {
            const double f = (s + 0.5) / steps;
            double lp = (shape - 1.0) * (std::log(f) + std::log1p(-f)) - lb;
            for (const SiteBase& b : te.site[i]) {
                const double err = std::max(static_cast<double>(b.err), lo);
                const double pa = b.shows == 0 ? 1.0 - err : err / 3.0, pb = b.shows == 1 ? 1.0 - err : err / 3.0;
                lp += std::log(f * pa + (1.0 - f) * pb);
            }
            two = s == 0 ? lp : logAdd(two, lp);
        }
        // One version: errors as the qualities say, or a position with an error rate of its own.
        const double major = std::max(n[0], n[1]), rest = n[0] + n[1] + n[2] - major;
        const double single = std::log(0.5) + logAdd(l[pick], logSequence(rest, major, lo));
        double ratio = std::exp(std::min(20.0, two - std::log(static_cast<double>(steps)) - single));
        if (last && e.sites == 1 && rest > 0) {   // the position is looked at because one read at least was wrong there
            double none = 0;
            for (const SiteBase& b : te.site[i]) none += std::log1p(-std::min(0.75, std::max(static_cast<double>(b.err), lo)));
            ratio *= std::max(0.0, 1.0 - 0.5 * (std::exp(none) + std::exp(logSequence(0, n[0] + n[1] + n[2], lo))));
        }
        if (!last || e.sites == 1) versions *= ratio;
        if (v.wrongBase[i] > alpha || (against && !(strand[0] && strand[1])) || ratio * repeatEnds > alpha) v.weak |= 1 << i;

        // Does the base follow the flank? Two diverged copies show each tip's base beside its own flank.
        double la = 0, lbb = 0, ra = 0, rb = 0;
        for (const Vote& f : e.votes) {
            if (f.at[i] != 0 && f.at[i] != 1) continue;
            const bool isA = f.at[i] == 0;
            if (f.link == 1) (isA ? la : lbb) += 1;
            else if (f.link == 2) (isA ? ra : rb) += 1;
        }
        const double own = logSequence(lbb, la, lo) + logSequence(ra, rb, lo);
        const double same = std::log(0.5) + logAdd(logSequence(lbb + rb, la + ra, lo), logSequence(la + ra, lbb + rb, lo));
        flanks *= std::exp(std::min(200.0, own - same));
        if (last) {   // true base A: tip B is the wrong one, and its votes (ra + rb) hold the read that made it
            const double given = std::log(0.5) + logAdd(rb > 0 ? logGivenTip(lbb + rb, la + ra, ra + rb, lo) : logSequence(lbb + rb, la + ra, lo),
                                                        la > 0 ? logGivenTip(la + ra, lbb + rb, la + lbb, lo) : logSequence(la + ra, lbb + rb, lo));
            apartLog += own - same;
            givenTip = std::max(givenTip, same - given);
        }
    }
    if (last) {   // one read made the tip: what is known of it is taken out once for the pair, where that changes least
        flanks = std::exp(std::min(200.0, apartLog + std::min(0.0, givenTip)));
        if (e.sites > 1) versions *= versionsTogether(te, shape, lo);
    }
    v.pApart = apartOdds(std::max(0, e.spanning), std::max(0, e.oneSided), e.spanShare, te.decoys) * 0.5 * (1.0 + flanks) * (last ? last->apart : te.priorApart);
    double fewP = 1.0;   // P(this few of S + U or fewer reach both flanks) as the control windows show it
    if (e.spanConc > 0) {
        const double S = std::max(0, e.spanning), n = S + std::max(0, e.oneSided), q = std::min(0.999, std::max(0.001, e.spanShare));
        const double a = q * e.spanConc, b = (1.0 - q) * e.spanConc;
        fewP = 0;
        for (double x = 0; x <= S; x += 1.0)
            fewP += std::exp(std::lgamma(n + 1) - std::lgamma(x + 1) - std::lgamma(n - x + 1) + logBeta(x + a, n - x + b) - logBeta(a, b));
    }
    v.pTandem = decoyOdds(std::max(0, te.direct), 0, te.decoys) * std::min(1.0, te.longerOdds) * (last ? last->tandem : te.priorTandem);
    v.pVersions = versions;
    const double odds = v.pApart + v.pTandem + v.pVersions;
    v.pH0 = odds / (1.0 + odds);
    {   // P(at least `leaving` of the fragments leave) at the control windows' rate
        const double p = std::min(0.999, std::max(1e-9, te.leavingRate));
        double below = 0;
        for (int x = 0; x < te.leaving; ++x)
            below += std::exp(std::lgamma(te.fragments + 1.0) - std::lgamma(x + 1.0) - std::lgamma(te.fragments - x + 1.0) + x * std::log(p) + (te.fragments - x) * std::log1p(-p));
        v.leavingP = std::max(0.0, 1.0 - below);
    }
    if (last) {
        v.objections = vetoOdds(v.abundanceP) * vetoOdds(e.flankP) * vetoOdds(v.leavingP);
        const double all = odds * v.objections;
        v.pH0 = std::isfinite(all) ? all / (1.0 + all) : 1.0;
        if (!(e.flankP > 0)) v.reason = "second_version_in_flank";
        else if (te.otherDistance > 0) v.reason = "another_copy_number";
        else if (te.shorter > 0 && te.direct < 1) v.reason = "shorter_overlap_fits";
        else if (e.spanning < kMinSpanning) v.reason = "too_few_spanning";
        else if (likeNumbers) v.reason = "two_versions_in_reads";
        else if (!(v.pH0 <= alpha)) v.reason = "last_posterior";
        else { v.join = true; v.reason = "join"; }
        return v;
    }
    if (v.abundanceP < kFitP) v.reason = "abundance_differs";
    else if (e.flankP < kFitP) v.reason = "second_version_in_flank";
    else if (v.leavingP < kFitP) v.reason = "reads_leave_the_layout";
    else if (te.otherDistance > 0) v.reason = "another_copy_number";
    else if (te.shorter > 0 && te.direct < 1) v.reason = "shorter_overlap_fits";
    else if (e.spanning < kMinSpanning || !(fewP >= kFitP)) v.reason = "too_few_spanning";
    else if (!(v.pApart <= alpha)) v.reason = "two_copies_not_excluded";
    else if (!(v.pTandem <= alpha)) v.reason = "tandem_not_excluded";
    else if (likeNumbers || !(v.pVersions <= alpha)) v.reason = "two_versions_in_reads";
    else if (!(v.pH0 <= alpha)) v.reason = "posterior";
    else { v.join = true; v.reason = "join"; }
    return v;
}
}  // namespace

TipsVerdict decideTips(const TipsEvidence& te, double alpha, int minControls) { return judgeTips(te, nullptr, alpha, minControls); }
TipsVerdict decideLast(const TipsEvidence& te, const LastPrior& prior, double alpha, int minControls) { return judgeTips(te, &prior, alpha, minControls); }

double vetoOdds(double p) {
    if (!(p > 0)) return std::numeric_limits<double>::infinity();
    if (p >= kFitP) return 1.0;   // a test that TIPS passes says nothing here either
    return -1.0 / (std::exp(1.0) * p * std::log(p));
}

LastPrior learnPrior(const Breaks& b, double pairs) {
    LastPrior out;
    if (!(b.ends > 0) || !(pairs > 0)) return out;
    const double breakP = std::min(1.0, std::max(0.0, b.breakP)), broken = std::max(0.0, b.broken), copied = std::max(0.0, b.whole) + broken;
    const double inRepeat = std::min(1.0, (dsingle::kRepeatShort + 0.5 + copied) / (dsingle::kPriorEnds + 1.0 + b.ends));
    const double meets = std::min(1.0, (broken + 0.5) / (dsingle::kRepeatShort + 1.0 + copied) + breakP);
    const double falsePairs = b.ends * inRepeat * meets;
    out.apart = pairs > 2.0 * falsePairs ? falsePairs / (pairs - falsePairs) : 1.0;
    out.tandem = std::min(1.0, std::max(0.5 / (kPanelPairs + 1.0), (std::max(0.0, b.arrays) + 0.5) * breakP / pairs));
    return out;
}

LastPrior pairPrior(const Breaks& b, const std::vector<PairSeen>& pairs, size_t self) {
    double linked = 0.5;   // 0 of n is not a zero rate
    for (size_t i = 0; i < pairs.size(); ++i) linked += i != self && pairs[i].judged && pairs[i].spanning >= kMinSpanning;
    LastPrior out = learnPrior(b, linked);
    double falsePairs = 0, truePairs = 0.5;
    for (size_t i = 0; i < pairs.size(); ++i) {
        if (i == self || !pairs[i].judged) continue;
        const double odds = std::max(0.0, pairs[i].apart) * out.apart, twoPlaces = std::isfinite(odds) ? odds / (1.0 + odds) : 1.0;
        falsePairs += twoPlaces;
        if (pairs[i].spanning >= kMinSpanning) truePairs += 1.0 - twoPlaces;
    }
    out.apart = std::max(out.apart, truePairs > falsePairs ? falsePairs / truePairs : 1.0);
    return out;
}

namespace {


// Where a read, base by base (`odds`: this sequence against any), turns into another one, and which
// flanks its remaining bases vouch for. Writes firstAnchor / lastAnchor as linkOf() reads them.
void reachByOdds(const std::vector<double>& odds, int32_t from, double bar, Placed& pl) {
    const int32_t n = static_cast<int32_t>(odds.size());
    int32_t a = 0, b = n;
    double sum = 0, best = bar;   // the outer stretch must be another sequence as surely as a flank is this one
    for (int32_t i = n - 1; i >= 0; --i) { sum -= odds[static_cast<size_t>(i)]; if (sum > best) { best = sum; b = i; } }
    sum = 0; best = bar;
    for (int32_t i = 0; i < b; ++i) { sum -= odds[static_cast<size_t>(i)]; if (sum > best) { best = sum; a = i + 1; } }
    pl.leaves = static_cast<uint8_t>((a > 0 ? 1 : 0) | (b < n ? 2 : 0));
    pl.firstAnchor = INT32_MAX;
    pl.lastAnchor = INT32_MIN;
    if (a == 0) {
        sum = 0;
        for (int32_t i = a; i < b; ++i) { sum += odds[static_cast<size_t>(i)]; if (sum >= bar) { pl.firstAnchor = from + i + 1 - kA; break; } }
    }
    if (b == n) {
        sum = 0;
        for (int32_t i = b - 1; i >= a; --i) { sum += odds[static_cast<size_t>(i)]; if (sum >= bar) { pl.lastAnchor = from + i; break; } }
    }
}

// Anchors of one read on one layout, not all on one diagonal: do both flanks lie on one strand?
template <typename H>
bool otherDistance(const H* a, const H* b, int L) {
    for (const H* x = a; x < b; ++x)
        for (const H* y = a; y < b; ++y)
            if (x->x + kA <= 0 && y->x >= L && x->strand == y->strand && x->dx != y->dx) return true;
    return false;
}

// Fragments longer by `L` (one overlap, or the period of the array the tips lie in) or more (the longer
// the rarer, the likeliest length counts) against the lengths these pairs show, from the library's own
// lengths in bins of 16 bases.
double longerOdds(const std::vector<int32_t>& spans, const std::vector<int32_t>& inserts, int L) {
    if (spans.size() < static_cast<size_t>(kMinControls) || inserts.empty()) return 1.0;
    constexpr int kBin = 16;
    std::vector<double> f(static_cast<size_t>(spans.back() / kBin) + 2, 0.5);
    double total = 0.5 * static_cast<double>(f.size());
    for (int32_t s : spans) { f[static_cast<size_t>(s / kBin)] += 1; total += 1; }
    auto at = [&](int32_t s) { const size_t b = static_cast<size_t>(std::max(0, s) / kBin); return (b < f.size() ? f[b] : 0.5) / total; };
    double best = 0;
    for (int more = L; more <= std::max<int>(L, spans.back()); more += kBin) {
        double odds = 0;
        for (int32_t s : inserts) odds += std::log(at(s + more)) - std::log(at(s));
        best = std::max(best, std::exp(std::min(50.0, odds)));
    }
    return best;
}

// LAST_JOINS: a copy of a repeat leaves the tip's sequence further in, where its own flank begins. A piece that is like the
// tip as far as both go is the same place once more, spelled by a wrong read, and no copy.
bool leavesTip(const std::string& tip, bool atEnd, const std::string& other, long from, bool flipped) {
    const long m = static_cast<long>(tip.size()), n = static_cast<long>(other.size());
    long diff = 0;
    for (long x = kMinOverlap; x < m; ++x) {   // x bases in from the tip's end
        const long y = atEnd != flipped ? from + kMinOverlap - 1 - x : from + x;
        if (y < 0 || y >= n) return false;
        const char a = tip[static_cast<size_t>(atEnd ? m - 1 - x : x)], b = other[static_cast<size_t>(y)];
        diff += flipped ? baseCode(a) != 3 - baseCode(b) : a != b;
        if ((x + 1) % kMinOverlap == 0) {
            if (4 * diff > kMinOverlap) return true;   // unrelated bases differ in three of four
            diff = 0;
        }
    }
    return false;
}

// LAST_JOINS: dead ends whose last kMinOverlap bases stand a second time in the graph with at most
// allowedDiff(kMinOverlap) differing bases: `whole` = that copy is not near a dead end; `broken` = it ends too,
// near by and on the SAME side. Two ends of one place face each other, so these can only be two copies, and two
// copies break on the same side as often as on facing sides: the count stands for the false pairs, which look
// like true ones. A copy near a facing dead end is a pair to judge and counts as neither. A word of
// kMinOverlap / 3 bases finds them all: that many differences leave one such stretch without any.
struct TipCopies { size_t whole = 0, broken = 0; };
TipCopies copiedTips(const UnitigGraph& g, int threads) {
    constexpr int kWord = kMinOverlap / 3;
    constexpr uint64_t kMask = (uint64_t{1} << (2 * kWord)) - 1;
    struct Tip { uint32_t u; uint8_t e; std::string s; };   // s: the last bases as the unitig's forward strand has them
    std::vector<Tip> tips;
    using Places = ValuesOf<uint64_t, std::pair<uint32_t, int>>;   // word -> tip * 2 + strand, offset
    std::vector<Places::Item> given;
    auto words = [&](const std::string& s, auto&& fn) {
        uint64_t w = 0;
        int n = 0;
        for (size_t p = 0; p < s.size(); ++p) {
            const int b = baseCode(s[p]);
            if (b < 0) { n = 0; continue; }
            w = ((w << 2) | static_cast<uint64_t>(b)) & kMask;
            if (++n >= kWord) fn(w, static_cast<int>(p) + 1 - kWord);
        }
    };
    std::vector<std::string> spelled;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted || U.seq.size() < static_cast<size_t>(kMinOverlap)) continue;
        for (uint8_t e = 0; e < 2; ++e) {
            if (!U.ends[e].empty()) continue;
            tips.push_back({u, e, e ? U.seq.substr(U.seq.size() - kMinOverlap) : U.seq.substr(0, kMinOverlap)});
            spelled.push_back(tips.back().s);
            spelled.push_back(reverseComplement(tips.back().s));
            for (uint32_t w = 0; w < 2; ++w) {
                const uint32_t id = static_cast<uint32_t>(tips.size() - 1) * 2 + w;
                words(spelled[id], [&](uint64_t key, int p) { given.push_back({key, {id, p}}); });
            }
        }
    }
    const Places at(given, threads);
    std::vector<Places::Item>().swap(given);
    std::vector<std::atomic<uint8_t>> found(tips.size());
    for (auto& f : found) f = 0;
    const int bar = allowedDiff(kMinOverlap);
    if (!at.empty()) eachUnitig(g, threads, [&](uint32_t u) {
        const Unitig& U = g.nodes[u];
        const long n = static_cast<long>(U.seq.size());
        words(U.seq, [&](uint64_t key, int p) {
            at.each(key, [&](const std::pair<uint32_t, int>& h) {
                const size_t t = h.first / 2;
                const long from = static_cast<long>(p) - h.second;
                if ((found[t] & 2) || from < 0 || from + kMinOverlap > n) return;
                if (u == tips[t].u && (h.first & 1) == 0 && from == (tips[t].e ? n - kMinOverlap : 0)) return;   // itself
                const long near = 2L * (g.k() - 1);
                const bool first = U.ends[0].empty() && from < near, second = U.ends[1].empty() && from + kMinOverlap > n - near;
                const bool outward = tips[t].e != (h.first & 1);   // the copy leads out of U at its second end
                if (first || second) {
                    if (first == second || second != outward) return;                 // it faces the tip
                    if (u == tips[t].u && (h.first & 1) == 0) return;                 // an array at the tip itself
                }
                int diff = 0;
                for (int x = 0; x < kMinOverlap && diff <= bar; ++x)
                    diff += spelled[h.first][static_cast<size_t>(x)] != U.seq[static_cast<size_t>(from + x)];
                if (diff <= bar && leavesTip(g.nodes[tips[t].u].seq, tips[t].e != 0, U.seq, from, (h.first & 1) != 0)) found[t] |= first || second ? 2 : 1;
            });
        });
    });
    TipCopies out;
    for (const uint8_t f : found) { out.broken += (f & 2) != 0; out.whole += f == 1; }
    return out;
}

// Decoys: sequences of kMinOverlap..maxL bases that the graph holds twice in unitig interiors with at
// most kMaxDiff differing bases, the left flank of one copy and the right flank of the other.
// Returns what the graph itself holds of repeats: the share of its words seen more than once in a
// unitig, and the tandem arrays with a period of kMinOverlap..maxL.
struct RepeatContent { double share = 0; size_t tandems = 0; };
RepeatContent addDecoys(const UnitigGraph& g, int W, int maxL, int threads, std::vector<Layout>& layouts) {
    RepeatContent content;
    size_t repeated = 0;
    std::set<std::tuple<uint32_t, long, long>> arrays;   // unitig, period, stretch of it
    struct Word { uint64_t key; uint32_t u, pos; bool fwd; };
    // One word in four (a repeat of 60 bases holds 30), sorted; words with the same first three bases together, so that each such part is
    // sorted by itself.
    constexpr size_t kParts = 64;
    const std::vector<size_t> group = unitigGroups(g, threads);
    const size_t groups = group.size() - 1;
    auto each = [&](size_t q, auto&& give) {
        for (size_t u = group[q]; u < group[q + 1]; ++u)
            if (!g.nodes[u].deleted)
                forEachWord(g.nodes[u].seq, [&](uint64_t key, bool fwd, size_t p) {
                    if ((mix64(key) & 3) == 0) give(Word{key, static_cast<uint32_t>(u), static_cast<uint32_t>(p), fwd});
                });
    };
    std::vector<std::array<size_t, kParts>> at(groups, std::array<size_t, kParts>{});
    shareOut(groups, threads, [&](size_t q) { each(q, [&](const Word& w) { ++at[q][w.key >> (2 * kA - 6)]; }); });
    std::vector<size_t> part(kParts + 1, 0);
    for (size_t b = 0, sum = 0; b < kParts; ++b) {
        for (size_t q = 0; q < groups; ++q) { const size_t n = at[q][b]; at[q][b] = sum; sum += n; }
        part[b + 1] = sum;
    }
    std::vector<Word> words(part[kParts]);
    shareOut(groups, threads, [&](size_t q) { each(q, [&](const Word& w) { words[at[q][w.key >> (2 * kA - 6)]++] = w; }); });
    shareOut(kParts, threads, [&](size_t b) {
        ::steady::sort(words.begin() + static_cast<long>(part[b]), words.begin() + static_cast<long>(part[b + 1]),
                       [](const Word& x, const Word& y) { return std::tie(x.key, x.u, x.pos) < std::tie(y.key, y.u, y.pos); });
    });
    std::map<std::tuple<uint32_t, uint32_t, bool, long>, std::vector<std::pair<long, long>>> tried;   // stretches seen on each diagonal
    size_t made = 0;
    for (size_t i = 0; i < words.size();) {
        size_t j = i;
        while (j < words.size() && words[j].key == words[i].key) ++j;
        if (j - i > 1) repeated += j - i;
        for (size_t x = i + 1; x < j; ++x) {
            const long period = static_cast<long>(words[x].pos) - static_cast<long>(words[x - 1].pos);
            if (words[x].u != words[x - 1].u || words[x].fwd != words[x - 1].fwd || period < kMinOverlap || period > maxL) continue;
            arrays.insert(std::make_tuple(words[x].u, period, static_cast<long>(words[x].pos) / (4L * maxL)));
        }
        if (j - i == 2 && made + 1 < 2 * kControlSlots) {
            const Word &a = words[i], &b = words[i + 1];
            const bool same = a.fwd == b.fwd;
            const std::string& sa = g.nodes[a.u].seq;
            const long lenB = static_cast<long>(g.nodes[b.u].seq.size());
            // Copy 2 read along copy 1.
            const long pb = same ? static_cast<long>(b.pos) : lenB - kA - static_cast<long>(b.pos);
            const long diag = pb - static_cast<long>(a.pos);
            auto& known = tried[std::make_tuple(a.u, b.u, same, diag)];
            const long here = static_cast<long>(a.pos);
            if (std::none_of(known.begin(), known.end(), [&](const std::pair<long, long>& k) { return here >= k.first && here < k.second; }) &&
                !(a.u == b.u && std::llabs(static_cast<long long>(a.pos) - static_cast<long long>(b.pos)) < 6LL * W)) {
                const std::string& raw = g.nodes[b.u].seq;
                auto baseB = [&](long q) { return same ? raw[static_cast<size_t>(q)] : codeBase(3 - baseCode(raw[static_cast<size_t>(lenB - 1 - q)])); };
                // Outwards while the two agree: a match 1, a difference -8.
                auto extend = [&](long q, int step) {
                    long best = q - step;
                    int score = 0, top = 0;
                    for (; q >= 0 && q + diag >= 0 && q < static_cast<long>(sa.size()) && q + diag < lenB && score > top - 24; q += step) {
                        score += sa[static_cast<size_t>(q)] == baseB(q + diag) ? 1 : -8;
                        if (score > top) { top = score; best = q; }
                    }
                    return best;
                };
                const long lo = extend(static_cast<long>(a.pos) - 1, -1), hi = extend(static_cast<long>(a.pos) + kA, 1) + 1;
                const long L = hi - lo, reach = std::max(300, W / 2);
                known.push_back({std::min(lo, here), std::max(hi, here + 1)});
                int diff = 0;
                for (long q = lo; q < hi; ++q) diff += sa[static_cast<size_t>(q)] != baseB(q + diag);
                if (L >= kMinOverlap && L <= maxL && diff <= kMaxDiff && lo >= reach && lo + diag >= reach &&
                    hi + reach <= static_cast<long>(sa.size()) && hi + diag + reach <= lenB) {
                    for (int way = 0; way < 2; ++way) {
                        Layout lay;
                        lay.decoy = true;
                        lay.L = static_cast<int>(L);
                        const long left = std::min<long>(W, way ? lo + diag : lo);
                        const long right = std::min<long>(W, way ? static_cast<long>(sa.size()) - hi : lenB - hi - diag);
                        lay.x0 = -static_cast<int>(left);
                        for (long q = lo - left; q < hi; ++q) lay.seq.push_back(way ? baseB(q + diag) : sa[static_cast<size_t>(q)]);
                        for (long q = hi; q < hi + right; ++q) lay.seq.push_back(way ? sa[static_cast<size_t>(q)] : baseB(q + diag));
                        for (long q = lo; q < hi; ++q) {
                            const char x = way ? baseB(q + diag) : sa[static_cast<size_t>(q)], y = way ? sa[static_cast<size_t>(q)] : baseB(q + diag);
                            if (x == y) continue;
                            lay.siteX[lay.sites] = static_cast<int>(q - lo);
                            lay.baseA[lay.sites] = x;
                            lay.baseB[lay.sites++] = y;
                        }
                        layouts.push_back(std::move(lay));
                        ++made;
                    }
                }
            }
        }
        i = j;
    }
    content.share = words.empty() ? 0.0 : static_cast<double>(repeated) / static_cast<double>(words.size());
    content.tandems = arrays.size();
    return content;
}

}  // namespace

std::vector<Candidate> findCandidates(const UnitigGraph& g, int maxOverlap, int threads) {
    std::vector<Candidate> out;
    const int K = g.k();
    if (K < 2) return out;
    const size_t Lmax = static_cast<size_t>(maxOverlap > 0 ? maxOverlap : 2 * (K - 1));

    struct End { uint32_t u; uint8_t e; std::string tail, head; };
    std::vector<End> ends;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted || U.seq.size() < static_cast<size_t>(2 * K)) continue;
        for (int e = 0; e < 2; ++e) {
            if (!U.ends[e].empty()) continue;
            End en;
            en.u = u;
            en.e = static_cast<uint8_t>(e);
            en.tail = tailOf(U, e, Lmax);
            en.head = reverseComplement(en.tail);
            ends.push_back(std::move(en));
        }
    }
    if (ends.size() < 2) return out;

    // Seeds of every head (the sequence a traversal entering the end reads first).
    using Seeds = ValuesOf<uint32_t, std::pair<uint32_t, uint32_t>>;
    std::vector<Seeds::Item> given;
    given.reserve(ends.size() * Lmax);
    for (uint32_t j = 0; j < ends.size(); ++j) {
        const std::string& h = ends[j].head;
        for (size_t p = 0; p + kSeed <= h.size(); ++p) {
            uint32_t code;
            if (seedCode(h, p, code)) given.push_back({code, {j, static_cast<uint32_t>(p)}});
        }
    }
    const Seeds seeds(given, threads);
    std::vector<Seeds::Item>().swap(given);
    // Every (partner, overlap) within the bar, exact overlaps included: they are partners too.
    struct Hit { int overlap; int diff; };
    std::vector<std::map<uint32_t, std::vector<Hit>>> partners(ends.size());
    shareOut(ends.size(), threads, [&](size_t i) {
        const std::string& t = ends[i].tail;
        std::set<std::pair<uint32_t, int>> tried;
        for (size_t q = 0; q + kSeed <= t.size(); ++q) {
            uint32_t code;
            if (!seedCode(t, q, code)) continue;
            seeds.each(code, [&](const std::pair<uint32_t, uint32_t>& jp) {
                const uint32_t j = jp.first;
                const size_t L = (t.size() - q) + jp.second;
                const std::string& h = ends[j].head;
                if (L < static_cast<size_t>(kMinOverlap) || L > t.size() || L > h.size()) return;
                if (!tried.insert({j, static_cast<int>(L)}).second) return;
                const int bar = allowedDiff(static_cast<int>(L));
                int diff = 0;
                for (size_t x = 0; x < L && diff <= bar; ++x)
                    if (t[t.size() - L + x] != h[x]) ++diff;
                if (diff <= bar) partners[i][j].push_back({static_cast<int>(L), diff});
            });
        }
    });

    for (uint32_t i = 0; i < ends.size(); ++i) {
        for (const auto& kv : partners[i]) {
            const uint32_t j = kv.first;
            if (j <= i) continue;   // each unordered pair once; an end with itself is a partner, never a candidate
            // The overlap reported: fewest differing bases, then the longest.
            Hit bestHit = kv.second.front();
            for (const Hit& h : kv.second)
                if (h.diff < bestHit.diff || (h.diff == bestHit.diff && h.overlap > bestHit.overlap)) bestHit = h;
            Candidate c;
            c.ua = ends[i].u; c.ea = ends[i].e;
            c.ub = ends[j].u; c.eb = ends[j].e;
            c.overlap = bestHit.overlap;
            const std::string& t = ends[i].tail;
            const std::string& h = ends[j].head;
            const size_t L = static_cast<size_t>(c.overlap);
            for (size_t x = 0; x < L; ++x)
                if (t[t.size() - L + x] != h[x]) c.sites.push_back(static_cast<int>(x));
            const size_t need = L + static_cast<size_t>(K);
            for (size_t m = L; m-- > static_cast<size_t>(kSeed) && c.shorter == 0;) {   // the longest shorter overlap that fits too
                const int bar = std::min(kMaxDiff, 1 + static_cast<int>(m) / kPerDiff);
                int diff = 0;
                for (size_t x = 0; x < m && diff <= bar; ++x) diff += t[t.size() - m + x] != h[x];
                if (diff <= bar) c.shorter = static_cast<int>(L - m);
            }
            if (c.sites.empty()) c.refused = "exact_overlap";
            else if (kv.second.size() > 1) c.refused = "offset_ambiguous";
            else if (partners[i].size() != 1 || partners[j].size() != 1) c.refused = "not_only_candidate";
            else if (c.ua == c.ub) c.refused = "same_unitig";
            else if (g.nodes[c.ua].seq.size() < need || g.nodes[c.ub].seq.size() < need) c.refused = "unitig_too_short";
            else if (lowComplexity(t.substr(t.size() - L))) c.refused = "low_complexity";
            out.push_back(std::move(c));
        }
    }

    // A near-identical copy elsewhere: any other placement in the graph of either tip's spelling
    // of the overlap, over at least kMinOverlap bases, within the bar an overlap of that length
    // has. Seeds of both spellings in both orientations, then the whole graph once.
    struct SeedAt { uint32_t cand = 0; uint8_t which = 0; uint32_t pos = 0; };   // which: bit 0 = tip B's spelling, bit 1 = reverse complement
    using Spelled = ValuesOf<uint32_t, SeedAt>;
    std::vector<Spelled::Item> spelled;
    std::vector<std::string> spell;   // 4 per candidate: A, B, rc(A), rc(B)
    spell.resize(out.size() * 4);
    for (uint32_t ci = 0; ci < out.size(); ++ci) {
        const Candidate& c = out[ci];
        if (c.refused[0]) continue;
        const size_t L = static_cast<size_t>(c.overlap);
        spell[ci * 4 + 0] = tailOf(g.nodes[c.ua], c.ea, L);
        spell[ci * 4 + 1] = reverseComplement(tailOf(g.nodes[c.ub], c.eb, L));
        spell[ci * 4 + 2] = reverseComplement(spell[ci * 4 + 0]);
        spell[ci * 4 + 3] = reverseComplement(spell[ci * 4 + 1]);
        for (uint8_t w = 0; w < 4; ++w) {
            const std::string& s = spell[ci * 4 + w];
            for (size_t p = 0; p + kSeed <= s.size(); ++p) {
                uint32_t code;
                if (seedCode(s, p, code)) spelled.push_back({code, {ci, w, static_cast<uint32_t>(p)}});
            }
        }
    }
    if (!spelled.empty()) {
        const Spelled oseeds(spelled, threads);
        std::vector<Spelled::Item>().swap(spelled);
        std::vector<std::atomic<uint8_t>> copied(out.size());
        for (auto& c : copied) c = 0;
        eachUnitig(g, threads, [&](uint32_t u) {
            const std::string& s = g.nodes[u].seq;
            std::set<std::tuple<uint32_t, uint8_t, long>> seen;
            for (size_t p = 0; p + kSeed <= s.size(); ++p) {
                uint32_t code;
                if (!seedCode(s, p, code)) continue;
                oseeds.each(code, [&](const SeedAt& sa) {
                    const Candidate& c = out[sa.cand];
                    if (copied[sa.cand]) return;
                    const long L = c.overlap;
                    const long s0 = static_cast<long>(p) - static_cast<long>(sa.pos);   // where the spelling starts on the unitig
                    // The two tips' own placements, whichever spelling is laid there.
                    const bool rcw = (sa.which & 2) != 0;
                    auto own = [&](uint32_t node, uint8_t end, bool tipB) {
                        if (u != node) return false;
                        const long len = static_cast<long>(g.nodes[node].seq.size());
                        // Tip A runs out of end ea: forward at the unitig's end when ea = 1, reverse-
                        // complemented at its start when ea = 0. Tip B runs IN: the other way round.
                        const bool forward = tipB ? end == 0 : end == 1;
                        return rcw == !forward && s0 == (end == 1 ? len - L : 0);
                    };
                    if (own(c.ua, c.ea, false) || own(c.ub, c.eb, true)) return;
                    if (!seen.insert(std::make_tuple(sa.cand, sa.which, s0)).second) return;
                    const std::string& o = spell[sa.cand * 4 + sa.which];
                    const long lo = std::max(0L, -s0), hi = std::min(L, static_cast<long>(s.size()) - s0);
                    if (hi - lo < kMinOverlap) return;
                    const int bar = allowedDiff(static_cast<int>(hi - lo));
                    int diff = 0;
                    for (long x = lo; x < hi && diff <= bar; ++x)
                        if (o[static_cast<size_t>(x)] != s[static_cast<size_t>(s0 + x)]) ++diff;
                    if (diff <= bar) copied[sa.cand] = 1;
                });
            }
        });
        for (size_t ci = 0; ci < out.size(); ++ci) if (copied[ci]) out[ci].refused = "copy_elsewhere";
    }
    ::steady::sort(out.begin(), out.end(), [](const Candidate& x, const Candidate& y) {
        if (x.ua != y.ua) return x.ua < y.ua;
        if (x.ea != y.ea) return x.ea < y.ea;
        if (x.ub != y.ub) return x.ub < y.ub;
        return x.eb < y.eb;
    });
    return out;
}

Stats run(UnitigGraph& g, const SequenceStore& reads, int threads, int mode, double alpha, int minControls, bool tips, bool arrays,
          std::set<uint64_t>* spent) {
    const char* const tag = tips ? "tips" : "tipov";
    const int last = tips ? static_cast<int>(env::integer("TESSERACT_LAST_JOINS", 0)) : 0;
    util::Timer timer;
    Stats st;
    st.mode = mode;
    st.k = g.k();
    const int K = g.k();
    if (threads <= 0) threads = 1;
    for (const Unitig& U : g.nodes) {
        if (U.deleted) continue;
        for (int e = 0; e < 2; ++e) if (U.ends[e].empty()) ++st.deadEnds;
    }
    auto summary = [&] {
        st.seconds = timer.elapsed();
        std::fprintf(stderr,
                     "[%s-summary] mode=%d K=%d deadends=%zu pairs=%zu eligible=%zu voters=%zu controls=%d error=%.5f "
                     "column_error=%.5f shape=%.2f reach=%d anchors=%zu anchors_shared=%zu spans=%zu span_lo=%d span_hi=%d chimera_upper=%.3g depth_sd=%.3f decided=%zu joined=%zu "
                     "bases_changed=%zu merged=%zu alpha=%.5f seconds=%.2f\n",
                     tag, st.mode, st.k, st.deadEnds, st.pairs, st.eligible, st.voters, st.controls, st.errorRate, st.columnError,
                     st.shape, st.reach, st.anchors, st.sharedAnchors, st.spans, st.spanLo, st.spanHi, st.chimera, st.depthSd, st.decided, st.joined,
                     st.basesChanged, st.merged, alpha, st.seconds);
    };
    if (mode == 0 || K < 2) return st;

    std::vector<Candidate> cands = findCandidates(g, 0, threads);
    std::vector<size_t> eligible;
    for (size_t i = 0; i < cands.size(); ++i) {
        const Candidate& c = cands[i];
        if (!c.sites.empty()) ++st.pairs;   // an exact overlap is another closer's case: logged, never eligible
        if (!c.refused[0]) { eligible.push_back(i); continue; }
        std::fprintf(stderr, "[%s] a=%u:%d b=%u:%d overlap=%d diff=%zu verdict=open reason=%s\n", tag, c.ua, c.ea, c.ub,
                     c.eb, c.overlap, c.sites.size(), c.refused);
    }
    st.eligible = eligible.size();
    if (eligible.empty() || reads.size() == 0) { summary(); return st; }

    // ---- layouts: the eligible junctions, then the control windows ------------------------------
    // The flank a layout carries on either side is the reach of a fragment: a mate that lies
    // wholly outside the overlap anchors its fragment there.
    const int W = std::max(kReach, static_cast<int>(reads.maxReadLength()));
    st.reach = W;
    int Lc = 0;
    for (size_t i : eligible) Lc = std::max(Lc, cands[i].overlap);
    std::vector<Layout> layouts;
    for (size_t i : eligible) {
        const Candidate& c = cands[i];
        const Unitig& A = g.nodes[c.ua];
        const Unitig& B = g.nodes[c.ub];
        const size_t L = static_cast<size_t>(c.overlap);
        const size_t la = std::min(static_cast<size_t>(W), A.seq.size() - L);
        const size_t rb = std::min(static_cast<size_t>(W), B.seq.size() - L);
        const std::string sa = tailOf(A, c.ea, L + la);
        const std::string sb = reverseComplement(tailOf(B, c.eb, L + rb));
        Layout lay;
        lay.seq = sa + sb.substr(L);
        lay.x0 = -static_cast<int>(la);
        lay.L = c.overlap;
        lay.sites = static_cast<int>(c.sites.size());
        for (int s = 0; s < lay.sites; ++s) {
            lay.siteX[s] = c.sites[static_cast<size_t>(s)];
            lay.baseA[s] = sa[la + static_cast<size_t>(c.sites[static_cast<size_t>(s)])];
            lay.baseB[s] = sb[static_cast<size_t>(c.sites[static_cast<size_t>(s)])];
        }
        layouts.push_back(std::move(lay));
    }
    const size_t nJunctions = layouts.size();
    {
        // Every unitig long enough, whatever its depth: the calibration follows the library, not
        // one replicon.
        const size_t len = static_cast<size_t>(2 * W + Lc);
        std::vector<uint8_t> ok(g.nodes.size(), 0);
        for (size_t u = 0; u < g.nodes.size(); ++u) ok[u] = !g.nodes[u].deleted && g.nodes[u].seq.size() >= len;
        // No two windows may share a word (it would anchor neither): as many as fit side by side.
        uint64_t places = 0;
        for (size_t u = 0; u < g.nodes.size(); ++u) if (ok[u]) places += g.nodes[u].seq.size() - len + 1;
        const size_t want = static_cast<size_t>(std::min<uint64_t>(kControlSlots, places / len));
        for (const auto& slot : tandem::controlSlots(g, ok, len, want)) {
            Layout lay;
            lay.seq = g.nodes[slot.first].seq.substr(slot.second, len);
            lay.x0 = -W;
            lay.L = Lc;
            lay.control = true;
            lay.node = slot.first;
            layouts.push_back(std::move(lay));
        }
    }
    const size_t nCal = layouts.size();   // [nJunctions, nCal) are the control windows
    RepeatContent content;
    if (tips) content = addDecoys(g, W, 2 * (K - 1), threads, layouts);   // the longest overlap the graph's words can hide

    // ---- anchors -------------------------------------------------------------------------------
    // Every word of a layout that covers no differing base. It is kept when the graph holds it as
    // often as the layout says: twice inside the overlap of a junction (once in each tip, the
    // case the dropout bridge drops), once anywhere else. A word that two layouts share, or one
    // layout at two places, anchors nothing; a control never costs a junction its word.
    std::vector<Anchor> anchors;
    std::vector<uint64_t> anchorKey;
    std::vector<uint8_t> expected, drop;
    std::vector<std::atomic<uint32_t>> graphCount;
    {
        size_t most = 0;
        for (const Layout& lay : layouts) most += lay.seq.size();
        NumberOf idx(most);
        for (uint32_t li = 0; li < layouts.size(); ++li) {
            const Layout& lay = layouts[li];
            forEachWord(lay.seq, [&](uint64_t canon, bool fwdCanon, size_t p) {
                const int x = lay.x0 + static_cast<int>(p);
                for (int s = 0; s < lay.sites; ++s)
                    if (lay.siteX[s] >= x && lay.siteX[s] < x + kA) return;
                const uint64_t key = lay.decoy ? canon | kDecoyKey : canon;
                uint32_t& id = idx[key];
                if (id != NumberOf::kNew) {
                    const bool mineControl = lay.control, theirsControl = layouts[anchors[id].layout].control;
                    if (mineControl && !theirsControl) return;
                    drop[id] = 1;
                    if (mineControl || !theirsControl) return;
                }
                Anchor an;
                an.layout = li;
                an.x = x;
                an.canonIsForward = fwdCanon;
                an.side = x + kA <= 0 ? 1 : (x >= lay.L ? 2 : 0);
                id = static_cast<uint32_t>(anchors.size());
                anchors.push_back(an);
                anchorKey.push_back(key);
                expected.push_back(!lay.control && x >= 0 && x + kA <= lay.L ? 2 : 1);
                drop.push_back(0);
            });
        }
        graphCount = std::vector<std::atomic<uint32_t>>(anchors.size());
        for (auto& c : graphCount) c.store(0, std::memory_order_relaxed);
        std::vector<std::pair<uint64_t, uint32_t>> items;
        items.reserve(anchors.size());
        for (uint32_t id = 0; id < anchors.size(); ++id) if (!drop[id]) items.push_back({anchorKey[id], id});
        WordMap all;
        all.build(items);
        eachUnitig(g, threads, [&](uint32_t u) {
            forEachWord(g.nodes[u].seq, [&](uint64_t canon, bool, size_t) {
                for (const uint64_t key : {canon, canon | kDecoyKey}) {
                    if (const uint32_t* id = all.find(key)) graphCount[*id].fetch_add(1, std::memory_order_relaxed);
                    if (!tips) break;
                }
            });
        });
    }
    WordMap table;
    std::vector<uint8_t> hasLeft(layouts.size(), 0), hasRight(layouts.size(), 0);
    {
        std::vector<std::pair<uint64_t, uint32_t>> items;
        for (uint32_t id = 0; id < anchors.size(); ++id) {
            if (drop[id] || graphCount[id] != expected[id]) continue;
            items.push_back({anchorKey[id], id});
            ++st.anchors;
            if (expected[id] == 2) ++st.sharedAnchors;
            if (anchors[id].side == 1) hasLeft[anchors[id].layout] = 1;
            if (anchors[id].side == 2) hasRight[anchors[id].layout] = 1;
        }
        table.build(items);
    }

    // ---- read scan -----------------------------------------------------------------------------
    // Through the corrector's mask, as the dropout bridge reads: the reads that cross a thin
    // stretch are the ones the corrector stopped on.
    // Every read an anchor places also goes into a pileup of its layout, whatever it shows there:
    // per column the reads that cover it and those that differ from the layout, per differing
    // position the reads for tip A's base, tip B's and another.
    std::vector<size_t> colOff(layouts.size() + 1, 0);
    for (size_t i = 0; i < layouts.size(); ++i) colOff[i + 1] = colOff[i] + layouts[i].seq.size();
    std::vector<std::atomic<uint32_t>> colCov(colOff.back()), colMis(colOff.back());   // one for all threads
    for (size_t i = 0; i < colCov.size(); ++i) { colCov[i].store(0, std::memory_order_relaxed); colMis[i].store(0, std::memory_order_relaxed); }
    std::vector<uint32_t> siteCount(nJunctions * kMaxDiff * 3, 0);
    struct Seen { uint32_t layout; uint64_t pairId; int32_t start, end; uint8_t strand; int8_t allele[kMaxDiff]; float err[kMaxDiff]; };   // one read on a junction
    std::vector<Seen> seen;
    std::vector<Placed> placed;
    std::vector<uint32_t> otherDistances(nJunctions, 0);
    std::vector<std::vector<SiteBase>> siteBases(tips ? nJunctions * kMaxDiff : 0);
    {
        const size_t pairedReads = reads.pairedReads();
        double graphBases = 1;
        for (const Unitig& U : g.nodes) if (!U.deleted) graphBases += static_cast<double>(U.seq.size());
        // TIPS: what a flank must win against any other place of either strand of the graph.
        const double bar = std::log(2.0 * graphBases / alpha);
        const double sureBar = sureErrorOf(reads);
        std::vector<std::vector<Placed>> local(static_cast<size_t>(threads));
        std::vector<std::vector<Seen>> localSeen(static_cast<size_t>(threads));
        std::vector<std::vector<uint32_t>> localOff(static_cast<size_t>(threads));
        auto worker = [&](int tid) {
            auto& outv = local[static_cast<size_t>(tid)];
            auto& seenT = localSeen[static_cast<size_t>(tid)];
            struct Hit { uint32_t layout; uint8_t strand; int32_t dx; int32_t x; };
            std::vector<Hit> hits;
            std::vector<double> odds;   // TIPS: per base, "this sequence" against "any sequence"
            auto& offT = localOff[static_cast<size_t>(tid)];
            offT.assign(nJunctions, 0);
            for (size_t r = static_cast<size_t>(tid); r < reads.size(); r += static_cast<size_t>(threads)) {
                const int32_t len = static_cast<int32_t>(reads.length(r));
                if (len < kA) continue;
                hits.clear();
                uint64_t fwd = 0, rev = 0;
                for (int32_t p = 0; p < len; ++p) {
                    const int c = reads.rawBaseAt(r, static_cast<uint32_t>(p));
                    fwd = ((fwd << 2) | static_cast<uint64_t>(c)) & kAMask;
                    rev = (rev >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kA - 1)));
                    if (p + 1 < kA) continue;
                    const bool fwdCanon = fwd < rev;
                    const int32_t start = p + 1 - kA;
                    for (const uint64_t kind : {uint64_t{0}, kDecoyKey}) {
                        const uint32_t* id = table.find((fwdCanon ? fwd : rev) | kind);
                        if (id) {
                            const Anchor& an = anchors[*id];
                            // strand 0: the read runs along the layout; 1: its reverse complement does.
                            if (fwdCanon == an.canonIsForward) hits.push_back({an.layout, 0, an.x - start, an.x});
                            else hits.push_back({an.layout, 1, an.x - (len - kA - start), an.x});
                        }
                        if (!tips) break;
                    }
                }
                if (hits.empty()) continue;
                ::steady::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
                    if (a.layout != b.layout) return a.layout < b.layout;
                    if (a.strand != b.strand) return a.strand < b.strand;
                    return a.dx < b.dx;
                });
                for (size_t lo = 0; lo < hits.size();) {
                    size_t hi = lo;
                    while (hi < hits.size() && hits[hi].layout == hits[lo].layout) ++hi;
                    // One layout: every anchor must put the read on the same diagonal.
                    bool one = true;
                    int32_t firstAnchor = INT32_MAX, lastAnchor = INT32_MIN;
                    for (size_t x = lo; x < hi; ++x) {
                        if (hits[x].strand != hits[lo].strand || hits[x].dx != hits[lo].dx) one = false;
                        firstAnchor = std::min(firstAnchor, hits[x].x);
                        lastAnchor = std::max(lastAnchor, hits[x].x);
                    }
                    const Hit h = hits[lo];
                    const size_t from = lo;
                    lo = hi;
                    if (!one) {
                        // TIPS: a read that holds both flanks at another distance: another copy number.
                        if (tips && h.layout < nJunctions && otherDistance(&hits[0] + from, &hits[0] + hi, layouts[h.layout].L)) ++offT[h.layout];
                        continue;
                    }
                    const Layout& lay = layouts[h.layout];
                    Placed pl;
                    pl.layout = h.layout;
                    pl.read = static_cast<uint32_t>(r);
                    pl.pairId = r < pairedReads ? static_cast<uint64_t>(r >> 1)
                                                : static_cast<uint64_t>(pairedReads / 2 + (r - pairedReads));
                    pl.strand = h.strand;
                    pl.start = h.dx;
                    pl.end = h.dx + len;
                    pl.firstAnchor = firstAnchor;
                    pl.lastAnchor = lastAnchor;
                    int mm = 0, mmAll = 0;
                    float siteErr[kMaxDiff] = {0, 0, 0};
                    if (tips) odds.clear();
                    const int32_t first = std::max<int32_t>(h.dx, lay.x0);
                    const int32_t last = std::min<int32_t>(h.dx + len, lay.x0 + static_cast<int32_t>(lay.seq.size()));
                    for (int32_t x = first; x < last; ++x) {
                        const int32_t q = x - h.dx;
                        const uint32_t at = static_cast<uint32_t>(h.strand == 0 ? q : len - 1 - q);
                        const int native = tips ? sequencedBase(reads, r, at) : reads.rawBaseAt(r, at);
                        const int code = h.strand == 0 ? native : 3 - native;
                        const double err = tips ? sequencedError(reads, r, at) : 0.0;
                        const char base = codeBase(code);
                        const int s = lay.siteAt(x);
                        if (tips) odds.push_back((s >= 0 ? base == lay.baseA[s] || base == lay.baseB[s] : base == lay.seq[static_cast<size_t>(x - lay.x0)])
                                                     ? std::log((1.0 - err) / 0.25) : std::log(err / 0.75));
                        if (s >= 0) {
                            siteErr[s] = static_cast<float>(err);
                            pl.allele[s] = base == lay.baseA[s] ? 0 : (base == lay.baseB[s] ? 1 : 2);
                            continue;
                        }
                        const bool differs = base != lay.seq[static_cast<size_t>(x - lay.x0)];
                        const size_t col = colOff[h.layout] + static_cast<size_t>(x - lay.x0);
                        // TIPS: a base the sequencer itself doubts is no sign of a second version.
                        const bool sure = !tips || err <= sureBar;
                        if (sure) colCov[col].fetch_add(1, std::memory_order_relaxed);
                        if (differs && sure) colMis[col].fetch_add(1, std::memory_order_relaxed);
                        if (differs) ++mmAll;
                        if (x >= -kA && x < lay.L + kA && differs) ++mm;
                        if (x >= 0 && x < lay.L) {
                            if (pl.obs < 0xffff) ++pl.obs;
                            if (differs && pl.mis < 0xffff) ++pl.mis;
                        }
                    }
                    if (pl.layout < nJunctions) {
                        Seen sn;
                        sn.layout = pl.layout;
                        sn.pairId = pl.pairId;
                        sn.start = pl.start;
                        sn.end = pl.end;
                        sn.strand = pl.strand;
                        for (int s = 0; s < kMaxDiff; ++s) { sn.allele[s] = pl.allele[s]; sn.err[s] = siteErr[s]; }
                        seenT.push_back(sn);
                    }
                    if (tips) {
                        reachByOdds(odds, first, bar, pl);
                        outv.push_back(pl);
                        continue;
                    }
                    if (mm > kMaxReadMismatch) continue;
                    // A read links to a flank only when it agrees with the layout over all of its
                    // placed length within the same bar: a read of another copy that shares the
                    // first bases of a flank and then leaves it reaches no flank.
                    if (mmAll > kMaxReadMismatch) { pl.firstAnchor = INT32_MAX; pl.lastAnchor = INT32_MIN; }
                    outv.push_back(pl);
                }
            }
        };
        WorkerPool pool;
        pool.reserve(static_cast<size_t>(threads));
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
        for (auto& th : pool) th.join();
        for (auto& v : local) { placed.insert(placed.end(), v.begin(), v.end()); std::vector<Placed>().swap(v); }
        for (size_t t = 0; t < static_cast<size_t>(threads); ++t) {
            seen.insert(seen.end(), localSeen[t].begin(), localSeen[t].end());
            if (tips) for (size_t i = 0; i < nJunctions; ++i) otherDistances[i] += localOff[t][i];
        }
    }
    // Deterministic whatever the thread count.
    ::steady::sort(placed.begin(), placed.end(), [](const Placed& a, const Placed& b) {
        if (a.layout != b.layout) return a.layout < b.layout;
        if (a.pairId != b.pairId) return a.pairId < b.pairId;
        return a.read < b.read;
    });

    // One molecule copied comes back with R1 and R2 swapped as often as not: a pair is known by its two
    // outer ends alone. A single read keeps its strand, which says at which end the molecule begins. Two
    // reads of one strand on one layout are no such pair.
    const bool byEnds = tips || arrays;
    auto moleculeStrand = [&](uint8_t strand, size_t mates) { return byEnds && mates == 2 ? uint8_t{2} : strand; };

    // The pileup of a differing position counts fragments, not reads: two mates that both cover
    // it are one molecule read twice (one count where they agree, none where they do not), and
    // fragments with the same two ends and strand are one molecule copied (as for the votes).
    ::steady::sort(seen.begin(), seen.end(), [](const Seen& a, const Seen& b) {
        if (a.layout != b.layout) return a.layout < b.layout;
        if (a.pairId != b.pairId) return a.pairId < b.pairId;
        return std::tie(a.strand, a.start) < std::tie(b.strand, b.start);
    });
    std::set<std::tuple<uint32_t, int32_t, int32_t, uint8_t, size_t>> copies;
    for (size_t a = 0; a < seen.size();) {
        size_t b = a;
        int32_t from = seen[a].start, to = seen[a].end;
        while (b < seen.size() && seen[b].layout == seen[a].layout && seen[b].pairId == seen[a].pairId) {
            from = std::min(from, seen[b].start);
            to = std::max(to, seen[b].end);
            ++b;
        }
        if (!copies.insert(std::make_tuple(seen[a].layout, from, to, moleculeStrand(seen[a].strand, b - a), b - a)).second) { a = b; continue; }
        for (int s = 0; s < kMaxDiff; ++s) {
            int shown = -1;
            bool agree = true;
            size_t surest = a;
            for (size_t x = a; x < b; ++x) {
                if (seen[x].allele[s] < 0) continue;
                if (shown < 0 || seen[x].err[s] < seen[surest].err[s]) surest = x;
                if (shown >= 0 && shown != seen[x].allele[s]) agree = false;
                shown = seen[x].allele[s];
            }
            if (tips && shown >= 0 && agree && seen[a].layout < nJunctions)
                siteBases[static_cast<size_t>(seen[a].layout) * kMaxDiff + static_cast<size_t>(s)].push_back(
                    {static_cast<int8_t>(shown), seen[surest].strand, seen[surest].err[s], seen[a].pairId});
            if (shown >= 0 && agree && seen[a].layout < nJunctions)
                ++siteCount[(static_cast<size_t>(seen[a].layout) * kMaxDiff + static_cast<size_t>(s)) * 3 + static_cast<size_t>(shown)];
        }
        a = b;
    }

    // ---- fragments that reach unique sequence beside the overlap --------------------------------
    struct Frag { uint32_t layout; size_t first; uint8_t n; int32_t from, to, insert, firstAnchor, lastAnchor; };   // insert: two mates only
    // The flanks a fragment reaches when the overlap has L bases: 1 = tip A's, 2 = tip B's, 3 = both.
    auto linkOf = [](const Frag& f, int L) {
        return static_cast<uint8_t>((f.firstAnchor != INT32_MAX && f.firstAnchor + kA <= 0 ? 1 : 0) | (f.lastAnchor != INT32_MIN && f.lastAnchor >= L ? 2 : 0));
    };
    std::vector<Frag> frags;
    std::vector<int32_t> spans;
    for (size_t a = 0; a < placed.size();) {
        size_t b = a;
        while (b < placed.size() && placed[b].layout == placed[a].layout && placed[b].pairId == placed[a].pairId) ++b;
        const size_t first = a, n = b - a;
        a = b;
        if (n > 2) continue;
        // Two mates of one fragment lie on opposite strands.
        if (n == 2 && placed[first].strand == placed[first + 1].strand) continue;
        Frag f{placed[first].layout, first, static_cast<uint8_t>(n), placed[first].start, placed[first].end, 0, INT32_MAX, INT32_MIN};
        for (size_t x = first; x < first + n; ++x) {
            f.from = std::min(f.from, placed[x].start);
            f.to = std::max(f.to, placed[x].end);
            f.firstAnchor = std::min(f.firstAnchor, placed[x].firstAnchor);
            f.lastAnchor = std::max(f.lastAnchor, placed[x].lastAnchor);
        }
        if (n == 2) {
            const Placed& fw = placed[first].strand == 0 ? placed[first] : placed[first + 1];
            const Placed& rv = placed[first].strand == 0 ? placed[first + 1] : placed[first];
            f.insert = rv.end - fw.start;
            // Every pair that starts on the first half of a control window: whatever its length up to
            // the reach of a layout, the window holds it whole.
            if (layouts[f.layout].control && f.insert > 0 && fw.start >= -W && fw.start <= layouts[f.layout].L / 2) spans.push_back(f.insert);
        }
        frags.push_back(f);
    }
    // The library's own fragment lengths, on the control windows: a pair of mates whose span the
    // library shows less often than kFitP on either side is not one fragment of this locus (a
    // chimera, a mate of another copy). Fewer than kMinControls spans: every span is taken.
    int spanMedian = 0;
    {
        ::steady::sort(spans.begin(), spans.end());
        st.spans = spans.size();
        if (spans.size() >= static_cast<size_t>(kMinControls)) {
            const size_t cut = static_cast<size_t>(std::floor(kFitP * static_cast<double>(spans.size())));
            st.spanLo = spans[cut];
            st.spanHi = spans[spans.size() - 1 - cut];
            spanMedian = spans[spans.size() / 2];
        }
    }
    auto offSpan = [&](const Frag& f) { return f.n == 2 && st.spanHi > 0 && (f.insert < st.spanLo || f.insert > st.spanHi); };
    // S and U of a fragment for an overlap of L bases: 1 = it reaches both flanks; -1 = a read of it
    // lies in one flank, faces the other and is near enough for a mate at the median length to reach
    // it, and the fragment does not; 0 = it says nothing.
    const size_t pairedTotal = reads.pairedReads();
    auto reachOf = [&](const Frag& f, int L) {
        if (linkOf(f, L) == 3) return 1;
        if (spanMedian <= 0) return 0;
        for (size_t x = f.first; x < f.first + f.n; ++x) {
            const Placed& p = placed[x];
            if (p.read >= pairedTotal || p.firstAnchor == INT32_MAX) continue;
            if (p.strand == 0 && p.firstAnchor + kA <= 0 && p.start + spanMedian >= L + kA) return -1;
            if (p.strand == 1 && p.lastAnchor >= L && p.end - spanMedian <= -kA) return -1;
        }
        return 0;
    };

    // ---- votes ---------------------------------------------------------------------------------
    struct Tally {
        std::vector<Vote> votes;                            // junctions: fragments that reach a flank and show a differing position
        std::map<std::string, int> spelled;                 // what they show, by the flank they reach, for the log
        int both[kMaxDiff] = {0, 0, 0}, discord[kMaxDiff] = {0, 0, 0};
        size_t spanning = 0;                                // fragments that reach both flanks
        uint64_t obs = 0, mis = 0;                          // controls: bases and mismatches of those inside the stretch
        size_t oneSided = 0;                                // fragments that should reach both and reach one
        size_t offSpan = 0;
        size_t fragments = 0, leaving = 0, direct = 0;      // TIPS: all fragments, those that leave the layout, single reads flank to flank
        std::vector<int32_t> inserts;                       // TIPS: lengths of the pairs that reach both flanks and hold no such read
        std::set<std::tuple<int32_t, int32_t, uint8_t>> footprints;   // identical fragments count once
    };
    std::vector<Tally> tally(layouts.size());
    // A fragment that supports another join (`spent`) is no evidence at a second one.
    auto isSpent = [&](const Frag& f) { return spent && f.layout < nJunctions && linkOf(f, layouts[f.layout].L) == 3 && spent->count(placed[f.first].pairId) != 0; };
    auto count = [&](const Frag& f) {
        const Layout& lay = layouts[f.layout];
        Tally& t = tally[f.layout];
        const uint8_t link = linkOf(f, lay.L);
        if (offSpan(f)) { t.offSpan += link != 0; return; }
        if (!t.footprints.insert(std::make_tuple(f.from, f.to, moleculeStrand(placed[f.first].strand, f.n))).second) return;
        if (reachOf(f, lay.L) < 0) ++t.oneSided;
        if (tips || arrays) {
            ++t.fragments;
            bool out = false, through = false;
            for (size_t x = f.first; x < f.first + f.n; ++x) {
                const Placed& p = placed[x];
                out = out || p.leaves != 0;
                through = through || (p.firstAnchor != INT32_MAX && p.lastAnchor != INT32_MIN && p.firstAnchor + kA <= 0 && p.lastAnchor >= lay.L);
            }
            t.leaving += out;
            t.direct += through;
            if (link == 3 && !through && f.n == 2) t.inserts.push_back(f.insert);
        }
        if (link == 0) return;
        if (link == 3) {
            ++t.spanning;
            for (size_t x = f.first; x < f.first + f.n; ++x) { t.obs += placed[x].obs; t.mis += placed[x].mis; }
        }
        if (lay.sites == 0) return;
        Vote v;
        v.link = link;
        std::string shown(link == 1 ? "L:" : link == 2 ? "R:" : "S:");
        bool any = false;
        for (int s = 0; s < lay.sites; ++s) {
            int8_t x0 = placed[f.first].allele[s], x1 = f.n == 2 ? placed[f.first + 1].allele[s] : int8_t{-1};
            if (x0 >= 0 && x1 >= 0) {
                ++t.both[s];
                if (x0 != x1) { ++t.discord[s]; x0 = -1; }
            } else if (x0 < 0) x0 = x1;
            v.at[s] = x0;
            any = any || x0 >= 0;
            shown += x0 < 0 ? '.' : (x0 == 0 ? 'A' : (x0 == 1 ? 'B' : 'o'));
        }
        if (!any) return;   // it covers no differing position: nothing to say
        t.votes.push_back(v);
        ++t.spelled[shown];
    };
    std::vector<size_t> firstFrag(nJunctions + 1, 0);   // the fragments are sorted by layout
    for (const Frag& f : frags) if (f.layout < nJunctions) ++firstFrag[f.layout + 1];
    for (size_t n = 0; n < nJunctions; ++n) firstFrag[n + 1] += firstFrag[n];
    // One junction again, without the fragments spent by now. A copy of a spent fragment is spent.
    auto recount = [&](size_t n) {
        size_t dropped = 0;
        for (size_t x = firstFrag[n]; x < firstFrag[n + 1]; ++x) dropped += isSpent(frags[x]);
        if (dropped == 0) return dropped;
        tally[n] = Tally();
        for (size_t x = firstFrag[n]; x < firstFrag[n + 1]; ++x)
            if (isSpent(frags[x])) tally[n].footprints.insert(std::make_tuple(frags[x].from, frags[x].to, moleculeStrand(placed[frags[x].first].strand, frags[x].n)));
        for (size_t x = firstFrag[n]; x < firstFrag[n + 1]; ++x) if (!isSpent(frags[x])) count(frags[x]);
        return dropped;
    };
    auto spend = [&](size_t n) {   // the fragments that reach both flanks of a join
        if (!spent || mode != 1) return;
        for (size_t x = firstFrag[n]; x < firstFrag[n + 1]; ++x)
            if (linkOf(frags[x], layouts[n].L) == 3 && !offSpan(frags[x])) spent->insert(placed[frags[x].first].pairId);
    };
    for (const Frag& f : frags) count(f);

    // ---- library calibration -------------------------------------------------------------------
    {
        uint64_t obs = 0, mis = 0;
        std::vector<double> count, depth;
        for (size_t li = nJunctions; li < nCal; ++li) {
            if (!hasLeft[li] || !hasRight[li]) continue;   // no voter is possible here
            const double cov = g.nodes[layouts[li].node].coverage;
            if (!(cov > 0)) continue;
            count.push_back(static_cast<double>(tally[li].spanning));
            depth.push_back(cov);
            obs += tally[li].obs;
            mis += tally[li].mis;
        }
        st.controls = static_cast<int>(count.size());
        st.errorRate = obs > 0 ? (static_cast<double>(mis) + 0.5) / (static_cast<double>(obs) + 1.0) : 0.0;
        // Fragments across a window (both flanks reached) against what the window's own unitig
        // depth predicts: NB(mean rho * depth, shape). rho pooled, shape by moments.
        double sumV = 0, sumD = 0;
        for (size_t i = 0; i < count.size(); ++i) { sumV += count[i]; sumD += depth[i]; }
        st.shape = kMaxShape;
        if (sumV > 0 && sumD > 0) {
            const double rho = sumV / sumD;
            double ss = 0, sm = 0, sm2 = 0;
            for (size_t i = 0; i < count.size(); ++i) {
                const double mu = rho * depth[i];
                ss += (count[i] - mu) * (count[i] - mu);
                sm += mu;
                sm2 += mu * mu;
            }
            if (ss > sm && sm2 > 0) st.shape = sm2 / (ss - sm);
            st.shape = std::min(kMaxShape, std::max(kMinShape, st.shape));
        } else {
            st.controls = 0;   // no control window is crossed by a fragment: nothing was calibrated
        }
    }
    // Chimeric pairs: mates on control windows of two different unitigs, over the pairs seen on any
    // window and the share of the graph the windows cover (a mate elsewhere is not seen).
    {
        struct On { uint64_t pairId; uint32_t node, layout; };
        std::vector<On> on;
        std::vector<double> held(layouts.size(), 0);
        for (const Placed& p : placed) {
            if (p.layout < nJunctions || p.layout >= nCal) continue;
            held[p.layout] += 1;
            if (p.read < pairedTotal) on.push_back({p.pairId, layouts[p.layout].node, p.layout});
        }
        ::steady::sort(on.begin(), on.end(), [](const On& a, const On& b) { return std::tie(a.pairId, a.layout) < std::tie(b.pairId, b.layout); });
        double pairs = 0, apart = 0, windows = 0, bases = 0;
        for (size_t a = 0; a < on.size();) {
            size_t b = a;
            bool two = false;
            while (b < on.size() && on[b].pairId == on[a].pairId) { two = two || on[b].node != on[a].node; ++b; }
            pairs += 1;
            apart += two;
            a = b;
        }
        for (size_t li = nJunctions; li < nCal; ++li) windows += static_cast<double>(layouts[li].seq.size());
        for (const Unitig& U : g.nodes) if (!U.deleted) bases += static_cast<double>(U.seq.size());
        if (pairs > 0 && windows > 0 && bases > 0)
            st.chimera = std::min(1.0, dsingle::poissonUpper(apart) / (pairs * std::min(1.0, windows / bases)));
        // Depth spread between neighbouring windows of one unitig, the counting error taken out.
        std::vector<double> dev;
        double sampling = 0;
        for (size_t li = nJunctions; li + 1 < nCal; ++li) {
            if (layouts[li].node != layouts[li + 1].node) continue;
            dev.push_back(std::fabs(std::log((held[li] + 0.5) / (held[li + 1] + 0.5))));
            sampling += 1.0 / (held[li] + 0.5) + 1.0 / (held[li + 1] + 0.5);
            ++li;   // disjoint pairs
        }
        if (dev.size() >= static_cast<size_t>(kMinControls)) {
            ::steady::sort(dev.begin(), dev.end());
            const double sd = 1.4826 * dev[dev.size() / 2];
            st.depthSd = std::sqrt(std::max(0.0, (sd * sd - sampling / static_cast<double>(dev.size())) / 2.0));
        }
    }
    // S / (S + U) at the control windows for an overlap of L bases, and its spread between windows.
    auto spanCalibration = [&](int L, double& share, double& conc) {
        share = conc = 0;
        std::vector<double> s(layouts.size(), 0), u(layouts.size(), 0);
        std::set<std::tuple<uint32_t, int32_t, int32_t, uint8_t>> once;
        for (const Frag& f : frags) {
            if (f.layout < nJunctions || f.layout >= nCal || offSpan(f)) continue;
            const int what = reachOf(f, L);
            if (what == 0 || !once.insert(std::make_tuple(f.layout, f.from, f.to, moleculeStrand(placed[f.first].strand, f.n))).second) continue;
            (what > 0 ? s : u)[f.layout] += 1;
        }
        double S = 0, N = 0;
        size_t windows = 0;
        for (size_t li = nJunctions; li < nCal; ++li) {
            if (!hasLeft[li] || !hasRight[li]) continue;
            S += s[li];
            N += s[li] + u[li];
            windows += s[li] + u[li] > 0;
        }
        if (windows < static_cast<size_t>(minControls) || !(S > 0)) return;   // too few windows with a fragment that crosses or should: nothing is calibrated
        share = S / N;
        // Variance of S over what a binomial gives: sum (s - nq)^2 = q(1-q) sum n (1 + (n-1) rho).
        double ss = 0, base = 0, extra = 0;
        for (size_t li = nJunctions; li < nCal; ++li) {
            if (!hasLeft[li] || !hasRight[li]) continue;
            const double n = s[li] + u[li];
            ss += (s[li] - n * share) * (s[li] - n * share);
            base += n * share * (1 - share);
            extra += n * (n - 1) * share * (1 - share);
        }
        const double rho = extra > 0 ? std::min(0.5, std::max(1e-3, (ss - base) / extra)) : 0.5;
        conc = 1.0 / rho - 1.0;
    };
    // A second version of the sequence inside a layout: a column where the reads that differ from
    // the layout are better explained, by the odds the decision itself asks (1 / alpha), by a
    // second copy of common abundance (its share Beta(shape, shape)) than by the library's errors
    // (the mismatch rate of all placed reads on the control windows). At least two reads: one
    // read is never a version. The count on a junction is set against the control windows'.
    std::vector<int> variants(layouts.size(), 0);
    std::vector<int> controlVariants;
    {
        uint64_t n = 0, m = 0;
        for (size_t li = nJunctions; li < nCal; ++li)
            for (size_t i = colOff[li]; i < colOff[li + 1]; ++i) { n += colCov[i]; m += colMis[i]; }
        st.columnError = n > 0 ? (static_cast<double>(m) + 0.5) / (static_cast<double>(n) + 1.0) : 0.0;
        const double eps = std::min(0.5, std::max(st.columnError, 1e-6));
        const double r = st.shape, bar = std::log(1.0 / alpha);
        const double lb0 = std::lgamma(r) + std::lgamma(r) - std::lgamma(2 * r);
        for (size_t li = 0; li < nCal; ++li) {
            for (size_t i = colOff[li]; i < colOff[li + 1]; ++i) {
                const double mis = colMis[i], cov = colCov[i];
                if (mis < 2) continue;
                const double second = std::lgamma(mis + r) + std::lgamma(cov - mis + r) - std::lgamma(cov + 2 * r) - lb0;
                const double errors = mis * std::log(eps) + (cov - mis) * std::log1p(-eps);
                if (second - errors >= bar) ++variants[li];
            }
            if (li >= nJunctions && hasLeft[li] && hasRight[li] && g.nodes[layouts[li].node].coverage > 0)
                controlVariants.push_back(variants[li]);
        }
    }

    // ---- decisions -----------------------------------------------------------------------------
    // TIPS, the negative controls: at the decoys every fragment that reaches both flanks is false.
    double leavingRate = 1.0, priorApart = 1.0, priorTandem = 1.0;
    Breaks breaks;                                              // LAST_JOINS
    std::vector<std::pair<double, double>> falseLinks, trueLinks;   // decoys and control windows: fragments across, odds of two places by the reads alone
    std::vector<Decoy> decoys;
    if (tips) {
        std::vector<size_t> decoyOf;
        double decoyS = 0, decoyU = 0;
        size_t decoyJoin = 0, windows = 0, windowJoin = 0, all = 0, left = 0;
        for (size_t li = nJunctions; li < nCal; ++li) { all += tally[li].fragments; left += tally[li].leaving; }
        for (size_t li = nCal; li < layouts.size(); ++li) {
            if (!hasLeft[li] || !hasRight[li] || tally[li].spanning + tally[li].oneSided == 0) continue;
            decoys.push_back({static_cast<double>(tally[li].spanning), static_cast<double>(tally[li].oneSided)});
            decoyOf.push_back(li);
            decoyS += decoys.back().across;
            decoyU += decoys.back().stop;
        }
        leavingRate = all > 0 ? std::min(1.0, dsingle::poissonUpper(static_cast<double>(left)) / static_cast<double>(all)) : 1.0;
        // Prior odds. Pairs of tips that short repeats would give: the dead ends that lie in one (the
        // panel's share as an upper bound, or the graph's own repeat share where that is more), each
        // taken to meet the end of its other copy. Tandems: the panel's share as an upper bound, or the
        // graph's arrays times the chance that a given place is one where reads are thin.
        const double pairsSeen = static_cast<double>(nJunctions), ends = static_cast<double>(st.deadEnds);
        double graphBases = 1;
        for (const Unitig& U : g.nodes) if (!U.deleted) graphBases += static_cast<double>(U.seq.size());
        const double falsePairs = 0.5 * ends * std::max(dsingle::poissonUpper(dsingle::kRepeatShort) / dsingle::kPriorEnds, content.share);
        priorApart = pairsSeen > 2.0 * falsePairs ? falsePairs / (pairsSeen - falsePairs) : 1.0;
        const double thin = std::min(1.0, 0.5 * ends * 2.0 * K / graphBases);
        priorTandem = std::min(1.0, std::max(dsingle::poissonUpper(kTandemPlaces) / kPlaces,
                                             dsingle::poissonUpper(static_cast<double>(content.tandems)) * thin / std::max(1.0, pairsSeen)));
        if (last != 0) {
            const TipCopies tc = copiedTips(g, threads);
            breaks = {ends, static_cast<double>(tc.whole), static_cast<double>(tc.broken), static_cast<double>(content.tandems), thin};
        }
        // What the linkage test says of the decoys (each judged by the others) and of the control windows.
        double share = 0, conc = 0;
        for (size_t d = 0; d < decoys.size(); ++d) {
            const Layout& lay = layouts[decoyOf[d]];
            std::vector<Decoy> others = decoys;
            others.erase(others.begin() + static_cast<long>(d));
            spanCalibration(lay.L, share, conc);
            const double odds = apartOdds(decoys[d].across, decoys[d].stop, share, others) * priorApart;
            const bool pass = decoys[d].across >= kMinSpanning && odds <= alpha;
            decoyJoin += pass;
            falseLinks.push_back({decoys[d].across, odds / priorApart});
            if (decoys[d].across < 1) continue;
            const size_t at = static_cast<size_t>(-lay.x0);
            std::fprintf(stderr, "[tips-decoy] linked=%d overlap=%d sites=%d spanning=%.0f one_sided=%.0f direct=%zu odds=%.3g junction=%s|%s|%s\n", pass ? 1 : 0, lay.L, lay.sites,
                         decoys[d].across, decoys[d].stop, tally[decoyOf[d]].direct, odds, lay.seq.substr(at - 60, 60).c_str(), lay.seq.substr(at, static_cast<size_t>(lay.L)).c_str(),
                         lay.seq.substr(at + static_cast<size_t>(lay.L), 60).c_str());
        }
        spanCalibration(Lc, share, conc);
        for (size_t li = nJunctions; li < nCal; ++li) {
            const double S = static_cast<double>(tally[li].spanning), U = static_cast<double>(tally[li].oneSided);
            if (!hasLeft[li] || !hasRight[li] || S + U < 1) continue;
            ++windows;
            const double odds = apartOdds(S, U, share, decoys);
            windowJoin += S >= kMinSpanning && odds * priorApart <= alpha;
            trueLinks.push_back({S, odds});
        }
        std::fprintf(stderr, "[tips-control] decoys=%zu spanning=%.0f one_sided=%.0f linked=%zu library_chimera=%.3g windows=%zu windows_linked=%zu leaving_upper=%.3g "
                     "repeat_share=%.4f tandem_arrays=%zu prior_apart=%.3g prior_tandem=%.3g qualities=%d\n",
                     decoys.size(), decoyS, decoyU, decoyJoin, st.chimera, windows, windowJoin, leavingRate, content.share, content.tandems, priorApart, priorTandem, reads.hasSequencedQualities() ? 1 : 0);
    }
    struct Decided { size_t cand; int best; int weak = 0; std::vector<uint8_t> unseen = {}; };   // unseen: overlap bases no sure read shows
    std::vector<Decided> joins;
    // LAST_JOINS goes over the pairs three times: what the reads of each say (for the priors of the others), the
    // decisions of TIPS exactly as without it, and then its own on what TIPS left open.
    enum Round { kLook, kTips, kLast };
    std::vector<PairSeen> pairs(last != 0 ? nJunctions : 0);
    std::vector<LastPrior> priors(pairs.size());
    std::vector<const char*> tipsReason(pairs.size(), "");
    std::vector<uint8_t> tipsJoined(pairs.size(), 0);
    for (size_t at = last != 0 ? 0 : nJunctions; at < (last != 0 ? 3 : 2) * nJunctions; ++at) {
        const size_t n = at % nJunctions;
        const Round round = static_cast<Round>(at / nJunctions);
        const Candidate& c = cands[eligible[n]];
        if (round == kLast && tipsJoined[n]) {
            std::fprintf(stderr, "[last-joins] a=%u:%d b=%u:%d tips=join last=- adds=0\n", c.ua, c.ea, c.ub, c.eb);
            continue;
        }
        const size_t dropped = recount(n);
        if (dropped > 0 && round == kTips) std::fprintf(stderr, "[%s-spent] a=%u:%d b=%u:%d fragments=%zu\n", tag, c.ua, c.ea, c.ub, c.eb, dropped);
        const Tally& t = tally[n];
        Evidence e;
        e.sites = static_cast<int>(c.sites.size());
        e.votes = t.votes;
        // Every read placed on a differing position, whatever else it shows: the bases are chosen
        // by these (the reads that built the wrong tip are among them, and so are the rest).
        std::string pile;
        for (int s = 0; s < e.sites; ++s) {
            const uint32_t* a = &siteCount[(n * kMaxDiff + static_cast<size_t>(s)) * 3];
            for (int x = 0; x < 3; ++x) e.pile[s][x] = a[x];
            char buf[64];
            std::snprintf(buf, sizeof buf, "%s%u/%u/%u", s ? "," : "", a[0], a[1], a[2]);
            pile += buf;
        }
        {
            size_t atLeast = 0;
            for (int x : controlVariants) if (x >= variants[n]) ++atLeast;
            // The plain share of the control windows: a junction with more variant columns than
            // every control window is refused however few windows there are (refusing is the safe side).
            e.flankP = variants[n] == 0 ? 1.0
                     : controlVariants.empty() ? 0.0
                     : static_cast<double>(atLeast) / static_cast<double>(controlVariants.size());
        }
        e.covA = g.nodes[c.ua].coverage;
        e.covB = g.nodes[c.ub].coverage;
        e.errorRate = st.errorRate;
        e.shape = st.shape;
        e.controls = st.controls;
        e.lenA = static_cast<double>(g.nodes[c.ua].seq.size());
        e.lenB = static_cast<double>(g.nodes[c.ub].seq.size());
        const double perRead = std::max(1.0, static_cast<double>(reads.maxReadLength()) - K + 1.0);
        e.fragsA = e.covA * std::max(1.0, e.lenA - K + 1.0) / perRead;
        e.fragsB = e.covB * std::max(1.0, e.lenB - K + 1.0) / perRead;
        e.spanning = static_cast<int>(t.spanning);
        e.oneSided = static_cast<int>(t.oneSided);
        spanCalibration(c.overlap, e.spanShare, e.spanConc);
        e.chimera = st.chimera;
        e.depthSd = st.depthSd;
        e.depthBases = static_cast<double>(2 * W + Lc);
        if (tips) {
            TipsEvidence te;
            te.base = e;
            te.direct = static_cast<int>(t.direct);
            te.otherDistance = static_cast<int>(otherDistances[n]);
            te.fragments = static_cast<int>(t.fragments);
            te.leaving = static_cast<int>(t.leaving);
            te.leavingRate = leavingRate;
            te.decoys = decoys;
            te.priorApart = priorApart;
            te.priorTandem = priorTandem;
            te.shorter = c.shorter;
            te.sureError = sureErrorOf(reads);
            te.longerOdds = longerOdds(spans, t.inserts, c.shorter > 0 ? c.shorter : c.overlap);
            for (int s = 0; s < e.sites; ++s) te.site[s] = siteBases[n * kMaxDiff + static_cast<size_t>(s)];
            if (round == kLook) {
                const TipsVerdict w = decideLast(te, {1.0, 1.0}, alpha, minControls);
                pairs[n] = {w.pApart, te.otherDistance > 0 ? 0 : e.spanning, w.calibrated};
                if (n + 1 < nJunctions) continue;
                double lowest = 1.0, highest = 0.0;
                for (size_t i = 0; i < nJunctions; ++i) {
                    priors[i] = pairPrior(breaks, pairs, i);
                    lowest = std::min(lowest, priors[i].apart);
                    highest = std::max(highest, priors[i].apart);
                }
                // Of the false and of the true places that enough fragments cross: how many would pass at the lowest prior.
                auto passing = [&](const std::vector<std::pair<double, double>>& links, size_t& of) {
                    size_t pass = 0;
                    of = 0;
                    for (const auto& l : links) if (l.first >= kMinSpanning) { ++of; pass += l.second * lowest <= alpha; }
                    return pass;
                };
                size_t decoysOf = 0, windowsOf = 0;
                const size_t decoysPass = passing(falseLinks, decoysOf), windowsPass = passing(trueLinks, windowsOf);
                std::fprintf(stderr, "[last-joins-cal] mode=%d deadends=%.0f copy_whole=%.0f copy_broken=%.0f pairs=%zu arrays=%.0f break_p=%.3g prior_apart=%.3g..%.3g "
                             "decoys_linked=%zu of=%zu windows_linked=%zu of=%zu\n", last, breaks.ends, breaks.whole, breaks.broken, nJunctions, breaks.arrays, breaks.breakP,
                             lowest, highest, decoysPass, decoysOf, windowsPass, windowsOf);
                continue;
            }
            auto accept = [&](const TipsVerdict& w) {
                ++st.decided;
                spend(n);
                std::vector<uint8_t> unseen(static_cast<size_t>(c.overlap), 0);
                for (size_t x = 0; x < unseen.size(); ++x) {
                    const size_t col = colOff[n] + static_cast<size_t>(-layouts[n].x0) + x;
                    unseen[x] = layouts[n].siteAt(static_cast<int>(x)) < 0 && colCov[col] <= colMis[col];
                }
                joins.push_back({eligible[n], w.best, w.weak, std::move(unseen)});
            };
            if (round == kLast) {
                const TipsVerdict w = decideLast(te, priors[n], alpha, minControls);
                std::fprintf(stderr, "[last-joins] a=%u:%d b=%u:%d len_a=%zu len_b=%zu diff=%d spanning=%d one_sided=%d tips=%s last=%s pApart=%.3g=%.3g*%.3g pTandem=%.3g=%.3g*%.3g "
                             "pVersions=%.3g objections=%.3g pH0=%.3g adds=%d\n", c.ua, c.ea, c.ub, c.eb, g.nodes[c.ua].seq.size(), g.nodes[c.ub].seq.size(), e.sites, e.spanning, e.oneSided,
                             tipsReason[n], w.reason, w.pApart, priors[n].apart, w.pApart / priors[n].apart, w.pTandem, priors[n].tandem, w.pTandem / priors[n].tandem,
                             w.pVersions, w.objections, w.pH0, w.join ? 1 : 0);
                if (last == 1 && w.join) accept(w);
                continue;
            }
            const TipsVerdict v = decideTips(te, alpha, minControls);
            if (last != 0) { tipsReason[n] = v.reason; tipsJoined[n] = v.join; }
            if (v.join) accept(v);
            std::string sites, best, written = layouts[n].seq.substr(static_cast<size_t>(-layouts[n].x0), static_cast<size_t>(c.overlap));
            for (int s = 0; s < e.sites; ++s) {
                char buf[128];
                char& w = written[static_cast<size_t>(layouts[n].siteX[s])];
                w = ((v.best >> s) & 1) ? layouts[n].baseB[s] : layouts[n].baseA[s];
                if ((v.weak >> s) & 1) w = static_cast<char>(w + 32);
                std::snprintf(buf, sizeof buf, "%s%d:%c>%c", s ? "," : "", c.sites[static_cast<size_t>(s)], layouts[n].baseA[s], layouts[n].baseB[s]);
                sites += buf;
                int sure[3] = {0, 0, 0};
                for (const SiteBase& b : te.site[s]) if (b.err <= te.sureError) ++sure[b.shows];
                std::snprintf(buf, sizeof buf, "%s%c%s~%.2g[%d/%d/%d]", s ? "," : "", ((v.best >> s) & 1) ? 'B' : 'A', ((v.weak >> s) & 1) ? "(weak)" : "", v.wrongBase[s], sure[0], sure[1], sure[2]);
                best += buf;
            }
            std::fprintf(stderr,
                         "[tips] a=%u:%d b=%u:%d overlap=%d diff=%d sites=%s len_a=%zu len_b=%zu cov_a=%.2f cov_b=%.2f abundanceP=%.4f "
                         "variant_columns=%d flankP=%.4f spanning=%d one_sided=%d span_share=%.3f direct=%d other_distance=%d "
                         "shorter=%d longer_odds=%.3g fragments=%d leaving=%d leavingP=%.3g pileup=%s best=%s pApart=%.3g pTandem=%.3g pVersions=%.3g "
                         "pH0=%.3g verdict=%s reason=%s junction=%s|%s|%s\n",
                         c.ua, c.ea, c.ub, c.eb, c.overlap, e.sites, sites.c_str(), g.nodes[c.ua].seq.size(), g.nodes[c.ub].seq.size(), e.covA, e.covB,
                         v.abundanceP, variants[n], e.flankP, e.spanning, e.oneSided, e.spanShare, te.direct, te.otherDistance, te.shorter, te.longerOdds,
                         te.fragments, te.leaving, v.leavingP, pile.c_str(), best.c_str(), v.pApart, v.pTandem, v.pVersions, v.pH0,
                         v.join ? (mode == 1 ? "join" : "would_join") : "open", v.reason,
                         layouts[n].seq.substr(static_cast<size_t>(-layouts[n].x0 - std::min(-layouts[n].x0, 60)), static_cast<size_t>(std::min(-layouts[n].x0, 60))).c_str(),
                         written.c_str(), layouts[n].seq.substr(static_cast<size_t>(-layouts[n].x0 + c.overlap), 60).c_str());
            continue;
        }
        Verdict v = decide(e, alpha, minControls);
        if (arrays && v.join && c.shorter > 0 && t.direct < 1) { v.join = false; v.reason = "shorter_overlap_fits"; }
        st.voters += t.votes.size();
        if (v.join) { ++st.decided; spend(n); joins.push_back({eligible[n], v.best}); }
        std::string sites, shown, disc, best;
        for (int s = 0; s < e.sites; ++s) {
            char buf[48];
            std::snprintf(buf, sizeof buf, "%s%d:%c>%c", s ? "," : "", c.sites[static_cast<size_t>(s)], layouts[n].baseA[s],
                          layouts[n].baseB[s]);
            sites += buf;
            std::snprintf(buf, sizeof buf, "%s%d/%d", s ? "," : "", t.discord[s], t.both[s]);
            disc += buf;
            best += v.best < 0 ? '?' : (((v.best >> s) & 1) ? 'B' : 'A');
        }
        for (const auto& kv : t.spelled) {
            char buf[48];
            std::snprintf(buf, sizeof buf, "%s%s:%d", shown.empty() ? "" : ",", kv.first.c_str(), kv.second);
            shown += buf;
        }
        std::fprintf(stderr,
                     "[tipov] a=%u:%d b=%u:%d overlap=%d diff=%d sites=%s len_a=%zu len_b=%zu cov_a=%.2f cov_b=%.2f "
                     "abundanceP=%.4f anchors_left=%d anchors_right=%d variant_columns=%d flankP=%.4f spanning=%zu one_sided=%zu span_share=%.3f span_conc=%.1f pApart=%.3g voters=%d "
                     "off_span=%zu shown=%s pileup=%s mates_disagree=%s error=%.5f shape=%.2f controls=%d best=%s "
                     "pBase=%.4f pTwoCopies=%.6f verdict=%s reason=%s\n",
                     c.ua, c.ea, c.ub, c.eb, c.overlap, e.sites, sites.c_str(), g.nodes[c.ua].seq.size(),
                     g.nodes[c.ub].seq.size(), e.covA, e.covB, v.abundanceP, hasLeft[n] ? 1 : 0, hasRight[n] ? 1 : 0,
                     variants[n], e.flankP, t.spanning, t.oneSided, e.spanShare, e.spanConc, v.pApart, v.voters, t.offSpan, shown.empty() ? "-" : shown.c_str(), pile.c_str(),
                     disc.c_str(), e.errorRate, e.shape, e.controls, best.c_str(), v.pBase, v.pH0,
                     v.join ? (mode == 1 ? "join" : "would_join") : "open", v.reason);
    }

    // ---- joins (mode 1) ------------------------------------------------------------------------
    // The overlap is written once, with the decided base at every differing position, into both
    // tips; then the two unitigs are linked the way every link of the graph is (k - 1 shared
    // bases): directly when the overlap is at least that long (the second unitig gives up the
    // surplus), through a bridge unitig otherwise (closeGapsByOverlap's insertBridge convention).
    if (mode == 1 && !joins.empty()) {
        const size_t K1 = static_cast<size_t>(K - 1);
        for (const Decided& d : joins) {
            const Candidate& c = cands[d.cand];
            Unitig& A = g.nodes[c.ua];
            Unitig& B = g.nodes[c.ub];
            const size_t L = static_cast<size_t>(c.overlap);
            if (A.deleted || B.deleted || !A.ends[c.ea].empty() || !B.ends[c.eb].empty()) continue;
            if (A.seq.size() < L + static_cast<size_t>(K) || B.seq.size() < L + static_cast<size_t>(K)) continue;
            std::string outA = c.ea == 1 ? A.seq : reverseComplement(A.seq);
            std::string inB = c.eb == 0 ? B.seq : reverseComplement(B.seq);
            std::string overlap = outA.substr(outA.size() - L);
            size_t changed = 0;
            for (size_t s = 0; s < c.sites.size(); ++s) {
                const size_t x = static_cast<size_t>(c.sites[s]);
                if ((d.best >> s) & 1) overlap[x] = inB[x];
                ++changed;   // one of the two tips is rewritten at every differing position
            }
            outA.replace(outA.size() - L, L, overlap);
            inB.replace(0, L, overlap);
            if (tips && (d.weak || std::count(d.unseen.begin(), d.unseen.end(), 1) > 0)) {   // the bases the reads do not settle, for contigs.fasta
                dsingle::Junction jn;
                const size_t fl = std::min<size_t>(60, outA.size() - L);
                jn.left = outA.substr(outA.size() - L - fl);
                jn.right = inB.substr(L, 60);
                jn.weakLeft.assign(jn.left.size(), 0);
                jn.weakRight.assign(jn.right.size(), 0);
                for (size_t s = 0; s < c.sites.size(); ++s)
                    if ((d.weak >> s) & 1) jn.weakLeft[fl + static_cast<size_t>(c.sites[s])] = 1;
                for (size_t x = 0; x < d.unseen.size(); ++x)
                    if (d.unseen[x]) jn.weakLeft[fl + x] = 1;
                jn.a = c.ua;
                jn.b = c.ub;
                st.junctions.push_back(std::move(jn));
            }
            std::string bridge;
            if (L >= K1) inB.erase(0, L - K1);
            else bridge = outA.substr(outA.size() - K1) + inB.substr(L, K1 - L);
            const double cov = std::min(A.coverage, B.coverage);
            A.seq = c.ea == 1 ? outA : reverseComplement(outA);
            B.seq = c.eb == 0 ? inB : reverseComplement(inB);
            if (bridge.empty()) {
                linkEnds(g, c.ua, c.ea, c.ub, c.eb);
            } else {
                Unitig nb;
                nb.seq = std::move(bridge);
                nb.coverage = cov;
                const uint32_t b = static_cast<uint32_t>(g.nodes.size());
                g.nodes.push_back(std::move(nb));   // A and B are not used after this
                linkEnds(g, c.ua, c.ea, b, 0);
                linkEnds(g, b, 1, c.ub, c.eb);
            }
            ++st.joined;
            st.basesChanged += changed;
        }
        if (st.joined > 0) {
            st.merged = g.compact();
            st.error = g.validate();
            if (!st.error.empty()) st.error = "tip overlap left an invalid graph: " + st.error;
        }
    }
    summary();
    return st;
}

}  // namespace tipov
}  // namespace ts
