#include "gapfill_thread.h"
#include "steady_sort.h"

#include <algorithm>
#include <cmath>

namespace ts {
namespace gapthread {
namespace {

// The value at the 99th percentile by nearest rank (the largest value when there are fewer
// than a hundred). `v` is sorted in place.
double percentile99(std::vector<double>& v) {
    if (v.empty()) return 0;
    ::steady::sort(v.begin(), v.end());
    const size_t rank = static_cast<size_t>(std::ceil(0.99 * static_cast<double>(v.size())));
    return v[std::min(v.size() - 1, rank > 0 ? rank - 1 : 0)];
}

struct Walker {
    const Counts& kmers;
    const Counts& words;
    int k, W;
    Kmer target;
    uint32_t minLen, maxLen;
    uint16_t minCount, wordFloor;
    int maxExpansions;
    size_t maxSolutions;
    const std::string& left;
    const std::string& right;
    Search res;

    // The path being tried lies in a vector, not on the stack of the thread (see Walker in gapfill.cpp).
    // `wcur` holds the last `wValid` (< W: fewer than a word so far) or W bases written,
    // flank included.
    struct Cand { int base; uint16_t count; };
    struct Level {
        Kmer cur, wcur;
        Cand cands[4];
        int wValid = 0;
        int nc = 0;
        int i = 0;
        uint16_t weakest = 0;
        bool below = false;   // cands[i] is the last base of `out`, and what follows it has been tried
    };
    std::vector<Level> levels{};

    void enter(const Kmer& cur, const Kmer& wcur, int wValid, uint16_t weakest) {
        if (res.solutions.size() >= maxSolutions) return;
        if (res.expansions > maxExpansions) { res.truncated = true; return; }
        ++res.expansions;

        Level l;
        l.cur = cur;
        l.wcur = wcur;
        l.wValid = wValid;
        l.weakest = weakest;
        for (int b = 0; b < 4; ++b) {
            const uint16_t c = countOf(kmers, pushBack(cur, b, k), k);
            if (c >= minCount) l.cands[l.nc++] = {b, c};
        }
        for (int i = 1; i < l.nc; ++i) {
            const Cand key = l.cands[i];
            int j = i - 1;
            while (j >= 0 && l.cands[j].count < key.count) { l.cands[j + 1] = l.cands[j]; --j; }
            l.cands[j + 1] = key;
        }
        levels.push_back(l);
    }

    void walk(const Kmer& seed, const Kmer& wseed, int wValid, std::string& out, uint16_t weakest) {
        levels.clear();
        enter(seed, wseed, wValid, weakest);
        while (!levels.empty()) {
            Level& l = levels.back();
            if (l.below) {
                l.below = false;
                out.pop_back();
                if (res.solutions.size() >= maxSolutions) { levels.pop_back(); continue; }
                if (res.expansions > maxExpansions) {
                    if (l.i + 1 < l.nc) res.truncated = true;
                    levels.pop_back();
                    continue;
                }
                ++l.i;
            }
            if (l.i >= l.nc) { levels.pop_back(); continue; }
            // The thread: a read must spell the last W bases, this one included.
            const Kmer wnxt = pushBack(l.wcur, l.cands[l.i].base, W);
            const int nValid = std::min(W, l.wValid + 1);
            if (nValid >= W && countOf(words, wnxt, W) < wordFloor) { ++l.i; continue; }
            const Kmer nxt = pushBack(l.cur, l.cands[l.i].base, k);
            const uint16_t w = std::min(l.weakest, l.cands[l.i].count);
            out.push_back(codeBase(l.cands[l.i].base));
            if (nxt == target && out.size() >= minLen) {
                std::string fill = out.substr(0, out.size() - static_cast<size_t>(k));
                const uint16_t mn = weakestWord(words, W, k, left, fill, right);
                if (mn >= wordFloor) res.solutions.push_back({std::move(fill), w, mn});
                if (res.solutions.size() >= maxSolutions) { out.pop_back(); levels.pop_back(); continue; }
                // No stop here: where the first k-mer of the right flank recurs (a tandem), the
                // fills with more units end at a later occurrence, and they are paths too.
            }
            l.below = true;
            if (out.size() < maxLen) enter(nxt, wnxt, nValid, w);   // `l` is not valid after this
        }
    }
};

}  // namespace

uint16_t countOf(const Counts& counts, const Kmer& km, int k) {
    const auto it = counts.find(canonical(km, k));
    return it == counts.end() ? 0 : it->second;
}

void addSequence(Counts& counts, const std::string& s, int k, bool oncePerSequence) {
    if (k <= 0 || k > kMaxK || s.size() < static_cast<size_t>(k)) return;
    std::vector<Kmer> seen;
    Kmer fwd = 0, rc = 0;
    int valid = 0;
    for (const char ch : s) {
        const int b = baseCode(ch);
        if (b < 0) { valid = 0; fwd = 0; rc = 0; continue; }
        fwd = pushBack(fwd, b, k);
        rc = pushFrontRc(rc, b, k);
        if (++valid < k) continue;
        const Kmer canon = fwd < rc ? fwd : rc;
        if (oncePerSequence) seen.push_back(canon);
        else {
            uint16_t& c = counts[canon];
            if (c < UINT16_MAX) ++c;
        }
    }
    if (!oncePerSequence) return;
    ::steady::sort(seen.begin(), seen.end());
    seen.erase(std::unique(seen.begin(), seen.end()), seen.end());
    for (const Kmer& km : seen) {
        uint16_t& c = counts[km];
        if (c < UINT16_MAX) ++c;
    }
}

int wordLength(int assemblyK, int medianReadLength, int k) {
    int W = assemblyK > 0 ? assemblyK : kMaxK - 1;
    int byRead = (2 * medianReadLength) / 3;
    if (byRead % 2 == 0) --byRead;
    W = std::min(W, byRead);
    W = std::min(W, kMaxK - 1);
    if (W % 2 == 0) --W;
    return W > k ? W : 0;
}

uint16_t weakestWord(const Counts& words, int W, int k, const std::string& left, const std::string& fill,
                     const std::string& right) {
    const size_t w = static_cast<size_t>(W);
    const size_t total = left.size() + fill.size() + right.size();
    if (W <= 0 || total < w) return 0;
    const size_t lo = left.size() + 1 > w ? left.size() + 1 - w : 0;
    const size_t hi = std::min(total - w, left.size() + fill.size() + static_cast<size_t>(k));
    if (hi < lo) return 0;
    auto at = [&](size_t p) -> char {
        if (p < left.size()) return left[p];
        p -= left.size();
        if (p < fill.size()) return fill[p];
        return right[p - fill.size()];
    };
    uint16_t weakest = UINT16_MAX;
    Kmer fwd = 0;
    int valid = 0;
    for (size_t p = lo; p < hi + w; ++p) {
        const int b = baseCode(at(p));
        if (b < 0) return 0;
        fwd = pushBack(fwd, b, W);
        if (++valid < W) continue;
        weakest = std::min(weakest, countOf(words, fwd, W));
        if (weakest == 0) return 0;
    }
    return weakest == UINT16_MAX ? 0 : weakest;
}

Search threadWalk(const Counts& kmers, const Counts& words, int k, int W, const std::string& left,
                  const std::string& right, uint32_t maxLen, uint16_t minCount, uint16_t wordFloor,
                  int maxExpansions, size_t maxSolutions) {
    Search none;
    if (k <= 0 || W <= k || W > kMaxK || left.size() < static_cast<size_t>(k) || right.size() < static_cast<size_t>(k))
        return none;
    bool ok = false;
    const Kmer seed = stringToKmer(left.substr(left.size() - static_cast<size_t>(k)), k, ok);
    if (!ok) return none;
    const Kmer target = stringToKmer(right.substr(0, static_cast<size_t>(k)), k, ok);
    if (!ok) return none;
    // The word context the walk starts with: the last W - 1 bases of the left flank, or what
    // follows its last non-ACGT base when that is nearer.
    Kmer wcur = 0;
    int wValid = 0;
    const size_t from = left.size() > static_cast<size_t>(W - 1) ? left.size() - static_cast<size_t>(W - 1) : 0;
    for (size_t p = from; p < left.size(); ++p) {
        const int b = baseCode(left[p]);
        if (b < 0) { wcur = 0; wValid = 0; continue; }
        wcur = pushBack(wcur, b, W);
        wValid = std::min(W, wValid + 1);
    }
    Walker w{kmers, words, k, W, target, static_cast<uint32_t>(k), maxLen, minCount, wordFloor, maxExpansions,
             maxSolutions, left, right, {}};
    std::string out;
    w.walk(seed, wcur, wValid, out, UINT16_MAX);
    w.res.capped = w.res.solutions.size() >= maxSolutions;
    return std::move(w.res);
}

Verdict decide(const Search& atFloor, const Search& atOne, double ratio) {
    Verdict v;
    v.solutions = atFloor.solutions.size();
    v.solutionsAtOne = atOne.solutions.size();
    if (atFloor.solutions.empty()) {
        for (const Solution& s : atOne.solutions) v.runnerUpWord = std::max(v.runnerUpWord, s.weakestWord);
        v.kind = Verdict::None;
        v.reason = atFloor.complete() ? "no_thread_path" : "no_thread_path_search_incomplete";
        return v;
    }
    size_t best = 0;
    for (size_t i = 1; i < atFloor.solutions.size(); ++i)
        if (atFloor.solutions[i].weakestWord > atFloor.solutions[best].weakestWord) best = i;
    const Solution& s = atFloor.solutions[best];
    v.weakest = s.weakest;
    v.weakestWord = s.weakestWord;
    for (size_t i = 0; i < atFloor.solutions.size(); ++i)
        if (i != best) v.runnerUpWord = std::max(v.runnerUpWord, atFloor.solutions[i].weakestWord);
    for (const Solution& o : atOne.solutions)
        if (o.fill != s.fill) v.runnerUpWord = std::max(v.runnerUpWord, o.weakestWord);
    v.kind = Verdict::Ambiguous;
    if (atFloor.solutions.size() > 1) { v.reason = "several_thread_paths"; return v; }
    if (!atFloor.complete()) { v.reason = "search_incomplete"; return v; }
    if (!atOne.complete()) { v.reason = "single_read_search_incomplete"; return v; }
    if (static_cast<double>(s.weakestWord) < ratio * static_cast<double>(v.runnerUpWord)) {
        v.reason = "not_dominant_over_single_read_path";
        return v;
    }
    v.kind = Verdict::WouldClose;
    v.fill = s.fill;
    v.reason = v.runnerUpWord > 0 ? "dominant_thread_path" : "single_thread_path";
    return v;
}

uint16_t wordFloorFor(int falsePaths, int falseThreaded, double alpha, double* qOut) {
    const double q = (static_cast<double>(std::max(0, falseThreaded)) + kPriorQ * kPriorWeight) /
                     (static_cast<double>(std::max(0, falsePaths)) + kPriorWeight);
    if (qOut) *qOut = q;
    uint16_t c = kPriorWordFloor;
    // 1e-9: the prior mean is sqrt(alpha), and its square must count as alpha.
    while (c < 64 && std::pow(q, static_cast<double>(c)) > alpha * (1.0 + 1e-9)) ++c;
    return c;
}

Calibration calibrate(const std::vector<ControlGap>& controls, double alpha, int minControls) {
    Calibration cal;
    cal.controls = static_cast<int>(controls.size());
    std::vector<double> trueWeakest, trueWord, falseWeakest, flankLog;
    for (const ControlGap& c : controls) {
        if (!c.usable) continue;
        ++cal.usable;
        if (c.trueWeakest > 0) trueWeakest.push_back(c.trueWeakest);
        trueWord.push_back(c.trueWeakestWord);
        if (c.trueWeakestWord == 0) ++cal.trueThreadless;
        {
            size_t b = 0;
            while (b < cal.bucketLen.size() && cal.bucketLen[b] != c.gapLen) ++b;
            if (b == cal.bucketLen.size()) { cal.bucketLen.push_back(c.gapLen); cal.bucketTrueWord.emplace_back(); }
            cal.bucketTrueWord[b].push_back(c.trueWeakest < kSingleReadFloor ? static_cast<uint16_t>(0) : c.trueWeakestWord);
        }
        if (c.flankDepth > 0) flankLog.push_back(std::log(c.flankDepth));
        for (size_t i = 0; i < c.falseWeakest.size(); ++i) {
            ++cal.falsePaths;
            falseWeakest.push_back(c.falseWeakest[i]);
            if (i < c.falseWeakestWord.size() && c.falseWeakestWord[i] >= 1) ++cal.falseThreaded;
        }
    }
    if (!trueWord.empty()) {
        ::steady::sort(trueWord.begin(), trueWord.end());
        cal.trueWordMedian = trueWord[trueWord.size() / 2];
    }
    // Buckets in ascending order of length, each sorted.
    for (size_t i = 0; i < cal.bucketLen.size(); ++i)
        for (size_t j = i + 1; j < cal.bucketLen.size(); ++j)
            if (cal.bucketLen[j] < cal.bucketLen[i]) {
                std::swap(cal.bucketLen[i], cal.bucketLen[j]);
                std::swap(cal.bucketTrueWord[i], cal.bucketTrueWord[j]);
            }
    for (auto& b : cal.bucketTrueWord) ::steady::sort(b.begin(), b.end());
    cal.flankControls = static_cast<int>(flankLog.size());
    if (!flankLog.empty()) {
        double m = 0, var = 0;
        for (double x : flankLog) m += x;
        m /= static_cast<double>(flankLog.size());
        for (double x : flankLog) var += (x - m) * (x - m);
        cal.flankLogMean = m;
        cal.flankLogSd = flankLog.size() >= 2 ? std::sqrt(var / static_cast<double>(flankLog.size() - 1)) : 0.0;
    }
    if (cal.usable < minControls) return cal;   // the prior: word floor 2, ratio 3.0
    cal.prior = false;
    cal.wordFloor = wordFloorFor(cal.falsePaths, cal.falseThreaded, alpha, &cal.q);
    std::vector<double> ratios;
    ratios.reserve(trueWeakest.size() * (trueWeakest.size() > 0 ? trueWeakest.size() - 1 : 0) / 2);
    for (size_t i = 0; i < trueWeakest.size(); ++i)
        for (size_t j = i + 1; j < trueWeakest.size(); ++j)
            ratios.push_back(std::max(trueWeakest[i], trueWeakest[j]) / std::min(trueWeakest[i], trueWeakest[j]));
    if (!ratios.empty()) cal.r99 = percentile99(ratios);
    cal.n99 = percentile99(falseWeakest);
    return cal;
}

double pTrueHidden(const Calibration& cal, size_t fillLen, uint16_t runnerUp) {
    if (cal.prior) return 1.0;
    for (size_t b = 0; b < cal.bucketLen.size(); ++b) {
        if (cal.bucketLen[b] < 0 || static_cast<size_t>(cal.bucketLen[b]) < fillLen) continue;
        const std::vector<uint16_t>& v = cal.bucketTrueWord[b];
        const size_t hidden = static_cast<size_t>(std::upper_bound(v.begin(), v.end(), runnerUp) - v.begin());
        return (static_cast<double>(hidden) + 0.5) / (static_cast<double>(v.size()) + 1.0);
    }
    return 1.0;   // longer than every virtual gap
}

double pFlankShared(const Calibration& cal, double flankDepth) {
    if (cal.prior || cal.flankControls < kMinControls || !(flankDepth > 0)) return 1.0;
    const double x = std::log(flankDepth) - cal.flankLogMean;
    // A single count of the control depth has a relative spread of 1 / sqrt(depth).
    const double sd = std::max(cal.flankLogSd, 1.0 / std::sqrt(std::max(1.0, std::exp(cal.flankLogMean))));
    const double ln2 = std::log(2.0);
    // log likelihood of one copy minus that of two.
    const double d = ((x - ln2) * (x - ln2) - x * x) / (2.0 * sd * sd);
    return 1.0 / (1.0 + std::exp(d));
}

void certify(Verdict& v, const Calibration& cal, double flankDepth, double alpha) {
    if (v.solutions == 0) return;
    v.pShared = pFlankShared(cal, flankDepth);
    if (v.kind != Verdict::WouldClose) return;
    v.pHidden = pTrueHidden(cal, v.fill.size(), v.runnerUpWord);
    v.risk = v.pHidden * (v.runnerUpWord >= 1 ? 1.0 : v.pShared);
    const char* why = nullptr;
    if (cal.prior) why = "no_calibration";
    else if (!(v.pHidden < 1.0)) why = "fill_longer_than_calibrated";
    else if (!(v.pShared <= alpha)) why = "flanks_not_single_copy";
    else if (!(v.risk <= alpha)) why = v.runnerUpWord >= 1 ? "runner_up_may_be_true_path" : "true_path_may_be_hidden";
    if (!why) return;
    v.kind = Verdict::Ambiguous;   // the fill is kept for the audit line
    v.reason = why;
}

bool calibratedDominant(double best, double runnerUp, const Calibration& cal, double ratio) {
    const bool byRatio = best >= ratio * runnerUp;
    if (cal.prior) return byRatio;
    if (runnerUp <= cal.n99 && byRatio) return true;
    return runnerUp > 0 ? best / runnerUp >= cal.r99 : true;
}

}  // namespace gapthread
}  // namespace ts
