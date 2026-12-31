#include "weak_kmer.h"
#include "worker_pool.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <map>
#include <mutex>
#include <thread>

#include "counter.h"
#include "mate_words.h"
#include "envflags.h"
#include "steady_sort.h"

namespace ts {
namespace weakk {

bool localFloor() { return env::integer("TESSERACT_LOCAL_FLOOR", 0) == 1; }

double poissonUpper(double n, double confidence) {
    if (n < 0) n = 0;
    // Smallest lambda with P(X <= n | lambda) <= 1 - confidence, by bisection.
    const double target = 1.0 - confidence;
    auto cdf = [&](double lambda) {
        double term = -lambda, sum = 0;   // log of the k = 0 term
        const long long top = static_cast<long long>(n);
        for (long long i = 0; i <= top; ++i) {
            if (i > 0) term += std::log(lambda) - std::log(static_cast<double>(i));
            sum += std::exp(term);
        }
        return sum;
    };
    if (n > 1e4) return n + 1.645 * std::sqrt(n) + 2.0;   // normal limit; the bisection is not needed there
    double lo = 1e-12, hi = n + 10.0 * std::sqrt(n + 1.0) + 10.0;
    for (int i = 0; i < 100; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (cdf(mid) > target) lo = mid; else hi = mid;
    }
    return hi;
}

double errorRate(const std::vector<uint64_t>& histogram, uint32_t cutoff, int k) {
    double weak = 0, total = 0;
    for (size_t c = 1; c < histogram.size(); ++c) {
        const double mass = static_cast<double>(histogram[c]) * static_cast<double>(c);
        total += mass;
        if (c < cutoff) weak += mass;
    }
    if (total <= 0 || k < 1) return 1.0;   // unknown: nothing can be vouched for
    return 1.0 - std::pow(1.0 - weak / total, 1.0 / k);
}

ErrorRates measureErrorRates(const KmerCounter& counter, const SequenceStore& reads, int k, uint32_t cutoff,
                             int threads, double all) {
    ErrorRates out;
    out.all = all;
    if (!reads.hasConfidence() || k < 2) return out;
    std::atomic<size_t> next{0};
    std::atomic<uint64_t> wrong[2] = {}, seen[2] = {};
    auto worker = [&] {
        std::vector<char> ok;
        std::vector<Kmer> fwd;
        uint64_t w[2] = {}, n[2] = {};
        constexpr size_t kBlock = 1024;   // work hand-out only
        for (;;) {
            const size_t from = next.fetch_add(kBlock);
            if (from >= reads.size()) break;
            for (size_t rd = from; rd < std::min(reads.size(), from + kBlock); ++rd) {
                const int len = static_cast<int>(reads.length(rd)), m = len - k + 1;
                if (m < k + 2) continue;
                ok.assign(static_cast<size_t>(m), 0);
                fwd.assign(static_cast<size_t>(m), Kmer());
                Kmer x = 0;
                int run = 0;
                for (int p = 0; p < len; ++p) {
                    const int c = reads.baseAt(rd, static_cast<uint32_t>(p));
                    if (c < 0) { run = 0; x = 0; continue; }
                    x = pushBack(x, c, k);
                    if (++run < k) continue;
                    fwd[static_cast<size_t>(p - k + 1)] = x;
                    ok[static_cast<size_t>(p - k + 1)] = counter.countOf(canonical(x, k)) >= cutoff ? 1 : 2;
                }
                int weak = 0;      // weak k-mers among those that cover base i + k
                for (int i = 1; i <= k && i < m; ++i) weak += ok[static_cast<size_t>(i)] != 1;
                for (int i = 0; i + k + 1 < m; ++i) {
                    // An N is no call and so no wrong call: only a base that was read counts here.
                    if (ok[static_cast<size_t>(i)] == 1 && ok[static_cast<size_t>(i + k + 1)] == 1 && reads.baseAt(rd, static_cast<uint32_t>(i + k)) >= 0) {
                        const int cls = reads.confidentAt(rd, static_cast<uint32_t>(i + k)) ? 0 : 1;
                        if (weak == 0) ++n[cls];
                        else if (weak == k) {
                            bool replaced = false;
                            for (int b = 0; b < 4 && !replaced; ++b)
                                replaced = counter.countOf(canonical(pushBack(fwd[static_cast<size_t>(i)], b, k), k)) >= cutoff;
                            if (replaced) { ++n[cls]; ++w[cls]; }
                        }
                    }
                    weak += (ok[static_cast<size_t>(i + k + 1)] != 1) - (ok[static_cast<size_t>(i + 1)] != 1);
                }
            }
        }
        for (int c = 0; c < 2; ++c) { wrong[c] += w[c]; seen[c] += n[c]; }
    };
    WorkerPool pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(worker);
    worker();
    for (auto& th : pool) th.join();
    auto rate = [&](int c) {
        return seen[c].load() ? std::min(1.0, poissonUpper(static_cast<double>(wrong[c].load())) / static_cast<double>(seen[c].load())) : 1.0;
    };
    out.byQuality = true;
    out.confident = rate(0);
    out.other = rate(1);
    std::fprintf(stderr, "  k=%-3d [weak_kmer_rates] all=%.2e confident=%.2e (%llu/%llu) other=%.2e (%llu/%llu)\n", k, all,
                 out.confident, static_cast<unsigned long long>(wrong[0].load()), static_cast<unsigned long long>(seen[0].load()),
                 out.other, static_cast<unsigned long long>(wrong[1].load()), static_cast<unsigned long long>(seen[1].load()));
    return out;
}

double falseShare(const Calibration& c) {
    if (c.solid <= 0 || c.vacant <= 0 || c.proposed <= 0) return 1.0;
    const double pVacant = c.vacant / (2.0 * c.solid);
    if (pVacant >= 1.0) return 1.0;
    // The occupied landings are the (1 - pVacant) part of the false witnesses.
    return std::min(1.0, poissonUpper(c.landOccupied) * pVacant / (1.0 - pVacant) / c.proposed);
}

const char* verdictName(Verdict v) {
    switch (v) {
        case Verdict::Admit: return "admit";
        case Verdict::NoCalibration: return "no_calibration";
        case Verdict::FalseShare: return "false_share";
        case Verdict::SeveralPartners: return "several_partners";
        case Verdict::Hairpin: return "same_end";
        case Verdict::SeveralSequences: return "several_sequences";
        case Verdict::WeakRival: return "weak_rival";
        case Verdict::UnsureBases: return "unsure_bases";
        case Verdict::MinorityRead: return "minority_read";
    }
    return "?";
}

double wrongBaseProbability(const JoinEvidence& e) {
    const double flank = std::min(1.0, std::max(0.0, e.flankRisk));
    if (e.uncovered <= 0) return flank;
    const double p = std::min(1.0, std::max(0.0, e.errorRate));
    // `fragments` molecules spell the same bases: all of them would have to be wrong, and alike
    // (one of three alternatives).
    const double perBase = p * std::pow(p / 3.0, std::max(0, e.fragments - 1));
    return 1.0 - std::pow(1.0 - perBase, e.uncovered) * (1.0 - flank);
}

Verdict decide(const JoinEvidence& e, double share, bool lettersApart) {
    if (e.sameEnd) return Verdict::Hairpin;
    if (e.partners > 1) return Verdict::SeveralPartners;
    if (!(share <= maxFalse())) return share >= 1.0 ? Verdict::NoCalibration : Verdict::FalseShare;
    // Two readings of the same place: the odds that the majority is the damaged one are
    // (rate/3)^(difference).
    auto beaten = [&](int own, int rival) {
        if (rival <= 0) return true;
        if (own <= rival) return false;
        return std::pow(std::max(e.errorRate, 1e-12) / 3.0, own - rival) <= maxFalse();
    };
    if (!beaten(e.fragments, e.rivalFragments) && !(lettersApart && e.rivalSameLength)) return Verdict::SeveralSequences;
    if (e.uncovered > 0 && !beaten(e.fragments, e.weakRival) && !(lettersApart && e.weakRival <= e.fragments)) return Verdict::WeakRival;
    // A molecule that disagrees with its own flanks is damaged, or comes from another copy. Longer
    // words would tie the join to its version of the flank.
    if (e.minorityRead) return Verdict::MinorityRead;
    if (!lettersApart && wrongBaseProbability(e) > maxFalse()) return Verdict::UnsureBases;
    return Verdict::Admit;
}

namespace {

struct Witness {
    uint32_t a, b;       // clean vacant ends (exit orientation); the read runs out of a into b
    uint32_t read;
    bool minority;       // a solid k-mer of this read has a deeper sibling
    double survival;     // P(every uncovered base of this read is right)
    double flankSurvival;   // the same for the flank bases no other fragment shows
    std::string seq;     // u + run + v as read, oriented a -> b with a <= b
};

// A read that contains a clean vacant end; `minority`: it leaves the majority somewhere.
struct Holder {
    uint32_t end, fragment;
    bool minority;
    bool operator<(const Holder& o) const {
        return end != o.end ? end < o.end : fragment != o.fragment ? fragment < o.fragment : minority < o.minority;
    }
};

template <typename Fn>
void parallel(int threads, Fn&& fn) {
    WorkerPool pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(fn, t);
    fn(0);
    for (auto& th : pool) th.join();
}

std::string revcomp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = codeBase(3 - baseCode(c));
    return r;
}

}  // namespace

std::vector<Admitted> findWitnessed(const KmerCounter& counter, const SequenceStore& reads, int k,
                                    uint32_t cutoff, int threads, int mode, Stats& stats, const MateWords* molecules) {
    std::vector<Admitted> out;
    stats.k = k;
    stats.cutoff = cutoff;
    stats.mode = mode;
    if (threads < 1) threads = 1;
    if (mode == 0 || k < 1 || cutoff < 2) return out;

    auto count = [&](Kmer x) { return counter.countOf(canonical(x, k)); };
    auto solid = [&](Kmer x) { return count(x) >= cutoff; };
    // Solid continuations of an oriented k-mer; `only` receives the last one found.
    auto successors = [&](Kmer x, Kmer* only) {
        int n = 0;
        for (int b = 0; b < 4; ++b) {
            const Kmer y = pushBack(x, b, k);
            if (solid(y)) { ++n; if (only) *only = y; }
        }
        return n;
    };

    // TESSERACT_LOCAL_FLOOR: is this vacant end real sequence that the reads stop showing, or the tip of a damaged copy?
    // `back` is the end's reverse complement; the walk leaves the end for as many steps as one read has words (k at least).
    //   * Every error is a damaged copy of what others show. A path that leaves a deeper one is taken for its copy, however
    //     many reads show it: some motifs make the same error in one read of five, so no mean error rate tells the two apart.
    //   * Two ways in within k steps: the end belongs to two places, and nothing says which of them goes on.
    //   * The path may end on the way: an island of words between two thin places, or debris. One read can spell all of it, so
    //     it may be a copy with several errors that never meets the deep path again; some word of it then has only one of
    //     them, and a deeper variant of one letter. `far` receives the other end of an island.
    const bool local = localFloor();
    const int reach = std::max(k, static_cast<int>(reads.maxReadLength()) - k + 1);
    auto damagedCopy = [&](const Kmer& x) {
        const uint32_t own = count(x);
        for (int p = 0; p < k; ++p) for (uint64_t d = 1; d < 4; ++d) {
            Kmer y = x;
            y.w[p >> 5] ^= d << ((p & 31) * 2);
            if (count(y) > own) return true;
        }
        return false;
    };
    auto credibleEnd = [&](const Kmer& back, Kmer& far, char& island) {
        Kmer cur = back;
        for (int step = 0; step < reach; ++step) {
            Kmer next;
            const int ways = successors(cur, &next);
            if (ways > 1) return step >= k;
            if (ways == 0) {
                far = cur;
                island = 1;
                cur = back;
                for (int i = 0; ; ++i) {
                    if (damagedCopy(cur)) return false;
                    if (i == step) return true;
                    successors(cur, &next);
                    cur = next;
                }
            }
            const Kmer fwd = reverseComplement(next, k);
            const uint32_t own = count(cur);
            for (int b = 0; b < 4; ++b) if (count(pushBack(fwd, b, k)) > own) return false;
            cur = next;
        }
        return true;
    };

    // 1. Vacant ends, oriented so that the end is on the right. "Clean": the k steps behind the
    //    end are one unbranched path, so the end is not the tip of a damaged copy of something
    //    deeper and the word at the end belongs to one place.
    std::vector<Kmer> clean, tips;
    std::vector<std::pair<Kmer, Kmer>> islands;   // TESSERACT_LOCAL_FLOOR: an end and the other end of its island
    std::atomic<size_t> nextShard{0}, solidCount{0};
    std::mutex mu;
    parallel(threads, [&](int) {
        std::vector<Kmer> lc, lt;
        size_t ls = 0;
        for (;;) {
            const size_t s = nextShard.fetch_add(1);
            if (s >= counter.shardCount()) break;
            counter.forEachInShard(s, [&](const Kmer& key, uint32_t c) {
                if (c < cutoff) return;
                ++ls;
                const Kmer rc = reverseComplement(key, k);
                for (int o = 0; o < (rc == key ? 1 : 2); ++o) {
                    const Kmer end = o ? rc : key;
                    if (successors(end, nullptr) != 0) continue;
                    if (local) { lt.push_back(end); continue; }   // judged below
                    // Walk back = walk forward on the other strand.
                    Kmer cur = o ? key : rc;
                    bool ok = true;
                    for (int step = 0; step < k && ok; ++step) {
                        Kmer next;
                        ok = successors(cur, &next) == 1 && successors(reverseComplement(next, k), nullptr) == 1;
                        cur = next;
                    }
                    (ok ? lc : lt).push_back(end);
                }
            });
        }
        solidCount += ls;
        std::lock_guard<std::mutex> lock(mu);
        clean.insert(clean.end(), lc.begin(), lc.end());
        tips.insert(tips.end(), lt.begin(), lt.end());
    });
    if (local) {
        std::vector<Kmer> all;
        all.swap(tips);
        std::vector<char> good(all.size(), 0), isle(all.size(), 0);
        std::vector<Kmer> far(all.size());
        std::atomic<size_t> next{0};
        parallel(threads, [&](int) {
            for (size_t i; (i = next.fetch_add(1)) < all.size();) good[i] = credibleEnd(reverseComplement(all[i], k), far[i], isle[i]);
        });
        for (size_t i = 0; i < all.size(); ++i) {
            (good[i] ? clean : tips).push_back(all[i]);
            if (good[i] && isle[i]) islands.push_back({all[i], far[i]});
        }
    }
    ::steady::sort(clean.begin(), clean.end());   // independent of thread and shard order
    KmerTable endIndex;                      // oriented k-mer -> 1 + index, tips after the clean ones
    endIndex.reserve(clean.size() + tips.size());
    for (size_t i = 0; i < clean.size(); ++i) endIndex.put(clean[i], static_cast<uint32_t>(i + 1));
    const uint32_t tipMark = static_cast<uint32_t>(clean.size() + 1);
    for (const Kmer& t : tips) endIndex.put(t, tipMark);
    stats.cleanEnds = clean.size();
    stats.vacantEnds = clean.size() + tips.size();
    if (clean.empty()) return out;
    // A bit per hash prefix keeps the read scan inside the cache.
    std::vector<uint64_t> filter(size_t{1} << 16, 0);
    auto mark = [&](Kmer x) { const uint64_t h = kmerHash(x) >> 20; filter[(h >> 6) & 0xFFFF] |= uint64_t{1} << (h & 63); };
    auto maybe = [&](Kmer x) { const uint64_t h = kmerHash(x) >> 20; return (filter[(h >> 6) & 0xFFFF] >> (h & 63)) & 1; };
    for (const Kmer& e : clean) mark(e);
    auto endOf = [&](Kmer x) -> uint32_t { return maybe(x) ? endIndex.get(x) : 0; };

    // 2. Reads that leave a clean end and reach a solid k-mer through weak ones only.
    auto fragmentOf = [&](size_t rd) { return static_cast<uint32_t>(reads.hasMate(rd) ? rd / 2 : rd); };
    std::vector<Holder> holders;
    std::vector<Witness> wit;
    std::vector<std::pair<uint32_t, Kmer>> occ;
    std::atomic<size_t> nextRead{0}, nextPair{0}, landTip{0};
    parallel(threads, [&](int) {
        std::vector<Witness> lw;
        std::vector<std::pair<uint32_t, Kmer>> lo;
        std::vector<Holder> lh;
        std::vector<Kmer> f, r, own;   // own: every k-mer of the read's fragment
        std::vector<char> valid;
        size_t lt = 0;
        constexpr size_t kBlock = 1024;   // work hand-out only
        // `rd`: the read, or the first read of the pair that `whole` shows as one text (mate_words.h).
        auto look = [&](size_t rd, const MateWords::Whole* whole) {
                const int len = whole ? static_cast<int>(whole->text.size()) : static_cast<int>(reads.length(rd));
                const int m = len - k + 1;
                if (m < 3) return;
                auto baseAt = [&](int p) { return whole ? static_cast<int>(whole->text[static_cast<size_t>(p)]) : reads.baseAt(rd, static_cast<uint32_t>(p)); };
                f.assign(static_cast<size_t>(m), Kmer());
                r.assign(static_cast<size_t>(m), Kmer());
                valid.assign(static_cast<size_t>(m), 0);
                Kmer x = 0, y = 0;
                int run = 0;
                bool any = false;
                for (int p = 0; p < len; ++p) {
                    const int c = baseAt(p);
                    if (c < 0) { run = 0; x = 0; y = 0; continue; }
                    x = pushBack(x, c, k);
                    y = pushFrontRc(y, c, k);
                    if (++run < k) continue;
                    const size_t i = static_cast<size_t>(p - k + 1);
                    f[i] = x; r[i] = y; valid[i] = 1;
                    any = any || maybe(x) || maybe(y);
                }
                if (!any) return;
                bool atEnd = false;
                for (int p = 0; p < m && !atEnd; ++p) {
                    const size_t i = static_cast<size_t>(p);
                    if (!valid[i]) continue;
                    for (const Kmer& x : {f[i], r[i]}) { const uint32_t e = endOf(x); atEnd = atEnd || (e != 0 && e != tipMark); }
                }
                if (!atEnd) return;
                // Does this read leave the majority anywhere? Along the whole read, both ways: the
                // base it adds against the base most others add.
                bool minority = false;
                for (int p = 0; p < m && !minority; ++p) {
                    const size_t i = static_cast<size_t>(p);
                    if (!valid[i]) continue;
                    const uint32_t own = count(f[i]);
                    if (own < cutoff) continue;
                    for (const Kmer& x : {f[i], r[i]}) {
                        for (int b = 0; b < 4; ++b) {
                            Kmer y = x;
                            y.w[0] = (y.w[0] & ~uint64_t{3}) | static_cast<uint64_t>(b);
                            if (y == x) continue;
                            const uint32_t n = count(y);
                            if (n > own) minority = true;
                        }
                    }
                }
                for (int p = 0; p < m; ++p) {
                    const size_t i = static_cast<size_t>(p);
                    if (!valid[i]) continue;
                    for (const Kmer& x : {f[i], r[i]}) {
                        const uint32_t e = endOf(x);
                        if (e != 0 && e != tipMark && !whole) lh.push_back({e - 1, fragmentOf(rd), minority});
                    }
                }
                // How many fragments besides this one show a k-mer. Both mates of a fragment count
                // in the table, so "solid" alone can mean one molecule read twice.
                own.clear();
                auto others = [&](Kmer z) {
                    if (own.empty()) {
                        for (int p = 0; p < m; ++p) {
                            if (!valid[static_cast<size_t>(p)]) continue;
                            own.push_back(canonical(f[static_cast<size_t>(p)], k));
                            if (whole && p >= whole->second && p + k <= whole->first) own.push_back(own.back());   // both reads show it
                        }
                        if (!whole && reads.hasMate(rd)) {
                            const size_t mt = reads.mateOf(rd);
                            Kmer w = 0;
                            int good = 0;
                            for (uint32_t p = 0; p < reads.length(mt); ++p) {
                                const int c = reads.baseAt(mt, p);
                                if (c < 0) { good = 0; w = 0; continue; }
                                w = pushBack(w, c, k);
                                if (++good >= k) own.push_back(canonical(w, k));
                            }
                        }
                        ::steady::sort(own.begin(), own.end());
                    }
                    const auto range = std::equal_range(own.begin(), own.end(), canonical(z, k));
                    const uint32_t mine = static_cast<uint32_t>(range.second - range.first), all = count(z);
                    return all > mine ? all - mine : 0;
                };
                // Direction 0 walks the read forward, 1 walks its reverse complement.
                for (int dir = 0; dir < 2; ++dir) {
                    auto at = [&](int i) { return dir ? r[static_cast<size_t>(m - 1 - i)] : f[static_cast<size_t>(i)]; };
                    auto ok = [&](int i) { return valid[static_cast<size_t>(dir ? m - 1 - i : i)] != 0; };
                    for (int i = 0; i + 2 < m; ++i) {
                        if (!ok(i)) continue;
                        const uint32_t a = endOf(at(i));
                        if (a == 0 || a == tipMark) continue;
                        int j = i + 1;
                        while (j < m && ok(j) && !solid(at(j))) ++j;
                        if (j >= m || !ok(j)) continue;
                        const Kmer v = at(j);
                        const uint32_t b = endIndex.get(reverseComplement(v, k));
                        if (b == tipMark) { ++lt; continue; }
                        if (b == 0) { lo.push_back({a, v}); continue; }
                        // Each witness is met once per direction; keep the one that starts at the
                        // smaller end (a palindromic pair a == b is met twice and deduplicated below).
                        if (a > b) continue;
                        Witness w;
                        w.a = a - 1; w.b = b - 1; w.read = static_cast<uint32_t>(rd);
                        for (int p = i; p < j + k; ++p) {
                            const int q = dir ? len - 1 - p : p;
                            const int c = baseAt(q);
                            w.seq.push_back(codeBase(dir ? 3 - c : c));
                        }
                        w.minority = minority;
                        w.survival = 1;
                        const ErrorRates& er = counter.weakErrorRates();
                        auto right = [&](int p) {   // P(base p of the walk is right)
                            const int q = dir ? len - 1 - p : p;
                            if (!er.byQuality) return 1.0 - er.all;
                            const bool good = !whole ? reads.confidentAt(rd, static_cast<uint32_t>(q))
                                : (q < whole->first && reads.confidentAt(rd, static_cast<uint32_t>(q))) ||
                                  (q >= whole->second && reads.confidentAt(rd + 1, static_cast<uint32_t>(len - 1 - q)));
                            return 1.0 - (good ? er.confident : er.other);
                        };
                        for (int p = i + k; p < j; ++p) w.survival *= right(p);   // bases neither flank covers
                        // Outwards from both ends to the first k-mer another fragment shows; the bases
                        // passed on the way rest on this fragment alone.
                        w.flankSurvival = 1;
                        int p0 = i, p1 = j;
                        while (p0 >= 0 && ok(p0) && others(at(p0)) == 0) --p0;
                        while (p1 < m && ok(p1) && others(at(p1)) == 0) ++p1;
                        const int from0 = p0 >= 0 && ok(p0) ? p0 + k : p0 + 1;          // none found: the whole stretch
                        const int to1 = p1 < m && ok(p1) ? p1 : p1 + k - 1;
                        for (int p = from0; p < std::min(i + k, to1); ++p) w.flankSurvival *= right(p);
                        for (int p = std::max(j, i + k); p < to1; ++p) w.flankSurvival *= right(p);
                        lw.push_back(std::move(w));
                        i = j - 1;
                    }
                }
        };
        for (;;) {
            const size_t from = nextRead.fetch_add(kBlock);
            if (from >= reads.size()) break;
            for (size_t rd = from; rd < std::min(reads.size(), from + kBlock); ++rd) look(rd, nullptr);
        }
        MateWords::Whole whole;
        while (molecules) {
            const size_t from = nextPair.fetch_add(kBlock);
            if (from >= reads.pairCount()) break;
            for (size_t i = from; i < std::min(reads.pairCount(), from + kBlock); ++i)
                if (molecules->whole(reads, i, k, whole)) look(2 * i, &whole);
        }
        landTip += lt;
        std::lock_guard<std::mutex> lock(mu);
        wit.insert(wit.end(), lw.begin(), lw.end());
        occ.insert(occ.end(), lo.begin(), lo.end());
        holders.insert(holders.end(), lh.begin(), lh.end());
    });
    ::steady::sort(holders.begin(), holders.end());
    ::steady::sort(occ.begin(), occ.end());
    occ.erase(std::unique(occ.begin(), occ.end()), occ.end());
    stats.landOccupied = occ.size();
    stats.landTip = landTip.load();
    stats.witnesses = wit.size();

    // 3. Joins: distinct fragments per pair of ends and spelled sequence.
    std::map<std::pair<uint32_t, uint32_t>, std::map<std::string, std::vector<const Witness*>>> joins;
    for (Witness& w : wit) joins[{w.a, w.b}][w.seq].push_back(&w);
    std::vector<int> degree(clean.size(), 0);
    for (const auto& j : joins) { ++degree[j.first.first]; if (j.first.first != j.first.second) ++degree[j.first.second]; }
    stats.joins = joins.size();
    Calibration cal;
    cal.solid = static_cast<double>(solidCount.load());
    cal.vacant = static_cast<double>(clean.size());
    cal.landOccupied = static_cast<double>(occ.size());
    cal.proposed = static_cast<double>(joins.size());
    stats.falseShare = std::max(falseShare(cal), counter.weakErrorRates().rawFalseShare);

    auto fragmentsOf = [&](const std::vector<const Witness*>& v) {
        std::vector<uint32_t> id;
        for (const Witness* w : v) id.push_back(fragmentOf(w->read));
        ::steady::sort(id.begin(), id.end());
        return static_cast<int>(std::unique(id.begin(), id.end()) - id.begin());
    };
    auto surest = [](const std::vector<const Witness*>& v) { double p = 0; for (const Witness* w : v) p = std::max(p, w->survival * w->flankSurvival); return p; };
    // TESSERACT_LOCAL_FLOOR: ends that hang together, over an island or over an admitted join.
    std::vector<uint32_t> group(local ? clean.size() : 0);
    for (size_t i = 0; i < group.size(); ++i) group[i] = static_cast<uint32_t>(i);
    auto groupOf = [&](uint32_t e) { while (group[e] != e) e = group[e] = group[group[e]]; return e; };
    auto unite = [&](uint32_t a, uint32_t b) { a = groupOf(a); b = groupOf(b); group[std::max(a, b)] = std::min(a, b); };
    struct Pending { uint32_t end; std::vector<Admitted> words; };
    std::vector<Pending> pending;
    for (const auto& j : joins) {
        // The best-supported sequence; the map order breaks ties the same way on every run (a tie
        // is refused anyway).
        const std::string* seq = nullptr;
        const std::vector<const Witness*>* who = nullptr;
        JoinEvidence e;
        e.fragments = 0;
        for (const auto& s : j.second) {
            const int n = fragmentsOf(s.second);
            if (n > e.fragments || (local && n == e.fragments && surest(s.second) > surest(*who))) { e.rivalFragments = e.fragments; e.fragments = n; seq = &s.first; who = &s.second; }
            else e.rivalFragments = std::max(e.rivalFragments, n);
        }
        for (const auto& s : j.second) e.rivalSameLength = e.rivalSameLength && s.first.size() == seq->size();
        e.sameEnd = j.first.first == j.first.second;
        e.partners = std::max(degree[j.first.first], degree[j.first.second]);
        e.uncovered = std::max(0, static_cast<int>(seq->size()) - 2 * k);
        double survival = 0;     // of the best reader
        // Besides the witness, an end is held by sound fragments, damaged ones, or (its own mate
        // counted twice) nobody. Damaged ones alone are no flank: longer words would tie the join
        // to their version of the sequence behind it.
        auto damagedEnd = [&](uint32_t end) {
            bool hurt = false;
            for (auto it = std::lower_bound(holders.begin(), holders.end(), Holder{end, 0, false});
                 it != holders.end() && it->end == end; ++it) {
                bool own = false;
                for (const Witness* w : *who) own = own || fragmentOf(w->read) == it->fragment;
                if (own) continue;
                if (!it->minority) return false;
                hurt = true;
            }
            return hurt;
        };
        e.minorityRead = true;
        for (const Witness* w : *who) e.minorityRead = e.minorityRead && w->minority;
        e.minorityRead = e.minorityRead || damagedEnd(j.first.first) || damagedEnd(j.first.second);
        double flankSurvival = 0;
        for (const Witness* w : *who) { survival = std::max(survival, w->survival); flankSurvival = std::max(flankSurvival, w->flankSurvival); }
        e.flankRisk = 1.0 - flankSurvival;
        e.errorRate = e.uncovered ? 1.0 - std::pow(survival, 1.0 / e.uncovered) : counter.weakErrorRates().all;
        bool okk = true;
        const std::string rcs = revcomp(*seq);
        for (int strand = 0; strand < 2; ++strand) {
            const std::string& s = strand ? rcs : *seq;
            for (int p = k; p < k + e.uncovered; ++p) {
                const Kmer x = stringToKmer(s.substr(static_cast<size_t>(p - k + 1), static_cast<size_t>(k)), k, okk);
                for (int b = 0; b < 4; ++b) {
                    Kmer y = x;
                    y.w[0] = (y.w[0] & ~uint64_t{3}) | static_cast<uint64_t>(b);
                    if (y != x) e.weakRival = std::max(e.weakRival, static_cast<int>(count(y)));
                }
            }
        }
        const Verdict v = decide(e, stats.falseShare, local);
        ++stats.verdicts[static_cast<int>(v)];
        if (mode == 2) {
            std::fprintf(stderr, "  [weak_kmer_join] k=%d verdict=%s run=%d uncovered=%d fragments=%d rival=%d "
                                 "weak_rival=%d partners=%d flank_risk=%.2e seq=%s\n",
                         k, verdictName(v), static_cast<int>(seq->size()) - k - 1, e.uncovered, e.fragments,
                         e.rivalFragments, e.weakRival, e.partners, e.flankRisk, seq->c_str());
        }
        if (v != Verdict::Admit) continue;
        if (e.flankRisk > 0) ++stats.ownFlank;
        if (local) { unite(j.first.first, j.first.second); pending.push_back({j.first.first, {}}); }
        std::vector<Admitted>& into = local ? pending.back().words : out;
        for (size_t p = 1; p + static_cast<size_t>(k) < seq->size(); ++p) {
            const Kmer x = canonical(stringToKmer(seq->substr(p, static_cast<size_t>(k)), k, okk), k);
            const uint32_t c = counter.countOf(x);
            if (c > 0 && c < cutoff) into.push_back({x, c});
        }
    }
    // 4. TESSERACT_LOCAL_FLOOR: ends that no single read answers. The lone words of two reads that overlap by just under k + 1
    //    bases stand in a row without a solid word between them. From such an end every way over lone words is followed to the
    //    first solid word: when all of them come to one and the same open end, at one distance, and the ways back from there
    //    come to this end only, the two are neighbours by the rule of step 3. Arms of equal length differ in letters only.
    //    The chance joins of step 3 are spread over all proposals, the chains among them.
    if (local) {
        struct Way { uint32_t to = 0; std::string seq; };          // to: 1 + index of the end reached, 0 = none or several
        std::vector<Way> way(clean.size());
        const size_t most = 4 * static_cast<size_t>(reads.maxReadLength());   // work limit: what a few reads can spell
        std::atomic<size_t> nextEnd{0};
        parallel(threads, [&](int) {
            struct Node { Kmer x; uint32_t from, dist; };
            std::vector<Node> node;
            std::map<Kmer, uint32_t> at;
            for (;;) {
                const size_t i = nextEnd.fetch_add(1);
                if (i >= clean.size()) break;
                if (degree[i] != 0) continue;
                node.assign(1, {clean[i], 0, 0});
                at.clear();
                bool sound = true;
                uint32_t last = 0, lastDist = 0;
                Kmer landing;
                for (size_t q = 0; q < node.size() && sound; ++q) {
                    for (int b = 0; b < 4 && sound; ++b) {
                        const Kmer y = pushBack(node[q].x, b, k);
                        const uint32_t c = count(y), d = node[q].dist + 1;
                        if (c == 0) continue;
                        if (c >= cutoff) {
                            if (last == 0 && lastDist == 0) { landing = y; last = static_cast<uint32_t>(q); lastDist = d; }
                            else sound = landing == y && lastDist == d;
                            continue;
                        }
                        const auto it = at.find(y);
                        if (it != at.end()) { sound = node[it->second].dist == d; continue; }
                        at.emplace(y, static_cast<uint32_t>(node.size()));
                        node.push_back({y, static_cast<uint32_t>(q), d});
                        sound = node.size() <= most;
                    }
                }
                if (!sound || lastDist == 0) continue;
                const uint32_t e = endIndex.get(reverseComplement(landing, k));
                if (e == 0 || e == tipMark || e == i + 1) continue;
                std::string tail(1, codeBase(static_cast<int>(landing.w[0] & 3)));
                for (uint32_t q = last; q != 0; q = node[q].from) tail.push_back(codeBase(static_cast<int>(node[q].x.w[0] & 3)));
                way[i].seq = kmerToString(clean[i], k) + std::string(tail.rbegin(), tail.rend());
                way[i].to = e;
            }
        });
        for (size_t i = 0; i < way.size(); ++i) stats.chains += way[i].to > i + 1;
        cal.proposed += static_cast<double>(stats.chains);
        const bool sure = std::max(falseShare(cal), counter.weakErrorRates().rawFalseShare) <= maxFalse();
        for (size_t i = 0; i < way.size(); ++i) {
            if (way[i].to <= i + 1) continue;                      // each pair once, from its smaller end
            const Way& other = way[way[i].to - 1];
            const bool both = other.to == i + 1 && other.seq.size() == way[i].seq.size();
            if (mode == 2) std::fprintf(stderr, "  [weak_kmer_chain] k=%d verdict=%s seq=%s\n", k, !sure ? "false_share" : both ? "admit" : "one_sided", way[i].seq.c_str());
            if (!both || !sure) continue;
            ++stats.chainsAdmitted;
            unite(static_cast<uint32_t>(i), way[i].to - 1);
            pending.push_back({static_cast<uint32_t>(i), {}});
            bool okk = true;
            for (size_t p = 1; p + static_cast<size_t>(k) < way[i].seq.size(); ++p) {
                const Kmer x = canonical(stringToKmer(way[i].seq.substr(p, static_cast<size_t>(k)), k, okk), k);
                const uint32_t c = counter.countOf(x);
                if (c > 0 && c < cutoff) pending.back().words.push_back({x, c});
            }
        }
        // An island is a stepping stone. Islands that only hang on each other hold no thin place of anything: what a deep
        // sample has of them is debris that two reads share. The ends that hang together need one flank of k steps.
        std::vector<char> stone(clean.size(), 0), held(clean.size(), 0);
        for (const auto& s : islands) {
            const uint32_t a = endIndex.get(s.first), b = endIndex.get(s.second);
            stone[a - 1] = 1;
            if (b != 0 && b != tipMark) unite(a - 1, b - 1);
        }
        for (uint32_t i = 0; i < clean.size(); ++i) if (!stone[i]) held[groupOf(i)] = 1;
        for (const Pending& p : pending) {
            if (held[groupOf(p.end)]) out.insert(out.end(), p.words.begin(), p.words.end());
            else ++stats.adrift;
        }
        std::fprintf(stderr, "  k=%-3d [weak_kmer_chain] ends_without_a_read=%zu chains=%zu admit=%zu islands=%zu adrift=%zu\n", k,
                     static_cast<size_t>(std::count(degree.begin(), degree.end(), 0)), stats.chains, stats.chainsAdmitted, islands.size(), stats.adrift);
    }
    ::steady::sort(out.begin(), out.end(), [](const Admitted& a, const Admitted& b) { return a.key < b.key; });
    out.erase(std::unique(out.begin(), out.end(), [](const Admitted& a, const Admitted& b) { return a.key == b.key; }), out.end());
    stats.kmersAdmitted = out.size();
    return out;
}

}  // namespace weakk
}  // namespace ts
