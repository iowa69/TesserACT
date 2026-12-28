#include "carry_gate.h"
#include "worker_pool.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <functional>
#include <thread>

#include "counters.h"
#include "kmer.h"

namespace ts {

namespace {

enum : uint8_t { kNotSolid = 0, kReadAbsent = 1, kReadSupported = 2 };

}  // namespace

CarryGateStats gateCarryOnlyJunctions(const std::vector<std::string>& carry, KmerTable& solid,
                                      int k, uint32_t carryWeight, uint32_t cutoff, int mode,
                                      const CarryJudge& judge, int threads) {
    CarryGateStats st;
    if (k < 2 || k > kMaxK || carryWeight == 0 || carry.empty() || solid.size() == 0) return st;
    const size_t K = static_cast<size_t>(k);
    const size_t nt = static_cast<size_t>(std::max(1, threads));
    // Every item 0..n-1 is worked on by one thread; what an item gives never depends on which.
    auto share = [&](size_t n, const std::function<void(size_t)>& one) {
        std::atomic<size_t> next{0};
        auto run = [&] { for (size_t i = next++; i < n; i = next++) one(i); };
        WorkerPool pool;
        for (size_t t = 1; t < std::min(nt, n); ++t) pool.emplace_back(run);
        run();
        for (auto& t : pool) t.join();
    };

    auto eachKmer = [&](const std::string& c, auto&& give) {
        Kmer fwd = 0, rc = 0;
        int valid = 0;
        for (size_t p = 0; p < c.size(); ++p) {
            const int b = baseCode(c[p]);
            if (b < 0) { valid = 0; fwd = 0; rc = 0; continue; }
            fwd = pushBack(fwd, b, k);
            rc = pushFrontRc(rc, b, k);
            if (++valid >= k) give(fwd < rc ? fwd : rc);
        }
    };
    // Contigs in groups of about equal length.
    std::vector<size_t> group{0};
    {
        size_t total = 0, inGroup = 0;
        for (const std::string& c : carry) total += c.size();
        for (size_t i = 0; i < carry.size(); ++i) {
            inGroup += carry[i].size();
            if (inGroup * nt * 4 >= total || i + 1 == carry.size()) { group.push_back(i + 1); inGroup = 0; }
        }
    }
    const size_t groups = group.size() - 1;
    // How often each word of the table is carried, by its place there. Of the others nobody asks: no read holds them either.
    // The table is larger than any cache: words that are asked one after the other are fetched some at a time.
    constexpr size_t kAhead = 32;
    Counters carried(solid.capacity());
    share(groups, [&](size_t g) {
        std::array<Kmer, kAhead> some;
        size_t n = 0;
        auto settle = [&] {
            for (size_t i = 0; i < n; ++i) solid.prefetchWord(some[i]);
            for (size_t i = 0; i < n; ++i) if (const size_t at = solid.slotOf(some[i]); at < solid.capacity()) carried.add(at);
            n = 0;
        };
        for (size_t i = group[g]; i < group[g + 1]; ++i)
            eachKmer(carry[i], [&](const Kmer& x) { solid.prefetch(some[n] = x); if (++n == kAhead) settle(); });
        settle();
    });
    // Reads' share of the count of the k-mer at this place of the table; 0 when it is not there.
    auto readsAt = [&](size_t at) -> uint64_t {
        if (at >= solid.capacity()) return 0;
        const uint64_t s = solid.countAt(at), w = static_cast<uint64_t>(carryWeight) * carried[at];
        return s > w ? s - w : 0;
    };
    auto readCount = [&](const Kmer& canon) { return readsAt(solid.slotOf(canon)); };
    const uint64_t competitorFloor = std::max<uint64_t>(2, cutoff);

    // What one group of contigs gives. The groups are put together in the order of the contigs.
    struct Found {
        CarryGateStats st;
        std::vector<Kmer> withheld;   // one entry per withheld occurrence
        std::vector<CarryRun> runs;   // the candidates, and where their k-mers stand in `withheld`
        std::vector<size_t> runStart;
    };
    std::vector<Found> found(groups);
    share(groups, [&](size_t g) {
      CarryGateStats& st = found[g].st;
      std::vector<Kmer>& withheld = found[g].withheld;
      std::vector<CarryRun>& runs = found[g].runs;
      std::vector<size_t>& runStart = found[g].runStart;
      std::vector<uint8_t> state;
      std::vector<Kmer> canon;
      for (size_t which = group[g]; which < group[g + 1]; ++which) {
        const std::string& c = carry[which];
        if (c.size() < K) continue;
        const size_t n = c.size() - K + 1;
        state.assign(n, kNotSolid);
        canon.assign(n, Kmer());
        {
            Kmer fwd = 0, rc = 0;
            int valid = 0;
            for (size_t p = 0; p < c.size(); ++p) {
                const int b = baseCode(c[p]);
                if (b < 0) { valid = 0; fwd = 0; rc = 0; continue; }
                fwd = pushBack(fwd, b, k);
                rc = pushFrontRc(rc, b, k);
                if (++valid < k) continue;
                const size_t i = p + 1 - K;
                canon[i] = fwd < rc ? fwd : rc;
                state[i] = kReadSupported;                  // if the table says so
                ++st.carriedKmers;
            }
        }
        for (size_t from = 0; from < n; from += kAhead) {
            const size_t to = std::min(n, from + kAhead);
            std::array<size_t, kAhead> at;
            for (size_t i = from; i < to; ++i) if (state[i] != kNotSolid) solid.prefetch(canon[i]);
            for (size_t i = from; i < to; ++i) if (state[i] != kNotSolid) solid.prefetchWord(canon[i]);
            for (size_t i = from; i < to; ++i) {
                if (state[i] == kNotSolid) continue;
                at[i - from] = solid.slotOf(canon[i]);
                if (at[i - from] < solid.capacity()) carried.prefetch(at[i - from]);
            }
            for (size_t i = from; i < to; ++i) {
                if (state[i] == kNotSolid) continue;
                if (at[i - from] >= solid.capacity()) { state[i] = kNotSolid; continue; }     // below the cutoff: already a break
                if (readsAt(at[i - from]) > 0) continue;
                state[i] = kReadAbsent;
                ++st.readAbsent;
            }
        }

        for (size_t i = 0; i < n;) {
            if (state[i] != kReadAbsent) { ++i; continue; }
            size_t j = i;
            while (j + 1 < n && state[j + 1] == kReadAbsent) ++j;
            const size_t next = j + 1;
            // Interior and flanked on both sides by read-supported k-mers.
            if (i == 0 || j + 1 >= n || state[i - 1] != kReadSupported ||
                state[j + 1] != kReadSupported) {
                i = next;
                continue;
            }
            ++st.runs;
            const size_t len = j - i + 1;
            if (len > K - 1) {
                ++st.runsTooLong;
                i = next;
                continue;
            }
            // Left flank: the k-mer at i-1, read along the contig. Does some successor other
            // than the carried one have read support?
            bool left = false, right = false;
            {
                bool ok = false;
                const Kmer x = stringToKmer(c.substr(i - 1, K), k, ok);
                const int carriedNext = baseCode(c[i - 1 + K]);
                for (int b = 0; ok && b < 4 && !left; ++b) {
                    if (b == carriedNext) continue;
                    if (readCount(canonical(pushBack(x, b, k), k)) >= competitorFloor) left = true;
                }
            }
            // Right flank: the k-mer at j+1. Does some predecessor other than the carried one?
            {
                bool ok = false;
                const Kmer z = stringToKmer(c.substr(j + 1, K), k, ok);
                const int carriedPrev = baseCode(c[j]);
                for (int b = 0; ok && b < 4 && !right; ++b) {
                    if (b == carriedPrev) continue;
                    if (readCount(canonical(pushFront(z, b, k), k)) >= competitorFloor) right = true;
                }
            }
            const bool fire = mode >= 2 ? (left && right) : (left || right);
            if (!fire) {
                ++st.runsNoCompetitor;
                i = next;
                continue;
            }
            ++st.candidates;
            if (mode > 0) {
                if (judge) {
                    runs.push_back({which, i, j, readCount(canon[i - 1]), readCount(canon[j + 1])});
                    runStart.push_back(withheld.size());
                }
                ++st.runsGated;
                for (size_t p = i; p <= j; ++p) withheld.push_back(canon[p]);
            }
            i = next;
        }
      }
    });
    std::vector<Kmer> withheld;
    std::vector<CarryRun> runs;
    std::vector<size_t> runStart;
    for (const Found& f : found) {
        st.carriedKmers += f.st.carriedKmers; st.readAbsent += f.st.readAbsent; st.runs += f.st.runs; st.runsTooLong += f.st.runsTooLong;
        st.runsNoCompetitor += f.st.runsNoCompetitor; st.candidates += f.st.candidates; st.runsGated += f.st.runsGated;
        for (size_t s : f.runStart) runStart.push_back(withheld.size() + s);
        runs.insert(runs.end(), f.runs.begin(), f.runs.end());
        withheld.insert(withheld.end(), f.withheld.begin(), f.withheld.end());
    }

    if (!runs.empty()) {
        const std::vector<char> keep = judge(runs);
        std::vector<Kmer> rest;
        for (size_t r = 0; r < runs.size(); ++r) {
            if (r < keep.size() && keep[r]) { ++st.runsReleased; --st.runsGated; continue; }
            const size_t end = r + 1 < runs.size() ? runStart[r + 1] : withheld.size();
            rest.insert(rest.end(), withheld.begin() + static_cast<long>(runStart[r]), withheld.begin() + static_cast<long>(end));
        }
        withheld.swap(rest);
    }
    for (const Kmer& x : withheld) {
        const uint32_t s = solid.get(x);
        if (s == 0) continue;
        const uint32_t reduced = s > carryWeight ? s - carryWeight : 0;
        if (reduced < cutoff || reduced == 0) {
            solid.erase(x);
            ++st.kmersWithheld;
        } else {
            solid.put(x, reduced);
        }
    }
    return st;
}

}  // namespace ts
