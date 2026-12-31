#include "carry_gate.h"
#include "worker_pool.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <functional>
#include <thread>

#include "counters.h"
#include "graph.h"
#include "kmer.h"
#include "steady_sort.h"
#include "program.h"

namespace ts {

namespace {

enum : uint8_t { kNotSolid = 0, kReadAbsent = 1, kReadSupported = 2 };

constexpr size_t kExamples = size_t{1} << 14;    // of one kind: more take time and say nothing new
template <class T> void evenly(std::vector<T>& v) {
    if (v.size() <= kExamples) return;
    for (size_t i = 0; i < kExamples; ++i) v[i] = v[i * v.size() / kExamples];
    v.resize(kExamples);
}

// Two ends that meet at a fork, and of which the reads lead at least one into another contig (carry_gate.h, LinkExamples::wrong).
// `readsOf`: how many reads show a word (canonical). `most`: so many reads and no more may show any way out of an end.
void forks(const std::vector<std::string>& carry, int k, int shared, uint64_t most, const std::function<uint64_t(const Kmer&)>& readsOf, LinkExamples& out) {
    const size_t K = static_cast<size_t>(k), W = static_cast<size_t>(shared);
    if (shared < 1 || W + 1 >= K) return;
    struct End { Kmer w; uint32_t contig; bool turned, right; };       // the contig, turned or not, ends with w; or with w turned, then it stands right of it
    std::vector<End> ends;
    for (uint32_t c = 0; c < carry.size(); ++c) {
        if (carry[c].size() <= K) continue;
        for (const bool turned : {false, true}) {
            bool ok = false;
            const Kmer first = stringToKmer(turned ? carry[c].substr(0, W) : carry[c].substr(carry[c].size() - W), shared, ok);
            if (!ok) continue;
            const Kmer w = canonical(first, shared);
            // As it stands in the contig: at the end of it, or at its start, which is the end of the contig turned.
            const bool same = w == first;
            ends.push_back({w, c, turned, same == turned});
        }
    }
    ::steady::sort(ends.begin(), ends.end(), [](const End& a, const End& b) {
        return a.w != b.w ? a.w < b.w : a.right != b.right ? a.right < b.right : a.contig != b.contig ? a.contig < b.contig : a.turned < b.turned; });
    const auto textOf = [&](const End& e) {                            // so that it ends (left), or starts (right), with w
        const std::string& c = carry[e.contig];
        const size_t n = std::min(c.size(), W + K);
        const std::string t = e.turned ? c.substr(0, n) : c.substr(c.size() - n);
        return e.turned != e.right ? reverseComplement(t) : t;
    };
    for (size_t from = 0, to; from < ends.size(); from = to) {
        size_t mid = from;
        for (to = from; to < ends.size() && ends[to].w == ends[from].w; ++to) mid += !ends[to].right;
        const size_t nl = mid - from, nr = to - mid;
        if (nl == 0 || nr == 0 || nl + nr < 3 || nl > 4 || nr > 4) continue;     // of a graph there are no more than four letters on a side
        const std::string word = kmerToString(ends[from].w, shared);
        if (reverseComplement(word) == word) continue;          // left and right are the same there
        std::vector<std::string> l, r;
        for (size_t i = from; i < mid; ++i) l.push_back(textOf(ends[i]));
        for (size_t i = mid; i < to; ++i) r.push_back(textOf(ends[i]));
        // By the letter that follows an end: how many reads show it.
        std::vector<std::array<uint64_t, 4>> after(nl), before(nr);
        for (size_t i = 0; i < nl; ++i) { bool ok = false; const Kmer x = stringToKmer(l[i].substr(l[i].size() - K), k, ok); for (int b = 0; b < 4; ++b) after[i][static_cast<size_t>(b)] = ok ? readsOf(canonical(pushBack(x, b, k), k)) : 0; }
        for (size_t j = 0; j < nr; ++j) { bool ok = false; const Kmer x = stringToKmer(r[j].substr(0, K), k, ok); for (int b = 0; b < 4; ++b) before[j][static_cast<size_t>(b)] = ok ? readsOf(canonical(pushFront(x, b, k), k)) : 0; }
        const auto last = [&](size_t i) { return static_cast<size_t>(baseCode(l[i][l[i].size() - W - 1])); };
        const auto next = [&](size_t j) { return static_cast<size_t>(baseCode(r[j][W])); };
        std::vector<char> used(nr, 0);
        for (size_t i = 0; i < nl; ++i) for (size_t j = 0; j < nr; ++j) {
            if (used[j] || after[i][next(j)] > 0 || before[j][last(i)] > 0) continue;
            if (*std::max_element(after[i].begin(), after[i].end()) > most || *std::max_element(before[j].begin(), before[j].end()) > most) continue;
            bool left = false, right = false;
            for (size_t o = 0; o < nr; ++o) left |= o != j && next(o) != next(j) && after[i][next(o)] > 0;
            for (size_t o = 0; o < nl; ++o) right |= o != i && last(o) != last(i) && before[j][last(o)] > 0;
            if (!left && !right) continue;
            LinkText t;
            t.seq = l[i] + r[j].substr(W);
            t.begin = l[i].size() - W;
            t.end = l[i].size();
            out.wrong.push_back(std::move(t));
            const auto& silent = left ? before[j] : after[i];
            out.otherEnd.push_back(left && right ? 2 : *std::max_element(silent.begin(), silent.end()) > 0 ? 1 : 0);
            used[j] = 1;
            break;                                             // an end is an example once
        }
    }
    evenly(out.wrong);
    evenly(out.otherEnd);
}

}  // namespace

CarryGateStats gateCarryOnlyJunctions(const std::vector<std::string>& carry, KmerTable& solid,
                                      int k, uint32_t carryWeight, uint32_t cutoff, int mode,
                                      const CarryJudge& judge, int threads, const LinkQuestion& link) {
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
    const bool asking = kMeta && link.first > 0 && link.first + 2 <= kMaxK && link.shown;
    const size_t classes = asking ? K : 0;                     // the flanks of a run share 0 to K - 2 letters

    // What one group of contigs gives. The groups are put together in the order of the contigs.
    struct Found {
        CarryGateStats st;
        std::vector<Kmer> withheld;   // one entry per withheld occurrence
        std::vector<CarryRun> runs;   // the candidates, and where their k-mers stand in `withheld`
        std::vector<size_t> runStart;
        std::vector<CarryRun> open;   // runs without a competitor whose flanks share few letters
        std::vector<CarryRun> more;   // and those that share more: examples of right links
        std::vector<SharedLetters> shared;
    };
    std::vector<Found> found(groups);
    share(groups, [&](size_t g) {
      CarryGateStats& st = found[g].st;
      std::vector<Kmer>& withheld = found[g].withheld;
      std::vector<CarryRun>& runs = found[g].runs;
      std::vector<size_t>& runStart = found[g].runStart;
      std::vector<SharedLetters>& shared = found[g].shared;
      shared.resize(classes);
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
            // than the carried one have read support? As many reads as the best of them has.
            uint64_t mostLeft = 0, mostRight = 0;
            {
                bool ok = false;
                const Kmer x = stringToKmer(c.substr(i - 1, K), k, ok);
                const int carriedNext = baseCode(c[i - 1 + K]);
                for (int b = 0; ok && b < 4; ++b)
                    if (b != carriedNext) mostLeft = std::max(mostLeft, readCount(canonical(pushBack(x, b, k), k)));
            }
            // Right flank: the k-mer at j+1. Does some predecessor other than the carried one?
            {
                bool ok = false;
                const Kmer z = stringToKmer(c.substr(j + 1, K), k, ok);
                const int carriedPrev = baseCode(c[j]);
                for (int b = 0; ok && b < 4; ++b)
                    if (b != carriedPrev) mostRight = std::max(mostRight, readCount(canonical(pushFront(z, b, k), k)));
            }
            const bool left = mostLeft >= competitorFloor, right = mostRight >= competitorFloor;
            const bool fire = mode >= 2 ? (left && right) : (left || right);
            if (asking) {
                const size_t letters = K - 1 - len;
                SharedLetters& of = shared[letters];
                ++of.runs;
                if (fire) ++of.rival;
                else if (mostLeft + mostRight > 0) ++of.oneRead;
                if (!fire && letters <= static_cast<size_t>(link.first)) found[g].open.push_back({which, i, j, 0, 0});
                else if (!fire && link.weigh) found[g].more.push_back({which, i, j, 0, 0});
            }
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
    std::vector<CarryRun> open, more;
    st.shared.resize(classes);
    for (const Found& f : found) {
        open.insert(open.end(), f.open.begin(), f.open.end());
        more.insert(more.end(), f.more.begin(), f.more.end());
        for (size_t h = 0; h < classes; ++h) { st.shared[h].runs += f.shared[h].runs; st.shared[h].rival += f.shared[h].rival; st.shared[h].oneRead += f.shared[h].oneRead; }
        st.carriedKmers += f.st.carriedKmers; st.readAbsent += f.st.readAbsent; st.runs += f.st.runs; st.runsTooLong += f.st.runsTooLong;
        st.runsNoCompetitor += f.st.runsNoCompetitor; st.candidates += f.st.candidates; st.runsGated += f.st.runsGated;
        for (size_t s : f.runStart) runStart.push_back(withheld.size() + s);
        runs.insert(runs.end(), f.runs.begin(), f.runs.end());
        withheld.insert(withheld.end(), f.withheld.begin(), f.withheld.end());
    }

    const auto lettersOf = [&](const CarryRun& r) { return K - 1 - (r.last - r.first + 1); };
    if (!runs.empty()) {
        const std::vector<char> keep = judge(runs);
        std::vector<Kmer> rest;
        for (size_t r = 0; r < runs.size(); ++r) {
            if (r < keep.size() && keep[r]) { ++st.runsReleased; --st.runsGated; if (asking) ++st.shared[lettersOf(runs[r])].backByJudge; continue; }
            const size_t end = r + 1 < runs.size() ? runStart[r + 1] : withheld.size();
            rest.insert(rest.end(), withheld.begin() + static_cast<long>(runStart[r]), withheld.begin() + static_cast<long>(end));
        }
        withheld.swap(rest);
    }
    if (mode > 0) for (SharedLetters& of : st.shared) of.heldRival = of.rival - of.backByJudge;

    // Runs that nobody contradicts, on so few shared letters that no read need ever have shown the link. Is there one that does?
    if (!open.empty()) {
        const int length = link.first + 2;
        const size_t n = static_cast<size_t>(length);
        // The words of a run: they hold the shared letters, [last + 1, first + K - 1) of the contig, and one more on either side.
        const auto wordsOf = [&](const CarryRun& r, auto&& give) {
            const std::string& c = carry[r.contig];
            const size_t from = r.last, to = r.first + K;      // what each word has to hold, [from, to)
            for (size_t p = to > n ? to - n : 0; p <= from && p + n <= c.size(); ++p) {
                bool ok = false;
                const Kmer x = stringToKmer(c.substr(p, n), length, ok);
                if (ok) give(canonical(x, length));
            }
        };
        std::vector<Kmer> words;
        for (const CarryRun& r : open) wordsOf(r, [&](const Kmer& x) { words.push_back(x); });
        ::steady::sort(words.begin(), words.end());
        words.erase(std::unique(words.begin(), words.end()), words.end());
        const std::vector<uint8_t> by = link.shown(words, length);
        const bool acts = link.act && mode > 0;
        std::vector<CarryRun> rest;                            // shown by nothing
        for (const CarryRun& r : open) {
            uint8_t seen = 0;
            bool before = false;
            wordsOf(r, [&](const Kmer& x) {
                const size_t at = static_cast<size_t>(std::lower_bound(words.begin(), words.end(), x) - words.begin());
                if (at < by.size()) seen |= by[at];
                before = before || (link.settled && std::binary_search(link.settled->begin(), link.settled->end(), x));
            });
            SharedLetters& of = st.shared[lettersOf(r)];
            if (seen & 1) { ++of.backByRead; continue; }
            if (seen) { ++of.backByMates; continue; }
            if (before) { ++of.backByOdds; continue; }
            rest.push_back(r);
        }
        std::vector<uint8_t> back;
        if (link.weigh && acts && !rest.empty()) {
            const auto textOf = [&](const CarryRun& r) {
                const size_t begin = r.last + 1, end = r.first + K - 1, from = begin > K ? begin - K : 0;
                return LinkText{carry[r.contig].substr(from, end + K - from), begin - from, end - from};
            };
            LinkExamples e;
            for (const CarryRun& r : rest) e.asked.push_back(textOf(r));
            if (link.fork > 0) {
                evenly(more);
                for (const CarryRun& r : more) e.right.push_back(textOf(r));
                forks(carry, k, link.fork, competitorFloor - 1, readCount, e);
            }
            back = link.weigh(e);
        }
        std::vector<Kmer> answered;
        for (size_t i = 0; i < rest.size(); ++i) {
            const CarryRun& r = rest[i];
            SharedLetters& of = st.shared[lettersOf(r)];
            if (i < back.size() && back[i]) {
                ++of.backByOdds;
                wordsOf(r, [&](const Kmer& x) { answered.push_back(x); });
                continue;
            }
            ++st.runsUnshown;
            if (!acts) continue;
            ++of.heldUnshown;
            eachKmer(carry[r.contig].substr(r.first, r.last - r.first + K), [&](const Kmer& x) { withheld.push_back(x); });
        }
        if (link.settled && !answered.empty()) {
            link.settled->insert(link.settled->end(), answered.begin(), answered.end());
            ::steady::sort(link.settled->begin(), link.settled->end());
            link.settled->erase(std::unique(link.settled->begin(), link.settled->end()), link.settled->end());
        }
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
