#include "graph.h"
#include "envflags.h"
#include "dm_audit.h"
#include "ledger.h"
#include "selfcal.h"
#include "v18_flags.h"

#include "util.h"
#include "second_layer_parallel.h"
#include "steady_sort.h"
#include "program.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <limits>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <unordered_map>
#include <unordered_set>

namespace ts {

std::string reverseComplement(const std::string& s) {
    std::string out(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[s.size() - 1 - i];
        switch (c) {
            case 'A': out[i] = 'T'; break;
            case 'C': out[i] = 'G'; break;
            case 'G': out[i] = 'C'; break;
            case 'T': out[i] = 'A'; break;
            default:  out[i] = 'N'; break;
        }
    }
    return out;
}

double sequenceIdentity(const std::string& a, const std::string& b, int maxBand) {
    const int n = static_cast<int>(a.size());
    const int m = static_cast<int>(b.size());
    if (n == 0 && m == 0) return 1.0;
    if (n == 0 || m == 0) return 0.0;
    if (std::abs(n - m) > maxBand) return 0.0;

    const int band = std::max(maxBand, std::abs(n - m)) + 1;
    // Banded Levenshtein: only |i-j| <= band is ever reachable within the
    // distance budget, so two rows of width 2*band+1 are enough.
    const int width = 2 * band + 1;
    std::vector<int> prev(static_cast<size_t>(width), INT32_MAX / 2);
    std::vector<int> cur(static_cast<size_t>(width), INT32_MAX / 2);

    auto at = [band](int j, int i) { return j - i + band; };

    for (int j = 0; j <= std::min(m, band); ++j) prev[static_cast<size_t>(at(j, 0))] = j;

    for (int i = 1; i <= n; ++i) {
        std::fill(cur.begin(), cur.end(), INT32_MAX / 2);
        const int lo = std::max(0, i - band);
        const int hi = std::min(m, i + band);
        for (int j = lo; j <= hi; ++j) {
            int best = INT32_MAX / 2;
            if (j > 0) {
                int idx = at(j - 1, i);
                if (idx >= 0 && idx < width) best = std::min(best, cur[static_cast<size_t>(idx)] + 1);
            }
            int idxUp = at(j, i - 1);
            if (idxUp >= 0 && idxUp < width) best = std::min(best, prev[static_cast<size_t>(idxUp)] + 1);
            if (j > 0) {
                int idxDiag = at(j - 1, i - 1);
                if (idxDiag >= 0 && idxDiag < width) {
                    int cost = (a[static_cast<size_t>(i - 1)] == b[static_cast<size_t>(j - 1)]) ? 0 : 1;
                    best = std::min(best, prev[static_cast<size_t>(idxDiag)] + cost);
                }
            }
            if (j == 0) best = std::min(best, i);
            cur[static_cast<size_t>(at(j, i))] = best;
        }
        prev.swap(cur);
    }
    int idx = at(m, n);
    if (idx < 0 || idx >= width) return 0.0;
    int dist = prev[static_cast<size_t>(idx)];
    int denom = std::max(n, m);
    if (denom == 0) return 1.0;
    double id = 1.0 - static_cast<double>(dist) / static_cast<double>(denom);
    return id < 0 ? 0 : id;
}

namespace {

// sequenceIdentity(a, b, maxBand) >= least, without measuring how far apart two different sequences are: after d edits
// only the furthest place on every diagonal counts, and it ends where d is more than `least` allows.
bool identityAtLeast(const std::string& a, const std::string& b, int maxBand, double least) {
    const int n = static_cast<int>(a.size()), m = static_cast<int>(b.size()), longer = std::max(n, m);
    auto enough = [&](int d) { return 1.0 - static_cast<double>(d) / static_cast<double>(longer) >= least; };
    int limit = std::max(0, static_cast<int>((1.0 - least) * longer)) + 2;
    while (limit > 0 && !enough(limit)) --limit;
    if (n == 0 || m == 0 || !(least > 0) || limit > maxBand || !enough(limit)) return sequenceIdentity(a, b, maxBand) >= least;
    if (std::abs(n - m) > limit) return false;
    // at[limit + 1 + x]: letters of `a` read on the diagonal x, letters of `a` less letters of `b`
    constexpr int kNone = -(1 << 29);
    std::vector<int> at(static_cast<size_t>(2 * limit + 3), kNone), next(at);
    for (int d = 0; d <= limit; ++d) {
        for (int x = -d; x <= d; ++x) {
            const size_t i = static_cast<size_t>(limit + 1 + x);
            int p = d == 0 ? 0 : std::max(at[i] + 1, std::max(at[i - 1] + 1, at[i + 1]));   // another letter, one more in a, one more in b
            p = std::min(p, std::min(n, m + x));
            if (p < 0 || p < x) { next[i] = kNone; continue; }
            while (p < n && p - x < m && a[static_cast<size_t>(p)] == b[static_cast<size_t>(p - x)]) ++p;
            if (p == n && p - x == m) return true;
            next[i] = p;
        }
        at.swap(next);
    }
    return false;
}

}  // namespace

// ---------------------------------------------------------------------------
// Construction
// ---------------------------------------------------------------------------

namespace {

// Sorts different items on all threads: parts on their own, then neighbours merged. With no two items equal there is one right order.
template <class T>
void sortShared(std::vector<T>& v, int threads) {
    size_t parts = 1;
    while (parts < static_cast<size_t>(std::max(1, threads)) && v.size() / parts > 4096) parts *= 2;
    auto at = [&](size_t p) { return v.begin() + static_cast<std::ptrdiff_t>(v.size() * p / parts); };
    secondlayer::parallel(parts, threads, [&](size_t p) { ::steady::sort(at(p), at(p + 1)); });
    for (size_t step = 1; step < parts; step *= 2)
        secondlayer::parallel(parts / (2 * step), threads, [&](size_t p) { std::inplace_merge(at(2 * p * step), at((2 * p + 1) * step), at((2 * p + 2) * step)); });
}

}  // namespace

UnitigGraph UnitigGraph::build(const KmerTable& solid, int k, int threads) {
    UnitigGraph g;
    g.k_ = k;
    g.threads_ = threads;
    if (solid.size() == 0) return g;
    using secondlayer::parallel;
    util::Timer phaseTimer;

    // Work on the table is shared out in stretches of its places. What is collected from them is sorted by the word:
    // where two colliding words stand depends on which was put in first, which the counter does not fix, and every
    // later decision -- node ids, which orientation of a unitig is stored, the sweep order of the greedy
    // simplifications -- follows from the order of the unitigs.
    const size_t capacity = solid.capacity();
    constexpr size_t kPart = size_t{1} << 14;
    const size_t parts = (capacity + kPart - 1) / kPart;
    auto eachWord = [&](size_t part, auto&& give) {
        for (size_t i = part * kPart, end = std::min(capacity, i + kPart); i < end; ++i) {
            solid.prefetchAt(i + 16);
            if (solid.countAt(i) != 0) give(i, solid.keyAt(i));
        }
    };

    // The neighbours of every word, one byte per place: bit b, base b can follow the word; bit 4 + b, base b can stand
    // before it. For the reverse complement the same byte is read crosswise.
    std::vector<uint8_t> around(capacity, 0);
    parallel(parts, threads, [&](size_t part) {
        constexpr size_t kAhead = 16;   // words whose neighbours are fetched together
        size_t place[kAhead], n = 0;
        Kmer near[kAhead][8];
        auto settle = [&]() {
            for (size_t j = 0; j < n; ++j) for (int b = 0; b < 8; ++b) solid.prefetchWord(near[j][b]);
            for (size_t j = 0; j < n; ++j) {
                uint8_t bits = 0;
                for (int b = 0; b < 8; ++b) if (solid.contains(near[j][b])) bits = static_cast<uint8_t>(bits | 1u << b);
                around[place[j]] = bits;
            }
            n = 0;
        };
        eachWord(part, [&](size_t i, const Kmer& fwd) {
            const Kmer rev = reverseComplement(fwd, k);
            place[n] = i;
            for (int b = 0; b < 4; ++b) {
                const Kmer after = pushBack(fwd, b, k), afterRc = pushFrontRc(rev, b, k);
                const Kmer before = pushFront(fwd, b, k), beforeRc = pushBack(rev, 3 - b, k);
                near[n][b] = after < afterRc ? after : afterRc;
                near[n][4 + b] = before < beforeRc ? before : beforeRc;
                solid.prefetch(near[n][b]);
                solid.prefetch(near[n][4 + b]);
            }
            if (++n == kAhead) settle();
        });
        settle();
    });
    const double tNeighbours = phaseTimer.elapsed();

    // A word read in one direction, with its place in the table.
    struct Step {
        Kmer x, rc;
        size_t place = 0;
        bool forward = true;   // x is the canonical word
        const Kmer& key() const { return forward ? x : rc; }
    };
    auto unplaced = [](const Kmer& x, const Kmer& rc) {
        Step s;
        s.x = x;
        s.rc = rc;
        s.forward = !(rc < x);
        return s;
    };
    auto stepOf = [&](const Kmer& x, const Kmer& rc) {
        Step s = unplaced(x, rc);
        s.place = solid.slotOf(s.key());
        return s;
    };
    static constexpr uint8_t kCrosswise[16] = {0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15};   // bit b to bit 3 - b
    static constexpr int8_t kOnly[16] = {-1, 0, 1, -1, 2, -1, -1, -1, 3, -1, -1, -1, -1, -1, -1, -1};      // the only bit set, or -1
    auto after = [&](const Step& s) { const uint8_t a = around[s.place]; return s.forward ? a & 15 : kCrosswise[a >> 4]; };
    auto before = [&](const Step& s) { const uint8_t a = around[s.place]; return s.forward ? a >> 4 : kCrosswise[a & 15]; };
    auto pushed = [&](const Step& s, int b) { return stepOf(pushBack(s.x, b, k), pushFrontRc(s.rc, b, k)); };
    // The word that alone follows s and that s alone precedes: a unitig goes on there.
    auto goesOn = [&](const Step& s, Step& next) {
        const int b = kOnly[after(s)];
        if (b < 0) return false;
        next = pushed(s, b);
        return kOnly[before(next)] >= 0;
    };

    // A word starts a unitig unless it is entered from a unique predecessor that itself continues uniquely into it.
    struct Start {
        Kmer word;        // canonical
        uint8_t orient;   // 1: the unitig starts with its reverse complement
        bool operator<(const Start& o) const { return word == o.word ? orient < o.orient : word < o.word; }
    };
    std::vector<Start> starts;
    {
        std::vector<std::vector<Start>> found(parts);
        parallel(parts, threads, [&](size_t part) {
            struct Asked { Start start; Step before; };      // the only word that can stand before it
            std::array<Asked, 32> asked;
            size_t n = 0;
            auto settle = [&]() {
                for (size_t j = 0; j < n; ++j) solid.prefetchWord(asked[j].before.key());
                for (size_t j = 0; j < n; ++j) { Step& s = asked[j].before; s.place = solid.slotOf(s.key()); __builtin_prefetch(&around[s.place]); }
                for (size_t j = 0; j < n; ++j) if (kOnly[after(asked[j].before)] < 0) found[part].push_back(asked[j].start);
                n = 0;
            };
            eachWord(part, [&](size_t i, const Kmer& fwd) {
                const Kmer rev = reverseComplement(fwd, k);
                for (uint8_t orient = 0; orient < 2; ++orient) {
                    Step s;
                    s.x = orient == 0 ? fwd : rev;
                    s.rc = orient == 0 ? rev : fwd;
                    s.forward = orient == 0;
                    s.place = i;
                    const int b = kOnly[before(s)];
                    if (b < 0) { found[part].push_back({fwd, orient}); continue; }
                    asked[n] = {{fwd, orient}, unplaced(pushFront(s.x, b, k), pushBack(s.rc, 3 - b, k))};
                    solid.prefetch(asked[n].before.key());
                    if (++n == asked.size()) settle();
                }
            });
            settle();
        });
        size_t n = 0;
        for (const auto& f : found) n += f.size();
        starts.reserve(n);
        for (auto& f : found) starts.insert(starts.end(), f.begin(), f.end());
    }
    sortShared(starts, threads);
    const double tStarts = phaseTimer.elapsed();

    // The walk parallelises exactly, because the walks are disjoint by construction. A step is only taken from
    // `cur` to `nxt` when `cur` has one successor and `nxt` one predecessor, which makes `nxt` not a start; so no
    // other walk begins there, and any walk reaching it must have come through `cur` and is therefore this one.
    //
    // A walk can only close on itself by turning round. It cannot come back to a word in the direction it was read:
    // that word has one predecessor, so the walk would have come back to that one before, and so on down to the start,
    // which has no such predecessor. And if it comes to the reverse of a word it has read, the word after that one is the
    // reverse of the last word: so it is the last word itself, or the one before it (when the last is its own reverse).
    //
    // Every unitig is walked from both ends, and the walk that stands second in the order of the starts is dropped. The
    // other end is a start unless the walk ended by turning round, and the walk from there reads the same words backwards.
    // A word that is its own reverse starts the same walk twice.
    std::vector<Unitig> walked(starts.size());
    std::vector<uint32_t> walkedKmers(starts.size(), 0);   // 0: dropped
    std::atomic<size_t> nextStart{0};
    parallel(static_cast<size_t>(std::max(1, threads)), threads, [&](size_t) {
        // Every step looks up a word in a table that is larger than any cache. A thread takes several walks at a time and turns to the next one
        // while the memory for the step of this one is on its way.
        struct Walk {
            size_t s = 0, last = 0;      // its start; the place of the word before cur
            Step cur, nxt;
            std::string seq;
            double covSum = 0;
            uint32_t nk = 0;
            int stage = 0;               // of the step to nxt: 0 its slot is asked for, 1 its letters too, 2 what stands around it
        };
        // Starts the step from w.cur; false if the walk ends there.
        auto step = [&](Walk& w) {
            const int b = kOnly[after(w.cur)];
            if (b < 0) return false;
            w.nxt = unplaced(pushBack(w.cur.x, b, k), pushFrontRc(w.cur.rc, b, k));
            solid.prefetch(w.nxt.key());
            w.stage = 0;
            return true;
        };
        auto finish = [&](Walk& w, bool turned) {
            const Step& cur = w.cur;
            if (!turned) {
                const Start other = cur.rc < cur.x ? Start{cur.rc, 0} : Start{cur.x, static_cast<uint8_t>(cur.x == cur.rc ? 0 : 1)};
                if (other < starts[w.s]) return;
            }
            walked[w.s].seq.assign(w.seq.data(), w.seq.size());
            walked[w.s].coverage = w.covSum / static_cast<double>(w.nk);
            walkedKmers[w.s] = w.nk;
        };
        // The next walk that takes a step; false when there is none left.
        auto begin = [&](Walk& w) {
            for (;;) {
                w.s = nextStart.fetch_add(1, std::memory_order_relaxed);
                if (w.s >= starts.size()) return false;
                const Start& from = starts[w.s];
                const Kmer rev = reverseComplement(from.word, k);
                if (from.orient == 1 && rev == from.word) continue;
                w.cur = from.orient == 0 ? stepOf(from.word, rev) : stepOf(rev, from.word);
                w.last = w.cur.place;
                w.seq = kmerToString(w.cur.x, k);
                w.covSum = static_cast<double>(solid.countAt(w.cur.place));
                w.nk = 1;
                if (step(w)) return true;
                finish(w, false);
            }
        };
        std::vector<Walk> walks(16);
        size_t n = 0;
        while (n < walks.size() && begin(walks[n])) ++n;
        while (n > 0) {
            for (size_t i = 0; i < n;) {
                Walk& w = walks[i];
                if (w.stage == 0) { solid.prefetchWord(w.nxt.key()); w.stage = 1; ++i; continue; }
                if (w.stage == 1) { w.nxt.place = solid.slotOf(w.nxt.key()); __builtin_prefetch(&around[w.nxt.place]); w.stage = 2; ++i; continue; }
                bool goes = kOnly[before(w.nxt)] >= 0;
                const bool turned = goes && (w.nxt.place == w.cur.place || w.nxt.place == w.last);
                if (goes && !turned) {
                    w.seq += codeBase(lowBase(w.nxt.x));
                    w.last = w.cur.place;
                    w.cur = w.nxt;
                    w.covSum += static_cast<double>(solid.countAt(w.cur.place));
                    ++w.nk;
                    goes = step(w);
                }
                if (goes && !turned) { ++i; continue; }
                finish(w, turned);
                if (begin(w)) { ++i; continue; }
                if (--n > i) std::swap(walks[i], walks[n]);
            }
        }
    });
    size_t placedKmers = 0, kept = 0;
    for (const uint32_t n : walkedKmers) { placedKmers += n; kept += n != 0; }
    g.nodes.reserve(kept);
    for (size_t s = 0; s < walked.size(); ++s) if (walkedKmers[s] != 0) g.nodes.push_back(std::move(walked[s]));
    std::vector<Unitig>().swap(walked);

    // Whatever remains lies on a cycle where every k-mer has in-degree and
    // out-degree 1, so no start exists; break each such cycle arbitrarily.
    // Emitted unitigs partition the solid set, so anything left over shows up
    // as a shortfall in the k-mer count -- and when there is none, which is the
    // usual case for a single genome, the marking pass this needs is skipped entirely.
    if (placedKmers < solid.size()) {
        std::vector<std::atomic<uint64_t>> visited(capacity / 64 + 1);   // one bit per place
        auto visit = [&](size_t place) { visited[place >> 6].fetch_or(uint64_t{1} << (place & 63), std::memory_order_relaxed); };
        auto wasVisited = [&](size_t place) { return ((visited[place >> 6].load(std::memory_order_relaxed) >> (place & 63)) & 1) != 0; };
        parallel(g.nodes.size(), threads, [&](size_t u) {
            Kmer fwd = 0, rc = 0;
            const std::string& seq = g.nodes[u].seq;
            for (size_t p = 0; p < seq.size(); ++p) {
                const int b = baseCode(seq[p]);
                fwd = pushBack(fwd, b, k);
                rc = pushFrontRc(rc, b, k);
                if (p + 1 >= static_cast<size_t>(k)) visit(solid.slotOf(fwd < rc ? fwd : rc));
            }
        });
        std::vector<std::vector<Kmer>> found(parts);
        parallel(parts, threads, [&](size_t part) { eachWord(part, [&](size_t i, const Kmer& x) { if (!wasVisited(i)) found[part].push_back(x); }); });
        std::vector<Kmer> left;
        for (const auto& f : found) left.insert(left.end(), f.begin(), f.end());
        sortShared(left, threads);
        for (const Kmer& start : left) {
            Step cur = stepOf(start, reverseComplement(start, k)), nxt;
            if (wasVisited(cur.place)) continue;
            Unitig u;
            u.seq = kmerToString(start, k);
            visit(cur.place);
            double covSum = static_cast<double>(solid.countAt(cur.place));
            size_t nk = 1;
            while (goesOn(cur, nxt) && !wasVisited(nxt.place)) {
                u.seq += codeBase(lowBase(nxt.x));
                cur = nxt;
                visit(cur.place);
                covSum += static_cast<double>(solid.countAt(cur.place));
                ++nk;
            }
            u.coverage = covSum / static_cast<double>(nk);
            g.nodes.push_back(std::move(u));
        }
    }

    const double tWalk = phaseTimer.elapsed();

    // ---- link the unitigs ----
    std::unordered_map<Kmer, std::pair<uint32_t, uint8_t>, KmerHasher> entry;
    entry.reserve(g.nodes.size() * 2);
    std::vector<std::array<Step, 2>> leaving(g.nodes.size());   // the word that runs out of either end
    parallel(g.nodes.size(), threads, [&](size_t i) {
        const std::string& s = g.nodes[i].seq;
        bool ok = false;
        const Kmer first = stringToKmer(s, k, ok), last = stringToKmer(s.substr(s.size() - static_cast<size_t>(k)), k, ok);
        leaving[i] = {stepOf(reverseComplement(first, k), first), stepOf(last, reverseComplement(last, k))};
    });
    for (uint32_t i = 0; i < g.nodes.size(); ++i) {
        entry.emplace(leaving[i][0].rc, std::make_pair(i, static_cast<uint8_t>(0)));
        entry.emplace(leaving[i][1].rc, std::make_pair(i, static_cast<uint8_t>(1)));
    }
    std::vector<std::array<Link, 8>> met(g.nodes.size());       // four per end, by the base that follows
    std::vector<uint8_t> meets(g.nodes.size(), 0);
    parallel(g.nodes.size(), threads, [&](size_t i) {
        for (size_t e = 0; e < 2; ++e) {
            const int out = after(leaving[i][e]);
            for (int b = 0; b < 4; ++b) {
                if (!((out >> b) & 1)) continue;
                const auto it = entry.find(pushBack(leaving[i][e].x, b, k));
                if (it == entry.end()) continue;
                const size_t at = e * 4 + static_cast<size_t>(b);
                met[i][at] = Link{it->second.first, it->second.second};
                meets[i] = static_cast<uint8_t>(meets[i] | 1u << at);
            }
        }
    });
    for (uint32_t i = 0; i < g.nodes.size(); ++i)
        for (const int e : {1, 0})
            for (size_t at = static_cast<size_t>(e) * 4, b = 0; b < 4; ++b, ++at)
                if ((meets[i] >> at) & 1) g.addLink(i, e, met[i][at].to, met[i][at].toEnd);

    if (env::present("TESSERACT_GRAPH_PHASES")) {
        const double tLink = phaseTimer.elapsed();
        std::fprintf(stderr,
                     "      [graph k=%d] neighbours %.2fs  starts %.2fs  walk %.2fs  link %.2fs\n",
                     k, tNeighbours, tStarts - tNeighbours, tWalk - tStarts, tLink - tWalk);
    }
    return g;
}

// ---------------------------------------------------------------------------
// Link maintenance
// ---------------------------------------------------------------------------

void UnitigGraph::addLink(uint32_t u, int ue, uint32_t v, int ve) {
    Link a{v, static_cast<uint8_t>(ve)};
    auto& lu = nodes[u].ends[ue];
    if (std::find(lu.begin(), lu.end(), a) == lu.end()) lu.push_back(a);

    Link b{u, static_cast<uint8_t>(ue)};
    auto& lv = nodes[v].ends[ve];
    if (std::find(lv.begin(), lv.end(), b) == lv.end()) lv.push_back(b);
}

void UnitigGraph::unlink(uint32_t u, int ue, uint32_t v, int ve) {
    auto rm = [](std::vector<Link>& vec, Link target) {
        vec.erase(std::remove(vec.begin(), vec.end(), target), vec.end());
    };
    rm(nodes[u].ends[ue], Link{v, static_cast<uint8_t>(ve)});
    rm(nodes[v].ends[ve], Link{u, static_cast<uint8_t>(ue)});
}

void UnitigGraph::deleteNode(uint32_t u) {
    if (nodes[u].deleted) return;
    for (int e = 0; e < 2; ++e) {
        // Copy: unlink mutates the vector being iterated.
        std::vector<Link> links = nodes[u].ends[e];
        for (const Link& l : links) unlink(u, e, l.to, l.toEnd);
    }
    nodes[u].ends[0].clear();
    nodes[u].ends[1].clear();
    nodes[u].deleted = true;
}

void UnitigGraph::removeDeleted() {
    std::vector<uint32_t> remap(nodes.size(), UINT32_MAX);
    uint32_t next = 0;
    for (uint32_t i = 0; i < nodes.size(); ++i) {
        if (!nodes[i].deleted) remap[i] = next++;
    }
    std::vector<Unitig> kept;
    kept.reserve(next);
    for (uint32_t i = 0; i < nodes.size(); ++i) {
        if (nodes[i].deleted) continue;
        Unitig u = std::move(nodes[i]);
        for (int e = 0; e < 2; ++e) {
            std::vector<Link> fixed;
            fixed.reserve(u.ends[e].size());
            for (const Link& l : u.ends[e]) {
                if (remap[l.to] != UINT32_MAX) fixed.push_back(Link{remap[l.to], l.toEnd});
            }
            u.ends[e].swap(fixed);
        }
        kept.push_back(std::move(u));
    }
    nodes.swap(kept);
}

std::string UnitigGraph::oriented(uint32_t u, int orient) const {
    return orient == 0 ? nodes[u].seq : reverseComplement(nodes[u].seq);
}

// ---------------------------------------------------------------------------
// Compaction
// ---------------------------------------------------------------------------

bool UnitigGraph::mergeInto(uint32_t u, int ue) {
    Unitig& U = nodes[u];
    if (U.deleted || U.ends[ue].size() != 1) return false;
    const Link l = U.ends[ue][0];
    const uint32_t v = l.to;
    const int ve = l.toEnd;
    if (v == u) return false;                       // self loop
    if (nodes[v].deleted) return false;
    if (nodes[v].ends[ve].size() != 1) return false;   // v is a branch point

    Unitig& V = nodes[v];
    const size_t ov = static_cast<size_t>(k_ - 1);
    // Orient v so its attaching end faces u, then splice off the shared (k-1)
    // overlap.
    const std::string vs = (ve == 0) ? V.seq : reverseComplement(V.seq);

    const size_t nkU = U.seq.size() >= static_cast<size_t>(k_) ? U.seq.size() - static_cast<size_t>(k_) + 1 : 1;
    const size_t nkV = V.seq.size() >= static_cast<size_t>(k_) ? V.seq.size() - static_cast<size_t>(k_) + 1 : 1;
    const double newCov = (U.coverage * static_cast<double>(nkU) + V.coverage * static_cast<double>(nkV)) /
                          static_cast<double>(nkU + nkV);

    // The far end of v becomes the new far end of the merged unitig.
    const int vFar = 1 - ve;
    std::vector<Link> vFarLinks = V.ends[vFar];

    if (ue == 1) {
        U.seq += vs.substr(ov);
    } else {
        // Entering u's 5' end: orient v so its 3' end meets u, then prepend.
        const std::string head = (ve == 1) ? V.seq : reverseComplement(V.seq);
        U.seq = head.substr(0, head.size() - ov) + U.seq;
    }
    U.coverage = newCov;

    // Detach v entirely, then reattach its far-end links to u's merged end.
    for (const Link& fl : vFarLinks) unlink(v, vFar, fl.to, fl.toEnd);
    unlink(u, ue, v, ve);
    V.deleted = true;
    V.ends[0].clear();
    V.ends[1].clear();

    for (const Link& fl : vFarLinks) {
        if (fl.to == v) {
            // Only a hairpin (v.vFar -> v.vFar) reaches here: a link from v's far end to its
            // attaching end ve would have made ve a branch point, refused above. v's far end
            // is now u's end ue, so that is where the hairpin belongs (fix 28).
            if (keepHairpins_ && fl.toEnd == vFar) {
                addLink(u, ue, u, ue);
                ++hairpinsKept_;
            } else {
                ++hairpinsDropped_;   // release behaviour: it dies with v
            }
            continue;
        }
        addLink(u, ue, fl.to, fl.toEnd);
    }
    return true;
}

size_t UnitigGraph::compact() {
    size_t merged = 0;
    bool progress = true;
    while (progress) {
        progress = false;
        for (uint32_t u = 0; u < nodes.size(); ++u) {
            if (nodes[u].deleted) continue;
            for (int e = 0; e < 2; ++e) {
                while (mergeInto(u, e)) { ++merged; progress = true; }
            }
        }
    }
    if (merged) removeDeleted();
    return merged;
}

// ---------------------------------------------------------------------------
// Simplification
// ---------------------------------------------------------------------------

size_t UnitigGraph::removeTips(size_t maxLen, double covRatio, size_t absLen,
                              double absCovBound) {
    size_t removed = 0;
    const size_t lenCap = std::max(maxLen, absLen);
    const bool absBranch = absLen > 0 && absCovBound > 0;
    // v1.8 SC (TESSERACT_STRAND_TIPS). Additive mode with the gate closed: the strand rule adds and keeps nothing.
    selfcal::Rung* const sct = (sc_ && sc_->tips() && (!sc_->cfg().additive || sc_->errorsOn())) ? sc_ : nullptr;
    std::vector<uint32_t> order;
    if (sc_) sc_->setPass("removeTips");
    order.reserve(nodes.size());
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (!nodes[u].deleted && nodes[u].seq.size() <= lenCap) order.push_back(u);
    }
    // Shortest first, so clipping a tip exposes the next one within the same pass instead
    // of deferring it a round. SPAdes orders by LengthComparator and re-queues neighbours;
    // this is the cheap approximation. Only applied with the absolute branch on, so the
    // shipped path keeps its index order and stays reproducible.
    if (absBranch) {
        ::steady::sort(order.begin(), order.end(),
                  [this](uint32_t a, uint32_t b) { return nodes[a].seq.size() < nodes[b].seq.size(); });
    }

    for (uint32_t u : order) {
        Unitig& U = nodes[u];
        if (U.deleted || U.seq.size() > lenCap) continue;

        int dead;
        if (U.ends[0].empty() && !U.ends[1].empty()) dead = 0;
        else if (U.ends[1].empty() && !U.ends[0].empty()) dead = 1;
        else continue;

        const int att = 1 - dead;
        if (U.ends[att].size() != 1) continue;
        const Link l = U.ends[att][0];
        if (l.to == u) continue;

        // The tip only matters if the junction offers a better alternative.
        double bestAlt = 0;
        size_t alts = 0;
        uint32_t bestSib = l.to;
        int bestSibEnd = l.toEnd;   // v1.8 SC: the end of the best sibling that faces the junction
        for (const Link& sib : nodes[l.to].ends[l.toEnd]) {
            if (sib.to == u) continue;
            ++alts;
            if (nodes[sib.to].coverage > bestAlt || alts == 1) { bestSib = sib.to; bestSibEnd = sib.toEnd; }
            bestAlt = std::max(bestAlt, nodes[sib.to].coverage);
        }
        if (alts == 0) continue;

        // Relative: the junction has a better alternative. The +1 matches SPAdes'
        // RelativeCoverageTipCondition, which compares against (maxCompetitor + 1) so that
        // a competitor at zero cannot make every tip look strong.
        const double altRef = absBranch ? bestAlt + 1.0 : bestAlt;
        const bool relClip = U.seq.size() <= maxLen && U.coverage < covRatio * altRef;
        bool clip = relClip;
        std::string strandWhy, keepRow;
        bool strandKept = false;
        if (sct && U.seq.size() <= maxLen) {
            // v1.8 SC: a balanced tip is not cut by the coverage rule (above the floor); a one-strand tip may
            // go above the tip ratio, up to the cap.
            const double tr = altRef > 0 ? U.coverage / altRef : 1e9;
            if ((relClip && tr > sct->cfg().floorRatio) || (!relClip && tr <= sct->tipCapNow())) {
                const std::vector<std::pair<uint32_t, int>> arm{{u, 0}};
                const std::vector<std::pair<uint32_t, int>> keptSteps{{bestSib, bestSibEnd}};
                const selfcal::Call call = sct->call(*this, arm, &keptSteps, sct->keptWindow());
                const char* why = "";
                const selfcal::Act act = sct->tipAct(call, tr, relClip, &why);
                if (act == selfcal::Act::Keep) {
                    clip = false;
                    strandKept = true;
                    keepRow = std::string(why) + " " + call.note();
                } else if (act == selfcal::Act::Clip) {
                    clip = true;
                    strandWhy = std::string(why) + " " + call.note();
                }
            }
        }

        // Absolute: short enough and thin enough that no competitor need be consulted.
        if (!clip && absBranch && U.seq.size() <= absLen && U.coverage <= absCovBound) {
            clip = true;
        }
        if (strandKept) {
            // counted and written only when the tip really stays: the absolute rule is not the strand rule's to veto
            if (clip) { if (sct->tip.strandKeep) --sct->tip.strandKeep; }
            else if (ledger::enabled()) ledgerRow("tip_strand", u, bestAlt, altRef > 0 ? U.coverage / altRef : ledger::kNA, "keep", keepRow.c_str());
        }
        if (clip) {
            if (sc_ && sc_->dumping()) {   // debug dump (SC-9): every removed tip, whoever decided
                sc_->dumpRemoval("tip", U.seq, U.coverage, altRef > 0 ? U.coverage / altRef : -1.0,
                                 !strandWhy.empty() ? "strand:error_tip" : relClip ? "base:cov<ratio*sibling" : "base:abs");
            }
            if (ledger::enabled()) {   // v1.8 decision ledger (report-only)
                const bool byRatio = relClip && strandWhy.empty();
                ledgerRow("tip", u, bestAlt,
                          (byRatio || !strandWhy.empty()) && altRef > 0 ? U.coverage / altRef : ledger::kNA, "remove",
                          !strandWhy.empty() ? strandWhy.c_str()
                          : !byRatio ? "len<=abs_len&cov<=abs_bound"
                                   : absBranch ? "cov<ratio*(sibling+1)" : "cov<ratio*sibling");
            }
            deleteNode(u);
            ++removed;
        }
    }
    return removed;
}

namespace {

struct SimplePath {
    uint32_t endNode = 0;
    int endEnd = 0;
    size_t length = 0;          // letters of the path
    double minCov = 0;
    std::vector<uint32_t> nodes;
    std::vector<int> entries;   // v1.8 SC: the end each node is entered through (0 = traversed forward)
    bool valid = false;
    int lastExit = 0;   // the end of the last node the path leaves through (v1.8 guards)
};

}  // namespace

size_t UnitigGraph::popBubbles(size_t maxLen, double minIdentity, double maxLoserCoverage,
                               bool guards) {
    // Relative branch (gc-aware-repeat; TESSERACT_BUBBLE_RELATIVE = ratio, 0 = off). The loser
    // cap is a multiple of the GLOBAL depth (0.35 x peak, ~27x at k=127 on E. coli library 1). A
    // single-substitution error bubble (two 2k-1 paths) in a GC-rich region at 4x the median
    // has a loser at 60x or more and is never popped: 240 such clean bubbles survive in that
    // graph, all forks. The intent stated where the cap is set -- a true error bubble sits
    // well below the half-depth a two-copy split would give -- is a RATIO, so pop also when
    // the loser is at most this fraction of the winner. Diverged repeat copies sit near 1:1.
    const double rel = bubbleRelOverride_ >= 0 ? bubbleRelOverride_ : env::real("TESSERACT_BUBBLE_RELATIVE", 0.0);
    // v1.8 SC (TESSERACT_STRAND_BUBBLES): with the rung's strand model on, the arm's class decides the
    // relative pops (selfcal.h decideArm); the absolute-cap pops are left as they were.
    // Only where the release has a relative rule (rel > 0): the strand verdict does not add a relative rule.
    // (ABS_VETO is its own switch: it protects a REAL arm from the absolute cap, and adds no pop.)
    // ADDITIVE mode (TESSERACT_STRAND_MODE, the default under SELFCAL): the base decision (absolute cap, relative rule)
    // stands, and the strand rule adds ERROR-class pops whether or not the release has a relative rule (SC-5).
    const bool addMode = sc_ && sc_->cfg().additive;
    selfcal::Rung* const sc = (sc_ && sc_->bubbles() && (addMode ? (sc_->errorsOn() || sc_->cfg().absVeto) : (rel > 0 || sc_->cfg().absVeto))) ? sc_ : nullptr;
    if (sc) sc->setPass("popBubbles");
    const bool strandPops = sc && (addMode || rel > 0);   // veto mode: the strand verdict may add pops only where the release has a relative rule
    size_t popped = 0;
    const size_t ov = static_cast<size_t>(k_ - 1);

    // Follows a link through unbranching nodes until a branch point or the length budget is reached.
    auto walk = [&](const Link& start, size_t budget) {
        SimplePath p;
        uint32_t cur = start.to;
        int entry = start.toEnd;
        for (int step = 0; step < 12; ++step) {
            if (nodes[cur].deleted) return p;
            const int exit = 1 - entry;
            p.length += p.length == 0 ? nodes[cur].seq.size() : nodes[cur].seq.size() - ov;
            p.nodes.push_back(cur);
            p.entries.push_back(entry);
            p.minCov = p.nodes.size() == 1 ? nodes[cur].coverage
                                           : std::min(p.minCov, nodes[cur].coverage);
            if (p.length > budget) return p;

            if (nodes[cur].ends[entry].size() != 1) return p;   // re-entrant branch
            if (nodes[cur].ends[exit].size() != 1) return p;    // diverges again
            const Link nxt = nodes[cur].ends[exit][0];
            if (nodes[nxt.to].ends[nxt.toEnd].size() > 1) {
                // The node the path flows *into* is the convergence point. Two
                // sides of a bubble end on different last nodes but share this
                // one, so it is what the two walks must agree on.
                p.endNode = nxt.to;
                p.endEnd = nxt.toEnd;
                p.lastExit = exit;
                p.valid = true;
                return p;
            }
            cur = nxt.to;
            entry = nxt.toEnd;
        }
        return p;
    };
    auto textOf = [&](const SimplePath& p) {
        std::string s;
        for (size_t q = 0; q < p.nodes.size(); ++q) {
            const std::string t = oriented(p.nodes[q], p.entries[q]);
            if (q == 0) s = t;
            else s += t.substr(ov);
        }
        return s;
    };

    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (nodes[u].deleted) continue;
        for (int e = 0; e < 2; ++e) {
            if (nodes[u].ends[e].size() < 2) continue;
            std::vector<Link> links = nodes[u].ends[e];
            bool changed = false;
            for (size_t i = 0; i < links.size() && !changed; ++i) {
                for (size_t j = i + 1; j < links.size() && !changed; ++j) {
                    if (nodes[links[i].to].deleted || nodes[links[j].to].deleted) continue;
                    SimplePath a = walk(links[i], maxLen);
                    SimplePath b = walk(links[j], maxLen);
                    if (!a.valid || !b.valid) continue;
                    if (a.endNode != b.endNode || a.endEnd != b.endEnd) continue;
                    if (a.nodes.empty() || b.nodes.empty()) continue;
                    // Same node on both sides means this is not a real bubble.
                    if (a.nodes.front() == b.nodes.front()) continue;

                    const int band = static_cast<int>(std::max<size_t>(8, maxLen / 10));
                    const std::string aText = textOf(a), bText = textOf(b);
                    if (!identityAtLeast(aText, bText, band, minIdentity)) continue;

                    const SimplePath& loser = (a.minCov <= b.minCov) ? a : b;
                    const SimplePath& winner = (a.minCov <= b.minCov) ? b : a;
                    const bool relativeLoser = rel > 0 && loser.minCov <= rel * winner.minCov;
                    if (!sc && maxLoserCoverage > 0 && loser.minCov > maxLoserCoverage && !relativeLoser) continue;
                    bool shared = false;
                    for (uint32_t ln : loser.nodes) {
                        if (std::find(winner.nodes.begin(), winner.nodes.end(), ln) != winner.nodes.end()) {
                            shared = true;
                            break;
                        }
                    }
                    if (shared) continue;
                    const bool overCap = maxLoserCoverage > 0 && loser.minCov > maxLoserCoverage;
                    bool strandPop = false, strandBypass = false, strandUndecidedPop = false, basePassed = false;
                    std::string strandNote;
                    if (sc) {
                        const double ratioLW = winner.minCov > 0 ? loser.minCov / winner.minCov : 1e9;
                        const selfcal::Config& scc = sc->cfg();
                        const double evalCap = sc->errorsOn() ? (addMode ? std::max(sc->errCapNow(), rel) : std::max(sc->errCapNow(), sc->undCapNow())) : rel;
                        if ((ratioLW > evalCap || !strandPops) && !(scc.absVeto && !overCap)) {
                            // above every strand cap: only the absolute-cap pop (release) can remove it
                            if (overCap) continue;
                            strandPop = false;
                        } else {
                            std::vector<std::pair<uint32_t, int>> arm, kept;
                            for (size_t q = 0; q < loser.nodes.size(); ++q) arm.emplace_back(loser.nodes[q], loser.entries[q]);
                            for (size_t q = 0; q < winner.nodes.size(); ++q) kept.emplace_back(winner.nodes[q], winner.entries[q]);
                            const selfcal::Call call = sc->call(*this, arm, &kept);
                            const selfcal::Verdict sv = sc->bubbleVerdict(call, ratioLW, !overCap, !overCap || relativeLoser, strandPops);
                            strandNote = std::string(sv.reason) + " " + call.note();
                            if (!sv.pop) {
                                if (ledger::enabled()) {
                                    ledgerRow("bubble_strand", loser.nodes.front(), winner.minCov, ratioLW, "keep", strandNote.c_str());
                                }
                                continue;
                            }
                            basePassed = overCap && addMode && relativeLoser;   // additive: the release's own relative pop
                            strandPop = overCap && !basePassed;   // a pop the cap would not have made: it rests on the strand verdict
                            strandBypass = sv.coreBypass;
                            strandUndecidedPop = overCap && std::string(sv.reason) == "strand:undecided";
                        }
                        if (!strandPop && overCap && !basePassed) continue;
                    }
                    if (strandUndecidedPop) {
                        // v1.8 SC (LADDER O.4): an undecided pop must not remove an exit of a collapsed core. An exit
                        // here is a loser whose junction flank branches at both ends; it stays unless the core keeps
                        // both ends branching without it.
                        const bool aLoses2 = a.minCov <= b.minCov;
                        const Link& ls = aLoses2 ? links[i] : links[j];
                        const SimplePath& lp2 = aLoses2 ? a : b;
                        std::vector<uint32_t> flanks2;
                        for (const Link& fl : nodes[ls.to].ends[ls.toEnd]) flanks2.push_back(fl.to);
                        for (const Link& fl : nodes[lp2.nodes.back()].ends[lp2.lastExit]) flanks2.push_back(fl.to);
                        std::vector<uint32_t> gone(loser.nodes.begin(), loser.nodes.end());
                        bool coreExit = false;
                        for (uint32_t fl : flanks2) {
                            if (nodes[fl].deleted || nodes[fl].ends[0].size() < 2 || nodes[fl].ends[1].size() < 2) continue;
                            if (!coreStaysBranching(fl, gone)) coreExit = true;
                        }
                        if (coreExit) {
                            ++sc->bubble.coreVeto;
                            if (ledger::enabled()) {
                                ledgerRow("bubble_strand", loser.nodes.front(), winner.minCov, winner.minCov > 0 ? loser.minCov / winner.minCov : ledger::kNA, "keep",
                                          "veto:undecided_core_exit");
                            }
                            continue;
                        }
                    }
                    if (guards) {
                        // v1.8 TESSERACT_BUBBLE_GUARDS (F7, R7). The pop rests on the relative
                        // ratio alone when the absolute cap would have kept the loser.
                        const bool aLoses = a.minCov <= b.minCov;
                        const Link& lstart = aLoses ? links[i] : links[j];
                        const SimplePath& lp = aLoses ? a : b;
                        BubbleGuardInput gi;
                        gi.loserCov = loser.minCov;
                        gi.winnerCov = winner.minCov;
                        for (const Link& f : nodes[lstart.to].ends[lstart.toEnd]) gi.srcFlanks.push_back(f.to);
                        for (const Link& f : nodes[lp.nodes.back()].ends[lp.lastExit]) gi.sinkFlanks.push_back(f.to);
                        gi.relativeOnly = (relativeLoser || strandPop) && overCap;
                        gi.ratio = strandPop && winner.minCov > 0 ? loser.minCov / winner.minCov : rel;
                        gi.needSingleEdit = true;
                        gi.singleEdit = withinOneEdit(aText, bText);
                        const BubbleGuardVerdict gv = bubbleGuard(gi);
                        bool block = gv.block;
                        if (block && sc && strandBypass && std::string(gv.reason) == "R7_copy_difference") {
                            // v1.8 SC: an error-class arm may pass the copy-difference veto only if every
                            // core-like flank (branching at both ends) keeps both ends branching without it.
                            std::vector<uint32_t> gone(loser.nodes.begin(), loser.nodes.end());
                            bool anyCore = false, allStay = true;
                            std::vector<uint32_t> flanks = gi.srcFlanks;
                            flanks.insert(flanks.end(), gi.sinkFlanks.begin(), gi.sinkFlanks.end());
                            for (uint32_t f : flanks) {
                                if (nodes[f].deleted || nodes[f].ends[0].size() < 2 || nodes[f].ends[1].size() < 2) continue;
                                anyCore = true;
                                if (!coreStaysBranching(f, gone)) allStay = false;
                            }
                            if (anyCore && allStay) { block = false; ++sc->bubble.coreBypass; }
                            else if (anyCore) ++sc->bubble.coreVeto;
                        } else if (block && sc && std::string(gv.reason) == "R7_copy_difference") {
                            ++sc->bubble.coreVeto;
                        }
                        if (block) {
                            if (ledger::enabled()) {
                                ledgerRow("bubble_guard", loser.nodes.front(), winner.minCov,
                                          winner.minCov > 0 ? loser.minCov / winner.minCov : ledger::kNA,
                                          "keep", gv.reason);
                            }
                            continue;
                        }
                    }
                    for (uint32_t ln : loser.nodes) {
                        if (ln == u || ln == a.endNode) continue;
                        if (ledger::enabled()) {   // v1.8 decision ledger (report-only)
                            const std::string why = !strandNote.empty() ? strandNote
                                                    : (overCap ? "loser<=rel*winner" : "loser<=cap");
                            ledgerRow("bubble", ln, winner.minCov,
                                      winner.minCov > 0 ? loser.minCov / winner.minCov : ledger::kNA,
                                      "remove", why.c_str());
                        }
                        deleteNode(ln);
                    }
                    ++popped;
                    changed = true;
                }
            }
        }
    }
    return popped;
}


int UnitigGraph::deadEnds(uint32_t u) const {
    if (nodes[u].deleted) return 0;
    return (nodes[u].ends[0].empty() ? 1 : 0) + (nodes[u].ends[1].empty() ? 1 : 0);
}

int UnitigGraph::deadEndChangeIfDeleted(uint32_t u) const {
    if (nodes[u].deleted) return 0;
    const int before = deadEnds(u);
    int after = 0;
    for (int e = 0; e < 2; ++e) {
        for (const Link& l : nodes[u].ends[e]) {
            if (nodes[l.to].deleted) continue;
            // The neighbour keeps a connection only if something other than
            // `u` attaches to that end of it.
            size_t live = 0;
            for (const Link& back : nodes[l.to].ends[l.toEnd]) {
                if (!nodes[back.to].deleted && back.to != u) ++live;
            }
            if (live == 0) ++after;
        }
    }
    return after - before;
}

size_t UnitigGraph::totalDeadEnds() const {
    size_t n = 0;
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (!nodes[u].deleted) n += static_cast<size_t>(deadEnds(u));
    }
    return n;
}

std::vector<std::vector<uint32_t>> UnitigGraph::components() const {
    std::vector<std::vector<uint32_t>> out;
    std::vector<char> seen(nodes.size(), 0);
    std::vector<uint32_t> stack;
    for (uint32_t start = 0; start < nodes.size(); ++start) {
        if (nodes[start].deleted || seen[start]) continue;
        out.emplace_back();
        stack.push_back(start);
        seen[start] = 1;
        while (!stack.empty()) {
            const uint32_t u = stack.back();
            stack.pop_back();
            out.back().push_back(u);
            for (int e = 0; e < 2; ++e) {
                for (const Link& l : nodes[u].ends[e]) {
                    if (nodes[l.to].deleted || seen[l.to]) continue;
                    seen[l.to] = 1;
                    stack.push_back(l.to);
                }
            }
        }
    }
    return out;
}

double UnitigGraph::weightedMedianCoverage(const std::vector<uint32_t>& ids, size_t topN) const {
    std::vector<uint32_t> live;
    live.reserve(ids.size());
    for (uint32_t u : ids) {
        if (!nodes[u].deleted) live.push_back(u);
    }
    if (live.empty()) return 0.0;
    ::steady::sort(live.begin(), live.end(), [&](uint32_t a, uint32_t b) {
        return nodes[a].seq.size() > nodes[b].seq.size();
    });
    if (live.size() > topN) live.resize(topN);
    ::steady::sort(live.begin(), live.end(), [&](uint32_t a, uint32_t b) {
        return nodes[a].coverage < nodes[b].coverage;
    });
    size_t total = 0;
    for (uint32_t u : live) total += nodes[u].seq.size();
    if (total == 0) return 0.0;
    size_t acc = 0;
    for (uint32_t u : live) {
        acc += nodes[u].seq.size();
        if (acc * 2 >= total) return nodes[u].coverage;
    }
    return nodes[live.back()].coverage;
}

size_t UnitigGraph::filterByReadDepth(double fraction) {
    if (fraction <= 0) return 0;

    std::vector<uint32_t> all;
    all.reserve(nodes.size());
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (!nodes[u].deleted) all.push_back(u);
    }
    if (all.size() < 2) return 0;

    const double globalCut = fraction * weightedMedianCoverage(all);
    if (globalCut <= 0) return 0;

    size_t removed = 0;
    for (const std::vector<uint32_t>& comp : components()) {
        const double compMedian = weightedMedianCoverage(comp);
        const double compCut = fraction * compMedian;
        // A whole component sitting under the global bar is contamination or
        // an error cloud rather than a low-copy replicon, and may go wholesale.
        const bool wholeComponentLow = compMedian < globalCut;

        for (uint32_t u : comp) {
            if (nodes[u].deleted) continue;
            const double cov = nodes[u].coverage;
            if (cov >= globalCut && cov >= compCut) continue;
            // Keep anything whose removal would strand a neighbour, unless the
            // component was already condemned.
            if (!wholeComponentLow && deadEnds(u) == 0 && deadEndChangeIfDeleted(u) > 0) continue;
            deleteNode(u);
            ++removed;
        }
    }
    return removed;
}


size_t UnitigGraph::removeLocallyWeak(double fraction, double absoluteFloor, size_t maxLen,
                                      bool deadEndGuard) {
    if (fraction <= 0) return 0;
    // Decided against the graph as it stands, then applied, so that removing
    // one weak unitig cannot make its equally weak neighbour look strong.
    std::vector<char> doomed(nodes.size(), 0);
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        const Unitig& U = nodes[u];
        if (U.deleted) continue;
        std::vector<double> nbr;
        for (int e = 0; e < 2; ++e) {
            for (const Link& l : U.ends[e]) {
                if (!nodes[l.to].deleted) nbr.push_back(nodes[l.to].coverage);
            }
        }
        // An isolated unitig has no local scale to be judged against.
        if (nbr.size() < 2) continue;
        ::steady::sort(nbr.begin(), nbr.end());
        const double localMedian = nbr[nbr.size() / 2];
        if (localMedian <= 0) continue;
        // Relative weakness alone is not enough. A plasmid segment sitting at
        // thirty-fold next to a repeat at three hundred is a tenth of its
        // neighbours and still perfectly real -- deleting it cost 12.8 kb of a
        // 234 kb plasmid on one panel isolate. A sequencing error is weak in
        // both senses at once: a small fraction of its neighbours *and* far
        // below the depth at which the genome itself is assembled.
        if (U.coverage >= absoluteFloor) continue;
        if (U.coverage < fraction * localMedian) {
            doomed[u] = 1;
            // v1.8 decision ledger (report-only): written where the decision is taken, on the
            // graph the decision was taken on. With the M9 guards the row is written when the
            // removal is carried out or refused, below.
            if (!deadEndGuard && maxLen == 0) {
                ledgerRow("local_weak", u, localMedian, U.coverage / localMedian, "remove",
                          "cov<frac*local_median&cov<floor");
            }
        }
    }
    size_t removed = 0;
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (!doomed[u] || nodes[u].deleted) continue;
        if (deadEndGuard || maxLen > 0) {
            // v1.8 TESSERACT_LOCAL_WEAK_GUARD (M9): a length cap, and no deletion that would
            // leave a neighbour with a dead end it did not have. Judged one at a time on the
            // graph as it stands, so two adjacent doomed unitigs cannot strand each other.
            const Unitig& U = nodes[u];
            double localMedian = 0.0;
            {
                std::vector<double> nbr;
                for (int e = 0; e < 2; ++e) {
                    for (const Link& l : U.ends[e]) {
                        if (!nodes[l.to].deleted) nbr.push_back(nodes[l.to].coverage);
                    }
                }
                if (!nbr.empty()) {
                    ::steady::sort(nbr.begin(), nbr.end());
                    localMedian = nbr[nbr.size() / 2];
                }
            }
            const char* why = nullptr;
            if (maxLen > 0 && U.seq.size() > maxLen) why = "kept:len>cap";
            else if (deadEndGuard && deadEndChangeIfDeleted(u) > 0) why = "kept:would_strand_neighbour";
            if (why) {
                ledgerRow("local_weak", u, localMedian, localMedian > 0 ? U.coverage / localMedian : ledger::kNA,
                          "keep", why);
                continue;
            }
            ledgerRow("local_weak", u, localMedian, localMedian > 0 ? U.coverage / localMedian : ledger::kNA,
                      "remove", "cov<frac*local_median&cov<floor");
        }
        deleteNode(u);
        ++removed;
    }
    return removed;
}

size_t UnitigGraph::removeErroneousConnections(double covThreshold, size_t maxLen, bool allLinks) {
    // Relative branch (gc-aware-repeat; TESSERACT_EC_RELATIVE = ratio, 0 = off). The absolute
    // cut above is a multiple of the GLOBAL depth. On a GC-biased library (NextSeq 2x300
    // STEC: depth x10 from 34% to 62% GC) a systematic error in a region at 5x the median
    // carries more than that multiple, survives every round and leaves a branch -- a unitig
    // break -- in the GC-rich half of the genome. A connector far weaker than the strongest
    // alternative at BOTH of its junctions is an error whatever its absolute depth, which
    // is SPAdes' RelativeCoverageECRemover idea. The alternatives gate below still applies.
    const double rel = env::real("TESSERACT_EC_RELATIVE", 0.0);
    // v1.8 SC (TESSERACT_STRAND_EC): only where the release has a relative rule (rel > 0).
    // Additive mode: the strand rule may add ERROR-class cuts whether or not the release has a relative rule.
    selfcal::Rung* const sce = (sc_ && sc_->ec() && (sc_->cfg().additive ? sc_->errorsOn() : rel > 0)) ? sc_ : nullptr;
    if (sc_) sc_->setPass("removeErroneousConnections");
    size_t removed = 0;
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        Unitig& U = nodes[u];
        if (U.deleted) continue;
        if (U.seq.size() > maxLen) continue;
        if (U.ends[0].empty() || U.ends[1].empty()) continue;   // not a connector
        const bool belowAbsolute = U.coverage < covThreshold;
        if (!belowAbsolute && !(rel > 0) && !sce) continue;

        // The previous guard here read
        //     if (U.ends[0].size() + U.ends[1].size() < 2) continue;
        // and could never fire: the two lines above already established that BOTH ends
        // carry at least one link, so the sum is always >= 2. It documented an intent
        // ("only cut when both junctions survive") that it did not implement, which is
        // why raising the length ceiling previously cost genome fraction -- long, real
        // connectors were being cut with no alternative path to carry the sequence.
        //
        // SPAdes gates the same operation on outdeg(start) > 1 && indeg(end) > 1: both
        // junctions must retain another edge once this one is gone. Implement that.
        bool alternatives = true;
        double weakestJunctionBest = std::numeric_limits<double>::infinity();
        uint32_t weakestNode = u;   // v1.8 SC: the strongest sibling at the weaker junction
        int weakestEnd = 0;         // the end of it that faces the junction
        for (int e = 0; e < 2 && alternatives; ++e) {
            // 1.7.0 reads the first link of each end only. TESSERACT_EC_ALL_LINKS (G3) reads
            // every link: each unitig this one hangs on must keep another live link, and the
            // junction's strongest alternative is the weakest such best over the links.
            const size_t nLinks = allLinks ? U.ends[e].size() : 1;
            for (size_t li = 0; li < nLinks && alternatives; ++li) {
                const Link& l = U.ends[e][li];
                if (allLinks && l.to == u) { alternatives = false; break; }   // self-linked
                size_t live = 0;
                double best = 0.0;   // the strongest alternative to U at this junction
                uint32_t bestNode = u;
                int bestEnd = 0;
                for (const Link& sib : nodes[l.to].ends[l.toEnd]) {
                    if (nodes[sib.to].deleted) continue;
                    // graph-6: with ALL_LINKS count only the siblings other than U (a hairpin
                    // links twice to one end of v); 1.7.0 counts U's own link.
                    if (!allLinks || sib.to != u) ++live;
                    if (sib.to != u) {
                        if (nodes[sib.to].coverage > best || bestNode == u) { bestNode = sib.to; bestEnd = sib.toEnd; }
                        best = std::max(best, nodes[sib.to].coverage);
                    }
                }
                if (live < (allLinks ? 1u : 2u)) alternatives = false;   // only this edge -- cutting orphans it
                if (best < weakestJunctionBest) { weakestNode = bestNode; weakestEnd = bestEnd; }
                weakestJunctionBest = std::min(weakestJunctionBest, best);
            }
        }
        if (!alternatives) continue;
        const bool releaseCut = belowAbsolute || (rel > 0 && U.coverage < rel * weakestJunctionBest);
        std::string strandWhy;
        if (sce && weakestNode != u && weakestJunctionBest > 0 && std::isfinite(weakestJunctionBest)) {
            // v1.8 SC: a balanced connector is not cut by the coverage rule (above the floor); a one-strand
            // connector may be cut above the bound, up to the cap.
            const double cr = U.coverage / weakestJunctionBest;
            if ((releaseCut && cr > sce->cfg().floorRatio) || (!releaseCut && cr <= sce->ecCapNow())) {
                const std::vector<std::pair<uint32_t, int>> arm{{u, 0}};
                const std::vector<std::pair<uint32_t, int>> keptSteps{{weakestNode, weakestEnd}};
                const selfcal::Call call = sce->call(*this, arm, &keptSteps, sce->keptWindow());
                const char* why = "";
                const selfcal::Act act = sce->connectorAct(call, cr, releaseCut, belowAbsolute, &why);
                if (act == selfcal::Act::Keep) {
                    if (ledger::enabled()) ledgerRow("ec_strand", u, weakestJunctionBest, cr, "keep", (std::string(why) + " " + call.note()).c_str());
                    continue;
                }
                if (act == selfcal::Act::Clip) strandWhy = std::string(why) + " " + call.note();
            }
        }
        if (!releaseCut && strandWhy.empty()) continue;

        if (sc_ && sc_->dumping()) {   // debug dump (SC-9): every removed connector, whoever decided
            sc_->dumpRemoval("connector", U.seq, U.coverage, weakestJunctionBest > 0 && std::isfinite(weakestJunctionBest) ? U.coverage / weakestJunctionBest : -1.0,
                             belowAbsolute ? "base:cov<bound" : strandWhy.empty() ? "base:cov<rel*weaker_junction_best" : "strand:error_connector");
        }
        // v1.8 decision ledger (report-only)
        ledgerRow(belowAbsolute ? "ec" : (strandWhy.empty() ? "ec_relative" : "ec_strand"), u, weakestJunctionBest,
                  weakestJunctionBest > 0 ? U.coverage / weakestJunctionBest : ledger::kNA, "remove",
                  !strandWhy.empty() && !belowAbsolute ? strandWhy.c_str()
                  : belowAbsolute ? "cov<bound" : "cov<rel*weaker_junction_best");
        deleteNode(u);
        ++removed;
    }
    return removed;
}

size_t UnitigGraph::removeIsolated(double covThreshold, size_t maxLen, const char* ledgerRule) {
    size_t removed = 0;
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        Unitig& U = nodes[u];
        if (U.deleted) continue;
        if (!U.ends[0].empty() || !U.ends[1].empty()) continue;
        if (U.seq.size() > maxLen) continue;
        if (U.coverage >= covThreshold) continue;
        // v1.8 decision ledger (report-only)
        ledgerRow(ledgerRule, u, ledger::kNA, ledger::kNA, "remove", "isolated&cov<bound&len<=tip_len");
        deleteNode(u);
        ++removed;
    }
    return removed;
}


namespace {

// An overlap made mostly of one base carries no information: it matches
// anywhere, so accepting it would wire the graph together arbitrarily.
bool lowComplexity(const std::string& s) {
    if (s.empty()) return true;
    size_t counts[4] = {0, 0, 0, 0};
    size_t total = 0;
    for (char c : s) {
        switch (c) {
            case 'A': ++counts[0]; ++total; break;
            case 'C': ++counts[1]; ++total; break;
            case 'G': ++counts[2]; ++total; break;
            case 'T': ++counts[3]; ++total; break;
            default: break;
        }
    }
    if (total == 0) return true;
    size_t best = 0;
    for (size_t c : counts) best = std::max(best, c);
    // A longer overlap is allowed to be more skewed, since it is that much
    // less likely to occur by chance.
    const double limit = total >= 40 ? 0.90 : (total >= 20 ? 0.82 : 0.75);
    return static_cast<double>(best) > limit * static_cast<double>(total);
}

}  // namespace

namespace {

// fix 36: the number of ordered pairs of live dead ends, on different unitigs, where the
// (k-1)-mer leaving one equals the (k-1)-mer entering the other. That is a superset of
// what joinDeadEnds can join (it additionally refuses low-complexity overlaps and uses
// each end once), so when this is 0 a joinDeadEnds call joins nothing and changes
// nothing. On a graph from build() it is always 0: build() links every exact (k-1)
// overlap between solid k-mers, and links only disappear with the node they touch.
// Costs O(dead ends * k), against joinDeadEnds' copy of every dead-end unitig.
size_t countExactK1DeadEndPairs(const UnitigGraph& g, int threads) {
    if (g.k() < 2) return 0;
    const size_t K1 = static_cast<size_t>(g.k() - 1);
    struct End { uint32_t u; int e; uint64_t leaves, arrives; };   // a number each for the two texts, the same for the same text
    std::vector<End> ends;
    for (uint32_t u = 0; u < g.nodes.size(); ++u) {
        const Unitig& U = g.nodes[u];
        if (U.deleted || U.seq.size() < K1) continue;
        for (int e = 0; e < 2; ++e) if (U.ends[e].empty()) ends.push_back({u, e, 0, 0});
    }
    // Leaving end e: the sequence runs out of end 1 forward, out of end 0 reversed.
    auto leaving = [&](const End& x) {
        const std::string& seq = g.nodes[x.u].seq;
        return x.e == 1 ? seq.substr(seq.size() - K1) : reverseComplement(seq.substr(0, K1));
    };
    constexpr size_t kBlock = 256;
    secondlayer::parallel((ends.size() + kBlock - 1) / kBlock, threads, [&](size_t block) {
        for (size_t i = block * kBlock, end = std::min(ends.size(), i + kBlock); i < end; ++i) {
            End& x = ends[i];
            const std::string& seq = g.nodes[x.u].seq;
            const char* at = seq.data() + (x.e == 1 ? seq.size() - K1 : 0);
            Kmer word;
            bool plain = g.k() <= kMaxK;   // and A, C, G and T only
            for (size_t p = 0; p < K1 && plain; ++p) {
                plain = at[p] == 'A' || at[p] == 'C' || at[p] == 'G' || at[p] == 'T';
                word = shiftLeft2(word);
                word.w[0] |= static_cast<uint64_t>(baseCode(at[p]) & 3);
            }
            if (plain) {
                x.leaves = kmerHash(word);
                x.arrives = kmerHash(reverseComplement(word, static_cast<int>(K1)));   // what arrives at this end
                if (x.e == 0) std::swap(x.leaves, x.arrives);
            } else {
                const std::string tail = leaving(x);
                x.leaves = std::hash<std::string>()(tail);
                x.arrives = std::hash<std::string>()(reverseComplement(tail));
            }
        }
    });
    std::vector<std::pair<uint64_t, uint32_t>> heads(ends.size());
    for (size_t i = 0; i < ends.size(); ++i) heads[i] = {ends[i].arrives, static_cast<uint32_t>(i)};
    sortShared(heads, threads);
    std::atomic<size_t> pairs{0};
    secondlayer::parallel((ends.size() + kBlock - 1) / kBlock, threads, [&](size_t block) {
        size_t here = 0;
        for (size_t i = block * kBlock, end = std::min(ends.size(), i + kBlock); i < end; ++i) {
            const End& t = ends[i];
            for (auto h = std::lower_bound(heads.begin(), heads.end(), std::make_pair(t.leaves, uint32_t{0})); h != heads.end() && h->first == t.leaves; ++h)
                here += ends[h->second].u != t.u && leaving(t) == reverseComplement(leaving(ends[h->second]));
        }
        pairs += here;
    });
    return pairs;
}

}  // namespace

size_t UnitigGraph::joinDeadEnds(size_t minOverlap) {
    if (minOverlap < 8) minOverlap = 8;
    const size_t maxOverlap = static_cast<size_t>(k_ - 1);
    if (maxOverlap < minOverlap) return 0;
    // Only an overlap of exactly k-1 can be taken. A link carries no length of
    // its own: mergeInto splices k-1 unconditionally and the GFA writes every
    // link as (k-1)M, so a join accepted at a shorter overlap would delete the
    // difference in real bases at the junction. Allowing shorter overlaps back
    // means giving Link its own overlap field first.
    minOverlap = maxOverlap;

    // Collect every loose end as the oriented sequence leaving it, so a tail
    // and a head can be compared directly.
    struct End { uint32_t u; int end; };
    std::vector<End> ends;
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (nodes[u].deleted) continue;
        if (nodes[u].seq.size() < maxOverlap) continue;
        for (int e = 0; e < 2; ++e) {
            if (nodes[u].ends[e].empty()) ends.push_back({u, e});
        }
    }
    if (ends.size() < 2) return 0;

    // Index candidate heads by their first `minOverlap` bases, so each tail
    // only compares against ends that could possibly match.
    std::unordered_map<std::string, std::vector<size_t>> byPrefix;
    std::vector<std::string> headSeq(ends.size());
    for (size_t i = 0; i < ends.size(); ++i) {
        const Unitig& U = nodes[ends[i].u];
        // Leaving end 0 means the unitig is read reverse-complemented, so the
        // sequence that *arrives* at this end is the reverse complement.
        headSeq[i] = ends[i].end == 0 ? U.seq : reverseComplement(U.seq);
        byPrefix[headSeq[i].substr(0, minOverlap)].push_back(i);
    }

    size_t added = 0;
    std::vector<char> used(ends.size(), 0);
    for (size_t i = 0; i < ends.size(); ++i) {
        if (used[i]) continue;
        const Unitig& U = nodes[ends[i].u];
        if (U.deleted) continue;
        // The sequence running *out* of this end.
        const std::string tail = ends[i].end == 1 ? U.seq : reverseComplement(U.seq);

        bool joined = false;
        for (size_t ov = maxOverlap; ov >= minOverlap && !joined; --ov) {
            if (tail.size() < ov) continue;
            const std::string suffix = tail.substr(tail.size() - ov);
            auto it = byPrefix.find(suffix.substr(0, minOverlap));
            if (it == byPrefix.end()) continue;
            for (size_t j : it->second) {
                if (j == i || used[j] || used[i]) continue;
                if (ends[j].u == ends[i].u) continue;          // no self-join
                if (nodes[ends[j].u].deleted) continue;
                if (headSeq[j].size() < ov) continue;
                // Exact overlap only: a mismatch here is a different locus.
                if (headSeq[j].compare(0, ov, suffix) != 0) continue;
                if (lowComplexity(suffix)) continue;
                addLink(ends[i].u, ends[i].end, ends[j].u, ends[j].end);
                used[i] = used[j] = 1;
                ++added;
                joined = true;
                break;
            }
            if (ov == minOverlap) break;
        }
    }
    return added;
}

size_t UnitigGraph::closeGapsByOverlap(size_t minIntersection,
                                       const std::set<std::pair<uint64_t, uint64_t>>* nominated,
                                       size_t* pairsTested, bool requireUniqueCompatible,
                                       size_t maxStub, size_t stubMinOverlap, size_t* stubJoins,
                                       size_t openUpTo, size_t* leftOpen) {
    if (stubJoins) *stubJoins = 0;
    if (leftOpen) *leftOpen = 0;
    const size_t K1 = static_cast<size_t>(k_ - 1);
    if (minIntersection < 8) minIntersection = 8;
    if (K1 <= minIntersection + 1) return 0;

    // Every oriented dead end, with the sequence running OUT of it and the sequence
    // running INTO it, so a tail and a head compare directly.
    struct End { uint32_t u; int end; std::string tail, head; };
    std::vector<End> ends;
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (nodes[u].deleted) continue;
        if (nodes[u].seq.size() < K1) continue;
        for (int e = 0; e < 2; ++e) {
            if (!nodes[u].ends[e].empty()) continue;
            // The letters at this end as a joiner leaves it, and as one who arrives reads them.
            const std::string& seq = nodes[u].seq;
            const std::string last = e == 1 ? seq.substr(seq.size() - K1) : seq.substr(0, K1);
            ends.push_back({u, e, e == 1 ? last : reverseComplement(last), e == 0 ? last : reverseComplement(last)});
        }
    }
    if (ends.size() < 2) return 0;

    // Index heads by their first `minIntersection` bases so a tail only compares against
    // ends that could match at the shortest overlap considered.
    std::unordered_map<std::string, std::vector<size_t>> byPrefix;
    for (size_t i = 0; i < ends.size(); ++i) {
        byPrefix[ends[i].head.substr(0, minIntersection)].push_back(i);
    }

    // Low complexity, graded by gap as SPAdes grades it: a long overlap may be
    // 80% one base, a minimal one may not be repetitive at all. Shared by the exact
    // and the stub-tolerant pass, so both refuse the same overlaps.
    auto complexityOk = [&](const std::string& suffix, size_t ov) {
        const size_t gap = K1 - ov;
        if (lowComplexity(suffix)) return false;
        size_t best = 0;
        for (char c : std::string("ACGT")) {
            best = std::max(best, static_cast<size_t>(
                std::count(suffix.begin(), suffix.end(), c)));
        }
        const double denom = static_cast<double>(K1 - minIntersection - 1);
        const double ratio = 0.8 + 0.2 * (denom > 0 ? (gap - 1) / denom : 0.0);
        return static_cast<double>(best) <= ratio * static_cast<double>(ov);
    };
    // Eligibility is shared with the legacy greedy path, so the experimental
    // arbitration changes neither overlap nor low-complexity thresholds.
    auto eligible = [&](size_t i, size_t j, size_t ov, const std::string& suffix) {
        if (ends[j].head.compare(0, ov, suffix) != 0) return false;   // exact only
        if (!complexityOk(suffix, ov)) return false;
        // External nomination, when supplied.
        if (nominated) {
            const uint64_t a = (static_cast<uint64_t>(ends[i].u) << 1) | ends[i].end;
            const uint64_t b = (static_cast<uint64_t>(ends[j].u) << 1) | ends[j].end;
            if (!nominated->count({std::min(a, b), std::max(a, b)})) return false;
        }
        return true;
    };
    auto insertBridge = [&](size_t i, size_t j, size_t ov) {
        // The bridge: the tail's last k-1 bases, then the bases the head carries
        // beyond the overlap. Walking u -> bridge -> v splices to tail + head[ov:].
        std::string bridge = ends[i].tail;                 // exactly K1 bases
        bridge += ends[j].head.substr(ov, K1 - ov);        // the missing `gap` bases
        if (bridge.size() <= K1) return false;                 // must be a legal unitig
        Unitig nb;
        nb.seq = std::move(bridge);
        nb.coverage = std::min(nodes[ends[i].u].coverage, nodes[ends[j].u].coverage);
        const uint32_t b = static_cast<uint32_t>(nodes.size());
        nodes.push_back(std::move(nb));
        addLink(ends[i].u, ends[i].end, b, 0);
        addLink(b, 1, ends[j].u, ends[j].end);
        // Resolver-11: the gap closer is a join decision too (node ids as of this call; the
        // unitigs are renumbered by the next compaction).
        if (ledger::enabled()) {
            const uint64_t jkey = ledger::key::join(nodes[ends[i].u].seq, ends[i].end, nodes[ends[j].u].seq, ends[j].end, k_);
            ledger::join(k_, "gapclose", ends[i].u, ends[i].end, ends[j].u, ends[j].end, ledger::kNA, ledger::kNA, -1,
                         ledger::kNA, -1, "", "accept", ("overlap_" + std::to_string(ov)).c_str(), jkey);
            if (dmaudit::on()) {   // v1.8 SC: matrix audit, reads only
                dm::Features gf;
                gf.gap_kind = 1;   // gap_overlap
                gf.len_bp = static_cast<double>(ov);
                const uint32_t ui = ends[i].u, uj = ends[j].u;
                const int ei = ends[i].end, ej = ends[j].end;
                dmaudit::gap("gapclose", k_, ledgerReadLen_, ui, ei, uj, ej, jkey, "accept", gf, [&]() {
                    dmaudit::ObjectSeq o;
                    const std::string& sa = nodes[ui].seq;
                    const std::string& sb = nodes[uj].seq;
                    const std::string a = ei == 1 ? sa : reverseComplement(sa);
                    const std::string b = ej == 0 ? sb : reverseComplement(sb);
                    o.a = a.size() > 150 ? a.substr(a.size() - 150) : a;
                    o.b = b.size() > 150 ? b.substr(0, 150) : b;
                    return o;
                });
            }
        }
        return true;
    };

    size_t exactAdded = 0;
    if (requireUniqueCompatible) {
        // First enumerate all sequence-compatible physical endpoint pairs. A
        // partner found in the reverse traversal or at several overlap lengths
        // is one competitor; retain that pair's longest eligible overlap.
        struct Candidate { size_t i, j, overlap; };
        std::map<std::pair<size_t, size_t>, Candidate> candidates;
        size_t tested = 0;
        for (size_t i = 0; i < ends.size(); ++i) {
            for (size_t ov = K1 - 1; ov >= minIntersection; --ov) {
                const std::string suffix = ends[i].tail.substr(K1 - ov);
                auto found = byPrefix.find(suffix.substr(0, minIntersection));
                if (found != byPrefix.end()) {
                    for (size_t j : found->second) {
                        if (i == j || ends[i].u == ends[j].u) continue;
                        ++tested;
                        if (!eligible(i, j, ov, suffix)) continue;
                        const std::pair<size_t, size_t> key{std::min(i, j), std::max(i, j)};
                        auto prior = candidates.find(key);
                        if (prior == candidates.end() || ov > prior->second.overlap)
                            candidates[key] = {i, j, ov};
                    }
                }
                if (ov == minIntersection) break;
            }
        }
        std::vector<size_t> partners(ends.size(), 0);
        for (const auto& candidate : candidates) {
            ++partners[candidate.first.first];
            ++partners[candidate.first.second];
        }
        size_t added = 0;
        for (const auto& entry : candidates) {
            const Candidate& candidate = entry.second;
            const size_t i = candidate.i, j = candidate.j;
            if (partners[i] != 1 || partners[j] != 1) continue;
            if (nodes[ends[i].u].deleted || nodes[ends[j].u].deleted) continue;
            if (!nodes[ends[i].u].ends[ends[i].end].empty() ||
                !nodes[ends[j].u].ends[ends[j].end].empty()) continue;
            if (candidate.overlap <= openUpTo) { if (leftOpen) ++*leftOpen; continue; }
            if (insertBridge(i, j, candidate.overlap)) ++added;
        }
        if (pairsTested) *pairsTested = tested;
        exactAdded = added;
    } else {
    size_t added = 0, tested = 0;
    std::vector<char> used(ends.size(), 0);
    // What stands against an end is looked up on all threads, a stretch of ends at a time; who gets whom is decided in
    // the order of the ends.
    struct Against { size_t j, ov; bool fits; };
    constexpr size_t kStretch = 4096, kBlock = 64;
    std::vector<std::vector<Against>> against(std::min(kStretch, ends.size()));
    for (size_t from = 0; from < ends.size(); from += kStretch) {
        const size_t to = std::min(ends.size(), from + kStretch);
        secondlayer::parallel((to - from + kBlock - 1) / kBlock, threads_, [&](size_t block) {
            for (size_t i = from + block * kBlock, end = std::min(to, i + kBlock); i < end; ++i) {
                std::vector<Against>& found = against[i - from];
                found.clear();
                if (used[i]) continue;
                // Largest overlap first -- the smallest gap that matches exactly, as SPAdes does.
                // Stop one short of K1: an overlap of exactly k-1 is the zero gap, which is
                // joinDeadEnds' territory and which SPAdes refuses outright.
                for (size_t ov = K1 - 1; ov >= minIntersection; --ov) {
                    const auto it = byPrefix.find(ends[i].tail.substr(K1 - ov, minIntersection));
                    if (it == byPrefix.end()) continue;
                    const std::string suffix = ends[i].tail.substr(K1 - ov);
                    for (size_t j : it->second)
                        if (j != i && ends[j].u != ends[i].u) found.push_back({j, ov, eligible(i, j, ov, suffix)});   // never join a unitig to itself
                }
            }
        });
        for (size_t i = from; i < to; ++i) {
            if (used[i] || nodes[ends[i].u].deleted) continue;
            for (const Against& x : against[i - from]) {
                if (used[x.j] || nodes[ends[x.j].u].deleted) continue;
                ++tested;
                if (x.fits && x.ov <= openUpTo) {                      // the longest overlap comes first: no better one is left. The pair is met from both ends
                    if (leftOpen && i < x.j) ++*leftOpen;
                    break;
                }
                if (!x.fits || !insertBridge(i, x.j, x.ov)) continue;
                used[i] = used[x.j] = 1;
                ++added;
                break;
            }
        }
    }
    if (pairsTested) *pairsTested = tested;
    exactAdded = added;
    }

    // Stub-tolerant pass (maxStub > 0, TESSERACT_GAPCLOSE_STUB). A coverage dropout leaves
    // two dead ends whose sequences overlap by fewer than k-1 bases, and on a thin library
    // one of them usually runs 1-2 bases past the true sequence into an error the graph
    // could not clip (nothing branches there). Measured on an Acinetobacter library (17x, k=77): 64
    // pair-nominated end-pairs, 135 overlaps tested, 3 bridged. Here each nominated end
    // that is still open may shed up to maxStub terminal bases; fewest shed bases win, then
    // the longest exact overlap (>= stubMinOverlap). An end with more than one such partner
    // is left alone. Shed bases leave the graph: they are sequence no read path continues.
    size_t stubAdded = 0;
    if (maxStub > 0 && nominated && !nominated->empty()) {
        const size_t minOv = std::max({stubMinOverlap, minIntersection, openUpTo + 1});
        auto nodeOf = [](uint64_t p) { return static_cast<uint32_t>(p >> 1); };
        auto endOf = [](uint64_t p) { return static_cast<int>(p & 1); };
        auto isOpen = [&](uint64_t p) {
            const uint32_t u = nodeOf(p);
            return u < nodes.size() && !nodes[u].deleted && nodes[u].ends[endOf(p)].empty() &&
                   nodes[u].seq.size() >= K1 + 1 + maxStub;   // room to shed and stay legal
        };
        // Sequence running OUT of / INTO a dead end, oriented as in the exact pass.
        auto outSeq = [&](uint64_t p) {
            const Unitig& n = nodes[nodeOf(p)];
            return endOf(p) == 1 ? n.seq : reverseComplement(n.seq);
        };
        auto inSeq = [&](uint64_t p) {
            const Unitig& n = nodes[nodeOf(p)];
            return endOf(p) == 0 ? n.seq : reverseComplement(n.seq);
        };
        struct StubCandidate { uint64_t p, q; size_t tp, tq, ov; };
        std::vector<StubCandidate> found;
        std::unordered_map<uint64_t, int> partners;
        if (minOv + 1 < K1) {
            for (const auto& pr : *nominated) {
                // One unordered pair is one physical join: read it out of p, into q.
                const uint64_t p = pr.first, q = pr.second;
                if (nodeOf(p) == nodeOf(q) || !isOpen(p) || !isOpen(q)) continue;
                const std::string out = outSeq(p), in = inSeq(q);
                bool hit = false;
                StubCandidate best{};
                // total == 0 is the exact pass's decision and is never revisited here.
                for (size_t total = 1; total <= 2 * maxStub && !hit; ++total) {
                    for (size_t tp = 0; tp <= std::min(total, maxStub) && !hit; ++tp) {
                        const size_t tq = total - tp;
                        if (tq > maxStub) continue;
                        const std::string tail = out.substr(out.size() - tp - K1, K1);
                        const std::string head = in.substr(tq, K1);
                        for (size_t ov = K1 - 1; ov >= minOv; --ov) {
                            if (tail.compare(K1 - ov, ov, head, 0, ov) == 0) {
                                if (complexityOk(tail.substr(K1 - ov), ov)) {
                                    best = {p, q, tp, tq, ov};
                                    hit = true;
                                }
                                break;   // longest overlap at this trim decides
                            }
                            if (ov == minOv) break;
                        }
                    }
                }
                if (!hit) continue;
                found.push_back(best);
                ++partners[p];
                ++partners[q];
            }
        }
        auto shed = [&](uint64_t p, size_t t) {
            if (!t) return;
            std::string& s = nodes[nodeOf(p)].seq;
            if (endOf(p) == 1) s.erase(s.size() - t); else s.erase(0, t);
        };
        for (const StubCandidate& c : found) {
            if (partners[c.p] != 1 || partners[c.q] != 1) continue;
            if (!isOpen(c.p) || !isOpen(c.q)) continue;
            shed(c.p, c.tp);
            shed(c.q, c.tq);
            const std::string out = outSeq(c.p), in = inSeq(c.q);
            std::string bridge = out.substr(out.size() - K1);   // the tail's last k-1
            bridge += in.substr(c.ov, K1 - c.ov);               // the missing bases
            Unitig nb;
            nb.seq = std::move(bridge);
            nb.coverage = std::min(nodes[nodeOf(c.p)].coverage, nodes[nodeOf(c.q)].coverage);
            const uint32_t b = static_cast<uint32_t>(nodes.size());
            nodes.push_back(std::move(nb));
            addLink(nodeOf(c.p), endOf(c.p), b, 0);
            addLink(b, 1, nodeOf(c.q), endOf(c.q));
            ++stubAdded;
        }
    }
    if (stubJoins) *stubJoins = stubAdded;
    return exactAdded + stubAdded;
}

void UnitigGraph::simplify(double meanCoverage, int readLength, bool verbose,
                           double bubbleCoverageLimit, int maxRounds,
                           std::vector<SimplifyRoundStats>* rounds, double errorThreshold) {
    simplifyRun(meanCoverage, readLength, verbose, bubbleCoverageLimit, maxRounds, rounds,
                errorThreshold, false);
}

// The round loop. cleanupPass = false is simplify(). cleanupPass = true is the stage after gap
// closing (v1.8 PORT 5.7, TESSERACT_SPADES_CLEANUP; entered from simplifyAfterGapClose): the same
// tip and bubble rules with the same bounds at their full values, no connection, isolated or
// locally-weak removal and no dead-end join, two passes always and then until a pass removes
// nothing, ten at most. It shares this body so that the two cannot drift apart.
//
// The v1.8 graph flags (src/v18_flags.h; the port specification 5.1-5.8) are read once,
// here. With all of them off, and cleanupPass false, every statement below computes what it
// computed in 1.7.0.
void UnitigGraph::simplifyRun(double meanCoverage, int readLength, bool verbose,
                              double bubbleCoverageLimit, int maxRounds,
                              std::vector<SimplifyRoundStats>* rounds, double errorThreshold,
                              bool cleanupPass) {
    const v18::GraphRules v18g = v18::graphRules();
    // Tip clipping is where TesserACT and SPAdes differ most. SPAdes clips tips up to
    //     max(min(k, read_length/2) * 3.5, read_length)
    // and removes any whose coverage is below 2.0x the best alternative (rctc 2.0).
    // TesserACT clips up to max(2k, read_length) at 0.19-0.40x: 1.7x shorter and 5-10x
    // more conservative. Unclipped tips are exactly what stops a graph resolving into
    // long unitigs, and they proliferate at low coverage -- where the measured gap lives.
    // Both bounds are overridable so the trade-off against genome fraction can be
    // measured rather than assumed.
    const double kTipLenMult = [] {
        // Swept against SPAdes' tc_lb 3.5 on low-coverage strains. TesserACT's legacy
        // ceiling of max(2k, readLength) is ~1.7x shorter than SPAdes', and the LENGTH
        // bound -- not the coverage ratio -- is what dominates: on one thin library the ratio
        // change alone gave 24,171 while ratio+length gave 353,308 against a legacy
        // 8,989, a 39x gain, with genome fraction RISING 95.48 -> 95.78.
        return env::real("TESSERACT_TIP_LEN_MULT", 3.5);
    }();
    const double kTipRatio = [] {
        // SPAdes uses rctc 2.0. Swept here, 1.0 beat 2.0 on the strain with the largest
        // gain (353,308 vs 173,770), so copying their constant would have left half the
        // improvement behind. Different strains prefer different values, which is the
        // argument for measuring rather than adopting.
        return env::real("TESSERACT_TIP_RATIO", 1.0);
    }();
    size_t tipLen = static_cast<size_t>(std::max(2 * k_, readLength));
    if (kTipLenMult > 0) {
        const double kk = std::min<double>(k_, readLength / 2.0);
        tipLen = static_cast<size_t>(std::max(kk * kTipLenMult,
                                              static_cast<double>(readLength)));
    }
    // v1.8 PORT 5.8 (TESSERACT_SPADES_UNITS): SPAdes measures a length in k-mers and its K is
    // k - 1, so its bounds reach k - 1 bases further than the same formula read in bases, and it
    // takes RL/2 as an integer and rounds the product half up. A unitig of n k-mers is
    // n + k - 1 bases, so the bound in k-mers plus k - 1 is the bound in bases for every
    // comparison below (tips, connections, isolated unitigs).
    const size_t unitsK1 = static_cast<size_t>(std::max(0, k_ - 1));
    if (v18g.spadesUnits) {
        tipLen = (kTipLenMult > 0 ? spadesLengthBound(k_, readLength, kTipLenMult) : tipLen) + unitsK1;
    }
    const size_t bubbleLen = static_cast<size_t>(std::max(3 * k_, 2 * readLength));

    // fix 29 / fix 36 counters and the fix 29 flag, read on every call.
    const bool countAll = fixflags::fixLevel("TESSERACT_FIX_SIMPLIFY_COUNT_ALL") > 0;
    size_t hiddenStops = 0, roundsRun = 0;
    double stoppedAtRamp = 0.0;
    size_t joinSetting = 0, jdePairs = 0, jdeCalls = 0, jdeSkipped = 0, jdeJoined = 0;
    size_t pathBulgeNodes = 0, pathBulgeVetoed = 0;   // v1.8 G1, for the rung's log line

    // v1.8 PORT 5.5 (TESSERACT_SPADES_SCHEDULE): ten iterations, all of them run whatever they
    // remove, with the connection bound at i/10 of its full value and the tip and bubble rules
    // at full strength from the first; then the same iteration at the full bound until one
    // removes nothing, ten more at most. maxRounds is not consulted. The cleanup pass has its
    // own limit (ten) and no ramp.
    const bool spadesLoop = v18g.spadesSchedule && !cleanupPass;
    // v1.8 PORT 5.9 (TESSERACT_SPADES_EC_BOUND): the assembler passes the fitted bound
    // (ecfit, reads-only histogram) as errorThreshold; here it is what the connection cut
    // (times i/10) and the long tips (unramped) are measured against, as TESSERACT_FITTED_EC
    // does. It needs the ordered connection pass and the schedule: without them it does nothing.
    const bool ecBoundOn = v18g.spadesEcBound && v18g.spadesEcOrder && v18g.spadesSchedule && !cleanupPass;
    // v1.8 S1 (TESSERACT_SIMPLIFY_CONVERGE): stop on the first quiet round exactly as 1.7 does,
    // but if the 1.7 round budget (maxRounds) runs out while rounds still change something,
    // keep going at the ramp reached (1.0) until a round changes nothing, 64 rounds at most. The SPAdes schedule has its
    // own convergence rule and takes precedence.
    const bool converge = v18g.simplifyConverge && !cleanupPass && !spadesLoop;
    // TESSERACT_ROUNDS_TO_FULL (default off, on for --meta): the bounds rise from round to round, and without it the first
    // quiet round ends them. In a mixture the bound for loose pieces reaches the depth of one word only near the end, so
    // whether some 8,000 of them go or stay hung on one last tip in round 7 (a simulated mixture, k=77 against k=87).
    const bool toFullRamp = kMeta && env::on("TESSERACT_ROUNDS_TO_FULL", false) && !cleanupPass;
    constexpr int kConvergeCap = 64;
    const int roundLimit = cleanupPass ? 10 : (spadesLoop ? 20 : (converge ? std::max(maxRounds, kConvergeCap) : maxRounds));
    for (int round = 0; round < roundLimit; ++round) {
        // Aggressiveness ramps up across rounds: early passes only remove the
        // obviously spurious, so genuine low-coverage sequence survives long
        // enough to be joined into something defensible.
        const double ramp = cleanupPass ? 1.0
                            : spadesLoop ? std::min(1.0, static_cast<double>(round + 1) / 10.0)
                            : std::min(converge ? 1.0 : 1e9,
                                       0.4 + 0.6 * static_cast<double>(round) /
                                                 static_cast<double>(std::max(1, maxRounds - 1)));
        // What the tip rules are scaled by: the round's ramp, except under the SPAdes schedule,
        // where only the connection bound is ramped.
        const double tipRamp = spadesLoop ? 1.0 : ramp;
        SimplifyRoundStats st;
        st.round = round + 1;
        // What this round's decision-ledger rows carry (report-only).
        ledgerRound_ = round + 1;
        ledgerDepth_ = meanCoverage;
        ledgerReadLen_ = readLength;
        ledgerCleanup_ = cleanupPass;
        QueuedPassStats queued;
        // v1.8 SC: the library's strand model, fitted on the graph as this round finds it.
        if (sc_ && !cleanupPass) sc_->refit(*this, round + 1, verbose);

        double tipRatio = kTipRatio > 0 ? kTipRatio * tipRamp : 0.35 * tipRamp + 0.05;
        // v1.8 PORT 5.10 (TESSERACT_SPADES_TIP_RCTC): SPAdes' constant ratio, no ramp, and
        // "<=" rather than "<" (a hair above the ratio, so a tip exactly at ratio x (sibling + 1)
        // goes). The sibling + 1 of the relative rule is the absolute branch's, on by default.
        if (v18g.spadesTipRctc > 0) tipRatio = std::nextafter(v18g.spadesTipRctc, 1e300);
        // The absolute branch. Length coefficient 10 against the relative branch's 3.5,
        // and the coverage bound is the same error threshold the chimera cut uses, so the
        // two agree on what "thin" means. Off unless a bound is supplied.
        // On by default. Measured on 38 non-clonal S. aureus isolates against a control
        // that reproduces the previous binary byte-for-byte: together with the
        // distribution-aware ladder this gives genome fraction 22 better / 7 worse
        // (p=0.001), largest alignment +14.5% (11/3, p=0.038) and 11.4% fewer contigs
        // (16/9, p=0.031), at no structural cost -- misassemblies 3/2, duplication 5/4,
        // mismatches not significant. Set to 0 to restore the relative-only tip rule.
        const double kTipAbsMult = env::real("TESSERACT_TIP_ABS_MULT", 10.0);
        size_t tipAbsLen = 0;
        double tipAbsCov = 0.0;
        if (kTipAbsMult > 0) {
            const double ecK = std::min<double>(k_, readLength / 2.0);
            tipAbsLen = static_cast<size_t>(
                std::max(kTipAbsMult * ecK, static_cast<double>(readLength)));
            if (v18g.spadesUnits) tipAbsLen = spadesLengthBound(k_, readLength, kTipAbsMult) + unitsK1;
            // Same bound the erroneous-connection cut uses below, so the two agree on
            // what counts as error-level coverage.
            // graph-7: the cleanup pass measures long tips against the same fitted bound as the rounds.
            const bool kFittedEcTip = env::on("TESSERACT_FITTED_EC", false) ||
                                      (v18g.spadesEcBound && v18g.spadesEcOrder && v18g.spadesSchedule);
            tipAbsCov = (kFittedEcTip && errorThreshold > 0)
                            ? errorThreshold * tipRamp
                            : std::max(meanCoverage * 0.12, 3.0) * tipRamp;
        }
        if (v18g.spadesTipTopology || v18g.spadesTipRequeue) {
            // v1.8 PORT 5.3 / 5.4: the same two rules, on SPAdes' tip topology and/or as a
            // queued pass (graph.h).
            st.tipsRemoved = removeTipsSpades(tipLen, tipRatio, tipAbsLen, tipAbsCov,
                                              v18g.spadesTipTopology, v18g.spadesTipRequeue, &queued);
            st.merged += queued.merged;
        } else {
            st.tipsRemoved = removeTips(tipLen, tipRatio, tipAbsLen, tipAbsCov);
        }
        st.merged += compact();
        if (v18g.spadesBulgeRatio > 0) {
            // v1.8 PORT 5.2: SPAdes' relative bulge rule in place of popBubbles; the absolute
            // cap (bubbleCoverageLimit) and TESSERACT_BUBBLE_RELATIVE are not consulted.
            BulgeOptions bo;
            bo.paths = v18g.spadesBulgePaths;
            bo.project = v18g.spadesBulgeProject;
            bo.guards = v18g.bubbleGuards;
            st.bubblesPopped = removeBulgesSpades(v18g.spadesBulgeRatio, 0.95, &queued, bo);
            st.merged += queued.merged;
        } else {
            // A true error bubble sits well below even the half-depth a two-copy
            // split would give, which is what separates it from real divergence.
            st.bubblesPopped = popBubbles(bubbleLen, 0.95, meanCoverage * bubbleCoverageLimit,
                                          v18g.bubbleGuards);
        }
        st.merged += compact();
        // v1.8 SC: with the strand model on for this library the superbubble pass also runs, at the
        // undecided ratio; each candidate's class decides (the pass is a no-op when the gate is off).
        // Additive mode: the pass runs whenever the gate is open, with or without TESSERACT_PATH_BULGE (SC-5): it is the pass
        // the release does not have, so the full strand rule applies in it.
        const bool scBulgePass = sc_ && sc_->bubbles() && (v18g.pathBulge > 0 || (sc_->cfg().additive && sc_->errorsOn()));
        const double pathBulgeRatio = scBulgePass ? std::max(v18g.pathBulge, sc_->undCapNow()) : v18g.pathBulge;
        if (pathBulgeRatio > 0) {
            // v1.8 G1 (TESSERACT_PATH_BULGE): the nested error structures popBubbles cannot walk.
            PathBulgeStats pb;
            st.bubblesPopped += removePathBulges(pathBulgeRatio, bubbleLen, 0.95, meanCoverage,
                                                 v18g.bubbleGuards, &pb, scBulgePass && sc_->cfg().additive ? v18g.pathBulge : -1.0);
            pathBulgeNodes += pb.removedNodes;
            pathBulgeVetoed += pb.vetoed;
            st.merged += compact();
        }
        const double chimeraFactor = env::real("TESSERACT_CHIMERA_FACTOR", 0.12);
        // Cutting long low-coverage connectors risks severing real sequence,
        // so the operation stays confined to short ones. Raising this ceiling
        // was measured and cost genome fraction without buying contiguity.
        //
        // The THRESHOLD, though, was provably inert wherever it mattered. A unitig's
        // coverage can never fall below the k-mer abundance cutoff, which is 2 in 99% of
        // strain x k pairs; meanCoverage * 0.12 * ramp only clears 2 once meanCoverage
        // passes ~17 at full ramp and ~41 at the opening ramp. Measured across the
        // benchmark: 0 removals in 38/38 strains where peak*0.12 < 2, and those strains
        // have a median NGA50 ratio of 0.471 against SPAdes. Chimera removal is also the
        // single operation that most separates winners from losers at the top rung.
        //
        // So give it a floor just above the abundance cutoff. Below that the call is a
        // no-op dressed up as a simplification step.
        const double chimeraFloor = env::real("TESSERACT_CHIMERA_FLOOR", 3.0);
        // Fitted per rung when available, otherwise the fixed multiple of the mean. A
        // fixed multiple cannot track a threshold that moves across a ladder; the fitted
        // one is read from this rung's own count histogram.
        const bool kFittedEc = env::on("TESSERACT_FITTED_EC", false) || ecBoundOn;
        const double chimeraCut =
            (kFittedEc && errorThreshold > 0)
                ? errorThreshold * ramp
                : std::max(meanCoverage * chimeraFactor * ramp, chimeraFloor * ramp);
        // Length ceiling. SPAdes uses 2*max(5*min(k, RL/2), RL) - 1 -- at k=55/RL=150
        // that is 549 bp against TesserACT's 2k = 110, a 5x difference, and the largest
        // single numerical divergence between the two. Real chimeras and IS-boundary
        // mis-junctions run 200-500 bp, so a 110 bp ceiling cannot see them, and each
        // survivor is a contig break. Klebsiella carries dozens of IS copies and seven
        // rRNA operons, so those breaks are not rare.
        //
        // Raising this was measured before and cost genome fraction -- but that was with
        // the broken gate above, which cut connectors having no alternative path. With a
        // real outdeg/indeg gate the operation can only remove edges whose junctions both
        // survive, which is what makes the longer reach safe.
        const double kEcLenMult = env::real("TESSERACT_EC_LEN_MULT", 5.0);
        const double ecK = std::min<double>(k_, readLength / 2.0);
        size_t ecLen = static_cast<size_t>(
            2.0 * std::max(kEcLenMult * ecK, static_cast<double>(readLength)) - 1.0);
        if (v18g.spadesUnits) {
            const size_t half = spadesLengthBound(k_, readLength, kEcLenMult);
            ecLen = (half > 0 ? 2 * half - 1 : 0) + unitsK1;
        }
        if (cleanupPass) {
            // v1.8 PORT 5.7: no connection removal after gap closing.
        } else if (v18g.spadesEcOrder) {
            // v1.8 PORT 5.1: ascending coverage, re-test, compress, re-queue (graph.h). The
            // queue is filled up to the bound this rung reaches at the end of its ramp.
            const double fullCut = (kFittedEc && errorThreshold > 0)
                                       ? errorThreshold
                                       : std::max(meanCoverage * chimeraFactor, chimeraFloor);
            st.chimerasRemoved = removeErroneousConnectionsOrdered(
                chimeraCut, fullCut, ecLen, env::real("TESSERACT_EC_RELATIVE", 0.0), &queued);
            st.merged += queued.merged;
        } else {
            st.chimerasRemoved = removeErroneousConnections(chimeraCut, ecLen, v18g.ecAllLinks);
        }
        st.merged += compact();
        // v1.8 PORT 5.6 (TESSERACT_SPADES_ISOLATED_FINAL): no isolated removal inside the rounds;
        // removeIsolatedFinal runs once, after gap closing has had its chance to use them.
        if (!cleanupPass && !v18g.spadesIsolatedFinal) {
            st.isolatedRemoved = removeIsolated(meanCoverage * 0.25 * ramp, tipLen);
        } else if (!cleanupPass) {
            // graph-1: error-level islands (at or below the rung's error bound, any length) still
            // go inside the rounds, so the late gap closer never bridges them; plausible depth
            // is deferred to removeIsolatedFinal.
            const double islandBound = std::min(meanCoverage * 0.25 * ramp, isolatedErrorBound(meanCoverage, errorThreshold));
            st.isolatedRemoved = removeIsolated(islandBound, std::numeric_limits<size_t>::max(), "isolated_error");
        }

        // Local weakness, for the replicons a global cutoff cannot serve.
        // On by default. Over the whole 40-isolate panel: genome fraction
        // 98.83 -> 99.06, past SPAdes' 98.95, and of 78 plasmids those
        // recovered at 99% or better rise from 41 to 62 against SPAdes' 68,
        // with none left below half recovery and 78 of 78 past the 90% mark,
        // matching SPAdes. Misassemblies go 13 -> 16, still well under SPAdes'
        // 26, and mismatches 0.14 -> 0.21 against its 0.44 -- the extra
        // sequence recovered is repeat-adjacent and carries more of them.
        // Set TESSERACT_LOCAL_WEAK=0 to turn it off.
        const double localWeak = env::real("TESSERACT_LOCAL_WEAK", 0.10);
        if (localWeak > 0 && !cleanupPass) {
            // v1.8 M9 (TESSERACT_LOCAL_WEAK_GUARD): the connector length ceiling as the cap.
            st.lowDepthRemoved += removeLocallyWeak(localWeak, meanCoverage * 0.25,
                                                    v18g.localWeakGuard ? ecLen : 0, v18g.localWeakGuard);
            st.merged += compact();
        }

        // A missing k-mer breaks the graph where the sequence itself does not.
        // Rejoining loose ends that overlap exactly recovers edges no decision
        // rule could, because there was no edge to decide between.
        // Default was 0, so this never executed in any of 666 benchmark assemblies --
        // an implemented, tested recovery step that no user has ever run. Dead ends do
        // not clear across simplification (3,660 -> 1,895 over twelve rounds on a typical
        // strain), and an exact overlap between two loose ends is evidence no decision
        // rule can supply, because there was no edge to decide between. Default it on at
        // a conservative overlap; set 0 to restore the old behaviour.
        const size_t joinOverlap = static_cast<size_t>(env::integer("TESSERACT_JOIN_DEADENDS", 31));
        // fix 36 (1.4-dev, output-neutral): joinDeadEnds forces its overlap to exactly k-1,
        // and build() has already linked every exact (k-1) overlap, so on this path it has
        // never joined anything (0 over 36 panel graphs and 1,516 randomised rounds) while
        // copying every dead-end unitig each round. It now runs only when the cheap exact
        // pair count says it could join something; otherwise it and the compact() after it
        // are skipped. That compact() would have merged nothing the one below does not, so
        // the graph and st.merged are unchanged.
        joinSetting = joinOverlap;
        if (joinOverlap > 0 && !cleanupPass) {
            const size_t pairs = countExactK1DeadEndPairs(*this, threads_);
            jdePairs += pairs;
            if (pairs > 0) {
                st.deadEndsJoined = joinDeadEnds(joinOverlap);
                st.merged += compact();
                ++jdeCalls;
                jdeJoined += st.deadEndsJoined;
            } else {
                ++jdeSkipped;
            }
        }
        st.merged += compact();

        st.unitigs = liveCount();
        st.n50 = n50();
        // A rising dead-end count means cleaning is fragmenting the graph
        // rather than tidying it, which is worth seeing in the report.
        st.deadEnds = totalDeadEnds();
        st.totalLength = totalLength();
        size_t changes = st.tipsRemoved + st.bubblesPopped +
                         st.chimerasRemoved + st.isolatedRemoved;
        // fix 29 (1.4-dev, TESSERACT_FIX_SIMPLIFY_COUNT_ALL=1, default off): a round whose only
        // deletions were locally-weak unitigs (or whose only edits were dead-end joins) still
        // changed the graph, and the tips and connectors it exposed deserve the next,
        // stronger-ramped round. The legacy rule stopped there.
        const size_t hidden = st.lowDepthRemoved + st.deadEndsJoined;
        if (changes == 0 && hidden > 0) ++hiddenStops;
        if (countAll) changes += hidden;
        if (rounds) rounds->push_back(st);

        if (verbose) {
            std::fprintf(stderr,
                         "    %s %-2d tips=%-6zu bubbles=%-5zu chimeras=%-5zu isolated=%-5zu"
                         "lowdepth=%-5zu deadends=%-5zu "
                         "  unitigs=%-8zu N50=%zu\n",
                         cleanupPass ? "cleanup" : "round",
                         round + 1, st.tipsRemoved, st.bubblesPopped, st.chimerasRemoved,
                         st.isolatedRemoved, st.lowDepthRemoved, st.deadEnds,
                         st.unitigs, st.n50);
        }
        ++roundsRun;
        stoppedAtRamp = ramp;
        if (cleanupPass) {
            if (round >= 1 && changes == 0) break;    // two passes always, then until quiet
        } else if (spadesLoop) {
            if (round >= 10 && changes == 0) break;   // the ten ramped iterations always run
        } else if (toFullRamp && ramp < 1.0) {
            continue;   // a quiet round below full strength says nothing about the stronger ones
        } else if (converge) {
            if (changes == 0) break;   // quiet where 1.7 would stop; never forced up to ramp 1.0 (S1)
        } else if (changes == 0) {
            break;
        }
    }
    ledgerRound_ = 0;
    ledgerDepth_ = -1.0;
    ledgerCleanup_ = false;

    // v1.8: which SPAdes ports shaped this rung's rounds. Printed only when one is on, so a
    // default log is the 1.7.0 log. stderr only.
    if (verbose && !cleanupPass &&
        (v18g.spadesEcOrder || v18g.spadesBulgeRatio > 0 || v18g.spadesTipTopology ||
         v18g.spadesTipRequeue || v18g.spadesSchedule || v18g.spadesIsolatedFinal ||
         v18g.spadesUnits)) {
        std::fprintf(stderr,
                     "  k=%-3d [spades_ports] ec_order=%d bulge_ratio=%g tip_topology=%d tip_requeue=%d "
                     "schedule=%d isolated_final=%d units=%d rounds=%zu tipLen=%zu\n",
                     k_, v18g.spadesEcOrder ? 1 : 0, v18g.spadesBulgeRatio,
                     v18g.spadesTipTopology ? 1 : 0, v18g.spadesTipRequeue ? 1 : 0,
                     v18g.spadesSchedule ? 1 : 0, v18g.spadesIsolatedFinal ? 1 : 0,
                     v18g.spadesUnits ? 1 : 0, roundsRun, tipLen);
    }

    // v1.8: the flags that act on the graph rules of this rung, one line each, only when set.
    if (verbose && !cleanupPass && (converge || v18g.pathBulge > 0 || v18g.bubbleGuards ||
                                    v18g.spadesTipRctc > 0 || v18g.ecAllLinks || v18g.localWeakGuard ||
                                    ecBoundOn)) {
        std::fprintf(stderr,
                     "  k=%-3d [graph_rules] converge=%d rounds=%zu cap=%d path_bulge=%g "
                     "path_bulge_nodes=%zu path_bulge_vetoed=%zu bubble_guards=%d tip_rctc=%g "
                     "ec_all_links=%d local_weak_guard=%d ec_bound=%d\n",
                     k_, converge ? 1 : 0, roundsRun, kConvergeCap, v18g.pathBulge, pathBulgeNodes,
                     pathBulgeVetoed, v18g.bubbleGuards ? 1 : 0, v18g.spadesTipRctc,
                     v18g.ecAllLinks ? 1 : 0, v18g.localWeakGuard ? 1 : 0, ecBoundOn ? 1 : 0);
    }
    // v1.8 per-rung diagnostic (the unitig count and graph N50 this rung's rounds ended on).
    // Only with the ledger on, so that a log compared against a golden file is unchanged.
    if (verbose && !cleanupPass && ledger::enabled()) {
        std::fprintf(stderr, "  k=%-3d [graph_rung] rounds=%zu unitigs=%zu N50=%zu totalLength=%zu\n", k_,
                     roundsRun, liveCount(), n50(), totalLength());
    }

    // Counter lines on every call, zeros included (OBJECTIVE amendment A2). stderr only.
    if (verbose && !cleanupPass) {
        std::fprintf(stderr,
                     "  k=%-3d [simplify_count_all] enabled=%d rounds=%zu stoppedAtRho=%.3f "
                     "hiddenStops=%zu\n",
                     k_, countAll ? 1 : 0, roundsRun, stoppedAtRamp, hiddenStops);
        const size_t K1 = k_ > 0 ? static_cast<size_t>(k_ - 1) : 0;
        // joinDeadEnds clamps the request to >= 8, returns at once when that exceeds k-1,
        // and otherwise tests only k-1: `effective` is the overlap it would actually test.
        const size_t effective =
            joinSetting == 0 ? 0 : (K1 >= std::max<size_t>(joinSetting, 8) ? K1 : 0);
        std::fprintf(stderr,
                     "  k=%-3d [joindeadends] requested=%zu effective=%zu roundsSkipped=%zu "
                     "pairsFound=%zu calls=%zu joined=%zu\n",
                     k_, joinSetting, effective, jdeSkipped, jdePairs, jdeCalls, jdeJoined);
    }
}

// ---------------------------------------------------------------------------
// Reporting
// ---------------------------------------------------------------------------

size_t UnitigGraph::liveCount() const {
    size_t n = 0;
    for (const Unitig& u : nodes) if (!u.deleted) ++n;
    return n;
}

size_t UnitigGraph::totalLength() const {
    size_t n = 0;
    for (const Unitig& u : nodes) if (!u.deleted) n += u.seq.size();
    return n;
}

size_t UnitigGraph::n50() const {
    std::vector<size_t> lens;
    lens.reserve(nodes.size());
    size_t total = 0;
    for (const Unitig& u : nodes) {
        if (u.deleted) continue;
        lens.push_back(u.seq.size());
        total += u.seq.size();
    }
    if (lens.empty()) return 0;
    ::steady::sort(lens.begin(), lens.end(), std::greater<size_t>());
    size_t acc = 0;
    for (size_t l : lens) {
        acc += l;
        if (acc * 2 >= total) return l;
    }
    return lens.back();
}

double UnitigGraph::medianCoverage() const {
    std::vector<double> cov;
    for (const Unitig& u : nodes) {
        if (!u.deleted && u.seq.size() >= static_cast<size_t>(2 * k_)) cov.push_back(u.coverage);
    }
    if (cov.empty()) return 0;
    std::nth_element(cov.begin(), cov.begin() + static_cast<long>(cov.size() / 2), cov.end());
    return cov[cov.size() / 2];
}

void UnitigGraph::stats(const char* label, bool verbose) const {
    if (!verbose) return;
    std::fprintf(stderr, "  %-22s unitigs=%-8zu total=%-12zu N50=%-10zu medCov=%.1f\n",
                 label, liveCount(), totalLength(), n50(), medianCoverage());
}

void UnitigGraph::toContigs(size_t minLen, std::vector<std::string>& seqs,
                            std::vector<double>& covs) const {
    for (const Unitig& u : nodes) {
        if (u.deleted || u.seq.size() < minLen) continue;
        seqs.push_back(u.seq);
        covs.push_back(u.coverage);
    }
}

std::string UnitigGraph::validate() const {
    for (uint32_t u = 0; u < nodes.size(); ++u) {
        if (nodes[u].deleted) {
            if (!nodes[u].ends[0].empty() || !nodes[u].ends[1].empty()) {
                return "deleted node " + std::to_string(u) + " still has links";
            }
            continue;
        }
        if (nodes[u].seq.size() < static_cast<size_t>(k_)) {
            return "node " + std::to_string(u) + " is shorter than k";
        }
        for (int e = 0; e < 2; ++e) {
            for (const Link& l : nodes[u].ends[e]) {
                if (l.to >= nodes.size()) return "node " + std::to_string(u) + " links out of range";
                if (nodes[l.to].deleted) {
                    return "node " + std::to_string(u) + " links to deleted node " +
                           std::to_string(l.to);
                }
                const auto& back = nodes[l.to].ends[l.toEnd];
                if (std::find(back.begin(), back.end(), Link{u, static_cast<uint8_t>(e)}) == back.end()) {
                    return "asymmetric link " + std::to_string(u) + ":" + std::to_string(e) +
                           " -> " + std::to_string(l.to) + ":" + std::to_string(l.toEnd);
                }
            }
        }
    }
    return "";
}

}  // namespace ts
