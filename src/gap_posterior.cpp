#include "gap_posterior.h"
#include "worker_pool.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <thread>
#include <tuple>
#include <unordered_map>

#include "copy_test.h"
#include "dropout_single.h"
#include "graph.h"
#include "kmer.h"
#include "seqio.h"
#include "tip_overlap.h"
#include "util.h"
#include "word_tables.h"
#include "steady_sort.h"

namespace ts {
namespace gappost {

double poissonTail(uint64_t n, double mean) {
    if (n == 0) return 1.0;
    if (!(mean > 0)) return 0.0;
    const double top = std::exp(static_cast<double>(n) * std::log(mean) - mean - std::lgamma(n + 1.0));
    if (mean < static_cast<double>(n) + 1) {          // the tail itself: no cancellation
        double term = top, sum = top;
        for (uint64_t i = n + 1; term > sum * 1e-17; ++i) sum += term *= mean / static_cast<double>(i);
        return std::min(1.0, sum);
    }
    double term = top, sum = 0;                        // 1 - P(X < n), summed downwards
    for (uint64_t i = n; i > 0 && term > 1e-300; --i) sum += term *= static_cast<double>(i) / mean;
    return std::max(0.0, 1.0 - sum);
}

double poissonUpper95(double events) {
    const uint64_t n = static_cast<uint64_t>(std::max(0.0, std::ceil(events)));
    double lo = 0, hi = static_cast<double>(n) + 10 + 5 * std::sqrt(static_cast<double>(n) + 1);
    for (int i = 0; i < 60; ++i) {                     // P(X <= n | mu) = 0.05
        const double mid = (lo + hi) / 2;
        (poissonTail(n + 1, mid) < 0.95 ? lo : hi) = mid;
    }
    return hi;
}

double thinnedPoisson(uint64_t n, double lambda) {
    if (lambda < 1e-9) return n == 0 ? 1.0 : 0.0;
    return poissonTail(n + 1, lambda) / lambda;        // integral of Poisson(n; t lambda) over t
}

double overlapRatio(size_t match, size_t mismatch, double q, double floorNull) {
    q = std::min(0.999, std::max(0.25, q));
    const double m = static_cast<double>(match), x = static_cast<double>(mismatch);
    const double logAdjacent = m * std::log1p(-kTipError) + x * std::log(kTipError / 3);
    double logNull = m * std::log(q) + x * std::log((1 - q) / 3);
    if (mismatch == 0 && floorNull > 0) logNull = std::max(logNull, std::log(std::min(1.0, floorNull)));
    return std::exp(std::min(600.0, logAdjacent - logNull));
}

double matchingLowerBound(double w, double rivalsA, double rivalsB, double otherGaps) {
    // Take any matching without the join and drop the partners of a and b: at most (1 + rivalsA)
    // (1 + rivalsB) such matchings, by weight, lie over each one that leaves both ends free.
    if (!(w > 0)) return 0;
    return w / (w + otherGaps + (1 + rivalsA) * (1 + rivalsB));
}

std::vector<size_t> countCopies(const std::vector<std::string>& sequences, const std::vector<std::string>& words, int threads) {
    std::vector<size_t> count(words.size(), 0);
    if (words.empty()) return count;
    // Every word and its reverse complement (2 * i, 2 * i + 1) filed under the code of its first kFile bases.
    std::vector<std::string> patterns;
    for (const std::string& w : words) { patterns.push_back(w); patterns.push_back(reverseComplement(w)); }
    std::vector<std::vector<size_t>> filed(size_t{1} << (2 * kFile));
    for (size_t i = 0; i < patterns.size(); ++i) {
        size_t f = 0;
        bool plain = patterns[i].size() >= kFile;
        for (size_t p = 0; plain && p < kFile; ++p) { const int c = baseCode(patterns[i][p]); plain = c >= 0; f = f * 4 + static_cast<size_t>(std::max(0, c)); }
        if (plain) filed[f].push_back(i);
    }
    const size_t mask = filed.size() - 1;
    std::vector<std::atomic<size_t>> seen(words.size());
    for (auto& x : seen) x = 0;
    constexpr size_t kBlock = 64;
    shareOut((sequences.size() + kBlock - 1) / kBlock, threads, [&](size_t q) {
        for (size_t at = q * kBlock; at < std::min(sequences.size(), (q + 1) * kBlock); ++at) {
            const std::string& s = sequences[at];
            size_t f = 0, valid = 0;
            for (size_t p = 0; p < s.size(); ++p) {
                const int c = baseCode(s[p]);
                if (c < 0) { valid = 0; continue; }
                f = (f * 4 + static_cast<size_t>(c)) & mask;
                if (++valid < kFile) continue;
                for (const size_t i : filed[f]) if (s.compare(p + 1 - kFile, patterns[i].size(), patterns[i]) == 0) ++seen[i / 2];
            }
        }
    });
    count.assign(seen.begin(), seen.end());
    return count;
}

double InsertModel::meanExcess(double x) const {
    auto sumAt = [&](double at) {
        double sum = 0;
        for (size_t s = 0; s < pdf.size(); ++s) sum += pdf[s] * std::max(0.0, static_cast<double>(s) - at);
        return sum;
    };
    // Asked for at every distance of every pair of ends: thousands of ends make that minutes.
    if (x >= static_cast<double>(pdf.size())) return 0;
    const long whole = static_cast<long>(x);
    if (x < 0 || static_cast<double>(whole) != x) return sumAt(x);
    if (excess.size() != pdf.size()) excess.assign(pdf.size(), -1.0);
    double& known = excess[static_cast<size_t>(whole)];
    if (known < 0) known = sumAt(x);
    return known;
}

std::vector<size_t> arrayShifts(const std::string& word, double q) {
    std::vector<size_t> out;
    if (!(q < 1)) return out;
    for (size_t d = 1; d < word.size(); ++d) {
        // This shift or a smaller one by accident: q^(n - d) + q^(n - d + 1) + ...
        if (std::pow(q, static_cast<double>(word.size() - d)) / (1 - q) * kJoinOdds > 1) break;
        if (word.compare(d, std::string::npos, word, 0, word.size() - d) == 0) out.push_back(d);
    }
    return out;
}

InsertModel fitInserts(const std::vector<uint64_t>& histogram) {
    InsertModel model;
    double total = 0, seen = 0;
    for (uint64_t c : histogram) total += static_cast<double>(c);
    if (total <= 0) return model;
    size_t last = 0;
    while (last + 1 < histogram.size() && (seen += static_cast<double>(histogram[last])) < 0.999 * total) ++last;
    // Half width of the smoothing window: the spread of the data over the cube root of their number.
    double mean = 0, var = 0;
    for (size_t s = 0; s <= last; ++s) mean += static_cast<double>(histogram[s]) * static_cast<double>(s) / total;
    for (size_t s = 0; s <= last; ++s) var += static_cast<double>(histogram[s]) * (s - mean) * (s - mean) / total;
    const size_t half = static_cast<size_t>(std::sqrt(var) / std::cbrt(total)) + 1;
    model.pdf.assign(last + 1, 0);
    double sum = 0;
    for (size_t s = 0; s <= last; ++s) {
        double c = 0;
        for (size_t t = s > half ? s - half : 0; t <= std::min(last, s + half); ++t) c += static_cast<double>(histogram[t]);
        model.pdf[s] = c / static_cast<double>(2 * half + 1) + 1.0 / static_cast<double>(last + 1);
        sum += model.pdf[s];
    }
    for (double& p : model.pdf) p /= sum;
    return model;
}

PairWeight weighPair(const PairInput& in, const InsertModel& inserts) {
    PairWeight out;
    const int lo = -(in.k - 2), hi = inserts.reach();
    if (hi <= 0 || in.k < 3) return out;
    const size_t range = static_cast<size_t>(hi - lo + 1);
    std::vector<double> fit(range, 0.0);
    for (const Link& l : in.links) {
        for (int g = lo; g <= hi; ++g) {
            double p = 0;
            if (l.crossing) {
                const int off = std::abs(g - l.value);
                p = off == 0 ? 1 - kIndel : off <= 5 ? kIndel / 11 : kIndel / 11 / static_cast<double>(range);
            } else {
                const int s = l.value + g;
                p = s >= 0 && s <= hi ? inserts.pdf[static_cast<size_t>(s)] : 1e-3 / static_cast<double>(hi + 1);
            }
            fit[static_cast<size_t>(g - lo)] += std::log(p);
        }
    }
    // Not neighbours: the stated values are anywhere, or agree with one another about some distance.
    // The larger of the two likelihoods stands, so links that fit no distance count against a join.
    const double top = *std::max_element(fit.begin(), fit.end());
    double sum = 0, anywhere = 0;
    for (double& f : fit) sum += f = std::exp(f - top);
    for (const Link& l : in.links) anywhere -= std::log(l.crossing ? static_cast<double>(range) : 2.0 * hi);
    sum = std::max(sum, std::exp(std::min(600.0, anywhere - top + std::log(static_cast<double>(range)))));
    // Their number: n independent false links, or one false place that shows any number of them.
    const uint64_t n = in.links.size();
    const double null = n ? std::min(1.0, std::max(poissonTail(n, in.nullMean) + in.structural, 1e-300)) : 1.0;
    // An exact overlap that is an array: the tips look the same one, two, ... units further apart, up to where the
    // array is longer than both of them. The sequence then says nothing about those distances against this one.
    std::vector<double> array(range, 0.0);
    for (size_t ov = 1; ov <= static_cast<size_t>(-lo) && ov <= std::min(in.tail.size(), in.head.size()); ++ov) {
        if (in.head.compare(0, ov, in.tail, in.tail.size() - ov, ov) != 0) continue;
        const std::vector<size_t> shifts = arrayShifts(in.head.substr(0, ov), in.q);
        if (shifts.empty()) continue;
        const double ratio = overlapRatio(ov, 0, in.q, ov < in.floorNull.size() ? in.floorNull[ov] : 1.0);
        for (const size_t d : shifts)
            for (size_t at = static_cast<size_t>(-lo) - ov + d; at < range; at += d) array[at] = std::max(array[at], ratio);
    }
    for (int g = lo; g <= hi; ++g) {
        const double lambda = in.lambdaPerBase * inserts.meanExcess(g + 2 * in.anchor);
        double w = in.prior * in.contrary * thinnedPoisson(n, lambda) / null * fit[static_cast<size_t>(g - lo)] / sum;
        size_t mismatch = 0;
        const size_t ov = g < 0 ? static_cast<size_t>(-g) : 0;
        if (ov) {
            if (ov > in.tail.size() || ov > in.head.size()) continue;
            for (size_t i = 0; i < ov; ++i) mismatch += in.tail[in.tail.size() - ov + i] != in.head[i];
            const double floor = ov < in.floorNull.size() ? in.floorNull[ov] : 1.0;
            w *= std::max(array[static_cast<size_t>(g - lo)], overlapRatio(ov - mismatch, mismatch, in.q, floor));
        } else {
            w *= std::max(1.0, array[static_cast<size_t>(g - lo)]);
        }
        out.total += w;
        if (g <= 0 && mismatch == 0 && w > out.best) { out.best = w; out.overlap = static_cast<int>(ov); }
    }
    return out;
}
}  // namespace gappost

namespace {
using namespace gappost;
constexpr int kSeed = 31;
constexpr int kFar = 5000;          // the nominator's neighbourhood: only a storage bound here
constexpr int kBin = 50;

template <typename Base, typename Fn>
void forSeeds(size_t length, Base&& base, Fn&& fn) {
    constexpr uint64_t mask = (uint64_t{1} << (2 * kSeed)) - 1;
    uint64_t f = 0, r = 0;
    int valid = 0;
    for (size_t p = 0; p < length; ++p) {
        const int c = base(p);
        if (c < 0) { valid = 0; continue; }
        f = ((f << 2) | static_cast<uint64_t>(c)) & mask;
        r = (r >> 2) | (static_cast<uint64_t>(3 - c) << (2 * (kSeed - 1)));
        if (++valid >= kSeed) fn(std::min(f, r), r < f, p + 1 - kSeed);
    }
}

struct Segment {                     // a stretch of one read on one unitig
    uint64_t faced = 0;              // (unitig << 1) | the end the read runs towards
    int64_t first = 0, last = 0;     // bases from the read's 5' start to that end, by first/last seed
    int hits = 0;
};
struct Record {
    uint64_t a, b;
    gappost::Link link;
    int64_t key;
    uint64_t pair;
    int mate = 0;                    // crossing: the read that holds both ends ...
    bool fromA = false;              // ... and whether it comes out of `a` (or of `b`),
    int64_t out = 0;                 // ... with this many bases up to that tip
};
struct Fragment {                    // one molecule on two ends; its copies are the same one
    std::vector<uint64_t> pairs;
    uint64_t read = 0;
    bool fromA = false;
    int64_t out = 0;
};
uint32_t nodeOf(uint64_t end) { return static_cast<uint32_t>(end >> 1); }
std::string outOf(const UnitigGraph& g, uint64_t end) {
    const std::string& s = g.nodes[nodeOf(end)].seq;
    return end & 1 ? s : reverseComplement(s);
}
std::string lastOf(const UnitigGraph& g, uint64_t end, size_t n) {      // the last n bases of outOf
    const std::string& s = g.nodes[nodeOf(end)].seq;
    n = std::min(n, s.size());
    return end & 1 ? s.substr(s.size() - n) : reverseComplement(s.substr(0, n));
}
}  // namespace

gappost::ThinArms::ThinArms(const UnitigGraph& graph, const std::vector<double>& fragments, const std::vector<double>& placeBases,
                   const std::vector<double>& fragmentPdf, const copytest::Spread& spread)
    : graph_(graph), fragments_(fragments), placeBases_(placeBases), fragmentPdf_(fragmentPdf), spread_(spread), group_(graph.nodes.size()), limits_(spread) {
    for (uint32_t u = 0; u < group_.size(); ++u) group_[u] = u;
    const auto first = [&](uint32_t u) {
        while (group_[u] != u) u = group_[u] = group_[group_[u]];
        return u;
    };
    for (uint32_t u = 0; u < group_.size(); ++u) {
        if (graph.nodes[u].deleted) continue;
        for (const auto& side : graph.nodes[u].ends)
            for (const ts::Link& l : side) {
                const uint32_t x = first(u), y = first(l.to);
                group_[std::max(x, y)] = std::min(x, y);
            }
    }
    for (uint32_t u = 0; u < group_.size(); ++u) group_[u] = first(u);
}

const char* gappost::ThinArms::verdict(uint64_t a, uint64_t b) {
    const uint32_t u = nodeOf(a), v = nodeOf(b);
    std::set<uint64_t> goal;                        // sides through which the path has to enter
    for (const ts::Link& l : graph_.nodes[v].ends[(b ^ 1) & 1]) goal.insert((uint64_t{l.to} << 1) | l.toEnd);
    if (goal.empty() || group_[u] != group_[v]) return "";
    // The gap costs the arms fragments: at most all that are longer than the unitig, at least none, as the other
    // side goes on into the path. An arm is called thin on the one count and as deep as the path on the other.
    double arms = 0, room = 0, all = 0;
    for (const uint32_t w : {u, v}) {
        const double size = static_cast<double>(graph_.nodes[w].seq.size());
        arms += fragments_[w];
        all += placeBases_[w];
        room += placeBases_[w] * copytest::roomForFragments(size, fragmentPdf_) / size;
    }
    const auto mayBeDeeper = [&](uint32_t w) { return w != u && w != v && limits_.mayBeSeveralCopies(fragments_[w], placeBases_[w], arms, all); };
    std::unordered_map<uint64_t, uint64_t> from;    // side the walk leaves by -> the one before
    std::vector<uint64_t> open;
    for (const ts::Link& l : graph_.nodes[u].ends[(a ^ 1) & 1]) {
        const uint64_t side = (uint64_t{l.to} << 1) | l.toEnd;
        if (mayBeDeeper(l.to) && from.emplace(side, side).second) open.push_back(side);
    }
    for (size_t i = 0; i < open.size(); ++i) {
        const uint64_t side = open[i];
        for (const ts::Link& l : graph_.nodes[nodeOf(side)].ends[side & 1]) {
            const uint64_t entry = (uint64_t{l.to} << 1) | l.toEnd;
            const bool there = goal.count(entry) != 0;
            if (!there && from.count(entry ^ 1)) continue;   // on the way already
            if (!mayBeDeeper(l.to)) continue;
            if (there) {
                std::set<uint32_t> path{l.to};
                for (uint64_t at = side;; at = from[at]) { path.insert(nodeOf(at)); if (from[at] == at) break; }
                double n = 0, places = 0;
                for (const uint32_t w : path) { n += fragments_[w]; places += placeBases_[w]; }
                if (copytest::looksLikeSeveralCopies(n, places, arms, room, spread_)) return "thin_arm";
                return copytest::mayBeSeveralCopies(n, places, arms, all, spread_) ? "arm_unknown" : "";
            }
            if (from.emplace(entry ^ 1, side).second) open.push_back(entry ^ 1);
        }
    }
    return "";
}

Stats closeGapsByPosterior(UnitigGraph& graph, const SequenceStore& reads, int threads, int mode,
                           std::set<uint64_t>* spent, std::vector<dsingle::Junction>* junctions) {
    util::Timer timer;
    Stats st;
    if (threads < 1) threads = 1;
    const int k = graph.k();
    const size_t n = graph.nodes.size(), K1 = static_cast<size_t>(k - 1);
    auto dead = [&](uint64_t e) { return graph.nodes[nodeOf(e)].ends[e & 1].empty(); };
    auto length = [&](uint64_t e) { return static_cast<int64_t>(graph.nodes[nodeOf(e)].seq.size()); };
    std::vector<uint64_t> ends;
    size_t keys = 0;
    for (uint32_t u = 0; u < n; ++u) {
        if (graph.nodes[u].deleted) continue;
        keys += graph.nodes[u].seq.size();
        for (uint64_t e = 0; e < 2; ++e)
            if (dead((uint64_t{u} << 1) | e) && graph.nodes[u].seq.size() > K1) ends.push_back((uint64_t{u} << 1) | e);
    }
    st.ends = ends.size();
    auto report = [&]() {
        st.seconds = timer.elapsed();
        std::fprintf(stderr,
                     "[gap-posterior] mode=%d k=%d ends=%zu interior=%zu false_links=%zu false_places=%zu structural=%.2e reach=%d overlap_null=%.2e "
                     "linked_pairs=%zu around=%zu copies=%zu arrays=%zu away=%zu depth_scales=%zu depth_spread=%.3f passed=%zu joined=%zu %.1fs\n",
                     mode, k, st.ends, st.interior, st.falseLinks, st.falseClusters, st.structural, st.reach, st.rho, st.linkedPairs, st.around, st.copies, st.arrays, st.away, st.scales, st.spread, st.candidates,
                     st.joined, st.seconds);
        return st;
    };
    if (mode == 0) return st;
    if (!reads.paired() || ends.size() < 2 || k < 3) return report();

    // 1. Seeds that occur once in the graph.
    const UniqueWords seeds(graph, kSeed, threads);

    // Where a fragment has one place: the bases and, below, the fragments of every unitig.
    std::vector<double> placeBases(n, 0.0);
    seeds.eachPlace([&](uint64_t place) { ++placeBases[place >> 33]; });
    std::vector<size_t> firstTile(n + 1, 0);
    for (size_t u = 0; u < n; ++u) firstTile[u + 1] = firstTile[u] + (graph.nodes[u].deleted ? 0 : graph.nodes[u].seq.size() / copytest::kTile + 1);
    std::vector<std::atomic<uint32_t>> tiles(firstTile[n]);
    for (auto& x : tiles) x.store(0);

    // 2. One pass over all fragments. Bases masked by the corrector are read as sequenced: a mate
    //    over a dropout is masked there, and only exact unique seeds place it.
    const size_t bins = kFar / kBin;
    std::unordered_map<uint64_t, size_t> endIndex;
    for (size_t i = 0; i < ends.size(); ++i) endIndex[ends[i]] = i;
    std::vector<std::atomic<uint32_t>> starts(ends.size() * bins);
    for (auto& x : starts) x.store(0);
    struct Local {
        std::vector<uint64_t> inserts = std::vector<uint64_t>(kFar + 1, 0);    // concordant pairs
        std::vector<uint64_t> trials = std::vector<uint64_t>(kFar + 1, 0);     // by distance to the faced end
        std::vector<Record> links, odd;
    };
    std::vector<Local> locals(static_cast<size_t>(threads));
    auto work = [&](size_t t) {
        Local& L = locals[t];
        std::vector<Segment> seg[2];
        std::vector<uint64_t> words;
        std::vector<std::pair<bool, size_t>> where;          // of a word: whether it is turned, and where it stands in the read
        for (size_t p = t; p < reads.pairCount(); p += static_cast<size_t>(threads)) {
            for (int m = 0; m < 2; ++m) {
                const size_t r = 2 * p + static_cast<size_t>(m);
                std::vector<Segment>& S = seg[m];
                S.clear();
                words.clear();
                where.clear();
                forSeeds(reads.length(r), [&](size_t i) { return reads.rawBaseAt(r, static_cast<uint32_t>(i)); },
                         [&](uint64_t key, bool rev, size_t i) { words.push_back(key); where.push_back({rev, i}); });
                seeds.findAll(words, [&](size_t w, uint64_t v) {
                    if (v == UniqueWords::kNone) return;
                    const auto [rev, i] = where[w];
                    const uint64_t u = v >> 33;
                    const int64_t pos = static_cast<int64_t>((v >> 1) & 0xffffffffu), at = static_cast<int64_t>(i);
                    const bool back = rev != static_cast<bool>(v & 1);
                    const uint64_t faced = (u << 1) | (back ? 0 : 1);
                    const int64_t d = back ? pos + kSeed + at : length(faced) - pos + at;
                    if (!S.empty() && S.back().faced == faced && std::abs(S.back().last - d) <= 10) {
                        S.back().last = d;
                        ++S.back().hits;
                    } else {
                        S.push_back({faced, d, d, 1});
                    }
                });
                S.erase(std::remove_if(S.begin(), S.end(), [](const Segment& s) { return s.hits < 2; }), S.end());
                if (!S.empty() && S[0].last >= 0 && S[0].last < kFar) {
                    const auto e = endIndex.find(S[0].faced);
                    if (e != endIndex.end()) starts[e->second * bins + static_cast<size_t>(S[0].last) / kBin].fetch_add(1, std::memory_order_relaxed);
                }
            }
            if (!seg[0].empty() || !seg[1].empty()) {      // the mates of a fragment are not two observations
                const Segment& s = seg[0].empty() ? seg[1].front() : seg[0].front();
                const int64_t size = length(s.faced), start = s.faced & 1 ? size - s.last : s.last - 1;
                tiles[firstTile[nodeOf(s.faced)] + static_cast<size_t>(std::clamp<int64_t>(start, 0, size - 1)) / copytest::kTile].fetch_add(1, std::memory_order_relaxed);
            }
            // One crossing per fragment, the first mate's, unless only the other one crosses at a dead end. Where both
            // cross between the same ends the choice does not depend on which of them is the first read: a copy of
            // the molecule sequenced from its other strand must state the same link.
            bool crossed = false;
            Record cross{};
            auto open = [&](const Record& r) { return dead(r.a) || dead(r.b); };
            auto before = [&](const Record& r, const Record& than) {
                if (open(r) != open(than)) return open(r);
                return r.a == than.a && r.b == than.b && std::tie(r.link.value, r.key) < std::tie(than.link.value, than.key);
            };
            for (int m = 0; m < 2; ++m) {
                const std::vector<Segment>& S = seg[m];
                for (size_t i = 0; i + 1 < S.size(); ++i) {
                    const uint64_t a = S[i].faced, b = S[i + 1].faced ^ 1;
                    const int64_t gap = S[i + 1].first - length(b) - S[i].last;
                    if (a == b || gap < -(k - 2) || gap > kFar) continue;
                    const Record r{std::min(a, b), std::max(a, b), {true, static_cast<int>(gap)}, S[0].last, p, m, a < b, S[i].last};
                    if (!crossed || before(r, cross)) cross = r;
                    crossed = true;
                    break;
                }
            }
            if (crossed && open(cross)) L.links.push_back(cross);
            if (seg[0].empty() || seg[1].empty() || crossed) continue;
            const Segment &x = seg[0].front(), &y = seg[1].front();
            if (nodeOf(x.faced) == nodeOf(y.faced) && x.faced != y.faced) {
                const int64_t insert = x.last + y.last - length(x.faced);
                if (insert > 0 && insert <= kFar) {
                    ++L.inserts[static_cast<size_t>(insert)];
                    ++L.trials[static_cast<size_t>(std::min<int64_t>(kFar, std::max<int64_t>(0, std::max(x.last, y.last))))];
                    continue;
                }
            }
            L.odd.push_back({x.faced, y.faced, {false, static_cast<int>(std::min<int64_t>(x.last, 1 << 30))}, y.last, p});
        }
    };
    {
        WorkerPool pool;
        for (int t = 1; t < threads; ++t) pool.emplace_back(work, static_cast<size_t>(t));
        work(0);
        for (auto& t : pool) t.join();
    }
    std::vector<double> fragments(n, 0.0);
    std::vector<std::vector<uint32_t>> tracks;
    for (size_t u = 0; u < n; ++u) {
        std::vector<uint32_t> t;
        for (size_t i = firstTile[u]; i < firstTile[u + 1]; ++i) { t.push_back(tiles[i].load()); fragments[u] += t.back(); }
        if (t.size() < 3) continue;
        t.pop_back();                                  // the last tile is not whole
        tracks.push_back(std::move(t));
    }
    const copytest::Spread spread = copytest::measure(tracks);
    st.scales = spread.variance.size();
    st.spread = spread.usable() ? spread.variance.front() : 0;
    std::vector<uint64_t> histogram(kFar + 1, 0), trials(kFar + 1, 0);
    for (const Local& L : locals)
        for (size_t i = 0; i <= kFar; ++i) { histogram[i] += L.inserts[i]; trials[i] += L.trials[i]; }
    const InsertModel inserts = fitInserts(histogram);
    const int reach = st.reach = inserts.reach();
    if (reach <= 0) return report();

    // 3. False links: a read farther from the end it faces than any fragment reaches must have its
    //    mate on the same unitig. Count where the others land.
    std::map<uint64_t, double> falseAt, facing, contrary;
    std::map<std::pair<uint64_t, uint64_t>, std::map<std::pair<int64_t, std::pair<bool, int>>, Fragment>> linked;
    std::map<std::pair<std::pair<uint64_t, uint64_t>, std::pair<int64_t, int64_t>>, std::set<std::pair<int64_t, int64_t>>> places;
    auto addLink = [&](const Record& r, gappost::Link l, int64_t key) {
        Fragment& f = linked[{std::min(r.a, r.b), std::max(r.a, r.b)}][{key, {l.crossing, l.value}}];   // copies of one molecule collapse
        if (f.pairs.empty() || 2 * r.pair + static_cast<uint64_t>(r.mate) < f.read) {      // the same one whatever the threads
            f.read = 2 * r.pair + static_cast<uint64_t>(r.mate);
            f.fromA = r.fromA;
            f.out = r.out;
        }
        f.pairs.push_back(r.pair);
    };
    for (size_t d = static_cast<size_t>(reach) + 1; d <= kFar; ++d) st.interior += trials[d];
    for (const Local& L : locals) {
        for (const Record& r : L.links) if (r.link.value <= reach) addLink(r, r.link, r.key);
        for (const Record& r : L.odd) {
            const int64_t da = r.link.value, db = r.key;
            const bool nearA = da <= reach, nearB = db <= reach;
            if (nearA && nearB) {
                if (!dead(r.a) && !dead(r.b)) continue;
                if (r.a != r.b) addLink(r, {false, static_cast<int>(da + db)}, r.a < r.b ? da : db);
                continue;
            }
            ++st.interior;
            ++st.falseLinks;
            const uint64_t lo = std::min(r.a, r.b), hi = std::max(r.a, r.b);
            const int64_t dl = r.a <= r.b ? da : db, dh = r.a <= r.b ? db : da;
            places[{{lo, hi}, {dl / reach, dh / reach}}].insert({dl, dh});
            if (nearA) { ++falseAt[r.a]; ++contrary[r.a]; }
            if (nearB) { ++falseAt[r.b]; ++contrary[r.b]; }
        }
    }
    if (!st.interior) return report();
    for (const auto& p : places) st.falseClusters += p.second.size() > 1;
    st.structural = std::min(1.0, poissonUpper95(static_cast<double>(st.falseClusters)) * reach / static_cast<double>(keys));
    const double trialsN = static_cast<double>(st.interior);
    auto falseUpper = [&](uint64_t e) {
        const auto it = falseAt.find(e);
        return poissonUpper95(it == falseAt.end() ? 0 : it->second);
    };
    auto falseRate = [&](uint64_t e) { return falseUpper(e) / trialsN; };
    const double falseAny = poissonUpper95(static_cast<double>(st.falseLinks)) / trialsN;
    std::map<uint64_t, double> density, roomOf, contraryP, contraryMean;
    for (size_t i = 0; i < ends.size(); ++i) {
        double count = 0;
        const size_t upTo = std::min<size_t>(bins, static_cast<size_t>(reach) / kBin + 1);
        for (size_t b = 0; b < upTo; ++b) count += starts[i * bins + b].load();
        facing[ends[i]] = count;
        const double room = static_cast<double>(std::min<int64_t>(static_cast<int64_t>(upTo) * kBin, length(ends[i]))) - kSeed;
        roomOf[ends[i]] = std::max(1.0, room);
        density[ends[i]] = count / roomOf[ends[i]];
        const auto z = contrary.find(ends[i]);
        contraryMean[ends[i]] = count * falseAny;
        contraryP[ends[i]] = z == contrary.end() ? 1 : poissonTail(static_cast<uint64_t>(z->second), count * falseAny);
    }

    // 4. Exact overlaps between ends no fragment links: the rate of overlaps that mean nothing.
    std::vector<std::string> tails, heads;
    for (uint64_t e : ends) {
        tails.push_back(lastOf(graph, e, K1));
        heads.push_back(reverseComplement(tails.back()));
    }
    const double possible = 0.5 * static_cast<double>(ends.size()) * static_cast<double>(ends.size() - 1);
    const size_t least = static_cast<size_t>(std::ceil(std::log(possible + 1) / std::log(4.0))) + 1;   // < 1 by accident
    std::set<std::pair<uint64_t, uint64_t>> meeting;
    if (least < K1) {
        std::unordered_map<std::string, std::vector<size_t>> byHead;
        for (size_t i = 0; i < ends.size(); ++i) byHead[heads[i].substr(0, least)].push_back(i);
        std::vector<std::vector<size_t>> met(ends.size());
        shareOut(ends.size(), threads, [&](size_t i) {
            for (size_t p = 1; p + least <= K1; ++p) {
                const auto hit = byHead.find(tails[i].substr(p, least));
                if (hit == byHead.end()) continue;
                for (size_t j : hit->second) if (i != j && heads[j].compare(0, K1 - p, tails[i], p, K1 - p) == 0) met[i].push_back(j);
            }
        });
        for (size_t i = 0; i < ends.size(); ++i) for (size_t j : met[i]) meeting.insert({std::min(ends[i], ends[j]), std::max(ends[i], ends[j])});
    }
    for (const auto& m : meeting) if (!linked.count(m)) ++st.overlapsUnlinked;
    st.rho = std::min(1.0, poissonUpper95(static_cast<double>(st.overlapsUnlinked)) / possible);

    // 5. Weights. Partners that are not dead ends compete too, unless they lie just behind the
    //    partner under test (a short unitig next to the gap is passed over by the pair).
    // Chance that a base of one end equals a base of the other: their own composition, or the graph's ends' if
    // that agrees more often. A rich end meets another one by accident more often than an average end does.
    using Composition = std::array<double, 4>;
    auto agree = [](const Composition& x, const Composition& y) {
        double nx = 0, ny = 0, sum = 0;
        for (size_t c = 0; c < 4; ++c) { nx += x[c]; ny += y[c]; sum += x[c] * y[c]; }
        return sum / nx / ny;
    };
    auto compose = [](Composition& c, const std::string& t) { for (char b : t) if (baseCode(b) >= 0) ++c[static_cast<size_t>(baseCode(b))]; };
    Composition comp{1, 1, 1, 1};
    for (const std::string& t : tails) compose(comp, t);
    const double qAll = agree(comp, comp);
    for (const auto& m : meeting) linked[m];           // overlapping ends without links are rivals as well
    // Copies of every exact overlap in the graph.
    std::unordered_map<std::string, size_t> wordId;
    std::vector<size_t> copies;
    {
        std::vector<std::string> words, sequences;
        for (const auto& entry : linked) {
            const auto ia = endIndex.find(entry.first.first), ib = endIndex.find(entry.first.second);
            if (ia == endIndex.end() || ib == endIndex.end()) continue;
            const std::string &tail = tails[ia->second], &head = heads[ib->second];
            for (size_t ov = kFile; ov < K1; ++ov) {
                if (head.compare(0, ov, tail, K1 - ov, ov) != 0) continue;
                if (wordId.emplace(head.substr(0, ov), words.size()).second) words.push_back(head.substr(0, ov));
            }
        }
        for (const Unitig& u : graph.nodes) if (!u.deleted) sequences.push_back(u.seq);
        copies = countCopies(sequences, words, threads);
    }
    auto wordsIn = [](const std::string& s, const std::string& w) {
        size_t c = 0;
        for (size_t p = s.find(w); p != std::string::npos; p = s.find(w, p + 1)) ++c;
        return c;
    };
    struct Scored { uint64_t a, b; PairWeight w; size_t links, crossing; double lambda; };
    std::vector<Scored> scored;
    std::map<uint64_t, std::vector<std::pair<uint64_t, double>>> partners;
    std::set<uint64_t> withLinks;                      // a pair without links is weighed only as a rival of one that has some
    for (const auto& entry : linked) if (!entry.second.empty()) { withLinks.insert(entry.first.first); withLinks.insert(entry.first.second); }
    // Every pair is weighed by itself, on all threads.
    struct Weighed { bool asked = false, both = false; PairWeight w; size_t links = 0, crossing = 0; double lambda = 0; };
    std::vector<decltype(linked)::const_iterator> pairs;
    for (auto entry = linked.cbegin(); entry != linked.cend(); ++entry) pairs.push_back(entry);
    std::vector<Weighed> weighed(pairs.size());
    inserts.meanExcess(0);                             // its table is laid out here and filled now: from here on it is only read
    shareOut(inserts.pdf.size(), threads, [&](size_t x) { inserts.meanExcess(static_cast<double>(x)); });
    shareOut(pairs.size(), threads, [&](size_t at) {
        const auto& entry = *pairs[at];
        const uint64_t a = entry.first.first, b = entry.first.second;
        if (entry.second.empty() && !withLinks.count(a) && !withLinks.count(b)) return;
        PairInput in;
        size_t crossing = 0;
        for (const auto& l : entry.second) { in.links.push_back({l.first.second.first, l.first.second.second}); crossing += l.first.second.first; }
        const auto ia = endIndex.find(a), ib = endIndex.find(b);
        const bool both = ia != endIndex.end() && ib != endIndex.end();
        in.k = k;
        in.prior = 1.0 / static_cast<double>(ends.size());
        // Each link is a fragment on both ends, also where its first seed lies on another unitig.
        const double seen = static_cast<double>(in.links.size());
        auto perBase = [&](uint64_t e) { return std::max(density.at(e), seen / roomOf.at(e)); };
        const double da = density.count(a) ? perBase(a) : density.count(b) ? perBase(b) : 0;
        const double db = density.count(b) ? perBase(b) : da;
        in.lambdaPerBase = std::min(da, db);
        const double fa = facing.count(a) ? facing.at(a) : facing.count(b) ? facing.at(b) : 0, fb = facing.count(b) ? facing.at(b) : fa;
        in.nullMean = fa * falseRate(b) + fb * falseRate(a);
        // A false place somewhere, times the share of all false links that lands on these ends.
        in.structural = st.structural *
                        std::min(1.0, (falseUpper(a) + falseUpper(b)) / static_cast<double>(std::max<size_t>(1, st.falseLinks)));
        if (both) {
            in.contrary = contraryP.at(a) * contraryP.at(b);
            in.tail = tails[ia->second];
            in.head = heads[ib->second];
            Composition ca{1, 1, 1, 1}, cb{1, 1, 1, 1};
            compose(ca, in.tail);
            compose(cb, in.head);
            in.q = std::max(qAll, agree(ca, cb));
            in.floorNull.assign(K1, 1.0);
            for (size_t ov = 1; ov < K1; ++ov) {
                if (in.head.compare(0, ov, in.tail, K1 - ov, ov) != 0) continue;
                const std::string word = in.head.substr(0, ov);
                double chance;
                if (ov < kFile) {
                    // By composition, or as often as the two ends hold the word elsewhere (simple sequence).
                    const double more = static_cast<double>(wordsIn(in.tail, word) + wordsIn(in.head, word) - 2);
                    chance = std::max(std::pow(in.q, static_cast<double>(ov)), more / (2.0 * static_cast<double>(K1 - ov)));
                } else {                               // copies beyond the two at hand
                    const size_t held = copies[wordId.at(word)];
                    chance = poissonUpper95(static_cast<double>(held > 2 ? held - 2 : 0)) / (2.0 * static_cast<double>(keys));
                }
                in.floorNull[ov] = std::max(chance, ov >= least ? st.rho : 0.0);
            }
        }
        weighed[at] = {true, both, weighPair(in, inserts), in.links.size(), crossing, in.lambdaPerBase * inserts.meanExcess(2 * in.anchor)};
    });
    for (size_t at = 0; at < pairs.size(); ++at) {
        const Weighed& x = weighed[at];
        const uint64_t a = pairs[at]->first.first, b = pairs[at]->first.second;
        if (!x.asked) continue;
        if (x.links > 0) ++st.linkedPairs;
        partners[a].push_back({b, x.w.total});
        partners[b].push_back({a, x.w.total});
        if (x.both) scored.push_back({a, b, x.w, x.links, x.crossing, x.lambda});
    }
    auto behind = [&](uint64_t entry) {                // ends faced by reads that lie past `entry`
        std::set<uint64_t> seen{entry};
        std::vector<std::pair<uint64_t, int64_t>> stack{{entry, 0}};
        while (!stack.empty()) {
            const auto [e, dist] = stack.back();
            stack.pop_back();
            const int64_t next = dist + length(e) - static_cast<int64_t>(K1);
            if (next > reach) continue;
            for (const ts::Link& l : graph.nodes[nodeOf(e)].ends[1 - (e & 1)]) {
                const uint64_t o = (uint64_t{l.to} << 1) | l.toEnd;
                if (seen.insert(o).second) stack.push_back({o, next});
            }
        }
        return seen;
    };
    auto rivals = [&](uint64_t e, uint64_t partner) {
        const std::set<uint64_t> same = behind(partner);
        double sum = 0;
        for (const auto& p : partners.at(e)) if (!same.count(p.first)) sum += p.second;
        return sum;
    };
    // Fragments of `e` that lead neither to the partner, nor behind it, nor so far that the whole partner fits in
    // between: with those counted in contraryP, their chance at the library's rate of false links. A true partner
    // is weighed among the rivals too, but only as well as its own sequence and distance are known.
    std::map<uint64_t, std::vector<uint64_t>> linkedTo;
    for (const auto& entry : linked) {
        if (entry.second.empty()) continue;
        linkedTo[entry.first.first].push_back(entry.first.second);
        linkedTo[entry.first.second].push_back(entry.first.first);
    }
    auto elsewhere = [&](uint64_t e, uint64_t partner, size_t& seen) {
        const std::set<uint64_t> same = behind(partner);
        const int64_t through = length(partner) - 2 * static_cast<int64_t>(k - 2);   // the least the partner takes up
        seen = 0;
        const auto known = linkedTo.find(e);
        if (known == linkedTo.end()) return 1.0;
        for (const uint64_t o : known->second) {
            if (same.count(o)) continue;
            for (const auto& l : linked.at({std::min(e, o), std::max(e, o)})) {
                const int64_t value = l.first.second.second;
                seen += !(l.first.second.first ? value >= through : value + through <= reach);
            }
        }
        if (seen == 0 || !(contraryP.at(e) > 0)) return 1.0;
        const auto z = contrary.find(e);
        const uint64_t before = z == contrary.end() ? 0 : static_cast<uint64_t>(z->second);
        return std::min(1.0, poissonTail(before + seen, contraryMean.at(e)) / contraryP.at(e));
    };
    // Ends that the graph already connects within one fragment, by a way around the gap, are not a
    // break: joining them adds a second route (a minority copy of a tandem, the weak arm of a
    // bubble) to sequence that is continuous without it.
    auto connected = [&](uint64_t a, uint64_t b) {
        // Shortest walk over unitig sides: links cost nothing (also two links of one side, the two arms
        // of a bubble), crossing a unitig costs its own bases.
        const uint64_t goal = b ^ 1;
        std::map<uint64_t, int64_t> best{{a ^ 1, length(a) + length(b)}};
        std::set<std::pair<int64_t, uint64_t>> open{{length(a) + length(b), a ^ 1}};
        while (!open.empty()) {
            const auto [dist, side] = *open.begin();
            open.erase(open.begin());
            if (dist > reach) return false;
            if (side == goal) return true;
            auto step = [&](uint64_t to, int64_t cost) {
                const auto known = best.find(to);
                if (known != best.end() && known->second <= cost) return;
                if (known != best.end()) open.erase({known->second, to});
                best[to] = cost;
                open.insert({cost, to});
            };
            for (const ts::Link& l : graph.nodes[nodeOf(side)].ends[side & 1]) step((uint64_t{l.to} << 1) | l.toEnd, dist);
            step(side ^ 1, dist + length(side) - static_cast<int64_t>(K1));
        }
        return false;
    };
    struct Join { uint64_t a, b; size_t ov; double p; size_t row; };
    std::vector<Join> sure;
    std::vector<std::string> rows, sequences, verdicts;
    struct Judged { double rest = 0, ra = 0, rb = 0, away = 1, p = 0; size_t awayA = 0, awayB = 0; bool self = false, pass = false, led = false, around = false, array = false; };
    std::vector<Judged> judged(scored.size());
    shareOut(scored.size(), threads, [&](size_t at) {
        const Scored& s = scored[at];
        Judged& x = judged[at];
        if (s.w.overlap < 0 || s.w.best <= 0) return;
        x.rest = s.w.total - s.w.best;
        x.ra = rivals(s.a, s.b);
        x.rb = rivals(s.b, s.a);
        x.away = s.links ? elsewhere(s.a, s.b, x.awayA) * elsewhere(s.b, s.a, x.awayB) : 1.0;
        x.p = matchingLowerBound(s.w.best * x.away, x.ra, x.rb, x.rest * x.away);
        constexpr double kSure = kJoinOdds / (kJoinOdds + 1);
        x.self = nodeOf(s.a) == nodeOf(s.b);
        x.pass = !x.self && s.links > 0 && x.p >= kSure;
        x.led = !x.pass && !x.self && s.links > 0 && x.away < 1 && matchingLowerBound(s.w.best, x.ra, x.rb, x.rest) >= kSure;
        x.around = x.pass && connected(s.a, s.b);
        // A path that agrees with itself at a shift across the junction is written with one unit more or less as
        // well: a crossing read whose unique words lie in the array states the distance one unit off.
        if (x.pass && !x.around) {
            const size_t flank = 2 * static_cast<size_t>(reads.maxReadLength());
            const std::string left = lastOf(graph, s.a, flank), r = reverseComplement(lastOf(graph, s.b, static_cast<size_t>(s.w.overlap) + flank));
            const int tipA = static_cast<int>(left.size());
            x.array = !tipov::selfShifts(left + r.substr(static_cast<size_t>(s.w.overlap), flank), tipA, tipA - s.w.overlap,
                                         static_cast<int>(reads.maxReadLength())).empty();
        }
    });
    for (size_t at = 0; at < scored.size(); ++at) {
        const Scored& s = scored[at];
        if (s.w.overlap < 0 || s.w.best <= 0) continue;
        const auto& [rest, ra, rb, away, p, awayA, awayB, self, pass, led, around, array] = judged[at];
        st.away += led;
        st.around += around;
        st.arrays += array;
        if (!(pass || led || (mode == 2 && s.links > 0) || p > 0.5)) continue;
        if (pass && !around && !array) sure.push_back({s.a, s.b, static_cast<size_t>(s.w.overlap), p, rows.size()});
        const size_t ia = endIndex[s.a], ib = endIndex[s.b], w = std::min<size_t>(80, K1);
        char buf[512];
        std::snprintf(buf, sizeof buf,
                      "[gap-posterior-pair] a=%llu b=%llu links=%zu crossing=%zu expected=%.1f overlap=%d weight=%.3g other_gaps=%.3g "
                      "rivals=%.3g/%.3g contrary=%.2g/%.2g away=%zu/%zu~%.2g p=%.5f",
                      static_cast<unsigned long long>(s.a), static_cast<unsigned long long>(s.b), s.links, s.crossing, s.lambda,
                      s.w.overlap, s.w.best, rest, ra, rb, contraryP[s.a], contraryP[s.b], awayA, awayB, away, p);
        rows.push_back(buf);
        sequences.push_back("tail=" + tails[ia].substr(K1 - w) + " head=" + heads[ib].substr(0, w));
        verdicts.push_back(self ? "self" : around ? "around" : array ? "copy_number_open" : pass ? "join" : led ? "pairs_away" : "open");
    }
    // A join is true for one copy of each unitig. A collapsed repeat that is joined on both ends can be entered from
    // one copy and left into the other, so such a unitig must be shown to be one copy, against its neighbours on
    // both sides. The surer join goes first.
    ::steady::sort(sure.begin(), sure.end(), [](const Join& x, const Join& y) { return x.p != y.p ? x.p > y.p : std::make_pair(x.a, x.b) < std::make_pair(y.a, y.b); });
    std::map<uint64_t, uint64_t> partner;
    auto oneCopy = [&](uint32_t u, uint32_t v) {
        const double size = static_cast<double>(graph.nodes[u].seq.size());
        const double room = placeBases[u] * copytest::roomForFragments(size, inserts.pdf) / size;
        return !copytest::mayBeSeveralCopies(fragments[u], room, fragments[v], placeBases[v], spread);
    };
    auto throughCopies = [&](uint64_t end, uint64_t other) {
        const auto joined = partner.find(end ^ 1);
        return joined != partner.end() && !(oneCopy(nodeOf(end), nodeOf(other)) && oneCopy(nodeOf(end), nodeOf(joined->second)));
    };
    // Where the graph itself leads on from the unitig, to one place, the same chain needs a second lost junction there,
    // and most unitigs are too short to be shown single. They are left out when the reads show several copies.
    const size_t edge = static_cast<size_t>(inserts.meanExcess(0)) / copytest::kTile + 1;
    auto repeatAtEnd = [&](uint64_t end, uint64_t other) {
        std::vector<uint32_t> t;
        for (size_t i = firstTile[nodeOf(end)]; i + 1 < firstTile[nodeOf(end) + 1]; ++i) t.push_back(tiles[i].load());
        if (end & 1) std::reverse(t.begin(), t.end());
        if (copytest::beginsWithRepeat(t, edge, spread)) return true;     // one unitig with the neighbour it kept
        const uint32_t u = nodeOf(end);
        const auto& next = graph.nodes[u].ends[1 - (end & 1)];
        const auto deeper = [&](uint32_t v) { return copytest::looksLikeSeveralCopies(fragments[u], placeBases[u], fragments[v], placeBases[v], spread); };
        return next.size() == 1 && deeper(nodeOf(other)) && deeper(next[0].to);
    };
    ThinArms arms(graph, fragments, placeBases, inserts.pdf, spread);
    std::vector<Join> joins;
    for (const Join& j : sure) {
        if (const char* arm = arms.verdict(j.a, j.b); *arm) { verdicts[j.row] = arm; ++st.around; continue; }
        if (repeatAtEnd(j.a, j.b) || repeatAtEnd(j.b, j.a)) { verdicts[j.row] = "repeat_at_end"; ++st.copies; continue; }
        if (throughCopies(j.a, j.b) || throughCopies(j.b, j.a)) { verdicts[j.row] = "copies"; ++st.copies; continue; }
        partner[j.a] = j.b;
        partner[j.b] = j.a;
        joins.push_back(j);
    }
    for (size_t i = 0; i < rows.size(); ++i)
        std::fprintf(stderr, "%s %s %s\n", rows[i].c_str(), verdicts[i].c_str(), sequences[i].c_str());
    st.candidates = joins.size();
    if (mode != 1) return report();
    // What the marks of a join need. The bases next to it are those of the two tips; a crossing read that lies on
    // both at the stated distance and spells another base there, with no crossing read that agrees, puts the base in
    // doubt. From the tip inwards up to the first kSeed bases in a row that agree: there the read was anchored.
    auto junctionOf = [&](uint64_t a, uint64_t b, size_t ov, const std::map<std::pair<int64_t, std::pair<bool, int>>, Fragment>& support) {
        dsingle::Junction y;
        const std::string whole = outOf(graph, a), next = reverseComplement(outOf(graph, b));
        y.left = whole.substr(whole.size() - std::min<size_t>(whole.size(), dsingle::kMarkFlank));
        y.right = next.substr(ov, dsingle::kMarkFlank);
        y.weakLeft.assign(y.left.size(), 0);
        y.weakRight.assign(y.right.size(), 0);
        y.a = nodeOf(a);
        y.b = nodeOf(b);
        y.overlap = ov;
        y.row = "posterior_join";
        y.outLeft = whole.substr(whole.size() - std::min(whole.size(), dsingle::kTipStretch));
        const std::string outB = outOf(graph, b);
        y.outRight = outB.substr(outB.size() - std::min(outB.size(), dsingle::kTipStretch));
        std::vector<uint8_t> agreeL(y.left.size(), 0), agreeR(y.right.size(), 0);
        for (const auto& l : support) {
            if (!l.first.second.first || l.first.second.second != -static_cast<int>(ov)) continue;
            const Fragment& f = l.second;
            const int64_t len = reads.length(f.read);
            // The base of the read `at` bases behind the tip of `a` (0 = the tip base, negative: beyond it), or -1.
            auto readBase = [&](int64_t at) {
                const int64_t p = f.fromA ? f.out - 1 - at : f.out - static_cast<int64_t>(ov) + at;
                if (p < 0 || p >= len) return -1;
                const int c = reads.rawBaseAt(f.read, static_cast<uint32_t>(p));
                return f.fromA ? c : 3 - c;
            };
            for (int side = 0; side < 2; ++side) {
                const std::string& s = side ? y.right : y.left;
                std::vector<uint8_t>&differ = side ? y.weakRight : y.weakLeft, &agree = side ? agreeR : agreeL;
                int run = 0;
                for (size_t d = 0; d < s.size() && run < kSeed; ++d) {
                    const size_t x = side ? d : s.size() - 1 - d;
                    const int c = readBase(side ? -1 - static_cast<int64_t>(d) : static_cast<int64_t>(d));
                    if (c < 0) break;
                    const bool same = c == baseCode(s[x]);
                    run = same ? run + 1 : 0;
                    (same ? agree : differ)[x] = 1;
                }
            }
        }
        for (size_t x = 0; x < agreeL.size(); ++x) if (agreeL[x]) y.weakLeft[x] = 0;
        for (size_t x = 0; x < agreeR.size(); ++x) if (agreeR[x]) y.weakRight[x] = 0;
        return y;
    };
    for (const Join& j : joins) {                      // p > 1/2 for each: no end can occur twice
        Unitig bridge;
        bridge.seq = tails[endIndex[j.a]] + heads[endIndex[j.b]].substr(j.ov);
        bridge.coverage = std::min(graph.nodes[nodeOf(j.a)].coverage, graph.nodes[nodeOf(j.b)].coverage);
        const uint32_t id = static_cast<uint32_t>(graph.nodes.size());
        bridge.ends[0].push_back({nodeOf(j.a), static_cast<uint8_t>(j.a & 1)});
        bridge.ends[1].push_back({nodeOf(j.b), static_cast<uint8_t>(j.b & 1)});
        graph.nodes.push_back(std::move(bridge));
        graph.nodes[nodeOf(j.a)].ends[j.a & 1].push_back({id, 0});
        graph.nodes[nodeOf(j.b)].ends[j.b & 1].push_back({id, 1});
        ++st.joined;
        const auto& support = linked[{j.a, j.b}];
        if (spent) for (const auto& l : support) spent->insert(l.second.pairs.begin(), l.second.pairs.end());
        if (junctions) junctions->push_back(junctionOf(j.a, j.b, j.ov, support));
    }
    if (junctions && st.joined) dsingle::measureTips(*junctions, junctions->size() - st.joined, reads, threads, "gap-posterior-tips");
    if (st.joined) graph.compact();
    return report();
}
}  // namespace ts
