#include "polish_locus.h"
#include "worker_pool.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <thread>

#include "counters.h"
#include "envflags.h"
#include "kmer.h"
#include "steady_sort.h"
#include "word_places.h"

namespace ts {
namespace locus {

namespace {

constexpr double kNegInf = -1e300;
constexpr double kReadAgreement = 0.95;   // the polisher's mismapping cut

double logPoisson(double mean, uint32_t n) {
    if (mean <= 0) return n == 0 ? 0.0 : kNegInf;
    return n * std::log(mean) - mean - std::lgamma(n + 1.0);
}

double logSum(double a, double b) {
    if (a < b) std::swap(a, b);
    return b <= kNegInf ? a : a + std::log1p(std::exp(b - a));
}

double logOf(double x) { return x > 0 ? std::log(x) : kNegInf; }

// A foreign copy's fragment count, scale-free: P(n) proportional to 1/n for n = 1 .. 2^20 (deeper than any column).
double logForeign(uint32_t n) {
    static const double norm = std::log(std::log(1048576.0) + 0.5772156649);
    return n == 0 ? kNegInf : -std::log(static_cast<double>(n)) - norm;
}

double logBinomial(uint32_t n, uint32_t k, double p) {
    if (p <= 0) return k == 0 ? 0.0 : kNegInf;
    return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0) + k * std::log(p) +
           (n - k) * std::log1p(-p);
}

}  // namespace

double poissonUpper(double events) {
    const double a = events + 1.0;   // Wilson-Hilferty on the gamma quantile
    const double t = 1.0 - 1.0 / (9.0 * a) + 1.6448536270 / (3.0 * std::sqrt(a));
    return a * t * t * t;
}

double ownDepthProbability(const DepthPrior& prior, double share, uint32_t n) {
    double p = 0;
    for (const auto& w : prior.points) p += w.second * std::exp(logPoisson(w.first * share, n));
    return p;
}

double crossingDepthProbability(const DepthPrior& prior, double share, uint32_t n) {
    // Poisson counts; the depth integrated out under 1/depth (`count` fragments) and under a flat prior
    // (one more), the latter with at least the exposure of the column itself.
    if (share <= 0) return n == 0 ? 1.0 : 0.0;
    auto negativeBinomial = [&](double a, double seen) {
        if (a <= 0) return n == 0 ? 1.0 : 0.0;
        return std::exp(std::lgamma(n + a) - std::lgamma(a) - std::lgamma(n + 1.0) + a * std::log(seen / (seen + share)) +
                        n * std::log(share / (seen + share)));
    };
    const double seen = std::max(prior.crossingShare, 1e-6);
    return std::max(negativeBinomial(prior.crossing, seen), negativeBinomial(prior.crossing + 1.0, std::max(seen, share)));
}

DepthPrior makeDepthPrior(const std::vector<double>& contigWindows, const std::vector<double>& libraryWindows) {
    return makeDepthPrior(contigWindows, countWindows(libraryWindows));
}

WindowCounts countWindows(const std::vector<double>& windows) {
    std::map<long, size_t> merged;
    for (double d : windows) ++merged[std::lround(d * 2)];
    return {{merged.begin(), merged.end()}, windows.size()};
}

DepthPrior makeDepthPrior(const std::vector<double>& contigWindows, const WindowCounts& library) {
    DepthPrior out;
    if (library.all == 0) return out;
    // Equal depths are merged at half a fragment: a Poisson term does not resolve less.
    std::map<long, double> merged;
    const double zero = 1.0 / (static_cast<double>(library.all) + 1.0);
    const double each = (1.0 - zero) / (static_cast<double>(contigWindows.size()) + 1.0);
    for (double d : contigWindows) merged[std::lround(d * 2)] += each;
    const double lib = each / static_cast<double>(library.all);
    for (const auto& w : library.count) { double& sum = merged[w.first]; for (size_t i = 0; i < w.second; ++i) sum += lib; }   // window by window: a product rounds differently
    merged[0] += zero;
    for (const auto& m : merged) out.points.push_back({m.first / 2.0, m.second});
    return out;
}

namespace {

// P(own + foreign = n) with at least one foreign fragment: sum over k < n of P(own = k) F(n - k).
// Poisson terms fall on both sides of their mean, so each depth is summed outwards from the
// largest one until a term no longer changes the sum.
double ownPlusForeign(const DepthPrior& prior, double share, uint32_t n) {
    if (n == 0) return 0;
    constexpr double kNegligible = 1e-18;
    double total = 0;
    for (const auto& w : prior.points) {
        const double mean = w.first * share;
        const uint32_t top = mean < n - 1.0 ? static_cast<uint32_t>(mean) : n - 1;
        const double peak = std::exp(logPoisson(mean, top));
        double sum = 0;
        double p = peak;
        for (uint32_t k = top;; --k) {
            sum += p * std::exp(logForeign(n - k));
            if (k == 0 || p < kNegligible * sum) break;
            p *= k / mean;
        }
        p = peak;
        for (uint32_t k = top + 1; k < n; ++k) {
            p *= mean / k;
            sum += p * std::exp(logForeign(n - k));
            if (p < kNegligible * sum) break;
        }
        total += w.second * sum;
    }
    return total;
}

// log P(counts | the own copy carries x), the other base being y. `hidden`: also allow that the
// windows show another copy and the own one is only as deep as the fragments that cross its border.
double logLikelihood(const uint32_t x[2], const uint32_t y[2], const DepthPrior& prior, double share,
                     const Rates& r, bool hidden) {
    const uint32_t nx = x[0] + x[1], ny = y[0] + y[1];
    // Own fragments, allowing further copies that carry the same base: at the rate `foreign`,
    // j of the n are theirs.
    auto own = [&](uint32_t n) {
        return logOf((1.0 - r.foreign) * ownDepthProbability(prior, share, n) +
                     r.foreign * ownPlusForeign(prior, share, n));
    };
    // (1) y is another copy.
    double foreign = ny == 0 ? kNegInf : logOf(r.foreign) + logForeign(ny) + own(nx);
    // ... or the copy that fills the windows here. Its share of such columns is not known, so the two
    // are added, not weighed: an upper bound.
    if (hidden && ny > 0 && prior.crossing >= 0)
        foreign = logSum(foreign, logOf(r.foreign) + own(nx + ny) + logOf(crossingDepthProbability(prior, share, nx)));
    // (2) y is a misreading: per strand either independent errors or one systematic event, whose
    // strength is unknown (uniform).
    double misread = std::log1p(-r.foreign) + own(nx + ny);
    for (int s = 0; s < 2; ++s) {
        const uint32_t n = x[s] + y[s];
        misread += logSum(std::log1p(-r.systematic) + logBinomial(n, y[s], r.error),
                          y[s] == 0 ? kNegInf : logOf(r.systematic) - std::log(n + 1.0));
    }
    return logSum(foreign, misread);
}

}  // namespace

Decision decide(const Counts& n, const DepthPrior& prior, double share, const Rates& rates) {
    Decision d;
    if (!prior.usable() || rates.wrong <= 0) return d;
    d.logCurrent = logLikelihood(n.cur, n.alt, prior, share, rates, true);
    d.logAlternate = logLikelihood(n.alt, n.cur, prior, share, rates, false);
    const double odds = d.logAlternate - d.logCurrent + std::log(rates.wrong) - std::log1p(-rates.wrong);
    d.errorProbability = 1.0 / (1.0 + std::exp(-odds));
    d.change = odds > std::log(kWrongCost);
    return d;
}

double gapShare(const std::vector<int>& inserts, int readLength, size_t gap) {
    double across = 0, over = 0;
    for (int insert : inserts) {
        const double len = std::min(readLength, insert);
        across += std::max(0.0, insert - 2 * len - static_cast<double>(gap) + 1);
        over += std::min(2.0 * len, static_cast<double>(insert));
    }
    return over > 0 ? across / over : 0;
}

double coverShare(const std::vector<int>& inserts, int readLength, size_t left, size_t right) {
    double possible = 0, total = 0;
    for (int insert : inserts) {
        // Offsets x of the column inside the fragment, inside one of its reads.
        const long long I = insert, len = std::min<long long>(readLength, I);
        auto count = [&](long long a, long long b) {   // offsets in [a, b) that fit on the contig
            const long long lo = std::max(a, I - 1 - static_cast<long long>(right));
            const long long hi = std::min(b, static_cast<long long>(left) + 1);
            return std::max(0LL, hi - lo);
        };
        const long long second = std::max(len, I - len);
        possible += static_cast<double>(count(0, len) + count(second, I));
        total += static_cast<double>(len + I - second);
    }
    return total > 0 ? possible / total : 0;
}

std::pair<size_t, size_t> votingSpan(const std::vector<int8_t>& read, const std::string& contig, long long start) {
    // Best-scoring stretch, log(P(base | read lies here) / P(base | unrelated sequence)) per base, at
    // the disagreement the placement itself accepts.
    static const double hit = std::log(kReadAgreement / 0.25), miss = std::log((1.0 - kReadAgreement) / 0.75);
    double best = 0, sum = 0;
    size_t from = 0, lo = 0, hi = 0;
    for (size_t i = 0; i < read.size(); ++i) {
        const long long at = start + static_cast<long long>(i);
        if (at < 0 || at >= static_cast<long long>(contig.size()) || read[i] < 0) continue;
        sum += codeBase(read[i]) == contig[static_cast<size_t>(at)] ? hit : miss;
        if (sum <= 0) { sum = 0; from = i + 1; }
        else if (sum > best) { best = sum; lo = from; hi = i + 1; }
    }
    return {lo, hi};
}

int mode() { return static_cast<int>(env::integer("TESSERACT_POLISH_LOCUS", 0)); }

void logStats(const Stats& s) {
    std::fprintf(stderr,
                 "[polish-locus] mode=%d pairs=%zu rescued=%zu insert=%d-%d columns=%zu mixed=%zu strand_events=%zu exits=%zu least_crossed=%.0f error=%.3g "
                 "foreign=%.3g systematic=%.3g examined=%zu changed=%zu expected_wrong=%.3g%s%s\n",
                 s.mode, s.pairsPlaced, s.rescued, s.insertLow, s.insertHigh, s.columns, s.mixed, s.strandEvents, s.exits, s.leastCrossed, s.errorRate,
                 s.foreignRate, s.systematicRate, s.examined, s.changed, s.expectedWrong, *s.idle ? " idle=" : "", s.idle);
}

namespace {

constexpr int kSeed = 31;                      // the polisher's anchor
constexpr int kProbes = 12;                    // ... its probes per read
constexpr int kProbeVotes = 2;                 // ... the probes that must agree
const size_t kTell = static_cast<size_t>(std::ceil(std::log(kWrongCost) / std::log(4.0)));   // unrelated bases that agree by chance less than once in kWrongCost
constexpr double kStrandLevel = 0.01;          // a strand of a mixed column shares the base unless errors alone explain it at 1%

struct Placement {
    uint32_t contig = UINT32_MAX;
    int32_t start = 0;
    uint8_t reverse = 0;
    bool placed() const { return contig != UINT32_MAX; }
};

template <typename Fn>
void parallelPairs(size_t pairs, int threads, Fn fn) {
    constexpr size_t kTogether = 2048;
    std::atomic<size_t> next{0};
    WorkerPool pool;
    for (int t = 0; t < threads; ++t)
        pool.emplace_back([&, t] { for (size_t from; (from = next.fetch_add(kTogether)) < pairs;) for (size_t p = from; p < std::min(pairs, from + kTogether); ++p) fn(p, t); });
    for (auto& th : pool) th.join();
}

class Placer {
public:
    Placer(const std::vector<std::string>& contigs, const SequenceStore& reads, int threads)
        : contigs_(contigs), reads_(reads), index_(contigs, kSeed, threads) {}

    // Without a mate: k-mers the contigs hold once. With one: any occurrence on the mate's contig
    // that faces it at a distance in [low, high]; two equally good ones place nothing.
    // `leaves`: set when the read's own k-mers place it but part of it does not belong there.
    Placement place(size_t read, const Placement* mate, int low, int high, Placement* leaves = nullptr) const {
        Placement none;
        const int len = static_cast<int>(reads_.length(read));
        if (len < kSeed) return none;
        const bool set = setAside(read);
        std::vector<std::pair<Placement, int>> votes;
        const int span = len - kSeed, probes = std::min(kProbes, span + 1);
        for (int t = 0; t < probes; ++t) {
            const int rp = probes == 1 ? 0 : span * t / (probes - 1);
            uint64_t fwd = 0, rc = 0;
            bool ok = true;
            for (int j = 0; j < kSeed && ok; ++j) {
                const int b = base(read, static_cast<uint32_t>(rp + j), set);
                if (b < 0) ok = false; else WordPlaces::push(fwd, rc, b, kSeed);
            }
            if (!ok) continue;
            const uint64_t canon = std::min(fwd, rc);
            auto [it, end] = index_.find(canon);
            if (!mate && end - it != 1) continue;
            for (; it != end; ++it) {
                Placement p;
                const uint64_t where = *it;
                p.contig = static_cast<uint32_t>(where >> 33);
                const int32_t up = static_cast<int32_t>((where >> 1) & 0xFFFFFFFFULL);
                p.reverse = static_cast<uint8_t>((fwd == canon ? 0u : 1u) ^ (where & 1u));
                p.start = p.reverse ? up - (len - rp - kSeed) : up - rp;
                if (mate) {
                    if (p.contig != mate->contig || p.reverse == mate->reverse) continue;
                    const int insert = insertOf(p, len, *mate, static_cast<int>(reads_.length(read ^ 1)));
                    if (insert < low || insert > high) continue;
                }
                size_t q = 0;
                while (q < votes.size() && !(votes[q].first.contig == p.contig && votes[q].first.start == p.start &&
                                             votes[q].first.reverse == p.reverse)) ++q;
                if (q == votes.size()) votes.push_back({p, 1}); else ++votes[q].second;
            }
        }
        int best = 0, ties = 0;
        Placement out;
        for (const auto& v : votes) {
            if (v.second > best) { best = v.second; ties = 1; out = v.first; }
            else if (v.second == best) ++ties;
        }
        if (best < kProbeVotes || ties != 1) return none;
        if (agrees(read, out, set)) return out;
        if (leaves) *leaves = out;
        return none;
    }

    static int insertOf(const Placement& a, int lenA, const Placement& b, int lenB) {
        return a.reverse ? a.start + lenA - b.start : b.start + lenB - a.start;
    }

private:
    // A read masked from end to end was set aside by the thinning of deep reads. Its bases are kept
    // behind the mask, and it is as good a witness as the ones that stayed.
    bool setAside(size_t read) const {
        for (uint32_t i = 0; i < reads_.length(read); ++i) if (reads_.baseAt(read, i) >= 0) return false;
        return true;
    }
    int base(size_t read, uint32_t i, bool set) const { return set ? reads_.rawBaseAt(read, i) : reads_.baseAt(read, i); }
    bool agrees(size_t read, const Placement& p, bool set) const {
        const std::string& s = contigs_[p.contig];
        const int len = static_cast<int>(reads_.length(read));
        int compared = 0, matches = 0;
        for (int i = 0; i < len; ++i) {
            const long long at = static_cast<long long>(p.start) + i;
            if (at < 0 || at >= static_cast<long long>(s.size())) continue;
            const int b = base(read, static_cast<uint32_t>(p.reverse ? len - 1 - i : i), set);
            if (b < 0) continue;
            ++compared;
            matches += codeBase(p.reverse ? 3 - b : b) == s[static_cast<size_t>(at)];
        }
        return compared > 0 && matches >= kReadAgreement * compared;
    }

    const std::vector<std::string>& contigs_;
    const SequenceStore& reads_;
    const WordPlaces index_;
};

// A read as sequenced, along the contig's strand, with the part that does not belong there blanked.
std::pair<size_t, size_t> layRead(const SequenceStore& reads, size_t read, const Placement& p, const std::string& contig,
                                  std::vector<int8_t>& seq) {
    reads.asSequenced(read, seq);
    if (p.reverse) {
        std::reverse(seq.begin(), seq.end());
        for (int8_t& b : seq) if (b >= 0) b = static_cast<int8_t>(3 - b);
    }
    // Reads are laid without gaps: behind an insertion or deletion of the contig every base is out of
    // phase, in all reads alike, and so is every base behind the end of a shared stretch.
    const auto span = votingSpan(seq, contig, p.start);
    for (size_t i = 0; i < seq.size(); ++i) if (i < span.first || i >= span.second) seq[i] = -1;
    return span;
}

}  // namespace

Stats run(std::vector<std::string>& contigs, const SequenceStore& reads, int threads, int mode) {
    Stats st;
    st.mode = mode;
    if (mode == 0) return st;
    threads = std::max(1, threads);
    const size_t pairs = reads.pairCount();
    std::vector<size_t> offset(contigs.size() + 1, 0);
    for (size_t c = 0; c < contigs.size(); ++c) offset[c + 1] = offset[c] + contigs[c].size();
    if (pairs == 0 || offset.back() == 0) { st.idle = "no-pairs"; return st; }

    std::unique_ptr<const Placer> placer(new Placer(contigs, reads, threads));
    std::vector<Placement> at(2 * pairs);
    struct Exit { size_t column, pair; };   // the contig's first column the read does not reach
    std::vector<std::vector<Exit>> left(static_cast<size_t>(threads));
    parallelPairs(pairs, threads, [&](size_t p, int t) {
        std::vector<int8_t> seq;
        for (size_t r = 2 * p; r < 2 * p + 2; ++r) {
            Placement off;
            at[r] = placer->place(r, nullptr, 0, 0, &off);
            if (!off.placed()) continue;
            const std::string& s = contigs[off.contig];
            const auto span = layRead(reads, r, off, s, seq);
            if (span.second < span.first + static_cast<size_t>(kSeed)) continue;
            const long long a = off.start + static_cast<long long>(span.first), b = off.start + static_cast<long long>(span.second);
            if (span.first >= kTell && a >= static_cast<long long>(kTell)) left[static_cast<size_t>(t)].push_back({offset[off.contig] + static_cast<size_t>(a), p});
            if (seq.size() - span.second >= kTell && b + static_cast<long long>(kTell) <= static_cast<long long>(s.size()))
                left[static_cast<size_t>(t)].push_back({offset[off.contig] + static_cast<size_t>(b), p});
        }
    });
    auto insertAt = [&](size_t p) {   // <= 0 when the mates do not face each other on one contig
        const Placement &a = at[2 * p], &b = at[2 * p + 1];
        if (!a.placed() || a.contig != b.contig || a.reverse == b.reverse) return 0;
        return Placer::insertOf(a, static_cast<int>(reads.length(2 * p)), b, static_cast<int>(reads.length(2 * p + 1)));
    };
    // The library's fragments: every pair whose mates were placed independently on one contig. The
    // accepted range leaves out as many pairs on each side as a 1-in-kWrongCost rule may lose.
    std::vector<int> inserts;
    for (size_t p = 0; p < pairs; ++p) if (const int x = insertAt(p); x > 0) inserts.push_back(x);
    if (inserts.empty()) { st.idle = "no-placed-pairs"; return st; }
    ::steady::sort(inserts.begin(), inserts.end());
    const size_t cut = static_cast<size_t>(static_cast<double>(inserts.size()) / (2.0 * kWrongCost));
    st.insertLow = inserts[cut];
    st.insertHigh = inserts[inserts.size() - 1 - cut];
    std::vector<int> grid;   // evenly spaced quantiles of the accepted inserts
    for (size_t i = 0; i < 101; ++i) grid.push_back(inserts[cut + (inserts.size() - 1 - 2 * cut) * i / 100]);

    std::vector<size_t> rescued(static_cast<size_t>(threads), 0);
    parallelPairs(pairs, threads, [&](size_t p, int t) {
        const bool a = at[2 * p].placed(), b = at[2 * p + 1].placed();
        if (a == b) return;
        const size_t lost = a ? 2 * p + 1 : 2 * p;
        at[lost] = placer->place(lost, &at[lost ^ 1], st.insertLow, st.insertHigh);
        rescued[static_cast<size_t>(t)] += at[lost].placed();
    });
    for (size_t n : rescued) st.rescued += n;
    placer.reset();

    // tally[8 * column + 4 * strand + base]: fragments, as sequenced.
    Counters tally(offset.back() * 8);
    std::vector<size_t> placed(static_cast<size_t>(threads), 0);
    std::vector<uint64_t> readBases(static_cast<size_t>(threads), 0);
    parallelPairs(pairs, threads, [&](size_t p, int t) {
        const int insert = insertAt(p);
        if (insert < st.insertLow || insert > st.insertHigh) return;
        ++placed[static_cast<size_t>(t)];
        const std::string& s = contigs[at[2 * p].contig];
        const size_t base = offset[at[2 * p].contig];
        std::vector<int8_t> seq[2];
        for (int m = 0; m < 2; ++m) {
            layRead(reads, 2 * p + static_cast<size_t>(m), at[2 * p + static_cast<size_t>(m)], s, seq[m]);
            readBases[static_cast<size_t>(t)] += seq[m].size();
        }
        for (int m = 0; m < 2; ++m) {
            const Placement &me = at[2 * p + static_cast<size_t>(m)], &other = at[2 * p + static_cast<size_t>(1 - m)];
            for (size_t i = 0; i < seq[m].size(); ++i) {
                const long long col = static_cast<long long>(me.start) + static_cast<long long>(i);
                if (seq[m][i] < 0 || col < 0 || col >= static_cast<long long>(s.size())) continue;
                // One molecule, one vote: where the mates overlap they must agree, and mate 1 speaks.
                const long long o = col - other.start;
                if (o >= 0 && o < static_cast<long long>(seq[1 - m].size()) && seq[1 - m][static_cast<size_t>(o)] >= 0 &&
                    (m == 1 || seq[1 - m][static_cast<size_t>(o)] != seq[m][i])) continue;
                tally.add((base + static_cast<size_t>(col)) * 8 + 4u * me.reverse + static_cast<size_t>(seq[m][i]));
            }
        }
    });
    uint64_t bases = 0;
    for (int t = 0; t < threads; ++t) { st.pairsPlaced += placed[static_cast<size_t>(t)]; bases += readBases[static_cast<size_t>(t)]; }
    if (st.pairsPlaced == 0) { st.idle = "no-placed-pairs"; return st; }
    const int readLength = std::max(1, static_cast<int>(bases / (2 * st.pairsPlaced)));

    auto count = [&](size_t col, int b) { return tally[col * 8 + static_cast<size_t>(b)] + tally[col * 8 + 4 + static_cast<size_t>(b)]; };
    auto order = [&](size_t col, uint32_t& depth, uint32_t& second) {
        uint32_t top = 0;
        depth = second = 0;
        for (int b = 0; b < 4; ++b) {
            const uint32_t n = count(col, b);
            depth += n;
            if (n > top) { second = top; top = n; } else if (n > second) second = n;
        }
    };
    // Error rate: the second base over all fragments. A column counts as mixed when its second base
    // is more than errors give anywhere in an assembly of this size.
    constexpr size_t kBlock = 1u << 16;            // columns that one thread takes at a time
    const size_t blocks = (offset.back() + kBlock - 1) / kBlock;
    struct Block { size_t columns = 0, votes = 0, errors = 0, strandEvents = 0; std::vector<size_t> mixed; };
    std::vector<Block> part(blocks);
    auto eachBlock = [&](const auto& fn) {
        secondlayer::parallel(blocks, threads, [&](size_t i) { for (size_t col = i * kBlock; col < std::min(offset.back(), (i + 1) * kBlock); ++col) fn(part[i], col); }); };
    eachBlock([&](Block& mine, size_t col) {
        uint32_t depth, second;
        order(col, depth, second);
        if (depth) ++mine.columns;
        mine.votes += depth;
        mine.errors += second;
    });
    double errors = 0, votes = 0;
    for (const Block& b : part) { st.columns += b.columns; votes += static_cast<double>(b.votes); errors += static_cast<double>(b.errors); }
    if (votes == 0) { st.idle = "no-votes"; return st; }
    st.errorRate = poissonUpper(errors) / votes;
    const double e = std::min(0.5, st.errorRate);
    auto exceeds = [&](uint32_t depth, uint32_t n, double tests) {   // P(at least n errors) * tests < 1
        if (n < 2) return false;
        double tail = 0;
        for (uint32_t k = n; k <= depth; ++k) {
            const double term = std::exp(logBinomial(depth, k, e));
            tail += term;
            if (term < tail * 1e-12) break;
        }
        return tail * tests < 1.0;
    };
    std::vector<size_t> mixed;   // columns with a second copy's base; strand events are counted apart
    eachBlock([&](Block& mine, size_t col) {
        uint32_t depth, second;
        order(col, depth, second);
        if (!exceeds(depth, second, static_cast<double>(st.columns))) return;
        int top = 0;
        for (int b = 1; b < 4; ++b) if (count(col, b) > count(col, top)) top = b;
        int next = top == 0 ? 1 : 0;
        for (int b = 0; b < 4; ++b) if (b != top && count(col, b) > count(col, next)) next = b;
        int strands = 0;
        for (size_t d = 0; d < 2; ++d) {
            uint32_t n = 0;
            for (size_t b = 0; b < 4; ++b) n += tally[col * 8 + 4 * d + b];
            strands += exceeds(n, tally[col * 8 + 4 * d + static_cast<size_t>(next)], 1.0 / kStrandLevel);
        }
        if (strands == 1) ++mine.strandEvents; else mine.mixed.push_back(col);
    });
    for (const Block& b : part) { st.strandEvents += b.strandEvents; mixed.insert(mixed.end(), b.mixed.begin(), b.mixed.end()); }
    st.mixed = mixed.size();
    st.foreignRate = std::min(0.5, poissonUpper(static_cast<double>(st.mixed)) / static_cast<double>(st.columns));
    st.systematicRate = std::min(0.5, poissonUpper(static_cast<double>(st.strandEvents)) / (2.0 * static_cast<double>(st.columns)));

    // Own-copy depth, in windows of one read length, each scaled up to what it would be away from
    // the contig ends. Windows where fewer than half of the fragments fit are not used.
    std::vector<std::vector<double>> windows(contigs.size());
    std::vector<double> library;
    const size_t width = static_cast<size_t>(readLength);
    secondlayer::parallel(contigs.size(), threads, [&](size_t c) {
        const size_t len = contigs[c].size();
        for (size_t w = 0; w + width <= len; w += width) {
            const double share = coverShare(grid, readLength, w + width / 2, len - 1 - (w + width / 2));
            if (share < 0.5) continue;
            double sum = 0;
            for (size_t col = offset[c] + w; col < offset[c] + w + width; ++col)
                for (int b = 0; b < 4; ++b) sum += count(col, b);
            windows[c].push_back(sum / static_cast<double>(width) / share);
        }
    });
    for (const auto& w : windows) library.insert(library.end(), w.begin(), w.end());
    if (library.empty()) { st.idle = "no-windows"; return st; }

    // Where reads leave a contig: places that two fragments or more agree on. A place too many costs
    // little, because what counts is how many fragments cross it.
    std::vector<Exit> exits;
    for (const auto& l : left) exits.insert(exits.end(), l.begin(), l.end());
    ::steady::sort(exits.begin(), exits.end(), [](const Exit& a, const Exit& b) { return a.column != b.column ? a.column < b.column : a.pair < b.pair; });
    std::vector<size_t> places;
    for (size_t i = 0; i < exits.size();) {
        size_t j = i + 1, fragments = 1;
        for (; j < exits.size() && exits[j].column == exits[i].column; ++j) fragments += exits[j].pair != exits[j - 1].pair;
        if (fragments >= 2) places.push_back(exits[i].column);
        i = j;
    }
    st.exits = places.size();
    // A run of N beside a place: only pairs can cross it.
    struct Gap { size_t place, lo, hi; };
    std::vector<Gap> gaps;
    std::vector<char> atGap(places.size(), 0);
    for (size_t i = 0; i < places.size(); ++i) {
        const size_t c = static_cast<size_t>(std::upper_bound(offset.begin(), offset.end(), places[i]) - offset.begin()) - 1;
        const std::string& s = contigs[c];
        const size_t at0 = places[i] - offset[c];
        size_t lo = at0 > kTell ? at0 - kTell : 0, hi = lo;
        while (lo < std::min(s.size(), at0 + kTell) && baseCode(s[lo]) >= 0) ++lo;
        if (lo >= std::min(s.size(), at0 + kTell)) continue;
        while (lo > 0 && baseCode(s[lo - 1]) < 0) --lo;
        for (hi = lo; hi < s.size() && baseCode(s[hi]) < 0;) ++hi;
        atGap[i] = 1;
        gaps.push_back({i, offset[c] + lo, offset[c] + hi});
    }
    std::vector<uint32_t> crossed(places.size(), 0);
    if (!places.empty()) parallelPairs(pairs, threads, [&](size_t p, int) {
        std::vector<int8_t> seq;
        size_t from[2] = {0, 0}, to[2] = {0, 0};   // places crossed by either mate; the fragment counts once
        for (size_t m = 0; m < 2; ++m) {
            const Placement& me = at[2 * p + m];
            if (!me.placed()) continue;
            const long long size = static_cast<long long>(contigs[me.contig].size());
            const auto span = layRead(reads, 2 * p + m, me, contigs[me.contig], seq);
            const long long lo = std::max(0LL, me.start + static_cast<long long>(span.first)) + static_cast<long long>(kTell);
            const long long hi = std::min(size, me.start + static_cast<long long>(span.second)) - static_cast<long long>(kTell);
            if (hi < lo) continue;
            from[m] = static_cast<size_t>(std::lower_bound(places.begin(), places.end(), offset[me.contig] + static_cast<size_t>(lo)) - places.begin());
            to[m] = static_cast<size_t>(std::upper_bound(places.begin(), places.end(), offset[me.contig] + static_cast<size_t>(hi)) - places.begin());
        }
        for (size_t i = from[0]; i < to[0]; ++i) if (!atGap[i]) __atomic_fetch_add(&crossed[i], 1u, __ATOMIC_RELAXED);
        for (size_t i = from[1]; i < to[1]; ++i)
            if (!atGap[i] && (i < from[0] || i >= to[0])) __atomic_fetch_add(&crossed[i], 1u, __ATOMIC_RELAXED);
        if (gaps.empty()) return;
        const int insert = insertAt(p);
        if (insert < st.insertLow || insert > st.insertHigh) return;
        const Placement &x = at[2 * p].reverse ? at[2 * p + 1] : at[2 * p], &y = at[2 * p].reverse ? at[2 * p] : at[2 * p + 1];
        const size_t lx = reads.length(at[2 * p].reverse ? 2 * p + 1 : 2 * p);
        if (x.start < 0 || y.start < 0) return;
        const size_t left = offset[x.contig] + static_cast<size_t>(x.start) + lx, right = offset[y.contig] + static_cast<size_t>(y.start);
        auto g = std::lower_bound(gaps.begin(), gaps.end(), left, [](const Gap& a, size_t v) { return a.lo < v; });
        for (; g != gaps.end() && g->lo <= right; ++g)
            if (g->hi <= right) __atomic_fetch_add(&crossed[g->place], 1u, __ATOMIC_RELAXED);
    });
    const double byReads = std::max(1.0, static_cast<double>(readLength) - 2.0 * static_cast<double>(kTell)) / static_cast<double>(readLength);
    std::vector<DepthPrior> least(contigs.size());   // crossing and crossingShare only
    for (size_t i = 0, g = 0; i < places.size(); ++i) {
        DepthPrior here;
        here.crossing = crossed[i];
        here.crossingShare = byReads;
        if (atGap[i]) { here.crossingShare = gapShare(grid, readLength, gaps[g].hi - gaps[g].lo); ++g; }
        DepthPrior& low = least[static_cast<size_t>(std::upper_bound(offset.begin(), offset.end(), places[i]) - offset.begin()) - 1];
        if (low.crossing < 0 || crossingDepthProbability(here, 1, 0) > crossingDepthProbability(low, 1, 0)) low = here;
        if (st.leastCrossed < 0 || here.crossing < st.leastCrossed) st.leastCrossed = here.crossing;
    }

    const size_t reach = static_cast<size_t>(st.insertHigh);
    const WindowCounts counted = countWindows(library);
    struct Judged { size_t examined = 0, changed = 0; std::vector<double> wrong; std::string log; };
    std::vector<Judged> judged(contigs.size());
    secondlayer::parallel(contigs.size(), threads, [&](size_t c) {
        std::string& s = contigs[c];
        Judged& mine = judged[c];
        DepthPrior prior;
        const std::string before = s;
        for (size_t p = 0; p < s.size(); ++p) {
            const int cur = baseCode(before[p]);
            if (cur < 0) continue;
            const size_t col = offset[c] + p;
            int alt = -1;
            bool tie = false;
            for (int b = 0; b < 4; ++b) {
                if (b == cur) continue;
                if (alt < 0 || count(col, b) > count(col, alt)) { alt = b; tie = false; }
                else if (count(col, b) == count(col, alt)) tie = true;
            }
            if (tie || count(col, alt) <= count(col, cur)) continue;   // the written base is no worse
            ++mine.examined;
            if (!prior.usable()) {
                prior = makeDepthPrior(windows[c], counted);
                prior.crossing = least[c].crossing;
                prior.crossingShare = least[c].crossingShare;
            }
            Counts n;
            for (int d = 0; d < 2; ++d) {
                n.cur[d] = tally[col * 8 + 4 * static_cast<size_t>(d) + static_cast<size_t>(cur)];
                n.alt[d] = tally[col * 8 + 4 * static_cast<size_t>(d) + static_cast<size_t>(alt)];
            }
            // Mixed columns cluster where copies are collapsed: the neighbourhood adds its own rate.
            const size_t from = p > reach ? col - reach : offset[c], to = std::min(offset[c + 1], col + reach + 1);
            size_t near = static_cast<size_t>(std::lower_bound(mixed.begin(), mixed.end(), to) -
                                              std::lower_bound(mixed.begin(), mixed.end(), from));
            if (std::binary_search(mixed.begin(), mixed.end(), col)) --near;
            Rates r;
            r.error = e;
            r.systematic = st.systematicRate;
            r.foreign = std::min(0.5, st.foreignRate + static_cast<double>(near) / static_cast<double>(to - from));
            r.wrong = 1.0 / static_cast<double>(offset.back() + 1);   // one wrong base in the assembly
            const double share = coverShare(grid, readLength, p, s.size() - 1 - p);
            const Decision d = decide(n, prior, share, r);
            mine.wrong.push_back(d.change ? 1.0 - d.errorProbability : d.errorProbability);
            if (d.change) { ++mine.changed; if (mode == 1) s[p] = codeBase(alt); }
            const size_t a = p > 31 ? p - 31 : 0;
            char line[512];
            std::snprintf(line, sizeof(line), "[polish-locus] column contig=%zu length=%zu position=%zu from=%c to=%c current=%u+%u "
                         "alternate=%u+%u share=%.3f crossing=%.0f/%.2f near_mixed=%zu error_probability=%.6g verdict=%s flank=%s\n",
                         c, s.size(), p, before[p], codeBase(alt), n.cur[0], n.cur[1], n.alt[0], n.alt[1], share, prior.crossing, prior.crossingShare, near,
                         d.errorProbability, d.change ? (mode == 1 ? "changed" : "would-change") : "open",
                         before.substr(a, 63).c_str());
            mine.log += line;
        }
    });
    for (const Judged& j : judged) {               // in the order of the contigs
        st.examined += j.examined;
        st.changed += j.changed;
        for (const double w : j.wrong) st.expectedWrong += w;
        std::fputs(j.log.c_str(), stderr);
    }
    return st;
}

}  // namespace locus
}  // namespace ts
